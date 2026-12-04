//! `CrosscheckFingerprints.doWork`, shared with its deprecated subclass
//! `CrosscheckReadGroupFingerprints`, over [`crate::fingerprint`].
//!
//! Ported from `picard.fingerprint.CrosscheckFingerprints`, `FingerprintChecker.fingerprintFiles`,
//! `Fingerprint.mergeFingerprintsBy` and `CappedHaplotypeProbabilities` at tag 3.4.0.
//!
//! # Every order in the output is a hash table's
//!
//! The rows come out in the order of the merged fingerprints' `HashMap`, keyed by
//! `FingerprintIdDetails`; before that, `fingerprintFiles` collects into a `ConcurrentHashMap`
//! (whose table is sized from the number of files and whose resize reverses part of a bin), which
//! `capFingerprints` copies into a `HashMap`, which `mergeFingerprintsBy` groups through a
//! `HashMap` keyed by the group's string. Each of those is reproduced here, and the file name is
//! part of every key, so the port hashes the path the reference was given
//! ([`crate::fingerprint::reference_path`]).

use crate::fingerprint::{
    block_terms, calculate_match_lods, calculate_match_results, file_uri, fingerprint_sam_file,
    java_hash_order, load_vcf_fingerprints, BlockTerms, Fingerprint, HaplotypeMap, IdDetails,
    MatchResults, Probs, SamOptions, SharedRandom,
};
use crate::java_hash_map::string_hash_code;
use rayon::prelude::*;

/// `CrosscheckMetric.DataType`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DataType {
    File,
    Sample,
    Library,
    ReadGroup,
}

impl DataType {
    pub fn parse(name: &str) -> Option<DataType> {
        match name {
            "FILE" => Some(DataType::File),
            "SAMPLE" => Some(DataType::Sample),
            "LIBRARY" => Some(DataType::Library),
            "READGROUP" => Some(DataType::ReadGroup),
            _ => None,
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            DataType::File => "FILE",
            DataType::Sample => "SAMPLE",
            DataType::Library => "LIBRARY",
            DataType::ReadGroup => "READGROUP",
        }
    }
}

/// The arguments `doWork` reads.
#[derive(Debug, Clone)]
pub struct Options {
    pub tool: String,
    pub inputs: Vec<String>,
    pub second_inputs: Vec<String>,
    pub haplotype_map: String,
    pub output: Option<String>,
    pub matrix_output: Option<String>,
    pub sample_individual_map: Option<String>,
    pub check_all_others: bool,
    pub lod_threshold: f64,
    pub crosscheck_by: DataType,
    pub tumor_aware: bool,
    pub allow_duplicate_reads: bool,
    pub output_errors_only: bool,
    pub loss_of_het_rate: f64,
    pub expect_all_groups_to_match: bool,
    pub exit_code_when_mismatch: i32,
    pub exit_code_when_no_valid_checks: i32,
    pub max_effect_of_each_haplotype_block: f64,
    pub require_index_files: bool,
    pub strict: bool,
    /// `INPUT_INDEX_MAP` and `SECOND_INPUT_INDEX_MAP`: input path to index path.
    pub input_index_map: Option<String>,
    pub second_input_index_map: Option<String>,
    /// `INPUT_SAMPLE_MAP` and `SECOND_INPUT_SAMPLE_MAP`: sample to the sample it is compared as.
    pub input_sample_map: Option<String>,
    pub second_input_sample_map: Option<String>,
    /// `INPUT_SAMPLE_FILE_MAP`: the sample to compare a file's one sample as, by file.
    pub input_sample_file_map: Option<String>,
}

/// `new ConcurrentHashMap(initialCapacity)` given one `putAll` per file, then iterated (JDK 17).
/// The table starts at `tableSizeFor((int) (1 + initialCapacity / 0.75))`; each `putAll` first
/// presizes it (`tryPresize`: at least `tableSizeFor(s + s/2 + 1)` for `s` entries, which on a
/// fresh table ends one doubling past that), then puts each entry: a key already present keeps
/// its node and takes the new value, a new one joins the end of its bin, and the table doubles
/// whenever the count reaches three quarters of it. A resize moves the nodes before a bin's last
/// run to the FRONT of their new bin, in reverse. No treeification: bins stay under eight.
pub fn concurrent_hash_order<T>(
    files: Vec<Vec<(i32, T)>>,
    initial_capacity: usize,
    same: impl Fn(&T, &T) -> bool,
) -> Vec<T> {
    type Table<T> = Vec<Vec<(usize, T)>>;
    let spread = |h: i32| ((h ^ ((h as u32) >> 16) as i32) & 0x7fff_ffff) as usize;
    fn transfer<T>(table: Table<T>) -> Table<T> {
        let n = table.len();
        let mut next: Table<T> = (0..2 * n).map(|_| Vec::new()).collect();
        for (i, mut nodes) in table.into_iter().enumerate() {
            if nodes.is_empty() {
                continue;
            }
            let high_bit = |h: usize| h & n != 0;
            let mut last_run = 0;
            for k in 1..nodes.len() {
                if high_bit(nodes[k].0) != high_bit(nodes[k - 1].0) {
                    last_run = k;
                }
            }
            let tail = nodes.split_off(last_run);
            let (mut low, mut high) = if high_bit(tail[0].0) {
                (Vec::new(), tail)
            } else {
                (tail, Vec::new())
            };
            for node in nodes {
                if high_bit(node.0) {
                    high.insert(0, node);
                } else {
                    low.insert(0, node);
                }
            }
            next[i] = low;
            next[i + n] = high;
        }
        next
    }
    let three_quarters = |n: usize| n - (n >> 2);
    let mut size_ctl = ((1.0 + initial_capacity as f32 / 0.75) as usize).next_power_of_two();
    let mut table: Table<T> = Vec::new();
    let mut count = 0usize;
    for file in files {
        // `tryPresize(m.size())`.
        let wanted = (file.len() + (file.len() >> 1) + 1).next_power_of_two();
        loop {
            if table.is_empty() {
                let n = size_ctl.max(wanted);
                table = (0..n).map(|_| Vec::new()).collect();
                size_ctl = three_quarters(n);
            } else if wanted <= size_ctl {
                break;
            } else {
                table = transfer(table);
                size_ctl = three_quarters(table.len());
            }
        }
        for (hash, item) in file {
            let h = spread(hash);
            let n = table.len();
            let bin = &mut table[h & (n - 1)];
            if let Some(node) = bin.iter_mut().find(|(_, t)| same(t, &item)) {
                node.1 = item;
                continue;
            }
            bin.push((h, item));
            count += 1;
            while count >= size_ctl {
                table = transfer(table);
                size_ctl = three_quarters(table.len());
            }
        }
    }
    table.into_iter().flatten().map(|(_, item)| item).collect()
}

/// `Fingerprint.getFingerprintIdDetailsStringFunction`.
pub fn group_of(details: &IdDetails, by: DataType) -> String {
    let null = |s: &Option<String>| s.clone().unwrap_or_else(|| "null".to_string());
    let value = match by {
        DataType::ReadGroup => details.platform_unit.clone(),
        DataType::Library => Some(format!(
            "{}::{}",
            null(&details.sample),
            null(&details.library)
        )),
        DataType::File => Some(format!(
            "{}::{}",
            null(&details.file),
            null(&details.sample)
        )),
        DataType::Sample => details.sample.clone(),
    };
    value.unwrap_or_else(|| details.hash_code().to_string())
}

/// `Fingerprint.mergeFingerprintsBy`: one entry per group, its details merged when several share
/// it, with `group` set; in the `HashMap` order of the merged details.
pub fn merge_by(
    entries: Vec<(IdDetails, Fingerprint)>,
    by: DataType,
) -> Vec<(IdDetails, Fingerprint)> {
    let mut groups: Vec<(String, Vec<(IdDetails, Fingerprint)>)> = Vec::new();
    for entry in entries {
        let key = group_of(&entry.0, by);
        match groups.iter_mut().find(|(k, _)| *k == key) {
            Some((_, list)) => list.push(entry),
            None => groups.push((key, vec![entry])),
        }
    }
    // `groupingBy` fills its `HashMap` with `computeIfAbsent`, which puts a new key at the head
    // of its bin: within a bin, the last group seen comes first.
    let groups = java_hash_order(
        groups
            .into_iter()
            .rev()
            .map(|(k, l)| (string_hash_code(&k), (k, l)))
            .collect(),
    );
    let mut merged: Vec<(IdDetails, Fingerprint)> = Vec::new();
    for (key, mut list) in groups {
        let mut id = if list.len() == 1 {
            list[0].0.clone()
        } else {
            let mut id = IdDetails::default();
            for (details, _) in &list {
                id.merge(details);
            }
            id
        };
        id.group = Some(key);
        let fp = if list.len() == 1 {
            list.pop().expect("one").1
        } else {
            let first = &list[0].0;
            let mut fp = Fingerprint::new(first.sample.clone(), None, Some(group_of(first, by)));
            for (_, f) in &list {
                fp.merge(f);
            }
            fp
        };
        merged.push((id, fp));
    }
    java_hash_order(
        merged
            .into_iter()
            .map(|(d, f)| (d.hash_code(), (d, f)))
            .collect(),
    )
}

/// `FingerprintChecker.fingerprintFiles`: every file's fingerprints, in the order of the
/// `ConcurrentHashMap` they are collected into.
pub fn fingerprint_files_concurrent(
    files: &[String],
    map: &HaplotypeMap,
    sam_options: &SamOptions,
    require_index_files: bool,
    random: &mut SharedRandom,
) -> Result<Vec<(IdDetails, Fingerprint)>, String> {
    fingerprint_files_indexed(files, map, sam_options, require_index_files, &[], random)
}

/// Is `file` a reads file `getSamReader` cannot query: no index in the map and none
/// `SamFiles.findIndex` finds beside it (`foo.bai` or `foo.csi` for `foo.bam`, `foo.crai` for
/// `foo.cram`, then the whole name with `.bai` or `.csi` added), or SAM text, which no index makes
/// queryable.
fn unqueryable(file: &str, index_map: &[(String, String)]) -> bool {
    let explicit = index_map
        .iter()
        .any(|(input, _)| *input == crate::fingerprint::reference_path(file));
    if explicit {
        return false;
    }
    let mut head = [0u8; 4];
    let read = std::fs::File::open(file)
        .and_then(|mut f| std::io::Read::read_exact(&mut f, &mut head))
        .is_ok();
    let is_cram = read && crate::cram_input::is_cram(&head);
    // A BAM is BGZF, which starts as any gzip member does; SAM text does not.
    let is_bam = read && head[..2] == [0x1f, 0x8b];
    if !is_cram && !is_bam {
        return true;
    }
    let mut candidates = Vec::new();
    if let Some(stem) = file.strip_suffix(".bam") {
        candidates.push(format!("{stem}.bai"));
        candidates.push(format!("{stem}.csi"));
    } else if let Some(stem) = file.strip_suffix(".cram") {
        candidates.push(format!("{stem}.crai"));
        candidates.push(format!("{file}.crai"));
    }
    candidates.push(format!("{file}.bai"));
    candidates.push(format!("{file}.csi"));
    !candidates.iter().any(|c| std::path::Path::new(c).is_file())
}

/// The same, with the index map's explicit indexes: a file it names is read through that index,
/// which satisfies `REQUIRE_INDEX_FILES` whether or not one lies beside the file.
fn fingerprint_files_indexed(
    files: &[String],
    map: &HaplotypeMap,
    sam_options: &SamOptions,
    require_index_files: bool,
    index_map: &[(String, String)],
    random: &mut SharedRandom,
) -> Result<Vec<(IdDetails, Fingerprint)>, String> {
    let mut collected: Vec<Vec<(i32, (IdDetails, Fingerprint))>> = Vec::new();
    for file in files {
        // Each file is fingerprinted in a task of `fingerprintFiles`' pool, and whatever the task
        // throws comes out of `ExecutorCompletionService.take().get()` as `Failed to fingerprint`.
        let found = fingerprint_file(
            file,
            map,
            sam_options,
            require_index_files,
            index_map,
            random,
        )
        .map_err(|_| "picard.PicardException: Failed to fingerprint".to_string())?;
        // Each task's map goes into the shared one with `putAll`.
        collected.push(
            found
                .into_iter()
                .map(|(details, fp)| (details.hash_code(), (details, fp)))
                .collect(),
        );
    }
    Ok(concurrent_hash_order(collected, files.len(), |a, b| {
        a.0.same(&b.0)
    }))
}

/// One task of `fingerprintFiles`' pool: the fingerprints of one SAM, BAM, CRAM or VCF.
fn fingerprint_file(
    file: &str,
    map: &HaplotypeMap,
    sam_options: &SamOptions,
    require_index_files: bool,
    index_map: &[(String, String)],
    random: &mut SharedRandom,
) -> Result<Vec<(IdDetails, Fingerprint)>, String> {
    {
        let reads = file.ends_with(".bam") || file.ends_with(".sam") || file.ends_with(".cram");
        let found: Vec<(IdDetails, Fingerprint)> = if reads {
            // `getSamReader`: a reads file is queryable only through an index `SamFiles.findIndex`
            // finds or the index map names, and the refusal is raised inside the pool.
            if require_index_files && unqueryable(file, index_map) {
                return Err("picard.PicardException: Failed to fingerprint".to_string());
            }
            fingerprint_sam_file(
                file,
                map,
                sam_options,
                random,
                &|m, b| Probs::sequence(m, b),
                &|p, snp, base, qual| p.add_base(snp, base, qual),
            )?
        } else {
            let explicit = index_map
                .iter()
                .any(|(input, _)| *input == crate::fingerprint::reference_path(file));
            if require_index_files
                && !explicit
                && !std::path::Path::new(&format!("{file}.idx")).exists()
                && !std::path::Path::new(&format!("{file}.tbi")).exists()
            {
                return Err(format!(
                    "picard.PicardException: Input VCF file {file} has no index while user required index to proceed."
                ));
            }
            let by_sample = load_vcf_fingerprints(file, map, None, 0.01)?;
            let uri = file_uri(file);
            java_hash_order(
                by_sample
                    .into_iter()
                    .map(|(sample, fp)| {
                        let details = IdDetails {
                            sample: Some(sample),
                            file: Some(uri.clone()),
                            ..IdDetails::default()
                        };
                        (details.hash_code(), (details, fp))
                    })
                    .collect(),
            )
        };
        Ok(found)
    }
}

/// `fingerprintFiles` followed by `capFingerprints`, which copies into a `HashMap`, in that map's
/// insertion order (the concurrent map's iteration order) rather than its own.
fn fingerprint_files_inserted(
    files: &[String],
    map: &HaplotypeMap,
    options: &Options,
    index_map: &[(String, String)],
    random: &mut SharedRandom,
) -> Result<Vec<(IdDetails, Fingerprint)>, String> {
    let sam_options = SamOptions {
        allow_duplicates: options.allow_duplicate_reads,
        strict: options.strict,
        ..SamOptions::default()
    };
    let concurrent = fingerprint_files_indexed(
        files,
        map,
        &sam_options,
        options.require_index_files,
        index_map,
        random,
    )?;
    let cap = -options.max_effect_of_each_haplotype_block;
    Ok(concurrent
        .into_iter()
        .map(|(details, fp)| {
            let mut capped =
                Fingerprint::new(fp.sample.clone(), fp.source.clone(), fp.info.clone());
            for (key, probs) in &fp.blocks {
                capped.blocks.insert(key.clone(), probs.capped(cap));
            }
            (details, capped)
        })
        .collect())
}

/// The capped map in its own iteration order.
fn hashed(inserted: Vec<(IdDetails, Fingerprint)>) -> Vec<(IdDetails, Fingerprint)> {
    java_hash_order(
        inserted
            .into_iter()
            .map(|(details, fp)| (details.hash_code(), (details, fp)))
            .collect(),
    )
}

/// `remapFingerprints` and `remapFingerprintsFromFiles`: every fingerprint the map names is taken
/// out of the `HashMap` and put back under its new sample, in the map's iteration order. The ones
/// left alone keep their place in their buckets and the moved ones join the end of theirs, so the
/// map's new order is the old insertion order of the untouched entries, then the moved ones.
fn remap(
    inserted: Vec<(IdDetails, Fingerprint)>,
    renamed: &dyn Fn(&IdDetails) -> Option<String>,
) -> Vec<(IdDetails, Fingerprint)> {
    let order = hashed(inserted.clone());
    let mut kept: Vec<(IdDetails, Fingerprint)> = inserted
        .into_iter()
        .filter(|(details, _)| renamed(details).is_none())
        .collect();
    for (mut details, fp) in order {
        if let Some(sample) = renamed(&details) {
            details.sample = Some(sample);
            kept.push((details, fp));
        }
    }
    hashed(kept)
}

/// `remapFingerprints` over one map file: the uniqueness check, then the remap.
fn remap_samples(
    inserted: Vec<(IdDetails, Fingerprint)>,
    path: &str,
    field: &str,
) -> Result<Vec<(IdDetails, Fingerprint)>, String> {
    let pairs = read_two_columns(path, field)?;
    // `resultingSamples`: the samples present, in their `HashSet`'s order, each mapped one moved
    // to the end under its new name.
    let mut present: Vec<String> = Vec::new();
    for (details, _) in &inserted {
        if let Some(sample) = &details.sample {
            if !present.contains(sample) {
                present.push(sample.clone());
            }
        }
    }
    let mut resulting: Vec<String> = java_hash_order(
        present
            .into_iter()
            .map(|s| (string_hash_code(&s), s))
            .collect(),
    );
    for (from, to) in &pairs {
        if let Some(at) = resulting.iter().position(|s| s == from) {
            resulting.remove(at);
            resulting.push(to.clone());
        }
    }
    let mut unique: Vec<&String> = Vec::new();
    for s in &resulting {
        if !unique.contains(&s) {
            unique.push(s);
        }
    }
    if unique.len() != resulting.len() {
        let listed: Vec<&str> = unique.iter().map(|s| s.as_str()).collect();
        return Err(format!("java.lang.IllegalArgumentException: After applying the mapping found in the {field} the resulting sample names must be unique when taken together with the remaining unmapped samples. Duplicates are: [{}]", listed.join(", ")));
    }
    Ok(remap(inserted, &|details| {
        let sample = details.sample.as_ref()?;
        pairs
            .iter()
            .find(|(from, _)| from == sample)
            .map(|(_, to)| to.clone())
    }))
}

/// `remapFingerprintsFromFiles`: the new sample of each file the map names, by the file's URI.
fn remap_files(
    inserted: Vec<(IdDetails, Fingerprint)>,
    path: &str,
) -> Result<Vec<(IdDetails, Fingerprint)>, String> {
    let pairs = read_two_columns(path, "INPUT_SAMPLE_FILE_MAP")?;
    let by_uri: Vec<(String, String)> = pairs
        .iter()
        .map(|(sample, file)| (format!("file://{file}"), sample.clone()))
        .collect();
    // A file the map names must hold one sample.
    let mut files: Vec<&str> = Vec::new();
    for (details, _) in &inserted {
        if let Some(file) = details.file.as_deref() {
            if !files.contains(&file) {
                files.push(file);
            }
        }
    }
    for file in files {
        let mut samples: Vec<String> = Vec::new();
        for (details, _) in inserted
            .iter()
            .filter(|(d, _)| d.file.as_deref() == Some(file))
        {
            if let Some(sample) = &details.sample {
                if !samples.contains(sample) {
                    samples.push(sample.clone());
                }
            }
        }
        if samples.len() > 1 {
            let ordered: Vec<String> = java_hash_order(
                samples
                    .into_iter()
                    .map(|s| (string_hash_code(&s), s))
                    .collect(),
            );
            return Err(format!("java.lang.IllegalArgumentException: fingerprinting file ({file}in INPUT_SAMPLE_FILE_MAP contains multiple samples: {}", ordered.concat()));
        }
    }
    Ok(remap(inserted, &|details| {
        let file = details.file.as_ref()?;
        by_uri
            .iter()
            .find(|(uri, _)| uri == file)
            .map(|(_, sample)| sample.clone())
    }))
}

/// `CrosscheckMetric.FingerprintResult`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Verdict {
    ExpectedMatch,
    ExpectedMismatch,
    UnexpectedMatch,
    UnexpectedMismatch,
    Inconclusive,
}

impl Verdict {
    fn name(self) -> &'static str {
        match self {
            Verdict::ExpectedMatch => "EXPECTED_MATCH",
            Verdict::ExpectedMismatch => "EXPECTED_MISMATCH",
            Verdict::UnexpectedMatch => "UNEXPECTED_MATCH",
            Verdict::UnexpectedMismatch => "UNEXPECTED_MISMATCH",
            Verdict::Inconclusive => "INCONCLUSIVE",
        }
    }

    fn is_expected(self) -> Option<bool> {
        match self {
            Verdict::ExpectedMatch | Verdict::ExpectedMismatch => Some(true),
            Verdict::UnexpectedMatch | Verdict::UnexpectedMismatch => Some(false),
            Verdict::Inconclusive => None,
        }
    }
}

/// `getMatchResults`.
fn verdict(expected_to_match: bool, lod: f64, threshold: f64) -> Verdict {
    if expected_to_match {
        if lod < threshold {
            Verdict::UnexpectedMismatch
        } else if lod > -threshold {
            Verdict::ExpectedMatch
        } else {
            Verdict::Inconclusive
        }
    } else if lod > -threshold {
        Verdict::UnexpectedMatch
    } else if lod < threshold {
        Verdict::ExpectedMismatch
    } else {
        Verdict::Inconclusive
    }
}

/// One row of the table, as `getMatchDetails` fills a `CrosscheckMetric`.
#[derive(Debug, Clone)]
pub struct Metric {
    pub left: IdDetails,
    pub right: IdDetails,
    pub result: &'static str,
    pub data_type: DataType,
    pub results: MatchResults,
}

/// A matrix's row keys, column keys and LODs.
pub type Matrix = (Vec<String>, Vec<String>, Vec<Vec<f64>>);

/// What a run produced.
pub struct Outcome {
    pub metrics: Vec<Metric>,
    /// The matrix's row keys, column keys and LODs, when one was asked for.
    pub matrix: Option<Matrix>,
    pub unexpected: usize,
    /// `log.error` lines the run printed, in order.
    pub errors: Vec<String>,
    /// Whether any comparison, written or not, had a non-zero LOD.
    pub found_non_zero_lod: bool,
}

/// A `TabbedInputParser` file of two columns, as `getStringStringMap` reads it.
fn read_two_columns(path: &str, field: &str) -> Result<Vec<(String, String)>, String> {
    let text =
        std::fs::read_to_string(path).map_err(|e| format!("htsjdk.samtools.SAMException: {e}"))?;
    let mut pairs: Vec<(String, String)> = Vec::new();
    for line in text.lines() {
        if line.trim().is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() != 2 {
            return Err(format!("java.lang.IllegalArgumentException: Each line of the {field} must have exactly two strings separated by a tab. Found: [{}] right before [{}]", fields.join(", "), line));
        }
        if pairs.iter().any(|(k, _)| k == fields[0]) {
            return Err(format!("java.lang.IllegalArgumentException: Strings in first column of the {field} must be unique. found [{}] twice", fields[0]));
        }
        pairs.push((fields[0].to_string(), fields[1].to_string()));
    }
    Ok(pairs)
}

/// `doWork`, up to the writing.
pub fn run(options: &Options) -> Result<Outcome, String> {
    let map = HaplotypeMap::load(&options.haplotype_map)?;
    let mut by = options.crosscheck_by;
    let same_sample = !options.second_inputs.is_empty() && !options.check_all_others;
    if same_sample {
        by = DataType::Sample;
    }
    let mut random = SharedRandom(crate::theoretical_sensitivity::JavaRandom::new(42));
    let index_map = |path: &Option<String>, field: &str| -> Result<Vec<(String, String)>, String> {
        match path {
            Some(path) => read_two_columns(path, field),
            None => Ok(Vec::new()),
        }
    };
    let first_index = index_map(&options.input_index_map, "INPUT_INDEX_MAP")?;
    let second_index = index_map(&options.second_input_index_map, "SECOND_INPUT_INDEX_MAP")?;
    let mut first =
        fingerprint_files_inserted(&options.inputs, &map, options, &first_index, &mut random)?;
    if let Some(path) = &options.input_sample_map {
        first = remap_samples(first, path, "INPUT_SAMPLE_MAP")?;
    }
    if let Some(path) = &options.input_sample_file_map {
        first = remap_files(first, path)?;
    }
    // `java_hash_order` is idempotent, so a remapped list, already in its map's order, is unmoved.
    let first = hashed(first);
    let individuals = match &options.sample_individual_map {
        Some(path) => Some(read_two_columns(path, "SAMPLE_INDIVIDUAL_MAP")?),
        None => None,
    };
    let resolve = |sample: &Option<String>| -> Option<String> {
        let s = sample.clone()?;
        Some(
            individuals
                .as_ref()
                .and_then(|m| m.iter().find(|(k, _)| *k == s).map(|(_, v)| v.clone()))
                .unwrap_or(s),
        )
    };
    let mut metrics: Vec<Metric> = Vec::new();
    let mut errors: Vec<String> = Vec::new();
    let mut unexpected = 0usize;
    let mut matrix = None;
    // Picard 3.5.0 accumulates this over every comparison; 3.4.0 re-derived it from the metrics
    // that survived OUTPUT_ERRORS_ONLY, so a run with only expected results refused itself.
    let mut found_non_zero_lod = false;
    let mut cross = |lhs: &[(IdDetails, Fingerprint)],
                     rhs: &[(IdDetails, Fingerprint)],
                     metrics: &mut Vec<Metric>|
     -> usize {
        let mut unexpected = 0;
        let mut lods = vec![vec![0.0; rhs.len()]; lhs.len()];
        // Every comparison is independent: computed on all cores, then taken in order, with each
        // side's per-block terms worked out once rather than once per pair.
        fn terms(list: &[(IdDetails, Fingerprint)], p_loh: f64) -> Vec<Vec<BlockTerms<'_>>> {
            list.par_iter()
                .map(|(_, fp)| block_terms(fp, p_loh))
                .collect()
        }
        let lterms = terms(lhs, options.loss_of_het_rate);
        // A list crossed with itself shares its terms.
        let own;
        let rterms = if std::ptr::eq(lhs, rhs) {
            &lterms
        } else {
            own = terms(rhs, options.loss_of_het_rate);
            &own
        };
        let all: Vec<Vec<MatchResults>> = lterms
            .par_iter()
            .map(|left| {
                rhs.iter()
                    .zip(rterms)
                    .map(|((_, rfp), right)| {
                        calculate_match_lods(left, rfp, right, options.tumor_aware)
                    })
                    .collect()
            })
            .collect();
        for (row, (lid, _)) in lhs.iter().enumerate() {
            for (col, (rid, _)) in rhs.iter().enumerate() {
                let expected = options.expect_all_groups_to_match
                    || resolve(&lid.sample) == resolve(&rid.sample);
                let results = &all[row][col];
                let v = verdict(expected, results.lod, options.lod_threshold);
                if !options.output_errors_only
                    || v == Verdict::Inconclusive
                    || v.is_expected() == Some(false)
                {
                    metrics.push(Metric {
                        left: lid.clone(),
                        right: rid.clone(),
                        result: v.name(),
                        data_type: by,
                        results: results.clone(),
                    });
                }
                if v.is_expected() == Some(false) {
                    unexpected += 1;
                }
                if results.lod != 0.0 {
                    found_non_zero_lod = true;
                }
                lods[row][col] = results.lod;
            }
        }
        if options.matrix_output.is_some() {
            matrix = Some((
                lhs.iter()
                    .map(|(d, _)| d.group.clone().unwrap_or_default())
                    .collect(),
                rhs.iter()
                    .map(|(d, _)| d.group.clone().unwrap_or_default())
                    .collect(),
                lods,
            ));
        }
        unexpected
    };
    if options.second_inputs.is_empty() {
        // One list against itself: merged once.
        let lhs = merge_by(first, by);
        unexpected += cross(&lhs, &lhs, &mut metrics);
    } else {
        let mut second = fingerprint_files_inserted(
            &options.second_inputs,
            &map,
            options,
            &second_index,
            &mut random,
        )?;
        if let Some(path) = &options.second_input_sample_map {
            second = remap_samples(second, path, "SECOND_INPUT_SAMPLE_MAP")?;
        }
        let second = hashed(second);
        if options.check_all_others {
            let lhs = merge_by(first, by);
            let rhs = merge_by(second, by);
            unexpected += cross(&lhs, &rhs, &mut metrics);
        } else {
            // `checkFingerprintsBySample`.
            let lhs = merge_by(first, DataType::Sample);
            let rhs = merge_by(second, DataType::Sample);
            let keyed = |list: &Vec<(IdDetails, Fingerprint)>| -> Vec<String> {
                java_hash_order(
                    list.iter()
                        .map(|(d, _)| {
                            let g = d.group.clone().unwrap_or_default();
                            (string_hash_code(&g), g)
                        })
                        .collect(),
                )
            };
            let mut samples = keyed(&lhs);
            for s in keyed(&rhs) {
                if !samples.contains(&s) {
                    samples.push(s);
                }
            }
            for sample in samples {
                let l = lhs
                    .iter()
                    .find(|(d, _)| d.group.as_deref() == Some(&sample));
                let r = rhs
                    .iter()
                    .find(|(d, _)| d.group.as_deref() == Some(&sample));
                let (Some((lid, lfp)), Some((rid, rfp))) = (l, r) else {
                    errors.push(format!(
                        "sample {sample} is missing from {} group",
                        if l.is_none() { "LEFT" } else { "RIGHT" }
                    ));
                    unexpected += 1;
                    continue;
                };
                if lfp.blocks.is_empty() || rfp.blocks.is_empty() {
                    errors.push(format!("sample {sample} from {} group was not fingerprinted.  Probably there are no reads/variants at fingerprinting sites.", if lfp.blocks.is_empty() { "LEFT" } else { "RIGHT" }));
                    unexpected += 1;
                }
                let results = calculate_match_results(
                    &map,
                    lfp,
                    rfp,
                    options.loss_of_het_rate,
                    false,
                    options.tumor_aware,
                );
                let v = verdict(true, results.lod, options.lod_threshold);
                // Picard 3.5.0 leaves INCONCLUSIVE out here; 3.4.0 unboxed its null and threw.
                if !options.output_errors_only || v.is_expected() == Some(false) {
                    metrics.push(Metric {
                        left: lid.clone(),
                        right: rid.clone(),
                        result: v.name(),
                        data_type: DataType::Sample,
                        results: results.clone(),
                    });
                }
                if v.is_expected() == Some(false) {
                    unexpected += 1;
                }
                if results.lod == 0.0 {
                    errors.push("LOD score of zero found when checking sample fingerprints.  Probably there are no reads/variants at fingerprinting sites for one of the samples".to_string());
                    unexpected += 1;
                } else {
                    found_non_zero_lod = true;
                }
            }
        }
    }
    Ok(Outcome {
        metrics,
        matrix,
        unexpected,
        errors,
        found_non_zero_lod,
    })
}

/// `NumberFormat.getInstance()` with at most four fraction digits, as `writeMatrix` uses it.
pub fn matrix_number(value: f64) -> String {
    let text = format!("{value:.4}");
    let (sign, digits) = match text.strip_prefix('-') {
        Some(rest) => ("-", rest.to_string()),
        None => ("", text),
    };
    let (int, frac) = digits.split_once('.').unwrap_or((&digits, ""));
    let frac = frac.trim_end_matches('0');
    let mut grouped = String::new();
    for (i, c) in int.chars().enumerate() {
        if i > 0 && (int.len() - i) % 3 == 0 {
            grouped.push(',');
        }
        grouped.push(c);
    }
    if frac.is_empty() {
        format!("{sign}{grouped}")
    } else {
        format!("{sign}{grouped}.{frac}")
    }
}

/// `writeMatrix`.
pub fn matrix_text(by: DataType, rows: &[String], cols: &[String], lods: &[Vec<f64>]) -> String {
    let mut out = String::from(by.name());
    for c in cols {
        out.push('\t');
        out.push_str(c);
    }
    out.push('\n');
    for (r, key) in rows.iter().enumerate() {
        out.push_str(key);
        for lod in &lods[r] {
            out.push('\t');
            out.push_str(&matrix_number(*lod));
        }
        out.push('\n');
    }
    out
}

/// The `CrosscheckMetric` columns, in `getFields()` order.
const COLUMNS: &[&str] = &[
    "LEFT_GROUP_VALUE",
    "RIGHT_GROUP_VALUE",
    "RESULT",
    "DATA_TYPE",
    "LOD_SCORE",
    "LOD_SCORE_TUMOR_NORMAL",
    "LOD_SCORE_NORMAL_TUMOR",
    "LEFT_RUN_BARCODE",
    "LEFT_LANE",
    "LEFT_MOLECULAR_BARCODE_SEQUENCE",
    "LEFT_LIBRARY",
    "LEFT_SAMPLE",
    "LEFT_FILE",
    "RIGHT_RUN_BARCODE",
    "RIGHT_LANE",
    "RIGHT_MOLECULAR_BARCODE_SEQUENCE",
    "RIGHT_LIBRARY",
    "RIGHT_SAMPLE",
    "RIGHT_FILE",
];

impl htsjdk_metrics::file::MetricBean for Metric {
    fn class_name(&self) -> &str {
        "picard.fingerprint.CrosscheckMetric"
    }
    fn columns(&self) -> &[&'static str] {
        COLUMNS
    }
    fn values(&self) -> Vec<htsjdk_metrics::file::Value> {
        use htsjdk_metrics::file::Value;
        let s = |v: &Option<String>| v.clone().map_or(Value::Null, Value::Str);
        let i = |v: &Option<i32>| v.map_or(Value::Null, |n| Value::Long(i64::from(n)));
        vec![
            s(&self.left.group),
            s(&self.right.group),
            Value::Str(self.result.to_string()),
            Value::Str(self.data_type.name().to_string()),
            Value::Double(self.results.lod),
            Value::Double(self.results.lod_tn),
            Value::Double(self.results.lod_nt),
            s(&self.left.run_barcode),
            i(&self.left.run_lane),
            s(&self.left.molecular_barcode),
            s(&self.left.library),
            s(&self.left.sample),
            s(&self.left.file),
            s(&self.right.run_barcode),
            i(&self.right.run_lane),
            s(&self.right.molecular_barcode),
            s(&self.right.library),
            s(&self.right.sample),
            s(&self.right.file),
        ]
    }
}

/// The end of `doWork`: refuse a run with nothing but zeroes, write the table and the matrix,
/// and the exit code.
pub fn write_outcome(options: &Options, outcome: &Outcome) -> i32 {
    for e in &outcome.errors {
        crate::vcf_io::log_error("CrosscheckFingerprints", e);
    }
    if !outcome.found_non_zero_lod {
        crate::vcf_io::log_error(
            "CrosscheckFingerprints",
            "No non-zero results found. This is likely an error. Probable cause: there are no reads or variants at fingerprinting sites ",
        );
        return options.exit_code_when_no_valid_checks;
    }
    let mut file = htsjdk_metrics::file::MetricsFile::new();
    for header in crate::command_line::default_headers(&options.tool) {
        file.add_header(&header);
    }
    for m in &outcome.metrics {
        file.add_metric(m);
    }
    let text = file.write();
    match &options.output {
        Some(path) => {
            if let Err(e) = std::fs::write(path, &text) {
                crate::metrics_cli::thrown(&format!("htsjdk.samtools.SAMException: {e}"));
            }
        }
        None => print!("{text}"),
    }
    if let (Some(path), Some((rows, cols, lods))) = (&options.matrix_output, &outcome.matrix) {
        let by = if !options.second_inputs.is_empty() && !options.check_all_others {
            DataType::Sample
        } else {
            options.crosscheck_by
        };
        if let Err(e) = std::fs::write(path, matrix_text(by, rows, cols, lods)) {
            crate::metrics_cli::thrown(&format!("java.lang.RuntimeException: {e}"));
        }
    }
    if outcome.unexpected > 0 {
        options.exit_code_when_mismatch
    } else {
        0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matrix_numbers_are_grouped_and_trimmed() {
        assert_eq!(matrix_number(1.33714), "1.3371");
        assert_eq!(matrix_number(-6.09551), "-6.0955");
        assert_eq!(matrix_number(2.5), "2.5");
        assert_eq!(matrix_number(1234.0), "1,234");
    }

    /// Picard 3.5.0's own maps for CrosscheckFingerprints over a 100-sample VCF (`fp_many.vcf`,
    /// CROSSCHECK_BY=SAMPLE), dumped stage by stage from picard.jar: `fingerprintVcf`, then the
    /// `ConcurrentHashMap` of `fingerprintFiles`, `capFingerprints`, and `mergeFingerprintsBy`.
    /// Samples are `s` and the number; the order hangs on the file's URI, which is in the hash.
    const PICARD_VCF: &str = "070 071 072 073 074 075 076 077 078 079 080 081 082 083 084 085 086 087 000 088 001 089 002 003 004 005 006 050 051 052 053 054 055 056 057 058 059 060 061 062 063 064 065 066 067 068 069 029 030 031 032 033 034 035 036 037 038 039 040 041 042 043 044 045 046 047 048 049 007 008 009 090 091 092 093 094 095 096 097 010 098 011 099 012 013 014 015 016 017 018 019 020 021 022 023 024 025 026 027 028";
    const PICARD_CHM: &str = "070 071 072 073 074 075 076 077 078 079 080 081 082 083 084 085 086 087 088 089 050 051 052 053 054 055 056 057 058 059 060 061 062 063 064 065 066 067 068 069 029 030 031 032 033 034 035 036 037 038 039 040 041 042 043 044 045 046 047 048 049 007 008 009 010 011 012 013 014 015 016 017 018 019 020 021 022 023 024 025 026 027 028 000 001 002 003 004 005 006 090 091 092 093 094 095 096 097 098 099";
    const PICARD_CAP: &str = "070 071 072 073 074 075 076 077 078 079 080 081 082 083 084 085 086 087 088 000 089 001 002 003 004 005 006 050 051 052 053 054 055 056 057 058 059 060 061 062 063 064 065 066 067 068 069 029 030 031 032 033 034 035 036 037 038 039 040 041 042 043 044 045 046 047 048 049 007 008 009 090 091 092 093 094 095 096 097 010 098 011 099 012 013 014 015 016 017 018 019 020 021 022 023 024 025 026 027 028";
    const PICARD_MERGE: &str = "070 071 072 073 074 075 076 077 078 079 080 081 082 083 084 085 086 087 000 088 001 089 002 003 004 005 006 050 051 052 053 054 055 056 057 058 059 060 061 062 063 064 065 066 067 068 069 029 030 031 032 033 034 035 036 037 038 039 040 041 042 043 044 045 046 047 048 049 007 008 009 090 091 092 093 094 095 096 097 098 010 099 011 012 013 014 015 016 017 018 019 020 021 022 023 024 025 026 027 028";

    #[test]
    fn the_map_chain_orders_samples_as_picard_does() {
        let uri = "file:///Users/benjamin/GATK/native-bench/metrics-nb/nonbam/fp_many.vcf";
        let names =
            |order: &str| -> Vec<String> { order.split(' ').map(|n| format!("s{n}")).collect() };
        let entry = |sample: &String| {
            let details = IdDetails {
                sample: Some(sample.clone()),
                file: Some(uri.to_string()),
                ..IdDetails::default()
            };
            (details, Fingerprint::new(Some(sample.clone()), None, None))
        };
        let samples = |entries: &[(IdDetails, Fingerprint)]| -> Vec<String> {
            entries
                .iter()
                .map(|(d, _)| d.sample.clone().unwrap())
                .collect()
        };
        let file: Vec<_> = names(PICARD_VCF)
            .iter()
            .map(|s| {
                let e = entry(s);
                (e.0.hash_code(), e)
            })
            .collect();
        let concurrent = concurrent_hash_order(vec![file], 1, |a, b| a.0.same(&b.0));
        assert_eq!(samples(&concurrent), names(PICARD_CHM));
        let capped = hashed(concurrent);
        assert_eq!(samples(&capped), names(PICARD_CAP));
        let merged = merge_by(capped, DataType::Sample);
        assert_eq!(samples(&merged), names(PICARD_MERGE));
    }

    #[test]
    fn merged_groups_tie_in_a_bin_as_grouping_by_leaves_them() {
        // "s010" and "s098" hash 256 apart, so they share a bin, as their details do. Picard 3.5.0
        // writes s098 first for a file that lists s010 first (CrosscheckFingerprints, fp_many.vcf).
        let entry = |sample: &str| {
            let details = IdDetails {
                sample: Some(sample.to_string()),
                file: Some("file:///x.vcf".to_string()),
                ..IdDetails::default()
            };
            (
                details,
                Fingerprint::new(Some(sample.to_string()), None, None),
            )
        };
        let merged = merge_by(vec![entry("s010"), entry("s098")], DataType::Sample);
        let samples: Vec<_> = merged.iter().map(|(d, _)| d.sample.as_deref()).collect();
        assert_eq!(samples, [Some("s098"), Some("s010")]);
    }

    const JAVA_ONE: [u32; 4] = [3, 1, 2, 0];
    const JAVA_TWO_SECOND: &[(u32, i32)] = &[
        (1, 17),
        (3, 49),
        (4, 65),
        (5, 2),
        (6, 34),
        (7, 66),
        (8, 5),
        (9, 6),
        (10, 7),
        (11, 8),
    ];
    const JAVA_TWO: [u32; 12] = [0, 2, 4, 5, 6, 7, 8, 9, 10, 11, 1, 3];

    #[test]
    fn a_concurrent_map_iterates_as_java_17s_does() {
        // Orders printed by JDK 17's `ConcurrentHashMap` for these `putAll`s (key id, hash).
        let run = |capacity: usize, files: &[&[(u32, i32)]]| -> Vec<u32> {
            let files = files
                .iter()
                .map(|f| f.iter().map(|&(id, h)| (h, id)).collect())
                .collect();
            concurrent_hash_order(files, capacity, |a, b| a == b)
        };
        // One `putAll` presizes a fresh table past its need: four entries land in a table of 16,
        // not 8, so 3 and 11 stay apart.
        assert_eq!(run(1, &[&[(0, 11), (1, 3), (2, 19), (3, 1)]]), JAVA_ONE);
        // A second, larger `putAll` resizes the table, reversing the moved head of each bin; a key
        // put again keeps its place.
        assert_eq!(
            run(2, &[&[(0, 1), (1, 17), (2, 33)], JAVA_TWO_SECOND]),
            JAVA_TWO
        );
    }
}
