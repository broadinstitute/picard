//! `UmiAwareMarkDuplicatesWithMateCigar`'s sets: htsjdk's duplicate sets, each cut again by UMI.
//!
//! [`crate::umi_duplicates`] cuts a position's reads by UMI over the sets `MarkDuplicates` cuts.
//! This is the tool as it is built: `SimpleMarkDuplicatesWithMateCigar` driving
//! `UmiAwareDuplicateSetIterator` over htsjdk's `DuplicateSetIterator`, and a good deal of what it
//! answers is in the order things are held in:
//!
//! * a set's records are first sorted and flagged by the tool's own comparator, with the scoring
//!   strategy it was given, and then regrouped by UMI into sets that are sorted and flagged AGAIN
//!   by a default `DuplicateSet`'s comparator, whose own scoring strategy is
//!   `TOTAL_MAPPED_REFERENCE_LENGTH` and which would score by it, except that
//!   `DuplicateScoringStrategy.computeDuplicateScore` stores a record's score on the record the
//!   first time ANY comparator asks, and every record of a set has been asked by the tool's
//!   comparator before the set is regrouped: the second pass sorts by the tool's scores, not its
//!   own. It only ever sets a flag (a set's first record is cleared), so a mate that is not first
//!   keeps what the first pass gave it;
//! * the distinct UMIs of a set are numbered in the order a `HashMap` iterates them, which is
//!   bucket order, and the sets they are joined into come out in the order a `HashMap` keyed by
//!   the union-find root iterates, which for small roots is the roots' own order;
//! * the metrics are kept per library in a `HashMap` filled by `computeIfAbsent`, written in the
//!   order it iterates, and their entropies are summed by `Collectors.summingDouble`, which is a
//!   compensated sum;
//! * the UMI metrics' MEAN_UMI_LENGTH is set from the first UMI without an N the iterator sees
//!   and compared, for every other UMI, against the metrics of ITS library: the second library's
//!   metrics still hold zero, so a file with two libraries throws "UMIs of differing lengths
//!   were found." at the second library's first UMI.
//!
//! Ported from `picard.sam.markduplicates.UmiAwareMarkDuplicatesWithMateCigar`,
//! `UmiAwareDuplicateSetIterator`, `UmiGraph`, `UmiUtil` and `UmiMetrics`, `picard.util.GraphUtils`
//! and htsjdk's `DuplicateSet` and `StringUtil.isWithinHammingDistance` in Picard 3.4.0 and
//! htsjdk 4.2.0.

use std::cmp::Ordering;
use std::collections::{BTreeMap, HashMap, VecDeque};

use htsjdk_metrics::file::{MetricBean, Value};

use crate::duplicate_set::{
    compare, duplicate_sets, library_ids, read_coordinate, track_set, SetMarking,
};
use crate::java_hash_map::JavaHashMap;
use crate::mark_duplicates::{Options, Record, ScoringStrategy, Tally};

/// `UmiUtil.ALLOWED_UMI`: `^[ATCGNatcgn-]*$`.
fn allowed_umi(umi: &str) -> bool {
    umi.bytes().all(|b| b"ATCGNatcgn-".contains(&b))
}

/// What `getStrand` can say of a read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Strand {
    Top,
    Bottom,
    Unknown,
}

/// `UmiUtil.getStrand`.
pub fn strand(record: &Record) -> Result<Strand, String> {
    if record.unmapped() {
        return Ok(Strand::Unknown);
    }
    // `getMateUnmappedFlag` asks a record that is not paired, which htsjdk refuses.
    if !record.paired() {
        return Err(
            "java.lang.IllegalStateException: Inappropriate call if not paired read".to_string(),
        );
    }
    if record.mate_unmapped() {
        return Ok(Strand::Unknown);
    }
    if record.reference_index != record.mate_reference_index {
        let first_before = record.reference_index < record.mate_reference_index;
        return Ok(if record.first_of_pair() == first_before {
            Strand::Top
        } else {
            Strand::Bottom
        });
    }
    let read_five_prime = if record.reverse_strand() {
        record.unclipped_end()
    } else {
        record.unclipped_start()
    };
    let missing = || {
        format!(
            "htsjdk.samtools.SAMException: Mate CIGAR (Tag MC) not found: {}",
            record.name
        )
    };
    let mate_five_prime = if record.mate_reverse_strand() {
        record.mate_unclipped_end().ok_or_else(missing)?
    } else {
        record.mate_unclipped_start().ok_or_else(missing)?
    };
    Ok(
        if record.first_of_pair() == (read_five_prime <= mate_five_prime) {
            Strand::Top
        } else {
            Strand::Bottom
        },
    )
}

/// `UmiUtil.getTopStrandNormalizedUmi`, for a record that has a UMI.
pub fn normalized_umi(record: &Record, umi: &str, duplex: bool) -> Result<String, String> {
    if !allowed_umi(umi) {
        return Err(
            "picard.PicardException: UMI found with illegal characters.  UMIs must match the \
             regular expression ^[ATCGNatcgn-]*$."
                .to_string(),
        );
    }
    if !duplex {
        return Ok(umi.to_string());
    }
    // `String.split("-")` drops trailing empty strings.
    let mut parts: Vec<&str> = umi.split('-').collect();
    while parts.last() == Some(&"") {
        parts.pop();
    }
    if parts.len() != 2 {
        return Err(format!(
            "picard.PicardException: Duplex UMIs must be of the form X-Y where X and Y are equal \
             length UMIs, for example AT-GA.  Found UMI, {umi}"
        ));
    }
    Ok(match strand(record)? {
        Strand::Bottom => format!("{}-{}", parts[1], parts[0]),
        _ => umi.to_string(),
    })
}

/// `UmiUtil.getUmiLength`: the length with the dashes taken out.
fn umi_length(umi: &str) -> usize {
    umi.len() - umi.matches('-').count()
}

/// `StringUtil.isWithinHammingDistance`, which refuses strings of different lengths.
fn within_hamming_distance(a: &str, b: &str, max: i32) -> Result<bool, String> {
    if a.len() != b.len() {
        return Err(
            "java.lang.IllegalArgumentException: Attempted to determine if two strings of \
             different length were within a specified edit distance."
                .to_string(),
        );
    }
    let mut measured = 0;
    for (x, y) in a.bytes().zip(b.bytes()) {
        if x != y {
            measured += 1;
            if measured > max {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// `StringUtil.hammingDistance`.
fn hamming_distance(a: &str, b: &str) -> Result<i64, String> {
    if a.len() != b.len() {
        return Err(format!(
            "java.lang.IllegalArgumentException: Attempted to determine Hamming distance of \
             strings with differing lengths. The first string has length {} and the second string \
             has length {}.",
            a.len(),
            b.len()
        ));
    }
    Ok(a.bytes().zip(b.bytes()).filter(|(x, y)| x != y).count() as i64)
}

/// The order a `java.util.HashMap<Integer, _>` iterates keys that were `put` in this order:
/// buckets by `h ^ (h >>> 16)` masked to the table, a bucket in insertion order, the table growing
/// when the size passes three quarters of it.
fn integer_hash_order(first_seen: &[usize]) -> Vec<usize> {
    let mut table: Vec<Vec<usize>> = vec![Vec::new(); 16];
    let mut size = 0;
    for &key in first_seen {
        let h = key as u32;
        let spread = (h ^ (h >> 16)) as usize;
        let index = spread & (table.len() - 1);
        table[index].push(key);
        size += 1;
        if size > table.len() * 3 / 4 {
            let old = table.len();
            let mut grown: Vec<Vec<usize>> = vec![Vec::new(); old * 2];
            for (j, bucket) in table.into_iter().enumerate() {
                for k in bucket {
                    let h = k as u32;
                    let high = ((h ^ (h >> 16)) as usize) & old != 0;
                    grown[if high { j + old } else { j }].push(k);
                }
            }
            table = grown;
        }
    }
    table.into_iter().flatten().collect()
}

/// `Collectors.summingDouble`, JDK 17: Kahan's compensated sum, and the final subtraction.
fn summing_double(values: impl Iterator<Item = f64>) -> f64 {
    let (mut sum, mut compensation, mut simple) = (0.0f64, 0.0f64, 0.0f64);
    for value in values {
        let tmp = value - compensation;
        let velvel = sum + tmp;
        compensation = (velvel - sum) - tmp;
        sum = velvel;
        simple += value;
    }
    let tmp = sum - compensation;
    if tmp.is_nan() && simple.is_infinite() {
        simple
    } else {
        tmp
    }
}

/// `UmiMetrics.effectiveNumberOfBases`: Shannon entropy over a `Histogram`'s bins, in base four.
fn effective_number_of_bases(histogram: &BTreeMap<String, f64>) -> f64 {
    let total: f64 = histogram.values().sum();
    let entropy = summing_double(histogram.values().map(|value| {
        let p = value / total;
        -p * jmath::math::log(p)
    }));
    entropy / jmath::math::log(4.0)
}

/// `UmiMetrics`.
#[derive(Debug, Clone, Default)]
pub struct UmiMetrics {
    pub library: String,
    pub mean_umi_length: f64,
    pub observed_unique_umis: i64,
    pub inferred_unique_umis: i64,
    pub observed_base_errors: i64,
    pub duplicate_sets_ignoring_umi: i64,
    pub duplicate_sets_with_umi: i64,
    pub observed_umi_entropy: f64,
    pub inferred_umi_entropy: f64,
    pub umi_base_qualities: f64,
    pub pct_umi_with_n: f64,
    observed_umis: BTreeMap<String, f64>,
    inferred_umis: BTreeMap<String, f64>,
    observed_umi_bases: i64,
    observed_umi_with_ns: i64,
    total_observed_umis_without_ns: i64,
}

impl UmiMetrics {
    fn new(library: &str) -> Self {
        UmiMetrics {
            library: library.to_string(),
            ..Default::default()
        }
    }

    /// `calculateDerivedFields`.
    fn calculate_derived_fields(&mut self) {
        self.observed_unique_umis = self.observed_umis.len() as i64;
        self.inferred_unique_umis = self.inferred_umis.len() as i64;
        self.pct_umi_with_n = self.observed_umi_with_ns as f64
            / (self.observed_umi_with_ns as f64 + self.total_observed_umis_without_ns as f64);
        self.observed_umi_entropy = effective_number_of_bases(&self.observed_umis);
        self.inferred_umi_entropy = effective_number_of_bases(&self.inferred_umis);
        self.umi_base_qualities = f64::from(
            htsjdk_bam::quality_util::phred_score_from_error_probability(
                self.observed_base_errors as f64 / self.observed_umi_bases as f64,
            ),
        );
    }

    fn add_umi_observation(&mut self, observed: &str, inferred: &str) {
        *self
            .observed_umis
            .entry(observed.to_string())
            .or_insert(0.0) += 1.0;
        *self
            .inferred_umis
            .entry(inferred.to_string())
            .or_insert(0.0) += 1.0;
        self.observed_umi_bases += observed.len() as i64;
        self.total_observed_umis_without_ns += 1;
    }
}

/// What a run decided.
#[derive(Debug, Clone)]
pub struct UmiAwareResult {
    /// The duplicate flag each record ends with.
    pub duplicate: Vec<bool>,
    /// The molecular identifier each record was given, where the tag was named.
    pub molecular_identifier: Vec<Option<String>>,
    /// Records whose (empty) UMI tag was taken off again, under `ALLOW_MISSING_UMIS`.
    pub umi_removed: Vec<bool>,
    /// The sets the iterator yielded, in order, each in the order its records are returned.
    pub sets: Vec<Vec<usize>>,
    /// One row per library, in the order the reference's map iterates them.
    pub metrics: Vec<UmiMetrics>,
}

/// The tool's own arguments.
#[derive(Debug, Clone)]
pub struct UmiAwareOptions {
    pub base: Options,
    pub max_edit_distance_to_join: i32,
    pub molecular_identifier_tag: bool,
    pub allow_missing_umis: bool,
    pub duplex_umi: bool,
}

/// `DuplicateSet.getRecords()` on a set that was filled by `add`: sorted by the comparator, the
/// flags reset, and the representative checked to be first.
fn sort_and_flag(
    set: &[usize],
    representative: usize,
    records: &[Record],
    library_of: &[i32],
    scoring: ScoringStrategy,
    duplicate: &mut [bool],
) -> Result<Vec<usize>, String> {
    let mut sorted = set.to_vec();
    if sorted.len() > 1 {
        sorted.sort_by(|a, b| {
            compare(
                &records[*a],
                &records[*b],
                library_of[*a],
                library_of[*b],
                scoring,
            )
        });
    }
    let name = &records[representative].name;
    for &index in &sorted {
        let record = &records[index];
        if !record.unmapped() && !record.secondary_or_supplementary() && record.name != *name {
            duplicate[index] = true;
        }
    }
    duplicate[sorted[0]] = false;
    if sorted[0] != representative {
        return Err(format!(
            "htsjdk.samtools.SAMException: BUG: the representative was not the first record after \
             sorting.\nFIRST: {}\nSECOND: {}",
            records[sorted[0]].name, records[representative].name
        ));
    }
    Ok(sorted)
}

/// The UMI metrics `run` keeps across sets, filled in the order the sets come.
#[derive(Default)]
pub struct UmiTally {
    /// The metrics map, filled by `computeIfAbsent`.
    metrics_order: JavaHashMap<usize>,
    metrics_index: HashMap<String, usize>,
    metrics: Vec<UmiMetrics>,
    have_we_seen_first_read: bool,
}

impl UmiTally {
    /// One row per library, in the order the reference's map iterates them.
    pub fn finish(mut self) -> Vec<UmiMetrics> {
        for metric in &mut self.metrics {
            metric.calculate_derived_fields();
        }
        self.metrics_order
            .iter()
            .map(|(_, &at)| self.metrics[at].clone())
            .collect()
    }
}

/// What [`mark_sets`] answers per record, indexed as the records it was given.
pub struct SetAnswers {
    pub duplicate: Vec<bool>,
    pub molecular_identifier: Vec<Option<String>>,
    pub umi_removed: Vec<bool>,
    /// The sets the iterator yielded, in order, each in the order its records are returned.
    pub sets: Vec<Vec<usize>>,
}

/// The whole of it. `umis[i]` is record `i`'s UMI tag; `contigs` names the reference sequences.
pub fn run(
    records: &[Record],
    umis: &[Option<String>],
    contigs: &[String],
    options: &UmiAwareOptions,
) -> Result<UmiAwareResult, String> {
    let mut tally = UmiTally::default();
    let answers = mark_sets(records, umis, contigs, options, &mut tally)?;
    Ok(UmiAwareResult {
        duplicate: answers.duplicate,
        molecular_identifier: answers.molecular_identifier,
        umi_removed: answers.umi_removed,
        sets: answers.sets,
        metrics: tally.finish(),
    })
}

/// [`run`] over the duplicate sets `records` hold, the metrics kept in `tally`: the sets of a
/// whole file, or of every position of one (a set never spans two), given in the iterator's order.
pub fn mark_sets(
    records: &[Record],
    umis: &[Option<String>],
    contigs: &[String],
    options: &UmiAwareOptions,
    tally: &mut UmiTally,
) -> Result<SetAnswers, String> {
    let library_of = library_ids(records);
    let mut duplicate: Vec<bool> = records.iter().map(|r| r.flags & 0x400 != 0).collect();
    let mut molecular_identifier: Vec<Option<String>> = vec![None; records.len()];
    let mut umi_removed = vec![false; records.len()];
    let mut inferred: Vec<Option<String>> = vec![None; records.len()];
    let mut out_sets: Vec<Vec<usize>> = Vec::new();
    let UmiTally {
        metrics_order,
        metrics_index,
        metrics,
        have_we_seen_first_read,
    } = tally;

    for original in duplicate_sets(records, &options.base) {
        // `new DuplicateSet(comparator)`: the representative is the first of the sorted set,
        // which `duplicate_sets` already returns, and the flags are set here.
        let representative = original[0];
        let sorted = sort_and_flag(
            &original,
            representative,
            records,
            &library_of,
            options.base.scoring,
            &mut duplicate,
        )?;

        // UmiGraph's constructor: every record needs a UMI.
        let mut umi_of: Vec<String> = Vec::with_capacity(sorted.len());
        for &index in &sorted {
            match &umis[index] {
                Some(umi) => umi_of.push(umi.clone()),
                None if options.allow_missing_umis => umi_of.push(String::new()),
                None => {
                    return Err(format!(
                        "picard.PicardException: Read {} does not contain a UMI with the RX \
                         attribute.",
                        records[index].name
                    ))
                }
            }
        }
        let mut normalized: Vec<String> = Vec::with_capacity(sorted.len());
        for (position, &index) in sorted.iter().enumerate() {
            normalized.push(normalized_umi(
                &records[index],
                &umi_of[position],
                options.duplex_umi,
            )?);
        }

        // `set.getRepresentative().getReadGroup().getLibrary()`, read before the UMIs are joined:
        // `getReadGroup()` is null for a record with no RG tag.
        if records[representative].read_group == -1 {
            return Err("java.lang.NullPointerException: Cannot invoke \
                 \"htsjdk.samtools.SAMReadGroupRecord.getLibrary()\" because the return value of \
                 \"htsjdk.samtools.SAMRecord.getReadGroup()\" is null"
                .to_string());
        }

        // `groupingBy`: a HashMap filled by `computeIfAbsent`, whose key order numbers the UMIs.
        let mut order: JavaHashMap<usize> = JavaHashMap::new();
        let mut distinct: Vec<String> = Vec::new();
        let mut counts: HashMap<String, i64> = HashMap::new();
        for umi in &normalized {
            if !counts.contains_key(umi) {
                distinct.push(umi.clone());
                order.insert_front_if_absent(umi, distinct.len() - 1);
            }
            *counts.entry(umi.clone()).or_insert(0) += 1;
        }
        let umi_list: Vec<String> = order.iter().map(|(_, &at)| distinct[at].clone()).collect();
        let n = umi_list.len();

        // `joinUmisIntoDuplicateSets`: edges between UMIs within the distance, then union-find.
        let mut neighbors: Vec<Vec<usize>> = vec![Vec::new(); n];
        for i in 0..n {
            for j in (i + 1)..n {
                if within_hamming_distance(
                    &umi_list[i],
                    &umi_list[j],
                    options.max_edit_distance_to_join,
                )? {
                    neighbors[i].push(j);
                    neighbors[j].push(i);
                }
            }
        }
        let mut cluster: Vec<usize> = (0..n).collect();
        fn find(grouping: &mut [usize], node: usize) -> usize {
            let mut representative = node;
            while representative != grouping[representative] {
                representative = grouping[representative];
            }
            let mut node = node;
            while node != representative {
                let next = grouping[node];
                grouping[node] = representative;
                node = next;
            }
            representative
        }
        for (i, adjacent) in neighbors.iter().enumerate() {
            for &j in adjacent {
                let rep_j = find(&mut cluster, j);
                let rep_i = find(&mut cluster, i);
                if rep_j != rep_i {
                    cluster[rep_j] = rep_i;
                }
            }
        }
        let mut set_id_of_umi: HashMap<String, usize> = HashMap::new();
        for (i, umi) in umi_list.iter().enumerate() {
            let root = find(&mut cluster, i);
            set_id_of_umi.insert(umi.clone(), root);
        }

        // Records grouped by set id, in the order the HashMap iterates the ids.
        let mut by_id: HashMap<usize, Vec<usize>> = HashMap::new();
        let mut first_seen: Vec<usize> = Vec::new();
        for (position, _) in sorted.iter().enumerate() {
            let id = set_id_of_umi[&normalized[position]];
            if !by_id.contains_key(&id) {
                first_seen.push(id);
            }
            by_id.entry(id).or_default().push(position);
        }
        let iteration = integer_hash_order(&first_seen);

        let library = records[representative].library.to_string();
        if !metrics_index.contains_key(&library) {
            metrics.push(UmiMetrics::new(&library));
            metrics_index.insert(library.clone(), metrics.len() - 1);
            metrics_order.insert_front_if_absent(&library, metrics.len() - 1);
        }
        let metric_at = metrics_index[&library];

        let mut subsets: Vec<Vec<usize>> = Vec::new();
        for id in &iteration {
            let positions = &by_id[id];
            // The assigned UMI: the most frequent without an N, else the one with the fewest Ns.
            let mut max_count = 0i64;
            let mut assigned: Option<String> = None;
            let mut fewest_n: Option<String> = None;
            let mut n_count = 0usize;
            for &position in positions {
                let umi = &normalized[position];
                if umi.contains('N') {
                    let count = umi.matches('N').count();
                    if n_count == 0 || count < n_count {
                        n_count = count;
                        fewest_n = Some(umi.clone());
                    }
                } else if counts[umi] > max_count {
                    max_count = counts[umi];
                    assigned = Some(umi.clone());
                }
            }
            let assigned = assigned.or(fewest_n).unwrap_or_default();

            let mut members: Vec<usize> = Vec::with_capacity(positions.len());
            for &position in positions {
                let index = sorted[position];
                if options.allow_missing_umis && umi_of[position].is_empty() {
                    umi_removed[index] = true;
                } else if options.molecular_identifier_tag {
                    // `getContig()` of an unmapped read is null, which concatenates as "null".
                    let contig = if records[index].reference_index < 0 {
                        "null"
                    } else {
                        contigs
                            .get(records[index].reference_index as usize)
                            .map(String::as_str)
                            .unwrap_or("null")
                    };
                    let record = &records[index];
                    let mut identifier = format!(
                        "{contig}:{}/{assigned}",
                        if record.reverse_strand() {
                            record.alignment_start
                        } else {
                            record.mate_alignment_start
                        }
                    );
                    if options.duplex_umi {
                        match strand(record)? {
                            Strand::Top => identifier.push_str("/A"),
                            Strand::Bottom => identifier.push_str("/B"),
                            Strand::Unknown => {}
                        }
                    }
                    molecular_identifier[index] = Some(identifier);
                }
                inferred[index] = Some(assigned.clone());
                members.push(index);
            }

            // `new DuplicateSet()`: records added one by one, the representative moving to any
            // record the DEFAULT comparator (total mapped reference length) puts first.
            let mut representative_of_subset = members[0];
            for &index in &members[1..] {
                if compare(
                    &records[representative_of_subset],
                    &records[index],
                    library_of[representative_of_subset],
                    library_of[index],
                    options.base.scoring,
                ) == Ordering::Greater
                {
                    representative_of_subset = index;
                }
            }
            let subset = sort_and_flag(
                &members,
                representative_of_subset,
                records,
                &library_of,
                options.base.scoring,
                &mut duplicate,
            )?;
            subsets.push(subset);
        }

        // The statistics, over each subset in turn.
        let position_of: HashMap<usize, usize> = sorted
            .iter()
            .enumerate()
            .map(|(position, &index)| (index, position))
            .collect();
        for subset in &subsets {
            for &index in subset {
                let position = position_of.get(&index).copied().unwrap_or(0);
                if options.allow_missing_umis && umi_of[position].is_empty() {
                    continue; // the tag was taken off, so the UMI reads as null
                }
                let current = &normalized[position];
                let metric = &mut metrics[metric_at];
                if current.contains('N') {
                    metric.observed_umi_with_ns += 1;
                } else {
                    let length = umi_length(current) as f64;
                    if !*have_we_seen_first_read {
                        metric.mean_umi_length = length;
                        *have_we_seen_first_read = true;
                    } else if metric.mean_umi_length != length {
                        return Err(
                            "picard.PicardException: UMIs of differing lengths were found."
                                .to_string(),
                        );
                    }
                    let inferred_umi = inferred[index].clone().unwrap_or_default();
                    metric.observed_base_errors += hamming_distance(current, &inferred_umi)?;
                    metric.add_umi_observation(current, &inferred_umi);
                }
            }
        }
        let metric = &mut metrics[metric_at];
        metric.duplicate_sets_with_umi += subsets.len() as i64;
        metric.duplicate_sets_ignoring_umi += 1;
        out_sets.extend(subsets);
    }

    Ok(SetAnswers {
        duplicate,
        molecular_identifier,
        umi_removed,
        sets: out_sets,
    })
}

/// One record's answer, as the writer needs it.
pub struct Answer {
    pub duplicate: bool,
    pub molecular_identifier: Option<String>,
    pub umi_removed: bool,
    /// Where the reference wrote it: its sets are written one after another, each in its own
    /// order, and the writer's sort keeps that order between records it calls equal.
    pub written: (Bucket, u64),
}

/// `(library rank, reference, read coordinate)`: the duplicate comparator's major keys, which a
/// set never crosses. The reference of an unplaced read sorts last, as it does in htsjdk.
pub type Bucket = (usize, i32, i32);

/// [`run`] over a coordinate-sorted file as it is read, holding a window instead of the file.
///
/// The iterator re-sorts the whole file by the duplicate comparator, whose major keys are the
/// library, the reference and the UNCLIPPED 5' coordinate. A set never crosses one of those
/// [`Bucket`]s, so the sets of one come out whole once every record that could still land in it
/// has been read, and the buckets are taken in key order, which is the iterator's order: what the
/// metrics count and which refusal is thrown first come out as they do over the whole file.
///
/// `reach` bounds how far below its alignment start a record's read coordinate can lie (its
/// leading clip), measured over the file beforehand. `None` takes nothing before the end: the
/// shape for a file whose order or libraries the window cannot follow, which holds the file.
///
/// The window decides a [`decided_alone`] read as it is read, so it counts that read's UMI out
/// of the iterator's order: a caller that gets a refusal back must ask the whole file which
/// refusal comes first.
pub struct UmiWindow<'a, T> {
    contigs: &'a [String],
    options: &'a UmiAwareOptions,
    /// The library names, sorted: a library's rank is its id in the comparator.
    libraries: &'a [String],
    reach: Option<i32>,
    base: usize,
    pending: VecDeque<(T, Option<Answer>)>,
    buckets: BTreeMap<Bucket, Vec<(usize, Record, Option<String>)>>,
    umi_tally: UmiTally,
    tally: Tally,
    tracked: SetMarking,
    written: u64,
}

/// A read the window decides the moment it is read: an unmapped read on the reverse strand,
/// placed beside its mate. Its read coordinate is its alignment END, which htsjdk puts at 0, so the
/// comparator files it at the head of the reference, far behind where it lies. It is a set of its
/// own there: an unmapped read cuts its set off, and the only mapped reads at coordinate 0 point
/// forward, which no reverse read joins. Its answer depends on nothing else, only the order its
/// UMI is counted in does, and that order shows only in which of two refusals is thrown.
pub fn decided_alone(record: &Record) -> bool {
    record.unmapped()
        && record.reverse_strand()
        && record.reference_index >= 0
        && read_coordinate(record) == 0
}

fn reference_key(record: &Record) -> i32 {
    if record.reference_index < 0 {
        i32::MAX
    } else {
        record.reference_index
    }
}

impl<'a, T> UmiWindow<'a, T> {
    pub fn new(
        contigs: &'a [String],
        options: &'a UmiAwareOptions,
        libraries: &'a [String],
        reach: Option<i32>,
    ) -> Self {
        UmiWindow {
            contigs,
            options,
            libraries,
            reach,
            base: 0,
            pending: VecDeque::new(),
            buckets: BTreeMap::new(),
            umi_tally: UmiTally::default(),
            tally: Tally::simple(),
            tracked: SetMarking {
                duplicate: Vec::new(),
                optical: Vec::new(),
                all_sets: Vec::new(),
                optical_sets: Vec::new(),
                non_optical_sets: Vec::new(),
                optical_pairs: Vec::new(),
            },
            written: 0,
        }
    }

    /// How many records are held.
    pub fn held(&self) -> usize {
        self.pending.len()
    }

    /// The next record of the file, with its UMI tag.
    pub fn push(&mut self, record: Record, umi: Option<String>, payload: T) -> Result<(), String> {
        let index = self.base + self.pending.len();
        let rank = self
            .libraries
            .binary_search_by(|name| name.as_str().cmp(&record.library))
            .unwrap_or(0);
        let at = (rank, reference_key(&record), read_coordinate(&record));
        let (reference, start) = (reference_key(&record), record.alignment_start);
        self.pending.push_back((payload, None));
        let Some(reach) = self.reach else {
            self.buckets
                .entry(at)
                .or_default()
                .push((index, record, umi));
            return Ok(());
        };
        if decided_alone(&record) {
            return self.mark(at, vec![(index, record, umi)]);
        }
        self.buckets
            .entry(at)
            .or_default()
            .push((index, record, umi));
        // Every later record lies at or after this one, so its read coordinate is at least
        // `start - reach`; an unplaced read can land anywhere among the unplaced.
        while let Some((&(_, bucket_reference, coordinate), _)) = self.buckets.first_key_value() {
            let behind = bucket_reference < reference
                || (bucket_reference == reference
                    && reference != i32::MAX
                    && i64::from(coordinate) < i64::from(start) - i64::from(reach));
            if !behind {
                break;
            }
            let (at, entries) = self.buckets.pop_first().expect("a first bucket");
            self.mark(at, entries)?;
        }
        Ok(())
    }

    /// End of file: every bucket left.
    pub fn finish(&mut self) -> Result<(), String> {
        while let Some((at, entries)) = self.buckets.pop_first() {
            self.mark(at, entries)?;
        }
        Ok(())
    }

    /// The oldest record, once its bucket has been marked.
    pub fn pop(&mut self) -> Option<(T, Answer)> {
        self.pending.front()?.1.as_ref()?;
        let (payload, answer) = self.pending.pop_front().expect("a front");
        self.base += 1;
        Some((payload, answer.expect("marked")))
    }

    /// The UMI metrics, the duplication metrics and their set-size histograms.
    pub fn into_metrics(
        self,
    ) -> (
        Vec<UmiMetrics>,
        Vec<crate::mark_duplicates::Metrics>,
        SetMarking,
    ) {
        let metrics = self.tally.finish(Some(&self.tracked.optical_pairs));
        (self.umi_tally.finish(), metrics, self.tracked)
    }

    fn mark(
        &mut self,
        at: Bucket,
        entries: Vec<(usize, Record, Option<String>)>,
    ) -> Result<(), String> {
        let mut indices = Vec::with_capacity(entries.len());
        let mut records = Vec::with_capacity(entries.len());
        let mut umis = Vec::with_capacity(entries.len());
        for (index, record, umi) in entries {
            indices.push(index);
            records.push(record);
            umis.push(umi);
        }
        let answers = mark_sets(
            &records,
            &umis,
            self.contigs,
            self.options,
            &mut self.umi_tally,
        )?;
        // The optical flags only feed counters that the per-library optical count replaces, so
        // a set's mates are not looked up.
        let no_mates = HashMap::new();
        self.tracked.optical = vec![false; records.len()];
        for set in answers.sets.iter().filter(|set| !set.is_empty()) {
            track_set(
                set,
                set[0],
                &records,
                &self.options.base,
                &no_mates,
                &mut self.tracked,
            );
        }
        let mut written = vec![0u64; records.len()];
        for &position in answers.sets.iter().flatten() {
            written[position] = self.written;
            self.written += 1;
        }
        let SetAnswers {
            duplicate,
            molecular_identifier,
            umi_removed,
            ..
        } = answers;
        for (position, ((index, molecular_identifier), umi_removed)) in indices
            .into_iter()
            .zip(molecular_identifier)
            .zip(umi_removed)
            .enumerate()
        {
            self.tally.add(
                &records[position],
                &self.options.base,
                duplicate[position],
                false,
            );
            self.pending[index - self.base].1 = Some(Answer {
                duplicate: duplicate[position],
                molecular_identifier,
                umi_removed,
                written: (at, written[position]),
            });
        }
        Ok(())
    }
}

impl MetricBean for UmiMetrics {
    fn class_name(&self) -> &str {
        "picard.sam.markduplicates.UmiMetrics"
    }
    fn columns(&self) -> &[&'static str] {
        &[
            "LIBRARY",
            "MEAN_UMI_LENGTH",
            "OBSERVED_UNIQUE_UMIS",
            "INFERRED_UNIQUE_UMIS",
            "OBSERVED_BASE_ERRORS",
            "DUPLICATE_SETS_IGNORING_UMI",
            "DUPLICATE_SETS_WITH_UMI",
            "OBSERVED_UMI_ENTROPY",
            "INFERRED_UMI_ENTROPY",
            "UMI_BASE_QUALITIES",
            "PCT_UMI_WITH_N",
        ]
    }
    fn values(&self) -> Vec<Value> {
        vec![
            Value::Str(self.library.clone()),
            Value::Double(self.mean_umi_length),
            Value::Long(self.observed_unique_umis),
            Value::Long(self.inferred_unique_umis),
            Value::Long(self.observed_base_errors),
            Value::Long(self.duplicate_sets_ignoring_umi),
            Value::Long(self.duplicate_sets_with_umi),
            Value::Double(self.observed_umi_entropy),
            Value::Double(self.inferred_umi_entropy),
            Value::Double(self.umi_base_qualities),
            Value::Double(self.pct_umi_with_n),
        ]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The window marking a sorted file a position at a time, and deciding its reverse unmapped
    /// reads as they come, answers what the iterator's sort of the whole file answers.
    #[test]
    fn the_window_marks_as_the_whole_file_does() {
        let records = crate::mate_cigar_iterator::tests::piled_up_file(6_000);
        let umis: Vec<Option<String>> = (0..records.len())
            .map(|i| Some(["ACGT", "ACGA", "TTGC", "ACNT"][i % 4].to_string()))
            .collect();
        let options = UmiAwareOptions {
            base: Options {
                assume_mate_cigar: true,
                ..Options::default()
            },
            max_edit_distance_to_join: 1,
            molecular_identifier_tag: true,
            allow_missing_umis: true,
            duplex_umi: false,
        };
        let contigs = vec!["chr1".to_string()];
        let whole = run(&records, &umis, &contigs, &options).expect("marked");
        let duplicates = whole.duplicate.iter().filter(|d| **d).count();
        assert!(duplicates > records.len() / 10, "{duplicates}");
        assert!(records.iter().any(decided_alone));

        let reach = records
            .iter()
            .filter(|r| r.reference_index >= 0 && !decided_alone(r))
            .map(|r| r.alignment_start - read_coordinate(r))
            .max()
            .unwrap_or(0)
            .max(0);
        let libraries = vec!["lib".to_string()];
        let mut window = UmiWindow::new(&contigs, &options, &libraries, Some(reach));
        let (mut answers, mut most) = (Vec::new(), 0);
        for (record, umi) in records.iter().zip(&umis) {
            window
                .push(record.clone(), umi.clone(), ())
                .expect("marked");
            most = most.max(window.held());
            while let Some((_, answer)) = window.pop() {
                answers.push(answer);
            }
        }
        window.finish().expect("marked");
        while let Some((_, answer)) = window.pop() {
            answers.push(answer);
        }
        assert!(
            most * 20 < records.len(),
            "held {most} of {}",
            records.len()
        );
        assert_eq!(answers.len(), records.len());
        for (i, answer) in answers.iter().enumerate() {
            assert_eq!(answer.duplicate, whole.duplicate[i], "record {i}");
            assert_eq!(answer.umi_removed, whole.umi_removed[i], "record {i}");
            assert_eq!(answer.molecular_identifier, whole.molecular_identifier[i]);
        }
        let (metrics, _, _) = window.into_metrics();
        assert_eq!(format!("{metrics:?}"), format!("{:?}", whole.metrics));
    }
}
