//! `CollectVariantCallingMetrics` as a runnable binary: the covering array's port side.
//!
//! Ports `picard.vcf.CollectVariantCallingMetrics.doWork` and
//! `picard.vcf.CallingMetricAccumulator` at tag 3.4.0. Which variant reaches which counter, and
//! the columns the counters produce, live in `picard_analysis::collect_variant_calling_metrics`.
//!
//! The tool writes two files from one prefix: a summary row for the file, and a detail row per
//! sample. They are not each other's sums. The summary counts a site ONCE however many samples
//! carry it, and a detail row counts it only for a sample whose call is not homozygous reference.
//!
//! Three things decide what is counted at all. `TARGET_INTERVALS` restricts the sites, and the
//! dbSNP membership is built over those same intervals. A site where every call is homozygous
//! reference is excluded before any counter is touched. And a FILTERED site increments its
//! filtered column and nothing else.
//!
//! The dbSNP answer is two answers: a bitset of SNP sites and another of indel sites, each asked
//! for the site's own type.

use htsjdk_metrics::file::{MetricBean, MetricsFile, Value};
use htsjdk_vcf::variant::VariantContext;
use picard_analysis::args::arg;
use picard_analysis::collect_variant_calling_metrics::{
    accumulate_detail, accumulate_site, file_names, variant_type, Call, Counts, HiddenCounts, Site,
    VariantType,
};
use picard_analysis::java_hash_map::string_hash_code;
use picard_analysis::overlap::{PositionSet, Spans};
use picard_analysis::vcf_io::{die, fail_all, header_dictionary, VcfReader};

/// One interval of an interval list, uniqued the way `IntervalList.uniqued` does.
struct Interval {
    contig: String,
    start: i64,
    end: i64,
}

fn read_intervals(text: &str) -> Vec<Interval> {
    let mut contigs: Vec<String> = Vec::new();
    let mut intervals: Vec<Interval> = Vec::new();
    for line in text.lines() {
        if let Some(rest) = line.strip_prefix("@SQ\t") {
            if let Some(name) = rest.split('\t').find_map(|f| f.strip_prefix("SN:")) {
                contigs.push(name.to_string());
            }
            continue;
        }
        if line.starts_with('@') || line.is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 3 {
            continue;
        }
        intervals.push(Interval {
            contig: fields[0].to_string(),
            start: fields[1].parse().unwrap_or(0),
            end: fields[2].parse().unwrap_or(0),
        });
    }
    let order = |contig: &str| {
        contigs
            .iter()
            .position(|name| name == contig)
            .unwrap_or(usize::MAX)
    };
    intervals.sort_by(|a, b| {
        order(&a.contig)
            .cmp(&order(&b.contig))
            .then(a.start.cmp(&b.start))
            .then(a.end.cmp(&b.end))
    });
    let mut merged: Vec<Interval> = Vec::new();
    for interval in intervals {
        match merged.last_mut() {
            Some(last) if last.contig == interval.contig && interval.start <= last.end + 1 => {
                last.end = last.end.max(interval.end);
            }
            _ => merged.push(interval),
        }
    }
    merged
}

/// A decoded record's reference and alternates, a symbolic alternate as written (`<DEL>`) so its
/// type can be told, and a `.` ALT dropped.
fn alleles_of(record: &VariantContext) -> (String, Vec<String>) {
    let reference = record
        .alleles
        .iter()
        .find(|allele| allele.is_reference())
        .map(|allele| allele.base_string())
        .unwrap_or_default();
    let alternates = record
        .alleles
        .iter()
        .filter(|allele| !allele.is_reference() && !allele.is_no_call())
        .map(|allele| {
            if allele.is_symbolic() {
                allele.display_string()
            } else {
                allele.base_string()
            }
        })
        .collect();
    (reference, alternates)
}

fn site_of(
    record: &VariantContext,
    samples: &[String],
    snps: &PositionSet,
    indels: &PositionSet,
) -> Site {
    let (reference, alternates) = alleles_of(record);
    let index_of = |allele: &htsjdk_vcf::allele::Allele| -> usize {
        record
            .alleles
            .iter()
            .position(|other| other == allele)
            .unwrap_or(0)
    };
    let calls = samples
        .iter()
        .map(|sample| {
            let genotype = record
                .genotypes
                .iter()
                .find(|genotype| genotype.sample_name == *sample);
            match genotype {
                None => Call {
                    alleles: vec![None],
                    gq: -1,
                    allele_depths: None,
                },
                Some(genotype) => Call {
                    alleles: genotype
                        .alleles
                        .iter()
                        .map(|allele| (!allele.is_no_call()).then(|| index_of(allele)))
                        .collect(),
                    gq: genotype.gq.unwrap_or(-1),
                    allele_depths: genotype.ad.clone(),
                },
            }
        })
        .collect();
    Site {
        reference,
        alternates,
        filtered: record.filters.as_ref().is_some_and(|f| !f.is_empty()),
        in_db_snp_snps: snps.contains(&record.contig, record.start),
        in_db_snp_indels: indels.contains(&record.contig, record.start),
        calls,
    }
}

/// The twenty columns every row carries, and the five a detail row carries first.
const SUMMARY_COLUMNS: [&str; 20] = [
    "TOTAL_SNPS",
    "NUM_IN_DB_SNP",
    "NOVEL_SNPS",
    "FILTERED_SNPS",
    "PCT_DBSNP",
    "DBSNP_TITV",
    "NOVEL_TITV",
    "TOTAL_INDELS",
    "NOVEL_INDELS",
    "FILTERED_INDELS",
    "PCT_DBSNP_INDELS",
    "NUM_IN_DB_SNP_INDELS",
    "DBSNP_INS_DEL_RATIO",
    "NOVEL_INS_DEL_RATIO",
    "TOTAL_MULTIALLELIC_SNPS",
    "NUM_IN_DB_SNP_MULTIALLELIC",
    "TOTAL_COMPLEX_INDELS",
    "NUM_IN_DB_SNP_COMPLEX_INDELS",
    "SNP_REFERENCE_BIAS",
    "NUM_SINGLETONS",
];

const DETAIL_COLUMNS: [&str; 25] = [
    "SAMPLE_ALIAS",
    "HET_HOMVAR_RATIO",
    "PCT_GQ0_VARIANTS",
    "TOTAL_GQ0_VARIANTS",
    "TOTAL_HET_DEPTH",
    "TOTAL_SNPS",
    "NUM_IN_DB_SNP",
    "NOVEL_SNPS",
    "FILTERED_SNPS",
    "PCT_DBSNP",
    "DBSNP_TITV",
    "NOVEL_TITV",
    "TOTAL_INDELS",
    "NOVEL_INDELS",
    "FILTERED_INDELS",
    "PCT_DBSNP_INDELS",
    "NUM_IN_DB_SNP_INDELS",
    "DBSNP_INS_DEL_RATIO",
    "NOVEL_INS_DEL_RATIO",
    "TOTAL_MULTIALLELIC_SNPS",
    "NUM_IN_DB_SNP_MULTIALLELIC",
    "TOTAL_COMPLEX_INDELS",
    "NUM_IN_DB_SNP_COMPLEX_INDELS",
    "SNP_REFERENCE_BIAS",
    "NUM_SINGLETONS",
];

/// `calculateDerivedFields`, which is where the ratios come from -- and which does NOT guard its
/// divisions: a file with no known SNPs writes `?` for `PCT_DBSNP`, and the TI/TV ratios stay at
/// zero rather than becoming NaN because they are only assigned when the denominator is positive.
fn summary_values(counts: &Counts, hidden: &HiddenCounts) -> Vec<Value> {
    let novel_snps = counts.total_snps - counts.num_in_db_snp;
    let novel_indels = counts.total_indels - counts.num_in_db_snp_indels;
    let db_snp_titv = if hidden_transversions(counts, true) > 0 {
        counts.db_snp_transitions as f64 / counts.db_snp_transversions as f64
    } else {
        0.0
    };
    let novel_titv = if hidden_transversions(counts, false) > 0 {
        counts.novel_transitions as f64 / counts.novel_transversions as f64
    } else {
        0.0
    };
    let db_snp_ins_del = if hidden.db_snp_deletions > 0 {
        hidden.db_snp_insertions as f64 / hidden.db_snp_deletions as f64
    } else {
        0.0
    };
    let novel_ins_del = if hidden.novel_deletions > 0 {
        hidden.novel_insertions as f64 / hidden.novel_deletions as f64
    } else {
        0.0
    };
    vec![
        Value::Long(counts.total_snps),
        Value::Long(counts.num_in_db_snp),
        Value::Long(novel_snps),
        Value::Long(counts.filtered_snps),
        // PCT_DBSNP is a FLOAT in the reference, which is why it prints six digits of a float's
        // precision rather than a double's.
        Value::Double(f64::from(
            counts.num_in_db_snp as f32 / counts.total_snps as f32,
        )),
        Value::Double(db_snp_titv),
        Value::Double(novel_titv),
        Value::Long(counts.total_indels),
        Value::Long(novel_indels),
        Value::Long(counts.filtered_indels),
        Value::Double(f64::from(
            counts.num_in_db_snp_indels as f32 / counts.total_indels as f32,
        )),
        Value::Long(counts.num_in_db_snp_indels),
        Value::Double(db_snp_ins_del),
        Value::Double(novel_ins_del),
        Value::Long(counts.total_multiallelic_snps),
        Value::Long(counts.num_in_db_snp_multiallelic),
        Value::Long(hidden.total_complex_indels),
        Value::Long(hidden.num_in_db_snp_complex_indels),
        Value::Double(
            hidden.reference_allele_observations as f64
                / (hidden.reference_allele_observations + hidden.alternate_allele_observations)
                    as f64,
        ),
        Value::Long(counts.num_singletons),
    ]
}

fn hidden_transversions(counts: &Counts, known: bool) -> i64 {
    if known {
        counts.db_snp_transversions
    } else {
        counts.novel_transversions
    }
}

struct SummaryRow(Counts, HiddenCounts);

impl MetricBean for SummaryRow {
    fn class_name(&self) -> &str {
        "picard.vcf.CollectVariantCallingMetrics$VariantCallingSummaryMetrics"
    }
    fn columns(&self) -> &[&'static str] {
        &SUMMARY_COLUMNS
    }
    fn values(&self) -> Vec<Value> {
        summary_values(&self.0, &self.1)
    }
}

struct DetailRow {
    sample: String,
    counts: Counts,
    hidden: HiddenCounts,
}

impl MetricBean for DetailRow {
    fn class_name(&self) -> &str {
        "picard.vcf.CollectVariantCallingMetrics$VariantCallingDetailMetrics"
    }
    fn columns(&self) -> &[&'static str] {
        &DETAIL_COLUMNS
    }
    fn values(&self) -> Vec<Value> {
        let hets = self.hidden.number_of_hets;
        let hom_var = self.hidden.number_of_hom_var;
        let mut out = vec![
            Value::Str(self.sample.clone()),
            Value::Double(hets as f64 / hom_var as f64),
            Value::Double(self.hidden.total_gq0_variants as f64 / (hets + hom_var) as f64),
            Value::Long(self.hidden.total_gq0_variants),
            Value::Long(
                self.hidden.reference_allele_observations
                    + self.hidden.alternate_allele_observations,
            ),
        ];
        out.extend(summary_values(&self.counts, &self.hidden));
        out
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    picard_analysis::argument_check::check("CollectVariantCallingMetrics");
    picard_analysis::output::install();
    let args: Vec<String> = picard_analysis::args::process().into_iter().collect();
    let input = arg(&args, "INPUT=")
        .or_else(|| arg(&args, "I="))
        .ok_or("INPUT= is required")?;
    let dbsnp = arg(&args, "DBSNP=").ok_or("DBSNP= is required")?;
    let output = arg(&args, "OUTPUT=")
        .or_else(|| arg(&args, "O="))
        .ok_or("OUTPUT= is required")?;

    if let Some(stringency) = arg(&args, "VALIDATION_STRINGENCY=") {
        if !matches!(stringency.as_str(), "STRICT" | "LENIENT" | "SILENT") {
            return Err(format!("unknown VALIDATION_STRINGENCY: {stringency}").into());
        }
    }
    // `VariantProcessor` reads the input by interval, so it opens it requiring an index; a VCF
    // without one is refused before a record is read.
    if !std::path::Path::new(&format!("{input}.idx")).exists()
        && !std::path::Path::new(&format!("{input}.tbi")).exists()
    {
        eprintln!(
            "Exception in thread \"main\" htsjdk.tribble.TribbleException: An index is required, but none found with file ending .idx, for input source: {}",
            picard_analysis::fingerprint::file_uri(&input)
        );
        std::process::exit(1);
    }
    if arg(&args, "GVCF_INPUT=").is_some_and(|v| picard_analysis::args::is_true(&v)) {
        // `GvcfMetricAccumulator.setup` refuses a file with more than one sample, and the message
        // is the tool's answer for those rows.
        let mut vcf = VcfReader::open(&input).unwrap_or_else(|e| die(&e));
        let samples = vcf.file.header.samples.len();
        if samples != 1 {
            vcf.fail(&format!(
                "java.lang.IllegalArgumentException: Expected to have exactly 1 sample in a GVCF, found {samples}"
            ));
        }
    }

    // Both files are streamed, the input after the known sites it is measured against, and a
    // failure is the one reading them whole in that order gave: the input's first.
    let mut vcf = VcfReader::open(&input).unwrap_or_else(|e| die(&e));
    let mut known =
        VcfReader::open(&dbsnp).unwrap_or_else(|e| fail_all(std::slice::from_mut(&mut vcf), &e));
    let intervals = match arg(&args, "TARGET_INTERVALS=") {
        None => Vec::new(),
        Some(path) => match std::fs::read_to_string(path) {
            Ok(text) => read_intervals(&text),
            Err(e) => {
                vcf.check().unwrap_or_else(|read| die(&read));
                known.check().unwrap_or_else(|read| die(&read));
                return Err(e.into());
            }
        },
    };

    // `DbSnpBitSetUtil.loadVcf` asserts the dbSNP's contigs are the dictionary's (the
    // SEQUENCE_DICTIONARY's when one is given, else the INPUT's) before it reads a site; a VCF
    // with no contig lines has no dictionary to disagree with.
    let dictionary = match arg(&args, "SEQUENCE_DICTIONARY=").filter(|v| v != "null") {
        Some(path) => picard_analysis::vcf_io::extract_dictionary(&path)
            .unwrap_or_else(|e| die(&format!("{e}"))),
        None => header_dictionary(&vcf.file.header),
    };
    if let (Some(theirs), Some(ours)) = (header_dictionary(&known.file.header), dictionary) {
        let same = theirs.len() == ours.len()
            && theirs
                .iter()
                .zip(&ours)
                .all(|(a, b)| picard_analysis::vcf_io::is_same_sequence(a, b));
        if !same {
            die(&format!(
                "picard.PicardException: Sequence dictionary for (DBSNP: {dbsnp}) does not match \
                 sequence dictionary for (INPUT)"
            ));
        }
    }

    // `createSnpAndIndelBitSets`: one set of SNP sites and one of indel sites, over the intervals.
    // A record sets every position from its start to its end, and only a SNP or an INDEL sets
    // anything: an MNP, a mixed or a symbolic record is in neither set.
    let targets = Spans::new(intervals.iter().map(|i| (i.contig.clone(), i.start, i.end)));
    let within = |r: &VariantContext| targets.overlaps(r.contig.as_str(), r.start, r.stop);
    let mut snp_sites = PositionSet::default();
    let mut indel_sites = PositionSet::default();
    while let Some(record) = known.try_next() {
        let record = &record
            .unwrap_or_else(|e| fail_all(std::slice::from_mut(&mut vcf), &e))
            .variant;
        if !intervals.is_empty() && !within(record) {
            continue;
        }
        // `kv.isSNP()` or `kv.isIndel()`, every position from start to end; the rest are in neither.
        let (reference, alternates) = alleles_of(record);
        let sites = match variant_type(&reference, &alternates) {
            VariantType::Snp => &mut snp_sites,
            VariantType::Indel => &mut indel_sites,
            _ => continue,
        };
        sites.set_range(&record.contig, record.start, record.stop);
    }

    let samples = vcf.file.header.samples.clone();
    let mut summary = Counts::default();
    let mut summary_hidden = HiddenCounts::default();
    let mut details: Vec<(Counts, HiddenCounts)> =
        samples.iter().map(|_| Default::default()).collect();

    for record in vcf {
        let record = &record.variant;
        if !intervals.is_empty() && !within(record) {
            continue;
        }
        let site = site_of(record, &samples, &snp_sites, &indel_sites);
        if site.is_excluded() {
            continue;
        }
        let singleton = site.singleton_sample();
        accumulate_site(
            &mut summary,
            &mut summary_hidden,
            None,
            &site,
            None,
            singleton.is_some(),
        );
        for (index, call) in site.calls.iter().enumerate() {
            if call.is_hom_ref() {
                continue;
            }
            let (counts, hidden) = &mut details[index];
            accumulate_detail(
                counts,
                hidden,
                &mut summary_hidden,
                &site,
                call,
                singleton == Some(index),
            );
        }
    }

    let (detail_path, summary_path) = file_names(&output);
    let mut summary_file = MetricsFile::new();
    for header in picard_analysis::command_line::default_headers("CollectVariantCallingMetrics") {
        summary_file.add_header(&header);
    }
    summary_file.add_metric(&SummaryRow(summary, summary_hidden));
    std::fs::write(summary_path, summary_file.write())?;

    let mut detail_file = MetricsFile::new();
    for header in picard_analysis::command_line::default_headers("CollectVariantCallingMetrics") {
        detail_file.add_header(&header);
    }
    // The accumulator's sample map is a `HashMap`, so the rows come out in its iteration order.
    let order = picard_analysis::fingerprint::java_hash_order(
        samples
            .iter()
            .enumerate()
            .map(|(index, sample)| (string_hash_code(sample), index))
            .collect(),
    );
    for index in order {
        let sample = &samples[index];
        let (counts, hidden) = details[index].clone();
        detail_file.add_metric(&DetailRow {
            sample: sample.clone(),
            counts,
            hidden,
        });
    }
    std::fs::write(detail_path, detail_file.write())?;
    Ok(())
}
