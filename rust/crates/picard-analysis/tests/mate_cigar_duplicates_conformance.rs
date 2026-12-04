//! Conformance for the two mate-cigar duplicate markers against Picard 3.4.0.
//!
//! Golden from `tools/matecigardup-conformance/MateCigarDuplicatesDump.java`: eleven inputs
//! through `MarkDuplicatesWithMateCigar`, `SimpleMarkDuplicatesWithMateCigar` and
//! `MarkDuplicates`, so what is compared is the three tools' answers to the same file.
//!
//! # What this suite is for
//!
//!  * **the seven cases where all three agree, which is most of the claim**;
//!  * **a pair with no `MC` being skipped, and the skip removing it from its set so a set of two
//!    marks neither**;
//!  * **the two refusals, each with the exception the reference throws and the wording it throws
//!    it with**;
//!  * **and both tools refusing a queryname-sorted file that `MarkDuplicates` accepts.**

use std::io::Read;

use htsjdk_bam::text_parse::parse_cigar;
use picard_analysis::mark_duplicates::{base_quality_score, mark, Options, Record, Span};
use picard_analysis::mate_cigar_duplicates::{
    mark_with_mate_cigar, simple_mark_with_mate_cigar, MateCigarOptions, Refusal, SortOrder,
};

fn corpus() -> String {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/mate_cigar_duplicates.txt.gz");
    let file = std::fs::File::open(path).expect("the golden");
    let mut text = String::new();
    flate2::read::GzDecoder::new(file)
        .read_to_string(&mut text)
        .expect("the golden decompresses");
    text
}

/// The fixture's one contig, which the refusal renders into the record's description.
fn contigs() -> Vec<String> {
    vec!["chr1".to_string()]
}

fn field(text: &str, kind: &str, case: &str) -> Option<String> {
    let prefix = format!("{kind}\t{case}\t");
    text.lines()
        .find(|line| line.starts_with(&prefix))
        .map(|line| {
            line[prefix.len()..]
                .replace("\\t", "\t")
                .replace("\\n", "\n")
                .replace("\\\\", "\\")
        })
}

fn record(line: &str) -> Record {
    let columns: Vec<&str> = line.split('\t').collect();
    let flags: u16 = columns[1].parse().expect("the flags");
    let tag = |name: &str| -> Option<String> {
        columns
            .iter()
            .skip(11)
            .find(|column| column.starts_with(&format!("{name}:")))
            .map(|column| column.rsplit(':').next().expect("a tag value").to_string())
    };
    Record {
        name: columns[0].to_string(),
        flags,
        reference_index: 0,
        alignment_start: columns[3].parse().expect("the position"),
        span: Span::of(&parse_cigar(columns[5]).expect("the cigar")),
        read_length: if columns[9] == "*" {
            0
        } else {
            columns[9].len() as u32
        },
        base_quality_score: base_quality_score(
            &columns[10]
                .bytes()
                .map(|byte| byte - 33)
                .collect::<Vec<u8>>(),
        ),
        mate_reference_index: if columns[6] == "*" { -1 } else { 0 },
        library: "lib1".into(),
        read_group: 0,
        barcode: None,
        existing_dt: None,
        read_group_id: tag("RG").map(Into::into),
        mate_span: tag("MC").map(|text| Span::of(&parse_cigar(&text).expect("the mate cigar"))),
        mate_alignment_start: columns[7].parse().unwrap_or(0),
    }
}

fn records(text: &str, case: &str) -> Vec<Record> {
    field(text, "sam", case)
        .unwrap_or_else(|| panic!("{case}"))
        .lines()
        .filter(|line| !line.trim().is_empty())
        .map(record)
        .collect()
}

/// The output's records as the golden wrote them: the name and the flags.
fn marked(text: &str, label: &str) -> Option<Vec<(String, u16)>> {
    field(text, "marked", label).map(|body| {
        body.lines()
            .filter(|line| !line.trim().is_empty())
            .map(|line| {
                let columns: Vec<&str> = line.split('\t').collect();
                (
                    columns[0].to_string(),
                    columns[1].parse().expect("the flags"),
                )
            })
            .collect()
    })
}

fn produced(
    records: &[Record],
    marking: &picard_analysis::mark_duplicates::Marking,
) -> Vec<(String, u16)> {
    records
        .iter()
        .enumerate()
        .filter(|(index, _)| marking.written[*index])
        .map(|(index, record)| {
            let mut flags = record.flags & !0x400;
            if marking.duplicate[index] {
                flags |= 0x400;
            }
            (record.name.clone(), flags)
        })
        .collect()
}

/// The cases that need no argument of their own, which is most of them.
const PLAIN: [&str; 7] = [
    "two-pairs",
    "a-soft-clipped-mate",
    "a-soft-clipped-first-end",
    "a-distant-mate",
    "three-singles",
    "optical-duplicates",
    "remove-duplicates",
];

fn options(case: &str) -> Options {
    let mut options = Options::default();
    if case == "remove-duplicates" {
        options.remove_duplicates = true;
    }
    options
}

/// Both tools mark what the reference marked, on every case that reaches them.
#[test]
fn both_tools_mark_what_the_reference_marked() {
    let text = corpus();
    for case in PLAIN {
        let input = records(&text, case);
        let base = options(case);
        let with = mark_with_mate_cigar(
            &input,
            SortOrder::Coordinate,
            &MateCigarOptions {
                base: base.clone(),
                ..MateCigarOptions::default()
            },
        )
        .expect("a coordinate-sorted file");
        let simple = simple_mark_with_mate_cigar(&input, SortOrder::Coordinate, &base, &contigs())
            .expect("a coordinate-sorted file");
        assert_eq!(
            produced(&input, &with),
            marked(&text, &format!("{case}.withmatecigar")).expect("the golden"),
            "{case}"
        );
        assert_eq!(
            produced(&input, &simple),
            marked(&text, &format!("{case}.simple")).expect("the golden"),
            "{case}"
        );
        // And `MarkDuplicates` on the same file, which the golden recorded beside them: reading
        // the mate's cigar changes nothing when both ends are in the file.
        let plain = mark(&input, &base);
        assert_eq!(
            produced(&input, &plain),
            marked(&text, &format!("{case}.markduplicates")).expect("the golden"),
            "{case}"
        );
    }
}

/// A pair with no mate cigar leaves the run, and takes its set's other pair with it.
#[test]
fn a_pair_with_no_mate_cigar_is_skipped() {
    let text = corpus();
    let input = records(&text, "no-mate-cigar");
    let marking = mark_with_mate_cigar(&input, SortOrder::Coordinate, &MateCigarOptions::default())
        .expect("the skip");
    assert_eq!(
        produced(&input, &marking),
        marked(&text, "no-mate-cigar.withmatecigar").expect("the golden")
    );
    // Nothing is marked, where `MarkDuplicates` on the same file marks one pair.
    assert!(marking.duplicate.iter().all(|flag| !flag));
    let plain = mark(&input, &Options::default());
    assert_eq!(plain.duplicate.iter().filter(|flag| **flag).count(), 2);
    // The metrics still examine both pairs, because the writing pass walks the whole file.
    assert_eq!(marking.metrics[0].read_pairs_examined, 2);
    assert_eq!(marking.metrics[0].read_pair_duplicates, 0);
    assert_eq!(marking.metrics[0].estimated_library_size, None);
}

/// The refusals, each with the exception the reference throws and its wording.
#[test]
fn the_refusals_are_the_reference_ones() {
    let text = corpus();
    let input = records(&text, "no-mate-cigar");

    // The skip turned off is a PicardException naming the read.
    let refused = mark_with_mate_cigar(
        &input,
        SortOrder::Coordinate,
        &MateCigarOptions {
            skip_pairs_with_no_mate_cigar: false,
            ..MateCigarOptions::default()
        },
    )
    .expect_err("the refusal");
    let recorded = field(&text, "error", "no-mate-cigar-not-skipped.withmatecigar")
        .expect("the golden's refusal");
    assert_eq!(
        recorded,
        format!("{}:{}", refused.exception(), refused.message())
    );

    // The simple one refuses the same file whatever the skip says, in htsjdk's words -- and those
    // words are the whole RECORD, not the read name, which the port now renders.
    let refused = simple_mark_with_mate_cigar(
        &input,
        SortOrder::Coordinate,
        &Options::default(),
        &contigs(),
    )
    .expect_err("the refusal");
    let recorded = field(&text, "error", "no-mate-cigar.simple").expect("the golden's refusal");
    let Refusal::MateCigarNotFound { index, .. } = refused else {
        panic!("expected MateCigarNotFound, got {refused:?}");
    };
    // The golden records the input too, one SAM line per record; the refusal names one whole.
    let lines = field(&text, "sam", "no-mate-cigar").expect("the input");
    let line = lines
        .lines()
        .nth(index)
        .expect("the named record")
        .to_string();
    let refused = refused.naming_line(|_| line);
    assert_eq!(
        recorded,
        format!("{}:{}", refused.exception(), refused.message())
    );

    // And a queryname-sorted file, which both refuse and `MarkDuplicates` accepts.
    for label in [
        "a-queryname-sorted-file.withmatecigar",
        "a-queryname-sorted-file.simple",
    ] {
        let recorded = field(&text, "error", label).expect("the golden's refusal");
        assert_eq!(
            recorded,
            format!(
                "{}:{}",
                Refusal::NotCoordinateSorted.exception(),
                Refusal::NotCoordinateSorted.message()
            ),
            "{label}"
        );
    }
    let input = records(&text, "a-queryname-sorted-file");
    assert_eq!(
        mark_with_mate_cigar(&input, SortOrder::Queryname, &MateCigarOptions::default()),
        Err(Refusal::NotCoordinateSorted)
    );
    assert_eq!(
        simple_mark_with_mate_cigar(
            &input,
            SortOrder::Queryname,
            &Options::default(),
            &contigs()
        ),
        Err(Refusal::NotCoordinateSorted)
    );
    assert!(marked(&text, "a-queryname-sorted-file.markduplicates").is_some());
}

/// A SAM line with 100 bases, every quality `quality`.
fn line(name: &str, flags: u16, pos: i32, cigar: &str, mate: (&str, i32), quality: char) -> String {
    format!(
        "{name}\t{flags}\tchr1\t{pos}\t60\t{cigar}\t{}\t{}\t0\t{}\t{}",
        mate.0,
        mate.1,
        "A".repeat(100),
        quality.to_string().repeat(100)
    )
}

fn duplicates(input: &[Record]) -> Vec<(String, u16)> {
    let marking = mark_with_mate_cigar(input, SortOrder::Coordinate, &MateCigarOptions::default())
        .expect("a coordinate-sorted file");
    produced(input, &marking)
}

/// `ReadEndsForMateCigar.isPaired` is the paired FLAG: a read whose mate is unmapped, though placed,
/// outranks an unpaired fragment at its 5' end whatever their scores. Both end at 314 on the reverse
/// strand; Picard 3.5.0 marks the better-scoring fragment and keeps the paired read.
#[test]
fn a_read_with_an_unmapped_mate_is_paired_against_a_fragment() {
    let input: Vec<Record> = [
        line("fragment", 16, 215, "100M", ("*", 0), 'I'),
        line("mate-unmapped", 123, 225, "40M10I50M", ("=", 425), '5'),
    ]
    .iter()
    .map(|l| record(l))
    .collect();
    assert_eq!(
        duplicates(&input),
        [
            ("fragment".to_string(), 16 | 0x400),
            ("mate-unmapped".to_string(), 123)
        ]
    );
}

/// A secondary alignment is never marked, but its end drains the window as any mapped read's does:
/// here its unclipped end, 18594, is more than the 200-base minimum distance past 18392, so the
/// first fragment leaves the queue before the second, clipped to the same 5' start, arrives. Picard
/// 3.5.0 marks neither; without the secondary in between, the two are duplicates.
#[test]
fn a_secondary_alignment_drains_the_window() {
    let first = line("first", 0, 18392, "100M", ("*", 0), 'I');
    let secondary = line("secondary", 272, 18395, "30M100N70M", ("*", 0), 'I');
    let clipped = line("clipped", 0, 18402, "10S90M", ("*", 0), '5');
    let with: Vec<Record> = [&first, &secondary, &clipped]
        .iter()
        .map(|l| record(l))
        .collect();
    assert_eq!(
        duplicates(&with),
        [
            ("first".to_string(), 0),
            ("secondary".to_string(), 272),
            ("clipped".to_string(), 0)
        ]
    );
    let without: Vec<Record> = [&first, &clipped].iter().map(|l| record(l)).collect();
    assert_eq!(
        duplicates(&without),
        [("first".to_string(), 0), ("clipped".to_string(), 0x400)]
    );
}

/// The cases below were run through Picard 3.5.0 and are its answers. This is the simple tool at
/// its own default, `SUM_OF_BASE_QUALITIES`.
fn simple(input: &[Record]) -> picard_analysis::mark_duplicates::Marking {
    let options = Options {
        scoring: picard_analysis::mark_duplicates::ScoringStrategy::SumOfBaseQualities,
        ..Options::default()
    };
    simple_mark_with_mate_cigar(input, SortOrder::Coordinate, &options, &contigs())
        .expect("a coordinate-sorted file")
}

/// `DuplicateScoringStrategy.compare` breaks a score tie on `getCanonicalRecordName`, which is
/// `RG:name`: `rgA:b` sorts before `rgB:a`, so `b` is kept although `a` is the smaller name. Both
/// tools agree.
#[test]
fn a_score_tie_is_broken_by_the_read_group_before_the_name() {
    let input: Vec<Record> = [
        format!(
            "{}\tMC:Z:100M\tRG:Z:rgB",
            line("a", 99, 1000, "100M", ("=", 1200), 'I')
        ),
        format!(
            "{}\tMC:Z:100M\tRG:Z:rgA",
            line("b", 99, 1000, "100M", ("=", 1200), 'I')
        ),
        format!(
            "{}\tMC:Z:100M\tRG:Z:rgB",
            line("a", 147, 1200, "100M", ("=", 1000), 'I')
        ),
        format!(
            "{}\tMC:Z:100M\tRG:Z:rgA",
            line("b", 147, 1200, "100M", ("=", 1000), 'I')
        ),
    ]
    .iter()
    .map(|l| record(l))
    .collect();
    let expected = [
        ("a".to_string(), 1123),
        ("b".to_string(), 99),
        ("a".to_string(), 1171),
        ("b".to_string(), 147),
    ];
    assert_eq!(duplicates(&input), expected);
    assert_eq!(produced(&input, &simple(&input)), expected);
}

/// The simple tool sorts an unmapped read by `getUnclippedEnd` when it is reverse-strand, which is
/// 0 for any unmapped read: `u` sorts first, is a set of its own, and loses the duplicate flag it
/// was read with. A forward unmapped read sorts at its position instead, joins the mapped reads'
/// set and keeps its flag, which `doWork` counts as a pair duplicate.
#[test]
fn the_simple_tool_places_and_counts_unmapped_reads_as_picard_does() {
    let reverse: Vec<Record> = [
        line("other", 89, 900, "100M", ("=", 900), 'I'),
        line("u", 105, 1000, "100M", ("=", 1000), 'I'),
        line("u", 1173, 1000, "*", ("=", 1000), '5'),
    ]
    .iter()
    .map(|l| record(l))
    .collect();
    assert_eq!(
        produced(&reverse, &simple(&reverse)),
        [
            ("other".to_string(), 89),
            ("u".to_string(), 105),
            ("u".to_string(), 149)
        ]
    );

    let forward: Vec<Record> = [
        line("A", 73, 1000, "100M", ("=", 1000), 'I'),
        line("A", 1157, 1000, "*", ("=", 1000), '5'),
        line("B", 73, 1000, "100M", ("=", 1000), '5'),
        line("B", 1157, 1000, "*", ("=", 1000), '5'),
    ]
    .iter()
    .map(|l| record(l))
    .collect();
    let marking = simple(&forward);
    assert_eq!(
        produced(&forward, &marking),
        [
            ("A".to_string(), 73),
            ("A".to_string(), 1157),
            ("B".to_string(), 1097),
            ("B".to_string(), 1157)
        ]
    );
    let metrics = &marking.metrics[0];
    assert_eq!(
        (
            metrics.unmapped_reads,
            metrics.unpaired_read_duplicates,
            metrics.read_pair_duplicates
        ),
        (2, 1, 1)
    );
}

/// Both ends of one pair at one 5' position: the first end, arriving second, takes the position
/// and the location set with it, so the pair is counted as a set of one when it leaves the queue.
#[test]
fn a_pair_with_both_ends_at_one_position_is_counted_as_a_set() {
    let name = "A00217:77:HFJWFDSXX:1:1503:31765:27790";
    let input: Vec<Record> = [
        format!(
            "{}\tMC:Z:59S41M",
            line(name, 177, 1001, "100M", ("=", 1060), 'I')
        ),
        format!(
            "{}\tMC:Z:100M",
            line(name, 113, 1060, "59S41M", ("=", 1001), 'I')
        ),
    ]
    .iter()
    .map(|l| record(l))
    .collect();
    let marking = mark_with_mate_cigar(&input, SortOrder::Coordinate, &MateCigarOptions::default())
        .expect("a coordinate-sorted file");
    assert_eq!(marking.all_sets, [(1.0, 1.0)]);
    assert_eq!(marking.non_optical_sets, [(1.0, 1.0)]);
}

/// The simple tool's optical count is each set's, summed, not the records flagged optical halved:
/// the second pair is optical in both FF sets, so Picard 3.5.0 reports 4 for three pairs.
#[test]
fn the_simple_tool_counts_optical_duplicates_per_set() {
    let pair = [
        "r:1:fc:1:1101:1000:1000",
        "r:1:fc:1:1101:1010:1010",
        "r:1:fc:1:1101:1020:1020",
    ];
    let end = |name: &str, flags: u16, pos: i32, mate: i32, quality: char| {
        format!(
            "{}\tMC:Z:100M",
            line(name, flags, pos, "100M", ("=", mate), quality)
        )
    };
    let input: Vec<Record> = [
        end(pair[0], 65, 1000, 1500, 'I'),
        end(pair[1], 129, 1000, 1500, '5'),
        end(pair[2], 129, 1000, 1500, '5'),
        end(pair[0], 129, 1500, 1000, '5'),
        end(pair[1], 65, 1500, 1000, '5'),
        end(pair[2], 65, 1500, 1000, 'I'),
    ]
    .iter()
    .map(|l| record(l))
    .collect();
    let marking = simple(&input);
    let metrics = &marking.metrics[0];
    assert_eq!(
        (
            metrics.read_pair_duplicates,
            metrics.read_pair_optical_duplicates
        ),
        (2, 4)
    );
    assert_eq!(marking.optical_sets, [(3.0, 2.0)]);
}
