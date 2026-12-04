//! htsjdk's `DuplicateSetIterator`: the third way this repository marks duplicates.
//!
//! `MarkDuplicates` sorts every read end and cuts sets on equal keys.
//! [`crate::mate_cigar_iterator`] keeps a window and decides as ends arrive. This one walks the
//! coordinate-sorted file once and cuts a new set wherever the record it is looking at is no
//! longer comparable to the set's REPRESENTATIVE, then marks inside the set by read name.
//!
//! `SimpleMarkDuplicatesWithMateCigar` is `MarkDuplicates`'s subclass driving this, which is why
//! it can differ from both of the others on the same file.
//!
//! Two comparators do the work, and the difference between them is one boolean each:
//!
//!   * `duplicateSetCompare` collapses the orientation, so a fragment on the forward strand is
//!     comparable to a pair whose first end is forward, and it does not look at how many ends are
//!     mapped. That is set MEMBERSHIP;
//!   * `compare` keeps the orientations apart, does look at the ends, and then continues into the
//!     duplicate score (with the mate cigar), the read name and which end of the pair it is. That
//!     is ORDER, and its first record is the representative.
//!
//! Ported from `htsjdk.samtools.DuplicateSetIterator`, `htsjdk.samtools.DuplicateSet` and
//! `htsjdk.samtools.SAMRecordDuplicateComparator` at tag 4.2.0.

use std::cmp::Ordering;

use crate::mark_duplicates::{duplicate_score_compare, Options, Record, ScoringStrategy};

/// `SAMRecordDuplicateComparator`'s own orientation constants, which are NOT `ReadEnds`': here a
/// fragment sits BETWEEN the paired orientations rather than before them.
const FF: u8 = 0;
const FR: u8 = 1;
const F: u8 = 2;
const RF: u8 = 3;
const RR: u8 = 4;
const R: u8 = 5;

fn paired_and_both_mapped(record: &Record) -> bool {
    record.paired() && !record.unmapped() && !record.mate_unmapped()
}

fn has_unmapped_end(record: &Record) -> bool {
    record.unmapped() || (record.paired() && record.mate_unmapped())
}

fn has_mapped_end(record: &Record) -> bool {
    !record.unmapped() || (record.paired() && !record.mate_unmapped())
}

/// `Attr.ReadCoordinate`: the unclipped end the strand points away from.
pub(crate) fn read_coordinate(record: &Record) -> i32 {
    if record.reverse_strand() {
        record.unclipped_end()
    } else {
        record.unclipped_start()
    }
}

/// `Attr.MateCoordinate`, off the `MC` tag, and `-1` where there is no mapped mate.
fn mate_coordinate(record: &Record) -> i32 {
    if !paired_and_both_mapped(record) {
        return -1;
    }
    let coordinate = if record.mate_reverse_strand() {
        record.mate_unclipped_end()
    } else {
        record.mate_unclipped_start()
    };
    coordinate.unwrap_or(-1)
}

fn mate_reference_index(record: &Record) -> i32 {
    if paired_and_both_mapped(record) {
        record.mate_reference_index
    } else {
        -1
    }
}

/// `getPairedOrientation`: the pair's two strands, or the fragment's one.
fn paired_orientation(record: &Record) -> u8 {
    if paired_and_both_mapped(record) {
        match (record.reverse_strand(), record.mate_reverse_strand()) {
            (true, true) => RR,
            (true, false) => RF,
            (false, true) => FR,
            (false, false) => FF,
        }
    } else if record.reverse_strand() {
        R
    } else {
        F
    }
}

/// `compareOrientationByteCollapseOrientation`: a FRAGMENT is comparable to any pair whose own
/// first end points the same way, which is how a fragment joins a pair's set.
fn compare_orientation_collapsed(left: u8, right: u8) -> Ordering {
    if left == F || left == R {
        if left == F && matches!(right, F | FR | FF) {
            return Ordering::Equal;
        }
        if left == R && matches!(right, R | RF | RR) {
            return Ordering::Equal;
        }
    } else if right == F || right == R {
        return compare_orientation_collapsed(right, left).reverse();
    }
    left.cmp(&right)
}

/// `SAMRecordDuplicateComparator.fileOrderCompare(a, b, collapseOrientation, considerEnds)`.
fn file_order_compare(
    left: &Record,
    right: &Record,
    left_library: i32,
    right_library: i32,
    collapse_orientation: bool,
    consider_ends: bool,
) -> Ordering {
    let mut cmp = left_library.cmp(&right_library);

    if cmp == Ordering::Equal {
        // An unmapped record sorts LAST here, as it does everywhere in htsjdk.
        cmp = match (left.reference_index, right.reference_index) {
            (-1, -1) => Ordering::Equal,
            (-1, _) => Ordering::Greater,
            (_, -1) => Ordering::Less,
            (a, b) => a.cmp(&b),
        };
    }
    if cmp == Ordering::Equal {
        cmp = read_coordinate(left).cmp(&read_coordinate(right));
    }
    if cmp == Ordering::Equal {
        let (a, b) = (paired_orientation(left), paired_orientation(right));
        cmp = if collapse_orientation {
            compare_orientation_collapsed(a, b)
        } else {
            a.cmp(&b)
        };
    }
    if paired_and_both_mapped(left) && paired_and_both_mapped(right) {
        if cmp == Ordering::Equal {
            cmp = mate_reference_index(left).cmp(&mate_reference_index(right));
        }
        if cmp == Ordering::Equal {
            cmp = mate_coordinate(left).cmp(&mate_coordinate(right));
        }
    }
    if cmp == Ordering::Equal {
        cmp = (!has_mapped_end(left)).cmp(&!has_mapped_end(right));
    }
    if cmp == Ordering::Equal && consider_ends {
        cmp = if left.paired() == right.paired() {
            has_unmapped_end(left).cmp(&has_unmapped_end(right))
        } else if left.paired() {
            Ordering::Less
        } else {
            Ordering::Greater
        };
    }
    cmp
}

/// `duplicateSetCompare`: membership, which collapses the orientation and ignores the ends.
fn duplicate_set_compare(
    left: &Record,
    right: &Record,
    left_library: i32,
    right_library: i32,
) -> Ordering {
    file_order_compare(left, right, left_library, right_library, true, false)
}

/// `SAMRecordDuplicateComparator.compare`: order within a set, and so which record represents it.
///
/// It is also the comparator a writer uses for `SO:duplicate`, which is why it is public: a tool
/// that writes a file in that order sorts by exactly this.
pub fn compare(
    left: &Record,
    right: &Record,
    left_library: i32,
    right_library: i32,
    scoring: ScoringStrategy,
) -> Ordering {
    let mut cmp = file_order_compare(left, right, left_library, right_library, false, true);
    if cmp == Ordering::Equal {
        cmp = duplicate_score_compare(left, right, scoring, true);
    }
    if cmp == Ordering::Equal {
        cmp = left.name.cmp(&right.name);
    }
    if cmp == Ordering::Equal && left.paired() && right.paired() {
        cmp = (!left.first_of_pair()).cmp(&!right.first_of_pair());
    }
    cmp
}

/// Which records are duplicates, under htsjdk's duplicate sets.
///
/// A set is closed when the next record is no longer comparable to the representative, or when the
/// representative itself is unmapped or secondary -- such a record is a set of its own. Inside a
/// closed set, every record whose read NAME differs from the representative's is a duplicate, and
/// the first record after sorting never is: the marking is by TEMPLATE, so both ends of the
/// representative's pair survive.
/// One set's records in the order `DuplicateSet.getRecords` returns them, which is the FULL
/// comparator's and not the file's.
fn sorted_set(
    set: &[usize],
    _representative: usize,
    records: &[Record],
    library_of: &[i32],
    options: &Options,
) -> Vec<usize> {
    let mut sorted = set.to_vec();
    sorted.sort_by(|a, b| {
        compare(
            &records[*a],
            &records[*b],
            library_of[*a],
            library_of[*b],
            options.scoring,
        )
    });
    sorted
}

/// The duplicate sets themselves, as indices into `records`, in the order the iterator yields
/// them and with each set's records in the order it returns them.
///
/// `mark_duplicate_sets` is the same walk with a verdict written at the end of each set; a tool
/// that reads the SETS -- `CollectUmiPrevalenceMetrics` counts the distinct barcodes in one --
/// needs the grouping and not the flags.
/// `SAMRecordDuplicateComparator`'s library ids: numbered in the SORTED order of the library
/// names (a `TreeSet`, with `Unknown Library` among them), not in the order records name them. A
/// set is a run of equal keys, so the numbering cannot move a record between sets, but it is the
/// major sort key and decides the order the sets come out in, which a tool that walks them
/// (`CollectIndependentReplicateMetrics`) sees.
pub(crate) fn library_ids(records: &[Record]) -> Vec<i32> {
    let mut names: Vec<&str> = records.iter().map(|r| &*r.library).collect();
    names.sort_unstable();
    names.dedup();
    records
        .iter()
        .map(|r| names.binary_search(&&*r.library).unwrap_or(0) as i32)
        .collect()
}

pub fn duplicate_sets(records: &[Record], options: &Options) -> Vec<Vec<usize>> {
    let library_of = library_ids(records);
    // The same whole-file re-sort `mark_duplicate_sets` does, by the FULL comparator: the
    // iterator is built with `preSorted = false`.
    let mut order: Vec<usize> = (0..records.len()).collect();
    order.sort_by(|a, b| {
        compare(
            &records[*a],
            &records[*b],
            library_of[*a],
            library_of[*b],
            options.scoring,
        )
    });

    let mut out: Vec<Vec<usize>> = Vec::new();
    let mut set: Vec<usize> = Vec::new();
    let mut representative: usize = 0;
    for index in order {
        let record = &records[index];
        if set.is_empty() {
            set.push(index);
            representative = index;
            continue;
        }
        let head = &records[representative];
        let same = !head.unmapped()
            && !head.secondary_or_supplementary()
            && duplicate_set_compare(head, record, library_of[representative], library_of[index])
                == Ordering::Equal;
        if same {
            if compare(
                head,
                record,
                library_of[representative],
                library_of[index],
                options.scoring,
            ) == Ordering::Greater
            {
                representative = index;
            }
            set.push(index);
        } else {
            out.push(sorted_set(
                &set,
                representative,
                records,
                &library_of,
                options,
            ));
            set.clear();
            set.push(index);
            representative = index;
        }
    }
    if !set.is_empty() {
        out.push(sorted_set(
            &set,
            representative,
            records,
            &library_of,
            options,
        ));
    }
    out
}

/// What `SimpleMarkDuplicatesWithMateCigar` decided: the duplicate flags, the records counted as
/// optical duplicates (both ends of the pair, as the metrics halve them), and the set-size
/// histograms `trackDuplicateCounts` filled.
pub struct SetMarking {
    pub duplicate: Vec<bool>,
    pub optical: Vec<bool>,
    pub all_sets: Vec<(f64, f64)>,
    pub optical_sets: Vec<(f64, f64)>,
    pub non_optical_sets: Vec<(f64, f64)>,
    /// `opticalDuplicatesByLibraryId`: each set's optical count, credited to its first end's
    /// library, which is what the metrics report rather than the flagged records.
    pub optical_pairs: Vec<(String, i64)>,
}

pub fn mark_duplicate_sets(records: &[Record], options: &Options) -> Vec<bool> {
    mark_duplicate_sets_tracked(records, options).duplicate
}

/// The optical tracking of one closed set, as `doWork` runs it: only when the read name regex is
/// on and the representative is the first end of a mapped pair, over the first record seen of
/// each mapped pair, the keeper being the first of them, and only for a set of more than one.
pub(crate) fn track_set(
    sorted: &[usize],
    representative: usize,
    records: &[Record],
    options: &Options,
    mates: &std::collections::HashMap<&str, Vec<usize>>,
    marking: &mut SetMarking,
) {
    use crate::mark_duplicates::{build_read_ends, increment, optical_flags, orientation_byte};
    let head = &records[representative];
    if !options.parse_read_names || !paired_and_both_mapped(head) || !head.first_of_pair() {
        return;
    }
    let mut seen: std::collections::HashSet<&str> = std::collections::HashSet::new();
    let mut ends = Vec::new();
    let mut indices = Vec::new();
    for &index in sorted {
        let record = &records[index];
        if record.secondary_or_supplementary()
            || !paired_and_both_mapped(record)
            || seen.contains(&record.name.as_str())
        {
            continue;
        }
        let mut end = build_read_ends(record, index, options);
        end.orientation_for_optical_duplicates = if record.first_of_pair() {
            orientation_byte(record.reverse_strand(), record.mate_reverse_strand())
        } else {
            orientation_byte(record.mate_reverse_strand(), record.reverse_strand())
        };
        // This end's read group is never set, so every end shares the default one.
        end.read_group = -1;
        ends.push(end);
        indices.push(index);
        seen.insert(record.name.as_str());
    }
    if ends.len() < 2 {
        return;
    }
    let flags = optical_flags(&ends, Some(0), options);
    let optical_count = flags.iter().filter(|flag| **flag).count();
    for (position, flag) in flags.iter().enumerate() {
        if !flag {
            continue;
        }
        let index = indices[position];
        marking.optical[index] = true;
        // The pair's other record, so that the halving in the metrics leaves one per pair.
        if let Some(mate) = mates.get(records[index].name.as_str()).and_then(|all| {
            all.iter()
                .copied()
                .find(|other| *other != index && !records[*other].secondary_or_supplementary())
        }) {
            marking.optical[mate] = true;
        }
    }
    // The first end's library id is set only when its name parsed and its read group is in the
    // header; otherwise it is 0, which names no library, and the count is lost.
    if optical_count > 0 && ends[0].location.known && records[indices[0]].read_group >= 0 {
        let library = &*records[indices[0]].library;
        match marking.optical_pairs.iter_mut().find(|(l, _)| l == library) {
            Some((_, count)) => *count += optical_count as i64,
            None => marking
                .optical_pairs
                .push((library.to_string(), optical_count as i64)),
        }
    }
    increment(&mut marking.all_sets, ends.len() as f64, 1.0);
    if ends.len() > optical_count {
        increment(
            &mut marking.non_optical_sets,
            (ends.len() - optical_count) as f64,
            1.0,
        );
    }
    if optical_count > 0 {
        increment(&mut marking.optical_sets, optical_count as f64 + 1.0, 1.0);
    }
}

/// The same tracking over sets another iterator has already cut, such as the UMI-aware one: each
/// set's records in the order it returns them, its representative first.
pub fn track_sets(sets: &[Vec<usize>], records: &[Record], options: &Options) -> SetMarking {
    let mut marking = SetMarking {
        duplicate: vec![false; records.len()],
        optical: vec![false; records.len()],
        all_sets: Vec::new(),
        optical_sets: Vec::new(),
        non_optical_sets: Vec::new(),
        optical_pairs: Vec::new(),
    };
    let mut mates: std::collections::HashMap<&str, Vec<usize>> = std::collections::HashMap::new();
    for (index, record) in records.iter().enumerate() {
        mates.entry(record.name.as_str()).or_default().push(index);
    }
    for set in sets.iter().filter(|set| !set.is_empty()) {
        track_set(set, set[0], records, options, &mates, &mut marking);
    }
    marking
}

pub fn mark_duplicate_sets_tracked(records: &[Record], options: &Options) -> SetMarking {
    let mut marking = SetMarking {
        // `DuplicateSet.sort` only ever SETS the flag, and clears it on the set's first record, so
        // every other record keeps the flag it was read with: a read named as the representative
        // is not marked, and not unmarked either.
        duplicate: records.iter().map(|r| r.flags & 0x400 != 0).collect(),
        optical: vec![false; records.len()],
        all_sets: Vec::new(),
        optical_sets: Vec::new(),
        non_optical_sets: Vec::new(),
        optical_pairs: Vec::new(),
    };
    let library_of = library_ids(records);
    let mut mates: std::collections::HashMap<&str, Vec<usize>> = std::collections::HashMap::new();
    for (index, record) in records.iter().enumerate() {
        mates.entry(record.name.as_str()).or_default().push(index);
    }

    // `new DuplicateSetIterator(..., preSorted = false, ...)`: the WHOLE file is re-sorted by the
    // duplicate comparator before a single set is cut. That is not the file's own order -- the
    // comparator keys on the UNCLIPPED coordinate, so a soft-clipped read moves -- and cutting
    // sets in file order marks a different file.
    let mut order: Vec<usize> = (0..records.len()).collect();
    order.sort_by(|a, b| {
        compare(
            &records[*a],
            &records[*b],
            library_of[*a],
            library_of[*b],
            options.scoring,
        )
    });

    let mut set: Vec<usize> = Vec::new();
    let mut representative: usize = 0;

    let close = |set: &mut Vec<usize>, representative: usize, marking: &mut SetMarking| {
        if set.is_empty() {
            return;
        }
        let sorted = sorted_set(set, representative, records, &library_of, options);
        let name = records[representative].name.clone();
        for index in &sorted {
            let record = &records[*index];
            if !record.unmapped() && !record.secondary_or_supplementary() && record.name != name {
                marking.duplicate[*index] = true;
            }
        }
        // `records.get(0).setDuplicateReadFlag(false)`, after the sort.
        marking.duplicate[sorted[0]] = false;
        track_set(&sorted, representative, records, options, &mates, marking);
        set.clear();
    };

    for index in order {
        let record = &records[index];
        if set.is_empty() {
            set.push(index);
            representative = index;
            continue;
        }
        let head = &records[representative];
        if head.unmapped() || head.secondary_or_supplementary() {
            close(&mut set, representative, &mut marking);
            set.push(index);
            representative = index;
            continue;
        }
        let cmp =
            duplicate_set_compare(head, record, library_of[representative], library_of[index]);
        if cmp == Ordering::Equal {
            if compare(
                head,
                record,
                library_of[representative],
                library_of[index],
                options.scoring,
            ) == Ordering::Greater
            {
                representative = index;
            }
            set.push(index);
        } else {
            close(&mut set, representative, &mut marking);
            set.push(index);
            representative = index;
        }
    }
    close(&mut set, representative, &mut marking);

    marking
}
