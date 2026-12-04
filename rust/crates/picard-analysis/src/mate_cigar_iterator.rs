//! `MarkDuplicatesWithMateCigarIterator`: the sliding window `MarkDuplicatesWithMateCigar` marks
//! with, and the `MarkQueue` inside it.
//!
//! [`crate::mark_duplicates`] sorts every read end in the file and cuts sets on equal keys, which
//! needs two passes and the whole file in hand. This one makes ONE pass, and it can because the
//! `MC` tag tells it where the mate lies without waiting for the mate: a read end is complete the
//! moment it is read.
//!
//! The consequence is that duplicate marking happens in a WINDOW rather than over a sorted whole,
//! and the window is what makes the two tools disagree. `MarkQueue` holds at most one end per
//! comparable position; a second end at that position is compared against it there and then, and
//! the loser is a duplicate immediately. `MarkDuplicates` instead gathers every end at a position
//! and picks the best of the whole set at the end. Where three or more ends share a position and
//! the arrival order is not the score order, the two can keep a different read -- which is what
//! the covering array found on `read0208`.
//!
//! Three things decide when the queue is drained, and all three are the reference's:
//!
//!   * the minimum distance is `max(2 * <first read's length>, 100)`, set from the FIRST mapped
//!     read of the file and never revised;
//!   * an end leaves the queue when the current read's coordinate is more than that distance past
//!     the queue's head, or when the reference index changes, or at the end of the file;
//!   * leaving the queue is what makes an end a NON-duplicate, and taking a paired end out drags
//!     out every fragment and unpaired read at the same position as duplicates of it.
//!
//! Ported from `picard.sam.markduplicates.MarkDuplicatesWithMateCigarIterator`,
//! `picard.sam.markduplicates.util.MarkQueue` and
//! `picard.sam.markduplicates.util.ReadEndsForMateCigar` at tag 3.4.0.

use std::cmp::Ordering;
use std::collections::{BTreeMap, HashSet, VecDeque};

use crate::mark_duplicates::{
    duplicate_score_compare, duplicate_score_with, optical_flags, orientation_byte, Location,
    Options, ReadEnds, Record, ScoringStrategy, F, FF, FR, R,
};

/// One read end, as `ReadEndsForMateCigar` builds it.
///
/// `read2_coordinate` comes from the mate's `MC` tag rather than from the mate itself, which is
/// the whole reason one pass is enough.
#[derive(Debug, Clone)]
struct End {
    library_id: i32,
    read1_reference_index: i32,
    read1_coordinate: i32,
    read2_reference_index: i32,
    read2_coordinate: i32,
    orientation: u8,
    orientation_for_optical: u8,
    has_unmapped: i32,
    /// The record's index in the file, which is how a decision reaches the output.
    index: usize,
    paired: bool,
    first_of_pair: bool,
    /// `SAMUtils.getCanonicalRecordName`, which is the read name: the tie-break that makes the
    /// choice deterministic when two ends score alike.
    name: String,
    score: i16,
    location: Location,
    read_group: i32,
    /// The index of this end's location set, for optical duplicate tracking.
    location_set: Option<usize>,
}

impl End {
    /// `ReadEndsForMateCigar.isPaired`, which overrides `ReadEnds.isPaired` with the record's paired
    /// FLAG: a read whose mate is unmapped is still paired here, and so outranks a fragment at its
    /// position, where MarkDuplicates would compare the two as fragments.
    fn is_paired(&self) -> bool {
        self.paired
    }
}

/// `MarkQueue.MarkQueueComparator`: the key BOTH sets are kept in, and the reason the queue
/// holds one end per position. It stops at the coordinates: two ends that differ only in score
/// are the same key, which is what makes "is there already a comparable record here?" mean "is
/// this position taken?". The orientation is reversed, to get pairs first, on the order
/// `ReadEnds` defines.
type QueueKey = (i32, i32, i32, std::cmp::Reverse<u8>, i32, i32);

fn queue_key(end: &End) -> QueueKey {
    (
        end.library_id,
        end.read1_reference_index,
        end.read1_coordinate,
        std::cmp::Reverse(end.orientation),
        end.read2_reference_index,
        end.read2_coordinate,
    )
}

/// `MarkQueue.ReadEndsMCComparator`: NOT a key, only a verdict. It is what `MarkQueue.add` calls
/// to decide which of two ends at one position is the better, and its tail -- paired first, then
/// the higher score, then the read name -- is the whole of that decision.
fn compare_ends(
    left: &End,
    right: &End,
    left_record: &Record,
    right_record: &Record,
    scoring: ScoringStrategy,
) -> Ordering {
    let coarse = left
        .library_id
        .cmp(&right.library_id)
        .then(left.read1_reference_index.cmp(&right.read1_reference_index))
        .then(left.read1_coordinate.cmp(&right.read1_coordinate))
        .then(right.orientation.cmp(&left.orientation));
    if coarse != Ordering::Equal {
        return coarse;
    }
    // Unpaired goes first, on `ReadEnds`'s own order.
    if left.is_paired() != right.is_paired() {
        return if left.is_paired() {
            Ordering::Less
        } else {
            Ordering::Greater
        };
    }
    let rest = left
        .has_unmapped
        .cmp(&right.has_unmapped)
        .then(left.read2_reference_index.cmp(&right.read2_reference_index))
        .then(left.read2_coordinate.cmp(&right.read2_coordinate));
    if rest != Ordering::Equal {
        return rest;
    }
    // `DuplicateScoringStrategy.compare(lhs, rhs, strategy, assumeMateCigar = true)`, then the
    // read name.
    let by_score = duplicate_score_compare(left_record, right_record, scoring, true);
    if by_score != Ordering::Equal {
        return by_score;
    }
    let by_name = left.name.cmp(&right.name);
    if by_name != Ordering::Equal {
        return by_name;
    }
    // Two ends of one paired read at one position: the first of the pair is preferred, so that it
    // is the one optical duplicate detection sees.
    if left.is_paired() && right.is_paired() {
        return if left.first_of_pair {
            Ordering::Less
        } else {
            Ordering::Greater
        };
    }
    Ordering::Equal
}

/// `(library, read1 reference, read1 coordinate)`: the part of [`QueueKey`] every end that can
/// touch a location set shares. A set's members, and every end that points at it, sit at one.
type Position = (i32, i32, i32);

fn position(end: &End) -> Position {
    (
        end.library_id,
        end.read1_reference_index,
        end.read1_coordinate,
    )
}

/// A `TreeSet` under [`queue_key`]: one entry per key, so that "contains" and "the one comparable
/// entry" mean what they mean in the Java.
struct SortedEnds {
    entries: BTreeMap<QueueKey, End>,
}

impl SortedEnds {
    fn new() -> Self {
        SortedEnds {
            entries: BTreeMap::new(),
        }
    }

    fn get(&self, wanted: &End) -> Option<&End> {
        self.entries.get(&queue_key(wanted))
    }

    fn insert(&mut self, end: End) {
        // `TreeSet.add` on an entry the comparator calls equal keeps the one already there.
        self.entries.entry(queue_key(&end)).or_insert(end);
    }

    fn remove(&mut self, wanted: &End) -> Option<End> {
        self.entries.remove(&queue_key(wanted))
    }

    fn poll_first(&mut self) -> Option<End> {
        self.entries.pop_first().map(|(_, end)| end)
    }

    fn first(&self) -> Option<&End> {
        self.entries.first_key_value().map(|(_, end)| end)
    }

    fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// Whether any end is held at `at`, whatever its orientation and mate.
    fn holds(&self, at: Position) -> bool {
        let (library, reference, coordinate) = at;
        let low = (
            library,
            reference,
            coordinate,
            std::cmp::Reverse(u8::MAX),
            i32::MIN,
            i32::MIN,
        );
        let high = (
            library,
            reference,
            coordinate,
            std::cmp::Reverse(0),
            i32::MAX,
            i32::MAX,
        );
        self.entries.range(low..=high).next().is_some()
    }
}

/// `PhysicalLocationForMateCigarSet`: the ends tracked for optical duplicates at one position,
/// at most one per physical location. Two ends whose read names did not parse share the location
/// `(-1, -1, -1)`, so only the first of them is kept.
#[derive(Default)]
struct LocationSet {
    ends: Vec<End>,
    locations: HashSet<(i32, i32, i16, i32, i32)>,
}

impl LocationSet {
    fn location(end: &End) -> (i32, i32, i16, i32, i32) {
        let (tile, x, y) = if end.location.known {
            (end.location.tile, end.location.x, end.location.y)
        } else {
            (-1, -1, -1)
        };
        (end.library_id, end.read_group, tile, y, x)
    }

    fn add(&mut self, end: &End) {
        let location = Self::location(end);
        if self.locations.insert(location) {
            self.ends.push(end.clone());
        }
    }

    /// The location goes whether or not this very end was the one kept for it.
    fn remove(&mut self, end: &End) {
        let location = Self::location(end);
        if self.locations.remove(&location) {
            self.ends.retain(|entry| entry.index != end.index);
        }
    }
}

/// What one pass decided: the duplicate flag and the optical flag of every record.
pub struct Decisions {
    pub duplicate: Vec<bool>,
    pub optical: Vec<bool>,
    /// `trackDuplicateCounts`: the set-size histograms, as `(size, count)` bins.
    pub all_sets: Vec<(f64, f64)>,
    pub optical_sets: Vec<(f64, f64)>,
    pub non_optical_sets: Vec<(f64, f64)>,
    /// `LibraryIdGenerator.getOpticalDuplicatesByLibraryIdMap`: the optical duplicates found per
    /// library, in pairs, as the metrics count them. One end of a pair is all a location set holds,
    /// so halving the records flagged would undercount.
    pub optical_pairs: Vec<(String, i64)>,
}

/// The all, optical and non-optical set-size histograms, in that order.
type SetHistograms = (Vec<(f64, f64)>, Vec<(f64, f64)>, Vec<(f64, f64)>);

/// `Histogram.increment(key)`.
fn increment(bins: &mut Vec<(f64, f64)>, key: f64) {
    match bins.iter_mut().find(|bin| bin.0 == key) {
        Some(bin) => bin.1 += 1.0,
        None => bins.push((key, 1.0)),
    }
}

/// One record the queue has been given and not yet handed back.
struct Pending<T> {
    payload: T,
    record: Record,
    duplicate: bool,
    optical: bool,
    /// Where its end was queued; `None` for a record that never entered the queue.
    position: Option<Position>,
}

/// One record handed back, its flags final: what [`Queue::pop`] returns.
pub struct Resolved<T> {
    pub payload: T,
    pub record: Record,
    pub duplicate: bool,
    pub optical: bool,
}

/// `MarkDuplicatesWithMateCigarIterator` with its `SamRecordTrackingBuffer`: records go in in file
/// order and come out in file order once nothing can change their flags any more, so what it holds
/// is the window and not the file.
///
/// A record's flags can change while an end at its [`Position`] is still queued: that end can
/// still lose to an arrival, take its fragments with it, or have its location set tracked for
/// optical duplicates, and every member of that set sits at the same position. Once no end is
/// queued there the record is done. Records leave in order, so one held record holds those after
/// it, as the Java's buffer does.
pub struct Queue<T> {
    options: Options,
    /// The index in the file of `pending[0]`.
    base: usize,
    pending: VecDeque<Pending<T>>,
    /// `LibraryIdGenerator`: an id per library, in the order the libraries are first seen.
    libraries: Vec<String>,
    /// Both sets are keyed on the coarse comparator, so each position holds one end; the fine
    /// one decides which end that is.
    non_duplicate: SortedEnds,
    other_end: SortedEnds,
    /// The live location sets, by position and identifier, so a position's sets go with it.
    location_sets: BTreeMap<(Position, usize), LocationSet>,
    next_set: usize,
    minimum_distance: i32,
    reference_index: i32,
    histograms: SetHistograms,
    optical_by_library: Vec<i64>,
}

impl<T> Queue<T> {
    pub fn new(options: Options) -> Self {
        Queue {
            options,
            base: 0,
            pending: VecDeque::new(),
            libraries: Vec::new(),
            non_duplicate: SortedEnds::new(),
            other_end: SortedEnds::new(),
            location_sets: BTreeMap::new(),
            next_set: 0,
            minimum_distance: -1,
            reference_index: -1,
            histograms: Default::default(),
            optical_by_library: Vec::new(),
        }
    }

    /// How many records are held, which is the window's size.
    pub fn held(&self) -> usize {
        self.pending.len()
    }

    fn entry(&mut self, index: usize) -> &mut Pending<T> {
        let at = index
            .checked_sub(self.base)
            .expect("a flag changed on a record already handed back");
        &mut self.pending[at]
    }

    fn record(&self, index: usize) -> &Record {
        &self.pending[index - self.base].record
    }

    fn library_id(&mut self, name: &str) -> i32 {
        match self.libraries.iter().position(|known| known == name) {
            Some(at) => at as i32,
            None => {
                self.libraries.push(name.to_string());
                (self.libraries.len() - 1) as i32
            }
        }
    }

    /// The next record of the file. `skip` is the caller's decision to leave it out (a pair with
    /// no `MC` under `SKIP_PAIRS_WITH_NO_MATE_CIGAR`): it comes back unmarked and takes no part.
    pub fn push(&mut self, record: Record, payload: T, skip: bool) {
        let index = self.base + self.pending.len();
        // Not considered for duplicate marking at all; the queue never sees them.
        if skip || record.unmapped() {
            self.pending.push_back(Pending {
                payload,
                record,
                duplicate: false,
                optical: false,
                position: None,
            });
            return;
        }

        // "If not already set, this sets the minimum distance to twice the read length, or 100,
        // whichever is larger" -- from the FIRST mapped record, and never revised.
        if self.minimum_distance == -1 {
            self.minimum_distance = std::cmp::max(2 * record.read_length as i32, 100);
        }
        let library_id = self.library_id(&record.library);
        let current = build_end(&record, index, library_id, &self.options);
        // A secondary or supplementary alignment is never marked, but its end drains the window
        // as any mapped record's does: only the queue is closed to it.
        let queued = !record.secondary_or_supplementary();
        self.pending.push_back(Pending {
            payload,
            record,
            duplicate: false,
            optical: false,
            position: queued.then(|| position(&current)),
        });

        // Drain everything the window has left behind, which is what makes those ends
        // non-duplicates.
        self.drain(Some(&current));
        self.reference_index = current.read1_reference_index;
        if queued {
            self.add(current);
        }
    }

    /// End of file: everything still in the queue leaves it.
    pub fn finish(&mut self) {
        self.drain(None);
    }

    /// The oldest record, once its flags are final.
    pub fn pop(&mut self) -> Option<Resolved<T>> {
        let front = self.pending.front()?;
        if let Some(at) = front.position {
            if self.non_duplicate.holds(at) || self.other_end.holds(at) {
                return None;
            }
        }
        let done = self.pending.pop_front().expect("a front");
        self.base += 1;
        Some(Resolved {
            payload: done.payload,
            record: done.record,
            duplicate: done.duplicate,
            optical: done.optical,
        })
    }

    /// The set-size histograms and the optical pairs per library, once [`Self::finish`] has run.
    pub fn tracking(&self) -> (SetHistograms, Vec<(String, i64)>) {
        let optical_pairs = self
            .optical_by_library
            .iter()
            .enumerate()
            .filter(|(_, count)| **count > 0)
            .map(|(id, count)| (self.libraries[id].clone(), *count))
            .collect();
        (self.histograms.clone(), optical_pairs)
    }

    fn new_set(&mut self, at: Position) -> usize {
        let id = self.next_set;
        self.next_set += 1;
        self.location_sets.insert((at, id), LocationSet::default());
        id
    }

    /// `MarkQueue.add`, which is where a duplicate is decided the moment a second end arrives at a
    /// position rather than after the whole set has been gathered.
    fn add(&mut self, mut other: End) {
        let at = position(&other);
        let mut location_set: Option<usize> = None;
        let mut add_to_location_set = true;
        let mut found_duplicate: Option<End> = None;

        if let Some(current) = self.non_duplicate.get(&other).cloned() {
            // The position is taken. Which of the two ends keeps it is the fine comparator's
            // verdict.
            let (current_record, other_record) =
                (self.record(current.index), self.record(other.index));
            let comparison = compare_ends(
                &current,
                &other,
                current_record,
                other_record,
                self.options.scoring,
            );
            // `getCanonicalRecordName` on both sides: the same name under two read groups is two
            // pairs.
            let same_pair = current_record.read_group_id == other_record.read_group_id
                && current.name == other.name;
            if same_pair {
                // The two ends of one pair at one position: keep the better, remember the other.
                if comparison == Ordering::Greater {
                    self.non_duplicate.remove(&current);
                    self.other_end.insert(current.clone());
                    if should_be_in_locations(&other) {
                        if let Some(set) = current.location_set {
                            // `replace`: the set stays, its identifier changes.
                            if let Some(entries) = self.location_sets.get_mut(&(at, set)) {
                                entries.remove(&current);
                                entries.add(&other);
                            }
                            location_set = Some(set);
                            other.location_set = Some(set);
                            add_to_location_set = false;
                        }
                    }
                    // Java swaps the same object in and then gives it the set; this copy must
                    // carry the set, or the pair is never counted when it is polled.
                    self.non_duplicate.insert(other.clone());
                } else {
                    self.other_end.insert(other.clone());
                    if should_be_in_locations(&current) {
                        location_set = current.location_set;
                        add_to_location_set = false;
                    }
                }
            } else if comparison == Ordering::Greater {
                // "other" is the better end: it takes the position, and "current" is a duplicate.
                let set = match current.location_set {
                    Some(set) if should_be_in_locations(&current) => set,
                    _ => self.new_set(at),
                };
                other.location_set = Some(set);
                location_set = Some(set);
                self.non_duplicate.remove(&current);
                self.non_duplicate.insert(other.clone());

                // The loser's own pair, if it was being held, is not a duplicate.
                if let Some(pair) = self.other_end.remove(&current) {
                    self.entry(pair.index).duplicate = true;
                }
                found_duplicate = Some(current);
            } else {
                // "current" keeps the position; "other" is the duplicate.
                if should_be_in_locations(&current) {
                    location_set = current.location_set;
                }
                found_duplicate = Some(other.clone());
            }
        } else {
            // The first end at this position.
            if should_be_in_locations(&other) {
                let set = self.new_set(at);
                other.location_set = Some(set);
                location_set = Some(set);
            }
            self.non_duplicate.insert(other.clone());
        }

        if other.paired && other.has_unmapped == 0 && add_to_location_set {
            if let Some(set) = location_set {
                if let Some(entries) = self.location_sets.get_mut(&(at, set)) {
                    entries.add(&other);
                }
            }
        }

        if let Some(duplicated) = found_duplicate {
            self.entry(duplicated.index).duplicate = true;
        }
    }

    /// `MarkDuplicatesWithMateCigarIterator.tryPollingTheToMarkQueue` and `MarkQueue.poll`
    /// together: take from the queue every end the window has left behind, and with each one
    /// every fragment and unpaired read that shared its position. `current` is `None` at the end
    /// of the file, which takes everything.
    fn drain(&mut self, current: Option<&End>) {
        loop {
            if self.non_duplicate.is_empty() {
                return;
            }
            if let Some(current) = current {
                let head = self.non_duplicate.first().expect("not empty");
                let far_enough =
                    self.minimum_distance < current.read1_coordinate - head.read1_coordinate;
                if self.reference_index == current.read1_reference_index && !far_enough {
                    return;
                }
            }

            let polled = self.non_duplicate.poll_first().expect("not empty");
            let at = position(&polled);

            if polled.is_paired() {
                // Its own other end, if held, is not a duplicate either.
                self.other_end.remove(&polled);

                // "Remove from the set fragments and unpaired, which only have two possible
                // orientations": a mapped pair leaving the queue takes them with it.
                let mut probe = polled.clone();
                probe.read2_reference_index = -1;
                probe.read2_coordinate = -1;
                probe.orientation = if matches!(polled.orientation, FF | FR | F) {
                    F
                } else {
                    R
                };
                // The probe stands for a position, not a record, so it must not win the score
                // tie-break against what is there.
                if let Some(found) = self.non_duplicate.remove(&probe) {
                    self.entry(found.index).duplicate = true;
                }
            }

            // Nothing queued points at the polled end's set any more.
            let set = polled
                .location_set
                .and_then(|set| self.location_sets.remove(&(at, set)));
            // `trackOpticalDuplicates` over this end's location set, for the first end of each
            // pair. It runs whatever READ_NAME_REGEX says: without one no end is optical, but the
            // set is still counted.
            if let Some(set) =
                set.filter(|_| should_be_in_locations(&polled) && polled.first_of_pair)
            {
                self.track(&set.ends);
            }
            // Sets no queued end can reach, such as one a fragment probed out had made.
            if !self.non_duplicate.holds(at) && !self.other_end.holds(at) {
                let low = (at, 0);
                let high = (at, usize::MAX);
                let orphans: Vec<_> = self
                    .location_sets
                    .range(low..=high)
                    .map(|(key, _)| *key)
                    .collect();
                for key in orphans {
                    self.location_sets.remove(&key);
                }
            }
        }
    }

    /// The histograms and the optical count of one polled set.
    fn track(&mut self, entries: &[End]) {
        if entries.is_empty() {
            return;
        }
        let optical_count = if self.options.parse_read_names {
            let flags = track_optical(entries, &self.options);
            for (end, flag) in entries.iter().zip(&flags) {
                if *flag {
                    self.entry(end.index).optical = true;
                }
            }
            flags.iter().filter(|flag| **flag).count()
        } else {
            0
        };
        let size = entries.len();
        increment(&mut self.histograms.0, size as f64);
        if size > optical_count {
            increment(&mut self.histograms.2, (size - optical_count) as f64);
        }
        if optical_count > 0 {
            let library = entries[0].library_id as usize;
            if self.optical_by_library.len() <= library {
                self.optical_by_library.resize(library + 1, 0);
            }
            self.optical_by_library[library] += optical_count as i64;
            increment(&mut self.histograms.1, optical_count as f64 + 1.0);
        }
    }
}

/// The whole of `MarkDuplicatesWithMateCigar`'s marking, over a coordinate-sorted file in memory.
///
/// `skipped` are the records the caller has already decided to leave out (a pair with no `MC`
/// under `SKIP_PAIRS_WITH_NO_MATE_CIGAR`): they reach the output unmarked and take no part.
pub fn mark_with_queue(records: &[Record], options: &Options, skipped: &[usize]) -> Decisions {
    let mut skip = vec![false; records.len()];
    for &index in skipped {
        if let Some(slot) = skip.get_mut(index) {
            *slot = true;
        }
    }
    let mut queue = Queue::new(options.clone());
    for (record, skip) in records.iter().zip(skip) {
        queue.push(record.clone(), (), skip);
    }
    queue.finish();
    let (mut duplicate, mut optical) = (Vec::new(), Vec::new());
    while let Some(done) = queue.pop() {
        duplicate.push(done.duplicate);
        optical.push(done.optical);
    }
    assert_eq!(duplicate.len(), records.len(), "every record handed back");
    let ((all_sets, optical_sets, non_optical_sets), optical_pairs) = queue.tracking();
    Decisions {
        duplicate,
        optical,
        all_sets,
        optical_sets,
        non_optical_sets,
        optical_pairs,
    }
}

/// `new ReadEndsForMateCigar(...)`.
fn build_end(record: &Record, index: usize, library_id: i32, options: &Options) -> End {
    let mut end = End {
        library_id,
        read1_reference_index: record.reference_index,
        read1_coordinate: record.five_prime_coordinate(),
        read2_reference_index: -1,
        read2_coordinate: -1,
        orientation: if record.reverse_strand() { R } else { F },
        orientation_for_optical: 0,
        has_unmapped: 0,
        index,
        paired: record.paired(),
        first_of_pair: record.first_of_pair(),
        name: record.name.clone(),
        score: duplicate_score_with(record, options.scoring, true),
        location: Location::default(),
        read_group: -1,
        location_set: None,
    };

    if record.paired() && !record.mate_unmapped() {
        end.read2_reference_index = record.mate_reference_index;
        // `SAMUtils.getMateUnclippedStart` / `getMateUnclippedEnd`, off the `MC` tag: the mate's
        // clipped alignment walked back over its own clips.
        end.read2_coordinate = mate_five_prime(record);
        end.orientation = orientation_byte(record.reverse_strand(), record.mate_reverse_strand());
        end.orientation_for_optical = if record.first_of_pair() {
            orientation_byte(record.reverse_strand(), record.mate_reverse_strand())
        } else {
            orientation_byte(record.mate_reverse_strand(), record.reverse_strand())
        };
    }

    if record.unmapped() || (record.paired() && record.mate_unmapped()) {
        end.has_unmapped = 1;
    }
    if options.parse_read_names {
        end.location =
            crate::mark_duplicates::location_with(&record.name, &options.read_name_regex);
        if end.location.known {
            end.read_group = record.read_group;
        }
    }
    end
}

/// The mate's 5' coordinate, from its `MC` cigar and its alignment start.
fn mate_five_prime(record: &Record) -> i32 {
    // Without the tag there is nothing to read; the caller has already refused or skipped.
    let coordinate = if record.mate_reverse_strand() {
        record.mate_unclipped_end()
    } else {
        record.mate_unclipped_start()
    };
    coordinate.unwrap_or(-1)
}

/// `MarkQueue.shouldBeInLocations`: only a mapped pair is tracked for optical duplicates.
fn should_be_in_locations(end: &End) -> bool {
    end.paired && end.has_unmapped == 0
}

/// `AbstractMarkDuplicatesCommandLineProgram.trackOpticalDuplicates(locations, null, ...)` over
/// one location set. With no keeper a set of three or more goes through the graph clustering, and
/// a set mixing FR and RF is split first: [`optical_flags`] does both, as MarkDuplicates does.
/// It answers which ends it found optical.
fn track_optical(entries: &[End], options: &Options) -> Vec<bool> {
    let ends: Vec<ReadEnds> = entries
        .iter()
        .map(|end| ReadEnds {
            library: std::sync::Arc::from(""),
            read1_reference_index: end.read1_reference_index,
            read1_coordinate: end.read1_coordinate,
            read2_reference_index: end.read2_reference_index,
            read2_coordinate: end.read2_coordinate,
            orientation: end.orientation,
            orientation_for_optical_duplicates: end.orientation_for_optical,
            read1_index_in_file: end.index,
            read2_index_in_file: end.index,
            score: end.score,
            location: end.location,
            read_group: end.read_group,
            barcode: None,
            is_optical_duplicate: false,
        })
        .collect();
    optical_flags(&ends, None, options)
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::mark_duplicates::Span;

    fn end_at(index: usize, x: i32, score: i16) -> End {
        End {
            library_id: 0,
            read1_reference_index: 0,
            read1_coordinate: 100,
            read2_reference_index: 0,
            read2_coordinate: 209,
            orientation: FR,
            orientation_for_optical: FR,
            has_unmapped: 0,
            index,
            paired: true,
            first_of_pair: true,
            name: format!("A:1:FC:1:1101:{x}:500"),
            score,
            location: Location {
                tile: 1101,
                x,
                y: 500,
                known: true,
            },
            read_group: 0,
            location_set: None,
        }
    }

    /// `trackOpticalDuplicates(locations, null, ...)`: with no keeper, three ends go through the
    /// graph, so the two that lie close together are one cluster even though neither is close to
    /// the best-scoring end. Picard 3.5.0 counts one optical duplicate here.
    #[test]
    fn three_ends_are_clustered_without_a_keeper() {
        let entries = [end_at(0, 100, 30), end_at(2, 300, 20), end_at(4, 310, 10)];
        assert_eq!(
            track_optical(&entries, &Options::default()),
            [false, false, true]
        );
    }

    /// A coordinate-sorted file of short pairs piled onto a few hundred positions, so that most
    /// positions hold three or more ends, with clipped and reverse reads, fragments, secondary
    /// alignments and pairs whose mate is unmapped (placed beside it), and names close enough on
    /// the tile to be optical duplicates. Reads are 50 bases, so the window is 100.
    pub(crate) fn piled_up_file(templates: usize) -> Vec<Record> {
        let mut state: u64 = 0x2545_f491_4f6c_dd1d;
        let mut next = |bound: u64| -> i32 {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            ((state >> 33) % bound) as i32
        };
        let span = |clip: i32| Span {
            reference_length: (50 - clip) as u32,
            leading_clip: clip,
            trailing_clip: 0,
        };
        let mut records = Vec::new();
        for template in 0..templates {
            let start = 1_000 + 40 * next(600) + next(3);
            let mate_start = start + 60 + 10 * next(4);
            let (clip, mate_clip) = (if next(4) == 0 { next(6) } else { 0 }, 0);
            let name = format!(
                "A:1:FC:1:{}:{}:{}",
                1101 + next(2),
                1000 + next(300),
                2000 + next(300)
            );
            let base = Record {
                name,
                flags: 0,
                reference_index: 0,
                alignment_start: start + clip,
                span: span(clip),
                read_length: 50,
                base_quality_score: 30 * (20 + next(30)) as i16,
                mate_reference_index: 0,
                library: "lib".into(),
                read_group: 0,
                read_group_id: Some("rg".into()),
                barcode: None,
                existing_dt: None,
                mate_span: Some(span(mate_clip)),
                mate_alignment_start: mate_start,
            };
            match template % 10 {
                // A fragment.
                0 => records.push(Record {
                    flags: if next(2) == 0 { 0 } else { 0x10 },
                    mate_reference_index: -1,
                    mate_span: None,
                    mate_alignment_start: 0,
                    ..base
                }),
                // A pair whose mate did not map, placed at its position.
                1 => {
                    records.push(Record {
                        flags: 0x1 | 0x8 | 0x40,
                        mate_span: None,
                        mate_alignment_start: start + clip,
                        ..base.clone()
                    });
                    records.push(Record {
                        flags: 0x1 | 0x4 | 0x80 | 0x10,
                        span: Span::default(),
                        alignment_start: start + clip,
                        mate_alignment_start: start + clip,
                        ..base
                    });
                }
                _ => {
                    let first = next(2) == 0;
                    let (one, two) = if first { (0x40, 0x80) } else { (0x80, 0x40) };
                    records.push(Record {
                        flags: 0x1 | 0x2 | 0x20 | one,
                        ..base.clone()
                    });
                    let mate = Record {
                        flags: 0x1 | 0x2 | 0x10 | two,
                        alignment_start: mate_start,
                        span: span(mate_clip),
                        mate_span: Some(span(clip)),
                        mate_alignment_start: start + clip,
                        ..base.clone()
                    };
                    if template % 10 == 2 {
                        records.push(Record {
                            flags: mate.flags | 0x100,
                            alignment_start: mate_start + 5,
                            ..mate.clone()
                        });
                    }
                    records.push(mate);
                }
            }
        }
        records.sort_by_key(|record| {
            if record.reference_index < 0 {
                (i32::MAX, 0)
            } else {
                (record.reference_index, record.alignment_start)
            }
        });
        records
    }

    /// The queue handing records back as soon as they are final marks the file as it does held
    /// whole and handed back at the end: no flag changes once a record has left the window.
    #[test]
    fn records_leave_the_window_with_the_flags_the_whole_file_gives_them() {
        let records = piled_up_file(6_000);
        let options = Options::default();
        let whole = mark_with_queue(&records, &options, &[]);
        assert!(whole.duplicate.iter().filter(|d| **d).count() > records.len() / 4);
        assert!(whole.optical.iter().any(|o| *o));

        let mut queue = Queue::new(options.clone());
        let (mut duplicate, mut optical, mut most) = (Vec::new(), Vec::new(), 0);
        for record in &records {
            queue.push(record.clone(), (), false);
            most = most.max(queue.held());
            while let Some(done) = queue.pop() {
                duplicate.push(done.duplicate);
                optical.push(done.optical);
            }
        }
        queue.finish();
        while let Some(done) = queue.pop() {
            duplicate.push(done.duplicate);
            optical.push(done.optical);
        }
        assert!(
            most * 20 < records.len(),
            "held {most} of {}",
            records.len()
        );
        assert_eq!(duplicate, whole.duplicate);
        assert_eq!(optical, whole.optical);
        let ((all, optical_sets, non_optical), pairs) = queue.tracking();
        assert_eq!(all, whole.all_sets);
        assert_eq!(optical_sets, whole.optical_sets);
        assert_eq!(non_optical, whole.non_optical_sets);
        assert_eq!(pairs, whole.optical_pairs);
    }
}
