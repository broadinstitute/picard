//! `MarkDuplicates`: which record of a duplicate set keeps `0x400` clear, and what the metrics say.
//!
//! The tool's answer is one bit per record and a metrics table. It reads the file twice: the first
//! pass builds a `ReadEndsForMarkDuplicates` per record and sorts them, the second walks the file
//! again setting the flag on every index the first pass called a duplicate. What is ported here is
//! both passes, over records in memory or one record at a time ([`ReadEndsBuilder`], [`Flags`],
//! [`Tally`]); the sorting collections that spill to disk are not: the first pass keeps its read
//! ends in memory, packed as small as Picard's.
//!
//! # What decides a duplicate
//!
//! Not the bases. A record's position for this purpose is its UNCLIPPED 5' coordinate, which is
//! the unclipped start of a forward read and the unclipped end of a reverse one, so a soft-clipped
//! read and an unclipped one can be duplicates of each other and two reads with different
//! sequences at one position are. A pair is keyed by both ends and its orientation, a fragment by
//! its one end, and the two lists are walked separately: a fragment that shares its key with a
//! PAIR is always marked, whatever it scores.
//!
//! One record of each set keeps the bit clear, and which one is the SCORE's answer. The default
//! sums the mapped reference length over the pair and `SUM_OF_BASE_QUALITIES` sums the qualities
//! at or above 15, and the comparison is `>` rather than `>=`, so the FIRST of an equal-scoring
//! set is the one kept.
//!
//! # What makes a duplicate optical
//!
//! The read NAME, and nothing in the alignment. The default parsing takes the last three
//! colon-separated fields as tile, x and y, and REFUSES a name that has neither five nor seven
//! fields rather than parsing what it can. Two records are optical when they share a read group
//! and a tile and lie within the pixel distance on both axes, which is why the same two pairs are
//! optical or not depending only on what they are called.
//!
//! # What is not ported
//!
//!  * **the graph path of `OpticalDuplicateFinder`**, which runs for a set of three or more without
//!    a keeper and four or more with one, and clusters transitive neighbours with union-find. The
//!    fast path below is what the golden's sets of two exercise, and [`optical_duplicates`] says so
//!    rather than pretending;
//!  * **`RANDOM` scoring**, which hashes the read name with Murmur3 and is in no golden;
//!  * **the barcode HASH**: the reference keys a barcode by `Objects.hash` of the tag's value, and
//!    what the port compares is the value itself. The two agree except on a collision, which no
//!    fixture has;
//!
//! Ported from `picard.sam.markduplicates.MarkDuplicates`,
//! `picard.sam.markduplicates.util.AbstractMarkDuplicatesCommandLineProgram`,
//! `picard.sam.markduplicates.util.OpticalDuplicateFinder`, `picard.sam.util.ReadNameParser`,
//! `picard.sam.DuplicationMetrics` and `htsjdk.samtools.DuplicateScoringStrategy` in Picard 3.4.0.

pub mod murmur3;

use foldhash::{HashMap, HashMapExt};
use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::fs::File;
use std::hash::BuildHasher;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use htsjdk_bam::cigar::{Cigar, Op};

/// `DuplicateScoringStrategy.ScoringStrategy`, minus `RANDOM`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ScoringStrategy {
    SumOfBaseQualities,
    TotalMappedReferenceLength,
    /// `RANDOM`, which is not random: the read NAME is hashed with Murmur3 seeded at 1 and the low
    /// fourteen bits become the score, so both ends of a pair score alike and two runs over one
    /// file keep the same reads.
    Random,
}

/// `MarkDuplicates.DuplicateTaggingPolicy`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TaggingPolicy {
    DontTag,
    OpticalOnly,
    All,
}

/// `DuplicateType`, whose codes are what the `DT` tag carries.
pub const SEQUENCING_CODE: &str = "SQ";
pub const LIBRARY_CODE: &str = "LB";

/// The default pixel distance, `OpticalDuplicateFinder.DEFAULT_OPTICAL_DUPLICATE_DISTANCE`.
pub const DEFAULT_OPTICAL_DUPLICATE_DISTANCE: i32 = 100;

/// The arguments this port reads.
#[derive(Debug, Clone)]
pub struct Options {
    pub scoring: ScoringStrategy,
    pub remove_duplicates: bool,
    pub remove_sequencing_duplicates: bool,
    pub tagging_policy: TaggingPolicy,
    pub clear_dt: bool,
    pub optical_duplicate_pixel_distance: i32,
    /// `READ_NAME_REGEX`, of which only "the default" and "none" are ported: a custom regex is a
    /// `java.util.regex` pattern, and the port has no Java regex engine.
    pub parse_read_names: bool,
    /// `READ_NAME_REGEX`, which `parse_read_names` is false for when it is `null`.
    pub read_name_regex: ReadNameRegex,
    /// `MAX_OPTICAL_DUPLICATE_SET_SIZE`: a list handed to the optical finder that is longer than
    /// this gets no optical duplicates at all.
    pub max_optical_duplicate_set_size: i64,
    /// `BARCODE_TAG`, whose value splits one position into one set per barcode.
    pub barcode_tag: Option<String>,
    /// `READ_ONE_BARCODE_TAG` or `READ_TWO_BARCODE_TAG` is set: [`Record::barcode`] is then a
    /// [`barcode_key`], and a pair takes its read-one part from read one and its read-two part
    /// from read two.
    pub read_barcodes: bool,
    /// Not an argument of any tool: the two mate-cigar markers score a pair from ONE end, adding
    /// the mate's reference length off the `MC` tag (`DuplicateScoringStrategy.compare(..., true)`
    /// in `MarkQueue`), and `MarkDuplicates` scores each end alone. It decides which read of a set
    /// is kept, so the same file can come out marked differently under the two tools.
    pub assume_mate_cigar: bool,
}

impl Options {
    /// `useBarcodes`: any of the three barcode tags is set.
    pub fn uses_barcodes(&self) -> bool {
        self.barcode_tag.is_some() || self.read_barcodes
    }
}

/// What `areComparableForDuplicates` compares when a read barcode tag is set: the top-strand
/// normalized UMI, read one's barcode and read two's, as one string. The reference compares their
/// hashes, and `Objects.hash(null)` equals `Objects.hash("")` as `"".hashCode()` is the 0 of a
/// missing tag, so a missing value is the empty one here.
pub fn barcode_key(umi: Option<&str>, read_one: Option<&str>, read_two: Option<&str>) -> String {
    let [umi, read_one, read_two] = [umi, read_one, read_two].map(|part| part.unwrap_or(""));
    format!("{umi}\0{read_one}\0{read_two}")
}

impl Default for Options {
    /// The tool's own defaults: `TOTAL_MAPPED_REFERENCE_LENGTH`, no removal, no tagging, `CLEAR_DT`
    /// on and the default pixel distance.
    fn default() -> Self {
        Self {
            scoring: ScoringStrategy::TotalMappedReferenceLength,
            remove_duplicates: false,
            remove_sequencing_duplicates: false,
            tagging_policy: TaggingPolicy::DontTag,
            clear_dt: true,
            optical_duplicate_pixel_distance: DEFAULT_OPTICAL_DUPLICATE_DISTANCE,
            parse_read_names: true,
            read_name_regex: ReadNameRegex::Default,
            max_optical_duplicate_set_size: 300_000,
            barcode_tag: None,
            read_barcodes: false,
            assume_mate_cigar: false,
        }
    }
}

/// What the marking reads of a cigar: the reference length and the clips at either end, which
/// are all the unclipped coordinates and the reference-length score need. Twelve bytes in place of
/// the elements, because one is held per record of the file.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Span {
    pub reference_length: u32,
    /// The soft and hard clips before the first element that is neither.
    pub leading_clip: i32,
    /// The soft and hard clips after the last element that is neither.
    pub trailing_clip: i32,
}

impl Span {
    pub fn of(cigar: &Cigar) -> Self {
        let clip = |elements: &mut dyn Iterator<Item = &htsjdk_bam::cigar::CigarElement>| -> i32 {
            let mut clipped = 0i32;
            for element in elements {
                match element.op {
                    Op::S | Op::H => clipped += element.length as i32,
                    _ => break,
                }
            }
            clipped
        };
        Self {
            reference_length: cigar.reference_length(),
            leading_clip: clip(&mut cigar.elements.iter()),
            trailing_clip: clip(&mut cigar.elements.iter().rev()),
        }
    }

    /// `getUnclippedStart`, for a record aligned at `alignment_start` (one-based).
    pub fn unclipped_start(&self, alignment_start: i32) -> i32 {
        alignment_start - self.leading_clip
    }

    /// `getUnclippedEnd`, for a record aligned at `alignment_start` (one-based).
    pub fn unclipped_end(&self, alignment_start: i32) -> i32 {
        alignment_start + self.reference_length as i32 - 1 + self.trailing_clip
    }
}

/// `SUM_OF_BASE_QUALITIES` before the vendor discount: the qualities at or above 15, capped at
/// `Short.MAX_VALUE / 2`. It is the only thing the score reads of the qualities, so a record keeps
/// this and not them.
pub fn base_quality_score(qualities: &[u8]) -> i16 {
    let sum: i64 = qualities
        .iter()
        .filter(|quality| **quality >= 15)
        .map(|quality| i64::from(*quality))
        .sum();
    sum.min(i64::from(i16::MAX / 2)) as i16
}

/// One record, reduced to what the two passes read. The cigar, the qualities and the mate cigar
/// are kept as what is read of them ([`Span`], [`base_quality_score`] and the read length), so a
/// file's worth of these holds no per-record allocation but the name.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Record {
    pub name: String,
    pub flags: u16,
    /// `-1` where the record is unmapped.
    pub reference_index: i32,
    /// One-based, as the SAM field is.
    pub alignment_start: i32,
    /// The record's own cigar, as [`Span::of`] reads it.
    pub span: Span,
    /// The number of BASES, which is `SAMRecord.getReadLength` and what `toString` prints. Not the
    /// number of qualities: a read whose `QUAL` is `*` has none and still has its length.
    pub read_length: u32,
    /// [`base_quality_score`] of the record's qualities.
    pub base_quality_score: i16,
    pub mate_reference_index: i32,
    /// Shared between the records of one library, which is most of them.
    pub library: Arc<str>,
    /// The nth read group of the header, which is what `closeEnough` compares.
    pub read_group: i32,
    /// The record's own `RG` value, which `SAMUtils.getCanonicalRecordName` prefixes the name with
    /// to break a duplicate-score tie.
    pub read_group_id: Option<Arc<str>>,
    /// The value of `BARCODE_TAG`, where the record carries one; with
    /// [`Options::read_barcodes`], a [`barcode_key`].
    pub barcode: Option<String>,
    /// An incoming `DT`, which `CLEAR_DT` decides the fate of.
    pub existing_dt: Option<String>,
    /// The `MC` tag as [`Span::of`] reads it, which is what the mate-cigar markers read instead of
    /// waiting for the mate. `MarkDuplicates` itself does not look at it.
    pub mate_span: Option<Span>,
    /// The mate's alignment start, one-based, which the molecular identifier of a forward read is
    /// built from. `MarkDuplicates` reads the mate's position off the mate's own record instead.
    pub mate_alignment_start: i32,
}

impl Record {
    pub fn unmapped(&self) -> bool {
        self.flags & 0x4 != 0
    }
    pub fn paired(&self) -> bool {
        self.flags & 0x1 != 0
    }
    pub fn mate_unmapped(&self) -> bool {
        self.flags & 0x8 != 0
    }
    pub fn reverse_strand(&self) -> bool {
        self.flags & 0x10 != 0
    }
    /// `SAMRecord.getMateNegativeStrandFlag`, which the mate-cigar path needs to orient a pair
    /// from one end.
    pub fn mate_reverse_strand(&self) -> bool {
        self.flags & 0x20 != 0
    }
    pub fn first_of_pair(&self) -> bool {
        self.flags & 0x40 != 0
    }
    pub fn secondary_or_supplementary(&self) -> bool {
        self.flags & 0x100 != 0 || self.flags & 0x800 != 0
    }
    pub fn fails_vendor_quality(&self) -> bool {
        self.flags & 0x200 != 0
    }

    /// `SAMRecord.getUnclippedStart`: the alignment start walked back over the leading clips.
    pub fn unclipped_start(&self) -> i32 {
        self.span.unclipped_start(self.alignment_start)
    }

    /// `SAMRecord.getUnclippedEnd`: the alignment end walked forward over the trailing clips.
    /// An unmapped read's alignment end is `NO_ALIGNMENT_START` (0), whatever its position.
    pub fn unclipped_end(&self) -> i32 {
        if self.unmapped() {
            return self.span.trailing_clip;
        }
        self.span.unclipped_end(self.alignment_start)
    }

    /// `SAMUtils.getMateUnclippedStart`, off the `MC` tag, where the record carries one.
    pub fn mate_unclipped_start(&self) -> Option<i32> {
        Some(self.mate_span?.unclipped_start(self.mate_alignment_start))
    }

    /// `SAMUtils.getMateUnclippedEnd`, off the `MC` tag, where the record carries one.
    pub fn mate_unclipped_end(&self) -> Option<i32> {
        Some(self.mate_span?.unclipped_end(self.mate_alignment_start))
    }

    /// `buildReadEnds`: the 5' coordinate, which is the end the strand points away from.
    pub fn five_prime_coordinate(&self) -> i32 {
        if self.reverse_strand() {
            self.unclipped_end()
        } else {
            self.unclipped_start()
        }
    }
}

/// `DuplicateScoringStrategy.computeDuplicateScore`, for the two strategies that are measured.
///
/// The cap is `Short.MAX_VALUE / 2` on each half, so two long high-quality reads cannot overflow
/// the pair's sum, and a record that fails the vendor check is discounted by `Short.MIN_VALUE / 2`
/// AFTER the cap rather than before it.
pub fn duplicate_score(record: &Record, strategy: ScoringStrategy) -> i16 {
    duplicate_score_with(record, strategy, false)
}

/// `DuplicateScoringStrategy.computeDuplicateScore(record, strategy, assumeMateCigar)`.
///
/// `assume_mate_cigar` is what the two mate-cigar markers pass: under
/// `TOTAL_MAPPED_REFERENCE_LENGTH` a paired read with a mapped mate scores its OWN reference
/// length plus its MATE's, read off the `MC` tag, so a pair is scored as a pair from one end.
/// `MarkDuplicates` passes false and scores each end alone, which is why the same file can pick a
/// different read to keep under the two tools.
pub fn duplicate_score_with(
    record: &Record,
    strategy: ScoringStrategy,
    assume_mate_cigar: bool,
) -> i16 {
    let capped = |value: i64| -> i16 { value.min(i64::from(i16::MAX / 2)) as i16 };
    let mut score: i16 = match strategy {
        ScoringStrategy::SumOfBaseQualities => record.base_quality_score,
        ScoringStrategy::TotalMappedReferenceLength => {
            let own = if record.unmapped() {
                0
            } else {
                capped(i64::from(record.span.reference_length))
            };
            match (
                assume_mate_cigar,
                record.paired() && !record.mate_unmapped(),
            ) {
                (true, true) => own.wrapping_add(match &record.mate_span {
                    Some(span) => capped(i64::from(span.reference_length)),
                    // `SAMUtils.getMateCigar` returns null and the addition is of nothing; the
                    // caller has already refused a pair with no `MC` or dropped it.
                    None => 0,
                }),
                _ => own,
            }
        }
        // `score += hash & 0b11_1111_1111_1111; score -= Short.MIN_VALUE / 4;` -- the shift moves
        // the value off zero so that a vendor-failed read can be discounted twice, once per mate,
        // without underflowing.
        ScoringStrategy::Random => {
            let hashed = (crate::murmur3::hash_unencoded_chars(&record.name, 1)
                & 0b11_1111_1111_1111) as i16;
            hashed.wrapping_sub(i16::MIN / 4)
        }
    };
    if record.fails_vendor_quality() {
        score = score.wrapping_add(i16::MIN / 2);
    }
    score
}

/// A record's `RG` value, for [`Record::read_group_id`]: the shared copy from `known` (the
/// header's ids) where there is one, so a file of records holds one string per read group.
pub fn read_group_id(
    record: &htsjdk_bam::record::BamRecord,
    known: &[Arc<str>],
) -> Option<Arc<str>> {
    // `with_str` reads the block as it is, where `get` would decode every tag of the record.
    record
        .tags
        .with_str(htsjdk_bam::tag::Tag::new(b"RG"), |id| {
            shared_read_group_id(id, known)
        })
}

/// [`read_group_id`] of an `RG` value already read.
pub fn shared_read_group_id(id: Option<&str>, known: &[Arc<str>]) -> Option<Arc<str>> {
    let id = id?;
    Some(
        known
            .iter()
            .find(|k| ***k == *id)
            .cloned()
            .unwrap_or_else(|| Arc::from(id)),
    )
}

/// `SAMUtils.getCanonicalRecordName`: `RG:name`, or the name where there is no `RG`.
pub fn canonical_name(record: &Record) -> impl Iterator<Item = u8> + '_ {
    let rg = record.read_group_id.as_deref().map(str::as_bytes);
    rg.into_iter()
        .flat_map(|rg| rg.iter().chain(b":"))
        .chain(record.name.as_bytes())
        .copied()
}

/// `DuplicateScoringStrategy.compare(rec1, rec2, strategy, assumeMateCigar)`: paired first, the
/// HIGHER score first, then `getCanonicalRecordName` (`RG:name`, or the name with no `RG`).
pub fn duplicate_score_compare(
    left: &Record,
    right: &Record,
    strategy: ScoringStrategy,
    assume_mate_cigar: bool,
) -> std::cmp::Ordering {
    right
        .paired()
        .cmp(&left.paired())
        .then_with(|| {
            duplicate_score_with(right, strategy, assume_mate_cigar).cmp(&duplicate_score_with(
                left,
                strategy,
                assume_mate_cigar,
            ))
        })
        .then_with(|| canonical_name(left).cmp(canonical_name(right)))
}

/// `ReadEnds.getOrientationByte`, whose four values order a pair's two strands.
pub const F: u8 = 0;
pub const R: u8 = 1;
pub const FF: u8 = 2;
pub const FR: u8 = 3;
pub const RR: u8 = 4;
pub const RF: u8 = 5;

pub fn orientation_byte(read1_negative: bool, read2_negative: bool) -> u8 {
    if read1_negative {
        if read2_negative {
            RR
        } else {
            RF
        }
    } else if read2_negative {
        FR
    } else {
        FF
    }
}

/// A tile coordinate read off a read name, which is the whole of a record's physical location.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Location {
    pub tile: i16,
    pub x: i32,
    pub y: i32,
    pub known: bool,
}

/// `ReadNameParser.rapidParseInt`: digits until the first thing that is not one.
///
/// It is not `Integer.parseInt`: a field of digits followed by letters parses to the digits, and a
/// field with no digits at all is a `NumberFormatException`, which the caller turns into "no
/// location" rather than into a failure.
pub fn rapid_parse_int(text: &str) -> Option<i32> {
    let bytes = text.as_bytes();
    let mut index = 0;
    let negative = bytes.first() == Some(&b'-');
    if negative {
        index = 1;
    }
    let mut value: i32 = 0;
    let mut digits = false;
    while index < bytes.len() {
        let byte = bytes[index];
        if byte.is_ascii_digit() {
            value = value.wrapping_mul(10).wrapping_add(i32::from(byte - b'0'));
            digits = true;
            index += 1;
        } else {
            break;
        }
    }
    if !digits {
        return None;
    }
    Some(if negative { -value } else { value })
}

/// `ReadNameParser.readLocationInformation` with the default regex.
///
/// The last three colon-separated fields are tile, x and y, and the name is REFUSED unless it has
/// exactly five or seven fields: a name with six is not half-parsed, it has no location at all.
pub fn location(name: &str) -> Location {
    let fields: Vec<&str> = name.split(':').collect();
    if fields.len() < 3 {
        return Location::default();
    }
    if fields.len() != 5 && fields.len() != 7 {
        return Location::default();
    }
    let last_three = &fields[fields.len() - 3..];
    let mut parsed = [0i32; 3];
    for (slot, field) in parsed.iter_mut().zip(last_three) {
        match rapid_parse_int(field) {
            Some(value) => *slot = value,
            None => return Location::default(),
        }
    }
    Location {
        tile: parsed[0] as i16,
        x: parsed[1],
        y: parsed[2],
        known: true,
    }
}

/// `READ_NAME_REGEX`: the optimised default, `null` (no locations at all), or a pattern.
#[derive(Debug, Clone, Default)]
pub enum ReadNameRegex {
    #[default]
    Default,
    Off,
    /// The pattern, anchored at both ends because `Matcher.matches` is.
    Pattern(regex::Regex),
}

impl ReadNameRegex {
    /// The argument as given: absent or the default's own text is the default, `null` is off.
    pub fn from_arg(value: Option<&str>) -> Result<Self, String> {
        match value {
            None
            | Some("<optimized capture of last three ':' separated fields as numeric values>") => {
                Ok(ReadNameRegex::Default)
            }
            Some("null") => Ok(ReadNameRegex::Off),
            Some(pattern) => regex::Regex::new(&format!("^(?:{pattern})$"))
                .map(ReadNameRegex::Pattern)
                .map_err(|e| format!("java.util.regex.PatternSyntaxException: {e}")),
        }
    }

    pub fn is_off(&self) -> bool {
        matches!(self, ReadNameRegex::Off)
    }
}

/// `Integer.parseInt`: an optional sign and decimal digits, nothing else, within `int`.
fn java_parse_int(text: &str) -> Option<i32> {
    let digits = text.strip_prefix(['+', '-']).unwrap_or(text);
    if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    text.parse::<i32>().ok()
}

/// `ReadNameParser.readLocationInformation` under any `READ_NAME_REGEX`: groups one to three of
/// a whole-name match are the tile (cast to `short`), x and y.
pub fn location_with(name: &str, regex: &ReadNameRegex) -> Location {
    match regex {
        ReadNameRegex::Default => location(name),
        ReadNameRegex::Off => Location::default(),
        ReadNameRegex::Pattern(pattern) => {
            let Some(groups) = pattern.captures(name) else {
                return Location::default();
            };
            let field = |i: usize| groups.get(i).and_then(|m| java_parse_int(m.as_str()));
            match (field(1), field(2), field(3)) {
                (Some(tile), Some(x), Some(y)) => Location {
                    tile: tile as i16,
                    x,
                    y,
                    known: true,
                },
                _ => Location::default(),
            }
        }
    }
}

/// `ReadEndsForMarkDuplicates`: one record's, or one pair's, position and score.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ReadEnds {
    pub library: Arc<str>,
    pub read1_reference_index: i32,
    pub read1_coordinate: i32,
    pub read2_reference_index: i32,
    pub read2_coordinate: i32,
    pub orientation: u8,
    pub orientation_for_optical_duplicates: u8,
    pub read1_index_in_file: usize,
    pub read2_index_in_file: usize,
    pub score: i16,
    pub location: Location,
    pub read_group: i32,
    pub barcode: Option<String>,
    pub is_optical_duplicate: bool,
}

impl ReadEnds {
    /// `ReadEnds.isPaired`, which is a mate reference index and not the paired FLAG: a read whose
    /// mate is unmapped is a fragment here.
    pub fn is_paired(&self) -> bool {
        self.read2_reference_index != -1
    }
}

/// `MarkDuplicates.buildReadEnds`, over one record.
pub fn build_read_ends(record: &Record, index: usize, options: &Options) -> ReadEnds {
    ReadEnds {
        library: record.library.clone(),
        read1_reference_index: record.reference_index,
        read1_coordinate: record.five_prime_coordinate(),
        read2_reference_index: if record.paired() && !record.mate_unmapped() {
            record.mate_reference_index
        } else {
            -1
        },
        read2_coordinate: -1,
        orientation: if record.reverse_strand() { R } else { F },
        orientation_for_optical_duplicates: 0,
        read1_index_in_file: index,
        read2_index_in_file: index,
        score: duplicate_score_with(record, options.scoring, options.assume_mate_cigar),
        location: if options.parse_read_names {
            location_with(&record.name, &options.read_name_regex)
        } else {
            Location::default()
        },
        read_group: record.read_group,
        barcode: record.barcode.clone().filter(|_| options.uses_barcodes()),
        is_optical_duplicate: false,
    }
}

/// `OpticalDuplicateFinder.closeEnough`: the same read group, the same tile, and within the
/// distance on both axes. Two ends at one index are never compared, which is object identity in
/// the reference and an index here.
fn close_enough(left: &ReadEnds, right: &ReadEnds, distance: i32) -> bool {
    left.location.known
        && right.location.known
        && left.read_group == right.read_group
        && left.location.tile == right.location.tile
        && (left.location.x - right.location.x).abs() <= distance
        && (left.location.y - right.location.y).abs() <= distance
}

/// `OpticalDuplicateFinder.findOpticalDuplicates`: the fast path for a small set, the graph for a
/// larger one.
///
/// The threshold is read off the keeper the CALLER passed, not off the one that survives the
/// location check: a keeper without a location still puts a set of three on the fast path.
///
/// On the fast path the keeper is compared to everyone first, and then every other pair is
/// compared once, with the one already flagged left alone so a chain of two does not flag both.
pub fn optical_duplicates(list: &[ReadEnds], keeper: Option<usize>, distance: i32) -> Vec<bool> {
    let mut flags = vec![false; list.len()];
    if list.len() < 2 {
        return flags;
    }
    let threshold = if keeper.is_none() { 3 } else { 4 };
    // `keeperOrNull`: a keeper with no location is no keeper.
    let keeper = keeper.filter(|index| list[*index].location.known);
    if list.len() >= threshold {
        return optical_duplicates_with_graph(list, keeper, distance);
    }
    if let Some(keeper) = keeper {
        for (index, other) in list.iter().enumerate() {
            flags[index] = index != keeper && close_enough(&list[keeper], other, distance);
        }
    }
    for left in 0..list.len() {
        if Some(left) == keeper {
            continue;
        }
        for right in (left + 1)..list.len() {
            if Some(right) == keeper {
                continue;
            }
            if flags[left] && flags[right] {
                continue;
            }
            if close_enough(&list[left], &list[right], distance) {
                let index = if flags[right] { left } else { right };
                flags[index] = true;
            }
        }
    }
    flags
}

/// `getOpticalDuplicatesFlagWithGraph`: cluster the ends that lie within the distance of each
/// other, then keep one read per cluster and flag the rest.
///
/// The clustering is what the fast path cannot do. Three ends in a row, each within the distance
/// of the next but the outer two further apart than that, are ONE optical cluster here and two
/// unrelated pairs there, so the count differs by one on exactly the shape a pairwise test gets
/// wrong.
///
/// Three details decide the answer.
///
/// The edges are only ever drawn inside a bucket of `(read group, tile)`, and the bucket key is
/// `(read group << 16) + tile` -- an integer, so two different pairs sharing that value share a
/// bucket. Inside one, the comparison drops the read-group and tile tests it no longer needs and
/// compares the two coordinates alone.
///
/// An end with no location joins no bucket and is a cluster of its own, which is why it is never
/// flagged.
///
/// The read kept in a cluster is the one with the SMALLEST x, ties broken by the smallest y --
/// except in the keeper's own cluster, where the keeper is kept whatever its coordinates are. The
/// walk over the ends is in index order, so a smaller read met later displaces the one already
/// held and flags it.
fn optical_duplicates_with_graph(
    list: &[ReadEnds],
    keeper: Option<usize>,
    distance: i32,
) -> Vec<bool> {
    let mut flags = vec![false; list.len()];

    // The graph's clusters, as a union-find over the ends' indices.
    let mut parent: Vec<usize> = (0..list.len()).collect();
    fn find(parent: &mut [usize], index: usize) -> usize {
        let mut root = index;
        while parent[root] != root {
            root = parent[root];
        }
        let mut walk = index;
        while parent[walk] != root {
            let next = parent[walk];
            parent[walk] = root;
            walk = next;
        }
        root
    }

    let mut buckets: Vec<(i32, Vec<usize>)> = Vec::new();
    for (index, end) in list.iter().enumerate() {
        if !end.location.known {
            continue;
        }
        let key = (end.read_group << 16) + i32::from(end.location.tile);
        match buckets.iter_mut().find(|(existing, _)| *existing == key) {
            Some((_, members)) => members.push(index),
            None => buckets.push((key, vec![index])),
        }
    }
    for (_, members) in &buckets {
        for (position, left) in members.iter().enumerate() {
            for right in &members[position + 1..] {
                // `closeEnoughShort`: the bucket has already settled the read group and the tile.
                if (list[*left].location.x - list[*right].location.x).abs() <= distance
                    && (list[*left].location.y - list[*right].location.y).abs() <= distance
                {
                    let a = find(&mut parent, *left);
                    let b = find(&mut parent, *right);
                    if a != b {
                        parent[a] = b;
                    }
                }
            }
        }
    }
    let cluster: Vec<usize> = (0..list.len())
        .map(|index| find(&mut parent, index))
        .collect();

    // `clusterToRepresentativeRead`, walked in index order. The reference's map is keyed on the
    // end's index, and every key is smaller than the table it lives in, so its iteration is that
    // order too.
    let mut representative: Vec<Option<usize>> = vec![None; list.len()];
    if let Some(keeper) = keeper {
        representative[cluster[keeper]] = Some(keeper);
    }
    let keeper_cluster = keeper.map(|index| cluster[index]);
    for index in 0..list.len() {
        let group = cluster[index];
        match representative[group] {
            Some(held) if Some(index) != keeper => {
                let smaller = list[index].location.x < list[held].location.x
                    || (list[index].location.x == list[held].location.x
                        && list[index].location.y < list[held].location.y);
                if keeper_cluster != Some(group) && smaller {
                    flags[held] = true;
                    representative[group] = Some(index);
                } else {
                    flags[index] = true;
                }
            }
            Some(_) => {}
            None => representative[group] = Some(index),
        }
    }
    flags
}

/// `DuplicationMetrics`, the row one library gets.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Metrics {
    pub library: String,
    pub unpaired_reads_examined: i64,
    pub read_pairs_examined: i64,
    pub secondary_or_supplementary: i64,
    pub unmapped_reads: i64,
    pub unpaired_read_duplicates: i64,
    pub read_pair_duplicates: i64,
    pub read_pair_optical_duplicates: i64,
    pub percent_duplication: f64,
    pub estimated_library_size: Option<i64>,
}

/// `DuplicationMetrics.f`, the function the bisection finds a root of.
fn f(x: f64, c: f64, n: f64) -> f64 {
    c / x - 1.0 + (-n / x).exp()
}

/// `DuplicationMetrics.estimateLibrarySize`: forty bisections, and `None` where there is nothing
/// to estimate from.
pub fn estimate_library_size(read_pairs: i64, unique_read_pairs: i64) -> Option<i64> {
    let duplicates = read_pairs - unique_read_pairs;
    if read_pairs <= 0 || duplicates <= 0 {
        return None;
    }
    let unique = unique_read_pairs as f64;
    let pairs = read_pairs as f64;
    let mut m = 1.0;
    let mut big = 100.0;
    if unique_read_pairs >= read_pairs || f(m * unique, unique, pairs) < 0.0 {
        // `IllegalStateException` in the reference, which no caller of it recovers from.
        return None;
    }
    while f(big * unique, unique, pairs) > 0.0 {
        big *= 10.0;
    }
    for _ in 0..40 {
        let r = (m + big) / 2.0;
        let u = f(r * unique, unique, pairs);
        if u == 0.0 {
            break;
        } else if u > 0.0 {
            m = r;
        } else {
            big = r;
        }
    }
    Some((unique * (m + big) / 2.0) as i64)
}

/// `DuplicationMetrics.estimateRoi`.
pub fn estimate_roi(estimated_library_size: i64, x: f64, pairs: i64, unique_pairs: i64) -> f64 {
    let size = estimated_library_size as f64;
    size * (1.0 - (-(x * pairs as f64) / size).exp()) / unique_pairs as f64
}

/// `DuplicationMetrics.calculateRoiHistogram`: one hundred bins, `x` from 1 to 100.
pub fn roi_histogram(metrics: &Metrics) -> Option<Vec<(f64, f64)>> {
    let size = metrics.estimated_library_size?;
    let unique = metrics.read_pairs_examined - metrics.read_pair_duplicates;
    let mut bins = Vec::with_capacity(100);
    for step in 1..=100 {
        let x = f64::from(step);
        bins.push((
            x,
            estimate_roi(size, x, metrics.read_pairs_examined, unique),
        ));
    }
    Some(bins)
}

/// What one run decided, one entry per input record.
#[derive(Debug, Clone, PartialEq)]
pub struct Marking {
    /// `setDuplicateReadFlag`.
    pub duplicate: Vec<bool>,
    /// Whether the record's index was in the optical collection, which is what the `DT` tag and
    /// `REMOVE_SEQUENCING_DUPLICATES` both read.
    pub optical: Vec<bool>,
    /// The `DT` tag the record ends up with, which is `CLEAR_DT`'s answer and then the policy's.
    pub duplicate_type: Vec<Option<String>>,
    /// Whether the record is written at all.
    pub written: Vec<bool>,
    /// One row per library, in the order the libraries were first seen.
    pub metrics: Vec<Metrics>,
    /// `duplicateCountHist`, `opticalDuplicateCountHist` and `nonOpticalDuplicateCountHist`: how
    /// many duplicate SETS there were of each size, which the metrics file prints beside the ROI.
    pub all_sets: Vec<(f64, f64)>,
    pub optical_sets: Vec<(f64, f64)>,
    pub non_optical_sets: Vec<(f64, f64)>,
    /// `TAG_DUPLICATE_SET_MEMBERS`: for each record in a duplicate set of pairs, the index in the
    /// file of the set's representative read (its best end's first read) and the set's size,
    /// which the `DI` and `DS` tags carry.
    pub duplicate_set: Vec<Option<(usize, usize)>>,
}

/// `Histogram.increment`, which adds to the bin or creates it.
pub fn increment(histogram: &mut Vec<(f64, f64)>, bin: f64, by: f64) {
    match histogram.iter_mut().find(|(id, _)| *id == bin) {
        Some((_, count)) => *count += by,
        None => histogram.push((bin, by)),
    }
}

/// The key a chunk is cut on: `areComparableForDuplicates`. It borrows its strings, because
/// there is one per read end.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
struct Key<'a> {
    library: &'a str,
    barcode: Option<&'a str>,
    read1_reference_index: i32,
    read1_coordinate: i32,
    orientation: u8,
    read2: Option<(i32, i32)>,
}

/// The key of `ends`, with the strings borrowed from somewhere that outlives it.
fn key_with<'a>(
    library: &'a str,
    barcode: Option<&'a str>,
    ends: &ReadEnds,
    compare_read2: bool,
) -> Key<'a> {
    Key {
        library,
        barcode,
        read1_reference_index: ends.read1_reference_index,
        read1_coordinate: ends.read1_coordinate,
        orientation: ends.orientation,
        read2: compare_read2.then_some((ends.read2_reference_index, ends.read2_coordinate)),
    }
}

/// The best of a set: the FIRST with the highest score, because the comparison is `>`.
fn best(list: &[ReadEnds]) -> usize {
    let mut best_index = 0;
    let mut max = 0i16;
    for (index, ends) in list.iter().enumerate() {
        if ends.score > max || index == 0 {
            max = ends.score;
            best_index = index;
        }
    }
    best_index
}

/// Both passes: which indexes are duplicates, which of those are optical, and the metrics.
///
/// The records are taken in the file's own order, which for a coordinate-sorted file is the order
/// the writing pass walks. The reference sorts its read ends and cuts chunks on equal keys; the
/// port groups by the same key, which is the same partition without the spill to disk.
pub fn mark(records: &[Record], options: &Options) -> Marking {
    mark_sorted(records, options, false)
}

/// [`mark`], with the header's sort order. Under `queryname` every read end takes the index of the
/// FIRST record of its run of one read name rather than its own, and the second pass flags the
/// whole run (see [`Flags`]).
///
/// The pieces are public for a caller that streams the file twice instead of holding it:
/// [`ReadEndsBuilder`] over the first pass, [`Flags`] and [`Tally`] over the second.
pub fn mark_sorted(records: &[Record], options: &Options, queryname: bool) -> Marking {
    let mut ends = ReadEndsBuilder::new(options, queryname);
    // Nothing spills without `spilling`, and only a spill does I/O.
    for record in records {
        ends.push(record).expect("an in-memory pass does no I/O");
    }
    let mut decisions = ends.decide().expect("an in-memory pass does no I/O");
    let optical_pairs = std::mem::take(&mut decisions.optical_pairs);
    let (all_sets, optical_sets, non_optical_sets) = (
        std::mem::take(&mut decisions.all_sets),
        std::mem::take(&mut decisions.optical_sets),
        std::mem::take(&mut decisions.non_optical_sets),
    );
    let mut flags = Flags::new(decisions, queryname);
    let mut duplicate = Vec::with_capacity(records.len());
    let mut optical = Vec::with_capacity(records.len());
    let mut duplicate_set = Vec::with_capacity(records.len());
    for record in records {
        let (d, o, set) = flags.next(
            &record.name,
            record.secondary_or_supplementary() || record.unmapped(),
        );
        duplicate.push(d);
        optical.push(o);
        duplicate_set.push(set);
    }
    let mut marking = write(
        Tally::default(),
        records,
        options,
        &duplicate,
        &optical,
        Some(&optical_pairs),
    );
    marking.all_sets = all_sets;
    marking.optical_sets = optical_sets;
    marking.non_optical_sets = non_optical_sets;
    marking.duplicate_set = duplicate_set;
    marking
}

/// A [`ReadEnds`] as the first pass keeps it, in 64 bytes as Picard's own are: the strings are
/// numbers into the pass's [`Strings`], and nothing is allocated per end.
#[derive(Debug, Clone, Copy)]
struct Packed {
    read1_index_in_file: usize,
    read2_index_in_file: usize,
    read1_reference_index: i32,
    read1_coordinate: i32,
    read2_reference_index: i32,
    read2_coordinate: i32,
    read_group: i32,
    library: u32,
    /// `u32::MAX` for none.
    barcode: u32,
    location: Location,
    score: i16,
    orientation: u8,
    orientation_for_optical_duplicates: u8,
}

const _: () = assert!(std::mem::size_of::<Packed>() == 64);

/// [`Packed::order`]: the chunk's key, then the order inside a chunk.
type Order = (
    u32,
    u32,
    i32,
    i32,
    u8,
    i32,
    i32,
    (i32, i32, i32),
    usize,
    usize,
);

impl Packed {
    /// `ReadEndsMDComparator`: library, barcode, read1, orientation, read2, the physical location
    /// and the indexes in the file. Equal keys are next to one another, each chunk in the order
    /// [`chunks`] sorts one into; the libraries and barcodes go by their numbers, which only
    /// changes the order the chunks come in.
    fn order(&self) -> Order {
        let l = self.location;
        let location = if l.known {
            (i32::from(l.tile), l.x, l.y)
        } else {
            (-1, -1, -1)
        };
        (
            self.library,
            self.barcode,
            self.read1_reference_index,
            self.read1_coordinate,
            self.orientation,
            self.read2_reference_index,
            self.read2_coordinate,
            location,
            self.read1_index_in_file,
            self.read2_index_in_file,
        )
    }

    /// The bytes of one end in a spilled run.
    const BYTES: usize = 59;

    fn write_to(&self, out: &mut impl Write) -> io::Result<()> {
        let mut bytes = [0u8; Self::BYTES];
        let mut at = 0;
        let mut put = |field: &[u8]| {
            bytes[at..at + field.len()].copy_from_slice(field);
            at += field.len();
        };
        put(&(self.read1_index_in_file as u64).to_le_bytes());
        put(&(self.read2_index_in_file as u64).to_le_bytes());
        put(&self.read1_reference_index.to_le_bytes());
        put(&self.read1_coordinate.to_le_bytes());
        put(&self.read2_reference_index.to_le_bytes());
        put(&self.read2_coordinate.to_le_bytes());
        put(&self.read_group.to_le_bytes());
        put(&self.library.to_le_bytes());
        put(&self.barcode.to_le_bytes());
        put(&self.location.tile.to_le_bytes());
        put(&self.location.x.to_le_bytes());
        put(&self.location.y.to_le_bytes());
        put(&[u8::from(self.location.known)]);
        put(&self.score.to_le_bytes());
        put(&[self.orientation, self.orientation_for_optical_duplicates]);
        out.write_all(&bytes)
    }

    /// The next end of a run, `None` at its end.
    fn read_from(input: &mut BufReader<File>) -> io::Result<Option<Packed>> {
        if input.fill_buf()?.is_empty() {
            return Ok(None);
        }
        let mut bytes = [0u8; Self::BYTES];
        input.read_exact(&mut bytes)?;
        let mut at = 0;
        let mut take = |n: usize| {
            at += n;
            &bytes[at - n..at]
        };
        let u64_at = |b: &[u8]| u64::from_le_bytes(b.try_into().expect("8 bytes")) as usize;
        let i32_at = |b: &[u8]| i32::from_le_bytes(b.try_into().expect("4 bytes"));
        let read1_index_in_file = u64_at(take(8));
        let read2_index_in_file = u64_at(take(8));
        let read1_reference_index = i32_at(take(4));
        let read1_coordinate = i32_at(take(4));
        let read2_reference_index = i32_at(take(4));
        let read2_coordinate = i32_at(take(4));
        let read_group = i32_at(take(4));
        let library = i32_at(take(4)) as u32;
        let barcode = i32_at(take(4)) as u32;
        let tile = i16::from_le_bytes(take(2).try_into().expect("2 bytes"));
        let x = i32_at(take(4));
        let y = i32_at(take(4));
        let known = take(1)[0] != 0;
        let score = i16::from_le_bytes(take(2).try_into().expect("2 bytes"));
        let orientations = take(2);
        Ok(Some(Packed {
            read1_index_in_file,
            read2_index_in_file,
            read1_reference_index,
            read1_coordinate,
            read2_reference_index,
            read2_coordinate,
            read_group,
            library,
            barcode,
            location: Location { tile, x, y, known },
            score,
            orientation: orientations[0],
            orientation_for_optical_duplicates: orientations[1],
        }))
    }
}

/// Where the read ends go once RAM holds `max_in_ram` of a list: Picard's `SortingCollection`
/// of `ReadEndsForMarkDuplicates`, whose `maxInMemory` the caller works out.
///
/// It mirrors `sort_sam::SortingCollection` rather than calling it, as this module needs nothing
/// but std and the crates it already names.
#[derive(Debug, Clone)]
pub struct Spill {
    pub max_in_ram: usize,
    pub tmp_dir: PathBuf,
}

/// How many runs are merged at once, as in SortSam: merging the runs so far into one run first
/// gives the same order, since they all come before the runs still to come.
const MAX_OPEN_RUNS: usize = 256;

/// One list of read ends, the pairs or the fragments: in RAM, and in sorted runs on disk.
#[derive(Default)]
struct EndList {
    ram: Vec<Packed>,
    runs: Vec<File>,
    /// How many ends have gone to disk, so that an end's place in the list is still a number.
    spilled: usize,
}

impl EndList {
    fn len(&self) -> usize {
        self.spilled + self.ram.len()
    }

    /// `add`: spill first when RAM is already full, as `SortingCollection` does.
    fn push(&mut self, ends: Packed, spill: Option<&Spill>) -> io::Result<()> {
        if let Some(spill) = spill {
            if self.ram.len() >= spill.max_in_ram.max(1) {
                self.spill(&spill.tmp_dir)?;
            }
        }
        self.ram.push(ends);
        Ok(())
    }

    fn spill(&mut self, dir: &Path) -> io::Result<()> {
        // Stable, so ends that tie keep the order they came in, as they do in [`chunks`].
        self.ram.sort_by_key(Packed::order);
        self.spilled += self.ram.len();
        let run = write_run(dir, self.ram.drain(..).map(Ok))?;
        self.runs.push(run);
        if self.runs.len() == MAX_OPEN_RUNS {
            let merged = Merge::new(std::mem::take(&mut self.runs))?;
            let run = write_run(dir, merged)?;
            self.runs.push(run);
        }
        Ok(())
    }

    /// The chunks of this list, from RAM when nothing spilled and from a merge of the runs when
    /// something did.
    fn chunks<'a>(
        &'a mut self,
        strings: &'a Strings,
        compare_read2: bool,
        spill: Option<&Spill>,
    ) -> io::Result<Box<dyn Iterator<Item = io::Result<Vec<ReadEnds>>> + 'a>> {
        if self.runs.is_empty() {
            return Ok(Box::new(chunks(&self.ram, strings, compare_read2).map(Ok)));
        }
        if !self.ram.is_empty() {
            let dir = &spill.expect("a list with runs was given a spill").tmp_dir;
            self.spill(dir)?;
        }
        let mut merge = Merge::new(std::mem::take(&mut self.runs))?.peekable();
        Ok(Box::new(std::iter::from_fn(move || {
            let first = match merge.next()? {
                Ok(first) => first,
                Err(e) => return Some(Err(e)),
            };
            let key = strings.key(&first, compare_read2);
            let mut chunk = vec![strings.unpack(&first)];
            while let Some(Ok(next)) = merge.peek() {
                if strings.key(next, compare_read2) != key {
                    break;
                }
                chunk.push(strings.unpack(next));
                merge.next();
            }
            if let Some(Err(_)) = merge.peek() {
                if let Some(Err(e)) = merge.next() {
                    return Some(Err(e));
                }
            }
            Some(Ok(chunk))
        })))
    }
}

/// Writes ends to a fresh file in `dir`, unlinked at once so nothing is left behind, and rewound
/// for reading.
fn write_run(dir: &Path, ends: impl Iterator<Item = io::Result<Packed>>) -> io::Result<File> {
    static NEXT: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let n = NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let path = dir.join(format!("readends.{}.{n}.tmp", std::process::id()));
    let file = File::options()
        .read(true)
        .write(true)
        .create_new(true)
        .open(&path)?;
    // shortcut: unlinking an open file keeps it readable on Unix only; Windows is not a target.
    std::fs::remove_file(&path)?;
    let mut out = BufWriter::new(file);
    for ends in ends {
        ends?.write_to(&mut out)?;
    }
    let mut file = out.into_inner().map_err(|e| e.into_error())?;
    file.seek(SeekFrom::Start(0))?;
    Ok(file)
}

/// A k-way merge of sorted runs. Of two ends that tie, the one from the earlier run comes first,
/// which is the order they were added in.
struct Merge {
    runs: Vec<BufReader<File>>,
    heads: Vec<Option<Packed>>,
    heap: BinaryHeap<Reverse<(Order, usize)>>,
}

impl Merge {
    fn new(files: Vec<File>) -> io::Result<Merge> {
        let mut merge = Merge {
            heads: vec![None; files.len()],
            runs: files.into_iter().map(BufReader::new).collect(),
            heap: BinaryHeap::new(),
        };
        for run in 0..merge.runs.len() {
            merge.refill(run)?;
        }
        Ok(merge)
    }

    fn refill(&mut self, run: usize) -> io::Result<()> {
        if let Some(ends) = Packed::read_from(&mut self.runs[run])? {
            self.heap.push(Reverse((ends.order(), run)));
            self.heads[run] = Some(ends);
        }
        Ok(())
    }
}

impl Iterator for Merge {
    type Item = io::Result<Packed>;

    fn next(&mut self) -> Option<io::Result<Packed>> {
        let Reverse((_, run)) = self.heap.pop()?;
        let ends = self.heads[run]
            .take()
            .expect("a run on the heap has a head");
        Some(self.refill(run).map(|()| ends))
    }
}

/// The libraries and barcodes the packed ends point at, each held once.
#[derive(Debug, Default)]
struct Strings {
    libraries: Vec<Arc<str>>,
    barcodes: Vec<String>,
    barcode_numbers: HashMap<String, u32>,
}

impl Strings {
    fn pack(&mut self, ends: ReadEnds) -> Packed {
        let library = match self.libraries.iter().position(|l| *l == ends.library) {
            Some(position) => position,
            None => {
                self.libraries.push(ends.library);
                self.libraries.len() - 1
            }
        } as u32;
        let barcode = match ends.barcode {
            None => u32::MAX,
            Some(barcode) => self.barcode_number(barcode),
        };
        Packed {
            read1_index_in_file: ends.read1_index_in_file,
            read2_index_in_file: ends.read2_index_in_file,
            read1_reference_index: ends.read1_reference_index,
            read1_coordinate: ends.read1_coordinate,
            read2_reference_index: ends.read2_reference_index,
            read2_coordinate: ends.read2_coordinate,
            read_group: ends.read_group,
            library,
            barcode,
            location: ends.location,
            score: ends.score,
            orientation: ends.orientation,
            orientation_for_optical_duplicates: ends.orientation_for_optical_duplicates,
        }
    }

    fn barcode_number(&mut self, barcode: String) -> u32 {
        match self.barcode_numbers.get(&barcode) {
            Some(&number) => number,
            None => {
                let number = self.barcodes.len() as u32;
                self.barcodes.push(barcode.clone());
                self.barcode_numbers.insert(barcode, number);
                number
            }
        }
    }

    /// The pair's [`barcode_key`]: the first end's, with the part the second end's record sets
    /// (read one's for a first of pair, read two's otherwise) taken from the second end's.
    fn pair_barcode(&mut self, first: u32, second: u32, second_first_of_pair: bool) -> u32 {
        let parts = |number: u32| -> Vec<String> {
            let key = self
                .barcodes
                .get(number as usize)
                .map_or("", String::as_str);
            let mut parts: Vec<String> = key.split('\0').map(str::to_string).collect();
            parts.resize(3, String::new());
            parts
        };
        let mut pair = parts(first);
        let slot = if second_first_of_pair { 1 } else { 2 };
        pair[slot] = std::mem::take(&mut parts(second)[slot]);
        self.barcode_number(pair.join("\0"))
    }

    fn unpack(&self, packed: &Packed) -> ReadEnds {
        ReadEnds {
            library: self.libraries[packed.library as usize].clone(),
            read1_reference_index: packed.read1_reference_index,
            read1_coordinate: packed.read1_coordinate,
            read2_reference_index: packed.read2_reference_index,
            read2_coordinate: packed.read2_coordinate,
            orientation: packed.orientation,
            orientation_for_optical_duplicates: packed.orientation_for_optical_duplicates,
            read1_index_in_file: packed.read1_index_in_file,
            read2_index_in_file: packed.read2_index_in_file,
            score: packed.score,
            location: packed.location,
            read_group: packed.read_group,
            barcode: self.barcodes.get(packed.barcode as usize).cloned(),
            is_optical_duplicate: false,
        }
    }

    fn key(&self, packed: &Packed, compare_read2: bool) -> Key<'_> {
        Key {
            library: &self.libraries[packed.library as usize],
            barcode: self
                .barcodes
                .get(packed.barcode as usize)
                .map(String::as_str),
            read1_reference_index: packed.read1_reference_index,
            read1_coordinate: packed.read1_coordinate,
            orientation: packed.orientation,
            read2: compare_read2.then_some((packed.read2_reference_index, packed.read2_coordinate)),
        }
    }
}

/// The first pass, one record at a time: the read ends of the fragments and of the pairs, which
/// is all the pass keeps of a record.
pub struct ReadEndsBuilder<'o> {
    options: &'o Options,
    queryname: bool,
    pairs: EndList,
    fragments: EndList,
    strings: Strings,
    // `tmp`, the map from a read group and a name to the first end of a pair seen. A key is in it
    // at most once: its second record takes it out. The end itself is the fragment already pushed,
    // so the map holds its place in `fragments`: a whole end per slot was most of its memory.
    pending: HashMap<(i32, Box<str>), usize>,
    // The pending ends whose fragment went to disk, kept by their place in `fragments`.
    spilled_pending: HashMap<usize, Packed>,
    spill: Option<Spill>,
    // The name of the current run, and `duplicateIndex`, the index of its first record.
    run_name: String,
    run_start: usize,
    records: usize,
}

impl<'o> ReadEndsBuilder<'o> {
    pub fn new(options: &'o Options, queryname: bool) -> Self {
        ReadEndsBuilder {
            options,
            queryname,
            pairs: EndList::default(),
            fragments: EndList::default(),
            strings: Strings::default(),
            pending: HashMap::new(),
            spilled_pending: HashMap::new(),
            spill: None,
            run_name: String::new(),
            run_start: 0,
            records: 0,
        }
    }

    /// Spill each list to `spill.tmp_dir` once `spill.max_in_ram` of its ends are in RAM.
    pub fn spilling(mut self, spill: Spill) -> Self {
        self.spill = Some(spill);
        self
    }

    /// A fragment end, the pending ends it would take to disk kept aside first.
    fn push_fragment(&mut self, fragment: Packed) -> io::Result<()> {
        if let Some(spill) = &self.spill {
            if self.fragments.ram.len() >= spill.max_in_ram.max(1) {
                let base = self.fragments.spilled;
                for &at in self.pending.values() {
                    if at >= base {
                        self.spilled_pending
                            .insert(at, self.fragments.ram[at - base]);
                    }
                }
            }
        }
        self.fragments.push(fragment, self.spill.as_ref())
    }

    /// The next record of the file. Only a spill to disk can fail.
    pub fn push(&mut self, record: &Record) -> io::Result<()> {
        let options = self.options;
        let record_index = self.records;
        self.records += 1;
        if self.queryname && (record_index == 0 || record.name != self.run_name) {
            self.run_start = record_index;
            self.run_name.clear();
            self.run_name.push_str(&record.name);
        }
        // `indexForRead`.
        let index = if self.queryname {
            self.run_start
        } else {
            record_index
        };
        if record.unmapped() || record.secondary_or_supplementary() {
            return Ok(());
        }
        let fragment = self.strings.pack(build_read_ends(record, index, options));
        if !record.paired() || record.mate_unmapped() {
            return self.push_fragment(fragment);
        }
        // The read group's id and the name: one name in two groups is two templates.
        let name = (record.read_group, Box::from(record.name.as_str()));
        match self.pending.remove(&name) {
            None => {
                let at = self.fragments.len();
                self.push_fragment(fragment)?;
                self.pending.insert(name, at);
            }
            Some(first) => {
                let mut paired = match first.checked_sub(self.fragments.spilled) {
                    Some(at) => self.fragments.ram[at],
                    None => self
                        .spilled_pending
                        .remove(&first)
                        .expect("a pending end that went to disk was kept aside"),
                };
                let mates_reference_index = fragment.read1_reference_index;
                let mates_coordinate = fragment.read1_coordinate;
                self.push_fragment(fragment)?;
                // The optical orientation goes by the FIRST end of the pair whatever order the
                // file put them in, and it is set before the orientation below is rewritten.
                paired.orientation_for_optical_duplicates = if record.first_of_pair() {
                    orientation_byte(record.reverse_strand(), paired.orientation == R)
                } else {
                    orientation_byte(paired.orientation == R, record.reverse_strand())
                };
                if mates_reference_index > paired.read1_reference_index
                    || (mates_reference_index == paired.read1_reference_index
                        && mates_coordinate >= paired.read1_coordinate)
                {
                    paired.read2_reference_index = mates_reference_index;
                    paired.read2_coordinate = mates_coordinate;
                    paired.read2_index_in_file = index;
                    paired.orientation =
                        orientation_byte(paired.orientation == R, record.reverse_strand());
                    // Two ends at one position pointing at each other have an orientation that
                    // would otherwise depend on the file's order, so it is fixed to FR.
                    if paired.read2_reference_index == paired.read1_reference_index
                        && paired.read2_coordinate == paired.read1_coordinate
                        && paired.orientation == RF
                    {
                        paired.orientation = FR;
                    }
                } else {
                    paired.read2_reference_index = paired.read1_reference_index;
                    paired.read2_coordinate = paired.read1_coordinate;
                    paired.read2_index_in_file = paired.read1_index_in_file;
                    paired.read1_reference_index = mates_reference_index;
                    paired.read1_coordinate = mates_coordinate;
                    paired.read1_index_in_file = index;
                    paired.orientation =
                        orientation_byte(record.reverse_strand(), paired.orientation == R);
                }
                paired.score = paired
                    .score
                    .wrapping_add(duplicate_score(record, options.scoring));
                if options.read_barcodes {
                    paired.barcode = self.strings.pair_barcode(
                        paired.barcode,
                        fragment.barcode,
                        record.first_of_pair(),
                    );
                }
                self.pairs.push(paired, self.spill.as_ref())?;
            }
        }
        Ok(())
    }

    /// `generateDuplicateIndexes`: the sets, cut from the ends the pass gathered. Only reading
    /// back what spilled can fail.
    pub fn decide(self) -> io::Result<Decisions> {
        let ReadEndsBuilder {
            options,
            mut pairs,
            mut fragments,
            strings,
            pending,
            spilled_pending,
            spill,
            ..
        } = self;
        drop(pending);
        drop(spilled_pending);
        let mut decisions = Decisions::default();
        let Decisions {
            duplicate_indexes,
            optical_indexes,
            representatives,
            optical_pairs,
            all_sets,
            optical_sets,
            non_optical_sets,
        } = &mut decisions;

        // The pairs first. A set of one is a singleton and nothing is marked.
        for chunk in pairs.chunks(&strings, true, spill.as_ref())? {
            let chunk = chunk?;
            if chunk.len() == 1 {
                // `addSingletonToCount`: a pair nobody duplicated is a set of one in two of the
                // three histograms and in neither counter.
                increment(all_sets, 1.0, 1.0);
                increment(non_optical_sets, 1.0, 1.0);
                continue;
            }
            if chunk.is_empty() {
                continue;
            }
            let keeper = best(&chunk);
            // `addRepresentativeReadIndex`, whose best is chosen by the same rule as the keeper.
            let representative = chunk[keeper].read1_index_in_file;
            for ends in &chunk {
                representatives.push((ends.read1_index_in_file, representative, chunk.len()));
                if ends.read2_index_in_file != ends.read1_index_in_file {
                    representatives.push((ends.read2_index_in_file, representative, chunk.len()));
                }
            }
            let flags = if options.parse_read_names {
                optical_flags(&chunk, Some(keeper), options)
            } else {
                vec![false; chunk.len()]
            };
            for (position, ends) in chunk.iter().enumerate() {
                if position == keeper {
                    continue;
                }
                duplicate_indexes.push(ends.read1_index_in_file);
                if ends.read2_index_in_file != ends.read1_index_in_file {
                    duplicate_indexes.push(ends.read2_index_in_file);
                }
                if flags[position] {
                    optical_indexes.push(ends.read1_index_in_file);
                    if ends.read2_index_in_file != ends.read1_index_in_file {
                        optical_indexes.push(ends.read2_index_in_file);
                    }
                }
            }
            let optical_ends = flags.iter().filter(|flag| **flag).count() as i64;
            if optical_ends > 0 {
                match optical_pairs
                    .iter_mut()
                    .find(|(library, _)| library.as_str() == &*chunk[0].library)
                {
                    Some((_, count)) => *count += optical_ends,
                    None => optical_pairs.push((chunk[0].library.to_string(), optical_ends)),
                }
            }
            // `trackDuplicateCounts`, which is reached THROUGH `trackOpticalDuplicates` and so does
            // not run at all when the read name regex is off: the set-size histograms are empty on
            // a run that found no locations, rather than counting sets nobody looked at.
            if !options.parse_read_names {
                continue;
            }
            // The set's size, and the two halves of it. The optical bin is the optical COUNT PLUS
            // ONE, because the record they are duplicates of is in the set too.
            let optical_count = flags.iter().filter(|flag| **flag).count() as f64;
            increment(all_sets, chunk.len() as f64, 1.0);
            if chunk.len() as f64 - optical_count > 0.0 {
                increment(non_optical_sets, chunk.len() as f64 - optical_count, 1.0);
            }
            if optical_count > 0.0 {
                increment(optical_sets, optical_count + 1.0, 1.0);
            }
        }
        drop(pairs);

        // Then the fragments, whose chunk is cut on read1 alone. A chunk that holds a pair marks
        // every fragment in it, and one that holds none keeps its best.
        for chunk in fragments.chunks(&strings, false, spill.as_ref())? {
            let chunk = chunk?;
            let contains_pairs = chunk.iter().any(ReadEnds::is_paired);
            let contains_fragments = chunk.iter().any(|ends| !ends.is_paired());
            if chunk.len() < 2 || !contains_fragments {
                continue;
            }
            if contains_pairs {
                for ends in &chunk {
                    if !ends.is_paired() {
                        duplicate_indexes.push(ends.read1_index_in_file);
                    }
                }
            } else {
                let keeper = best(&chunk);
                for (position, ends) in chunk.iter().enumerate() {
                    if position != keeper {
                        duplicate_indexes.push(ends.read1_index_in_file);
                    }
                }
            }
        }
        Ok(decisions)
    }
}

/// What the first pass decided: the indexes of the duplicates, of the optical ones and of the
/// members of each set of pairs, and the counts the metrics file prints beside them.
#[derive(Debug, Default)]
pub struct Decisions {
    /// `duplicateIndexes`, `opticalDuplicateIndexes` and `representativeReadIndicesForDuplicates`
    /// (index, representative, set size): under queryname both ends of a pair share an index,
    /// which then goes in once, and two runs can still put one index in twice.
    pub duplicate_indexes: Vec<usize>,
    pub optical_indexes: Vec<usize>,
    pub representatives: Vec<(usize, usize, usize)>,
    /// `opticalDuplicatesByLibraryId`, counted per end in a set, not per record written.
    pub optical_pairs: Vec<(String, i64)>,
    pub all_sets: Vec<(f64, f64)>,
    pub optical_sets: Vec<(f64, f64)>,
    pub non_optical_sets: Vec<(f64, f64)>,
}

/// `NO_SUCH_INDEX`.
const NONE: i64 = i64::MAX;

/// The second pass's walk over the sorted index collections, one record at a time: duplicate,
/// optical, and the `DI`/`DS` pair.
///
/// Under queryname it walks them the way the reference does: the next index is drawn only once
/// the record is past it AND its name differs from the last one marked, and a record past the
/// index with that same name is marked too. So the secondary, supplementary and unmapped records
/// of a duplicate's run are flagged, and a run of one name that a merge put beside another run of
/// it is flagged with it.
pub struct Flags {
    queryname: bool,
    index: i64,
    duplicates: std::vec::IntoIter<usize>,
    opticals: std::vec::IntoIter<usize>,
    sets: std::vec::IntoIter<(usize, usize, usize)>,
    next_duplicate: i64,
    next_optical: i64,
    next_in_set: i64,
    representative: usize,
    size: usize,
    duplicate_name: Option<String>,
    representative_name: Option<String>,
}

impl Flags {
    pub fn new(decisions: Decisions, queryname: bool) -> Flags {
        let Decisions {
            mut duplicate_indexes,
            mut optical_indexes,
            mut representatives,
            ..
        } = decisions;
        duplicate_indexes.sort_unstable();
        optical_indexes.sort_unstable();
        // A stable sort, as the in-memory `SortingCollection` is, on the read's index alone.
        representatives.sort_by_key(|&(index, _, _)| index);
        let mut duplicates = duplicate_indexes.into_iter();
        let mut opticals = optical_indexes.into_iter();
        let mut sets = representatives.into_iter();
        let next_duplicate = duplicates.next().map_or(NONE, |i| i as i64);
        let next_optical = opticals.next().map_or(NONE, |i| i as i64);
        // An empty collection leaves the set index at -1 under queryname, which no record equals.
        let empty = if queryname { -1 } else { NONE };
        let (next_in_set, representative, size) = sets
            .next()
            .map_or((empty, 0, 0), |(i, r, s)| (i as i64, r, s));
        Flags {
            queryname,
            index: 0,
            duplicates,
            opticals,
            sets,
            next_duplicate,
            next_optical,
            next_in_set,
            representative,
            size,
            duplicate_name: None,
            representative_name: None,
        }
    }

    /// The next record's flags. `skipped` is a secondary, supplementary or unmapped record, which
    /// never carries `DI`/`DS`.
    pub fn next(&mut self, name: &str, skipped: bool) -> (bool, bool, Option<(usize, usize)>) {
        let i = self.index;
        self.index += 1;
        if !self.queryname {
            while self.next_duplicate < i {
                self.next_duplicate = self.duplicates.next().map_or(NONE, |i| i as i64);
            }
            while self.next_optical < i {
                self.next_optical = self.opticals.next().map_or(NONE, |i| i as i64);
            }
            // The last entry for an index wins, as the array it was written into kept it.
            let mut set = None;
            while self.next_in_set <= i {
                if self.next_in_set == i {
                    set = Some((self.representative, self.size));
                }
                (self.next_in_set, self.representative, self.size) = self
                    .sets
                    .next()
                    .map_or((NONE, 0, 0), |(i, r, s)| (i as i64, r, s));
            }
            return (self.next_duplicate == i, self.next_optical == i, set);
        }
        let same_as_duplicate = self.duplicate_name.as_deref() == Some(name);
        // `nextIndexIfNeeded`.
        if i > self.next_duplicate && !same_as_duplicate {
            self.next_duplicate = self.duplicates.next().map_or(NONE, |i| i as i64);
        }
        let duplicate = i == self.next_duplicate || (i > self.next_duplicate && same_as_duplicate);
        if i > self.next_optical && !same_as_duplicate {
            self.next_optical = self.opticals.next().map_or(NONE, |i| i as i64);
        }
        let optical = i == self.next_optical || (i > self.next_optical && same_as_duplicate);
        let same_as_representative = self.representative_name.as_deref() == Some(name);
        if i > self.next_in_set && !same_as_representative {
            if let Some((next, r, s)) = self.sets.next() {
                (self.next_in_set, self.representative, self.size) = (next as i64, r, s);
            }
        }
        let in_set = i == self.next_in_set || (i > self.next_in_set && same_as_representative);
        let mut set = None;
        if in_set && !skipped {
            set = Some((self.representative, self.size));
            if !same_as_representative {
                self.representative_name = Some(name.to_string());
            }
        }
        // Moved only after both flags, as the reference does.
        if duplicate && !same_as_duplicate {
            self.duplicate_name = Some(name.to_string());
        }
        (duplicate, optical, set)
    }
}

/// The records at one position, grouped the way a set is cut: by library, barcode, reference,
/// 5' coordinate and orientation, over the FRAGMENT list, which is one entry per record.
///
/// `MarkDuplicates` itself never needs this list; `UmiAwareMarkDuplicatesWithMateCigar` does,
/// because it splits each set by UMI before anything is marked.
pub fn sets_by_position(records: &[Record], options: &Options) -> Vec<Vec<usize>> {
    let mut keys: HashMap<Key, usize> = HashMap::with_capacity(records.len());
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for (index, record) in records.iter().enumerate() {
        if record.unmapped() || record.secondary_or_supplementary() {
            continue;
        }
        let ends = build_read_ends(record, index, options);
        let next = groups.len();
        // The strings `build_read_ends` copied, borrowed from the record instead.
        let barcode = record
            .barcode
            .as_deref()
            .filter(|_| options.uses_barcodes());
        let position = *keys
            .entry(key_with(&record.library, barcode, &ends, false))
            .or_insert(next);
        if position == next {
            groups.push(Vec::new());
        }
        groups[position].push(index);
    }
    groups
}

/// The chunks `generateDuplicateIndexes` cuts, which are the runs of an equal key: in the order of
/// their keys, as the reference's sorted list gives them, each in the order [`Packed::order`] puts
/// one in. The order of the chunks shows where one index is in two of them: a queryname run of
/// two pairs, whose `DI`/`DS` are the last set's.
///
/// The grouping is a group number per end, found in a table that holds each group's first end
/// rather than its key, and a counting sort of the indexes by it, so only the chunk being looked
/// at is ever copied out.
fn chunks<'a>(
    list: &'a [Packed],
    strings: &'a Strings,
    compare_read2: bool,
) -> impl Iterator<Item = Vec<ReadEnds>> + 'a {
    // A list past `u32` indexes is one a [`Spill`] would have put on disk.
    assert!(
        u32::try_from(list.len()).is_ok(),
        "{} read ends in RAM",
        list.len()
    );
    let state = foldhash::fast::RandomState::default();
    let key_of = |index: u32| strings.key(&list[index as usize], compare_read2);
    let mut group_of: Vec<u32> = Vec::with_capacity(list.len());
    let mut sizes: Vec<u32> = Vec::new();
    {
        // (the group's first end, the group)
        let mut table: hashbrown::HashTable<(u32, u32)> =
            hashbrown::HashTable::with_capacity(list.len());
        for (index, ends) in list.iter().enumerate() {
            let key = strings.key(ends, compare_read2);
            let next = sizes.len() as u32;
            let group = match table.entry(
                state.hash_one(&key),
                |&(first, _)| key_of(first) == key,
                |&(first, _)| state.hash_one(key_of(first)),
            ) {
                hashbrown::hash_table::Entry::Occupied(entry) => entry.get().1,
                hashbrown::hash_table::Entry::Vacant(entry) => {
                    entry.insert((index as u32, next));
                    sizes.push(0);
                    next
                }
            };
            sizes[group as usize] += 1;
            group_of.push(group);
        }
    }
    // `bounds[g]..bounds[g + 1]` is group g's run in `order`.
    let mut bounds: Vec<u32> = Vec::with_capacity(sizes.len() + 1);
    let mut next = 0;
    bounds.push(0);
    for size in &sizes {
        next += size;
        bounds.push(next);
    }
    let mut fill = bounds[..sizes.len()].to_vec();
    drop(sizes);
    let mut order = vec![0u32; list.len()];
    for (index, group) in group_of.into_iter().enumerate() {
        order[fill[group as usize] as usize] = index as u32;
        fill[group as usize] += 1;
    }
    // Each group's first end stands for its key, which no other group shares.
    let mut groups: Vec<usize> = (0..bounds.len() - 1).collect();
    groups.sort_unstable_by_key(|&group| list[order[bounds[group] as usize] as usize].order());
    groups.into_iter().map(move |group| {
        let mut chunk: Vec<ReadEnds> = order[bounds[group] as usize..bounds[group + 1] as usize]
            .iter()
            .map(|&index| strings.unpack(&list[index as usize]))
            .collect();
        // `ReadEndsMDComparator` past the key: the mate's position, then the physical location
        // (-1 where none was parsed), then the indexes in the file. Within one file the location
        // rarely ties apart from the index; two merged files with different name styles do.
        chunk.sort_by_key(|ends| {
            let l = ends.location;
            let location = if l.known {
                (i32::from(l.tile), l.x, l.y)
            } else {
                (-1, -1, -1)
            };
            (
                ends.read2_reference_index,
                ends.read2_coordinate,
                location,
                ends.read1_index_in_file,
                ends.read2_index_in_file,
            )
        });
        chunk
    })
}

/// `trackOpticalDuplicates`, which splits a set that mixes FR and RF before it looks at anything.
///
/// The split is the point: in PCR duplicate detection a set can hold both orientations once the
/// ends are ordered by position, and in OPTICAL duplicate detection two reads whose first ends
/// point opposite ways are not duplicates of one another.
pub fn optical_flags(chunk: &[ReadEnds], keeper: Option<usize>, options: &Options) -> Vec<bool> {
    let has_fr = chunk
        .iter()
        .any(|ends| ends.orientation_for_optical_duplicates == FR);
    let has_rf = chunk
        .iter()
        .any(|ends| ends.orientation_for_optical_duplicates == RF);
    let limited = |list: &[ReadEnds], keeper: Option<usize>| -> Vec<bool> {
        if list.len() as i64 > options.max_optical_duplicate_set_size {
            vec![false; list.len()]
        } else {
            optical_duplicates(list, keeper, options.optical_duplicate_pixel_distance)
        }
    };
    if !(has_fr && has_rf) {
        return limited(chunk, keeper);
    }
    let mut flags = vec![false; chunk.len()];
    for orientation in [FR, RF] {
        let positions: Vec<usize> = (0..chunk.len())
            .filter(|index| chunk[*index].orientation_for_optical_duplicates == orientation)
            .collect();
        let list: Vec<ReadEnds> = positions
            .iter()
            .map(|index| chunk[*index].clone())
            .collect();
        let inner_keeper =
            keeper.and_then(|keeper| positions.iter().position(|index| *index == keeper));
        let inner = limited(&list, inner_keeper);
        for (position, flag) in positions.iter().zip(inner) {
            flags[*position] = flag;
        }
    }
    flags
}

/// The second pass: the flag, the tag, the removal and the metrics, in the reference's order.
/// The writing pass over decisions someone else made: the flags, the `DT` tags, what is written
/// at all, and the metrics. `MarkDuplicates` reaches it through [`mark`]; the mate-cigar iterator
/// reaches it with its own decisions, and with its own optical count per library when it keeps one.
pub fn marking_from(
    records: &[Record],
    options: &Options,
    duplicate: &[bool],
    optical: &[bool],
    optical_pairs: Option<&[(String, i64)]>,
) -> Marking {
    write(
        Tally::default(),
        records,
        options,
        duplicate,
        optical,
        optical_pairs,
    )
}

/// [`marking_from`] counted as `SimpleMarkDuplicatesWithMateCigar.doWork` counts, which its UMI
/// subclass inherits: a secondary record is counted as one before it is looked at as unmapped,
/// and the duplicate flag is counted on every primary record, an unmapped one included.
pub fn simple_marking_from(
    records: &[Record],
    options: &Options,
    duplicate: &[bool],
    optical: &[bool],
    optical_pairs: &[(String, i64)],
) -> Marking {
    let tally = Tally {
        simple: true,
        ..Tally::default()
    };
    write(
        tally,
        records,
        options,
        duplicate,
        optical,
        Some(optical_pairs),
    )
}

/// `optical_pairs` is `MarkDuplicates`' own optical count per library, in pairs; without it the
/// count is the records flagged optical, halved.
fn write(
    mut tally: Tally,
    records: &[Record],
    options: &Options,
    duplicate: &[bool],
    optical: &[bool],
    optical_pairs: Option<&[(String, i64)]>,
) -> Marking {
    let mut duplicate_type: Vec<Option<String>> = Vec::with_capacity(records.len());
    let mut written = Vec::with_capacity(records.len());
    for (index, record) in records.iter().enumerate() {
        let (tag, kept) = tally.add(record, options, duplicate[index], optical[index]);
        duplicate_type.push(tag);
        written.push(kept);
    }
    Marking {
        duplicate: duplicate.to_vec(),
        optical: optical.to_vec(),
        duplicate_type,
        written,
        metrics: tally.finish(optical_pairs),
        all_sets: Vec::new(),
        optical_sets: Vec::new(),
        non_optical_sets: Vec::new(),
        duplicate_set: vec![None; records.len()],
    }
}

/// The writing pass's per-record part: the library's counters, the `DT` tag and whether the
/// record is written at all.
#[derive(Debug, Default)]
pub struct Tally {
    /// One row per library, in the order the libraries were first seen.
    metrics: Vec<Metrics>,
    /// See [`simple_marking_from`].
    simple: bool,
}

impl Tally {
    /// The tally [`simple_marking_from`] counts with.
    pub fn simple() -> Tally {
        Tally {
            simple: true,
            ..Tally::default()
        }
    }

    /// Counts `record`, and returns the `DT` tag it ends up with and whether it is written.
    pub fn add(
        &mut self,
        record: &Record,
        options: &Options,
        duplicate: bool,
        optical: bool,
    ) -> (Option<String>, bool) {
        let position = match self
            .metrics
            .iter()
            .position(|row| *row.library == *record.library)
        {
            Some(position) => position,
            None => {
                self.metrics.push(Metrics {
                    library: record.library.to_string(),
                    ..Metrics::default()
                });
                self.metrics.len() - 1
            }
        };
        let row = &mut self.metrics[position];
        // `addReadToLibraryMetrics`, whose four cases are exclusive and in this order.
        if record.unmapped() && !(self.simple && record.secondary_or_supplementary()) {
            row.unmapped_reads += 1;
        } else if record.secondary_or_supplementary() {
            row.secondary_or_supplementary += 1;
        } else if !record.paired() || record.mate_unmapped() {
            row.unpaired_reads_examined += 1;
        } else {
            row.read_pairs_examined += 1;
        }

        if duplicate && !record.secondary_or_supplementary() && (self.simple || !record.unmapped())
        {
            if !record.paired() || record.mate_unmapped() {
                row.unpaired_read_duplicates += 1;
            } else {
                row.read_pair_duplicates += 1;
            }
        }
        if optical {
            row.read_pair_optical_duplicates += 1;
        }

        // `CLEAR_DT` runs before the policy, so an incoming tag survives only when it is off and
        // the record is not given a new one.
        let mut tag = if options.clear_dt {
            None
        } else {
            record.existing_dt.clone()
        };
        if options.tagging_policy != TaggingPolicy::DontTag && duplicate {
            if optical {
                tag = Some(SEQUENCING_CODE.to_string());
            } else if options.tagging_policy == TaggingPolicy::All {
                tag = Some(LIBRARY_CODE.to_string());
            }
        }

        let removed = (options.remove_duplicates && duplicate)
            || (options.remove_sequencing_duplicates && optical);
        (tag, !removed)
    }

    /// The rows, once every record is counted.
    pub fn finish(mut self, optical_pairs: Option<&[(String, i64)]>) -> Vec<Metrics> {
        for row in &mut self.metrics {
            // Both counters counted a pair twice, once per end.
            row.read_pairs_examined /= 2;
            row.read_pair_duplicates /= 2;
            row.read_pair_optical_duplicates = match optical_pairs {
                Some(pairs) => pairs
                    .iter()
                    .find(|(library, _)| *library == row.library)
                    .map_or(0, |(_, count)| *count),
                None => row.read_pair_optical_duplicates / 2,
            };
            row.estimated_library_size = estimate_library_size(
                row.read_pairs_examined - row.read_pair_optical_duplicates,
                row.read_pairs_examined - row.read_pair_duplicates,
            );
            let examined = row.unpaired_reads_examined + row.read_pairs_examined;
            row.percent_duplication = if examined == 0 {
                0.0
            } else {
                (row.unpaired_read_duplicates + row.read_pair_duplicates * 2) as f64
                    / (row.unpaired_reads_examined + row.read_pairs_examined * 2) as f64
            };
        }
        self.metrics
    }
}

/// One `DuplicationMetrics` row, in its fields' declaration order.
struct DuplicationRow<'a>(&'a Metrics);

impl htsjdk_metrics::file::MetricBean for DuplicationRow<'_> {
    fn class_name(&self) -> &str {
        "picard.sam.DuplicationMetrics"
    }
    fn columns(&self) -> &[&'static str] {
        &[
            "LIBRARY",
            "UNPAIRED_READS_EXAMINED",
            "READ_PAIRS_EXAMINED",
            "SECONDARY_OR_SUPPLEMENTARY_RDS",
            "UNMAPPED_READS",
            "UNPAIRED_READ_DUPLICATES",
            "READ_PAIR_DUPLICATES",
            "READ_PAIR_OPTICAL_DUPLICATES",
            "PERCENT_DUPLICATION",
            "ESTIMATED_LIBRARY_SIZE",
        ]
    }
    fn values(&self) -> Vec<htsjdk_metrics::file::Value> {
        use htsjdk_metrics::file::Value;
        let m = self.0;
        vec![
            Value::Str(m.library.clone()),
            Value::Long(m.unpaired_reads_examined),
            Value::Long(m.read_pairs_examined),
            Value::Long(m.secondary_or_supplementary),
            Value::Long(m.unmapped_reads),
            Value::Long(m.unpaired_read_duplicates),
            Value::Long(m.read_pair_duplicates),
            Value::Long(m.read_pair_optical_duplicates),
            Value::Double(m.percent_duplication),
            m.estimated_library_size.map_or(Value::Null, Value::Long),
        ]
    }
}

/// `finalizeAndWriteMetrics`: a row per library, the return-on-investment histogram when there is
/// one library, and the three set-size histograms beside it (an empty one is not printed).
/// `headers` are the file's `StringHeader`s, which the caller's command line decides: Picard's
/// `NAME=value` one, or the `--NAME value` one `gatk MarkDuplicates` records.
pub fn duplication_metrics_text(
    headers: &[String],
    metrics: &[Metrics],
    header_libraries: &[String],
    all_sets: &[(f64, f64)],
    optical_sets: &[(f64, f64)],
    non_optical_sets: &[(f64, f64)],
) -> String {
    use htsjdk_metrics::file::{Histogram, MetricsFile};
    // `Histogram<Double>` prints its keys with `Double.toString`.
    let key = |k: f64| {
        if k.fract() == 0.0 && k.abs() < 1e7 {
            format!("{k:.1}")
        } else {
            format!("{k}")
        }
    };
    let histogram = |value_label: &str, bin_label: &str, bins: &[(f64, f64)]| Histogram {
        bin_label: bin_label.to_string(),
        value_label: value_label.to_string(),
        key_class: "java.lang.Double".to_string(),
        bins: bins.iter().map(|&(k, v)| (key(k), v)).collect(),
    };
    let mut file = MetricsFile::new();
    for header in headers {
        file.add_header(header);
    }
    // `new LibraryIdGenerator(header)` makes a row for every library the header's read groups
    // name, so a library with no record left is a row of zeroes.
    let mut all: Vec<Metrics> = metrics.to_vec();
    for library in header_libraries {
        if !all.iter().any(|m| &m.library == library) {
            all.push(Metrics {
                library: library.clone(),
                ..Metrics::default()
            });
        }
    }
    let metrics = &all[..];
    // `LibraryIdGenerator` keeps its metrics in a `TreeMap`: the rows come out by library name.
    let mut sorted_metrics: Vec<&Metrics> = metrics.iter().collect();
    sorted_metrics.sort_by(|a, b| a.library.cmp(&b.library));
    for m in sorted_metrics {
        file.add_metric(&DuplicationRow(m));
    }
    if metrics.len() == 1 {
        if let Some(roi) = roi_histogram(&metrics[0]) {
            file.histograms.push(histogram("CoverageMult", "BIN", &roi));
        }
    }
    let sorted = |bins: &[(f64, f64)]| {
        let mut bins = bins.to_vec();
        bins.sort_by(|a, b| a.0.total_cmp(&b.0));
        bins
    };
    let (all, optical, non_optical) = (
        sorted(all_sets),
        sorted(optical_sets),
        sorted(non_optical_sets),
    );
    file.histograms
        .push(histogram("all_sets", "set_size", &all));
    file.histograms
        .push(histogram("optical_sets", "set_size", &optical));
    file.histograms
        .push(histogram("non_optical_sets", "set_size", &non_optical));
    file.write()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A pair's barcode key: the UMI of the end seen first, read one's barcode from read one and
    /// read two's from read two, whichever came first; a missing value is the empty one, as
    /// `Objects.hash(null)` is `Objects.hash("")`.
    #[test]
    fn a_pair_takes_each_read_barcode_from_its_own_read() {
        let mut strings = Strings::default();
        let first = strings.barcode_number(barcode_key(Some("AC"), None, Some("R2")));
        let second = strings.barcode_number(barcode_key(Some("GG"), Some("R1"), None));
        let pair = strings.pair_barcode(first, second, true);
        assert_eq!(
            strings.barcodes[pair as usize],
            barcode_key(Some("AC"), Some("R1"), Some("R2"))
        );
        assert_eq!(
            barcode_key(None, None, None),
            barcode_key(Some(""), Some(""), None)
        );
    }

    fn named(name: &str, flags: u16) -> Record {
        Record {
            name: name.to_string(),
            flags,
            reference_index: 0,
            alignment_start: 1,
            span: Span::of(&Default::default()),
            read_length: 0,
            base_quality_score: 0,
            mate_reference_index: -1,
            library: Arc::from(""),
            read_group: 0,
            barcode: None,
            existing_dt: None,
            read_group_id: None,
            mate_span: None,
            mate_alignment_start: 0,
        }
    }

    /// Per record: duplicate, optical, and the `DI`/`DS` pair.
    type Walked = (Vec<bool>, Vec<bool>, Vec<Option<(usize, usize)>>);

    /// The queryname walk over records in memory, as [`mark_sorted`] drives [`Flags`].
    fn queryname_pass(
        records: &[Record],
        duplicate_indexes: Vec<usize>,
        optical_indexes: Vec<usize>,
        representatives: Vec<(usize, usize, usize)>,
    ) -> Walked {
        let mut flags = Flags::new(
            Decisions {
                duplicate_indexes,
                optical_indexes,
                representatives,
                ..Decisions::default()
            },
            true,
        );
        let mut out = (Vec::new(), Vec::new(), Vec::new());
        for record in records {
            let (d, o, set) = flags.next(
                &record.name,
                record.secondary_or_supplementary() || record.unmapped(),
            );
            out.0.push(d);
            out.1.push(o);
            out.2.push(set);
        }
        out
    }

    /// Pairs and fragments piled on a few positions, in two libraries, with parsed locations.
    fn crowded(queryname: bool) -> Vec<Record> {
        let mut seed = 7u64;
        let mut next = |n: u64| {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (seed >> 33) % n
        };
        let mut records = Vec::new();
        let mut name = String::new();
        for template in 0..150 {
            // Some names hold two pairs, so under queryname one index is in two sets.
            if template % 7 != 3 {
                name = format!("A:1:FC:1:{}:{}:{}", 1101 + next(2), next(40), next(40));
            }
            let library: Arc<str> = Arc::from(["lib1", "lib2"][next(2) as usize]);
            let read_group = i32::from(library.as_ref() == "lib2");
            let read = |flags: u16, start: i32, mate_start: i32, quality: u64| Record {
                alignment_start: start,
                mate_alignment_start: mate_start,
                mate_reference_index: if flags & 0x1 != 0 { 0 } else { -1 },
                base_quality_score: quality as i16,
                library: library.clone(),
                read_group,
                ..named(&name, flags)
            };
            let (start, mate_start) = (1 + next(6) as i32, 1 + next(6) as i32);
            if template % 5 == 0 {
                let strand = if next(2) == 0 { 0 } else { 0x10 };
                records.push(read(strand, start, 0, next(30)));
            } else {
                let strands = if next(2) == 0 {
                    (0x20, 0x10)
                } else {
                    (0x10, 0x20)
                };
                records.push(read(0x1 | 0x40 | strands.0, start, mate_start, next(30)));
                records.push(read(0x1 | 0x80 | strands.1, mate_start, start, next(30)));
            }
        }
        if queryname {
            records.sort_by(|a, b| a.name.cmp(&b.name));
        } else {
            records.sort_by_key(|record| record.alignment_start);
        }
        records
    }

    /// What `decide` answers, in an order the spill cannot change.
    fn decided(records: &[Record], queryname: bool, spill: Option<Spill>) -> Decisions {
        let options = Options::default();
        let mut ends = ReadEndsBuilder::new(&options, queryname);
        if let Some(spill) = spill {
            ends = ends.spilling(spill);
        }
        for record in records {
            ends.push(record).unwrap();
        }
        let mut decisions = ends.decide().unwrap();
        decisions.duplicate_indexes.sort_unstable();
        decisions.optical_indexes.sort_unstable();
        // Stable, on the index alone, as `Flags` reads them: the order of one index's entries is
        // the order of the sets, which is what decides its `DI`/`DS`.
        decisions
            .representatives
            .sort_by_key(|&(index, _, _)| index);
        decisions.optical_pairs.sort();
        for histogram in [
            &mut decisions.all_sets,
            &mut decisions.optical_sets,
            &mut decisions.non_optical_sets,
        ] {
            histogram.sort_by(|a, b| a.partial_cmp(b).unwrap());
        }
        decisions
    }

    #[test]
    fn spilled_read_ends_decide_what_read_ends_in_ram_decide() {
        for queryname in [false, true] {
            let records = crowded(queryname);
            let whole = decided(&records, queryname, None);
            assert!(!whole.duplicate_indexes.is_empty() && !whole.optical_indexes.is_empty());
            for max_in_ram in [1, 2, 7, 64] {
                let spill = Spill {
                    max_in_ram,
                    tmp_dir: std::env::temp_dir(),
                };
                let spilled = decided(&records, queryname, Some(spill));
                assert_eq!(
                    format!("{spilled:?}"),
                    format!("{whole:?}"),
                    "queryname={queryname} max_in_ram={max_in_ram}"
                );
            }
        }
    }

    #[test]
    fn queryname_pass_flags_the_run_and_lags_on_a_repeated_index() {
        // A secondary of a duplicate's run is flagged and a later run of the same name is not,
        // but the set tag, whose collection has run dry, still matches that later run by name.
        let records = [
            named("a", 0),
            named("a", 0x100),
            named("b", 0),
            named("a", 0),
        ];
        let (duplicate, _, set) = queryname_pass(&records, vec![0], vec![], vec![(0, 0, 2)]);
        assert_eq!(duplicate, [true, true, false, false]);
        assert_eq!(set, [Some((0, 2)), None, None, Some((0, 2))]);

        // One index in twice holds the walk back a record, so the reference misses index 1.
        let records = [named("a", 0), named("b", 0), named("c", 0)];
        let (duplicate, optical, _) = queryname_pass(&records, vec![1, 0, 0], vec![0], vec![]);
        assert_eq!(duplicate, [true, false, false]);
        assert_eq!(optical, [true, false, false]);
    }
}
