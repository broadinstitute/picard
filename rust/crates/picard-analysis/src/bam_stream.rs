//! An input read record by record, with the answers of reading it whole.
//!
//! The tools used to read the whole file, inflate all of it and decode every record into a vector
//! before doing anything, which held the inflated stream and every decoded record at once. This
//! module hands the records over one at a time instead, and keeps what that order of work
//! answered: a damaged file is refused with the message the whole-file read gave, and before any
//! record reaches the tool.
//!
//! A BAM is inflated once. A first pass walks the compressed blocks without inflating them and
//! makes the checks htsjdk's reader makes on each, which is where a truncated file or a damaged
//! block is found: such a file is answered by reading it whole, exactly as before, before any
//! record reaches the tool. A file whose blocks are sound is then inflated on several cores with
//! noodles-bgzf and its records handed over as they are decoded. Should that pass meet what the
//! whole-file read would have answered differently (a block that does not inflate, a record that
//! does not decode, an inflated length that is not the sum of the declared ones), the whole-file
//! read gives the answer: its error, raised there, or its records, taken up after the ones
//! already handed over.

use crate::record_validation::Validator;
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::reader::{BamReader, ReadError};
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::sam_file::read_sam_with;
use htsjdk_bam::text_parse::{ParseError, ValidationStringency};
use htsjdk_bgzf::BgzfError;
use std::fs::File;
use std::io::{self, BufReader, Read};
use std::num::NonZeroUsize;
use std::os::unix::fs::FileExt;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{mpsc, Arc, Mutex, OnceLock};

const HEADER: usize = 18;
const FOOTER: usize = 8;
const MAX_BLOCK: usize = 64 * 1024;
/// How much more inflated stream a refill asks for at a time.
const CHUNK: usize = 256 * 1024;
/// How many inflated bytes of whole records the first pass hands a thread at a time.
const BATCH: usize = 256 * 1024;

/// Why an input could not be read, as the whole-file read raised it.
#[derive(Debug)]
pub enum InputError {
    /// Opening or reading the file.
    Io(io::Error),
    /// A SAM input that is not UTF-8.
    Utf8(std::string::FromUtf8Error),
    /// [`crate::bgzf::decompress_owned`].
    Bgzf(BgzfError),
    /// [`BamReader::new`], or a record it iterated to.
    Bam(ReadError),
    /// [`htsjdk_bam::sam_file::read_sam`].
    Sam(ParseError),
}

/// The throwable htsjdk raises for the BGZF errors a damaged BAM meets most, out of a reader that
/// `SamReaderFactory` opened on a stream with no name.
fn thrown_message(e: &InputError) -> Option<&'static str> {
    match e {
        InputError::Bgzf(BgzfError::PrematureEnd) => {
            Some("htsjdk.samtools.FileTruncatedException: Premature end of file: data stream")
        }
        InputError::Bgzf(BgzfError::InvalidGzipHeader) => {
            Some("htsjdk.samtools.SAMFormatException: Invalid GZIP header")
        }
        _ => None,
    }
}

/// A read that failed after records were handed over: the throwable htsjdk raises, or the
/// message [`crate::metrics_cli::open_input`] gives.
fn report(e: InputError) -> ! {
    match thrown_message(&e) {
        Some(message) => crate::metrics_cli::thrown(message),
        None => crate::metrics_cli::fail(&e.message()),
    }
}

impl From<InputError> for Box<dyn std::error::Error> {
    /// What the tools' own `main` returned: the I/O and UTF-8 errors as they are, the others as
    /// their `Debug` text.
    fn from(e: InputError) -> Self {
        match e {
            InputError::Io(e) => e.into(),
            InputError::Utf8(e) => e.into(),
            e @ InputError::Bgzf(BgzfError::PrematureEnd | BgzfError::InvalidGzipHeader) => {
                crate::metrics_cli::thrown(thrown_message(&e).unwrap_or_default())
            }
            InputError::Bgzf(e) => format!("{e:?}").into(),
            InputError::Bam(e) => format!("{e:?}").into(),
            InputError::Sam(e) => format!("{e:?}").into(),
        }
    }
}

impl InputError {
    /// What [`crate::metrics_cli::read_input`] failed with: `Display` for I/O and UTF-8, `Debug`
    /// for the rest.
    pub fn message(&self) -> String {
        match self {
            InputError::Io(e) => format!("{e}"),
            InputError::Utf8(e) => format!("{e}"),
            InputError::Bgzf(e) => format!("{e:?}"),
            InputError::Bam(e) => format!("{e:?}"),
            InputError::Sam(e) => format!("{e:?}"),
        }
    }
}

/// One record's line of `write_sam`, without its newline, or `None` for a record the text form
/// cannot carry: a writer can then stream the file `write_sam` builds whole.
pub fn sam_line(header: &SamHeader, record: &BamRecord) -> Option<String> {
    let name_of = |index: i32| -> &str {
        usize::try_from(index)
            .ok()
            .and_then(|index| header.sequences.get(index))
            .map_or("*", |sequence| sequence.name.as_str())
    };
    htsjdk_bam::text::write_alignment(
        record,
        name_of(record.reference_index),
        name_of(record.mate_reference_index),
    )
}

/// An input that has been checked, ready to hand over its records.
pub struct Input {
    pub header: SamHeader,
    records: Records,
}

impl Input {
    /// Reads the input at `path`, BAM or SAM, and answers as reading it whole did; the records of
    /// a BAM that passes are then decoded as they are taken.
    pub fn open(path: &str) -> Result<Input, InputError> {
        Input::open_with(path, ValidationStringency::default())
    }

    /// [`Self::open`], a SAM input parsed at `stringency`, as the tools that pass their
    /// `VALIDATION_STRINGENCY` to `SamReaderFactory` read one.
    pub fn open_with(path: &str, stringency: ValidationStringency) -> Result<Input, InputError> {
        let mut head = Vec::new();
        File::open(path)
            .and_then(|f| f.take(4).read_to_end(&mut head))
            .map_err(InputError::Io)?;
        // A CRAM is decoded a container at a time, against the reference, as htsjdk's reader
        // hands it over.
        if crate::cram_input::is_cram(&head) {
            let raw = std::fs::read(path).map_err(InputError::Io)?;
            let (header, records) = crate::cram_input::stream(raw);
            return Ok(Input {
                header,
                records: Records::Cram(Box::new(records)),
            });
        }
        head.truncate(2);
        // A BAM begins with a BGZF block, whose first two bytes are gzip's magic; anything else is
        // read as SAM, whole.
        if head != [0x1f, 0x8b] {
            let mut raw = Vec::new();
            File::open(path)
                .and_then(|mut f| f.read_to_end(&mut raw))
                .map_err(InputError::Io)?;
            let text = String::from_utf8(raw).map_err(InputError::Utf8)?;
            let (header, records) = read_sam_with(&text, stringency).map_err(InputError::Sam)?;
            // shortcut: a SAM is not validated; SAMLineParser's checks are their own port.
            return Ok(Input {
                header,
                records: Records::Decoded(records.into_iter(), None),
            });
        }
        if structure_clean(path) == Some(true) {
            stream(path)
        } else {
            whole(path)
        }
    }

    /// Whether the records are decoded from the file as they are taken, rather than held.
    pub fn streams(&self) -> bool {
        matches!(self.records, Records::Stream(..))
    }

    /// The same input again, for a tool that reads it twice, as Picard's do. A file [`Self::open`]
    /// streamed has had its blocks checked and is streamed again without that; anything else is
    /// opened as it was the first time.
    pub fn reopen(path: &str, streamed: bool) -> Result<Input, InputError> {
        if streamed {
            stream(path)
        } else {
            Input::open(path)
        }
    }

    /// The same input with only the tags `keep` names decoded on a streamed BAM's records (and
    /// `RG`, which validation reads): for a tool that reads no other tag, the rest of the block is
    /// checked for its structure and skipped rather than decoded. A record the skip cannot vouch
    /// for is decoded whole, as before.
    pub fn keeping_tags(mut self, keep: &'static [&'static [u8; 2]]) -> Input {
        if let Records::Stream(streaming, _) = &mut self.records {
            streaming.keep = Some(keep);
        }
        self
    }

    /// The same input with its records not validated, as `BamReader::new` hands them over.
    pub fn unvalidated(mut self) -> Input {
        match &mut self.records {
            Records::Stream(_, validator) | Records::Decoded(_, validator) => *validator = None,
            Records::Cram(_) => {}
        }
        self
    }

    /// The header, and the records in file order.
    pub fn into_parts(self) -> (SamHeader, Records) {
        (self.header, self.records)
    }
}

impl IntoIterator for Input {
    type Item = BamRecord;
    type IntoIter = Records;

    fn into_iter(self) -> Records {
        self.records
    }
}

/// The records of an [`Input`], a BAM's validated as they are taken.
pub enum Records {
    Stream(Box<Streaming>, Option<Validator>),
    Decoded(std::vec::IntoIter<BamRecord>, Option<Validator>),
    /// A CRAM's records, which htsjdk's CRAM reader does not validate.
    Cram(Box<crate::cram_input::CramStream>),
}

/// The inflated stream of a BAM file, as every pass over one reads it.
type FileStream = RecordStream<MultithreadedInflater<Blocks<BufReader<File>>>>;

/// A batch's records, each with whether it passes validation in silence, and whether the batch
/// decoded whole.
type Decoded = (Vec<(BamRecord, bool)>, bool);

/// What the cutting thread hands a [`Streaming`], in the stream's order.
enum Piece {
    /// A batch a decoding thread is working on, or has finished.
    Batch(mpsc::Receiver<Decoded>),
    /// The next records, each with whether it passes validation in silence.
    Records(Vec<(BamRecord, bool)>),
    /// The stream ended there, as the whole-file read would have (`true`) or otherwise.
    End(bool),
}

/// How many batches may be cut ahead of the tool reading them, and how many inflated bytes each
/// holds. Not a multiple of the cores: the tool takes the records on one thread, so more only holds
/// more. See decision 0015 for the measurements behind both.
const BATCHES_AHEAD: usize = 4;
const STREAMED_BATCH: usize = 1 << 20;

/// The threads that decode those batches at most. Their own and not rayon's: a batch a tool waits
/// for at the pace of its own work has them asleep on a channel, where rayon's idle workers spin
/// through their yields before each sleep, a few percent of the whole run's CPU time at this rate.
const DECODING_THREADS: usize = 3;

/// The single inflating pass over a BAM whose blocks were checked: its records, decoded on every
/// core a little ahead of the tool, and what is needed to fall back on the whole-file read if the
/// stream ends otherwise than that read.
pub struct Streaming {
    unstarted: Option<(FileStream, Validator)>,
    pieces: Option<mpsc::Receiver<Piece>>,
    current: std::vec::IntoIter<(BamRecord, bool)>,
    /// Whether the batch `current` holds decoded whole; if not, the stream ends after it.
    whole: bool,
    path: String,
    handed: usize,
    /// The tags to decode, when not all of them: [`Input::keeping_tags`].
    keep: Option<&'static [&'static [u8; 2]]>,
}

impl Streaming {
    fn new(stream: FileStream, validator: Validator, path: &str) -> Streaming {
        Streaming {
            unstarted: Some((stream, validator)),
            pieces: None,
            current: Vec::new().into_iter(),
            whole: true,
            path: path.to_string(),
            handed: 0,
            keep: None,
        }
    }

    /// The next record and whether it passes validation in silence, or `Err(())` where the
    /// whole-file read would have answered otherwise.
    fn next(&mut self) -> Result<Option<(BamRecord, bool)>, ()> {
        // Started at the first record: a tool that opens an input for its header and opens it again
        // to read it would otherwise inflate and decode the first batches for nothing.
        if let Some((stream, validator)) = self.unstarted.take() {
            let (send, pieces) = mpsc::sync_channel(BATCHES_AHEAD);
            let keep = self.keep;
            std::thread::spawn(move || decode_ahead(stream, validator, keep, send));
            self.pieces = Some(pieces);
        }
        loop {
            if let Some(record) = self.current.next() {
                self.handed += 1;
                return Ok(Some(record));
            }
            if !self.whole {
                self.pieces = None;
                return Err(());
            }
            let Some(pieces) = &self.pieces else {
                return Ok(None);
            };
            let piece = pieces.recv();
            match piece {
                Ok(Piece::Batch(batch)) => match batch.recv() {
                    Ok((records, whole)) => {
                        self.current = records.into_iter();
                        self.whole = whole;
                    }
                    Err(_) => self.whole = false,
                },
                Ok(Piece::Records(records)) => self.current = records.into_iter(),
                Ok(Piece::End(clean)) => {
                    self.pieces = None;
                    return if clean { Ok(None) } else { Err(()) };
                }
                Err(_) => {
                    self.pieces = None;
                    return Err(());
                }
            }
        }
    }
}

/// A batch for a decoding thread: its bytes, the checks to ask of each record, and where to answer.
type DecodeJob = (
    Vec<u8>,
    Arc<Validator>,
    Option<&'static [&'static [u8; 2]]>,
    mpsc::SyncSender<Decoded>,
);

/// Where to send a batch to be decoded. The threads are the process's and not an input's: a tool
/// that reads several inputs otherwise holds more threads than cores, and pays in context switches.
fn decoders() -> &'static mpsc::Sender<DecodeJob> {
    static DECODERS: OnceLock<mpsc::Sender<DecodeJob>> = OnceLock::new();
    DECODERS.get_or_init(|| {
        let (jobs, queue) = mpsc::channel::<DecodeJob>();
        let queue = Arc::new(Mutex::new(queue));
        for _ in 0..DECODING_THREADS.min(rayon::current_num_threads()) {
            let queue = queue.clone();
            std::thread::spawn(move || loop {
                // The lock is held for the wait: the others wait for it instead, just as asleep.
                let job = queue.lock().ok().and_then(|queue| queue.recv().ok());
                let Some((raw, validator, keep, answer)) = job else {
                    return;
                };
                // The batch is cut at the lengths its records declare, so it can say how many it
                // holds.
                let mut records = Vec::with_capacity(records_in(&raw));
                let mut at = 0;
                let mut scratch = Vec::new();
                loop {
                    // Validation reads no tag but `RG`, which is kept, so it answers the same.
                    let light =
                        keep.and_then(|keep| decode_keeping(&raw[at..], keep, &mut scratch));
                    let Some((record, used)) =
                        light.or_else(|| BamRecord::decode(&raw[at..]).ok()?)
                    else {
                        break;
                    };
                    let passes = validator.passes(&record);
                    records.push((record, passes));
                    at += used;
                }
                // A batch holds whole records only, so anything left did not decode.
                let _ = answer.send((records, at == raw.len()));
            });
        }
        jobs
    })
}

/// Cuts `stream` for a [`Streaming`] into batches of whole records, and sends each in order as the
/// channel a decoding thread will answer on, the thread deciding [`Validator::passes`] as well. A
/// record that does not decode ends the pieces after the ones before it, as [`RecordStream::record`]
/// would have stopped there; what the cut leaves at the tail is decoded record by record, as before.
fn decode_ahead(
    mut stream: FileStream,
    validator: Validator,
    keep: Option<&'static [&'static [u8; 2]]>,
    send: mpsc::SyncSender<Piece>,
) {
    let validator = Arc::new(validator);
    // Each input read at once makes the batches bigger: the threads wake as often as for one input.
    static READING: AtomicUsize = AtomicUsize::new(0);
    struct Reading;
    impl Drop for Reading {
        fn drop(&mut self) {
            READING.fetch_sub(1, Ordering::Relaxed);
        }
    }
    READING.fetch_add(1, Ordering::Relaxed);
    let _reading = Reading;
    loop {
        let Ok((batches, tail)) = stream.cut(1, STREAMED_BATCH * READING.load(Ordering::Relaxed))
        else {
            let _ = send.send(Piece::End(false));
            return;
        };
        for raw in batches {
            let (answer, batch) = mpsc::sync_channel(1);
            let job = (raw, validator.clone(), keep, answer);
            if decoders().send(job).is_err() || send.send(Piece::Batch(batch)).is_err() {
                return;
            }
        }
        if tail {
            break;
        }
    }
    loop {
        match stream.record() {
            Ok(Some(record)) => {
                let passes = validator.passes(&record);
                if send.send(Piece::Records(vec![(record, passes)])).is_err() {
                    return;
                }
            }
            Ok(None) => break,
            Err(_) => {
                let _ = send.send(Piece::End(false));
                return;
            }
        }
    }
    let _ = send.send(Piece::End(ended_clean(stream)));
}

/// The record at the head of `raw` decoded with only the tags `keep` names and `RG`, and the bytes
/// it used; `None` where the tag block holds what only the whole decode can answer for (an `H`, a
/// type it does not know, a value running past the record), and where the record is not whole.
///
/// The kept tags' bytes go after the record's other fields in `scratch`, in their order, and
/// [`BamRecord::decode`] reads that: the record it gives is the whole decode's, less the tags
/// skipped.
fn decode_keeping(
    raw: &[u8],
    keep: &[&[u8; 2]],
    scratch: &mut Vec<u8>,
) -> Option<(BamRecord, usize)> {
    let length = usize::try_from(i32::from_le_bytes(raw.get(..4)?.try_into().ok()?)).ok()?;
    let total = 4 + length;
    let record = raw.get(..total)?;
    let fixed = record.get(..36)?;
    let read_len = usize::try_from(i32::from_le_bytes(fixed[20..24].try_into().ok()?)).ok()?;
    let cigar_len = u16::from_le_bytes([fixed[16], fixed[17]]) as usize;
    let tags = 36 + fixed[12] as usize + 4 * cigar_len + read_len.div_ceil(2) + read_len;
    if tags > total {
        return None;
    }
    scratch.clear();
    scratch.extend_from_slice(&record[..tags]);
    let mut at = tags;
    while at < total {
        let key = [*record.get(at)?, *record.get(at + 1)?];
        let width = |ty: u8| match ty {
            b'A' | b'c' | b'C' => Some(1),
            b's' | b'S' => Some(2),
            b'i' | b'I' | b'f' => Some(4),
            _ => None,
        };
        let size = match *record.get(at + 2)? {
            b'Z' => record[at + 3..].iter().position(|&b| b == 0)? + 1,
            b'B' => {
                let each = width(*record.get(at + 3)?)?;
                let count = i32::from_le_bytes(record.get(at + 4..at + 8)?.try_into().ok()?);
                5 + each * usize::try_from(count).ok()?
            }
            ty => width(ty)?,
        };
        let end = at + 3 + size;
        if end > total {
            return None;
        }
        if key == *b"RG" || keep.iter().any(|kept| **kept == key) {
            scratch.extend_from_slice(&record[at..end]);
        }
        at = end;
    }
    let kept = (scratch.len() - 4) as i32;
    scratch[..4].copy_from_slice(&kept.to_le_bytes());
    let (record, _) = BamRecord::decode(scratch).ok()??;
    Some((record, total))
}

/// How many records the lengths at the head of each in `batch` declare.
fn records_in(batch: &[u8]) -> usize {
    let (mut at, mut count) = (0, 0);
    while let Some(length) = batch.get(at..at + 4) {
        at += 4 + i32::from_le_bytes(length.try_into().unwrap()).max(0) as usize;
        count += 1;
    }
    count
}

/// Whether a stream that has handed over its last record ended as the whole-file read would have:
/// every block clean, and as many bytes inflated as the blocks declared.
fn ended_clean(stream: FileStream) -> bool {
    let mut inflater = stream.into_inner();
    if io::copy(&mut inflater, &mut io::sink()).is_err() {
        return false;
    }
    let inflated = inflater.count;
    let Ok(mut blocks) = inflater.inner.finish() else {
        return false;
    };
    io::copy(&mut blocks, &mut io::sink()).is_ok() && !blocks.damaged && blocks.declared == inflated
}

impl Iterator for Records {
    type Item = BamRecord;

    fn next(&mut self) -> Option<BamRecord> {
        self.try_next().unwrap_or_else(|e| report(e))
    }
}

impl Records {
    /// The next record, validated, or the error the whole-file read raised where the single pass
    /// met what that read answers otherwise; [`Iterator::next`] reports that error and exits.
    pub fn try_next(&mut self) -> Result<Option<BamRecord>, InputError> {
        // A streamed record the decoding thread found valid is only counted: its checks would
        // throw nothing and print nothing.
        let (record, passed) = match self {
            Records::Decoded(records, _) => (records.next(), false),
            Records::Cram(records) => return Ok(records.next()),
            Records::Stream(streaming, validator) => match streaming.next() {
                Ok(Some((record, passed))) => (Some(record), passed),
                Ok(None) => (None, false),
                // The whole-file read answers: its error, or its records after the ones already
                // handed over.
                Err(()) => {
                    let handed = streaming.handed;
                    let validator = validator.take();
                    let mut rest = match whole(&streaming.path)?.records {
                        Records::Decoded(rest, _) => rest,
                        Records::Stream(..) | Records::Cram(_) => {
                            unreachable!("the whole-file read decodes")
                        }
                    };
                    if handed > 0 {
                        rest.nth(handed - 1);
                    }
                    *self = Records::Decoded(rest, validator);
                    return self.try_next();
                }
            },
        };
        let validator = match self {
            Records::Stream(_, validator) | Records::Decoded(_, validator) => validator.as_mut(),
            Records::Cram(_) => None,
        };
        if let (Some(rec), Some(validator)) = (&record, validator) {
            if passed {
                validator.skip();
            } else if let Err(message) = validator.check(rec) {
                crate::metrics_cli::thrown(&message);
            }
        }
        Ok(record)
    }
}

/// The second pass, over a file the first has vouched for.
fn stream(path: &str) -> Result<Input, InputError> {
    let mut stream = RecordStream::new(inflater(Blocks::new(BufReader::new(
        File::open(path).map_err(InputError::Io)?,
    ))));
    // A header that does not decode is answered by the whole-file read, before any record.
    let Ok(header) = stream.header() else {
        return whole(path);
    };
    // Each pass validates, as each of Picard's readers does.
    let validator = Validator::new(&header, &stream.binary_sequences);
    let ahead = Validator::new(&header, &stream.binary_sequences);
    Ok(Input {
        header,
        records: Records::Stream(
            Box::new(Streaming::new(stream, ahead, path)),
            Some(validator),
        ),
    })
}

/// A clean BAM's records as batches of their bytes, cut at the lengths they declare, for a tool
/// that decodes them on every core: the single pass [`Input::open`] streams, without decoding.
pub struct Batches {
    stream: Option<FileStream>,
    tail: bool,
    /// Whether every block passes htsjdk's checks, found on a thread of its own while the stream
    /// is read: nothing is answered from the batches before the end, so it need not come first.
    structure: Option<std::thread::JoinHandle<Option<bool>>>,
}

/// The header, the checks [`Records`] would run on each record, and the record batches of the BAM
/// at `path`; or `None` where its blocks or its header are what [`Input::open`] answers for.
pub fn batches(path: &str) -> Option<(SamHeader, Validator, Batches)> {
    let file = File::open(path).ok()?;
    let checked = path.to_string();
    let structure = Some(std::thread::spawn(move || structure_clean(&checked)));
    // The batches go to every core, so the stream they are cut from is what limits the read.
    let mut stream = RecordStream::new(inflater_of(
        inflate_workers(),
        Blocks::new(BufReader::new(file)),
    ));
    let header = stream.header().ok()?;
    let validator = Validator::new(&header, &stream.binary_sequences);
    let batches = Batches {
        stream: Some(stream),
        tail: false,
        structure,
    };
    Some((header, validator, batches))
}

impl Batches {
    /// The next batches, `count` at most, and none once the stream has ended as the whole-file
    /// read would have. `None` where it ends otherwise, which [`Input::open`] answers for.
    pub fn next_round(&mut self, count: usize) -> Option<Vec<Vec<u8>>> {
        if self.tail {
            let clean = self.structure.take().and_then(|s| s.join().ok().flatten());
            let mut stream = self.stream.take()?;
            return match stream.record() {
                Ok(None) if clean == Some(true) && ended_clean(stream) => Some(Vec::new()),
                _ => None,
            };
        }
        let stream = self.stream.as_mut()?;
        let (batches, tail) = stream.cut(count.max(1), BATCH).ok()?;
        self.tail = tail;
        if batches.is_empty() {
            return self.next_round(count);
        }
        Some(batches)
    }
}

/// Whether every block of the BAM at `path` passes the checks htsjdk's reader makes, read without
/// inflating anything; `None` when the file cannot be read. `Some(false)` is a file that
/// [`Input::open`] refuses.
pub fn structure_clean(path: &str) -> Option<bool> {
    let file = File::open(path).ok()?;
    let metadata = file.metadata().ok()?;
    if !metadata.is_file() {
        // A pipe has no positions to skip to.
        let mut blocks = Blocks::new(BufReader::new(file));
        io::copy(&mut blocks, &mut io::sink()).ok()?;
        return Some(!blocks.damaged);
    }
    // Those checks read the block headers only, so the blocks' bodies stay on the disk, to be read
    // once, by the pass that inflates them.
    let length = metadata.len();
    let mut at = 0;
    let mut head = [0u8; HEADER];
    while at < length {
        if length - at < HEADER as u64 {
            return Some(false);
        }
        file.read_exact_at(&mut head, at).ok()?;
        let Some(block_length) = block_length(&head) else {
            return Some(false);
        };
        if length - at < block_length as u64 {
            return Some(false);
        }
        at += block_length as u64;
    }
    Some(true)
}

/// The length a BGZF block's header declares, when it passes the checks
/// `BgzfReader::next_block` makes, and no others.
fn block_length(h: &[u8]) -> Option<usize> {
    let block_length = u16::from_le_bytes([h[16], h[17]]) as usize + 1;
    (h[0] == 0x1f
        && h[1] == 0x8b
        && h[2] == 8
        && h[3] == 4
        && u16::from_le_bytes([h[10], h[11]]) == 6
        && (HEADER + FOOTER..=MAX_BLOCK).contains(&block_length))
    .then_some(block_length)
}

/// The whole-file read, for a BAM the first pass could not vouch for.
fn whole(path: &str) -> Result<Input, InputError> {
    let mut raw = Vec::new();
    File::open(path)
        .and_then(|mut f| f.read_to_end(&mut raw))
        .map_err(InputError::Io)?;
    let raw = crate::cram_input::uncram(raw);
    let plain = crate::bgzf::decompress_owned(raw).map_err(InputError::Bgzf)?;
    let reader = BamReader::new(&plain).map_err(InputError::Bam)?;
    let header = reader.header.text.clone();
    let validator = Validator::new(&header, &reader.header.binary_sequences);
    let records = reader
        .collect::<Result<Vec<_>, _>>()
        .map_err(InputError::Bam)?;
    Ok(Input {
        header,
        records: Records::Decoded(records.into_iter(), Some(validator)),
    })
}

/// The header of the BAM at `path`, read as [`BamReader::new`] reads it, when the whole file
/// inflates as cleanly as [`crate::bgzf::decompress_owned`] would have inflated it; `None` for
/// anything else, which the caller answers by reading the file whole, as before. Holds no more
/// than the header and a few blocks, for a tool that only needs the header and copies the blocks.
pub fn header_if_clean(path: &str) -> Option<SamHeader> {
    let file = File::open(path).ok()?;
    let mut stream = RecordStream::new(inflater(Blocks::new(BufReader::new(file))));
    let header = stream.header().ok()?;
    let mut inflater = stream.into_inner();
    io::copy(&mut inflater, &mut io::sink()).ok()?;
    let inflated = inflater.count;
    let mut blocks = inflater.inner.finish().ok()?;
    io::copy(&mut blocks, &mut io::sink()).ok()?;
    (!blocks.damaged && blocks.declared == inflated).then_some(header)
}

/// What noodles reads: the compressed bytes, a block at a time, refusing to go on past the first
/// block that `BgzfReader::next_block` would not have read as a clean one, and adding up the
/// inflated lengths the blocks declare.
pub struct Blocks<R> {
    inner: R,
    block: Vec<u8>,
    served: usize,
    damaged: bool,
    declared: u64,
}

impl<R: Read> Blocks<R> {
    fn new(inner: R) -> Self {
        Blocks {
            inner,
            block: Vec::with_capacity(MAX_BLOCK),
            served: 0,
            damaged: false,
            declared: 0,
        }
    }

    /// The next block into `self.block`, or `false` at the end, clean or damaged.
    fn next_block(&mut self) -> io::Result<bool> {
        self.block.clear();
        self.served = 0;
        if self.damaged {
            return Ok(false);
        }
        let got = read_up_to(&mut self.inner, &mut self.block, HEADER)?;
        if got == 0 {
            return Ok(false);
        }
        if got < HEADER {
            self.damaged = true;
            return Ok(false);
        }
        let Some(block_length) = block_length(&self.block) else {
            self.damaged = true;
            return Ok(false);
        };
        let rest = block_length - HEADER;
        if read_up_to(&mut self.inner, &mut self.block, rest)? < rest {
            self.damaged = true;
            return Ok(false);
        }
        let f = &self.block[block_length - FOOTER..];
        self.declared += u64::from(u32::from_le_bytes([f[4], f[5], f[6], f[7]]));
        Ok(true)
    }
}

impl<R: Read> Read for Blocks<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if self.served == self.block.len() && !self.next_block()? {
            return Ok(0);
        }
        let rest = &self.block[self.served..];
        let n = rest.len().min(buf.len());
        buf[..n].copy_from_slice(&rest[..n]);
        self.served += n;
        Ok(n)
    }
}

/// Appends up to `n` bytes of `inner` to `out`, fewer only at the end; how many it appended.
fn read_up_to(inner: &mut impl Read, out: &mut Vec<u8>, n: usize) -> io::Result<usize> {
    inner.by_ref().take(n as u64).read_to_end(out)
}

/// The header of a BAM, read from its first blocks alone, the way `SamReader.getFileHeader` reads
/// it: a damaged or truncated block after the header changes nothing, as it changes nothing for
/// htsjdk. `None` when the header itself does not read, for the caller's whole-file read to give
/// the refusal it gave.
pub fn header_only(path: &str) -> Option<SamHeader> {
    let file = File::open(path).ok()?;
    RecordStream::new(htsjdk_bgzf::BgzfReader::new(BufReader::new(file)))
        .header()
        .ok()
}

/// A BAM decoded in one pass, for a tool that can throw away what it made of the records: the
/// header to `on_header`, then each record, validated, to `on_record`. `true` when the whole-file
/// read would have handed over the same records and raised nothing; `false` at the first sign
/// otherwise, for the caller to read the file whole for the answer it gave.
pub fn one_pass(
    path: &str,
    on_header: impl FnOnce(&SamHeader),
    mut on_record: impl FnMut(BamRecord),
) -> bool {
    let Ok(file) = File::open(path) else {
        return false;
    };
    let mut stream = RecordStream::new(inflater(Blocks::new(BufReader::new(file))));
    let Ok(header) = stream.header() else {
        return false;
    };
    let mut validator = Validator::new(&header, &stream.binary_sequences);
    on_header(&header);
    loop {
        match stream.record() {
            Ok(Some(record)) if validator.check(&record).is_ok() => on_record(record),
            Ok(None) => break,
            _ => return false,
        }
    }
    let mut inflater = stream.into_inner();
    if io::copy(&mut inflater, &mut io::sink()).is_err() {
        return false;
    }
    let inflated = inflater.count;
    let Ok(mut blocks) = inflater.inner.finish() else {
        return false;
    };
    io::copy(&mut blocks, &mut io::sink()).is_ok() && !blocks.damaged && blocks.declared == inflated
}

/// A BGZF stream inflated a few blocks ahead on several threads, counting what it inflates.
pub struct MultithreadedInflater<R> {
    inner: BlockInflater<R>,
    count: u64,
}

/// The cores a run may keep busy at once: `RAYON_NUM_THREADS` when set, as rayon reads it (0 or
/// unparsable is the default), else every core. Read from the environment, not from rayon, so
/// [`budget_threads`] can still size the global pool.
pub(crate) fn cores() -> usize {
    std::env::var("RAYON_NUM_THREADS")
        .ok()
        .and_then(|n| n.parse::<usize>().ok())
        .filter(|&n| n > 0)
        .unwrap_or_else(|| std::thread::available_parallelism().map_or(1, NonZeroUsize::get))
}

/// The inflating workers' share of the cores: half, the other half going to rayon, which deflates
/// the output and runs the tools' parallel work. Measured on 16 cores against 2, 4 and 8 inflating
/// workers, half kept the wall time of two full pools and cut their CPU time by 8 to 25%.
pub fn inflate_workers() -> usize {
    (cores() / 2).max(1)
}

/// Sizes rayon's global pool to the cores the inflating workers leave, so that the two pools
/// together never ask for more threads than there are cores. An explicit `RAYON_NUM_THREADS`
/// wins, as rayon's own default lets it.
pub fn budget_threads() {
    if std::env::var_os("RAYON_NUM_THREADS").is_some() {
        return;
    }
    let rest = cores().saturating_sub(inflate_workers()).max(1);
    // A pool someone already built keeps its size.
    let _ = rayon::ThreadPoolBuilder::new()
        .num_threads(rest)
        .build_global();
}

/// How many workers inflate an input a tool takes record by record: a quarter of the cores. That
/// keeps up with the tool, and the idle workers of a larger crew cost context switches, more so with
/// several inputs. See decision 0015.
fn inflater<R: Read + Send + 'static>(inner: R) -> MultithreadedInflater<R> {
    inflater_of((cores() / 4).max(1), inner)
}

fn inflater_of<R: Read + Send + 'static>(workers: usize, inner: R) -> MultithreadedInflater<R> {
    let workers = NonZeroUsize::new(workers).unwrap_or(NonZeroUsize::MIN);
    MultithreadedInflater {
        inner: BlockInflater::new(workers.get(), inner),
        count: 0,
    }
}

impl<R: Read + Send + 'static> Read for MultithreadedInflater<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buf)?;
        self.count += n as u64;
        Ok(n)
    }
}

/// How many blocks one inflating job takes: about 256 KiB inflated. Sixteen cut CPU as much but
/// doubled peak RSS (CollectQualityYieldMetrics on chr20, 79 to 159 MB); one gave back the CPU.
const JOB_BLOCKS: usize = 4;

/// What an inflating job answers: the bytes of its blocks up to the first that did not inflate, in
/// order, and why that one did not. The bytes before a bad block are handed over before its error,
/// as a reader inflating one block at a time hands them.
type Inflated = (Vec<u8>, Option<io::Error>);

/// A job for an inflating thread: the compressed blocks, and where to answer.
type InflateJob = (Vec<Vec<u8>>, mpsc::SyncSender<Inflated>);

/// Where to send blocks to be inflated. The threads are the process's, sleep on a channel between
/// jobs and are as many as [`inflate_workers`]: noodles' reader ran one job per 64 KiB block on a
/// rayon pool of its own, whose idle workers spun through their yields between blocks. On 16
/// cores, chr20 30x, that spinning cost CollectQualityYieldMetrics 20.6 s of CPU against 18.8 s here
/// and ValidateSamFile 23.7 s against 22.3 s, at the same peak RSS.
fn inflaters() -> &'static mpsc::Sender<InflateJob> {
    static INFLATERS: OnceLock<mpsc::Sender<InflateJob>> = OnceLock::new();
    INFLATERS.get_or_init(|| {
        let (jobs, queue) = mpsc::channel::<InflateJob>();
        let queue = Arc::new(Mutex::new(queue));
        for _ in 0..inflate_workers() {
            let queue = Arc::clone(&queue);
            std::thread::spawn(move || {
                let mut decompressor = libdeflater::Decompressor::new();
                loop {
                    let job = queue.lock().unwrap().recv();
                    let Ok((blocks, answer)) = job else { return };
                    let _ = answer.send(inflate_blocks(&mut decompressor, &blocks));
                }
            });
        }
        jobs
    })
}

/// The blocks' bytes, with the checks noodles' `frame::inflate` made: the inflated length is the
/// declared ISIZE and its CRC32 the declared one.
fn inflate_blocks(decompressor: &mut libdeflater::Decompressor, blocks: &[Vec<u8>]) -> Inflated {
    let total: usize = blocks.iter().map(|b| declared_size(b) as usize).sum();
    let mut out = vec![0u8; total];
    let mut at = 0;
    for block in blocks {
        if let Err(e) = inflate_block(decompressor, block, &mut out[at..]) {
            out.truncate(at);
            return (out, Some(e));
        }
        at += declared_size(block) as usize;
    }
    (out, None)
}

/// One block into the head of `out`, which holds at least its declared size.
fn inflate_block(
    decompressor: &mut libdeflater::Decompressor,
    block: &[u8],
    out: &mut [u8],
) -> io::Result<()> {
    let invalid = |what: &str| io::Error::new(io::ErrorKind::InvalidData, what.to_string());
    let size = declared_size(block) as usize;
    let footer = &block[block.len() - FOOTER..];
    let crc = u32::from_le_bytes([footer[0], footer[1], footer[2], footer[3]]);
    let target = &mut out[..size];
    let n = decompressor
        .deflate_decompress(&block[HEADER..block.len() - FOOTER], target)
        .map_err(|_| invalid("invalid deflate data"))?;
    if n != size {
        return Err(invalid("block size mismatch"));
    }
    let mut sum = libdeflater::Crc::new();
    sum.update(target);
    if sum.sum() != crc {
        return Err(invalid("block data checksum mismatch"));
    }
    Ok(())
}

/// The ISIZE a whole block's footer declares.
fn declared_size(block: &[u8]) -> u32 {
    let f = &block[block.len() - 4..];
    u32::from_le_bytes([f[0], f[1], f[2], f[3]])
}

/// The jobs of one stream, in its order, a bounded number ahead of the reader, cut by a thread of
/// its own that owns the compressed stream until [`BlockInflater::finish`] takes it back.
pub struct BlockInflater<R> {
    results: Option<mpsc::Receiver<mpsc::Receiver<Inflated>>>,
    cutter: Option<std::thread::JoinHandle<R>>,
    current: Vec<u8>,
    at: usize,
    /// The error to raise once `current` is handed over.
    failed: Option<io::Error>,
}

impl<R: Read + Send + 'static> BlockInflater<R> {
    fn new(workers: usize, mut inner: R) -> Self {
        let (send, results) = mpsc::sync_channel(2 * workers.max(1));
        let cutter = std::thread::spawn(move || {
            loop {
                let mut blocks = Vec::with_capacity(JOB_BLOCKS);
                let mut failed = None;
                while blocks.len() < JOB_BLOCKS {
                    match next_raw_block(&mut inner) {
                        Ok(Some(block)) => blocks.push(block),
                        Ok(None) => break,
                        Err(e) => {
                            failed = Some(e);
                            break;
                        }
                    }
                }
                let ended = blocks.len() < JOB_BLOCKS;
                if !blocks.is_empty() {
                    let (answer, result) = mpsc::sync_channel(1);
                    if inflaters().send((blocks, answer)).is_err() || send.send(result).is_err() {
                        break;
                    }
                }
                if let Some(e) = failed {
                    let (answer, result) = mpsc::sync_channel(1);
                    let _ = answer.send((Vec::new(), Some(e)));
                    let _ = send.send(result);
                }
                if ended {
                    break;
                }
            }
            inner
        });
        BlockInflater {
            results: Some(results),
            cutter: Some(cutter),
            current: Vec::new(),
            at: 0,
            failed: None,
        }
    }

    /// The compressed stream back, where the cutting thread left it.
    pub fn finish(mut self) -> io::Result<R> {
        self.results = None;
        self.cutter
            .take()
            .expect("finished once")
            .join()
            .map_err(|_| io::Error::other("the cutting thread panicked"))
    }
}

/// One whole block as it is on the disk, header to footer, or `None` at the end of the stream.
fn next_raw_block<R: Read>(inner: &mut R) -> io::Result<Option<Vec<u8>>> {
    let mut block = Vec::with_capacity(MAX_BLOCK);
    let got = read_up_to(inner, &mut block, HEADER)?;
    if got == 0 {
        return Ok(None);
    }
    let length = (got == HEADER)
        .then(|| block_length(&block))
        .flatten()
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "invalid BGZF header"))?;
    if read_up_to(inner, &mut block, length - HEADER)? < length - HEADER {
        return Err(io::ErrorKind::UnexpectedEof.into());
    }
    Ok(Some(block))
}

impl<R> Read for BlockInflater<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        loop {
            if self.at < self.current.len() {
                let n = (self.current.len() - self.at).min(buf.len());
                buf[..n].copy_from_slice(&self.current[self.at..self.at + n]);
                self.at += n;
                return Ok(n);
            }
            if let Some(e) = self.failed.take() {
                self.results = None;
                return Err(e);
            }
            let Some(results) = &self.results else {
                return Ok(0);
            };
            let Ok(result) = results.recv() else {
                self.results = None;
                return Ok(0);
            };
            match result.recv() {
                Ok((bytes, failed)) => {
                    self.current = bytes;
                    self.at = 0;
                    self.failed = failed;
                }
                Err(_) => {
                    self.results = None;
                    return Err(io::Error::other("an inflating thread stopped"));
                }
            }
        }
    }
}

/// Why decoding a stream stopped.
#[derive(Debug)]
pub enum Failure {
    /// The inflated stream could not be read.
    Io(io::Error),
    /// What [`BamReader`] raised on the same bytes.
    Bam(ReadError),
}

impl From<io::Error> for Failure {
    fn from(e: io::Error) -> Self {
        Failure::Io(e)
    }
}

/// [`BamReader`] over an inflated stream rather than a slice: the same header, the same records
/// and the same errors, holding no more of the stream than the record being decoded.
pub struct RecordStream<R> {
    inner: R,
    buf: Vec<u8>,
    start: usize,
    end_of_stream: bool,
    /// The header's binary dictionary, once [`Self::header`] has read it.
    pub binary_sequences: Vec<(String, i32)>,
}

impl<R: Read> RecordStream<R> {
    pub fn new(inner: R) -> Self {
        RecordStream {
            inner,
            buf: Vec::new(),
            start: 0,
            end_of_stream: false,
            binary_sequences: Vec::new(),
        }
    }

    /// Reads until `n` bytes past `start` are held, or the stream ends.
    fn fill(&mut self, n: usize) -> io::Result<()> {
        while self.buf.len() - self.start < n && !self.end_of_stream {
            if self.start > 0 && self.start >= self.buf.len() / 2 {
                self.buf.drain(..self.start);
                self.start = 0;
            }
            let len = self.buf.len();
            self.buf.resize(len + CHUNK, 0);
            let got = loop {
                match self.inner.read(&mut self.buf[len..]) {
                    Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                    other => break other,
                }
            };
            self.buf.truncate(len + *got.as_ref().unwrap_or(&0));
            if got? == 0 {
                self.end_of_stream = true;
            }
        }
        Ok(())
    }

    /// [`BamReader::new`]. A `Truncated` answer is only final once the whole stream is held,
    /// which is when it reports the length the whole-file read would have.
    pub fn header(&mut self) -> Result<SamHeader, Failure> {
        loop {
            match BamReader::new(&self.buf) {
                Ok(reader) => {
                    self.start = reader.records_start();
                    self.binary_sequences = reader.header.binary_sequences;
                    return Ok(reader.header.text);
                }
                Err(ReadError::Truncated { need, .. }) if !self.end_of_stream => self.fill(need)?,
                Err(e) => return Err(Failure::Bam(e)),
            }
        }
    }

    /// [`BamReader`]'s next record. `BamRecord::decode` reads no further than the length the
    /// record declares, and only reports how much it was given when that is short, by which time
    /// the rest of the stream is held, so it answers here as it did on the whole stream.
    pub fn record(&mut self) -> Result<Option<BamRecord>, Failure> {
        self.fill(4)?;
        let held = &self.buf[self.start..];
        if held.is_empty() {
            return Ok(None);
        }
        if held.len() >= 4 {
            let length = i32::from_le_bytes(held[..4].try_into().unwrap());
            if length >= 0 {
                self.fill(4 + length as usize)?;
            }
        }
        match BamRecord::decode(&self.buf[self.start..]) {
            Ok(None) => {
                self.start = self.buf.len();
                Ok(None)
            }
            Ok(Some((record, used))) => {
                self.start += used;
                Ok(Some(record))
            }
            Err(e) => {
                self.start = self.buf.len();
                Err(Failure::Bam(ReadError::Record(e)))
            }
        }
    }

    /// Up to `count` batches of whole records, each about `size` bytes, cut at the lengths
    /// they declare; and whether the cut stopped at the stream's tail: its end, or a record whose
    /// length runs past it or cannot be a length, which is left to [`Self::record`].
    fn cut(&mut self, count: usize, size: usize) -> Result<(Vec<Vec<u8>>, bool), Failure> {
        let mut batches: Vec<Vec<u8>> = Vec::with_capacity(count);
        let mut tail = false;
        while batches.len() < count && !tail {
            // What is held starts the batch, and the stream is read straight into it after that.
            let mut batch = Vec::with_capacity(size + CHUNK);
            batch.extend_from_slice(&self.buf[self.start..]);
            self.buf.clear();
            self.start = 0;
            // How many bytes of whole records the batch begins with.
            let mut whole = 0;
            // How many bytes it holds; past them it is zeroed room to read into, which a read that
            // takes a block at a time would otherwise zero again for every block.
            let mut held = batch.len();
            loop {
                while held - whole >= 4 {
                    let length = i32::from_le_bytes(batch[whole..whole + 4].try_into().unwrap());
                    if length < 0 {
                        tail = true;
                        break;
                    }
                    let total = 4 + length as usize;
                    if held - whole < total {
                        break;
                    }
                    whole += total;
                }
                if tail || whole >= size {
                    break;
                }
                if self.end_of_stream {
                    tail = true;
                    break;
                }
                if held == batch.len() {
                    batch.resize(held + CHUNK, 0);
                }
                let got = loop {
                    match self.inner.read(&mut batch[held..]) {
                        Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                        other => break other,
                    }
                };
                held += *got.as_ref().unwrap_or(&0);
                if got? == 0 {
                    self.end_of_stream = true;
                }
            }
            batch.truncate(held);
            // The bytes past the whole records are held, for the next batch or for `record`.
            self.buf.extend_from_slice(&batch[whole..]);
            batch.truncate(whole);
            if !batch.is_empty() {
                batches.push(batch);
            }
        }
        Ok((batches, tail))
    }

    /// Decodes every remaining record and keeps none, answering with the first error
    /// [`Self::record`] would have met. The records are cut at the lengths they declare and
    /// decoded on every core, a batch at a time; a record whose length runs past the end of the
    /// stream, or cannot be a length, is left to [`Self::record`], after the batches before it.
    pub fn check_records(&mut self) -> Result<(), Failure> {
        let threads = rayon::current_num_threads().max(1);
        loop {
            let (batches, tail) = self.cut(threads, BATCH)?;
            use rayon::prelude::*;
            let first_error = batches
                .par_iter()
                .map(|batch| {
                    let mut p = 0;
                    while p < batch.len() {
                        match BamRecord::decode(&batch[p..]) {
                            Ok(Some((_, used))) => p += used,
                            Ok(None) => break,
                            Err(e) => return Some(e),
                        }
                    }
                    None
                })
                .collect::<Vec<_>>()
                .into_iter()
                .flatten()
                .next();
            if let Some(e) = first_error {
                self.start = self.buf.len();
                return Err(Failure::Bam(ReadError::Record(e)));
            }
            if tail {
                while self.record()?.is_some() {}
                return Ok(());
            }
        }
    }

    pub fn into_inner(self) -> R {
        self.inner
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    /// A record with every kind of tag, its tag block written by hand after `tags`.
    fn record_with(tags: &[u8]) -> Vec<u8> {
        use htsjdk_bam::cigar::{Cigar, CigarElement, Op};
        let record = BamRecord {
            read_name: "r1".to_string(),
            flags: 0,
            reference_index: 0,
            alignment_start: 5,
            mapping_quality: 60,
            cigar: Cigar::new(vec![CigarElement {
                length: 4,
                op: Op::M,
            }]),
            mate_reference_index: -1,
            mate_alignment_start: 0,
            inferred_insert_size: 0,
            read_bases: b"ACGT".to_vec(),
            base_qualities: vec![30, 31, 32, 33],
            tags: htsjdk_bam::tag::Tags::new(),
        };
        let mut raw = record.encode().unwrap();
        raw.extend_from_slice(tags);
        let length = (raw.len() - 4) as i32;
        raw[..4].copy_from_slice(&length.to_le_bytes());
        raw
    }

    /// Only the kept tags and `RG` decode, as the whole decode gives them; a block holding what
    /// only the whole decode answers for is left to it.
    #[test]
    fn a_record_decodes_with_only_the_tags_kept() {
        let mut block = Vec::new();
        block.extend_from_slice(b"XAZchr1,+5,4M,0;\0");
        block.extend_from_slice(b"OQZ!!!!\0");
        block.extend_from_slice(b"NMc\x01");
        block.extend_from_slice(b"XBBs\x02\0\0\0\x01\0\x02\0");
        block.extend_from_slice(b"RGZgroup\0");
        block.extend_from_slice(b"XFf\0\0\x80\x3f");
        let raw = record_with(&block);
        let mut scratch = Vec::new();
        let (light, used) = decode_keeping(&raw, &[b"OQ"], &mut scratch).unwrap();
        assert_eq!(used, raw.len());
        let (mut light, mut whole) = (light, BamRecord::decode(&raw).unwrap().unwrap().0);
        for key in [b"OQ", b"RG", b"XA", b"NM", b"XB", b"XF"] {
            let tag = htsjdk_bam::tag::Tag::new(key);
            let kept = matches!(key, b"OQ" | b"RG");
            assert_eq!(light.tags.get(tag), whole.tags.get(tag).filter(|_| kept));
            assert!(whole.tags.get(tag).is_some());
        }
        (light.tags, whole.tags) = (htsjdk_bam::tag::Tags::new(), htsjdk_bam::tag::Tags::new());
        assert_eq!(format!("{light:?}"), format!("{whole:?}"));

        for refused in [
            &b"XHH0A\0"[..],
            b"XAZunterminated",
            b"XBBq\x01\0\0\0\x01",
            b"XBBc\xff\xff\xff\xff",
            b"XBBi\x02\0\0\0\x01\0\0\0",
            b"X",
        ] {
            assert!(decode_keeping(&record_with(refused), &[], &mut scratch).is_none());
        }
    }

    /// The check that skips the blocks' bodies answers as the walk through all of them does.
    #[test]
    fn the_structure_check_answers_as_reading_every_block_does() {
        let eof: &[u8] = &[
            0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, 0x42, 0x43, 2, 0, 0x1b, 0, 3, 0, 0, 0, 0,
            0, 0, 0, 0, 0,
        ];
        let two = [eof, eof].concat();
        let mut bad_magic = two.clone();
        bad_magic[28] = 0;
        let mut bad_length = two.clone();
        bad_length[28 + 16] = 0;
        let cases: [&[u8]; 7] = [
            b"",
            eof,
            &two,
            &two[..two.len() - 1],
            &two[..28 + 10],
            &bad_magic,
            &bad_length,
        ];
        let path = std::env::temp_dir().join(format!("structure.{}.bam", std::process::id()));
        for (i, case) in cases.iter().enumerate() {
            std::fs::write(&path, case).unwrap();
            let mut blocks = Blocks::new(*case);
            io::copy(&mut blocks, &mut io::sink()).unwrap();
            assert_eq!(
                structure_clean(path.to_str().unwrap()),
                Some(!blocks.damaged),
                "case {i}"
            );
        }
        std::fs::remove_file(&path).unwrap();
    }

    /// What the tools did before: the whole file, inflated, every record decoded.
    fn whole_file(path: &str) -> Result<(SamHeader, Vec<BamRecord>), String> {
        let raw = std::fs::read(path).map_err(|e| format!("{e}"))?;
        if raw.starts_with(&[0x1f, 0x8b]) {
            let plain = crate::bgzf::decompress_owned(raw).map_err(|e| format!("{e:?}"))?;
            let reader = BamReader::new(&plain).map_err(|e| format!("{e:?}"))?;
            let header = reader.header.text.clone();
            let records = reader
                .collect::<Result<Vec<_>, _>>()
                .map_err(|e| format!("{e:?}"))?;
            Ok((header, records))
        } else {
            let text = String::from_utf8(raw).map_err(|e| format!("{e}"))?;
            htsjdk_bam::sam_file::read_sam(&text).map_err(|e| format!("{e:?}"))
        }
    }

    /// Opens and reads to the end, as a tool does, with the error a mid-stream fallback raises
    /// returned rather than reported.
    fn streamed(path: &str) -> (Result<(SamHeader, Vec<BamRecord>), String>, bool) {
        match Input::open(path) {
            Ok(input) => {
                let (header, mut records) = input.into_parts();
                let streaming = matches!(records, Records::Stream(..));
                let mut all = Vec::new();
                loop {
                    match records.try_next() {
                        Ok(Some(record)) => all.push(record),
                        Ok(None) => break,
                        Err(e) => return (Err(e.message()), streaming),
                    }
                }
                (Ok((header, all)), streaming)
            }
            Err(e) => (Err(e.message()), false),
        }
    }

    fn sam_text(n: usize) -> String {
        let mut text = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n");
        for i in 0..n {
            let seq: String = (0..50).map(|j| b"ACGT"[(i + j) % 4] as char).collect();
            text.push_str(&format!(
                "read{i}\t0\tchr1\t{}\t60\t50M\t*\t0\t0\t{seq}\t{}\tNM:i:{}\n",
                i + 1,
                "I".repeat(50),
                i % 3
            ));
        }
        text
    }

    #[test]
    fn records_one_line_at_a_time_write_the_sam_the_whole_slice_does() {
        let (header, records) = htsjdk_bam::sam_file::read_sam(&sam_text(50)).unwrap();
        let mut text = header.encode();
        for record in &records {
            text.push_str(&sam_line(&header, record).unwrap());
            text.push('\n');
        }
        assert_eq!(
            Some(text),
            htsjdk_bam::sam_file::write_sam(&header, &records)
        );
    }

    /// The plain BAM stream of `n` records, and where its records begin.
    fn plain_bam(n: usize) -> (Vec<u8>, usize) {
        let (header, records) = htsjdk_bam::sam_file::read_sam(&sam_text(n)).unwrap();
        let mut writer = htsjdk_bam::writer::BamWriter::new(Vec::new(), &header).unwrap();
        for record in &records {
            writer.write(record).unwrap();
        }
        let plain = htsjdk_bgzf::decompress_all(&writer.finish().unwrap()).unwrap();
        let start = BamReader::new(&plain).unwrap().records_start();
        (plain, start)
    }

    fn bgzf(plain: &[u8]) -> Vec<u8> {
        let mut w = htsjdk_bgzf::BgzfWriter::new(Vec::new());
        w.write_all(plain).unwrap();
        w.into_inner().unwrap()
    }

    /// Offset of the `k`th record.
    fn record_at(plain: &[u8], start: usize, k: usize) -> usize {
        let mut p = start;
        for _ in 0..k {
            p += 4 + i32::from_le_bytes(plain[p..p + 4].try_into().unwrap()) as usize;
        }
        p
    }

    fn block_end(file: &[u8], at: usize) -> usize {
        at + u16::from_le_bytes([file[at + 16], file[at + 17]]) as usize + 1
    }

    /// The header alone is read, so a damaged or truncated block after it changes nothing, and a
    /// file whose header does not read is left to the caller.
    #[test]
    fn the_header_alone_reads_past_damage_after_it() {
        let (plain, _) = plain_bam(20_000);
        let file = bgzf(&plain);
        let second = block_end(&file, 0);
        let mut flipped = file.clone();
        flipped[block_end(&file, second) + 40] ^= 0xff;
        let truncated = file[..block_end(&file, second) + 40].to_vec();
        let expected = BamReader::new(&plain).unwrap().header.text.clone();
        let path = std::env::temp_dir().join(format!("header_only.{}.bam", std::process::id()));
        let path_str = path.to_str().unwrap();
        for case in [&file, &flipped, &truncated] {
            std::fs::write(&path, case).unwrap();
            assert_eq!(
                header_only(path_str).map(|h| h.encode()),
                Some(expected.encode())
            );
        }
        std::fs::write(&path, &file[..20]).unwrap();
        assert!(header_only(path_str).is_none());
        std::fs::remove_file(&path).unwrap();
    }

    #[test]
    fn answers_as_the_whole_file_read_did() {
        let (plain, start) = plain_bam(20_000);
        let clean = bgzf(&plain);
        let second = block_end(&clean, 0);
        assert!(block_end(&clean, second) < clean.len(), "several blocks");

        // Whether the single pass streams: every file whose blocks are sound and whose header
        // decodes. A damaged block, a truncated file, or a header that does not decode is
        // answered by the whole-file read at open, before any record.
        let mut cases: Vec<(&str, Vec<u8>, bool)> = vec![("clean", clean.clone(), true)];
        cases.push(("truncated", clean[..clean.len() - 30].to_vec(), false));
        let mut corrupt = clean.clone();
        corrupt[second + HEADER + 40] ^= 0xff;
        cases.push(("corrupt payload", corrupt, true));
        let mut lying = clean.clone();
        lying[second - 4] = lying[second - 4].wrapping_add(1);
        cases.push(("lying ISIZE", lying, false));
        let mut crc = clean.clone();
        crc[second - 8] ^= 0xff;
        cases.push(("bad CRC, which htsjdk does not check", crc, false));
        let mut trailing = clean.clone();
        trailing.extend_from_slice(b"xyz");
        cases.push(("trailing bytes", trailing, false));
        let mut short = plain.clone();
        short.truncate(short.len() - 10);
        cases.push(("truncated last record", bgzf(&short), true));
        let mut bad_length = plain.clone();
        let r = record_at(&plain, start, 2);
        bad_length[r..r + 4].copy_from_slice(&5i32.to_le_bytes());
        cases.push(("bad record length", bgzf(&bad_length), true));
        let mut huge_length = plain.clone();
        huge_length[r..r + 4].copy_from_slice(&i32::MAX.to_le_bytes());
        cases.push(("record longer than the file", bgzf(&huge_length), true));
        let mut bad_cigar = plain.clone();
        let r = record_at(&plain, start, 15_000);
        let cigar = r + 36 + bad_cigar[r + 12] as usize;
        bad_cigar[cigar] |= 0x0f;
        let bad_cigar = bgzf(&bad_cigar);
        cases.push(("unknown CIGAR operator", bad_cigar.clone(), true));
        cases.push((
            "unknown CIGAR operator, then a truncated file",
            bad_cigar[..bad_cigar.len() - 30].to_vec(),
            false,
        ));
        cases.push(("truncated header", bgzf(&plain[..20]), false));
        cases.push(("not a BAM", bgzf(b"SAM\x01 and more"), false));
        cases.push(("SAM", sam_text(20).into_bytes(), false));
        cases.push(("empty", Vec::new(), false));

        let dir = std::env::temp_dir().join(format!("bam-stream-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        for (i, (name, bytes, streams)) in cases.iter().enumerate() {
            let path = dir.join(format!("{i}.bam"));
            std::fs::write(&path, bytes).unwrap();
            let path = path.to_str().unwrap();
            let (ours, streaming) = streamed(path);
            assert_eq!(
                format!("{ours:?}"),
                format!("{:?}", whole_file(path)),
                "{name}"
            );
            assert_eq!(streaming, *streams, "{name}");
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
