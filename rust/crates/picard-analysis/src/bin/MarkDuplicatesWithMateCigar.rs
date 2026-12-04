//! `MarkDuplicatesWithMateCigar` as a runnable binary: the covering array's port side.
//!
//! The sibling of `MarkDuplicates` that reads the mate's position off the `MC` tag instead of
//! waiting for the mate, which is why one pass over a coordinate-sorted file is enough for it and
//! why almost every row of its array is a refusal:
//!
//! * a file that is not coordinate-sorted is refused before a record is read;
//! * `DUPLICATE_SCORING_STRATEGY=SUM_OF_BASE_QUALITIES` is refused outright, whatever the file
//!   holds, because the two ends of a pair are scored separately here and summing base qualities
//!   would let them disagree;
//! * a pair with no `MC` is skipped, and `SKIP_PAIRS_WITH_NO_MATE_CIGAR=false` turns that skip
//!   into a refusal naming the read.
//!
//! The corpus gained `mate_cigar.bam` for this: without a file that carries the tag, every row
//! measured the refusal and nothing else.

use std::sync::Arc;

use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::{Tag, TagValue};
use picard_analysis::args::arg;
use picard_analysis::bam_stream::{Input, Records};
use picard_analysis::mark_duplicates::{
    base_quality_score, Options, Record, ScoringStrategy, Span, TaggingPolicy,
};
use picard_analysis::mark_duplicates::{shared_read_group_id, Tally};
use picard_analysis::mate_cigar_duplicates::{
    refuse_up_front, skips, MateCigarOptions, Refusal, SortOrder as MateSortOrder,
};
use picard_analysis::mate_cigar_iterator::{Queue, Resolved};
use picard_analysis::stream_output::Output;

const DUPLICATE_READ: u16 = 0x400;

fn string_tag(record: &BamRecord, name: &[u8; 2]) -> Option<String> {
    record
        .tags
        .with_str(Tag::new(name), |s| s.map(str::to_string))
}

/// `setAttribute(tag, null)`, which makes a record stale whether or not it holds the tag: a block
/// read that is not canonical is written back canonical. Any other record is written the same with
/// or without the call, and a list for it costs more than looking.
fn remove_tag(record: &mut BamRecord, tag: Tag) {
    if record.tags.holds_raw() || record.tags.contains(tag) {
        record.tags.remove(tag);
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    picard_analysis::argument_check::check("MarkDuplicatesWithMateCigar");
    picard_analysis::output::install();
    // `READ_NAME_REGEX`: `null` turns the locations, and with them the optical duplicates, off.
    let read_name_regex = picard_analysis::mark_duplicates::ReadNameRegex::from_arg(
        picard_analysis::args::process()
            .into_iter()
            .find_map(|a| a.strip_prefix("READ_NAME_REGEX=").map(str::to_string))
            .as_deref(),
    )
    .unwrap_or_else(|thrown| {
        eprintln!("Exception in thread \"main\" {thrown}");
        std::process::exit(1);
    });
    let args: Vec<String> = picard_analysis::args::process().into_iter().collect();
    let inputs = picard_analysis::args::inputs(&args)?;
    let output = arg(&args, "OUTPUT=")
        .or_else(|| arg(&args, "O="))
        .ok_or("OUTPUT= is required")?;
    let metrics_file = arg(&args, "METRICS_FILE=").or_else(|| arg(&args, "M="));
    let flag = |key: &str, default: bool| {
        arg(&args, key)
            .map(|v| picard_analysis::args::is_true(&v))
            .unwrap_or(default)
    };

    let options = Options {
        scoring: match arg(&args, "DUPLICATE_SCORING_STRATEGY=").as_deref() {
            // `AbstractMarkDuplicatesCommandLineProgram.DUPLICATE_SCORING_STRATEGY =
            // TOTAL_MAPPED_REFERENCE_LENGTH`: an unset one is the one strategy this tool accepts.
            Some("SUM_OF_BASE_QUALITIES") => ScoringStrategy::SumOfBaseQualities,
            None | Some("TOTAL_MAPPED_REFERENCE_LENGTH") => {
                ScoringStrategy::TotalMappedReferenceLength
            }
            Some("RANDOM") => ScoringStrategy::Random,
            Some(other) => {
                return Err(format!("unknown DUPLICATE_SCORING_STRATEGY: {other}").into())
            }
        },
        remove_duplicates: flag("REMOVE_DUPLICATES=", false),
        remove_sequencing_duplicates: flag("REMOVE_SEQUENCING_DUPLICATES=", false),
        tagging_policy: match arg(&args, "TAGGING_POLICY=").as_deref() {
            None | Some("DontTag") => TaggingPolicy::DontTag,
            Some("OpticalOnly") => TaggingPolicy::OpticalOnly,
            Some("All") => TaggingPolicy::All,
            Some(other) => return Err(format!("unknown TAGGING_POLICY: {other}").into()),
        },
        clear_dt: flag("CLEAR_DT=", true),
        optical_duplicate_pixel_distance: arg(&args, "OPTICAL_DUPLICATE_PIXEL_DISTANCE=")
            .map(|v| v.parse::<i32>())
            .transpose()?
            .unwrap_or(100),
        parse_read_names: !read_name_regex.is_off(),
        read_name_regex,
        max_optical_duplicate_set_size: picard_analysis::args::process()
            .into_iter()
            .find_map(|a| {
                a.strip_prefix("MAX_OPTICAL_DUPLICATE_SET_SIZE=")
                    .and_then(|v| v.parse().ok())
            })
            .unwrap_or(300_000),
        barcode_tag: arg(&args, "BARCODE_TAG="),
        read_barcodes: false,
        assume_mate_cigar: true,
    };

    if let Some(stringency) = arg(&args, "VALIDATION_STRINGENCY=") {
        if !matches!(stringency.as_str(), "STRICT" | "LENIENT" | "SILENT") {
            return Err(format!("unknown VALIDATION_STRINGENCY: {stringency}").into());
        }
    }

    // ASSUME_SORT_ORDER is written into the header by `openInputs`, so it decides this check as
    // surely as the file does: a coordinate-sorted file assumed to be anything else is refused,
    // and the message says nothing about the assumption.
    // `ASSUME_SORTED=true` stands for `ASSUME_SORT_ORDER=coordinate`.
    let assumed = arg(&args, "ASSUME_SORT_ORDER=")
        .or_else(|| arg(&args, "ASO="))
        .or_else(|| {
            arg(&args, "ASSUME_SORTED=")
                .or_else(|| arg(&args, "AS="))
                .is_some_and(|v| picard_analysis::args::is_true(&v))
                .then(|| "coordinate".to_string())
        });
    // Read once, as the reference reads it. One input is streamed, and its first read checks the
    // whole file, so a damaged one is refused here as reading it whole refused it. Several are
    // merged in memory by `openInputs`.
    let (header, records) = if let [input] = inputs.as_slice() {
        let (mut header, records) = Input::open(input)?.into_parts();
        if let Some(order) = assumed.as_deref() {
            header.set_sort_order(order);
        }
        (header, records)
    } else {
        let read = |input: &String| picard_analysis::metrics_cli::read_input(input);
        let (header, records) = picard_analysis::merge_sam_files::open_inputs(
            inputs.iter().map(read).collect(),
            assumed.as_deref(),
        )
        .unwrap_or_else(|thrown| picard_analysis::metrics_cli::thrown(&thrown));
        // Only an order this tool refuses before reading a record makes reading one throw.
        let records = records.unwrap_or_default();
        (header, Records::Decoded(records.into_iter(), None))
    };
    let header_order = header
        .attributes
        .get("SO")
        .unwrap_or("unsorted")
        .to_string();
    let order = match header_order.as_str() {
        "coordinate" => MateSortOrder::Coordinate,
        "queryname" => MateSortOrder::Queryname,
        _ => MateSortOrder::Unsorted,
    };

    // The read group's library, which is what a duplicate set is cut by, and the group's index in
    // the header, which is what `closeEnough` compares. One shared string per read group, so the
    // records of a library hold a pointer each rather than a copy.
    let unknown_library: Arc<str> = Arc::from("Unknown Library");
    let group_ids: Vec<Arc<str>> = header
        .read_groups
        .iter()
        .map(|group| Arc::from(group.id.as_str()))
        .collect();
    let libraries: Vec<Arc<str>> = header
        .read_groups
        .iter()
        .map(|group| match group.attributes.get("LB") {
            Some(library) => Arc::from(library),
            None => unknown_library.clone(),
        })
        .collect();
    let library_of = |id: Option<&str>| -> (Arc<str>, i32) {
        let position = id.and_then(|id| header.read_groups.iter().position(|group| group.id == id));
        match position {
            Some(position) => (libraries[position].clone(), position as i32),
            None => (unknown_library.clone(), -1),
        }
    };
    // The barcode tag, if any, read with the others; without one RG stands in and is ignored.
    let barcode_tag = options
        .barcode_tag
        .as_ref()
        .map(|tag| Tag::new(tag.as_bytes().try_into().unwrap_or(b"RX")));

    let to_record = |record: &BamRecord| -> Record {
        // One walk of the tag block for the four tags read of every record.
        let wanted = [
            Tag::new(b"RG"),
            Tag::new(b"DT"),
            Tag::new(b"MC"),
            barcode_tag.unwrap_or(Tag::new(b"RG")),
        ];
        let (rg, existing_dt, mate_span, barcode) =
            record.tags.with_strs(wanted, |[rg, dt, mc, barcode]| {
                (
                    (library_of(rg), shared_read_group_id(rg, &group_ids)),
                    dt.map(str::to_string),
                    mc.and_then(|text| htsjdk_bam::text_parse::parse_cigar(text).ok())
                        .as_ref()
                        .map(Span::of),
                    barcode_tag.and(barcode).map(str::to_string),
                )
            });
        let ((library, read_group), read_group_id) = rg;
        Record {
            name: record.read_name.clone(),
            flags: record.flags,
            reference_index: record.reference_index,
            alignment_start: record.alignment_start,
            span: Span::of(&record.cigar),
            read_length: record.read_bases.len() as u32,
            base_quality_score: base_quality_score(&record.base_qualities),
            mate_reference_index: record.mate_reference_index,
            library,
            read_group,
            barcode,
            existing_dt,
            read_group_id,
            mate_span,
            mate_alignment_start: record.mate_alignment_start,
        }
    };

    let mate_options = MateCigarOptions {
        base: options.clone(),
        skip_pairs_with_no_mate_cigar: flag("SKIP_PAIRS_WITH_NO_MATE_CIGAR=", true),
        minimum_distance: arg(&args, "MINIMUM_DISTANCE=")
            .map(|v| v.parse::<i32>())
            .transpose()?
            .unwrap_or(-1),
    };
    let refuse = |refusal: Refusal| -> ! {
        eprintln!(
            "Exception in thread \"main\" {}: {}",
            refusal.exception(),
            refusal.message()
        );
        std::process::exit(1);
    };
    if let Err(refusal) = refuse_up_front(order, &mate_options) {
        refuse(refusal);
    }

    let mut out_header = header.clone();
    // `COMMENT.forEach(outputHeader::addComment)`.
    for comment in args
        .iter()
        .filter_map(|a| a.strip_prefix("COMMENT=").or_else(|| a.strip_prefix("CO=")))
    {
        out_header.comments.push(format!("@CO\t{comment}"));
    }
    let add_pg_tag = flag("ADD_PG_TAG_TO_READS=", true);
    // `setPGIdsSeen`: one pass cannot know which program ids the reads carry, so the chain is
    // built from the header's, less every id another record names as its `PP`.
    let previous: Vec<&str> = out_header
        .programs
        .iter()
        .filter_map(|pg| pg.attributes.get("PP"))
        .collect();
    let mut seen: Vec<Option<String>> = Vec::new();
    for pg in &out_header.programs {
        let id = Some(pg.id.clone());
        if !previous.contains(&pg.id.as_str()) && !seen.contains(&id) {
            seen.push(id);
        }
    }
    let chained = picard_analysis::command_line::chained_pg_ids(
        &mut out_header,
        &picard_analysis::command_line::hash_set_order(seen),
        &picard_analysis::command_line::ProgramGroup::of("MarkDuplicatesWithMateCigar"),
        "MarkDuplicatesWithMateCigar",
    );

    // One pass, as the reference makes it: each record is held only until the window has left its
    // position behind, then written with its flags and counted. The mate-cigar path scores a pair
    // from one end, which the base options do not say.
    let base = Options {
        assume_mate_cigar: true,
        ..options.clone()
    };
    let mut queue: Queue<BamRecord> = Queue::new(base.clone());
    let mut tally = Tally::default();
    let mut out = Output::create(&output, &out_header, false)?;
    let mut emit =
        |done: Resolved<BamRecord>, out: &mut Output| -> Result<(), Box<dyn std::error::Error>> {
            let (tag, kept) = tally.add(&done.record, &base, done.duplicate, done.optical);
            if !kept {
                return Ok(());
            }
            let mut written = done.payload;
            written.flags &= !DUPLICATE_READ;
            if done.duplicate {
                written.flags |= DUPLICATE_READ;
            }
            remove_tag(&mut written, Tag::new(b"DT"));
            if let Some(code) = tag {
                written.tags.insert(Tag::new(b"DT"), TagValue::Str(code));
            }
            // `updateProgramRecord` only CHAINS: a record with no `PG`, or with one the chain does
            // not hold (an id some other record follows), is left as it is, with a warning.
            if let (true, Some(chained)) = (add_pg_tag, &chained) {
                let old = string_tag(&written, b"PG");
                if let Some(id) = old
                    .as_deref()
                    .and_then(|old| picard_analysis::command_line::chained_id(chained, Some(old)))
                {
                    written
                        .tags
                        .insert(Tag::new(b"PG"), TagValue::Str(id.to_string()));
                }
            }
            out.write(&written)?;
            Ok(())
        };
    for written in records {
        let record = to_record(&written);
        let skip = match skips(&record, &mate_options) {
            Ok(skip) => skip,
            Err(refusal) => {
                // The whole-file read refused before the writer was opened: no output.
                drop(out);
                let _ = std::fs::remove_file(&output);
                refuse(refusal);
            }
        };
        queue.push(record, written, skip);
        while let Some(done) = queue.pop() {
            emit(done, &mut out)?;
        }
    }
    queue.finish();
    while let Some(done) = queue.pop() {
        emit(done, &mut out)?;
    }
    out.finish_create_index()?;
    let ((all_sets, optical_sets, non_optical_sets), optical_pairs) = queue.tracking();
    let metrics = tally.finish(Some(&optical_pairs));

    // `finalizeAndWriteMetrics`, shared with `MarkDuplicates`.
    if let Some(path) = metrics_file {
        let text = picard_analysis::mark_duplicates::duplication_metrics_text(
            &picard_analysis::command_line::default_headers("MarkDuplicatesWithMateCigar"),
            &metrics,
            &header
                .read_groups
                .iter()
                .map(|group| {
                    group
                        .attributes
                        .get("LB")
                        .unwrap_or("Unknown Library")
                        .to_string()
                })
                .collect::<Vec<_>>(),
            &all_sets,
            &optical_sets,
            &non_optical_sets,
        );
        std::fs::write(path, text)?;
    }
    Ok(())
}
