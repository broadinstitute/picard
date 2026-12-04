//! `UmiAwareMarkDuplicatesWithMateCigar` as a runnable binary: the covering array's port side.
//!
//! Ports `picard.sam.markduplicates.UmiAwareMarkDuplicatesWithMateCigar.doWork` at tag 3.4.0 over
//! `SimpleMarkDuplicatesWithMateCigar`: htsjdk's duplicate sets, each broken up again by UMI, the
//! records written with their duplicate flags and (where `MOLECULAR_IDENTIFIER_TAG` names one) the
//! molecular identifier of the UMI they were assigned, and a second metrics file about the UMIs.
//! The sets and the metrics are `picard_analysis::umi_aware`.
//!
//! The duplication metrics file the parent writes is accepted and written in the plain form the
//! other duplicate markers' binaries write it in: its content is not what this array compares.

use std::sync::Arc;

use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::sam_file::write_sam;
use htsjdk_bam::tag::{Tag, TagValue};
use htsjdk_metrics::file::MetricsFile;
use picard_analysis::bam_stream::{Input, Records};
use picard_analysis::mark_duplicates::{
    base_quality_score, Options, Record, ScoringStrategy, Span,
};
use picard_analysis::mate_cigar_duplicates::needs_mate_cigar;
use picard_analysis::metrics_cli::{fail, read_input, thrown, Args};
use picard_analysis::stream_output::Output;
use picard_analysis::umi_aware::{decided_alone, run, Answer, Bucket, UmiAwareOptions, UmiWindow};

const DUPLICATE_READ: u16 = 0x400;

fn string_tag(record: &BamRecord, name: &[u8; 2]) -> Option<String> {
    match record.tags.find(Tag::new(name)).as_deref() {
        Some(TagValue::Str(s)) => Some(s.clone()),
        _ => None,
    }
}

fn tag_of(name: &str) -> Tag {
    let bytes = name.as_bytes();
    Tag::new(&[bytes[0], bytes[1]])
}

fn main() {
    picard_analysis::argument_check::check("UmiAwareMarkDuplicatesWithMateCigar");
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
    let args = Args::from_env(&[
        ("I", "INPUT"),
        ("O", "OUTPUT"),
        ("M", "METRICS_FILE"),
        ("ASO", "ASSUME_SORT_ORDER"),
        ("UMI_METRICS", "UMI_METRICS_FILE"),
        ("R", "REFERENCE_SEQUENCE"),
    ]);
    let inputs = args.all("INPUT");
    if inputs.is_empty() {
        fail("Argument 'INPUT' is required");
    }
    let output = args.required("OUTPUT");
    let metrics_path = args.required("METRICS_FILE");
    let umi_metrics_path = args.required("UMI_METRICS_FILE");

    let scoring = match args
        .get("DUPLICATE_SCORING_STRATEGY")
        .unwrap_or("SUM_OF_BASE_QUALITIES")
    {
        "SUM_OF_BASE_QUALITIES" => ScoringStrategy::SumOfBaseQualities,
        "TOTAL_MAPPED_REFERENCE_LENGTH" => ScoringStrategy::TotalMappedReferenceLength,
        "RANDOM" => ScoringStrategy::Random,
        other => fail(&format!(
            "Argument 'DUPLICATE_SCORING_STRATEGY' cannot be set to '{other}': invalid value"
        )),
    };
    let base = Options {
        scoring,
        remove_duplicates: args.bool("REMOVE_DUPLICATES", false),
        parse_read_names: !read_name_regex.is_off(),
        read_name_regex,
        max_optical_duplicate_set_size: picard_analysis::args::process()
            .into_iter()
            .find_map(|a| {
                a.strip_prefix("MAX_OPTICAL_DUPLICATE_SET_SIZE=")
                    .and_then(|v| v.parse().ok())
            })
            .unwrap_or(300_000),
        read_barcodes: false,
        assume_mate_cigar: true,
        ..Options::default()
    };
    let umi_tag = args.get("UMI_TAG_NAME").unwrap_or("RX").to_string();
    let options = UmiAwareOptions {
        base: base.clone(),
        max_edit_distance_to_join: args.int("MAX_EDIT_DISTANCE_TO_JOIN", 1) as i32,
        molecular_identifier_tag: args.get("MOLECULAR_IDENTIFIER_TAG").is_some(),
        allow_missing_umis: args.bool("ALLOW_MISSING_UMIS", false),
        duplex_umi: args.bool("DUPLEX_UMI", false),
    };

    // ASSUME_SORT_ORDER is written into the header by `openInputs`, so it decides the check below
    // as surely as the file does.
    // `ASSUME_SORTED=true` stands for `ASSUME_SORT_ORDER=coordinate`.
    let assumed = args.get("ASSUME_SORT_ORDER").or_else(|| {
        args.get("ASSUME_SORTED")
            .is_some_and(picard_analysis::args::is_true)
            .then_some("coordinate")
    });
    // Read twice: once to measure the file (below), once to mark and write it, holding only the
    // window. One input is streamed, and its first read checks the whole file, so a damaged one
    // is refused here as reading it whole refused it. Several are merged in memory by
    // `openInputs`, once per pass.
    let open = |streamed: Option<bool>| -> (SamHeader, Records, bool) {
        if let [input] = inputs.as_slice() {
            let opened = match streamed {
                None => Input::open(input),
                Some(streamed) => Input::reopen(input, streamed),
            }
            .unwrap_or_else(|e| fail(&e.message()));
            let streams = opened.streams();
            let (mut header, records) = opened.into_parts();
            if let Some(order) = assumed {
                header.set_sort_order(order);
            }
            return (header, records, streams);
        }
        let (header, records) = picard_analysis::merge_sam_files::open_inputs(
            inputs.iter().map(|input| read_input(input)).collect(),
            assumed,
        )
        .unwrap_or_else(|message| thrown(&message));
        // Only an order this tool refuses before reading a record makes reading one throw.
        let records = records.unwrap_or_default();
        (header, Records::Decoded(records.into_iter(), None), false)
    };
    let (mut header, records, streamed) = open(None);
    if header.attributes.get("SO") != Some("coordinate") {
        thrown("picard.PicardException: This program requires inputs in coordinate SortOrder");
    }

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
    let library_of = |record: &BamRecord| -> (Arc<str>, i32) {
        let group = record.tags.find(Tag::new(b"RG"));
        let id = match group.as_deref() {
            Some(TagValue::Str(s)) => Some(s.as_str()),
            _ => None,
        };
        match id.and_then(|id| header.read_groups.iter().position(|group| group.id == id)) {
            Some(position) => (libraries[position].clone(), position as i32),
            None => (unknown_library.clone(), -1),
        }
    };
    let umi_tag_name: [u8; 2] = {
        let bytes = umi_tag.as_bytes();
        [bytes[0], bytes[1]]
    };
    // Each record's UMI is kept beside what the marking keeps of it.
    let to_record = |record: &BamRecord| -> (Record, Option<String>) {
        let (library, read_group) = library_of(record);
        let marked = Record {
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
            barcode: None,
            existing_dt: string_tag(record, b"DT"),
            read_group_id: picard_analysis::mark_duplicates::read_group_id(record, &group_ids),
            mate_span: match record.tags.find(Tag::new(b"MC")).as_deref() {
                Some(TagValue::Str(text)) => htsjdk_bam::text_parse::parse_cigar(text)
                    .ok()
                    .as_ref()
                    .map(Span::of),
                _ => None,
            },
            mate_alignment_start: record.mate_alignment_start,
        };
        (marked, string_tag(record, &umi_tag_name))
    };

    let contigs: Vec<String> = header.sequences.iter().map(|s| s.name.clone()).collect();

    // A first pass keeps nothing of a record: it finds the refusal below, the libraries, whether
    // the file is in the order its header claims, and how far a leading clip can put a record's
    // read coordinate before its start, which is how long the marking pass must hold a position.
    //
    // The refusal is htsjdk's, from `SAMUtils.getMateUnclippedStart`/`End`, and WHICH record it
    // names is decided by the sort `DuplicateSetIterator` runs before it cuts a set: Java's sort
    // begins by comparing `a[1]` against `a[0]`, so the record named is the second of the file.
    let mut missing: [Option<String>; 3] = [None, None, None];
    let mut libraries: Vec<String> = Vec::new();
    let mut sorted = true;
    let mut reach = 0i32;
    let mut previous: Option<(i32, i32)> = None;
    for (index, record) in records.enumerate() {
        let (marked, _) = to_record(&record);
        if needs_mate_cigar(&marked) && marked.mate_span.is_none() {
            let slot = &mut missing[index.min(2)];
            if slot.is_none() {
                *slot = Some(picard_analysis::view_sam::sam_string(&header, &record));
            }
        }
        if !libraries.iter().any(|known| *known == *marked.library) {
            libraries.push(marked.library.to_string());
        }
        let key = if marked.reference_index < 0 {
            (i32::MAX, 0)
        } else {
            (marked.reference_index, marked.alignment_start)
        };
        sorted &= previous.is_none_or(|previous| previous <= key);
        previous = Some(key);
        if marked.reference_index >= 0 && !decided_alone(&marked) {
            let coordinate = if marked.reverse_strand() {
                marked.unclipped_end()
            } else {
                marked.unclipped_start()
            };
            reach = reach.max(marked.alignment_start.saturating_sub(coordinate));
        }
    }
    libraries.sort();
    if let Some(named) = missing[1]
        .take()
        .or(missing[0].take())
        .or(missing[2].take())
    {
        // `makeWriter` opened the output before the first record was read, and the throw
        // leaves it as it is, empty.
        let _ = std::fs::File::create(&output);
        thrown(&format!(
            "htsjdk.samtools.SAMException: Mate CIGAR (Tag MC) not found: {named}"
        ));
    }

    // `COMMENT.forEach(outputHeader::addComment)`, inherited from SimpleMarkDuplicatesWithMateCigar.
    for comment in picard_analysis::args::process()
        .into_iter()
        .filter_map(|a| a.strip_prefix("COMMENT=").map(str::to_string))
    {
        header.comments.push(format!("@CO\t{comment}"));
    }
    let program_group =
        picard_analysis::command_line::ProgramGroup::of("UmiAwareMarkDuplicatesWithMateCigar");
    let molecular_identifier_tag = args.get("MOLECULAR_IDENTIFIER_TAG").map(tag_of);

    // The window follows one library of a sorted file; anything else is marked whole, as the
    // iterator's own sort would have it.
    // shortcut: several libraries hold the file in memory, as before; window them by library if
    // such files grow large.
    let window_reach = (sorted && libraries.len() == 1).then_some(reach);
    let mut window: UmiWindow<BamRecord> =
        UmiWindow::new(&contigs, &options, &libraries, window_reach);
    // Opened before the first record, as `makeWriter` is, so a throw leaves it empty.
    let mut out =
        Output::create(&output, &header, true).unwrap_or_else(|e| fail(&format!("{e:?}")));
    // The writer is not presorted: it sorts by `SAMRecordCoordinateComparator`, which breaks a
    // tie in position on the strand, the name and the FLAGS the marking just set. A sorted file
    // only reorders within one position; an unsorted one is sorted whole. Records the comparator
    // calls equal keep the order the sets wrote them in, as its `SortingCollection` keeps it.
    let mut tied: Vec<(BamRecord, (Bucket, u64))> = Vec::new();
    let flush = |tied: &mut Vec<(BamRecord, (Bucket, u64))>, out: &mut Output| {
        tied.sort_by(|a, b| htsjdk_bam::coordinate::compare(&a.0, &b.0).then(a.1.cmp(&b.1)));
        for (written, _) in tied.drain(..) {
            out.write(&written).unwrap_or_else(|e| fail(&e.to_string()));
        }
    };
    let mut emit = |mut written: BamRecord, answer: Answer, out: &mut Output| {
        if base.remove_duplicates && answer.duplicate {
            return;
        }
        written.flags &= !DUPLICATE_READ;
        if answer.duplicate {
            written.flags |= DUPLICATE_READ;
        }
        if answer.umi_removed {
            written.tags.remove(tag_of(&umi_tag));
        }
        if let (Some(tag), Some(identifier)) =
            (molecular_identifier_tag, answer.molecular_identifier)
        {
            written.tags.insert(tag, TagValue::Str(identifier));
        }
        // `record.setAttribute(PG, chainedPgIds.get(...))`, inherited from
        // SimpleMarkDuplicatesWithMateCigar: whenever PROGRAM_RECORD_ID is set, `ADD_PG_TAG_TO_READS`
        // unread. Nothing fills `pgIdsSeen` in this one-pass tool, so the chain is empty, no `@PG` is
        // added, and every record's `PG` is removed.
        if program_group.record_id.is_some() {
            written.tags.remove(Tag::new(b"PG"));
        }
        if sorted
            && tied.last().is_some_and(|last| {
                htsjdk_bam::coordinate::file_order_compare(&last.0, &written)
                    != std::cmp::Ordering::Equal
            })
        {
            flush(&mut tied, out);
        }
        tied.push((written, answer.written));
    };
    let marked = (|| -> Result<(), String> {
        for record in open(Some(streamed)).1 {
            let (marked, umi) = to_record(&record);
            window.push(marked, umi, record)?;
            while let Some((written, answer)) = window.pop() {
                emit(written, answer, &mut out);
            }
        }
        window.finish()?;
        while let Some((written, answer)) = window.pop() {
            emit(written, answer, &mut out);
        }
        Ok(())
    })();
    if let Err(mut m) = marked {
        if window_reach.is_some() {
            // The window counted some reads out of order: the whole file says which refusal is
            // thrown first.
            let (records, umis): (Vec<Record>, Vec<Option<String>>) = open(Some(streamed))
                .1
                .map(|record| to_record(&record))
                .unzip();
            if let Err(first) = run(&records, &umis, &contigs, &options) {
                m = first;
            }
        }
        // The output was opened before the sets were iterated and is never closed after the throw:
        // a SAM writer has flushed its header by then, a BAM writer's first block is still buffered.
        drop(out);
        let partial = if output.ends_with(".sam") {
            write_sam(&header, &[]).unwrap_or_default()
        } else {
            String::new()
        };
        let _ = std::fs::write(&output, partial);
        thrown(&m)
    }
    flush(&mut tied, &mut out);
    if let Err(e) = out.finish_create_index() {
        fail(&e.to_string());
    }
    let (umi_metrics, metrics, tracked) = window.into_metrics();

    // The UMI metrics: one row per library, in the order the reference's map iterates them.
    let mut file = MetricsFile::new();
    for header in
        picard_analysis::command_line::default_headers("UmiAwareMarkDuplicatesWithMateCigar")
    {
        file.add_header(&header);
    }
    for row in &umi_metrics {
        file.add_metric(row);
    }
    if let Err(e) = std::fs::write(&umi_metrics_path, file.write()) {
        fail(&format!("{e}"));
    }

    // The duplication metrics, through `finalizeAndWriteMetrics` as every duplicate marker writes them.
    let text = picard_analysis::mark_duplicates::duplication_metrics_text(
        &picard_analysis::command_line::default_headers("UmiAwareMarkDuplicatesWithMateCigar"),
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
        &tracked.all_sets,
        &tracked.optical_sets,
        &tracked.non_optical_sets,
    );
    if let Err(e) = std::fs::write(&metrics_path, text) {
        fail(&format!("{e}"));
    }
}
