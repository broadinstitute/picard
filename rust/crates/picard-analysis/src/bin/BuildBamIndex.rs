//! `BuildBamIndex` as a runnable binary: the covering array's port side.
//!
//! Ports `picard.sam.BuildBamIndex.doWork` at tag 3.4.0. The index itself is
//! `picard_analysis::build_bam_index`, which is htsjdk's `BAMIndexer.createIndex`; this is the
//! file around it and the two refusals the tool makes before it indexes anything, in their order:
//! a SAM text file is refused by TYPE, and a BAM that is not coordinate-sorted by its header's
//! `SO`, whatever order its records are actually in.
//!
//! With no `OUTPUT` the index goes to the working directory, named after the input's FILE NAME
//! rather than beside it: `x.bai` for `x.bam`, `<name>.bai` otherwise.

use picard_analysis::args::arg;
use picard_analysis::build_bam_index::build_bam_index;

use std::io::Read;

fn refuse(message: &str) -> ! {
    eprintln!("Exception in thread \"main\" htsjdk.samtools.SAMException: {message}");
    std::process::exit(1);
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    picard_analysis::argument_check::check("BuildBamIndex");
    picard_analysis::output::install();
    let args: Vec<String> = picard_analysis::args::process().into_iter().collect();
    let input = arg(&args, "INPUT=")
        .or_else(|| arg(&args, "I="))
        .ok_or("INPUT= is required")?;
    let output = arg(&args, "OUTPUT=")
        .or_else(|| arg(&args, "O="))
        .filter(|value| value != "null")
        .unwrap_or_else(|| {
            let name = std::path::Path::new(&input)
                .file_name()
                .map(|name| name.to_string_lossy().into_owned())
                .unwrap_or_default();
            match name.strip_suffix(".bam") {
                Some(stem) => format!("{stem}.bai"),
                None => format!("{name}.bai"),
            }
        });

    let mut magic = Vec::new();
    std::fs::File::open(&input)?
        .take(2)
        .read_to_end(&mut magic)?;
    if magic != [0x1f, 0x8b] {
        refuse("Input file must be bam file, not sam file.");
    }
    // A coordinate-sorted BAM is indexed as it is read, in the one pass that inflates it. Anything
    // else, and any BAM that pass could not finish, is read whole, as before, so that it is refused
    // where and as it was: the whole read runs the same index build over the same reader, so it
    // can only answer differently by refusing first.
    let whole = || -> Result<Vec<u8>, Box<dyn std::error::Error>> {
        let raw = std::fs::read(&input)?;
        let plain = picard_analysis::bgzf::decompress_all(&raw).map_err(|e| format!("{e:?}"))?;
        let reader =
            picard_analysis::record_validation::reader(&plain).map_err(|e| format!("{e:?}"))?;
        if reader.header.text.attributes.get("SO") != Some("coordinate") {
            refuse("Input bam file must be sorted by coordinate");
        }
        Ok(build_bam_index(&raw).map_err(|e| format!("{e:?}"))?)
    };
    let streamed = picard_analysis::bam_stream::header_only(&input)
        .filter(|header| header.attributes.get("SO") == Some("coordinate"))
        .and_then(|_| {
            let file =
                std::io::BufReader::with_capacity(1 << 20, std::fs::File::open(&input).ok()?);
            picard_analysis::build_bam_index::build_bam_index_libdeflate(file).ok()
        });
    let bai = match streamed {
        Some(bai) => bai,
        None => whole()?,
    };
    std::fs::write(&output, bai)?;
    Ok(())
}
