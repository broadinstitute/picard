# picard-rs

Picard 3.5.0's 121 tools as native binaries, with byte-identical output. If you run
[Picard](https://github.com/broadinstitute/picard) today, you can run picard-rs with the same
arguments on the same files and get the same output files, without Java.

> **This is not the official Picard.** It is an independent reimplementation, not affiliated
> with or endorsed by the Broad Institute.

[![CI](https://github.com/IPNP-BIPN/picard-rs/actions/workflows/ci.yml/badge.svg)](https://github.com/IPNP-BIPN/picard-rs/actions/workflows/ci.yml)
[![Release](https://img.shields.io/github/v/release/IPNP-BIPN/picard-rs)](https://github.com/IPNP-BIPN/picard-rs/releases)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

## Install

### Prebuilt binaries

Download the archive for your platform from the
[latest release](https://github.com/IPNP-BIPN/picard-rs/releases/latest), with the `.sha256` file
beside it. v0.2.0 has only the Linux arm64 archive, because its x86-64 Linux and macOS builds
failed (no nasm for ISA-L). The release workflow now builds all three: Linux x86-64, Linux arm64
and macOS arm64.

```bash
VERSION=v0.2.0
TARGET=aarch64-unknown-linux-gnu   # from the next release: also x86_64-unknown-linux-gnu, aarch64-apple-darwin
curl -LO https://github.com/IPNP-BIPN/picard-rs/releases/download/$VERSION/picard-rs-$VERSION-$TARGET.tar.gz
tar -xzf picard-rs-$VERSION-$TARGET.tar.gz
export PATH="$PWD/picard-rs-$VERSION-$TARGET/bin:$PATH"
```

### From source

You need [rustup](https://rustup.rs). The toolchain (Rust 1.98.0) is pinned in
`rust-toolchain.toml` and installed on the first build.

```bash
git clone https://github.com/IPNP-BIPN/picard-rs
cd picard-rs
cargo build --release --locked
export PATH="$PWD/target/release:$PATH"
```

## Running a tool

Every Picard tool is its own binary, named exactly as in Picard: `MarkDuplicates`, `SortSam`,
`CollectAlignmentSummaryMetrics`. Arguments are Picard's, written the way Picard takes them,
`NAME=value`, with the long or the short name:

```bash
# Picard
java -jar picard.jar MarkDuplicates I=sorted.bam O=marked.bam M=dup_metrics.txt

# picard-rs
MarkDuplicates I=sorted.bam O=marked.bam M=dup_metrics.txt
```

The records, the metrics and the rest of the header in `marked.bam` and `dup_metrics.txt` come
out identical to Picard's; [Getting the same bytes as Picard](#getting-the-same-bytes-as-picard)
lists the setting that matters and the header lines that do not match yet. The arguments, their defaults and what they do are Picard's, so the
[Picard documentation](https://broadinstitute.github.io/picard/command-line-overview.html) is the
reference for every tool.

### Keeping your scripts as they are

If your scripts call `picard <Tool> ...` (the Bioconda wrapper's form), the `picard` script
(`packaging/picard`) runs them with picard-rs underneath. From the next release it is in every
archive's `bin/`, beside the tools. JVM options such as `-Xmx4g` are dropped, with a note:

```bash
picard SortSam I=input.bam O=sorted.bam SORT_ORDER=coordinate
picard CollectInsertSizeMetrics I=sorted.bam O=insert_size.txt H=insert_size.pdf
```

### A typical run

```bash
AddOrReplaceReadGroups I=aligned.bam O=rg.bam RGID=1 RGLB=lib1 RGPL=ILLUMINA RGPU=unit1 RGSM=sample1
SortSam I=rg.bam O=sorted.bam SORT_ORDER=coordinate CREATE_INDEX=true
MarkDuplicates I=sorted.bam O=marked.bam M=dup_metrics.txt CREATE_INDEX=true
CollectAlignmentSummaryMetrics I=marked.bam O=alignment_summary.txt R=reference.fasta
CollectInsertSizeMetrics I=marked.bam O=insert_size.txt H=insert_size.pdf
```

### What differs from running Picard

The output files are the same. The command line around them has a few differences, listed here so
none of them surprises you:

- **Only `NAME=value` is read.** Picard's newer `--INPUT x` syntax is not: `-h`, `--help` and
  `--version` work, and an argument the tool does not declare is refused, but a declared one written
  that way is ignored.
- **`MAX_RECORDS_IN_RAM` and `TMP_DIR` take effect only in the tools that sort to disk**:
  `SortSam`, `MergeBamAlignment` and `LiftoverVcf` spill to the first `TMP_DIR` (default `$TMPDIR`)
  after `MAX_RECORDS_IN_RAM` records, and `GtcToVcf` uses `TMP_DIR`. The other tools keep their
  records in memory. `SortSam` holds a second batch while it writes one out, so it can use about
  twice Picard's memory for the same `MAX_RECORDS_IN_RAM`. Neither option changes an output file.
- **`USE_JDK_INFLATER`, `VERBOSITY` and `QUIET` are accepted and have no effect.** None of them
  changes an output file in Picard either: the inflater only reads, and the last two set how much
  Picard logs. `COMPRESSION_LEVEL` and `USE_JDK_DEFLATER` do take effect, as below.
- **Illumina run folders are read in the per-tile layout only** (`.bcl` or `.bcl.gz` per cycle and
  tile). A NovaSeq run, with `.cbcl` files, or a multi-tile (`.bci`) run is not read: the tools stop
  with "No available tiles were found".
- **Headers**: metrics files carry placeholder command-line and date lines, and no tool adds its
  own `@PG` record (see [Getting the same bytes as Picard](#getting-the-same-bytes-as-picard)).
- An unknown or misspelled argument is refused with Picard's own message, usage and exit status.
  Any other error prints `Error: ...` on stderr and exits with status 1.

## Tools

All 121 command-line programs of Picard 3.5.0, by Picard's own program groups:

| Family | Count | Tools |
|---|---|---|
| Diagnostics and QC metrics | 47 | `AccumulateQualityYieldMetrics`, `AccumulateVariantCallingMetrics`, `BamIndexStats`, `CalculateFingerprintMetrics`, `CalculateReadGroupChecksum`, `CheckDuplicateMarking`, `CheckFingerprint`, `CheckTerminatorBlock`, `ClusterCrosscheckMetrics`, `CollectAlignmentSummaryMetrics`, `CollectArraysVariantCallingMetrics`, `CollectBaseDistributionByCycle`, `CollectGcBiasMetrics`, `CollectHiSeqXPfFailMetrics`, `CollectHsMetrics`, `CollectIndependentReplicateMetrics`, `CollectInsertSizeMetrics`, `CollectJumpingLibraryMetrics`, `CollectMultipleMetrics`, `CollectOxoGMetrics`, `CollectQualityYieldMetrics`, `CollectQualityYieldMetricsFlow`, `CollectQualityYieldMetricsSNVQ`, `CollectRawWgsMetrics`, `CollectRnaSeqMetrics`, `CollectRrbsMetrics`, `CollectSamErrorMetrics`, `CollectSequencingArtifactMetrics`, `CollectTargetedPcrMetrics`, `CollectUmiPrevalenceMetrics`, `CollectVariantCallingMetrics`, `CollectWgsMetrics`, `CollectWgsMetricsWithNonZeroCoverage`, `CompareMetrics`, `CompareSAMs`, `ConvertHaplotypeDatabaseToVcf`, `ConvertSequencingArtifactToOxoG`, `CrosscheckFingerprints`, `CrosscheckReadGroupFingerprints` (deprecated), `EstimateLibraryComplexity`, `ExtractFingerprint`, `IdentifyContaminant`, `LiftOverHaplotypeMap`, `MeanQualityByCycle`, `QualityScoreDistribution`, `ValidateSamFile`, `ViewSam` |
| Read data (SAM/BAM) | 31 | `AddCommentsToBam`, `AddOATag`, `AddOrReplaceReadGroups`, `BamToBfq`, `BuildBamIndex`, `CleanSam`, `CollectDuplicateMetrics`, `DownsampleSam`, `FastqToSam`, `FilterSamReads`, `FixMateInformation`, `GatherBamFiles`, `MarkDuplicates`, `MarkDuplicatesWithMateCigar`, `MergeBamAlignment`, `MergeSamFiles`, `PositionBasedDownsampleSam`, `ReorderSam`, `ReplaceSamHeader`, `RevertOriginalBaseQualitiesAndAddMateCigar`, `RevertSam`, `SamFormatConverter`, `SamToFastq`, `SamToFastqWithTags`, `SetNmAndUqTags` (deprecated), `SetNmMdAndUqTags`, `SimpleMarkDuplicatesWithMateCigar`, `SortSam`, `SplitSamByLibrary`, `SplitSamByNumberOfReads`, `UmiAwareMarkDuplicatesWithMateCigar` |
| Variant manipulation (VCF) | 12 | `FixVcfHeader`, `GatherVcfs`, `LiftoverVcf`, `MakeSitesOnlyVcf`, `MakeVcfSampleNameMap`, `MergeVcfs`, `RenameSampleInVcf`, `SortVcf`, `SplitVcfs`, `UpdateVcfSequenceDictionary`, `VcfFormatConverter`, `VcfToIntervalList` |
| Variant evaluation | 2 | `FindMendelianViolations`, `GenotypeConcordance` |
| Variant filtering | 1 | `FilterVcf` |
| Intervals | 4 | `BedToIntervalList`, `IntervalListToBed`, `IntervalListTools`, `LiftOverIntervalList` |
| Reference | 6 | `BaitDesigner`, `CreateSequenceDictionary`, `ExtractSequences`, `NonNFastaSize`, `NormalizeFasta`, `ScatterIntervalsByNs` |
| Base calling (Illumina) | 7 | `CheckIlluminaDirectory`, `CollectIlluminaBasecallingMetrics`, `CollectIlluminaLaneMetrics`, `ExtractIlluminaBarcodes`, `IlluminaBasecallsToFastq`, `IlluminaBasecallsToSam`, `MarkIlluminaAdapters` |
| Genotyping arrays | 9 | `BpmToNormalizationManifestCsv`, `CombineGenotypingArrayVcfs`, `CompareGtcFiles`, `CreateBafRegressMetricsFile`, `CreateExtendedIlluminaManifest`, `CreateVerifyIDIntensityContaminationMetricsFile`, `GtcToVcf`, `MergePedIntoVcf`, `VcfToAdpc` |
| Other | 2 | `FifoBuffer`, `SortGff` |

## Getting the same bytes as Picard

The same command writes the same file. Like Picard, picard-rs compresses every BAM, compressed VCF,
FASTQ and tabix index with Intel's GKL deflater at `COMPRESSION_LEVEL` (5 unless given), and with
libdeflate when `USE_JDK_DEFLATER=true` (despite its name, that is what Picard 3.5.0 uses then:
htsjdk 5 picks libdeflate whenever it can). A run of each gives the same bytes:

```bash
java -jar picard.jar SortSam I=in.bam O=picard.bam SORT_ORDER=coordinate
SortSam I=in.bam O=picard-rs.bam SORT_ORDER=coordinate
cmp picard.bam picard-rs.bam && echo identical
```

The lines a tool writes about its own run are Picard's too: a metrics file opens with
`# <Tool> <arguments>` and `# Started on: <date>`, and the tools that stamp a SAM/BAM header
(`MarkDuplicates` and its three variants, `DownsampleSam`, `PositionBasedDownsampleSam`,
`IntervalListTools`) add the same `@PG` record Picard adds. The argument line lists every argument
with its value, defaults included, in Picard's order and format, so it matches Picard's when both
are given the same arguments and the same paths: pass `USE_JDK_DEFLATER=true USE_JDK_INFLATER=true`
to picard-rs as well (it accepts them) if you compare those lines. Two header values can still
differ, and the comparisons in CI leave them out:

- `# Started on:` is the time the run started, so no two runs share it. The time zone is named by
  the C library, which in a few zones abbreviates differently from Java (`-03` where Java writes
  `BRT`);
- `UR:` paths in `@SQ` lines and sequence dictionaries, which are where the files were on disk.

Everything else, records, metrics and the other header lines included, is compared byte for byte.
So a SortSam BAM compares with `cmp`; for a metrics file, compare everything but the
`# Started on:` line.

How this is measured: on every change, CI runs Picard 3.5.0 in a pinned container on real x86-64
and compares byte for byte, on 119 conformance suites and on a covering array per tool that runs
every pair of argument values on both sides. All 121 arrays match on every row. Five more suites
(`markduplicates-noreadgroup`, `cram-io`, `strict-validation`, `filterandmerge`, `rawrecords`)
run but have no golden yet, so nothing is compared for them.
[`docs/VALIDATION.md`](docs/VALIDATION.md) has the per-tool results and the method.

## Performance

At 2,000,000 reads on real x86-64, picard-rs runs **1.46x** faster than Picard in wall-clock time
(1.36x net of JVM startup), with byte-identical output. On small inputs the gap is larger, because
there is no JVM to start. That figure predates the first optimisation pass (BGZF input inflated
on every core, mimalloc, MarkDuplicates' quadratic lookups removed), which has not yet been
re-measured on x86-64.
[Decision 0004](docs/decisions/0004-the-speedup-is-mostly-jvm-startup-until-it-is-not.md) has the
measurements.

## Reporting a difference

If a file from picard-rs differs from Picard's (run with the two arguments above), that is a bug,
and the most useful issue this project can receive. Please
[open an issue](https://github.com/IPNP-BIPN/picard-rs/issues/new) with the tool, the full
command line, and if possible a small input that reproduces it.

## Who

picard-rs is developed by [BIPN](https://github.com/IPNP-BIPN) (Bioinformatics for Psychiatry &
Neuroscience) at the Institute of Psychiatry and Neuroscience of Paris (IPNP), Inserm U1266,
Université Paris Cité. It is part of a wider effort with
[htsjdk-rs](https://github.com/IPNP-BIPN/htsjdk-rs) and [gatk-rs](https://github.com/IPNP-BIPN/gatk-rs)
(GATK, in progress). In a GATK image, `gatk MarkDuplicates ...` runs picard-rs's binary; replacing
GATK and Picard in a WDL or Terra pipeline is covered by gatk-rs's
[docs/drop-in.md](https://github.com/IPNP-BIPN/gatk-rs/blob/main/docs/drop-in.md). Commits are co-authored with the AI model that wrote them, and go through the
same CI as any other change.

## License

MIT, matching Picard. See `LICENSE` and `NOTICE`; the code ported from other projects (ISA-L, zlib,
FDLIBM, Apache Commons Math) is credited in `THIRD-PARTY-NOTICES`, and each release archive lists
the licence of every crate linked into its binaries in `THIRD-PARTY-LICENSES.txt`.
