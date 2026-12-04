//! Port of Picard's `picard.analysis` tools.
//!
//! First ported from Picard 3.4.0, symbol by symbol, from the pinned clone in `picard/`; CI checks it
//! against Picard 3.5.0.

/// Every binary links this crate, so this is the allocator of every tool, unless it is built with
/// the `system-allocator` feature.
#[cfg(not(feature = "system-allocator"))]
#[global_allocator]
static ALLOCATOR: mimalloc::MiMalloc = mimalloc::MiMalloc;

/// mimalloc's options, as `(mi_option_t, value)`: freed memory goes back to the OS after 10 ms
/// (`purge_delay` 10, `purge_decommits` 1; v3's default waits 1000 ms) and is committed only when a
/// page is first used (`arena_eager_commit` 0, `page_commit_on_demand` 1). On the 23-tool bench
/// that cuts the peak footprint by 22% for +0.2% CPU; a 0 ms delay cost 3 to 5% CPU in syscalls.
/// The indices are mimalloc v3's, the C version libmimalloc-sys 0.1.49 builds, which Cargo.toml
/// pins; the crate exports none of them.
#[cfg(not(feature = "system-allocator"))]
pub const MIMALLOC_OPTIONS: [(i32, std::ffi::c_long); 4] = [(15, 10), (5, 1), (4, 0), (40, 1)];

/// Sets [`MIMALLOC_OPTIONS`] before `main`, so before any thread starts, in every binary at once.
#[cfg(not(feature = "system-allocator"))]
extern "C" fn set_mimalloc_options() {
    for (option, value) in MIMALLOC_OPTIONS {
        // SAFETY: plain C setters, called before any other thread exists.
        unsafe { libmimalloc_sys::mi_option_set(option, value) };
    }
}

#[cfg(not(feature = "system-allocator"))]
#[used]
#[cfg_attr(target_os = "macos", link_section = "__DATA,__mod_init_func")]
#[cfg_attr(not(target_os = "macos"), link_section = ".init_array")]
static SET_MIMALLOC_OPTIONS: extern "C" fn() = set_mimalloc_options;

pub mod accumulate_quality_yield_metrics;
pub mod accumulate_variant_calling_metrics;
pub mod adapter;
pub mod add_comments_to_bam;
pub mod add_oa_tag;
pub mod add_or_replace_read_groups;
pub mod alignment_summary;
pub mod annotation;
pub mod args;
pub mod argument_check;
pub mod bait_designer;
pub mod bam_index_stats;
pub mod bam_query;
pub mod bam_stream;
pub mod bam_to_bfq;
pub mod barcode_extractor;
pub mod basecalls_converter;
pub mod bed_to_interval_list;
pub mod bgzf;
pub mod build_bam_index;
pub mod calculate_fingerprint_metrics;
pub mod calculate_read_group_checksum;
pub mod check_duplicate_marking;
pub mod check_fingerprint;
pub mod check_illumina_directory;
pub mod check_terminator_block;
pub mod clean_sam;
pub mod cluster_crosscheck_metrics;
pub mod collect_arrays_variant_calling_metrics;
pub mod collect_duplicate_metrics;
pub mod collect_hs_metrics;
pub mod collect_independent_replicate_metrics;
pub mod collect_multiple_metrics;
pub mod collect_oxo_g_metrics;
pub mod collect_rrbs_metrics;
pub mod collect_sam_error_metrics;
pub mod collect_sequencing_artifact_metrics;
pub mod collect_targeted_pcr_metrics;
pub mod collect_umi_prevalence_metrics;
pub mod collect_variant_calling_metrics;
pub mod collect_wgs_metrics;
pub mod collect_wgs_metrics_with_non_zero_coverage;
pub mod combine_genotyping_array_vcfs;
pub mod command_line;
pub mod compact_interval;
pub mod compare_metrics;
pub mod compare_sams;
pub mod convert_artifact_to_oxog;
pub mod cram_input;
pub mod cram_output;
pub mod create_baf_regress_metrics;
pub mod create_extended_illumina_manifest;
pub mod create_sequence_dictionary;
pub mod create_verify_id_intensity_metrics;
pub mod crosscheck_fingerprints;
pub mod crosscheck_read_group_fingerprints;
pub mod crosscheck_run;
pub mod cycle;
pub mod downsample_sam;
pub mod duplicate_set;
pub mod estimate_library_complexity;
pub mod extract_fingerprint;
pub mod extract_illumina_barcodes;
pub mod extract_run;
pub mod extract_sequences;
pub mod fasta_records;
pub mod fastq_to_sam;
pub mod fifo_buffer;
pub mod filter_sam_reads;
pub mod filter_vcf;
pub mod find_mendelian_violations;
pub mod fingerprint;
pub mod fix_mate_information;
pub mod flow_based;
pub mod gather_bam_files;
pub mod gc;
pub mod genotype_concordance;
pub mod gtc_to_vcf;
pub mod haplotype_map;
pub mod illumina_arrays;
pub mod illumina_dir;
pub mod illumina_files;
pub mod illumina_reader;
pub mod infinium;
pub mod insert_size;
pub mod interval_list_to_bed;
pub mod interval_list_tools;
pub mod java_hash_map;
pub mod java_sort;
pub mod java_writer;
pub mod javascript;
pub mod jumping_library;
pub mod lift_over_haplotype_map;
pub mod lift_over_interval_list;
pub mod liftover_vcf;
pub mod make_vcf_sample_name_map;
// MarkDuplicates' core is a crate of its own, which gatk-rs depends on without the rest of this one.
pub use picard_markduplicates as mark_duplicates;
pub mod mark_illumina_adapters;
pub mod mate_cigar_duplicates;
pub mod mate_cigar_iterator;
pub mod math3;
pub mod merge_ped_into_vcf;
pub mod merge_sam_files;
pub mod merge_vcfs;
pub mod metrics_cli;
pub use picard_markduplicates::murmur3;
pub mod non_n_fasta_size;
pub mod normalize_fasta;
pub mod output;
pub mod overlap;
pub mod position_based_downsample_sam;
pub mod quality_score_distribution;
pub mod quality_yield;
pub mod quality_yield_flow;
pub mod record_validation;
pub mod refflat;
pub mod reorder_sam;
pub mod replace_sam_header;
pub mod revert_original_quals_add_mate_cigar;
pub mod revert_sam;
pub mod rnaseq_metrics;
pub mod sam_format_converter;
pub mod sam_to_fastq;
pub mod sam_to_fastq_full;
pub mod sam_to_fastq_with_tags;
pub mod scatter_intervals_by_ns;
pub mod series_stats;
pub mod set_nm_md_and_uq_tags;
pub mod single_pass_driver;
pub mod single_pass_rejections;
pub mod snvq;
pub mod sort_gff;
pub mod sort_sam;
pub mod sort_vcf;
pub mod split_sam_by_library;
pub mod split_sam_by_number_of_reads;
pub mod stream_output;
pub mod targeted_cli;
pub mod targeted_metrics;
pub mod theoretical_sensitivity;
#[rustfmt::skip]
pub mod tool_options;
pub mod umi_aware;
pub mod umi_duplicates;
pub mod validate_sam_file;
pub mod vcf_io;
pub mod vcf_to_adpc;
pub mod vcf_to_interval_list;
pub mod view_sam;
pub mod wgs_cli;
pub mod wgs_walk;

pub use cycle::{
    BaseDistributionByCycleMetrics, CollectBaseDistributionByCycle, MeanQualityByCycle,
};
pub use insert_size::{InsertSizeMetrics, InsertSizeMetricsCollector, PairOrientation};
pub use quality_yield::{Options, QualityYieldMetrics, QualityYieldMetricsCollector};
