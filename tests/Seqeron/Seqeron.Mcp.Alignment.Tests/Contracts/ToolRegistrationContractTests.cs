using Seqeron.Mcp.Alignment.Tools;
using Seqeron.Mcp.Tests.Contracts;
using NUnit.Framework;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// Pins the Seqeron.Mcp.Alignment server's public MCP tool surface. Assertions live in
/// <see cref="ToolRegistrationContractTestsBase"/>; this fixture supplies the tool class and the
/// documented tool-name set.
/// </summary>
[TestFixture]
public sealed class ToolRegistrationContractTests : ToolRegistrationContractTestsBase
{
    protected override Type ToolsType => typeof(AlignmentTools);

    protected override string[] ExpectedToolNames { get; } =
    {
        "alignment_statistics",
        "assemble_de_bruijn",
        "assemble_de_bruijn_multik",
        "assemble_de_bruijn_spades",
        "fit_spades_coverage_model",
        "correct_reads_bayes_hammer",
        "estimate_spades_pair_info",
        "estimate_spades_distances",
        "estimate_spades_paths",
        "assemble_olc",
        "assemble_string_graph",
        "assembly_stats",
        "build_scaffold_links",
        "build_scaffold_links_from_pairs",
        "bundle_mate_edges",
        "calculate_coverage",
        "compute_consensus",
        "damerau_levenshtein_distance",
        "damerau_alignment",
        "edit_alignment",
        "error_correct_reads",
        "count_qmers",
        "error_correct_reads_quake",
        "estimate_quake_cutoff",
        "estimate_gap_size",
        "abyss_distance_est",
        "abyss_contiguity_stats",
        "abyss_fixmate",
        "abyss_path_overlap",
        "sspace_scaffold",
        "estimate_insert_size",
        "find_all_overlaps",
        "find_all_overlaps_gapped",
        "find_best_match",
        "find_edit_end_positions",
        "find_adapter_match",
        "find_overlap",
        "find_overlap_gapped",
        "find_with_edits",
        "find_with_mismatches",
        "format_alignment",
        "frequent_kmers_with_mismatches",
        "frequent_kmers_with_mismatches_and_revcomp",
        "blast_evalue",
        "blast_karlin_p_to_e",
        "protein_local_align",
        "global_align",
        "local_align",
        "merge_contigs",
        "merge_sequences",
        "multiple_align",
        "quality_trim_reads",
        "resolve_repeats_with_long_reads",
        "resolve_repeats_with_read_pairs",
        "scaffold_contigs",
        "semi_global_align",
        "sequence_identity",
        "bowtie_mapq2",
        "build_de_bruijn_graph",
        "estimate_kmer_cutoff",
        "find_maximal_non_branching_paths",
        "kmer_multiplicity_histogram",
        "mate_edge_length",
        "nextseq_trim_index",
        "poly_a_trim_index",
        "trim_adapters",
        "trim_read_pairs",
        "quality_trim_index",
        "transitive_reduce_links",
        "align_read",
        "align_read_pair",
        "align_read_multi",
        "bowtie_min_score",
        "clean_string_graph",
        "gap_observation_std_dev",
        "place_read_pairs",
        "transitive_reduce_string_graph",
        "find_overlaps_fm_index",
        "string_graph_stats",
        "assemble_idba_ud",
        "process_sga_string_graph",
        "process_sga_asqg",
        "assemble_sga_asqg",
        "sga_filter_reads",
    };
}
