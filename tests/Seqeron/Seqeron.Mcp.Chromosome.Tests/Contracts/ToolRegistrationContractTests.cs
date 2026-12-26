using Seqeron.Mcp.Chromosome.Tools;
using Seqeron.Mcp.Tests.Contracts;
using NUnit.Framework;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// Pins the Seqeron.Mcp.Chromosome server's public MCP tool surface. Assertions live in
/// <see cref="ToolRegistrationContractTestsBase"/>; this fixture supplies the tool class and the
/// documented tool-name set.
/// </summary>
[TestFixture]
public sealed class ToolRegistrationContractTests : ToolRegistrationContractTestsBase
{
    protected override Type ToolsType => typeof(ChromosomeTools);

    protected override string[] ExpectedToolNames { get; } =
    {
        "analyze_centromere",
        "analyze_karyotype",
        "analyze_scaffolds",
        "analyze_telomeres",
        "arm_ratio",
        "assembly_statistics",
        "assess_completeness",
        "assess_profile_completeness",
        "assess_protein_completeness",
        "assess_spliced_protein_completeness",
        "au_n",
        "classify_chromosome_by_arm_ratio",
        "compare_assemblies",
        "detect_aneuploidy",
        "detect_ploidy",
        "detect_rearrangements",
        "estimate_cell_divisions_from_telomere_length",
        "estimate_completeness_from_kmers",
        "estimate_telomere_length_from_ts_ratio",
        "extract_contigs",
        "filter_by_length",
        "analyze_reference_alignments",
        "find_gaps",
        "find_reference_alignments",
        "parse_busco_score_cutoffs",
        "parse_busco_length_cutoffs",
        "agp_component_type_of",
        "find_heterochromatin_regions",
        "find_marker_hits",
        "find_protein_marker_hits",
        "find_repetitive_regions",
        "find_spliced_protein_hits",
        "map_miniprot_protein",
        "find_suspicious_regions",
        "find_syntenic_blocks_assemblies", "evaluate_assembly_reference", "evaluate_assembly_metaquast",
        "nucmer_align_assemblies", "delta_filter_alignments",
        "dnadiff_assemblies", "compare_assemblies_minhash", "show_snps_assemblies",
        "find_synteny_blocks",
        "find_tandem_repeats",
        "fit_genomescope_model",
        "gap_distribution",
        "identify_arm_level_aneuploidy",
        "identify_whole_chromosome_aneuploidy",
        "length_distribution",
        "local_quality",
        "nx_curve",
        "nx_statistics",
        "predict_g_bands",
        "repeat_content",
        "sort_by_length",
        "window_masker_thresholds",
        "windowmasker_counts",
        "convert_windowmasker_counts",
        "align_protein_to_window",
        "classify_profile_domain_rows",
        "promer_align_assemblies",
        "promer_clusters_assemblies",
        "promer_anchors_assemblies",
        "promer_prepro",
        "assess_busco_genome_completeness", "assess_busco_proteins_completeness",
        "show_coords",
        "show_aligns",
        "show_tiling",
        "find_orf_segments",
        "format_delta",
        "format_agp",
        "genomescope_mixture_coefficients",
        "estimate_ploidy_from_segmented_depth",
        "calculate_bin_gc_content",
        "find_interstitial_telomeric_repeats",
        "find_centromere_candidates",
        "detect_alpha_satellite",
        "find_cenp_b_boxes",
        "decompose_alpha_satellite",
        "detect_higher_order_repeat",
        "annotate_higher_order_repeats",
        "find_higher_order_repeat_copies",
        "assign_suprachromosomal_family",
        "find_collinear_blocks",
        "find_collinear_blocks_within_genome",
        "align_collinear_blocks",
        "find_tandem_pairs",
    };
}
