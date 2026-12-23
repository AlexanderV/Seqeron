using Seqeron.Mcp.MolTools.Tools;
using Seqeron.Mcp.Tests.Contracts;
using NUnit.Framework;

namespace Seqeron.Mcp.MolTools.Tests;

/// <summary>
/// Pins the Seqeron.Mcp.MolTools server's public MCP tool surface. Assertions live in
/// <see cref="ToolRegistrationContractTestsBase"/>; this fixture supplies the tool class and the
/// documented tool-name set.
/// </summary>
[TestFixture]
public sealed class ToolRegistrationContractTests : ToolRegistrationContractTestsBase
{
    protected override Type ToolsType => typeof(MolToolsTools);

    protected override string[] ExpectedToolNames { get; } =
    {
        "blunt_cutters",
        "build_codon_table",
        "cai_from_organism_table",
        "calculate_on_target_doench2014",
        "calculate_on_target_rule_set2",
        "codon_adaptation_index",
        "codon_minmax_profile",
        "codon_usage_statistics",
        "compare_codon_usage",
        "compatible_enzymes",
        "count_codons",
        "crispr_cfd_specificity_score",
        "crispr_mit_specificity_score",
        "crispr_specificity_score",
        "crispr_system_info",
        "design_guide_rnas",
        "digest_summary",
        "effective_number_of_codons",
        "enzymes_by_cut_length",
        "enzymes_compatible",
        "evaluate_guide_rna",
        "find_all_restriction_sites",
        "find_conserved_rare_codon_clusters",
        "find_off_targets",
        "find_pam_sites",
        "find_pattern_occurrences",
        "find_rare_codon_clusters",
        "find_rare_codons",
        "find_restriction_sites",
        "find_sites_custom_enzyme",
        "get_enzyme",
        "hairpin_potential",
        "longest_dinucleotide_repeat",
        "longest_homopolymer",
        "oligo_concentration_from_absorbance",
        "mrna_aup_init",
        "mrna_cap_start_check",
        "mrna_cleavage_rate",
        "mrna_degscore",
        "mrna_ivt_assess_linearization",
        "mrna_ivt_find_promoters",
        "mrna_ivt_linearization_sites",
        "mrna_ivt_template_check",
        "mrna_ivt_termination_signals",
        "mrna_ivt_three_prime_stem",
        "mrna_construct_assemble",
        "mrna_construct_gc_report",
        "mrna_construct_junction_screen",
        "mrna_construct_verify_round_trip",
        "mrna_codon_count_codings",
        "mrna_codon_design",
        "mrna_codon_mfe",
        "mrna_codon_score",
        "mrna_immunostim_profile",
        "mrna_linker_build",
        "mrna_linker_catalogue",
        "mrna_linker_join",
        "mrna_linker_junction_kmers",
        "mrna_modified_duplex_free_energy",
        "mrna_modified_free_energy",
        "mrna_modified_substitute",
        "mrna_polya_analyze",
        "mrna_polya_build",
        "mrna_signal_insert",
        "mrna_stability_assess",
        "mrna_unpaired_profile",
        "mrna_utr_analyze_five_prime",
        "mrna_utr_design_mirna_sites",
        "mrna_utr_library",
        "mrna_utr_screen_mirna_sites",
        "oligo_extinction_coefficient",
        "optimize_codons",
        "partial_digest",
        "primer_melting_temperature",
        "primer_melting_temperature_salt",
        "reduce_secondary_structure",
        "remove_restriction_sites",
        "restriction_digest",
        "restriction_digest_custom_enzyme",
        "restriction_map",
        "rscu",
        "sticky_cutters",
        "three_prime_stability",
    };
}
