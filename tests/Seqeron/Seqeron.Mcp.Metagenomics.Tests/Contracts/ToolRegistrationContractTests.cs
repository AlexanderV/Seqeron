using Seqeron.Mcp.Metagenomics.Tools;
using Seqeron.Mcp.Tests.Contracts;
using NUnit.Framework;

namespace Seqeron.Mcp.Metagenomics.Tests;

/// <summary>
/// Pins the Seqeron.Mcp.Metagenomics server's public MCP tool surface. Assertions live in
/// <see cref="ToolRegistrationContractTestsBase"/>; this fixture supplies the tool class and the
/// documented tool-name set.
/// </summary>
[TestFixture]
public sealed class ToolRegistrationContractTests : ToolRegistrationContractTestsBase
{
    protected override Type ToolsType => typeof(MetagenomicsTools);

    protected override string[] ExpectedToolNames { get; } =
    {
        "accessory_genes",
        "alpha_diversity",
        "beta_diversity",
        "bin_contigs",
        "binomial_mixture_estimate",
        "build_bracken_distribution",
        "build_kmer_database",
        "chao_pan_genome_size",
        "classify_reads",
        "cut_up_contigs",
        "merge_cutup_clustering",
        "align_gene_sequences",
        "cluster_genes",
        "construct_pangenome",
        "core_gene_clusters",
        "core_genome_alignment",
        "differential_abundance",
        "differential_abundance_aldex2",
        "estimate_bin_quality",
        "estimate_bracken_abundance",
        "find_amr_elements",
        "find_resistance_alleles_in_reads",
        "find_point_mutations_in_reads",
        "run_resfinder",
        "run_resfinder_on_reads",
        "find_resistance_genes_in_reads",
        "find_genome_specific_genes",
        "find_length_biased_pathway_enrichment",
        "find_pathway_enrichment",
        "find_point_mutations",
        "find_resistance_genes",
        "find_resistance_genes_in_contigs",
        "find_significant_taxa",
        "fit_core_new_gene_decay",
        "fit_heaps_law",
        "genome_fluidity",
        "fit_pan_genome_power_law",
        "functional_diversity",
        "gene_presence_absence_matrix",
        "mann_whitney_u",
        "predict_functions",
        "select_phylogenetic_markers",
        "taxonomic_profile",
        "tetranucleotide_correlation",
        "tetranucleotide_zscores",
    };
}
