using Seqeron.Mcp.Population.Tools;
using Seqeron.Mcp.Tests.Contracts;
using NUnit.Framework;

namespace Seqeron.Mcp.Population.Tests;

/// <summary>
/// Pins the Seqeron.Mcp.Population server's public MCP tool surface. Assertions live in
/// <see cref="ToolRegistrationContractTestsBase"/>; this fixture supplies the tool class and the
/// documented tool-name set.
/// </summary>
[TestFixture]
public sealed class ToolRegistrationContractTests : ToolRegistrationContractTestsBase
{
    protected override Type ToolsType => typeof(PopulationTools);

    protected override string[] ExpectedToolNames { get; } =
    {
        "allele_frequencies",
        "diversity_statistics",
        "ehh",
        "ehh_decay",
        "estimate_ancestry",
        "estimate_ancestry_unsupervised",
        "f_statistics",
        "filter_variants_by_maf",
        "fst",
        "haplotype_blocks",
        "hardy_weinberg_multiallelic_test",
        "hardy_weinberg_test",
        "hardy_weinberg_x_test",
        "ihh12_from_haplotypes",
        "ihs_from_haplotypes",
        "ihs_unphased",
        "inbreeding_from_roh",
        "integrated_haplotype_score",
        "linkage_disequilibrium",
        "minor_allele_frequency",
        "multiallelic_allele_frequencies",
        "multiallelic_minor_allele_frequency",
        "nei_gst",
        "nsl_from_haplotypes",
        "nucleotide_diversity",
        "observed_heterozygosity",
        "pairwise_fst",
        "rehh_cross_population",
        "rehh_scan",
        "runs_of_homozygosity",
        "scan_ihs_windows",
        "scan_selection_signals",
        "standardize_ihs",
        "tajimas_d",
        "wattersons_theta",
        "weir_cockerham_fst",
        "xpehh_scan",
    };
}
