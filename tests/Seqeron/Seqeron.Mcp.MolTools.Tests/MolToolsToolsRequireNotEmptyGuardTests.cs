using NUnit.Framework;
using Seqeron.Genomics.MolTools;
using Seqeron.Mcp.MolTools.Models;
using Seqeron.Mcp.MolTools.Tools;

namespace Seqeron.Mcp.MolTools.Tests;

/// <summary>
/// Characterisation of every null-or-empty text guard of the PrimerDesigner, ProbeDesigner, CodonUsageAnalyzer and
/// CodonOptimizer MCP wrappers (B02 R13). The guards were written out inline at each call; R13 makes them call the
/// shared <c>RequireNotEmpty</c> helper that B08 introduced, so these tests lock the observable contract the switch
/// must not change: the exception is an <see cref="System.ArgumentException"/> (never an
/// <see cref="System.ArgumentNullException"/>), its message begins with the wrapper's own label text and its
/// <c>ParamName</c> is the MCP parameter name. One case per guard site, exercised with both <c>""</c> and
/// <c>null</c> because the guard is <c>string.IsNullOrEmpty</c>.
/// </summary>
[TestFixture]
public class MolToolsToolsRequireNotEmptyGuardTests
{
    private static CodonUsageTableInput EColi() => new(Preset: "EColiK12");

    private static Dictionary<string, double> PheRscu() => new() { ["TTT"] = 1.0, ["TTC"] = 0.5 };

    /// <summary>
    /// One entry per inline <c>string.IsNullOrEmpty</c> guard in the four regions: the wrapper call taking the
    /// offending text, the message prefix it throws today and the <c>ParamName</c> it carries today.
    /// </summary>
    private static IEnumerable<TestCaseData> GuardSites()
    {
        // ---- PrimerDesigner (11 sites) ----
        yield return new TestCaseData(
            (System.Action<string?>)(v => MolToolsTools.design_primers(v!, 100, 150)),
            "Template cannot be null or empty.", "template").SetName("design_primers/template");
        yield return new TestCaseData(
            (System.Action<string?>)(v => MolToolsTools.evaluate_primer(v!, 0, true)),
            "Sequence cannot be null or empty.", "sequence").SetName("evaluate_primer/sequence");
        yield return new TestCaseData(
            (System.Action<string?>)(v => MolToolsTools.primer_melting_temperature(v!)),
            "Primer cannot be null or empty.", "primer").SetName("primer_melting_temperature/primer");
        yield return new TestCaseData(
            (System.Action<string?>)(v => MolToolsTools.primer_melting_temperature_salt(v!)),
            "Primer cannot be null or empty.", "primer").SetName("primer_melting_temperature_salt/primer");
        yield return new TestCaseData(
            (System.Action<string?>)(v => MolToolsTools.longest_homopolymer(v!)),
            "Sequence cannot be null or empty.", "sequence").SetName("longest_homopolymer/sequence");
        yield return new TestCaseData(
            (System.Action<string?>)(v => MolToolsTools.longest_dinucleotide_repeat(v!)),
            "Sequence cannot be null or empty.", "sequence").SetName("longest_dinucleotide_repeat/sequence");
        yield return new TestCaseData(
            (System.Action<string?>)(v => MolToolsTools.hairpin_potential(v!)),
            "Sequence cannot be null or empty.", "sequence").SetName("hairpin_potential/sequence");
        yield return new TestCaseData(
            (System.Action<string?>)(v => MolToolsTools.primer_dimer(v!, "AAAA")),
            "First primer cannot be null or empty.", "primer1").SetName("primer_dimer/primer1");
        yield return new TestCaseData(
            (System.Action<string?>)(v => MolToolsTools.primer_dimer("AAAA", v!)),
            "Second primer cannot be null or empty.", "primer2").SetName("primer_dimer/primer2");
        yield return new TestCaseData(
            (System.Action<string?>)(v => MolToolsTools.three_prime_stability(v!)),
            "Sequence cannot be null or empty.", "sequence").SetName("three_prime_stability/sequence");
        yield return new TestCaseData(
            (System.Action<string?>)(v => MolToolsTools.generate_primer_candidates(v!, 0, 60)),
            "Template cannot be null or empty.", "template").SetName("generate_primer_candidates/template");

        // ---- CodonUsageAnalyzer (5 sites) ----
        yield return new TestCaseData(
            (System.Action<string?>)(v => MolToolsTools.count_codons(v!)),
            "Sequence cannot be null or empty.", "sequence").SetName("count_codons/sequence");
        yield return new TestCaseData(
            (System.Action<string?>)(v => MolToolsTools.rscu(v!)),
            "Sequence cannot be null or empty.", "sequence").SetName("rscu/sequence");
        yield return new TestCaseData(
            (System.Action<string?>)(v => MolToolsTools.codon_adaptation_index(v!, PheRscu())),
            "Sequence cannot be null or empty.", "sequence").SetName("codon_adaptation_index/sequence");
        yield return new TestCaseData(
            (System.Action<string?>)(v => MolToolsTools.effective_number_of_codons(v!)),
            "Sequence cannot be null or empty.", "sequence").SetName("effective_number_of_codons/sequence");
        yield return new TestCaseData(
            (System.Action<string?>)(v => MolToolsTools.codon_usage_statistics(v!)),
            "Sequence cannot be null or empty.", "sequence").SetName("codon_usage_statistics/sequence");

        // ---- CodonOptimizer (8 sites) ----
        yield return new TestCaseData(
            (System.Action<string?>)(v => MolToolsTools.optimize_codons(v!, EColi())),
            "Coding sequence cannot be null or empty.", "coding_sequence").SetName("optimize_codons/coding_sequence");
        yield return new TestCaseData(
            (System.Action<string?>)(v => MolToolsTools.cai_from_organism_table(v!, EColi())),
            "Coding sequence cannot be null or empty.", "coding_sequence").SetName("cai_from_organism_table/coding_sequence");
        yield return new TestCaseData(
            (System.Action<string?>)(v => MolToolsTools.remove_restriction_sites(v!, new[] { "GAATTC" }, EColi())),
            "Coding sequence cannot be null or empty.", "coding_sequence").SetName("remove_restriction_sites/coding_sequence");
        yield return new TestCaseData(
            (System.Action<string?>)(v => MolToolsTools.reduce_secondary_structure(v!, EColi())),
            "Coding sequence cannot be null or empty.", "coding_sequence").SetName("reduce_secondary_structure/coding_sequence");
        yield return new TestCaseData(
            (System.Action<string?>)(v => MolToolsTools.find_rare_codons(v!, EColi())),
            "Coding sequence cannot be null or empty.", "coding_sequence").SetName("find_rare_codons/coding_sequence");
        yield return new TestCaseData(
            (System.Action<string?>)(v => MolToolsTools.codon_minmax_profile(v!, EColi())),
            "Coding sequence cannot be null or empty.", "coding_sequence").SetName("codon_minmax_profile/coding_sequence");
        yield return new TestCaseData(
            (System.Action<string?>)(v => MolToolsTools.find_rare_codon_clusters(v!, EColi())),
            "Coding sequence cannot be null or empty.", "coding_sequence").SetName("find_rare_codon_clusters/coding_sequence");
        yield return new TestCaseData(
            (System.Action<string?>)(v => MolToolsTools.build_codon_table(v!, "MyOrg")),
            "Reference sequence cannot be null or empty.", "reference_sequence").SetName("build_codon_table/reference_sequence");

        // ---- ProbeDesigner (7 sites) ----
        yield return new TestCaseData(
            (System.Action<string?>)(v => MolToolsTools.design_probes(v!)),
            "Target sequence cannot be null or empty.", "target_sequence").SetName("design_probes/target_sequence");
        yield return new TestCaseData(
            (System.Action<string?>)(v => MolToolsTools.design_tiling_probes(v!, 50, 10)),
            "Target sequence cannot be null or empty.", "target_sequence").SetName("design_tiling_probes/target_sequence");
        yield return new TestCaseData(
            (System.Action<string?>)(v => MolToolsTools.design_antisense_probes(v!)),
            "mRNA sequence cannot be null or empty.", "mrna_sequence").SetName("design_antisense_probes/mrna_sequence");
        yield return new TestCaseData(
            (System.Action<string?>)(v => MolToolsTools.design_molecular_beacon(v!, 20, 5)),
            "Target sequence cannot be null or empty.", "target_sequence").SetName("design_molecular_beacon/target_sequence");
        yield return new TestCaseData(
            (System.Action<string?>)(v => MolToolsTools.design_probes_primer3(v!)),
            "Template sequence cannot be null or empty.", "template").SetName("design_probes_primer3/template");
        yield return new TestCaseData(
            (System.Action<string?>)(v => MolToolsTools.analyze_oligo(v!)),
            "Sequence cannot be null or empty.", "sequence").SetName("analyze_oligo/sequence");
        yield return new TestCaseData(
            (System.Action<string?>)(v => MolToolsTools.oligo_extinction_coefficient(v!)),
            "Sequence cannot be null or empty.", "sequence").SetName("oligo_extinction_coefficient/sequence");
    }

    [TestCaseSource(nameof(GuardSites))]
    public void Wrapper_RejectsAnEmptyText_WithItsOwnMessageAndParamName(
        System.Action<string?> call, string expectedMessagePrefix, string expectedParamName)
    {
        var ex = Assert.Throws<System.ArgumentException>(() => call(string.Empty));

        Assert.Multiple(() =>
        {
            Assert.That(ex!.Message, Does.StartWith(expectedMessagePrefix));
            Assert.That(ex.ParamName, Is.EqualTo(expectedParamName));
        });
    }

    [TestCaseSource(nameof(GuardSites))]
    public void Wrapper_RejectsANullText_WithItsOwnMessageAndParamName(
        System.Action<string?> call, string expectedMessagePrefix, string expectedParamName)
    {
        var ex = Assert.Throws<System.ArgumentException>(() => call(null));

        Assert.Multiple(() =>
        {
            Assert.That(ex!.Message, Does.StartWith(expectedMessagePrefix));
            Assert.That(ex.ParamName, Is.EqualTo(expectedParamName));
        });
    }
}
