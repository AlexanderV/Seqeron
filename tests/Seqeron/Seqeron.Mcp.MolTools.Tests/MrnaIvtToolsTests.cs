using NUnit.Framework;
using Seqeron.Mcp.MolTools.Tools;

namespace Seqeron.Mcp.MolTools.Tests;

// MRNA-IVT-001 MCP wrappers (research-grade, alpha, not for clinical or diagnostic use).
[TestFixture]
public class MrnaIvtToolsTests
{
    private const string Core = "TAATACGACTCACTATAG";
    // Tphi window of RefSeq NC_001604.1 (oracle row tphi_refseq): stem-loop + six U + terminal G, ViennaRNA MFE -22.8.
    private const string Tphi = "AACTAGCATAACCCCTTGGGGCCTCTAAACGGGTCTTGAGGGGTTTTTTG";
    // Template T1 construction (oracle): promoter + body + poly(A) + one spacer + reverse-oriented BspQI site.
    private static string Plasmid => Core + "GAGAAAAACGACCGTAACTAGTCCATGGATGCATCAGCTTGATCAACGTT" + new string('A', 40) + "T" + "GAAGAGC" + "TTCGAACCGG";

    [Test]
    public void MrnaIvtFindPromoters_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => MolToolsTools.mrna_ivt_find_promoters(Core));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_ivt_find_promoters(""));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_ivt_find_promoters(null!));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_ivt_find_promoters("UAAUACGACUCACUAUAG"));
        Assert.Throws<ArgumentOutOfRangeException>(() => MolToolsTools.mrna_ivt_find_promoters(Core, -1));
    }

    [Test]
    public void MrnaIvtFindPromoters_Binding_ForwardAndReverseStrand()
    {
        var fwd = MolToolsTools.mrna_ivt_find_promoters(Core + "GGGAGA").Promoters.Single();
        Assert.That((fwd.Start, fwd.TranscriptionStart, fwd.IsForwardStrand, fwd.Mismatches), Is.EqualTo((0, 17, true, 0)));
        // reverse complement of the core: hit on the reverse strand, +1 at the forward index of the first base.
        string rc = "TCTCCC" + "CTATAGTGAGTCGTATTA";
        var rev = MolToolsTools.mrna_ivt_find_promoters(rc).Promoters.Single();
        Assert.That((rev.Start, rev.IsForwardStrand), Is.EqualTo((6, false)));
    }

    // AG-initiated template (TriLink CleanCap AG: TAATACGACTCACTATA, +1 = A, +2 = G): found with the plus_one_purine option, with 0 mismatches.
    [Test]
    public void MrnaIvtFindPromoters_PlusOnePurine_FindsAgInitiatedTemplate()
    {
        const string ag = "TAATACGACTCACTATAAGGCCACC";

        Assert.That(MolToolsTools.mrna_ivt_find_promoters(ag).Promoters, Is.Empty, "default: 18-nt core with +1 = G (backward compatible)");
        var hit = MolToolsTools.mrna_ivt_find_promoters(ag, 0, plus_one_purine: true).Promoters.Single();
        Assert.That((hit.Start, hit.TranscriptionStart, hit.IsForwardStrand, hit.Mismatches, hit.PlusOneBase), Is.EqualTo((0, 17, true, 0, "A")));
    }

    [Test]
    public void MrnaIvtTemplateCheck_AgInitiatedTemplate_ReportsPromoter()
    {
        string plasmid = "TAATACGACTCACTATAAG" + "GAGAAAAACGACCGTAACTAGTCCATGGATGCATCAGCTTGATCAACGTT" + new string('A', 40) + "T" + "GAAGAGC" + "TTCGAACCGG";

        var r = MolToolsTools.mrna_ivt_template_check(plasmid, 19 + 50 + 40);

        Assert.That(r.Promoters.Single().PlusOneBase, Is.EqualTo("A"));
        Assert.That(r.Warnings, Has.None.Contains("No T7 promoter"));
    }

    [Test]
    public void MrnaIvtTerminationSignals_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => MolToolsTools.mrna_ivt_termination_signals("GCATGCATGC"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_ivt_termination_signals(""));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_ivt_termination_signals("GGGUUUUUUG"));
    }

    [Test]
    public void MrnaIvtTerminationSignals_Binding_MatchesOracleRows()
    {
        var tphi = MolToolsTools.mrna_ivt_termination_signals(Tphi).Signals.Single();
        Assert.That(tphi.Kind, Is.EqualTo("StemLoopUTract"));
        Assert.That(tphi.StemFreeEnergy!.Value, Is.EqualTo(-22.8).Within(3.0), "ViennaRNA 2.8.0 MFE of the Tphi window");

        var u8 = MolToolsTools.mrna_ivt_termination_signals("TTTTTTTT").Signals.Single();
        Assert.That((u8.Kind, u8.Start, u8.End), Is.EqualTo(("UracilRun", 0, 8)));

        Assert.That(MolToolsTools.mrna_ivt_termination_signals(new string('A', 40)).Signals, Is.Empty, "Macdonald 1993: A-run is not a signal");
    }

    [Test]
    public void MrnaIvtLinearization_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => MolToolsTools.mrna_ivt_assess_linearization(Plasmid, 10, "BspQI"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_ivt_assess_linearization("", 10, "BspQI"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_ivt_assess_linearization(Plasmid, 10, ""));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_ivt_assess_linearization(Plasmid, 10, "NotAnEnzymeXYZ"));
        Assert.Throws<ArgumentOutOfRangeException>(() => MolToolsTools.mrna_ivt_assess_linearization(Plasmid, -1, "BspQI"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_ivt_linearization_sites("", 10));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_ivt_linearization_sites(Plasmid, 10, true, new[] { "NotAnEnzymeXYZ" }));
    }

    [Test]
    public void MrnaIvtLinearization_Binding_DelegatesToGenomicsMethod()
    {
        int polyAEnd = Plasmid.IndexOf("TGAAGAGC", StringComparison.Ordinal);
        var tool = MolToolsTools.mrna_ivt_assess_linearization(Plasmid, polyAEnd, "bspqi");
        var direct = Seqeron.Genomics.MolTools.MrnaIvtTemplate.AssessLinearization(Plasmid, polyAEnd, "BspQI");
        Assert.That((tool.Enzyme, tool.Status, tool.SiteCount, tool.RunOffEnd, tool.ExtraBases, tool.IsTypeIIS),
            Is.EqualTo((direct.Enzyme, direct.Status.ToString(), direct.SiteCount, direct.RunOffEnd, direct.ExtraBases, direct.IsTypeIIS)));

        var panel = MolToolsTools.mrna_ivt_linearization_sites(Plasmid, polyAEnd, true, new[] { "BspQI", "SapI", "EcoRI" });
        Assert.That(panel.Candidates.Select(c => c.Enzyme), Does.Contain("BspQI"));
        Assert.That(panel.Candidates.All(c => c.Status == "Eligible"), Is.True);
    }

    [Test]
    public void MrnaIvtThreePrimeStem_Binding_MatchesHandComputation()
    {
        // GCC ... GGC closes a 3-bp stem around a 4-nt loop (Gholamalipour 2018: 2-3 bp stems suffice).
        Assert.That(MolToolsTools.mrna_ivt_three_prime_stem(new string('A', 20) + "GCCTTTTGGC").StemPairs, Is.GreaterThanOrEqualTo(3));
        Assert.That(MolToolsTools.mrna_ivt_three_prime_stem(new string('A', 60)).StemPairs, Is.EqualTo(0));
        Assert.Throws<ArgumentOutOfRangeException>(() => MolToolsTools.mrna_ivt_three_prime_stem("GCCTTTTGGC", 0));
    }

    [Test]
    public void MrnaIvtTemplateCheck_Schema_AndBinding()
    {
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_ivt_template_check("", 10));
        var r = MolToolsTools.mrna_ivt_template_check(new string('A', 100) + "GCTCTTC" + new string('C', 40), 100);
        Assert.That(r.Promoters, Is.Empty);
        Assert.That(r.Warnings, Is.Not.Empty, "no T7 promoter must be reported");
    }
}
