using NUnit.Framework;
using Seqeron.Genomics.MolTools;
using Seqeron.Mcp.MolTools.Models;
using Seqeron.Mcp.MolTools.Tools;

namespace Seqeron.Mcp.MolTools.Tests;

// MRNA-STABILITY-001 MCP wrappers (research-grade, alpha, not for clinical or diagnostic use).
// Expected values: eternagame/DegScore README worked example (GGGUUUCCC, (((...))) -> 0.17 ... 0.643, 3.883, 11.4308 h; masked 2.038),
// Wayment-Steele 2021 Table 1 (cold chain k = 5.1e-7 min^-1 for N = 4000, AUP 0.4) and eq. 4-7, and the unit's own API (delegation).
[TestFixture]
public class MrnaStabilityToolsTests
{
    private const string Worked = "GGGUUUCCC";
    private const string WorkedDb = "(((...)))";
    private const string Cds = "AUGGCCAAAGGCUUCGAAGACCUGGGCAAGUACCUGAAGCAGGUGCACGAGAAAUGA";
    private static readonly CodonUsageTableInput Human = new(Preset: "Human");

    [Test]
    public void MrnaDegscore_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => MolToolsTools.mrna_degscore(Worked, WorkedDb));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_degscore(""));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_degscore(null!));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_degscore("GGGUUUCCN", WorkedDb));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_degscore(Worked, "(((...)"));
        Assert.Throws<ArgumentOutOfRangeException>(() => MolToolsTools.mrna_degscore(Worked, WorkedDb, false, 0, 10));
    }

    [Test]
    public void MrnaDegscore_Binding_MatchesTheReferenceWorkedExample()
    {
        var r = MolToolsTools.mrna_degscore(Worked, WorkedDb);

        Assert.That(r.LoopTypes, Is.EqualTo("SSSHHHSSS"));
        Assert.That(r.PerPosition, Is.EqualTo(new[] { 0.17, 0.217, 0.511, 0.641, 0.714, 0.49, 0.347, 0.15, 0.643 }).Within(1e-5));
        Assert.That(r.Score, Is.EqualTo(3.883).Within(1e-9));
        Assert.That(r.EstimatedHalfLifeHours, Is.EqualTo(11.430771365678682).Within(1e-9));
        Assert.That(MolToolsTools.mrna_degscore(Worked, WorkedDb, true).Score, Is.EqualTo(2.038).Within(1e-9), "mask_U: README");
        Assert.That(MolToolsTools.mrna_degscore("gggtttccc", WorkedDb).Score, Is.EqualTo(3.883).Within(1e-9), "case and T/U invariance");
        Assert.That(MolToolsTools.mrna_degscore(Worked, WorkedDb, false, 0, 1).Score, Is.EqualTo(0.17).Within(1e-9), "range [0,1)");
    }

    [Test]
    public void MrnaDegscore_Binding_DelegatesTheMfeStructureWhenOmitted()
    {
        var viaTool = MolToolsTools.mrna_degscore(Cds);
        var direct = MrnaStability.CalculateDegScore(Cds);

        Assert.That(viaTool.Structure, Is.EqualTo(direct.Structure));
        Assert.That(viaTool.Score, Is.EqualTo(direct.Score));
    }

    [Test]
    public void MrnaUnpairedProfile_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => MolToolsTools.mrna_unpaired_profile("GGGAAACCC"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_unpaired_profile(""));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_unpaired_profile(null!));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_unpaired_profile("GGGAAACCX"));
    }

    [Test]
    public void MrnaUnpairedProfile_Binding_OpenChainAndIdentities()
    {
        var open = MolToolsTools.mrna_unpaired_profile("AAAAAAAAAA");
        Assert.That(open.Aup, Is.EqualTo(1.0).Within(1e-12), "no pair possible: AUP = 1 (eq. 6)");
        Assert.That(open.Sup, Is.EqualTo(10.0).Within(1e-9), "SUP = N (eq. 4)");

        var hairpin = MolToolsTools.mrna_unpaired_profile("GGGAAACCC");
        Assert.That(hairpin.PUnpaired.Count, Is.EqualTo(9));
        Assert.That(hairpin.Sup, Is.EqualTo(hairpin.PUnpaired.Sum()).Within(1e-9));
        Assert.That(hairpin.Aup, Is.EqualTo(hairpin.Sup / 9).Within(1e-12));
        Assert.That(hairpin.Aup, Is.InRange(0.0, 1.0));
    }

    [Test]
    public void MrnaAupInit_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => MolToolsTools.mrna_aup_init(Cds, 0));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_aup_init("", 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => MolToolsTools.mrna_aup_init(Cds, Cds.Length - 13));
        Assert.Throws<ArgumentOutOfRangeException>(() => MolToolsTools.mrna_aup_init(Cds, -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => MolToolsTools.mrna_aup_init(Cds, 0, 0));
    }

    [Test]
    public void MrnaAupInit_Binding_OpenChainIsOneAndDelegates()
    {
        Assert.That(MolToolsTools.mrna_aup_init(new string('A', 48), 20).AupInit, Is.EqualTo(1.0).Within(1e-12), "no pair possible");

        var r = MolToolsTools.mrna_aup_init(Cds, 5, 10);
        Assert.That(r.AupInit, Is.EqualTo(MrnaStability.CalculateAupInit(Cds, 5, 10)));
        Assert.That(r.CdsStart, Is.EqualTo(5));
        Assert.That(r.Window, Is.EqualTo(10));
    }

    [Test]
    public void MrnaCleavageRate_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => MolToolsTools.mrna_cleavage_rate(4000, 0.4, condition: "cold chain"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_cleavage_rate(4000, 0.4), "neither k nor condition");
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_cleavage_rate(4000, 0.4, 1e-10, "cold chain"), "both k and condition");
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_cleavage_rate(4000, 0.4, condition: "bogus"));
        Assert.Throws<ArgumentOutOfRangeException>(() => MolToolsTools.mrna_cleavage_rate(-1, 0.4, 1e-10));
        Assert.Throws<ArgumentOutOfRangeException>(() => MolToolsTools.mrna_cleavage_rate(10, 1.5, 1e-10));
        Assert.Throws<ArgumentOutOfRangeException>(() => MolToolsTools.mrna_cleavage_rate(10, 0.4, -1e-10));
    }

    [Test]
    public void MrnaCleavageRate_Binding_ReproducesTableOne()
    {
        var cold = MolToolsTools.mrna_cleavage_rate(4000, 0.4, condition: "cold chain");
        Assert.That(cold.KCleavagePerMinute, Is.EqualTo(5.1e-7).Within(1e-18), "Table 1 row 1: 5.1e-7 min^-1");
        Assert.That(cold.HalfLifeDays!.Value, Is.EqualTo(941).Within(0.004 * 941), "printed 941 days (rounded k)");
        Assert.That(cold.Condition, Is.EqualTo("cold chain"));
        Assert.That(cold.PublishedConditions.Count, Is.EqualTo(6));

        var sam = MolToolsTools.mrna_cleavage_rate(12000, 0.4, condition: "SAM");
        Assert.That(sam.KCleavagePerMinute, Is.EqualTo(15.3e-7).Within(1e-18), "eq. 7 length scaling: 3 x the cold-chain rate");

        var free = MolToolsTools.mrna_cleavage_rate(1000, 0.25, 3.1875e-10);
        Assert.That(free.KCleavagePerMinute, Is.EqualTo(3.1875e-10 * 1000 * 0.25).Within(1e-20));
        Assert.That(MolToolsTools.mrna_cleavage_rate(1000, 0.0, 3.1875e-10).HalfLifeMinutes, Is.Null, "rate 0: no finite half-life");
    }

    [Test]
    public void MrnaStabilityAssess_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => MolToolsTools.mrna_stability_assess(Cds, Human));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_stability_assess("", Human));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_stability_assess(null!, Human));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_stability_assess(Cds, new CodonUsageTableInput(Preset: "Martian")));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_stability_assess("AUGXCC", Human));
    }

    [Test]
    public void MrnaStabilityAssess_Binding_DelegatesToTheUnit()
    {
        const string utr5 = "GGGACAUUUGCUUCUGACACAACUGUGUUCACUAGC";
        const string utr3 = "GCUCGCUUUCUUGCUGUCCAAUUUCUAUUAAAGGUUCCUUUG";

        var r = MolToolsTools.mrna_stability_assess(Cds, Human, utr5, utr3, mask_uridines: true);
        var direct = MrnaStability.AssessStability(Cds, utr5, utr3, CodonOptimizer.Human, maskUridines: true);

        Assert.That(r.DegScoreCds.Score, Is.EqualTo(direct.DegScoreCds.Score));
        Assert.That(r.DegScoreCds.UridinesMasked, Is.True);
        Assert.That(r.Unpaired.Aup, Is.EqualTo(direct.Unpaired.Aup));
        Assert.That(r.Translation.Cai, Is.EqualTo(CodonOptimizer.CalculateCAI(Cds, CodonOptimizer.Human)), "CAI reuse (Wayment-Steele eq. 3)");
        Assert.That(r.Translation.AupInit14, Is.EqualTo(direct.Translation.AupInit14));
        Assert.That(r.Translation.CodonCount, Is.EqualTo(Cds.Length / 3));
        Assert.That(string.Join(" ", r.Limitations).ToLowerInvariant(), Does.Contain("in-solution").And.Contain("ribosome-load"));
    }
}
