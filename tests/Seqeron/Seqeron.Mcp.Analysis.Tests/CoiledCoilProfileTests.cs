using NUnit.Framework;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// Tests for the <c>coiled_coil_profile</c> MCP tool. Expected values: per-residue lines and maxima printed by ncoils 2002
/// for the GCN4 leucine zipper (P03069 residues 249-281), and the pepcoil example of the EMBOSS manual.
/// </summary>
[TestFixture]
public class CoiledCoilProfileTests
{
    private const string LeucineZipper = "RMKQLEDKVEELLSKNYHLENEVARLKKLVGER";

    // GCN4_YEAST (UniProt P03069), the example of the EMBOSS pepcoil manual.
    private const string Gcn4 =
        "MSEYQPSLFALNPMGFSPLDGSKSTNENVSASTSTAKPMVGQLIFDKFIKTEEDPIIKQDTPSNLDFDFALPQTATAPDA" +
        "KTVLPIPELDDAVVESFFSSSTDSTPMFEYENLEDNSKEWTSLFDNDIPVTTDDVSLADKAIESTEEVSLVPSNLEVSTT" +
        "SFLPTPVLEDAKLTQTRKVKKPNSVVKKSHHVGKDDESRLDHLGVVAYNRKQRSIPLSPIVPESSDPAALKRARNTEAAR" +
        "RSRARKLQRMKQLEDKVEELLSKNYHLENEVARLKKLVGER";

    private const double Printed = 0.0005 + 1e-9;

    [Test]
    public void CoiledCoilProfile_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnalysisTools.CoiledCoilProfile(LeucineZipper));
        Assert.Throws<ArgumentException>(() => AnalysisTools.CoiledCoilProfile(""));
        Assert.Throws<ArgumentException>(() => AnalysisTools.CoiledCoilProfile(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.CoiledCoilProfile(LeucineZipper, 20));
        Assert.Throws<ArgumentException>(() => AnalysisTools.CoiledCoilProfile(LeucineZipper, matrix: "PSSM"));
    }

    [Test]
    public void CoiledCoilProfile_Binding_MatchesNcoils()
    {
        var items = AnalysisTools.CoiledCoilProfile(LeucineZipper).Items;

        Assert.Multiple(() =>
        {
            Assert.That(items.Select(i => i.Position), Is.EqualTo(Enumerable.Range(0, LeucineZipper.Length)));
            Assert.That(string.Concat(items.Select(i => i.HeptadPosition)), Is.EqualTo("aabcdefgabcdefgabcdefgabcdefgefgg"));
            foreach (var (position, score, probability) in new[] { (0, 0.821, 0.0), (1, 1.758, 1.0), (29, 1.213, 0.014), (32, 0.942, 0.0) })
            {
                Assert.That(items[position].Score, Is.EqualTo(score).Within(Printed));
                Assert.That(items[position].Probability, Is.EqualTo(probability).Within(Printed));
            }
        });
    }

    [Test]
    public void CoiledCoilProfile_ForwardsOptions()
    {
        // ncoils -win 14 -w with the MTK matrix: highest score 2.421, P = 0.993.
        var mtk = AnalysisTools.CoiledCoilProfile(LeucineZipper, 14, "mtk", weightCorePositions: true).Items;
        // EMBOSS manual, pepcoil gcn4_yeast: score 1.910, Max_coil_pos 249.
        var allRegisters = AnalysisTools.CoiledCoilProfile(Gcn4, matrix: "MTK", scoreAllRegisters: true).Items;

        Assert.Multiple(() =>
        {
            Assert.That(mtk.Max(i => i.Score), Is.EqualTo(2.421).Within(Printed));
            Assert.That(mtk.Max(i => i.Probability), Is.EqualTo(0.993).Within(Printed));
            Assert.That(string.Concat(mtk.Select(i => i.HeptadPosition)), Is.EqualTo("aabcdefgabcdefgabcdefgefgabcdefgg"));
            Assert.That(allRegisters.Max(i => i.Score), Is.EqualTo(1.910).Within(Printed));
            Assert.That(allRegisters.MaxBy(i => i.Score)!.Position, Is.EqualTo(249 - 1));
        });
    }

    [Test]
    public void CoiledCoilProfile_ShorterThanWindow_HasNoScores() =>
        Assert.That(AnalysisTools.CoiledCoilProfile("LEALEKK").Items.Select(i => (i.HeptadPosition, i.Score)), Is.All.EqualTo(("x", 0.0)));
}
