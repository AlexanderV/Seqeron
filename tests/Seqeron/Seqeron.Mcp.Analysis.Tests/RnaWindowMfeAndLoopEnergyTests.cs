using NUnit.Framework;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// Tests for the <c>rna_window_mfe</c> and <c>rna_loop_energy</c> MCP tools. Oracle: ViennaRNA 2.7.2 with the
/// NNDB-precision parameter file, md.temperature = 37, md.dangles = 2: <c>fold_compound(window).mfe()</c> per window and
/// <c>eval_hp_loop</c> / <c>eval_int_loop</c> (1-based positions) on the stated loops.
/// </summary>
[TestFixture]
public class RnaWindowMfeAndLoopEnergyTests
{
    private const string Seq = "GGGGAAAACCCCAUAUGGGAAACCCAUAUAGCGCAAUUGCGC";

    [Test]
    public void RnaWindowMfe_Binding_MatchesViennaRna()
    {
        // starts 0, 10, 20 x lengths 12, 20 (ViennaRNA mfe of each window).
        var r = AnalysisTools.RnaWindowMfe(Seq, 12, 20, step: 10, maxWindows: 100);
        var expected = new Dictionary<(int, int), double>
        {
            [(0, 12)] = -5.28, [(0, 20)] = -6.98, [(10, 12)] = -0.46, [(10, 20)] = -7.11, [(20, 12)] = 0.0, [(20, 20)] = 0.0,
        };
        foreach (var kv in expected)
        {
            var w = r.Windows.Single(x => x.Start == kv.Key.Item1 && x.Length == kv.Key.Item2);
            Assert.That(w.FreeEnergy, Is.EqualTo(kv.Value).Within(1e-9), $"window {kv.Key}");
        }
        Assert.That(r.Truncated, Is.False);
        // order: ascending start then length
        Assert.That(r.Windows.Select(x => (x.Start, x.Length)), Is.Ordered);
    }

    [Test]
    public void RnaWindowMfe_MaxWindows_Truncates()
    {
        var r = AnalysisTools.RnaWindowMfe(Seq, 12, 12, maxWindows: 5);
        Assert.That(r.Windows, Has.Length.EqualTo(5));
        Assert.That(r.Truncated, Is.True);
        Assert.That(AnalysisTools.RnaWindowMfe(Seq, 12, 12, maxWindows: 31).Truncated, Is.False); // 42 - 12 + 1 = 31 windows
    }

    [Test]
    public void RnaWindowMfe_InvalidInputs_Throw()
    {
        Assert.Throws<ArgumentException>(() => AnalysisTools.RnaWindowMfe("", 4, 8));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.RnaWindowMfe(Seq, 0, 8));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.RnaWindowMfe(Seq, 4, 8, step: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.RnaWindowMfe(Seq, 4, 8, maxWindows: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.RnaWindowMfe(Seq, 4, 8, temperature: 0));
    }

    [TestCase("GUACGAGUACGCUGU", 2, 12, -1, -1, 6.15)]  // hairpin
    [TestCase("CAUCACAGAUA", 2, 8, 3, 7, -2.35)]        // interior / stack
    [TestCase("GCGCGUGCUGCACAU", 2, 12, 4, 10, -0.4)]   // interior loop
    [TestCase("GCACGCGUGUAC", 2, 9, 3, 8, -2.24)]       // stack with AU/GU closure
    public void RnaLoopEnergy_Binding_MatchesViennaRna(string seq, int i, int j, int p, int q, double expected)
        => Assert.That(AnalysisTools.RnaLoopEnergy(seq, i, j, p, q).Energy, Is.EqualTo(expected).Within(1e-9));

    [Test]
    public void RnaLoopEnergy_InvalidInputs_Throw()
    {
        Assert.Throws<ArgumentException>(() => AnalysisTools.RnaLoopEnergy("", 0, 5));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.RnaLoopEnergy("GCGCGCGC", 5, 2));
        Assert.Throws<ArgumentException>(() => AnalysisTools.RnaLoopEnergy("AAAAAAAA", 0, 7)); // A-A cannot pair
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.RnaLoopEnergy("GCGCGCGC", 0, 7, 2, -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.RnaLoopEnergy("GCGCGCGC", 0, 7, temperature: 0));
    }

    [Test]
    public void RnaWindowMfe_MaxWindowsIntMax_ReturnsAllWindows()
    {
        var all = Seqeron.Mcp.Analysis.Tools.AnalysisTools.RnaWindowMfe("GGGAAACCC", 5, 9);
        var capped = Seqeron.Mcp.Analysis.Tools.AnalysisTools.RnaWindowMfe("GGGAAACCC", 5, 9, maxWindows: int.MaxValue);

        Assert.That(capped.Windows, Has.Length.EqualTo(all.Windows.Length).And.Length.GreaterThan(0));
        Assert.That(capped.Truncated, Is.False);
    }
}
