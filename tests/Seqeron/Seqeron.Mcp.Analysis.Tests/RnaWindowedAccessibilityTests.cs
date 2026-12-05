using NUnit.Framework;
using Seqeron.Genomics.Analysis;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// Tests for the <c>rna_windowed_accessibility</c> MCP tool (RNA-ACCESS-001, F28). Expected values: ViennaRNA 2.7.2
/// <c>RNA.pfl_fold_up(seq, u, W, L)</c> / <c>RNA.pfl_fold(seq, W, L, 0)</c> with the NNDB-precision parameter file, NOT the wrapper output.
/// </summary>
[TestFixture]
public class RnaWindowedAccessibilityTests
{
    // 60 nt, no repeated neighbours (F28 repro sequence)
    private const string Seq = "GUCUGUGAGAUACAGCAGUAUACUAGCAGACAUGCACACACACGCAUGUACUAGCAGCAC";

    [Test]
    public void RnaWindowedAccessibility_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnalysisTools.RnaWindowedAccessibility(Seq, 30, 15, 4));
        Assert.Throws<ArgumentException>(() => AnalysisTools.RnaWindowedAccessibility("", 30, 15, 4));
        Assert.Throws<ArgumentException>(() => AnalysisTools.RnaWindowedAccessibility(null!, 30, 15, 4));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.RnaWindowedAccessibility(Seq, 1, 15, 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.RnaWindowedAccessibility(Seq, 30, 1, 4));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.RnaWindowedAccessibility(Seq, 30, 15, 31));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.RnaWindowedAccessibility(Seq, 30, 15, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.RnaWindowedAccessibility(Seq, 30, 15, 4, pairProbabilityCutoff: -0.1));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.RnaWindowedAccessibility(Seq, 30, 15, 4, temperature: 0));
    }

    [Test]
    public void RnaWindowedAccessibility_F28_MatchesViennaRnaPflFoldUp()
    {
        var r = AnalysisTools.RnaWindowedAccessibility(Seq.ToLowerInvariant().Replace('u', 't'), 30, 15, 4);
        Assert.Multiple(() =>
        {
            Assert.That(r.WindowSize, Is.EqualTo(30));
            Assert.That(r.MaxBasePairSpan, Is.EqualTo(15));
            Assert.That(r.MaxUnpairedLength, Is.EqualTo(4));
            Assert.That(r.Temperature, Is.EqualTo(310.15));
            Assert.That(r.UnpairedProbabilities, Has.Length.EqualTo(60));
            Assert.That(r.UnpairedProbabilities[57]![3], Is.EqualTo(0.136402).Within(0.0015));  // mean over windows would be 0.2016
            Assert.That(r.UnpairedProbabilities[30]![3], Is.EqualTo(0.321547).Within(0.0015));
            Assert.That(r.UnpairedProbabilities[10]![3], Is.EqualTo(0.286157).Within(0.0015));
        });
    }

    [Test]
    public void RnaWindowedAccessibility_UnfittingRegionsAreNull_PairsFilteredByCutoff()
    {
        var r = AnalysisTools.RnaWindowedAccessibility(Seq, 30, 15, 4, pairProbabilityCutoff: 0.5);
        Assert.Multiple(() =>
        {
            Assert.That(r.UnpairedProbabilities[0]![0], Is.Not.Null);
            Assert.That(r.UnpairedProbabilities[0]![1], Is.Null, "2 nt do not end at position 0");
            Assert.That(r.UnpairedProbabilities[2]![3], Is.Null);
            Assert.That(r.UnpairedProbabilities[3]![3], Is.Not.Null);
            Assert.That(r.BasePairProbabilities, Is.Not.Empty);
            Assert.That(r.BasePairProbabilities.All(p => p.Probability >= 0.5 && p.Position2 - p.Position1 + 1 <= 15), Is.True);
            // ViennaRNA RNA.pfl_fold(seq, 30, 15, 0): P(25,34) = 0.910837, P(26,33) = 0.838422
            Assert.That(r.BasePairProbabilities.Single(p => p.Position1 == 25 && p.Position2 == 34).Probability, Is.EqualTo(0.910837).Within(0.001));
            Assert.That(r.BasePairProbabilities.Single(p => p.Position1 == 26 && p.Position2 == 33).Probability, Is.EqualTo(0.838422).Within(0.001));
        });
    }

    [Test]
    public void RnaWindowedAccessibility_DelegatesToCanonicalMethod()
    {
        var tool = AnalysisTools.RnaWindowedAccessibility(Seq, 30, 15, 7, 0.01, minLoopSize: 4, temperature: 293.15);
        var core = RnaSecondaryStructure.CalculateWindowedPartition(Seq, 30, 15, 7, 4, 293.15);
        Assert.Multiple(() =>
        {
            for (int y = 0; y < Seq.Length; y++)
                for (int u = 1; u <= 7; u++)
                    Assert.That(tool.UnpairedProbabilities[y]![u - 1], u > y + 1 ? Is.Null : Is.EqualTo(core.UnpairedProbabilities[y][u - 1]));
            Assert.That(tool.BasePairProbabilities, Has.Length.EqualTo(core.BasePairProbabilities.Count(kv => kv.Value >= 0.01)));
        });
    }

    [Test]
    public void RnaWindowedAccessibility_WholeSequenceWindow_EqualsRegionAccessibility()
    {
        var w = AnalysisTools.RnaWindowedAccessibility(Seq, 500, 500, 14);
        var region = AnalysisTools.RnaRegionAccessibility(Seq, 40, 14);
        Assert.Multiple(() =>
        {
            Assert.That(w.WindowSize, Is.EqualTo(60), "W clamped to the sequence length");
            Assert.That(w.MaxBasePairSpan, Is.EqualTo(60));
            Assert.That(w.UnpairedProbabilities[40]![13], Is.EqualTo(region.UnpairedProbability).Within(1e-9));
        });
    }
}
