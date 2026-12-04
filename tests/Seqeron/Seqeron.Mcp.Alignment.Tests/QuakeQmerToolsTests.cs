using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// R2-WP6 (A19-26): <c>count_qmers</c> and <c>estimate_quake_cutoff</c> delegate to <see cref="SequenceAssembler.CountQmers"/> /
/// <see cref="SequenceAssembler.EstimateQuakeCutoff"/> (Quake count-qmers.cpp, cov_model_qmer.r) and surface the library exceptions.
/// </summary>
[TestFixture]
public class QuakeQmerToolsTests
{
    [Test]
    public void CountQmers_Binding_WeightsByQuality()
    {
        // ACGT, k = 2, all Q40 ('I'): weight per base 1 - 1e-4, per 2-mer 0.99980001; AC and GT = rc(AC) share the key AC; CG is its own rc.
        var r = AlignmentTools.CountQmers(["ACGT"], ["IIII"], 2);
        Assert.Multiple(() =>
        {
            Assert.That(r.Distinct, Is.EqualTo(2));
            Assert.That(r.Items.Select(i => i.Kmer), Is.EqualTo(new[] { "AC", "CG" }));
            Assert.That(r.Items[0].Count, Is.EqualTo(1.9996).Within(1e-12));
            Assert.That(r.Items[1].Count, Is.EqualTo(0.9998).Within(1e-12));
        });
        var lib = SequenceAssembler.CountQmers(["ACGT"], ["IIII"], 2);
        Assert.That(r.Items.ToDictionary(i => i.Kmer, i => i.Count), Is.EqualTo(lib));
    }

    [Test]
    public void CountQmers_InvalidArguments_SurfaceLibraryExceptions()
    {
        Assert.Throws<ArgumentException>(() => AlignmentTools.CountQmers(["ACGT"], ["III"], 2));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.CountQmers(["ACGT"], ["IIII"], 0));
        Assert.Throws<ArgumentException>(() => AlignmentTools.CountQmers(["ACGT"], [], 2));
    }

    private static double[] MixtureCounts()
    {
        var counts = new List<double>();
        for (int c = 1; c <= 6; c++) counts.AddRange(Enumerable.Repeat((double)c, 600 / (c * c)));
        for (int c = 10; c <= 30; c++) counts.AddRange(Enumerable.Repeat((double)c, (int)(120 * Math.Exp(-0.5 * Math.Pow((c - 20) / 4.0, 2)))));
        return counts.ToArray();
    }

    [Test]
    public void EstimateQuakeCutoff_Binding_MatchesLibraryModel()
    {
        var counts = MixtureCounts();
        var m = SequenceAssembler.EstimateQuakeCutoff(counts, 200, 30000);
        var r = AlignmentTools.EstimateQuakeCutoff(counts);
        Assert.Multiple(() =>
        {
            Assert.That(r.Cutoff, Is.EqualTo(m.Cutoff));
            Assert.That(r.ZetaP, Is.EqualTo(m.ZetaP));
            Assert.That(r.ErrorProbability, Is.EqualTo(m.ErrorProbability));
            Assert.That(r.ErrorShape, Is.EqualTo(m.ErrorShape));
            Assert.That(r.ErrorScale, Is.EqualTo(m.ErrorScale));
            Assert.That(r.Mean, Is.EqualTo(m.Mean));
            Assert.That(r.Variance, Is.EqualTo(m.Variance));
            Assert.That(r.NegativeLogLikelihood, Is.EqualTo(m.NegativeLogLikelihood));
            Assert.That(r.Cutoff, Is.InRange(1.0, 25.0));
        });
    }

    [Test]
    public void EstimateQuakeCutoff_InvalidArguments_SurfaceLibraryExceptions()
    {
        var flat = Enumerable.Range(1, 60).SelectMany(v => Enumerable.Repeat((double)v, 10)).ToArray();
        Assert.Throws<InvalidOperationException>(() => AlignmentTools.EstimateQuakeCutoff(flat));
        Assert.Throws<ArgumentException>(() => AlignmentTools.EstimateQuakeCutoff([]));
        Assert.Throws<ArgumentNullException>(() => AlignmentTools.EstimateQuakeCutoff(null!));
    }
}
