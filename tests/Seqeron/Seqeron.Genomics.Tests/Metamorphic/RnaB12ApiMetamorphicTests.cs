using static Seqeron.Genomics.Analysis.RnaSecondaryStructure;

namespace Seqeron.Genomics.Tests.Metamorphic;

/// <summary>
/// Metamorphic relations for the B12 RNA APIs. Each relation follows from the algorithm definition (input
/// normalisation, window / step bookkeeping, argument clamping, symmetry of crossing), not from observed output.
///   NORM  DNA / lower-case / T≡U spellings of one sequence give identical results.
///   STEP  window MFE with step s is exactly the subset of the step-1 windows whose start is a multiple of s.
///   CLAMP minLoopSize &lt; 3 is clamped to 3; windows larger than the sequence are clamped to it.
///   SHIFT / MIRROR / PERM  pseudoknot layer count is invariant under position shift, mirroring and pair reordering.
///   TEMP  explicit default temperature equals the default.
/// (Flanking with N is deliberately NOT a relation: ViennaRNA treats N as a dangle wildcard, so core MFE changes —
///  oracle check "GGGGAAAACCCC" −5.4 vs "NN…NN" −6.2.)
/// </summary>
[TestFixture]
[Category("Metamorphic")]
public class RnaB12ApiMetamorphicTests
{
    #region Helpers

    private static string RandomRna(Random rng, int len, double gc = 0.6)
    {
        var c = new char[len];
        for (int i = 0; i < len; i++)
        {
            double r = rng.NextDouble();
            c[i] = r < gc / 2 ? 'G' : r < gc ? 'C' : r < gc + (1 - gc) / 2 ? 'A' : 'U';
        }
        return new string(c);
    }

    private static string ToDna(string rna) => rna.Replace('U', 'T');
    private static string Mixed(string rna) => new(rna.Select((c, i) => i % 2 == 0 ? char.ToLowerInvariant(c) : c).ToArray());
    private static BasePair P(int a, int b) => new(a, b, 'G', 'C', BasePairType.WatsonCrick);

    private static void SameTable(double[][] a, double[][] b, string because)
    {
        a.Length.Should().Be(b.Length, because);
        for (int y = 0; y < a.Length; y++)
            for (int u = 0; u < a[y].Length; u++)
                if (double.IsNaN(a[y][u])) double.IsNaN(b[y][u]).Should().BeTrue(because);
                else b[y][u].Should().BeApproximately(a[y][u], 1e-12, because);
    }

    #endregion

    #region NORM — DNA / case / T≡U

    [Test]
    [CancelAfter(60_000)]
    public void Spellings_DnaLowerAndMixedCase_GiveIdenticalMfeEvaluationAndPartition()
    {
        var rng = new Random(3201);
        for (int it = 0; it < 6; it++)
        {
            string rna = RandomRna(rng, rng.Next(14, 36));
            var reference = CalculateMfeStructure(rna);
            foreach (string v in new[] { ToDna(rna), rna.ToLowerInvariant(), Mixed(rna), Mixed(ToDna(rna)) })
            {
                CalculateMinimumFreeEnergy(v).Should().Be(reference.FreeEnergy, v);
                var m = CalculateMfeStructure(v);
                m.DotBracket.Should().Be(reference.DotBracket, v);
                m.FreeEnergy.Should().Be(reference.FreeEnergy, v);
                CalculateFreeEnergy(v, reference.DotBracket).Should().BeApproximately(CalculateFreeEnergy(rna, reference.DotBracket), 1e-12);
                CalculatePartitionFunction(v).EnsembleFreeEnergy.Should().BeApproximately(CalculatePartitionFunction(rna).EnsembleFreeEnergy, 1e-9, v);
            }
        }
    }

    [Test]
    [CancelAfter(60_000)]
    public void Spellings_GiveIdenticalWindowedPartitionRegionAndWindowMfe()
    {
        var rng = new Random(3202);
        string rna = RandomRna(rng, 30);
        var reference = CalculateWindowedPartition(rna, 16, 10, 5);
        double region = CalculateRegionUnpairedProbability(rna, 20, 6);
        double opening = CalculateRegionOpeningEnergy(rna, 20, 6);
        var windows = CalculateWindowMfe(rna, 8, 12, 3).Select(w => (w.Start, w.Length, w.FreeEnergy)).ToList();
        foreach (string v in new[] { ToDna(rna), rna.ToLowerInvariant(), Mixed(ToDna(rna)) })
        {
            var r = CalculateWindowedPartition(v, 16, 10, 5);
            SameTable(reference.UnpairedProbabilities, r.UnpairedProbabilities, v);
            r.BasePairProbabilities.Count.Should().Be(reference.BasePairProbabilities.Count);
            CalculateRegionUnpairedProbability(v, 20, 6).Should().BeApproximately(region, 1e-12);
            CalculateRegionOpeningEnergy(v, 20, 6).Should().BeApproximately(opening, 1e-12);
            CalculateWindowMfe(v, 8, 12, 3).Select(w => (w.Start, w.Length, w.FreeEnergy)).Should().Equal(windows);
        }
    }

    [Test]
    [CancelAfter(90_000)]
    public void Spellings_GiveIdenticalPseudoknotPredictions()
    {
        var rng = new Random(3203);
        string rna = RandomRna(rng, 20, 0.7);
        foreach (bool relaxed in new[] { true, false })
        {
            var flat = PredictStructurePseudoknot(rna, 3, 310.15, relaxed);
            var rec = PredictStructurePseudoknotRecursive(rna, 3, 310.15, relaxed);
            foreach (string v in new[] { ToDna(rna), Mixed(rna) })
            {
                var f2 = PredictStructurePseudoknot(v, 3, 310.15, relaxed);
                f2.DotBracket.Should().Be(flat.DotBracket);
                f2.FreeEnergy.Should().Be(flat.FreeEnergy);
                var r2 = PredictStructurePseudoknotRecursive(v, 3, 310.15, relaxed);
                r2.DotBracket.Should().Be(rec.DotBracket);
                r2.FreeEnergy.Should().Be(rec.FreeEnergy);
            }
        }
    }

    #endregion

    #region STEP / CLAMP / TEMP

    [Test]
    [CancelAfter(60_000)]
    public void WindowMfe_StepIsASubsetOfTheStepOneScan()
    {
        var rng = new Random(3204);
        string s = RandomRna(rng, 32);
        var all = CalculateWindowMfe(s, 6, 10, 1).ToDictionary(w => (w.Start, w.Length), w => w.FreeEnergy);
        foreach (int step in new[] { 2, 3, 5, 7 })
        {
            var sub = CalculateWindowMfe(s, 6, 10, step).ToList();
            sub.Should().NotBeEmpty();
            sub.Should().OnlyContain(w => w.Start % step == 0);
            foreach (var w in sub) w.FreeEnergy.Should().Be(all[(w.Start, w.Length)], $"step {step} window {w.Start}+{w.Length}");
            sub.Count.Should().Be(all.Keys.Count(k => k.Start % step == 0), $"step {step} keeps every multiple-of-step start");
        }
    }

    [Test]
    [CancelAfter(60_000)]
    public void MinLoopSizeBelowThree_IsClampedToThree_InEveryEntryPoint()
    {
        var rng = new Random(3205);
        string s = RandomRna(rng, 22, 0.7);
        foreach (int small in new[] { int.MinValue, -5, 0, 1, 2 })
        {
            CalculateMinimumFreeEnergy(s, small).Should().Be(CalculateMinimumFreeEnergy(s, 3));
            CalculateMfeStructure(s, small).DotBracket.Should().Be(CalculateMfeStructure(s, 3).DotBracket);
            CalculateRegionUnpairedProbability(s, 15, 4, small).Should().BeApproximately(CalculateRegionUnpairedProbability(s, 15, 4, 3), 1e-12);
            SameTable(CalculateWindowedUnpairedProbabilities(s, 12, 8, 3, small), CalculateWindowedUnpairedProbabilities(s, 12, 8, 3, 3), $"minLoop {small}");
            CalculateWindowMfe(s, 8, 10, 4, small).Select(w => w.FreeEnergy)
                .Should().Equal(CalculateWindowMfe(s, 8, 10, 4, 3).Select(w => w.FreeEnergy));
        }
        PredictStructurePseudoknot(s, 0).FreeEnergy.Should().Be(PredictStructurePseudoknot(s, 3).FreeEnergy);
    }

    [Test]
    [CancelAfter(60_000)]
    public void ExplicitDefaultTemperature_EqualsTheDefault()
    {
        var rng = new Random(3206);
        string s = RandomRna(rng, 24, 0.7);
        CalculateMinimumFreeEnergy(s, 3, 310.15).Should().Be(CalculateMinimumFreeEnergy(s));
        CalculateRegionUnpairedProbability(s, 12, 5, 3, 310.15).Should().Be(CalculateRegionUnpairedProbability(s, 12, 5));
        SameTable(CalculateWindowedUnpairedProbabilities(s, 14, 10, 4, 3, 310.15), CalculateWindowedUnpairedProbabilities(s, 14, 10, 4), "T default");
        CalculateWindowMfe(s, 8, 9, 5, 3, 310.15).Select(w => w.FreeEnergy).Should().Equal(CalculateWindowMfe(s, 8, 9, 5).Select(w => w.FreeEnergy));
        PredictStructurePseudoknot(s, 3, 310.15).FreeEnergy.Should().Be(PredictStructurePseudoknot(s).FreeEnergy);
        // A different temperature genuinely changes a structured sequence (the parameter is not ignored).
        CalculateMinimumFreeEnergy("GGGGGAAAACCCCC", 3, 273.15).Should().BeLessThan(CalculateMinimumFreeEnergy("GGGGGAAAACCCCC", 3, 363.15));
    }

    #endregion

    #region SHIFT / MIRROR / PERM — layer count symmetries

    [Test]
    [CancelAfter(60_000)]
    public void MinimumLayers_AreInvariantUnderShiftMirrorOrientationAndReordering()
    {
        var rng = new Random(3207);
        for (int it = 0; it < 60; it++)
        {
            int n = rng.Next(4, 26);
            var pos = Enumerable.Range(0, n).OrderBy(_ => rng.Next()).ToList();
            var pairs = new List<(int, int)>();
            for (int k = 0; k + 1 < pos.Count && pairs.Count < 8; k += 2)
                pairs.Add((Math.Min(pos[k], pos[k + 1]), Math.Max(pos[k], pos[k + 1])));
            int baseline = MinimumPseudoknotLayers(pairs.Select(p => P(p.Item1, p.Item2)).ToList());

            int shift = rng.Next(1, 50);
            MinimumPseudoknotLayers(pairs.Select(p => P(p.Item1 + shift, p.Item2 + shift)).ToList()).Should().Be(baseline, "shift");
            MinimumPseudoknotLayers(pairs.Select(p => P(n - 1 - p.Item2, n - 1 - p.Item1)).ToList()).Should().Be(baseline, "mirror");
            MinimumPseudoknotLayers(pairs.OrderBy(_ => rng.Next()).Select(p => P(p.Item2, p.Item1)).ToList()).Should().Be(baseline, "order/orientation");
            ToDotBracket(n, pairs).Length.Should().Be(n);
        }
    }

    [Test]
    public void ToDotBracket_ShiftedPairSet_IsThePaddedDotBracket()
    {
        var rng = new Random(3208);
        for (int it = 0; it < 30; it++)
        {
            int n = rng.Next(6, 24), pad = rng.Next(1, 8);
            var pos = Enumerable.Range(0, n).OrderBy(_ => rng.Next()).ToList();
            var pairs = new List<(int, int)>();
            for (int k = 0; k + 1 < pos.Count && pairs.Count < 6; k += 2)
                pairs.Add((Math.Min(pos[k], pos[k + 1]), Math.Max(pos[k], pos[k + 1])));
            string db = ToDotBracket(n, pairs);
            ToDotBracket(n + 2 * pad, pairs.Select(p => (p.Item1 + pad, p.Item2 + pad)).ToList())
                .Should().Be(new string('.', pad) + db + new string('.', pad));
        }
    }

    #endregion

    #region Sequence-extension relations that are exact

    [Test]
    [CancelAfter(60_000)]
    public void WindowMfe_OfAppendedSequence_KeepsEarlierWindowsUnchanged()
    {
        var rng = new Random(3209);
        string s = RandomRna(rng, 24), tail = RandomRna(rng, 12);
        var before = CalculateWindowMfe(s, 6, 10, 1).ToDictionary(w => (w.Start, w.Length), w => w.FreeEnergy);
        var after = CalculateWindowMfe(s + tail, 6, 10, 1).ToDictionary(w => (w.Start, w.Length), w => w.FreeEnergy);
        foreach (var kv in before) after[kv.Key].Should().Be(kv.Value, $"window {kv.Key} lies inside the original sequence, so its fold cannot change");
        after.Count.Should().BeGreaterThan(before.Count);
    }

    [Test]
    [CancelAfter(60_000)]
    public void WindowedPartition_UnpairableTail_NeverPairsAndStaysFullyUnpaired()
    {
        // A tail of A's cannot pair with a G/C-only core (A·U needs a U), so no pair involves the tail and its bases are unpaired with probability 1.
        const string core = "GGGGGGGGCCCC";
        string flanked = core + "AAAAAAAA";
        var probs = CalculateWindowedPartition(flanked, flanked.Length, flanked.Length, 1);
        probs.BasePairProbabilities.Keys.Should().OnlyContain(k => k.J < core.Length, "the A tail has no partner");
        for (int y = core.Length; y < flanked.Length; y++)
            probs.UnpairedProbabilities[y][0].Should().BeApproximately(1.0, 1e-9, $"tail position {y}");
    }

    #endregion
}
