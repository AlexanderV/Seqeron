using static Seqeron.Genomics.Analysis.RnaSecondaryStructure;

namespace Seqeron.Genomics.Tests.Properties;

/// <summary>
/// Property tests for the B12 RNA APIs (windowed partition, window MFE, pseudoknot layers / orders, dot-bracket
/// round trips, region opening energy, pseudoknot prediction options, temperature). Every property is derived from
/// the definition of the quantity (no hard-coded oracle numbers); seeded random inputs keep each test under ~2 s.
/// </summary>
[TestFixture]
[Category("Property")]
[Category("Analysis")]
public class RnaB12ApiProperties
{
    #region Helpers

    private static string RandomRna(Random rng, int len, double gc = 0.5)
    {
        var c = new char[len];
        for (int i = 0; i < len; i++)
        {
            double r = rng.NextDouble();
            c[i] = r < gc / 2 ? 'G' : r < gc ? 'C' : r < gc + (1 - gc) / 2 ? 'A' : 'U';
        }
        return new string(c);
    }

    private static BasePair P(int a, int b) => new(a, b, 'G', 'C', BasePairType.WatsonCrick);

    private static List<BasePair> RandomPairs(Random rng, int n, int maxPairs)
    {
        var pos = Enumerable.Range(0, n).OrderBy(_ => rng.Next()).ToList();
        var pairs = new List<BasePair>();
        for (int k = 0; k + 1 < pos.Count && pairs.Count < maxPairs; k += 2)
            pairs.Add(P(Math.Min(pos[k], pos[k + 1]), Math.Max(pos[k], pos[k + 1])));
        return pairs;
    }

    private static bool Crosses(BasePair x, BasePair y)
    {
        int a = Math.Min(x.Position1, x.Position2), b = Math.Max(x.Position1, x.Position2);
        int c = Math.Min(y.Position1, y.Position2), d = Math.Max(y.Position1, y.Position2);
        return (a < c && c < b && b < d) || (c < a && a < d && d < b);
    }

    private static void AssertNoCrossingWithinGroups(IReadOnlyList<BasePair> pairs, IReadOnlyList<int> group, string because)
    {
        for (int x = 0; x < pairs.Count; x++)
            for (int y = x + 1; y < pairs.Count; y++)
                if (group[x] == group[y])
                    Crosses(pairs[x], pairs[y]).Should().BeFalse($"{because}: pairs {x} and {y} share group {group[x]} but cross");
    }

    private static bool AnyCrossing(IReadOnlyList<BasePair> pairs)
    {
        for (int x = 0; x < pairs.Count; x++)
            for (int y = x + 1; y < pairs.Count; y++)
                if (Crosses(pairs[x], pairs[y])) return true;
        return false;
    }

    private static List<(int, int)> Normalised(IEnumerable<(int Position1, int Position2)> p) =>
        p.Select(t => (Math.Min(t.Position1, t.Position2), Math.Max(t.Position1, t.Position2))).OrderBy(t => t).ToList();

    #endregion

    #region Window MFE

    [Test]
    [CancelAfter(60_000)]
    public void WindowMfe_EqualsIndependentFoldOfEveryWindow()
    {
        var rng = new Random(2201);
        for (int it = 0; it < 6; it++)
        {
            string s = RandomRna(rng, rng.Next(20, 36), 0.6);
            int minW = rng.Next(4, 10), maxW = minW + rng.Next(0, 8), step = rng.Next(1, 4);
            int count = 0;
            foreach (var w in CalculateWindowMfe(s, minW, maxW, step))
            {
                string sub = s.Substring(w.Start, w.Length);
                w.Sequence.Should().Be(sub);
                w.FreeEnergy.Should().BeApproximately(CalculateMinimumFreeEnergy(sub), 1e-9, $"'{s}' [{w.Start}+{w.Length}]");
                w.Structure.FreeEnergy.Should().BeApproximately(w.FreeEnergy, 1e-9);
                w.Structure.DotBracket.Length.Should().Be(w.Length);
                count++;
            }
            int expected = 0;
            for (int start = 0; start < s.Length; start += step)
                for (int len = minW; len <= maxW && start + len <= s.Length; len++) expected++;
            count.Should().Be(expected, $"every (start, length) window of '{s}' is produced exactly once");
        }
    }

    [Test]
    public void WindowMfe_WindowsAreOrderedByStartThenLength()
    {
        var rng = new Random(2202);
        string s = RandomRna(rng, 30);
        var keys = CalculateWindowMfe(s, 5, 9, 2).Select(w => (w.Start, w.Length)).ToList();
        keys.Should().BeInAscendingOrder();
        keys.Should().OnlyHaveUniqueItems();
    }

    #endregion

    #region Windowed partition / unpaired probabilities

    [Test]
    [CancelAfter(60_000)]
    public void WindowedUnpaired_FullWindowEqualsRegionUnpairedProbability_AndIsMonotoneInRegionLength()
    {
        var rng = new Random(2203);
        for (int it = 0; it < 4; it++)
        {
            string s = RandomRna(rng, rng.Next(12, 24), 0.6);
            int n = s.Length, maxU = Math.Min(8, n);
            var table = CalculateWindowedUnpairedProbabilities(s, n, n, maxU);
            for (int y = 0; y < n; y++)
            {
                for (int u = 1; u <= maxU; u++)
                {
                    double p = table[y][u - 1];
                    if (u > y + 1) { double.IsNaN(p).Should().BeTrue(); continue; }
                    p.Should().BeInRange(-1e-12, 1 + 1e-9);
                    p.Should().BeApproximately(CalculateRegionUnpairedProbability(s, y, u), 1e-6,
                        $"W=L=n is identical to the whole-sequence region probability ('{s}', y={y}, u={u})");
                    if (u > 1 && u - 1 <= y + 1)
                        p.Should().BeLessThanOrEqualTo(table[y][u - 2] + 1e-9, "a longer region ending at y is never more accessible");
                }
            }
        }
    }

    [Test]
    [CancelAfter(60_000)]
    public void WindowedPartition_PositionMassIsOneForFullWindow_AndSpanLimitHoldsForLocalWindows()
    {
        var rng = new Random(2204);
        for (int it = 0; it < 6; it++)
        {
            string s = RandomRna(rng, rng.Next(16, 40), 0.65);
            // Full window (W = L = n): the ensemble is the whole-sequence one, so each position is paired or unpaired with total mass 1.
            // For local windows RNAplfold averages the pair and unpaired tables over DIFFERENT window sets, so the sum is not bounded by 1.
            var full = CalculateWindowedPartition(s, s.Length, s.Length, 1);
            var fullMass = new double[s.Length];
            foreach (var kv in full.BasePairProbabilities) { fullMass[kv.Key.I] += kv.Value; fullMass[kv.Key.J] += kv.Value; }
            for (int y = 0; y < s.Length; y++)
                (fullMass[y] + full.UnpairedProbabilities[y][0]).Should().BeApproximately(1.0, 1e-6, $"position {y} of '{s}'");

            int w = rng.Next(8, 20), l = rng.Next(4, w + 1);
            var r = CalculateWindowedPartition(s, w, l, 1);
            var mass = new double[s.Length];
            foreach (var kv in r.BasePairProbabilities)
            {
                kv.Value.Should().BeInRange(0, 1 + 1e-9);
                (kv.Key.J - kv.Key.I + 1).Should().BeLessThanOrEqualTo(r.MaxBasePairSpan, "a pair never spans more than L");
                mass[kv.Key.I] += kv.Value;
                mass[kv.Key.J] += kv.Value;
            }
            foreach (var row in r.UnpairedProbabilities) row[0].Should().BeInRange(-1e-12, 1 + 1e-9);
            mass.Should().OnlyContain(m => m >= 0);
        }
    }

    [Test]
    public void WindowedPartition_LargerThanSequenceWindowsAreClampedToTheSequence()
    {
        var rng = new Random(2205);
        string s = RandomRna(rng, 20, 0.6);
        var a = CalculateWindowedPartition(s, 20, 20, 5);
        var b = CalculateWindowedPartition(s, 500, 400, 5);
        b.WindowSize.Should().Be(20);
        b.MaxBasePairSpan.Should().Be(20);
        for (int y = 0; y < 20; y++)
            for (int u = 0; u < 5; u++)
                if (double.IsNaN(a.UnpairedProbabilities[y][u])) double.IsNaN(b.UnpairedProbabilities[y][u]).Should().BeTrue();
                else b.UnpairedProbabilities[y][u].Should().BeApproximately(a.UnpairedProbabilities[y][u], 1e-12);
        b.BasePairProbabilities.Count.Should().Be(a.BasePairProbabilities.Count);
    }

    #endregion

    #region Region opening energy

    [Test]
    [CancelAfter(30_000)]
    public void RegionOpeningEnergy_IsNonNegativeAndMonotoneInRegionLength()
    {
        var rng = new Random(2206);
        for (int it = 0; it < 6; it++)
        {
            string s = RandomRna(rng, rng.Next(14, 26), 0.65);
            int end = rng.Next(6, s.Length);
            double prev = 0;
            for (int len = 1; len <= Math.Min(7, end + 1); len++)
            {
                double g = CalculateRegionOpeningEnergy(s, end, len);
                g.Should().BeGreaterThanOrEqualTo(-1e-9);
                g.Should().BeGreaterThanOrEqualTo(prev - 1e-9, $"forbidding more bases cannot lower ΔG_open ('{s}', end={end}, len={len})");
                prev = g;
            }
        }
    }

    #endregion

    #region Pseudoknot layers / orders

    [Test]
    [CancelAfter(60_000)]
    public void PseudoknotLayers_AreCrossingFree_MinimalAndConsistentWithOrders()
    {
        var rng = new Random(2207);
        for (int it = 0; it < 80; it++)
        {
            int n = rng.Next(2, 30);
            var pairs = RandomPairs(rng, n, rng.Next(1, 9));
            var layers = AssignMinimumPseudoknotLayers(pairs);
            AssertNoCrossingWithinGroups(pairs, layers, "min layers");
            int k = MinimumPseudoknotLayers(pairs);
            k.Should().Be(layers.Max() + 1, "layers use 0..k-1 without gaps");
            layers.Distinct().Count().Should().Be(k);

            var orders = AssignPseudoknotOrders(pairs);
            AssertNoCrossingWithinGroups(pairs, orders, "orders");
            k.Should().BeLessThanOrEqualTo(orders.Max() + 1, "minimum ≤ any valid assignment");
            (k == 1).Should().Be(!AnyCrossing(pairs), "one layer iff the structure is nested");
            (k >= 2).Should().Be(AnyCrossing(pairs));
            DetectPseudoknots(pairs).Any().Should().Be(AnyCrossing(pairs));
            if (!AnyCrossing(pairs)) orders.Should().OnlyContain(o => o == 0);
        }
    }

    [Test]
    public void PseudoknotLayers_KMutuallyCrossingPairsNeedExactlyKLayers()
    {
        for (int k = 1; k <= 7; k++)
        {
            // pairs (i, k+i): all mutually crossing
            var pairs = Enumerable.Range(0, k).Select(i => P(i, k + i)).ToList();
            MinimumPseudoknotLayers(pairs).Should().Be(k);
            AssignPseudoknotOrders(pairs).Max().Should().Be(k - 1);
        }
    }

    [Test]
    public void PseudoknotLayers_MinimumBeatsOrderHeuristicOnTheDocumentedCounterexample()
    {
        // Documented in AssignPseudoknotOrders: this set needs 3 colours although maximum-nested-subset peeling uses 4.
        var pairs = new[] { (0, 4), (1, 12), (2, 6), (3, 10), (8, 13), (9, 14) }.Select(t => P(t.Item1, t.Item2)).ToList();
        MinimumPseudoknotLayers(pairs).Should().Be(3);
        AssignPseudoknotOrders(pairs).Max().Should().BeGreaterThanOrEqualTo(2);
        AssertNoCrossingWithinGroups(pairs, AssignMinimumPseudoknotLayers(pairs), "counterexample");
    }

    #endregion

    #region Dot-bracket

    [Test]
    [CancelAfter(30_000)]
    public void ToDotBracket_ParseRoundTrip_ForRandomPseudoknottedPairSets()
    {
        var rng = new Random(2208);
        for (int it = 0; it < 120; it++)
        {
            int n = rng.Next(0, 40);
            var pairs = RandomPairs(rng, n, rng.Next(0, 12));
            var tuples = pairs.Select(p => (p.Position1, p.Position2)).ToList();
            string db = ToDotBracket(n, tuples);
            db.Length.Should().Be(n);
            ValidateDotBracket(db).Should().BeTrue(db);
            Normalised(ParseDotBracketStrict(db)).Should().Equal(Normalised(tuples), $"round trip of '{db}'");
            TryParseDotBracket(db, out var parsed).Should().BeTrue();
            Normalised(parsed).Should().Equal(Normalised(tuples));

            string byOrder = ToDotBracketByPseudoknotOrder(n, pairs);
            byOrder.Length.Should().Be(n);
            Normalised(ParseDotBracketStrict(byOrder)).Should().Equal(Normalised(tuples), $"order rendering round trip of '{byOrder}'");
            (db.Count(c => c is '(' or ')') == byOrder.Count(c => c is '(' or ')') || AnyCrossing(pairs)).Should().BeTrue(
                "for a nested structure both renderings are the same plain dot-bracket");
            if (!AnyCrossing(pairs)) byOrder.Should().Be(db);
        }
    }

    [Test]
    public void ToDotBracket_IsIndependentOfPairOrderAndOrientation()
    {
        var rng = new Random(2209);
        for (int it = 0; it < 40; it++)
        {
            int n = rng.Next(6, 30);
            var tuples = RandomPairs(rng, n, 8).Select(p => (p.Position1, p.Position2)).ToList();
            string expected = ToDotBracket(n, tuples);
            var shuffled = tuples.OrderBy(_ => rng.Next()).Select(t => rng.Next(2) == 0 ? t : (t.Item2, t.Item1)).ToList();
            ToDotBracket(n, shuffled).Should().Be(expected);
        }
    }

    [Test]
    public void ParseDotBracket_OfMfeStructure_RoundTripsThroughToDotBracket()
    {
        var rng = new Random(2210);
        for (int it = 0; it < 15; it++)
        {
            string s = RandomRna(rng, rng.Next(10, 40), 0.65);
            var mfe = CalculateMfeStructure(s);
            ToDotBracket(s.Length, mfe.BasePairs).Should().Be(mfe.DotBracket, $"'{s}'");
            Normalised(ParseDotBracketStrict(mfe.DotBracket)).Should().Equal(Normalised(mfe.BasePairs));
        }
    }

    #endregion

    #region Pseudoknot prediction

    [Test]
    [CancelAfter(120_000)]
    public void PseudoknotPrediction_Orderings_RelaxedAtMostStrict_RecursiveAtMostFlat_FlatAtMostNested()
    {
        var rng = new Random(2211);
        for (int it = 0; it < 6; it++)
        {
            string s = RandomRna(rng, rng.Next(14, 26), 0.65);
            double mfe = CalculateMinimumFreeEnergy(s);
            foreach (bool relaxed in new[] { true, false })
            {
                var flat = PredictStructurePseudoknot(s, 3, 310.15, relaxed);
                var rec = PredictStructurePseudoknotRecursive(s, 3, 310.15, relaxed);
                flat.FreeEnergy.Should().BeLessThanOrEqualTo(mfe + 1e-9, $"'{s}' relaxed={relaxed}: knots only extend the space");
                rec.FreeEnergy.Should().BeLessThanOrEqualTo(flat.FreeEnergy + 1e-9, $"'{s}' relaxed={relaxed}");
                if (!rec.HasPseudoknot) AnyCrossing(rec.BasePairs.Select(p => P(p.Position1, p.Position2)).ToList()).Should().BeFalse();
                (rec.HasPseudoknot).Should().Be(AnyCrossing(rec.BasePairs.Select(p => P(p.Position1, p.Position2)).ToList()), $"'{s}'");
            }
            PredictStructurePseudoknot(s, 3, 310.15, true).FreeEnergy
                .Should().BeLessThanOrEqualTo(PredictStructurePseudoknot(s, 3, 310.15, false).FreeEnergy + 1e-9,
                    "relaxed helices (one 1-nt bulge allowed) enlarge the search space");
            PredictStructurePseudoknotRecursive(s, 3, 310.15, true).FreeEnergy
                .Should().BeLessThanOrEqualTo(PredictStructurePseudoknotRecursive(s, 3, 310.15, false).FreeEnergy + 1e-9);
        }
    }

    #endregion

    #region Temperature and energy consistency

    [Test]
    [CancelAfter(60_000)]
    public void Mfe_StructureEnergyEqualsEvaluatedEnergyAtAnyTemperature()
    {
        var rng = new Random(2212);
        foreach (double t in new[] { 273.15, 298.15, 310.15, 333.15, 363.15 })
        {
            for (int it = 0; it < 4; it++)
            {
                string s = RandomRna(rng, rng.Next(12, 40), 0.65);
                var m = CalculateMfeStructure(s, 3, t);
                m.FreeEnergy.Should().BeApproximately(CalculateMinimumFreeEnergy(s, 3, t), 1e-9);
                CalculateFreeEnergy(s, m.DotBracket, t).Should().BeApproximately(m.FreeEnergy, 1e-6, $"'{s}' at {t} K");
                PredictStructureMfe(s, 3, t).MinimumFreeEnergy.Should().BeApproximately(m.FreeEnergy, 1e-9);
            }
        }
    }

    [Test]
    [CancelAfter(60_000)]
    public void Mfe_RaisingTheTemperatureNeverStabilisesAFixedGcHairpin()
    {
        // Every folded structure's ΔG(T) = ΔH − T·ΔS has ΔS < 0 for helix formation, so the optimum rises with T.
        foreach (string s in new[] { "GGGGGAAAACCCCC", "GCGCGCGAAAGCGCGC", "GGGCGCAAAAGCGCCC" })
        {
            double prev = double.NegativeInfinity;
            foreach (double t in new[] { 273.15, 298.15, 310.15, 330.0, 360.0 })
            {
                double g = CalculateMinimumFreeEnergy(s, 3, t);
                g.Should().BeLessThanOrEqualTo(0 + 1e-9);
                g.Should().BeGreaterThanOrEqualTo(prev - 1e-9, $"'{s}' at {t} K");
                prev = g;
            }
        }
    }

    [Test]
    public void Mfe_HomopolymerIsZeroAtEveryTemperature_AndDefaultTemperatureIsBodyTemperature()
    {
        foreach (double t in new[] { 250.0, 310.15, 400.0 })
            foreach (char b in "ACGU")
                CalculateMinimumFreeEnergy(new string(b, 30), 3, t).Should().Be(0, $"poly-{b} at {t} K");
        const string s = "GGGCGCAAAAGCGCCC";
        CalculateMinimumFreeEnergy(s).Should().Be(CalculateMinimumFreeEnergy(s, 3, 310.15));
        CalculateFreeEnergy(s, "((((((....))))))").Should().Be(CalculateFreeEnergy(s, "((((((....))))))", 310.15));
    }

    [Test]
    [CancelAfter(60_000)]
    public void PartitionFunction_EnsembleEnergyAtMostMfe_AndPairProbabilitiesAreValid()
    {
        var rng = new Random(2213);
        foreach (double t in new[] { 283.15, 310.15, 343.15 })
        {
            string s = RandomRna(rng, 24, 0.65);
            var z = CalculatePartitionFunction(s, 3, t);
            z.EnsembleFreeEnergy.Should().BeLessThanOrEqualTo(CalculateMinimumFreeEnergy(s, 3, t) + 1e-6,
                "G_ensemble = −RT ln Z ≤ MFE");
            var mass = new double[s.Length];
            foreach (var kv in z.BasePairProbabilities)
            {
                kv.Value.Should().BeInRange(0, 1 + 1e-9);
                mass[kv.Key.I] += kv.Value; mass[kv.Key.J] += kv.Value;
            }
            for (int i = 0; i < s.Length; i++)
                (mass[i] + z.UnpairedProbabilities[i]).Should().BeApproximately(1.0, 1e-6, $"position {i} of '{s}' at {t} K");
        }
    }

    [Test]
    public void StructureProbability_DependsOnTemperatureOnlyThroughRT()
    {
        // P = exp((G_ens − G_struct)/RT): scaling (ΔG) and T together leaves P unchanged.
        double p1 = CalculateStructureProbability(-3.0, -4.0, 300.0);
        double p2 = CalculateStructureProbability(-6.0, -8.0, 600.0);
        p2.Should().BeApproximately(p1, 1e-12);
        CalculateStructureProbability(-4.0, -4.0, 310.15).Should().BeApproximately(1.0, 1e-12);
    }

    #endregion

    #region Loop energy

    [Test]
    public void LoopEnergy_LoopSumsDifferOnlyByTheSharedExteriorTerm()
    {
        // Two structures with the same outer pair (0,11) and the same exterior neighbours share the exterior-loop term, so
        // ΔG(structure) − Σ loop energies is the same constant for both: this ties CalculateLoopEnergy to CalculateFreeEnergy.
        const string s = "GGGGAAAACCCC";
        double s1 = CalculateFreeEnergy(s, "((((....))))")
            - (CalculateLoopEnergy(s, 0, 11, 1, 10) + CalculateLoopEnergy(s, 1, 10, 2, 9) + CalculateLoopEnergy(s, 2, 9, 3, 8) + CalculateLoopEnergy(s, 3, 8));
        double s2 = CalculateFreeEnergy(s, "(((......)))")
            - (CalculateLoopEnergy(s, 0, 11, 1, 10) + CalculateLoopEnergy(s, 1, 10, 2, 9) + CalculateLoopEnergy(s, 2, 9));
        s1.Should().BeApproximately(s2, 1e-9);

        // Same for a random sequence whose MFE helix is re-evaluated against a shortened inner helix.
        var rng = new Random(2214);
        int checkedCases = 0;
        for (int it = 0; it < 200 && checkedCases < 8; it++)
        {
            string r = RandomRna(rng, 12, 0.8);
            if (!CanPair(r[0], r[11]) || !CanPair(r[1], r[10]) || !CanPair(r[2], r[9]) || !CanPair(r[3], r[8])) continue;
            double a = CalculateFreeEnergy(r, "((((....))))")
                - (CalculateLoopEnergy(r, 0, 11, 1, 10) + CalculateLoopEnergy(r, 1, 10, 2, 9) + CalculateLoopEnergy(r, 2, 9, 3, 8) + CalculateLoopEnergy(r, 3, 8));
            double b = CalculateFreeEnergy(r, "(((......)))")
                - (CalculateLoopEnergy(r, 0, 11, 1, 10) + CalculateLoopEnergy(r, 1, 10, 2, 9) + CalculateLoopEnergy(r, 2, 9));
            a.Should().BeApproximately(b, 1e-9, $"'{r}'");
            checkedCases++;
        }
        checkedCases.Should().BeGreaterThan(0);
    }

    #endregion
}
