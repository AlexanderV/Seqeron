using static Seqeron.Genomics.Analysis.RnaSecondaryStructure;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for the B12 RNA APIs that the older RNA fuzz classes predate: windowed partition / unpaired
/// probabilities (RNAplfold-style), minimum pseudoknot layers, pseudoknot orders, strict dot-bracket parsing,
/// window MFE, region opening energy, loop energy, temperature parameters, cancellation and GenerateRandomRna.
/// Contract: random / garbage / degenerate input never crashes with an undocumented exception; probabilities are
/// finite and in [0,1]; a pre-cancelled token throws OperationCanceledException; invalid arguments throw only the
/// documented ArgumentException family. Lengths are modest so every test stays well under 2 s.
/// </summary>
[TestFixture]
[Category("Fuzzing")]
public class RnaB12ApiFuzzTests
{
    #region Helpers

    private const string Alphabet = "ACGUTacgutNnX-. ";

    private static string Garbage(Random rng, int maxLen, string alphabet = Alphabet)
    {
        int len = rng.Next(0, maxLen + 1);
        var c = new char[len];
        for (int i = 0; i < len; i++) c[i] = alphabet[rng.Next(alphabet.Length)];
        return new string(c);
    }

    private static string NewRna(Random rng, int len)
    {
        var c = new char[len];
        for (int i = 0; i < len; i++) c[i] = "ACGU"[rng.Next(4)];
        return new string(c);
    }

    private static CancellationToken Cancelled() => new(true);

    /// <summary>Random valid set of disjoint pairs (any crossing allowed) over [0,n).</summary>
    private static List<BasePair> RandomPairs(Random rng, int n, int maxPairs)
    {
        var positions = Enumerable.Range(0, n).OrderBy(_ => rng.Next()).ToList();
        var pairs = new List<BasePair>();
        for (int k = 0; k + 1 < positions.Count && pairs.Count < maxPairs; k += 2)
        {
            int a = Math.Min(positions[k], positions[k + 1]), b = Math.Max(positions[k], positions[k + 1]);
            pairs.Add(new BasePair(a, b, 'G', 'C', BasePairType.WatsonCrick));
        }
        return pairs;
    }

    private static void AssertProbability(double p, string because)
    {
        double.IsFinite(p).Should().BeTrue($"{because}: probability must be finite");
        p.Should().BeInRange(-1e-12, 1.0 + 1e-9, because);
    }

    /// <summary>NaN exactly where the region does not fit (u &gt; y+1, documented RNAplfold "NA"); a probability elsewhere.</summary>
    private static void AssertUnpairedTable(double[][] table, string because)
    {
        for (int y = 0; y < table.Length; y++)
            for (int u = 1; u <= table[y].Length; u++)
            {
                double p = table[y][u - 1];
                if (u > y + 1) double.IsNaN(p).Should().BeTrue($"{because}: region u={u} ending at {y} does not fit");
                else AssertProbability(p, $"{because}: y={y}, u={u}");
            }
    }

    #endregion

    #region Windowed partition / unpaired probabilities

    [Test]
    [CancelAfter(30_000)]
    public void WindowedPartition_GarbageSequences_NeverCrashAndProbabilitiesAreValid()
    {
        var rng = new Random(1201);
        for (int it = 0; it < 40; it++)
        {
            string s = Garbage(rng, 30);
            int w = rng.Next(2, 40), l = rng.Next(2, 40), u = rng.Next(0, w + 1);
            var r = CalculateWindowedPartition(s, w, l, u);
            r.UnpairedProbabilities.Length.Should().Be(s.Length, $"one row per position ('{s}')");
            AssertUnpairedTable(r.UnpairedProbabilities, $"'{s}' (W={w}, L={l}, u={u})");
            foreach (var kv in r.BasePairProbabilities)
            {
                AssertProbability(kv.Value, $"pair probability of '{s}'");
                kv.Key.I.Should().BeLessThan(kv.Key.J);
                kv.Key.J.Should().BeLessThan(s.Length);
            }
        }
    }

    [Test]
    public void WindowedPartition_InvalidArguments_ThrowDocumentedExceptions()
    {
        const string s = "GGGGAAAACCCC";
        ((Action)(() => CalculateWindowedPartition(null!, 10, 10, 5))).Should().Throw<ArgumentNullException>();
        foreach (int w in new[] { int.MinValue, -1, 0, 1 })
            ((Action)(() => CalculateWindowedPartition(s, w, 10, 1))).Should().Throw<ArgumentOutOfRangeException>($"W={w}");
        foreach (int l in new[] { int.MinValue, -1, 0, 1 })
            ((Action)(() => CalculateWindowedPartition(s, 10, l, 1))).Should().Throw<ArgumentOutOfRangeException>($"L={l}");
        foreach (int u in new[] { int.MinValue, -1, 11, int.MaxValue })
            ((Action)(() => CalculateWindowedPartition(s, 10, 10, u))).Should().Throw<ArgumentOutOfRangeException>($"u={u}");
        foreach (double t in new[] { 0.0, -1.0, double.NaN, double.PositiveInfinity, double.NegativeInfinity })
            ((Action)(() => CalculateWindowedPartition(s, 10, 10, 3, 3, t))).Should().Throw<ArgumentOutOfRangeException>($"T={t}");
        // The probability-only overload additionally requires u >= 1.
        ((Action)(() => CalculateWindowedUnpairedProbabilities(s, 10, 10, 0))).Should().Throw<ArgumentOutOfRangeException>();
    }

    [Test]
    public void WindowedPartition_EmptyAndTinySequences_AreWellDefined()
    {
        foreach (string s in new[] { "", "A", "GC", "GCA", "GGGG" })
        {
            var r = CalculateWindowedPartition(s, 8, 8, 2);
            r.UnpairedProbabilities.Length.Should().Be(s.Length, $"'{s}'");
            r.BasePairProbabilities.Should().BeEmpty($"'{s}' is too short to hold a pair");
            for (int y = 0; y < s.Length; y++)
                for (int u = 1; u <= r.UnpairedProbabilities[y].Length; u++)
                    if (u <= y + 1)
                        r.UnpairedProbabilities[y][u - 1].Should().BeApproximately(1.0, 1e-9, $"'{s}': no pair can form, so every region is unpaired");
        }
    }

    [Test]
    public void WindowedPartition_PreCancelledToken_ThrowsOperationCanceled()
    {
        string s = NewRna(new Random(7), 60);
        ((Action)(() => CalculateWindowedPartition(s, 30, 20, 5, cancellationToken: Cancelled())))
            .Should().Throw<OperationCanceledException>();
        ((Action)(() => CalculateWindowedUnpairedProbabilities(s, 30, 20, 5, cancellationToken: Cancelled())))
            .Should().Throw<OperationCanceledException>();
    }

    #endregion

    #region Region accessibility / opening energy

    [Test]
    [CancelAfter(30_000)]
    public void RegionOpeningEnergy_RandomWindows_AreNonNegativeAndConsistentWithProbability()
    {
        var rng = new Random(1202);
        for (int it = 0; it < 30; it++)
        {
            string s = NewRna(rng, rng.Next(8, 30));
            int len = rng.Next(1, Math.Min(10, s.Length) + 1);
            int end = rng.Next(len - 1, s.Length);
            double p = CalculateRegionUnpairedProbability(s, end, len);
            double g = CalculateRegionOpeningEnergy(s, end, len);
            AssertProbability(p, $"'{s}' end={end} len={len}");
            double.IsNaN(g).Should().BeFalse($"'{s}'");
            g.Should().BeGreaterThanOrEqualTo(-1e-9, "ΔG_open = −RT·ln P ≥ 0 because P ≤ 1");
            if (p > 1e-12 && double.IsFinite(g))
                Math.Exp(-g / (TurnerModelRt(310.15))).Should().BeApproximately(p, 1e-9);
        }
    }

    // RT in kcal/mol exactly as used by CalculateRegionOpeningEnergy (ViennaRNA GASCONST 1.98717 cal/(mol K)).
    private static double TurnerModelRt(double t) => 1.98717e-3 * t;

    [Test]
    public void RegionOpeningEnergy_InvalidArguments_ThrowDocumentedExceptions()
    {
        const string s = "GGGGAAAACCCC";
        ((Action)(() => CalculateRegionOpeningEnergy(s, 5, 0))).Should().Throw<ArgumentOutOfRangeException>();
        ((Action)(() => CalculateRegionOpeningEnergy(s, 5, -3))).Should().Throw<ArgumentOutOfRangeException>();
        ((Action)(() => CalculateRegionOpeningEnergy(s, 12, 1))).Should().Throw<ArgumentOutOfRangeException>();
        ((Action)(() => CalculateRegionOpeningEnergy(s, 2, 5))).Should().Throw<ArgumentOutOfRangeException>();
        ((Action)(() => CalculateRegionOpeningEnergy("", 0, 1))).Should().Throw<ArgumentOutOfRangeException>();
        ((Action)(() => CalculateRegionOpeningEnergy(s, 5, 2, 3, 0.0))).Should().Throw<ArgumentOutOfRangeException>();
        ((Action)(() => CalculateRegionOpeningEnergy(s, 5, 2, 3, double.NaN))).Should().Throw<ArgumentOutOfRangeException>();
    }

    [Test]
    public void RegionOpeningEnergy_PreCancelledToken_ThrowsOperationCanceled()
    {
        string s = NewRna(new Random(8), 40);
        ((Action)(() => CalculateRegionOpeningEnergy(s, 20, 5, cancellationToken: Cancelled())))
            .Should().Throw<OperationCanceledException>();
        ((Action)(() => CalculateRegionUnpairedProbability(s, 20, 5, cancellationToken: Cancelled())))
            .Should().Throw<OperationCanceledException>();
    }

    #endregion

    #region Window MFE

    [Test]
    [CancelAfter(30_000)]
    public void WindowMfe_GarbageSequences_NeverCrashAndEnergiesAreFinite()
    {
        var rng = new Random(1203);
        for (int it = 0; it < 30; it++)
        {
            string s = Garbage(rng, 40);
            int minW = rng.Next(1, 12), maxW = rng.Next(0, 16), step = rng.Next(1, 6);
            var windows = CalculateWindowMfe(s, minW, maxW, step).ToList();
            foreach (var w in windows)
            {
                double.IsFinite(w.FreeEnergy).Should().BeTrue($"'{s}' window {w.Start}+{w.Length}");
                w.FreeEnergy.Should().BeLessThanOrEqualTo(1e-9, "the open chain (0) is always available");
                w.Length.Should().BeInRange(minW, Math.Max(minW, maxW));
                w.Start.Should().BeGreaterThanOrEqualTo(0);
                w.End.Should().BeLessThan(s.Length);
                w.Start.Should().Be(w.Start / step * step, "starts advance by step");
            }
        }
    }

    [Test]
    public void WindowMfe_InvalidArguments_ThrowDocumentedExceptions()
    {
        const string s = "GGGGAAAACCCC";
        ((Action)(() => CalculateWindowMfe(s, 0, 5).ToList())).Should().Throw<ArgumentOutOfRangeException>();
        ((Action)(() => CalculateWindowMfe(s, -2, 5).ToList())).Should().Throw<ArgumentOutOfRangeException>();
        ((Action)(() => CalculateWindowMfe(s, 4, 8, 0).ToList())).Should().Throw<ArgumentOutOfRangeException>();
        ((Action)(() => CalculateWindowMfe(s, 4, 8, -1).ToList())).Should().Throw<ArgumentOutOfRangeException>();
        ((Action)(() => CalculateWindowMfe(s, 4, 8, 1, 3, -5.0).ToList())).Should().Throw<ArgumentOutOfRangeException>();
        CalculateWindowMfe("", 4, 8).Should().BeEmpty();
        CalculateWindowMfe(null!, 4, 8).Should().BeEmpty();
        CalculateWindowMfe(s, 20, 30).Should().BeEmpty("a sequence shorter than minWindow has no windows");
        CalculateWindowMfe(s, 8, 4).Should().BeEmpty("maxWindow below minWindow yields nothing");
    }

    [Test]
    public void WindowMfe_PreCancelledToken_ThrowsOperationCanceledOnEnumeration()
    {
        string s = NewRna(new Random(9), 50);
        ((Action)(() => CalculateWindowMfe(s, 10, 20, 1, 3, 310.15, Cancelled()).ToList()))
            .Should().Throw<OperationCanceledException>();
    }

    #endregion

    #region Pseudoknot layers / orders / dot-bracket

    [Test]
    [CancelAfter(30_000)]
    public void PseudoknotLayers_RandomPairSets_NeverCrashAndLayersAreValid()
    {
        var rng = new Random(1204);
        for (int it = 0; it < 40; it++)
        {
            int n = rng.Next(0, 40);
            var pairs = RandomPairs(rng, n, rng.Next(0, 12));
            var layers = AssignMinimumPseudoknotLayers(pairs);
            layers.Count.Should().Be(pairs.Count);
            int k = MinimumPseudoknotLayers(pairs);
            k.Should().Be(pairs.Count == 0 ? 0 : layers.Max() + 1);
            var orders = AssignPseudoknotOrders(pairs);
            orders.Count.Should().Be(pairs.Count);
            if (pairs.Count > 0) k.Should().BeLessThanOrEqualTo(orders.Max() + 1, "orders are an upper bound on the minimum");
        }
    }

    [Test]
    public void PseudoknotLayers_InvalidPairSets_ThrowDocumentedExceptions()
    {
        BasePair P(int a, int b) => new(a, b, 'G', 'C', BasePairType.WatsonCrick);
        ((Action)(() => MinimumPseudoknotLayers(null!))).Should().Throw<ArgumentNullException>();
        ((Action)(() => AssignMinimumPseudoknotLayers(null!))).Should().Throw<ArgumentNullException>();
        ((Action)(() => AssignPseudoknotOrders(null!))).Should().Throw<ArgumentNullException>();
        foreach (var bad in new[]
        {
            new List<BasePair> { P(3, 3) },
            new List<BasePair> { P(-1, 4) },
            new List<BasePair> { P(0, 5), P(5, 9) },
            new List<BasePair> { P(0, 5), P(0, 6) },
        })
        {
            ((Action)(() => MinimumPseudoknotLayers(bad))).Should().Throw<ArgumentException>();
            ((Action)(() => AssignMinimumPseudoknotLayers(bad))).Should().Throw<ArgumentException>();
            ((Action)(() => AssignPseudoknotOrders(bad))).Should().Throw<ArgumentException>();
            ((Action)(() => ToDotBracketByPseudoknotOrder(12, bad))).Should().Throw<ArgumentException>();
        }
        MinimumPseudoknotLayers(new List<BasePair>()).Should().Be(0);
        AssignMinimumPseudoknotLayers(new List<BasePair>()).Should().BeEmpty();
        AssignPseudoknotOrders(new List<BasePair>()).Should().BeEmpty();
    }

    [Test]
    public void PseudoknotLayers_PreCancelledToken_ThrowsOperationCanceled()
    {
        var rng = new Random(10);
        var pairs = RandomPairs(rng, 40, 12);
        ((Action)(() => MinimumPseudoknotLayers(pairs, Cancelled()))).Should().Throw<OperationCanceledException>();
        ((Action)(() => AssignMinimumPseudoknotLayers(pairs, Cancelled()))).Should().Throw<OperationCanceledException>();
    }

    [Test]
    public void ToDotBracket_InvalidInput_ThrowsDocumentedExceptions()
    {
        ((Action)(() => ToDotBracket(-1, new List<(int, int)>()))).Should().Throw<ArgumentOutOfRangeException>();
        ((Action)(() => ToDotBracket(5, null!))).Should().Throw<ArgumentNullException>();
        ((Action)(() => ToDotBracket(5, new[] { (2, 2) }))).Should().Throw<ArgumentException>();
        ((Action)(() => ToDotBracket(5, new[] { (0, 5) }))).Should().Throw<ArgumentException>();
        ((Action)(() => ToDotBracket(5, new[] { (-1, 3) }))).Should().Throw<ArgumentException>();
        ((Action)(() => ToDotBracket(8, new[] { (0, 5), (5, 7) }))).Should().Throw<ArgumentException>();
        ToDotBracket(0, new List<(int, int)>()).Should().BeEmpty();
        ToDotBracket(4, new List<(int, int)>()).Should().Be("....");
    }

    [Test]
    public void DotBracketParsing_RandomStrings_StrictNeverThrowsOtherThanArgumentException()
    {
        var rng = new Random(1205);
        const string alpha = "()[]{}<>AaBbZz.-_ xyz0\t";
        for (int it = 0; it < 300; it++)
        {
            string db = Garbage(rng, 24, alpha);
            bool ok = TryParseDotBracket(db, out var pairs);
            ok.Should().Be(ValidateDotBracket(db), $"TryParse == Validate for '{db}'");
            if (ok)
            {
                ParseDotBracketStrict(db).Should().Equal(pairs, $"'{db}'");
                pairs.Should().Equal(ParseDotBracket(db), $"strict == lenient on balanced input '{db}'");
            }
            else
            {
                pairs.Should().BeEmpty($"failed parse leaves no pairs for '{db}'");
                ((Action)(() => ParseDotBracketStrict(db))).Should().Throw<ArgumentException>($"'{db}'");
            }
            ParseDotBracket(db).ToList(); // lenient parse never throws
        }
        TryParseDotBracket(null, out var none).Should().BeTrue();
        none.Should().BeEmpty();
        ParseDotBracketStrict("").Should().BeEmpty();
        ParseDotBracketStrict(null).Should().BeEmpty();
    }

    #endregion

    #region Pseudoknot prediction

    [Test]
    [CancelAfter(60_000)]
    public void PredictStructurePseudoknot_GarbageAndOptions_NeverCrashAndStayWellFormed()
    {
        var rng = new Random(1206);
        for (int it = 0; it < 12; it++)
        {
            string s = Garbage(rng, 28);
            foreach (bool relaxed in new[] { true, false })
            foreach (bool recursive in new[] { false, true })
            {
                var r = recursive
                    ? PredictStructurePseudoknotRecursive(s, 3, 310.15, relaxed)
                    : PredictStructurePseudoknot(s, 3, 310.15, relaxed);
                double.IsFinite(r.FreeEnergy).Should().BeTrue($"'{s}'");
                r.FreeEnergy.Should().BeLessThanOrEqualTo(1e-9);
                r.DotBracket.Length.Should().Be(r.Sequence.Length);
                var parsed = ParseDotBracket(r.DotBracket).Select(p => (p.Position1, p.Position2)).OrderBy(p => p).ToList();
                parsed.Should().Equal(r.BasePairs.Select(p => (Math.Min(p.Position1, p.Position2), Math.Max(p.Position1, p.Position2))).OrderBy(p => p),
                    $"dot-bracket round-trips the pair list for '{s}'");
            }
        }
    }

    [Test]
    public void PredictStructurePseudoknot_InvalidTemperatureAndPreCancelled_ThrowDocumentedExceptions()
    {
        const string s = "GGGGCCCCAAAAGGGGCCCC";
        foreach (double t in new[] { 0.0, -10.0, double.NaN, double.PositiveInfinity })
        {
            ((Action)(() => PredictStructurePseudoknot(s, 3, t))).Should().Throw<ArgumentOutOfRangeException>($"T={t}");
            ((Action)(() => PredictStructurePseudoknotRecursive(s, 3, t))).Should().Throw<ArgumentOutOfRangeException>($"T={t}");
        }
        ((Action)(() => PredictStructurePseudoknot(s, 3, 310.15, true, Cancelled()))).Should().Throw<OperationCanceledException>();
        ((Action)(() => PredictStructurePseudoknotRecursive(s, 3, 310.15, false, Cancelled()))).Should().Throw<OperationCanceledException>();
    }

    #endregion

    #region Loop energy, temperature, MFE cancellation, FindStemLoops

    [Test]
    public void CalculateLoopEnergy_InvalidArguments_ThrowDocumentedExceptions()
    {
        const string s = "GGGAAAACCC";
        ((Action)(() => CalculateLoopEnergy(null!, 0, 9))).Should().Throw<ArgumentNullException>();
        ((Action)(() => CalculateLoopEnergy(s, -1, 9))).Should().Throw<ArgumentOutOfRangeException>();
        ((Action)(() => CalculateLoopEnergy(s, 5, 5))).Should().Throw<ArgumentOutOfRangeException>();
        ((Action)(() => CalculateLoopEnergy(s, 0, 10))).Should().Throw<ArgumentOutOfRangeException>();
        ((Action)(() => CalculateLoopEnergy(s, 0, 9, 1, -1))).Should().Throw<ArgumentOutOfRangeException>();
        ((Action)(() => CalculateLoopEnergy(s, 0, 9, 3, 2))).Should().Throw<ArgumentOutOfRangeException>();
        ((Action)(() => CalculateLoopEnergy(s, 0, 9, 0, 8))).Should().Throw<ArgumentOutOfRangeException>();
        ((Action)(() => CalculateLoopEnergy(s, 0, 9, 1, 9))).Should().Throw<ArgumentOutOfRangeException>();
    }

    [Test]
    public void CalculateLoopEnergy_NonCanonicalPairs_ThrowArgumentException()
    {
        ((Action)(() => CalculateLoopEnergy("AAAAAAAAAA", 0, 9))).Should().Throw<ArgumentException>();
        ((Action)(() => CalculateLoopEnergy("GGGAAAACCC", 0, 9, 1, 7))).Should().NotThrow("(1,7)=G·C is canonical");
        ((Action)(() => CalculateLoopEnergy("GGAAAAAACC", 0, 9, 2, 7))).Should().Throw<ArgumentException>("(2,7)=A·A cannot pair");
        ((Action)(() => CalculateLoopEnergy("GGGAAAACCC", 0, 9, temperature: 0.0))).Should().Throw<ArgumentOutOfRangeException>();
    }

    [Test]
    [CancelAfter(30_000)]
    public void CalculateLoopEnergy_RandomCanonicalLoops_AreFinite()
    {
        var rng = new Random(1207);
        int evaluated = 0;
        for (int it = 0; it < 400 && evaluated < 80; it++)
        {
            string s = NewRna(rng, rng.Next(8, 24));
            int i = rng.Next(0, s.Length - 6), j = rng.Next(i + 5, s.Length);
            if (!CanPair(s[i], s[j])) continue;
            double hp = CalculateLoopEnergy(s, i, j);
            double.IsFinite(hp).Should().BeTrue($"hairpin of '{s}' ({i},{j})");
            int p = rng.Next(i + 1, j - 3), q = rng.Next(p + 1, j);
            if (q <= p || !CanPair(s[p], s[q])) { evaluated++; continue; }
            double.IsFinite(CalculateLoopEnergy(s, i, j, p, q)).Should().BeTrue($"interior loop of '{s}' ({i},{j},{p},{q})");
            evaluated++;
        }
        evaluated.Should().BeGreaterThan(20);
    }

    [Test]
    [CancelAfter(30_000)]
    public void Mfe_TemperatureFuzz_FiniteNonPositiveAndInvalidRejected()
    {
        var rng = new Random(1208);
        for (int it = 0; it < 25; it++)
        {
            string s = NewRna(rng, rng.Next(0, 40));
            double t = 200 + rng.NextDouble() * 200; // 200–400 K
            double g = CalculateMinimumFreeEnergy(s, 3, t);
            double.IsFinite(g).Should().BeTrue($"'{s}' at {t} K");
            g.Should().BeLessThanOrEqualTo(1e-9);
            CalculateMfeStructure(s, 3, t).FreeEnergy.Should().BeApproximately(g, 1e-9, $"'{s}' at {t} K");
        }
        foreach (double t in new[] { 0.0, -273.15, double.NaN, double.PositiveInfinity, double.NegativeInfinity })
        {
            ((Action)(() => CalculateMinimumFreeEnergy("GGGGAAAACCCC", 3, t))).Should().Throw<ArgumentOutOfRangeException>($"T={t}");
            ((Action)(() => CalculateMfeStructure("GGGGAAAACCCC", 3, t))).Should().Throw<ArgumentOutOfRangeException>($"T={t}");
            ((Action)(() => CalculateFreeEnergy("GGGGAAAACCCC", "((((....))))", t))).Should().Throw<ArgumentOutOfRangeException>($"T={t}");
            ((Action)(() => CalculatePartitionFunction("GGGGAAAACCCC", 3, t))).Should().Throw<ArgumentOutOfRangeException>($"T={t}");
        }
    }

    [Test]
    public void MfeAndPartition_PreCancelledToken_ThrowOperationCanceled()
    {
        string s = NewRna(new Random(11), 60);
        ((Action)(() => CalculateMinimumFreeEnergy(s, 3, 310.15, Cancelled()))).Should().Throw<OperationCanceledException>();
        ((Action)(() => CalculateMfeStructure(s, 3, 310.15, Cancelled()))).Should().Throw<OperationCanceledException>();
        ((Action)(() => PredictStructureMfe(s, 3, 310.15, Cancelled()))).Should().Throw<OperationCanceledException>();
        ((Action)(() => CalculatePartitionFunction(s, 3, 310.15, Cancelled()))).Should().Throw<OperationCanceledException>();
        ((Action)(() => CalculateUnpairedProbabilities(s, 3, 310.15, Cancelled()))).Should().Throw<OperationCanceledException>();
    }

    [Test]
    [CancelAfter(30_000)]
    public void FindStemLoops_MaxInternalLoopSize_RandomInputsNeverCrashAndNegativeRejected()
    {
        var rng = new Random(1209);
        for (int it = 0; it < 25; it++)
        {
            string s = Garbage(rng, 40);
            int m = rng.Next(0, 8);
            var loops = FindStemLoops(s, 3, 3, 20, true, m).ToList();
            foreach (var sl in loops)
            {
                sl.Stem.Start5Prime.Should().BeGreaterThanOrEqualTo(0);
                double.IsFinite(sl.TotalFreeEnergy).Should().BeTrue($"'{s}' maxInternalLoopSize={m}");
            }
        }
        ((Action)(() => FindStemLoops("GGGGAAAACCCC", 3, 3, 20, true, -1).ToList())).Should().Throw<ArgumentOutOfRangeException>();
    }

    #endregion

    #region GenerateRandomRna

    [Test]
    public void GenerateRandomRna_GcContentValidation_RejectsOutOfRangeAndNaN()
    {
        foreach (double gc in new[] { -0.0001, 1.0001, 2.0, -1.0, double.NaN, double.PositiveInfinity, double.NegativeInfinity })
        {
            ((Action)(() => GenerateRandomRna(10, gc))).Should().Throw<ArgumentOutOfRangeException>($"gc={gc}");
            ((Action)(() => GenerateRandomRna(10, new Random(1), gc))).Should().Throw<ArgumentOutOfRangeException>($"gc={gc}");
        }
        ((Action)(() => GenerateRandomRna(10, null!, 0.5))).Should().Throw<ArgumentNullException>();
        ((Action)(() => GenerateRandomRna(-1, 0.5))).Should().Throw<ArgumentOutOfRangeException>();
    }

    [Test]
    public void GenerateRandomRna_BoundaryGcContent_ProducesPureStrata()
    {
        var rng = new Random(1210);
        GenerateRandomRna(200, rng, 0.0).Should().MatchRegex("^[AU]{200}$");
        GenerateRandomRna(200, rng, 1.0).Should().MatchRegex("^[GC]{200}$");
        GenerateRandomRna(0, rng, 0.5).Should().BeEmpty();
        GenerateRandomRna(500, rng, 0.37).Should().MatchRegex("^[ACGU]{500}$");
    }

    #endregion
}
