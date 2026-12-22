// RNA-ACCESS-001 (F28 closed) — windowed (local) RNAplfold semantics: pair probabilities and the probability that a
//   u-nucleotide region is unpaired, AVERAGED over all windows of size W that contain it, pairs spanning <= L
//   (Bernhart, Hofacker, Stadler 2006, Bioinformatics 22:614; ViennaRNA 2.7.2 partfunc/pf_window.c).
// Evidence: docs/Evidence/RNA-ACCESS-001-Evidence.md
// TestSpec: tests/TestSpecs/RNA-ACCESS-001.md
// Oracles: (1) ViennaRNA 2.7.2 RNA.pfl_fold_up(seq, u, W, L) / RNA.pfl_fold(seq, W, L, 0) with the NNDB-precision parameter file
//          (RNA.params_load; global temperature for 20/60 C); the locked values below equal the oracle to <= 1e-3 absolute
//          (240 random sequences of 40-300 nt, W in {10,20,30,50,80}, L in {8,15,30,50,W}, u in {1,2,4,7,14,30}, 37/20/60 C:
//          max |dP| 0.0066 unpaired and 0.0067 pair probability, both at the 3' sequence end = ViennaRNA's SMOOTH() end-dangle quirk,
//          220/240 sequences <= 1e-4). (2) The definition itself: for every window the exhaustive enumeration of all pseudoknot-free
//          structures (pairs inside the window, span <= L, hairpin >= minLoop) scored with CalculateFreeEnergy on the window plus two
//          real flanking nucleotides per side, averaged over the windows containing the region (agreement 1e-9). (3) ViennaRNA hard-constraint ratios
//          per window on the same definition (RNA.fold_compound on window + flanks, hc_add_up), mean over windows: equals pfl_fold_up to 6 digits.

using static Seqeron.Genomics.Analysis.RnaSecondaryStructure;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class RnaSecondaryStructure_WindowedAccessibility_Tests
{
    private static double Rt(double kelvin) => 1.98717 * kelvin / 1000.0;

    // F28 repro sequence (60 nt, no repeated neighbours) and the other oracle sequences (fixed seeds).
    private const string S0 = "GUCUGUGAGAUACAGCAGUAUACUAGCAGACAUGCACACACACGCAUGUACUAGCAGCAC";
    private const string S1 = "CGCACUCUCUACUGUACUGUACGAUAUCGCGCUGCACAGCUGUGA";
    private const string S2 = "CGAUAUGUAGCUAUACAUAUCAUCACGCAUAUCAUGAGUCAUCUAGCUAUACAGCUCAGAUACGUGUGCU";
    private const string S3 = "AUGACAGACAGAGUGCGUGAGCACAUGCGUCAUAUGUCGCGUGUAGAUGAGAGUACAGCAGUGCAGCUGC";
    private const string S4 = "AGCACAGCGUAUAGCGCACGAUAGUGUGAUCUGCGCACAUCGAGAUAGUGCAUAUACGCGCACUCACUGUGCAGUCUAGACGCGAGUAGC";
    private const string S5 = "UGCGUCAGUGACGUACAGUAGUACAGCUACACGCAGCGCGAGUAGAUAGCAGAUAUCGCGAUCAUGUCAUCGCAUGACUAGUACUGUACU";
    private const string S6 = "GACUGAUGUAUCGCACGCGUGAGAUAGUAGAUGUAUCACGAGACACUGUACUGAGACUAUGUCACGUCAGUGACGUACUGUAGUAUAGAUGCGCUAGACAUCGCACUCAC";
    private const string S7 = "GCAGUCGUCUCAUGUACAUGAGUGAUGUCAUAUCAGCAUGAUAUCGCAUGUAGCGUGCAGUGCGACUGUCUGUGAUGUCGAUGUAGACUGUACUAUCGCAUCUCUAUGUCUGCGUCUCUCACACUGAUAC";
    private const string S8 = "CAGUCGAUGACAUGCAGAGCGAUGAGUGAGAGCGCUAUAUGCGUAGUGUGCGUGAUGACGCGCACGCUGCUAGUAGACAGUAGUCGUCGCUGUAGUAUAU";

    // (sequence, W, L, Celsius, 0-based region end y, region length u, ViennaRNA RNA.pfl_fold_up(seq, U, W, L)[y + 1][u])
    private static readonly (string Seq, int W, int L, double Celsius, int End, int Len, double P)[] ViennaCases =
    {
        (S0, 30, 15, 37, 7, 4, 0.373571),
        (S0, 30, 15, 37, 27, 1, 0.352246),
        (S0, 30, 15, 37, 40, 2, 0.882107),
        (S0, 30, 15, 37, 43, 4, 0.522109),
        (S0, 30, 15, 37, 54, 1, 0.301027),
        (S0, 30, 30, 37, 11, 2, 0.111723),
        (S0, 30, 30, 37, 30, 2, 0.527812),
        (S0, 30, 30, 37, 45, 4, 0.066615),
        (S0, 30, 30, 37, 49, 2, 0.117874),
        (S0, 30, 30, 37, 52, 1, 0.955602),
        (S0, 20, 10, 37, 8, 3, 0.866497),
        (S0, 20, 10, 37, 9, 7, 0.764680),
        (S0, 20, 10, 37, 49, 7, 0.506554),
        (S0, 20, 10, 37, 50, 7, 0.500146),
        (S0, 20, 10, 37, 55, 7, 0.557953),
        (S1, 20, 15, 37, 10, 2, 0.439736),
        (S1, 20, 15, 37, 14, 1, 0.794764),
        (S1, 20, 15, 37, 18, 2, 0.450616),
        (S1, 20, 15, 37, 27, 2, 0.682841),
        (S1, 20, 15, 37, 29, 1, 0.677808),
        (S2, 50, 30, 37, 17, 3, 0.487405),
        (S2, 50, 30, 37, 28, 7, 0.400361),
        (S2, 50, 30, 37, 34, 3, 0.481855),
        (S2, 50, 30, 37, 42, 3, 0.352666),
        (S2, 50, 30, 37, 49, 3, 0.276643),
        (S3, 30, 15, 60, 15, 7, 0.032611),
        (S3, 30, 15, 60, 38, 7, 0.471865),
        (S3, 30, 15, 60, 47, 1, 0.879518),
        (S3, 30, 15, 60, 57, 1, 0.859325),
        (S3, 30, 15, 60, 62, 7, 0.412823),
        (S4, 80, 40, 37, 19, 1, 0.911942),
        (S4, 80, 40, 37, 26, 1, 0.032197),
        (S4, 80, 40, 37, 46, 7, 0.137189),
        (S4, 80, 40, 37, 76, 1, 0.800764),
        (S4, 80, 40, 37, 81, 7, 0.365236),
        (S5, 80, 40, 20, 22, 1, 0.128347),
        (S5, 80, 40, 20, 25, 1, 0.713909),
        (S5, 80, 40, 20, 35, 1, 0.955813),
        (S5, 80, 40, 20, 53, 7, 0.128872),
        (S5, 80, 40, 20, 59, 1, 0.192922),
        (S6, 50, 50, 37, 45, 1, 0.580333),
        (S6, 50, 50, 37, 50, 1, 0.256518),
        (S6, 50, 50, 37, 54, 15, 0.025146),
        (S6, 50, 50, 37, 72, 1, 0.058871),
        (S6, 50, 50, 37, 74, 1, 0.063460),
        (S7, 80, 15, 37, 31, 1, 0.122705),
        (S7, 80, 15, 37, 55, 2, 0.216308),
        (S7, 80, 15, 37, 74, 4, 0.776873),
        (S7, 80, 15, 37, 91, 4, 0.695876),
        (S7, 80, 15, 37, 120, 1, 0.890590),
        (S8, 10, 10, 37, 7, 1, 0.974062),
        (S8, 10, 10, 37, 10, 1, 0.843384),
        (S8, 10, 10, 37, 42, 1, 0.925896),
        (S8, 10, 10, 37, 75, 1, 0.875180),
        (S8, 10, 10, 37, 88, 1, 0.943714),
        // F28: a mean over independent window folds does NOT give these (0.2016 / 0.3287 / 0.2934 respectively)
        (S0, 30, 15, 37, 57, 4, 0.136402),
        (S0, 30, 15, 37, 30, 4, 0.321547),
        (S0, 30, 15, 37, 10, 4, 0.286157),
    };

    public static IEnumerable<TestCaseData> ViennaData => ViennaCases.Select(c =>
        new TestCaseData(c.Seq, c.W, c.L, c.Celsius, c.End, c.Len, c.P)
            .SetName($"Vienna_{c.Seq.Length}nt_W{c.W}_L{c.L}_{c.Celsius:0}C_end{c.End}_u{c.Len}"));

    // Agreement is 0.001 absolute on the selected cells (SMOOTH() of ViennaRNA's pf at the sequence ends and the
    // parameter-file rounding account for the residual; the worst of 240 random sequences is 0.0066, see header).
    [TestCaseSource(nameof(ViennaData))]
    public void CalculateWindowedUnpairedProbabilities_MatchesViennaRnaPflFoldUp(string seq, int w, int l, double celsius, int end, int len, double expected)
    {
        double[][] pu = CalculateWindowedUnpairedProbabilities(seq, w, l, Math.Max(len, 4), temperature: celsius + 273.15);
        Assert.That(pu[end][len - 1], Is.EqualTo(expected).Within(Math.Max(0.0015, 0.02 * expected)),
            $"P({len} nt ending at {end} unpaired), W={w} L={l}, {celsius} C");
    }

    // F28: the local average is not the mean over independent window folds (the loops of a window are shared with its
    // neighbours and the pair probabilities are averaged with window counts that differ per pair / region).
    [Test]
    public void F28_WindowedAverage_DiffersFromMeanOverIndependentWindowFolds()
    {
        const int w = 30, l = 15, u = 4;
        double[][] pu = CalculateWindowedUnpairedProbabilities(S0, w, l, u);
        // (end, mean over the windows of the whole-window ensemble Z_open/Z computed on the window alone, ViennaRNA plfold value)
        foreach (var (end, meanOfWindowFolds, plfold) in new[] { (57, 0.2016, 0.1364), (30, 0.3287, 0.3215), (10, 0.2934, 0.2862) })
        {
            Assert.That(pu[end][u - 1], Is.EqualTo(plfold).Within(0.0015), $"end {end}");
            Assert.That(Math.Abs(pu[end][u - 1] - meanOfWindowFolds), Is.GreaterThan(0.007), $"end {end} is not the mean over windows");
        }
    }

    // ------------------------------------------------------------------ pair probabilities (RNA.pfl_fold, probability_correction)
    private static readonly (string Seq, int W, int L, int I, int J, double P)[] ViennaPairs =
    {
        (S0, 30, 15, 25, 34, 0.910837), (S0, 30, 15, 26, 33, 0.838422), (S0, 30, 15, 27, 32, 0.722653),
        (S0, 30, 15, 43, 57, 0.643780), (S0, 30, 15, 2, 14, 0.621473), (S0, 30, 15, 3, 13, 0.620694),
        (S4, 80, 40, 16, 25, 0.895811), (S4, 80, 40, 8, 33, 0.751432),
        (S6, 50, 50, 49, 83, 0.945484), (S6, 50, 50, 60, 73, 0.934007),
    };

    public static IEnumerable<TestCaseData> ViennaPairData => ViennaPairs.Select(c =>
        new TestCaseData(c.Seq, c.W, c.L, c.I, c.J, c.P).SetName($"ViennaPair_{c.Seq.Length}nt_W{c.W}_L{c.L}_{c.I}_{c.J}"));

    [TestCaseSource(nameof(ViennaPairData))]
    public void CalculateWindowedPartition_PairProbabilities_MatchViennaRnaPflFold(string seq, int w, int l, int i, int j, double expected)
    {
        var r = CalculateWindowedPartition(seq, w, l, 1);
        Assert.That(r.BasePairProbabilities.TryGetValue((i, j), out double p), Is.True, $"pair ({i},{j}) listed");
        Assert.That(p, Is.EqualTo(expected).Within(0.001));
    }

    private static (int I, int J, double P) TopPair(string seq, int w, int l) => (seq, w, l) switch
    {
        (S0, 30, 15) => (25, 34, 0.910837),
        (S4, 80, 40) => (16, 25, 0.895811),
        (S6, 50, 20) => (60, 73, 0.997474),
        _ => throw new ArgumentException("no oracle value"),
    };

    [TestCase(S0, 30, 15)]
    [TestCase(S4, 80, 40)]
    [TestCase(S6, 50, 20)]
    public void CalculateWindowedPartition_Pairs_RespectSpanLimitAndProbabilityRange(string seq, int w, int l)
    {
        var r = CalculateWindowedPartition(seq, w, l, 3);
        Assert.Multiple(() =>
        {
            // Strongest pair = ViennaRNA 2.7.2 RNA.pfl_fold(seq, W, L, 0) argmax (NNDB-precision file), to the file's 1e-3 oracle tolerance.
            var top = r.BasePairProbabilities.OrderByDescending(kv => kv.Value).First();
            var (ti, tj, tp) = TopPair(seq, w, l);
            Assert.That(top.Key, Is.EqualTo((ti, tj)));
            Assert.That(top.Value, Is.EqualTo(tp).Within(0.001));
            foreach (var ((i, j), p) in r.BasePairProbabilities)
            {
                Assert.That(j - i + 1, Is.LessThanOrEqualTo(l), $"span of ({i},{j})");
                Assert.That(j - i - 1, Is.GreaterThanOrEqualTo(3), $"hairpin of ({i},{j})");
                Assert.That(p, Is.InRange(0.0, 1.0), $"P({i},{j})");
                Assert.That(CanPair(seq[i], seq[j]), Is.True, $"({i},{j}) is a canonical/wobble pair");
            }
        });
    }

    // ------------------------------------------------------------------ W = L = n is the whole-sequence ensemble
    [TestCase(S0, 37.0)]
    [TestCase(S1, 37.0)]
    [TestCase(S2, 20.0)]
    [TestCase(S3, 60.0)]
    public void CalculateWindowedPartition_WholeSequenceWindow_EqualsGlobalEngine(string seq, double celsius)
    {
        double kelvin = celsius + 273.15;
        int n = seq.Length;
        var r = CalculateWindowedPartition(seq, n, n, 14, temperature: kelvin);
        var g = CalculatePartitionFunction(seq, temperature: kelvin);
        Assert.Multiple(() =>
        {
            Assert.That(r.WindowSize, Is.EqualTo(n));
            Assert.That(r.MaxBasePairSpan, Is.EqualTo(n));
            for (int y = 0; y < n; y++)
            {
                Assert.That(r.UnpairedProbabilities[y][0], Is.EqualTo(g.UnpairedProbabilities[y]).Within(1e-9), $"u=1 @ {y}");
            }
            foreach (var ((i, j), p) in g.BasePairProbabilities)
                Assert.That(r.BasePairProbabilities.GetValueOrDefault((i, j)), Is.EqualTo(p).Within(1e-9), $"P({i},{j})");
            Assert.That(r.BasePairProbabilities.Count, Is.EqualTo(g.BasePairProbabilities.Count));
        });
    }

    [TestCase(S0, 37.0)]
    [TestCase(S2, 20.0)]
    [TestCase(S3, 60.0)]
    public void CalculateWindowedUnpairedProbabilities_WholeSequenceWindow_EqualsCalculateRegionUnpairedProbability(string seq, double celsius)
    {
        double kelvin = celsius + 273.15;
        int n = seq.Length;
        double[][] pu = CalculateWindowedUnpairedProbabilities(seq, n, n, 14, temperature: kelvin);
        Assert.Multiple(() =>
        {
            for (int y = 0; y < n; y++)
                for (int u = 1; u <= 14; u++)
                {
                    if (u > y + 1) { Assert.That(double.IsNaN(pu[y][u - 1]), $"u={u} does not fit before position {y}"); continue; }
                    double expected = CalculateRegionUnpairedProbability(seq, y, u, temperature: kelvin);
                    Assert.That(pu[y][u - 1], Is.EqualTo(expected).Within(1e-9), $"u={u} @ {y}");
                }
        });
    }

    // ------------------------------------------------------------------ exhaustive-enumeration oracle (the definition itself)
    private static IEnumerable<List<(int, int)>> WindowStructures(string seq, int i, int j, int minLoop, int maxSpan)
    {
        // all pseudoknot-free structures on positions i..j-1 (j exclusive) with pair spans <= maxSpan
        if (i >= j) { yield return new List<(int, int)>(); yield break; }
        foreach (var s in WindowStructures(seq, i + 1, j, minLoop, maxSpan)) yield return s;
        for (int k = i + minLoop + 1; k < j && k - i + 1 <= maxSpan; k++)
        {
            if (!CanPair(seq[i], seq[k])) continue;
            foreach (var inner in WindowStructures(seq, i + 1, k, minLoop, maxSpan))
                foreach (var rest in WindowStructures(seq, k + 1, j, minLoop, maxSpan))
                {
                    var l = new List<(int, int)> { (i, k) };
                    l.AddRange(inner);
                    l.AddRange(rest);
                    yield return l;
                }
        }
    }

    // Mean over the windows containing the region of Z_open(window)/Z(window); window ensembles are scored on the window plus two
    // real flanking nucleotides on each side, all unpaired (the stems of a window dangle onto the neighbours in the sequence, as in
    // ViennaRNA's q_local, and the NNDB special-GU-closure hairpin bonus reads the two nucleotides 5' of its closing pair, which can
    // lie outside the window: loops are scored on the whole sequence in RNAplfold).
    private static (double[,] Unpaired, Dictionary<(int, int), double> Pairs) EnumeratedWindowed(
        string seq, int w, int l, int maxU, double kelvin, int minLoop)
    {
        int n = seq.Length;
        w = Math.Min(w, n);
        l = Math.Min(l, w);
        double rt = Rt(kelvin);
        var unpaired = new double[n, maxU + 1];
        var unpairedWindows = new int[n, maxU + 1];
        var pairSum = new Dictionary<(int, int), double>();
        var pairWindows = new Dictionary<(int, int), int>();
        for (int a = 0; a + w <= n; a++)
        {
            int b = a + w - 1, lo = Math.Max(0, a - 2), hi = Math.Min(n - 1, b + 2);
            string ext = seq.Substring(lo, hi - lo + 1);
            var all = new List<(List<(int, int)> S, double E)>();
            foreach (var s in WindowStructures(seq, a, b + 1, minLoop, l))
            {
                var db = new char[ext.Length];
                Array.Fill(db, '.');
                foreach (var (x, y) in s) { db[x - lo] = '('; db[y - lo] = ')'; }
                all.Add((s, CalculateFreeEnergy(ext, new string(db), kelvin)));
            }
            double emin = all.Min(e => e.E), z = 0;
            var weights = all.Select(e => Math.Exp(-(e.E - emin) / rt)).ToArray();
            z = weights.Sum();
            for (int y = a; y <= b; y++)
                for (int u = 1; u <= maxU && y - u + 1 >= a; u++)
                {
                    int x = y - u + 1;
                    double zOpen = 0;
                    for (int k = 0; k < all.Count; k++)
                        if (all[k].S.All(p => (p.Item1 < x || p.Item1 > y) && (p.Item2 < x || p.Item2 > y))) zOpen += weights[k];
                    unpaired[y, u] += zOpen / z;
                    unpairedWindows[y, u]++;
                }
            for (int k = 0; k < all.Count; k++)
                foreach (var p in all[k].S)
                {
                    pairSum[p] = pairSum.GetValueOrDefault(p) + weights[k] / z;
                }
            var inWindow = new HashSet<(int, int)>();
            for (int i = a; i <= b; i++)
                for (int j = i + minLoop + 1; j <= b && j - i + 1 <= l; j++)
                    pairWindows[(i, j)] = pairWindows.GetValueOrDefault((i, j)) + 1;
        }
        for (int y = 0; y < n; y++)
            for (int u = 1; u <= maxU; u++)
                if (unpairedWindows[y, u] > 0) unpaired[y, u] /= unpairedWindows[y, u];
        var pairs = pairSum.ToDictionary(kv => kv.Key, kv => kv.Value / pairWindows[kv.Key]);
        return (unpaired, pairs);
    }

    public static IEnumerable<TestCaseData> EnumerationData()
    {
        var rng = new Random(20260926);
        var cases = new List<(string Seq, int W, int L)>
        {
            ("GGGAAACCCUUGGGAAACCC", 10, 8),
            ("GGGGAAAACCCCUUUUGGGG", 12, 12),
            ("GGCCGAAAGGCCAUGGCCGAAAGGCC", 9, 6),
        };
        for (int k = 0; k < 8; k++)
        {
            int n = rng.Next(13, 19);
            int w = rng.Next(7, 12);
            cases.Add((new string(Enumerable.Range(0, n).Select(_ => "ACGU"[rng.Next(4)]).ToArray()), w, rng.Next(6, w + 1)));
        }
        foreach (var (seq, w, l) in cases)
            foreach (var (kelvin, minLoop) in new[] { (310.15, 3), (293.15, 3), (333.15, 3), (310.15, 5) })
                yield return new TestCaseData(seq, w, l, kelvin, minLoop).SetName($"Enumeration_{seq}_W{w}_L{l}_{kelvin}K_minLoop{minLoop}");
    }

    [TestCaseSource(nameof(EnumerationData))]
    public void CalculateWindowedPartition_EqualsExhaustiveEnumerationOfEveryWindow(string seq, int w, int l, double kelvin, int minLoop)
    {
        const int maxU = 5;
        var expected = EnumeratedWindowed(seq, w, l, maxU, kelvin, minLoop);
        var r = CalculateWindowedPartition(seq, w, l, maxU, minLoop, kelvin);
        Assert.Multiple(() =>
        {
            for (int y = 0; y < seq.Length; y++)
                for (int u = 1; u <= maxU && u <= y + 1; u++)
                    Assert.That(r.UnpairedProbabilities[y][u - 1], Is.EqualTo(expected.Unpaired[y, u]).Within(1e-9),
                        $"P({u} nt ending at {y} unpaired)");
            foreach (var ((i, j), p) in expected.Pairs)
                Assert.That(r.BasePairProbabilities.GetValueOrDefault((i, j)), Is.EqualTo(p).Within(1e-9), $"P({i},{j})");
            foreach (var ((i, j), p) in r.BasePairProbabilities)
                Assert.That(expected.Pairs.GetValueOrDefault((i, j)), Is.EqualTo(p).Within(1e-9), $"unexpected pair ({i},{j})");
        });
    }

    // ------------------------------------------------------------------ properties
    [TestCase(S1, 20, 15)]
    [TestCase(S2, 50, 30)]
    [TestCase(S3, 30, 10)]
    public void CalculateWindowedUnpairedProbabilities_AreProbabilities(string seq, int w, int l)
    {
        const int maxU = 14;
        double[][] pu = CalculateWindowedUnpairedProbabilities(seq, w, l, maxU);
        Assert.That(pu, Has.Length.EqualTo(seq.Length));
        Assert.Multiple(() =>
        {
            for (int y = 0; y < seq.Length; y++)
            {
                Assert.That(pu[y], Has.Length.EqualTo(maxU));
                for (int u = 1; u <= maxU; u++)
                {
                    if (u > y + 1) Assert.That(double.IsNaN(pu[y][u - 1]), $"u={u} @ {y} does not fit");
                    else Assert.That(pu[y][u - 1], Is.InRange(0.0, 1.0), $"u={u} @ {y}");
                }
            }
        });
    }

    // With one window (W >= n) a longer unpaired region contains the shorter one ending at the same position, so P is
    // non-increasing in u; with several windows the two regions are averaged over DIFFERENT window sets and this need not hold.
    [TestCase(S1)]
    [TestCase(S2)]
    public void CalculateWindowedUnpairedProbabilities_SingleWindow_NonIncreasingInRegionLength(string seq)
    {
        double[][] pu = CalculateWindowedUnpairedProbabilities(seq, seq.Length, seq.Length, 14);
        Assert.Multiple(() =>
        {
            for (int y = 1; y < seq.Length; y++)
                for (int u = 2; u <= Math.Min(14, y + 1); u++)
                    Assert.That(pu[y][u - 1], Is.LessThanOrEqualTo(pu[y][u - 2] + 1e-12), $"monotone in u @ {y}");
        });
    }

    // The windows of RNAplfold only see pairs of span <= L: a sequence whose only helix is longer than L is open everywhere.
    [Test]
    public void CalculateWindowedUnpairedProbabilities_SpanLimitRemovesLongRangePairs()
    {
        // 5' arm GGGGGG ... 3' arm CCCCCC separated by 20 A: the closing pair spans 32 nt.
        string seq = "GGGGGG" + new string('A', 20) + "CCCCCC";
        double open = CalculateWindowedUnpairedProbabilities(seq, 40, 20, 1)[2][0];
        double closed = CalculateWindowedUnpairedProbabilities(seq, 40, 32, 1)[2][0];
        Assert.That(open, Is.EqualTo(1.0).Within(1e-9), "L = 20 < 32: no pair can form");
        Assert.That(closed, Is.LessThan(0.05), "L = 32: the helix forms");
    }

    [Test]
    public void CalculateWindowedPartition_PolyA_IsFullyUnpaired()
    {
        var r = CalculateWindowedPartition(new string('A', 80), 30, 20, 7);
        Assert.Multiple(() =>
        {
            Assert.That(r.BasePairProbabilities, Is.Empty);
            for (int y = 0; y < 80; y++)
                for (int u = 1; u <= Math.Min(7, y + 1); u++)
                    Assert.That(r.UnpairedProbabilities[y][u - 1], Is.EqualTo(1.0).Within(1e-12));
        });
    }

    // ------------------------------------------------------------------ contracts
    [Test]
    public void CalculateWindowedPartition_NullSequence_Throws()
        => Assert.Throws<ArgumentNullException>(() => CalculateWindowedPartition(null!, 30, 15, 4));

    [Test]
    public void CalculateWindowedPartition_EmptySequence_ReturnsEmptyResult()
    {
        var r = CalculateWindowedPartition(string.Empty, 30, 15, 4);
        Assert.Multiple(() =>
        {
            Assert.That(r.UnpairedProbabilities, Is.Empty);
            Assert.That(r.BasePairProbabilities, Is.Empty);
            Assert.That(r.WindowSize, Is.EqualTo(0));
        });
    }

    [Test]
    public void CalculateWindowedPartition_SequenceTooShortForAnyPair_IsAllUnpaired()
    {
        var r = CalculateWindowedPartition("GGAC", 30, 15, 3);
        Assert.Multiple(() =>
        {
            Assert.That(r.BasePairProbabilities, Is.Empty);
            Assert.That(r.UnpairedProbabilities[3], Is.EqualTo(new[] { 1.0, 1.0, 1.0 }));
            Assert.That(r.UnpairedProbabilities[0][0], Is.EqualTo(1.0));
            Assert.That(double.IsNaN(r.UnpairedProbabilities[0][1]), "a 2-nt region does not end at position 0");
        });
    }

    [TestCase(1)]
    [TestCase(0)]
    [TestCase(-5)]
    public void CalculateWindowedPartition_WindowSizeBelowTwo_Throws(int w)
        => Assert.Throws<ArgumentOutOfRangeException>(() => CalculateWindowedPartition(S1, w, 15, 1));

    [TestCase(1)]
    [TestCase(0)]
    public void CalculateWindowedPartition_SpanBelowTwo_Throws(int l)
        => Assert.Throws<ArgumentOutOfRangeException>(() => CalculateWindowedPartition(S1, 30, l, 1));

    [Test]
    public void CalculateWindowedPartition_RegionLongerThanWindow_Throws()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateWindowedPartition(S1, 20, 15, 21), "u > W");
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateWindowedPartition(S1, 20, 15, -1), "negative u");
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateWindowedUnpairedProbabilities(S1, 20, 15, 0), "u = 0 profile");
        // u = W (the whole window): ViennaRNA 2.7.2 pfl_fold_up(S1, 20, 20, 15)[y + 1][20] = 0.413361 (y = 19), 0.164897 (25), 0.280765 (30), 0.005555 (44);
        // NaN where the region does not fit (y = 18). u = 0: pair probabilities only, e.g. pfl_fold(S1, 20, 15, 0) P(1,14) = 0.213280, P(29,43) = 0.595423.
        var whole = CalculateWindowedPartition(S1, 20, 15, 20);
        var pairsOnly = CalculateWindowedPartition(S1, 20, 15, 0);
        Assert.Multiple(() =>
        {
            Assert.That(whole.UnpairedProbabilities[18][19], Is.NaN, "region does not fit");
            Assert.That(whole.UnpairedProbabilities[19][19], Is.EqualTo(0.413361).Within(0.001));
            Assert.That(whole.UnpairedProbabilities[25][19], Is.EqualTo(0.164897).Within(0.001));
            Assert.That(whole.UnpairedProbabilities[30][19], Is.EqualTo(0.280765).Within(0.001));
            Assert.That(whole.UnpairedProbabilities[44][19], Is.EqualTo(0.005555).Within(0.001));
            Assert.That(pairsOnly.UnpairedProbabilities.All(row => row.Length == 0), Is.True, "no profile columns");
            Assert.That(pairsOnly.BasePairProbabilities[(1, 14)], Is.EqualTo(0.213280).Within(0.001));
            Assert.That(pairsOnly.BasePairProbabilities[(29, 43)], Is.EqualTo(0.595423).Within(0.001));
            Assert.That(pairsOnly.BasePairProbabilities, Is.EqualTo(whole.BasePairProbabilities), "pair probabilities do not depend on u");
        });
    }

    [TestCase(0.0)]
    [TestCase(-1.0)]
    [TestCase(double.NaN)]
    [TestCase(double.PositiveInfinity)]
    public void CalculateWindowedPartition_InvalidTemperature_Throws(double kelvin)
        => Assert.Throws<ArgumentOutOfRangeException>(() => CalculateWindowedPartition(S1, 20, 15, 4, temperature: kelvin));

    // ViennaRNA fold_compound.c: window_size > length -> length; max_bp_span > window_size -> window_size.
    [Test]
    public void CalculateWindowedPartition_OversizedWindowAndSpan_AreClampedLikeViennaRna()
    {
        var clamped = CalculateWindowedPartition(S1, 1000, 5000, 4);
        var explicitN = CalculateWindowedPartition(S1, S1.Length, S1.Length, 4);
        var spanAbove = CalculateWindowedPartition(S1, 20, 99, 4);
        var spanEqual = CalculateWindowedPartition(S1, 20, 20, 4);
        Assert.Multiple(() =>
        {
            Assert.That(clamped.WindowSize, Is.EqualTo(S1.Length));
            Assert.That(clamped.MaxBasePairSpan, Is.EqualTo(S1.Length));
            Assert.That(clamped.UnpairedProbabilities, Is.EqualTo(explicitN.UnpairedProbabilities));
            Assert.That(spanAbove.MaxBasePairSpan, Is.EqualTo(20));
            Assert.That(spanAbove.UnpairedProbabilities, Is.EqualTo(spanEqual.UnpairedProbabilities));
        });
    }

    [Test]
    public void CalculateWindowedPartition_DnaAndLowerCase_EqualRna()
    {
        double[][] expected = CalculateWindowedUnpairedProbabilities(S1, 20, 15, 4);
        Assert.Multiple(() =>
        {
            Assert.That(CalculateWindowedUnpairedProbabilities(S1.Replace('U', 'T'), 20, 15, 4), Is.EqualTo(expected), "T read as U");
            Assert.That(CalculateWindowedUnpairedProbabilities(S1.ToLowerInvariant(), 20, 15, 4), Is.EqualTo(expected), "case-insensitive");
        });
    }

    [Test]
    public void CalculateWindowedPartition_AmbiguousBases_NeverPair()
    {
        string seq = "GGGGAAAACCCC" + "NNNNNNNN" + "GGGGAAAACCCC";
        var r = CalculateWindowedPartition(seq, 40, 40, 4);
        Assert.Multiple(() =>
        {
            foreach (var ((i, j), _) in r.BasePairProbabilities)
            {
                Assert.That(seq[i], Is.Not.EqualTo('N'));
                Assert.That(seq[j], Is.Not.EqualTo('N'));
            }
            for (int y = 15; y < 20; y++)
                Assert.That(r.UnpairedProbabilities[y][0], Is.EqualTo(1.0).Within(1e-12), $"N @ {y}");
        });
        Assert.That(CalculateWindowedPartition(new string('N', 50), 20, 10, 3).BasePairProbabilities, Is.Empty);
    }

    [Test]
    public void CalculateWindowedPartition_Temperature_ShiftsProbabilities()
    {
        double[][] cold = CalculateWindowedUnpairedProbabilities(S0, 30, 15, 4, temperature: 293.15);
        double[][] hot = CalculateWindowedUnpairedProbabilities(S0, 30, 15, 4, temperature: 333.15);
        Assert.That(hot.Sum(r => r[0]), Is.GreaterThan(cold.Sum(r => r[0])), "melting: more unpaired at 60 C than at 20 C");
    }

    // ------------------------------------------------------------------ performance (O(n·L) memory, O(n·L²) inside/outside, O(n·u·W) exterior)
    [Test]
    public void CalculateWindowedUnpairedProbabilities_n1000_W80_L40_u14_CompletesQuickly()
    {
        var rng = new Random(20261203);
        string seq = new(Enumerable.Range(0, 1000).Select(_ => "ACGU"[rng.Next(4)]).ToArray());
        var sw = System.Diagnostics.Stopwatch.StartNew();
        double[][] pu = CalculateWindowedUnpairedProbabilities(seq, 80, 40, 14);
        sw.Stop();
        Assert.Multiple(() =>
        {
            Assert.That(pu, Has.Length.EqualTo(1000));
            Assert.That(pu.SelectMany((row, y) => row.Where((v, u) => u <= y)).All(v => v >= 0 && v <= 1), Is.True);
            Assert.That(sw.Elapsed.TotalSeconds, Is.LessThan(30), "n = 1000, W = 80, L = 40, u = 14");
        });
    }
}
