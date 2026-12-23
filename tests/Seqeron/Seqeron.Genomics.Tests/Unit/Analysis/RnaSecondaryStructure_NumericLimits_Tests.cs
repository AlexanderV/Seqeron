using NUnit.Framework;
using Seqeron.Genomics.Analysis;
using static Seqeron.Genomics.Analysis.RnaSecondaryStructure;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

/// <summary>
/// Numeric limits of the RNA secondary-structure API: scaling of the accessibility partition function and
/// integer-overflow / argument guards. ViennaRNA 2.7.2 references: NNDB parameter file, d2 dangles, hard constraint
/// <c>hc_add_up</c> on the region, ΔG_open = G_constrained − G (kcal/mol).
/// </summary>
[TestFixture]
public class RnaSecondaryStructure_NumericLimits_Tests
{
    private static readonly string LongTail = "GGGAAACCC" + new string('A', 3000);
    private const double Rt37 = 1.98717e-3 * 310.15;

    [Test]
    public void RegionAccessibility_LongUnpairableTail_IsOne()
    {
        // A has no partner (no U): the region in the tail is unpaired in every structure.
        Assert.That(CalculateRegionUnpairedProbability(LongTail, 2000, 14), Is.EqualTo(1.0).Within(1e-9));
        Assert.That(CalculateRegionOpeningEnergy(LongTail, 2000, 14), Is.EqualTo(0.0).Within(1e-6));
    }

    [Test]
    public void RegionAccessibility_LongTail_HairpinArm_MatchesViennaRNA()
        => Assert.That(CalculateRegionOpeningEnergy(LongTail, 2, 3), Is.EqualTo(2.8917).Within(0.01));

    // 600 nt of G/C: ln Z leaves the double range at ViennaRNA's default (unknown-MFE) scale. ViennaRNA's G differs here
    // by its missing NNDB bulge terms (B12.md), so the references are the independent outside algorithm (u = 1) and
    // exact ensemble inequalities.
    [Test]
    public void RegionAccessibility_StableGc600_AgreesWithPartitionFunction()
    {
        string gc = string.Concat(Enumerable.Repeat("GGGCGCCGGCCGCGGCCCGC", 30));
        double one = CalculateRegionUnpairedProbability(gc, 300, 1);
        Assert.That(one, Is.EqualTo(CalculatePartitionFunction(gc).UnpairedProbabilities[300]).Within(1e-6).Percent.Or
            .EqualTo(CalculatePartitionFunction(gc).UnpairedProbabilities[300]).Within(1e-9));
        Assert.That(one, Is.GreaterThan(0).And.LessThan(1));
        double wide = CalculateRegionOpeningEnergy(gc, 599, 200);
        Assert.That(double.IsFinite(wide), Is.True);
        Assert.That(wide, Is.GreaterThan(CalculateRegionOpeningEnergy(gc, 599, 100)));
    }

    // RNAplfold with W = n is the whole-sequence ensemble; the unpairable tail must not underflow the window partition function.
    [Test]
    public void WindowedAccessibility_WindowOverLongTail_DoesNotUnderflow()
    {
        string s = LongTail;
        var r = CalculateWindowedPartition(s, s.Length, 40, 14);
        Assert.That(r.UnpairedProbabilities[2000][13], Is.EqualTo(1.0).Within(1e-9));
    }

    // T → 0: P is the ground-state indicator, ΔG_open = MFE(region unpaired) − MFE. At 4.15 K the MFE of
    // GGGAAACCC is −25.26 kcal/mol (ViennaRNA, −269 °C) and every structure avoiding positions 0-1 is the open chain or worse.
    [Test]
    public void RegionAccessibility_NearZeroTemperature_GroundState()
    {
        const double t = 4.15;
        Assert.That(CalculateRegionUnpairedProbability("GGGAAACCC", 5, 3, temperature: t), Is.EqualTo(1.0).Within(1e-9));
        double mfe = CalculateMinimumFreeEnergy("GGGAAACCC", temperature: t);
        Assert.That(mfe, Is.EqualTo(-25.26).Within(0.05));
        Assert.That(CalculateRegionOpeningEnergy("GGGAAACCC", 2, 3, temperature: t), Is.EqualTo(-mfe).Within(1e-6));
        Assert.That(CalculateRegionUnpairedProbability("GGGAAACCC", 2, 3, temperature: t), Is.EqualTo(0.0).Within(1e-9));
    }

    // The GGUC/CUGG three-stack term reads only V(i+3,j−3): its two middle pairs must still respect the constraint.
    // ViennaRNA at 10 K, positions 1-2 unpaired: MFE −53.51 → −37.56, ΔG_open = 15.95 (and P = 0 to double precision).
    [Test]
    public void RegionAccessibility_GgucCuggMiddlePairsForbidden_ConstrainedMfe_MatchesViennaRNA()
    {
        const string s = "GGUCGCGAAAGCGGGUC";
        Assert.That(CalculateRegionOpeningEnergy(s, 2, 2, temperature: 10), Is.EqualTo(15.95).Within(0.05));
    }

    private static string Tile(string unit, int length)
        => string.Concat(Enumerable.Repeat(unit, length / unit.Length + 1))[..length];

    // The full window's scaled partition function is ≈ 1e−270 at the default pf_scale. L < n, so the reference is
    // ViennaRNA 2.7.2 probs_window (PROBS_WINDOW_UP, u = 1) with W = 1100, L = 100.
    [Test]
    public void WindowedPartition_PeriodicGcHairpinsFullWindow_MatchesViennaRNA()
    {
        var r = CalculateWindowedPartition(Tile("GGGGGGGGCGAAAGCCCCCCCC", 1100), 1100, 100, 1);
        foreach (var (y, expected) in new[]
                 {
                     (0, 0.0947391), (4, 0.0936750), (8, 0.0775056), (11, 1.0), (14, 1.585e-5), (550, 6.26e-5),
                     (1099, 0.8905627),
                 })
            Assert.That(r.UnpairedProbabilities[y][0], Is.EqualTo(expected).Within(2e-3), $"position {y}");
    }

    // Above ≈ 62 °C the default per-nucleotide scale is 1, so the ensemble of a long GC helix overflows a double. W = L = n
    // is the whole-sequence ensemble, the reference here (ViennaRNA's default file lacks the NNDB bulge degeneracy term,
    // which dominates a homopolymer helix, so its numbers differ).
    [TestCase(248)]
    public void WindowedPartition_LongGcHelixHighTemperature_EqualsWholeSequence(int arm)
    {
        string s = new string('G', arm) + "GAAA" + new string('C', arm);
        const double t = 343.15;
        var r = CalculateWindowedPartition(s, s.Length, s.Length, 1, temperature: t);
        var whole = CalculatePartitionFunction(s, temperature: t);

        for (int y = 0; y < s.Length; y++)
            Assert.That(r.UnpairedProbabilities[y][0], Is.EqualTo(whole.UnpairedProbabilities[y]).Within(1e-7), $"position {y}");
        foreach (var (pair, p) in whole.BasePairProbabilities.Where(kv => kv.Value > 1e-6))
            Assert.That(r.BasePairProbabilities[pair], Is.EqualTo(p).Within(1e-7), $"pair {pair}");
    }

    // No single pf_scale holds both the A-only windows and the GC-helix windows. A region's value depends only on the
    // windows containing it, so shortening the A run must not change it; the A-only positions are certainly unpaired.
    [Test]
    public void WindowedPartition_ARichAndGcRichWindows_IsComputed()
    {
        string stem = new string('G', 298) + "GAAA" + new string('C', 298);
        var r = CalculateWindowedPartition(new string('A', 700) + stem, 600, 600, 1);
        var shorter = CalculateWindowedPartition(new string('A', 650) + stem, 600, 600, 1);

        Assert.That(r.UnpairedProbabilities[0][0], Is.EqualTo(1.0).Within(1e-9));
        Assert.That(r.UnpairedProbabilities[99][0], Is.EqualTo(1.0).Within(1e-9));
        for (int y = 600; y < 1300; y += 7)
        {
            Assert.That(r.UnpairedProbabilities[y][0], Is.InRange(0.0, 1.0), $"position {y}");
            if (y >= 650 + 599) // every window containing y lies within both sequences' common suffix
                Assert.That(r.UnpairedProbabilities[y][0], Is.EqualTo(shorter.UnpairedProbabilities[y - 50][0]).Within(1e-7),
                    $"position {y}");
        }
        Assert.That(r.UnpairedProbabilities[1001][0], Is.GreaterThan(0.99)); // the GAAA loop
    }

    // Below 200 K the windowed recursions run in extended-exponent arithmetic; W = L = n must reproduce the
    // double-precision whole-sequence ensemble (the sequences include a GGUC/CUGG three-stack).
    [TestCase("GGUCGCGAAAGCGGGUC", 150.0)]
    [TestCase("GGUCGCGAAAGCGCUGGAAAGGGGAAACCCC", 199.0)]
    [TestCase("GCGCUAGCUAGGCGAUCGAUGCGCAUGCUAGCUAGGGCCCGAAAGGGCCCUAGC", 100.0)]
    public void WindowedPartition_ExtendedArithmetic_EqualsWholeSequence(string s, double t)
    {
        var r = CalculateWindowedPartition(s, s.Length, s.Length, 3, temperature: t);
        var whole = CalculatePartitionFunction(s, temperature: t);
        for (int y = 0; y < s.Length; y++)
        {
            Assert.That(r.UnpairedProbabilities[y][0], Is.EqualTo(whole.UnpairedProbabilities[y]).Within(1e-9), $"position {y}");
            if (y >= 2)
                Assert.That(r.UnpairedProbabilities[y][2],
                    Is.EqualTo(CalculateRegionUnpairedProbability(s, y, 3, temperature: t)).Within(1e-9), $"region at {y}");
        }
        foreach (var (pair, p) in whole.BasePairProbabilities.Where(kv => kv.Value > 1e-9))
            Assert.That(r.BasePairProbabilities[pair], Is.EqualTo(p).Within(1e-9), $"pair {pair}");
    }

    // T → 0: every window is its ground state, for GGGAAACCC the 2-pair ((....)). (ViennaRNA at −269 °C: −25.26, next
    // state −25.17, a Boltzmann factor of 2e−5).
    [TestCase(4.15)]
    [TestCase(1e-12)]
    [TestCase(double.Epsilon)]
    public void WindowedPartition_NearZeroTemperature_GroundState(double t)
    {
        var r = CalculateWindowedPartition("GGGAAACCC", 9, 9, 1, temperature: t);
        Assert.That(r.Temperature, Is.EqualTo(t));
        Assert.That(r.BasePairProbabilities.Where(kv => kv.Value > 1e-4).Select(kv => kv.Key),
            Is.EquivalentTo(new[] { (0, 7), (1, 6) }));
        for (int y = 0; y < 9; y++)
            Assert.That(r.UnpairedProbabilities[y][0], Is.EqualTo(y is 0 or 1 or 6 or 7 ? 0.0 : 1.0).Within(1e-4));
    }

    // No single pf_scale holds an A-only run next to a long GC helix (n = 504 at 220 K; the same happens at 37 °C from
    // ≈ 1300 nt). A pairs with neither G, C nor A, so only the A next to the helix (its 5' dangle) matters:
    // Z(A×300 + helix) = Z(A + helix), pairs shifted by 299.
    [Test]
    public void PartitionFunction_ARunNextToGcHelix_EqualsOneADangle()
    {
        const double t = 220;
        string stem = new string('G', 100) + "GAAA" + new string('C', 100);
        string aRun = new string('A', 300) + stem;
        var r = CalculatePartitionFunction(aRun, temperature: t);
        var oneA = CalculatePartitionFunction("A" + stem, temperature: t);

        Assert.That(r.LogPartitionFunction, Is.EqualTo(oneA.LogPartitionFunction).Within(1e-9));
        Assert.That(r.EnsembleFreeEnergy, Is.EqualTo(oneA.EnsembleFreeEnergy).Within(1e-9));
        Assert.That(r.MfeProbability, Is.EqualTo(oneA.MfeProbability).Within(1e-9));
        Assert.That(r.MfeProbability, Is.LessThan(0.9999)); // not the ground state
        foreach (var ((i, j), p) in oneA.BasePairProbabilities.Where(kv => kv.Value > 1e-6))
            Assert.That(r.BasePairProbabilities[(i + 299, j + 299)], Is.EqualTo(p).Within(1e-9), $"pair {i},{j}");

        Assert.That(CalculateRegionOpeningEnergy(aRun, 399, 14, temperature: t),
            Is.EqualTo(CalculateRegionOpeningEnergy("A" + stem, 100, 14, temperature: t)).Within(1e-9));
    }

    // Each scaled Q beside a long unpaired flank is representable but Q(a,i−1)·Q(j+1,b) is not (both flanks of a helix),
    // so the double pass must be rejected. All pairs lie within the 84-nt G/C core (A cannot pair), hence W = n, L = 100
    // is the whole-sequence ensemble, and that of the core with one A on each side, shifted.
    [TestCase(220.0, 230)]
    [TestCase(273.15, 420)]
    public void WindowedPartition_HelixBetweenLongFlanks_NoSilentUnderflow(double t, int flank)
    {
        const string arm = "GGGCCGGCGCGGGCCCGCCCCGGGCGCGCCCCCGCCCGCC";
        string core = arm + "GAAA" + new string(arm.Reverse().Select(c => c == 'G' ? 'C' : 'G').ToArray());
        string s = new string('A', flank) + core + new string('A', flank);
        var r = CalculateWindowedPartition(s, s.Length, 100, 4, temperature: t);
        var reference = CalculatePartitionFunction("A" + core + "A", temperature: t);

        Assert.That(r.BasePairProbabilities[(flank + 20, flank + 63)], Is.GreaterThan(0.999));
        foreach (var ((i, j), p) in reference.BasePairProbabilities.Where(kv => kv.Value > 1e-9))
            Assert.That(r.BasePairProbabilities[(i + flank - 1, j + flank - 1)], Is.EqualTo(p).Within(1e-9), $"pair {i},{j}");
        for (int i = 0; i < reference.UnpairedProbabilities.Count; i++)
            Assert.That(r.UnpairedProbabilities[i + flank - 1][0], Is.EqualTo(reference.UnpairedProbabilities[i]).Within(1e-9),
                $"position {i}");
    }

    // Unpaired probabilities far below the rounding error of 1: summing unpaired runs by add-and-subtract (or forming
    // 1 − ΣP) leaves noise there. The reference is the region routine, Z_open / Z, which has no subtraction. 150 K uses
    // the extended-exponent pass for the windowed and whole-sequence routines.
    [TestCase(310.15)]
    [TestCase(150.0)]
    public void UnpairedProbabilities_FarBelowRoundingOfOne_AreRelativelyAccurate(double t)
    {
        const string arm = "GGGCGCGGCCGGGCGCCGCG";
        string s = arm + "GAAA" + new string(arm.Reverse().Select(c => c == 'G' ? 'C' : 'G').ToArray());
        var windowed = CalculateWindowedPartition(s, s.Length, s.Length, 14, temperature: t).UnpairedProbabilities;
        var whole = CalculatePartitionFunction(s, temperature: t).UnpairedProbabilities;
        int tiny = 0;

        for (int y = 0; y < s.Length; y++)
        {
            foreach (int u in new[] { 1, 4, 10, 14 }.Where(u => u <= y + 1))
            {
                double exact = CalculateRegionUnpairedProbability(s, y, u, temperature: t);
                if (exact < 1e-13) tiny++;
                Assert.That(windowed[y][u - 1], Is.EqualTo(exact).Within(1e-9 * exact), $"region {y}, {u}");
                if (u == 1)
                    Assert.That(whole[y], Is.EqualTo(exact).Within(1e-9 * exact), $"position {y}");
            }
        }
        Assert.That(tiny, Is.GreaterThan(20));
    }

    // NNDB: the special GGUC/CUGG total REPLACES the three stacks, also below ≈ 45 K where their sum is the more stable
    // value. The reference is brute force: every pseudoknot-free structure scored by CalculateFreeEnergy. Sequences: the
    // motif alone, inside a longer helix, and two motifs in tandem.
    private static readonly string[] GgucSequences =
        ["GGUCGAAAGGUC", "GGGGUCGAAAGGUCCCC", "GGUCGGUCGAAAGGUCGGUC", "GGUCGAAAGGAAAUGGUC"]; // last: a rival stem wins

    [Test]
    public void GgucCuggMotif_VeryLowTemperature_EveryEngineEqualsBruteForce(
        [ValueSource(nameof(GgucSequences))] string s, [Values(30.0, 5.0, 1.0)] double t)
    {
        double rt = 1.98717e-3 * t;
        var all = AllStructures(s).Select(d => (Structure: d, Energy: CalculateFreeEnergy(s, d, temperature: t))).ToList();
        double min = all.Min(x => x.Energy);
        double g = min - rt * Math.Log(all.Sum(x => Math.Exp(-(x.Energy - min) / rt)));

        var mfe = CalculateMfeStructure(s, temperature: t);
        Assert.That(mfe.FreeEnergy, Is.EqualTo(min).Within(1e-9));
        Assert.That(CalculateFreeEnergy(s, mfe.DotBracket, temperature: t), Is.EqualTo(mfe.FreeEnergy).Within(1e-9));
        Assert.That(CalculateMinimumFreeEnergy(s, temperature: t), Is.EqualTo(min).Within(1e-9));
        var window = CalculateWindowMfe(s, s.Length, s.Length, temperature: t).Single();
        Assert.That(window.FreeEnergy, Is.EqualTo(min).Within(1e-9));
        Assert.That(CalculateFreeEnergy(s, window.Structure.DotBracket, temperature: t), Is.EqualTo(min).Within(1e-9));

        var r = CalculatePartitionFunction(s, temperature: t);
        Assert.That(r.EnsembleFreeEnergy, Is.EqualTo(g).Within(1e-9));
        var w = CalculateWindowedPartition(s, s.Length, s.Length, 1, temperature: t);
        for (int i = 0; i < s.Length; i++)
        {
            double unpaired = all.Where(x => x.Structure[i] == '.').Sum(x => Math.Exp((g - x.Energy) / rt));
            Assert.That(r.UnpairedProbabilities[i], Is.EqualTo(unpaired).Within(1e-9 * unpaired + 1e-300), $"position {i}");
            Assert.That(w.UnpairedProbabilities[i][0], Is.EqualTo(unpaired).Within(1e-9 * unpaired + 1e-300), $"window {i}");
        }
        foreach (var (i, j) in r.BasePairProbabilities.Keys.Union(w.BasePairProbabilities.Keys))
        {
            double p = all.Where(x => Pairs(x.Structure).Contains((i, j))).Sum(x => Math.Exp((g - x.Energy) / rt));
            Assert.That(r.BasePairProbabilities.GetValueOrDefault((i, j)), Is.EqualTo(p).Within(1e-9 * p + 1e-300), $"{i},{j}");
            Assert.That(w.BasePairProbabilities.GetValueOrDefault((i, j)), Is.EqualTo(p).Within(1e-9 * p + 1e-300), $"{i},{j}");
        }
        // Opening the whole sequence leaves the open chain (energy 0).
        Assert.That(CalculateRegionOpeningEnergy(s, s.Length - 1, s.Length, temperature: t), Is.EqualTo(-g).Within(1e-9));
    }

    // Stem-loop assembly: the chosen stem is the best unbranched chain closing its hairpin, every chain scored as an
    // isolated motif by CalculateFreeEnergy.
    [TestCase(30.0)]
    [TestCase(5.0)]
    public void GgucCuggMotif_VeryLowTemperature_StemLoopsAreOptimalUnderTheStructureEnergy(double t)
    {
        foreach (string s in GgucSequences)
        {
            var all = AllStructures(s).ToList();
            foreach (var stem in FindStemLoops(s, 2, temperature: t, maxInternalLoopSize: 30))
            {
                int p = stem.Loop.Start - 1, q = stem.Loop.End + 1;
                double best = double.MaxValue;
                foreach (var d in all)
                {
                    var pairs = Pairs(d).OrderBy(x => x.I).ToList();
                    // Unbranched chain whose innermost pair is (p,q): the pairs are totally nested and end there.
                    if (pairs.Count == 0 || pairs[^1] != (p, q)
                        || pairs.Zip(pairs.Skip(1)).Any(z => z.Second.J >= z.First.J))
                        continue;
                    var (a, b) = pairs[0];
                    best = Math.Min(best, CalculateFreeEnergy(s[a..(b + 1)], d[a..(b + 1)], temperature: t));
                }
                Assert.That(stem.TotalFreeEnergy, Is.EqualTo(best).Within(1e-9), $"{s} hairpin ({p},{q})");
            }
        }
    }

    // The special G·U closure (G·U closing pair after GG) applies to a stem-loop only if the stem reaches two bases 5′ of
    // that pair, so which chain is best depends on how far it extends. Every hairpin of every sequence against brute force
    // over unbranched chains, each scored as an isolated motif; above ≈ 364 K the bonus is a penalty.
    [Test]
    public void StemLoops_SpecialGuClosure_AreTheBestUnbranchedChain(
        [Values("AGGGGGGGGUCACGGUCAGG", "GGGCGAAAGCGGUCGGUCAUC", "GGGGAAACUCCC", "CAGGGGAAAAUCCUG")] string s,
        [Values(5.0, 30.0, 310.15, 400.0)] double t)
    {
        var all = AllStructures(s).ToList();
        int reported = 0;
        foreach (var stem in FindStemLoops(s, 1, temperature: t, maxInternalLoopSize: 30))
        {
            reported++;
            int p = stem.Loop.Start - 1, q = stem.Loop.End + 1;
            double best = BestUnbranchedChain(s, all, p, q, t);
            Assert.That(stem.TotalFreeEnergy, Is.EqualTo(best).Within(1e-8), $"hairpin ({p},{q})");
            Assert.That(CalculateFreeEnergy(s.Substring(stem.Start, stem.End - stem.Start + 1), stem.DotBracketNotation, temperature: t),
                Is.EqualTo(stem.TotalFreeEnergy).Within(1e-9), $"hairpin ({p},{q})");
        }
        Assert.That(reported, Is.GreaterThan(0));
    }

    // Minimum over the structures that are one unbranched chain closing the hairpin (p,q), each as an isolated motif.
    private static double BestUnbranchedChain(string s, List<string> all, int p, int q, double t)
    {
        double best = double.MaxValue;
        foreach (var d in all)
        {
            var pairs = Pairs(d).OrderBy(x => x.I).ToList();
            if (pairs.Count == 0 || pairs[^1] != (p, q) || pairs.Zip(pairs.Skip(1)).Any(z => z.Second.J >= z.First.J))
                continue;
            var (a, b) = pairs[0];
            best = Math.Min(best, CalculateFreeEnergy(s[a..(b + 1)], d[a..(b + 1)], temperature: t));
        }
        return best;
    }

    // The pseudoknot helix energies follow the rule too: helix a of this H-type knot is the four-pair motif. At 5 K the
    // separate stacks are 0.355667 kcal/mol more stable than the special total; offering them gave −94.860858.
    [Test]
    public void GgucCuggMotif_VeryLowTemperature_PseudoknotHelixUsesTheSpecialTotal()
    {
        var knot = PredictStructurePseudoknot("GGUCAAGCGCGAGGUCAAACGCGC", temperature: 5);
        Assert.That(knot.DotBracket, Is.EqualTo("((((..[[[[[.))))...]]]]]"));
        Assert.That(knot.FreeEnergy, Is.EqualTo(-94.505191).Within(1e-6));
    }

    // Dot-brackets of every pseudoknot-free structure with hairpins of at least 3 nucleotides.
    private static List<string> AllStructures(string s)
    {
        var memo = new Dictionary<(int, int), List<string>>();
        List<string> Fold(int i, int j)
        {
            if (i > j) return [""];
            if (memo.TryGetValue((i, j), out var known)) return known;
            var result = Fold(i + 1, j).Select(x => "." + x).ToList();
            for (int k = i + 4; k <= j; k++)
                if (CanPair(s[i], s[k]))
                    result.AddRange(from inner in Fold(i + 1, k - 1)
                                    from rest in Fold(k + 1, j)
                                    select "(" + inner + ")" + rest);
            return memo[(i, j)] = result;
        }
        return Fold(0, s.Length - 1);
    }

    private static List<(int I, int J)> Pairs(string dotBracket)
    {
        var open = new Stack<int>();
        var pairs = new List<(int I, int J)>();
        for (int i = 0; i < dotBracket.Length; i++)
            if (dotBracket[i] == '(') open.Push(i);
            else if (dotBracket[i] == ')') pairs.Add((open.Pop(), i));
        return pairs;
    }

    // T → 0 in the whole-sequence routines: the same ensemble the windowed pass gives.
    [TestCase(1e-12)]
    [TestCase(double.Epsilon)]
    public void PartitionFunction_NearZeroTemperature_EqualsWindowedGroundState(double t)
    {
        const string s = "GGGAAACCC";
        var r = CalculatePartitionFunction(s, temperature: t);
        var w = CalculateWindowedPartition(s, s.Length, s.Length, 1, temperature: t);
        Assert.That(r.EnsembleFreeEnergy, Is.EqualTo(r.MfeFreeEnergy).Within(1e-3));
        Assert.That(r.MfeProbability, Is.EqualTo(1.0).Within(1e-9));
        foreach (var (pair, p) in w.BasePairProbabilities.Where(kv => kv.Value > 1e-9))
            Assert.That(r.BasePairProbabilities[pair], Is.EqualTo(p).Within(1e-9));
        Assert.That(CalculateRegionUnpairedProbability(s, 2, 3, temperature: t), Is.EqualTo(0.0).Within(1e-9));
        Assert.That(CalculateRegionOpeningEnergy(s, 2, 3, temperature: t), Is.EqualTo(-r.MfeFreeEnergy).Within(1e-3));
    }

    [TestCase(int.MaxValue)]
    [TestCase(int.MaxValue - 1)]
    [TestCase(int.MaxValue - 8)]
    public void HugeMinLoopSize_IsTheOpenChain(int minLoop)
    {
        const string s = "GGGAAACCC";
        Assert.That(CalculateMinimumFreeEnergy(s, minLoop), Is.EqualTo(0.0));
        Assert.That(CalculateMfeStructure(s, minLoop).DotBracket, Is.EqualTo("........."));
        Assert.That(PredictStructureMfe(s, minLoop).BasePairs, Is.Empty);
        Assert.That(PredictStructurePseudoknot(s, minLoop).DotBracket, Is.EqualTo("........."));
        Assert.That(PredictStructurePseudoknotRecursive(s, minLoop).BasePairs, Is.Empty);
        Assert.That(CalculatePartitionFunction(s, minLoop).PartitionFunction, Is.EqualTo(1.0));
        Assert.That(CalculateRegionUnpairedProbability(s, 2, 3, minLoop), Is.EqualTo(1.0));
        Assert.That(CalculateWindowedPartition(s, 9, 9, 2, minLoop).BasePairProbabilities, Is.Empty);
        Assert.That(CalculateWindowMfe(s, 5, 9, 1, minLoop).Select(w => w.FreeEnergy), Is.All.EqualTo(0.0));
        Assert.That(FindStemLoops(s, 3, minLoop, int.MaxValue), Is.Empty);
        Assert.That(FindStemLoops(s, 3, minLoop, int.MaxValue, maxInternalLoopSize: 2), Is.Empty);
        Assert.That(PredictStructure(s, 3, minLoop, int.MaxValue).BasePairs, Is.Empty);
    }

    [TestCase(0)]
    [TestCase(-1)]
    [TestCase(int.MinValue)]
    public void NonPositiveMinStemLength_ThrowsAtEntry(int minStem)
    {
        var a = Assert.Throws<ArgumentOutOfRangeException>(() => FindStemLoops("GGGAAACCC", minStem));
        var b = Assert.Throws<ArgumentOutOfRangeException>(() => PredictStructure("GGGAAACCC", minStem));
        var c = Assert.Throws<ArgumentOutOfRangeException>(() => PredictStructure("", minStem));
        Assert.That(new[] { a!.ParamName, b!.ParamName, c!.ParamName }, Is.All.EqualTo("minStemLength"));
    }

    [TestCase(int.MaxValue)]
    [TestCase(int.MaxValue / 2 + 1)]
    public void HugeMinStemLength_FindsNothing(int minStem)
    {
        Assert.That(FindStemLoops("GGGAAACCC", minStem), Is.Empty);
        Assert.That(PredictStructure("GGGAAACCC", minStem).BasePairs, Is.Empty);
    }

    [TestCase(int.MinValue, int.MaxValue)]
    [TestCase(int.MinValue, 1)]
    [TestCase(-1, int.MaxValue)]
    [TestCase(8, int.MaxValue)]
    [TestCase(int.MaxValue, int.MaxValue)]
    public void RegionAccessibility_OutOfRangeWindow_Throws(int end, int length)
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateRegionUnpairedProbability("GGGAAACCC", end, length));
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateRegionOpeningEnergy("GGGAAACCC", end, length));
    }

    // NNDB logarithmic extrapolation: ΔG(n) = ΔG(6) + lxc·ln(n/6); lxc = 1.08 (interior), 1.75·R·T₃₇ (bulge).
    [TestCase(int.MaxValue, int.MaxValue)]
    [TestCase(int.MaxValue, 1)]
    [TestCase(1, int.MaxValue)]
    [TestCase(int.MaxValue, 0)]
    public void InternalLoop_HugeSizes_DoNotOverflow(int n1, int n2)
    {
        double Loop(int a, int b) => CalculateInternalLoopEnergy(a, b, 'G', 'C', 'G', 'C', 'A', 'A', 'A', 'A');
        double total = (double)n1 + n2;
        double small = Loop(Math.Min(n1, 1000), Math.Min(n2, 1000));
        double smallTotal = (double)Math.Min(n1, 1000) + Math.Min(n2, 1000);
        // Same class of loop, asymmetry saturated (or unchanged), so only the initiation extrapolation differs.
        Assert.That(Loop(n1, n2) - small, Is.EqualTo((n2 == 0 ? 1.75 * Rt37 : 1.08) * Math.Log(total / smallTotal)).Within(0.02));
    }

    [TestCase(0)]
    [TestCase(-1)]
    [TestCase(int.MinValue)]
    public void Bulge_NonPositiveStates_Throws(int states)
    {
        foreach (int size in new[] { 1, 3 })
        {
            var ex = Assert.Throws<ArgumentOutOfRangeException>(
                () => CalculateBulgeLoopEnergy(size, 'A', 'G', 'C', 'G', 'C', states));
            Assert.That(ex!.ParamName, Is.EqualTo("numStates"));
        }
    }

    // efn2: a + b·min(2, mean asymmetry) + c·h = 9.3(9.25) + 0.91·2 − 0.63·3; the int sum of these counts wraps to a value < 2.
    [Test]
    public void Efn2Multibranch_HugeCounts_NoWrappedStrain()
        => Assert.That(CalculateMultibranchLoopEnergy(new[] { int.MaxValue, int.MaxValue, 2 }, 0.0),
            Is.EqualTo(9.25 + 0.91 * 2 - 0.63 * 3).Within(0.006));

    private static BasePair Pair(int i, int j) => new(i, j, 'G', 'C', BasePairType.WatsonCrick);

    [Test]
    public void PseudoknotApis_HugePositions_AreHandled()
    {
        // H-type knot placed at the top of the int range.
        int m = int.MaxValue;
        var pairs = new[] { Pair(m - 9, m - 3), Pair(m - 5, m) };
        Assert.That(AssignPseudoknotOrders(pairs), Is.EqualTo(new[] { 0, 1 }));
        Assert.That(AssignMinimumPseudoknotLayers(pairs).Distinct().Count(), Is.EqualTo(2));
        Assert.That(MinimumPseudoknotLayers(pairs), Is.EqualTo(2));
        Assert.Throws<ArgumentException>(() => AssignPseudoknotOrders(new[] { Pair(0, m), Pair(m, 3) }));
        Assert.Throws<ArgumentException>(() => MinimumPseudoknotLayers(new[] { Pair(m, m) }));
        Assert.Throws<ArgumentException>(() => MinimumPseudoknotLayers(new[] { Pair(int.MinValue, m) }));
        Assert.Throws<ArgumentException>(() => ToDotBracketByPseudoknotOrder(10, pairs));
    }

    // 46341² exceeds the largest .NET array; the n×n engines must say so instead of wrapping.
    private static readonly string TooLong = "G" + new string('A', 46339) + "C";

    [Test]
    public void QuadraticEngines_TooLongSequence_ThrowArgumentException()
    {
        Assert.That(TooLong.Length, Is.EqualTo(46341));
        var calls = new (string Name, TestDelegate Call)[]
        {
            ("mfe", () => CalculateMinimumFreeEnergy(TooLong)),
            ("structure", () => CalculateMfeStructure(TooLong)),
            ("pf", () => CalculatePartitionFunction(TooLong)),
            ("access", () => CalculateRegionUnpairedProbability(TooLong, 20, 14)),
            ("windowed", () => CalculateWindowedPartition(TooLong, TooLong.Length, TooLong.Length, 0)),
            ("window mfe", () => CalculateWindowMfe(TooLong, 10, TooLong.Length).First()),
            ("knot", () => PredictStructurePseudoknot(TooLong)),
            ("knot recursive", () => PredictStructurePseudoknotRecursive(TooLong)),
            ("stems", () => FindStemLoops(TooLong, maxInternalLoopSize: 2)),
            ("orders", () => AssignPseudoknotOrders(Enumerable.Range(0, 23171).Select(k => Pair(2 * k, 2 * k + 1)).ToArray())),
        };
        Assert.Multiple(() =>
        {
            foreach (var (name, call) in calls)
            {
                var ex = Assert.Catch(call, name);
                Assert.That(ex?.GetType(), Is.EqualTo(typeof(ArgumentException)), name);
                Assert.That(ex?.Message, Does.Contain("too long"), name);
            }
        });
    }

    // Below about 45 K the three separate stacks of the GGUC/CUGG motif are more stable than its special total; the
    // energy of the MFE structure must still be the MFE.
    [TestCase(30.0)]
    [TestCase(5.0)]
    public void GgucCuggMotif_VeryLowTemperature_StructureEnergyEqualsMfe(double t)
    {
        const string s = "GGUCGAAAGGUC";
        var mfe = CalculateMfeStructure(s, temperature: t);
        Assert.That(mfe.DotBracket, Is.EqualTo("((((....))))"));
        Assert.That(CalculateFreeEnergy(s, mfe.DotBracket, temperature: t), Is.EqualTo(mfe.FreeEnergy).Within(1e-9));
    }
}
