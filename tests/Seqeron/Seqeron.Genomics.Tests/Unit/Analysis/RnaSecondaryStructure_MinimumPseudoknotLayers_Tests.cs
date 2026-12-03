// RNA-PSEUDOKNOT-001 — exact minimum pseudoknot layer count (chromatic number of the crossing graph)
// Evidence: docs/Evidence/RNA-PSEUDOKNOT-001-Evidence.md
// TestSpec: tests/TestSpecs/RNA-PSEUDOKNOT-001.md
// Source: Antczak M et al. (2018) Bioinformatics 34(8):1304 (minimum decomposition count);
//         Garey, Johnson, Miller & Papadimitriou (1980) SIAM J. Alg. Disc. Meth. 1(2):216 (circle-graph colouring);
//         Unger W (1988) STACS (k-colouring circle graphs NP-complete, k >= 4).
//         Oracle: independent brute-force colouring here; python-sat exact k-colouring (2,000 random sets, see Evidence).

using static Seqeron.Genomics.Analysis.RnaSecondaryStructure;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class RnaSecondaryStructure_MinimumPseudoknotLayers_Tests
{
    private static BasePair Pair(int p1, int p2) => new(p1, p2, 'A', 'U', BasePairType.WatsonCrick);
    private static List<BasePair> Pairs(params (int, int)[] p) => p.Select(t => Pair(t.Item1, t.Item2)).ToList();

    private static bool Crosses(BasePair a, BasePair b)
    {
        int a1 = Math.Min(a.Position1, a.Position2), a2 = Math.Max(a.Position1, a.Position2);
        int b1 = Math.Min(b.Position1, b.Position2), b2 = Math.Max(b.Position1, b.Position2);
        return (a1 < b1 && b1 < a2 && a2 < b2) || (b1 < a1 && a1 < b2 && b2 < a2);
    }

    // Independent oracle: smallest k such that some assignment of k colours leaves no crossing pair equally coloured
    // (exhaustive depth-first enumeration of assignments; a partial assignment is cut only when it already conflicts).
    private static int BruteForceChromaticNumber(IReadOnlyList<BasePair> pairs)
    {
        int n = pairs.Count;
        if (n == 0) return 0;
        for (int k = 1; k <= n; k++)
        {
            var colour = new int[n];
            bool Extend(int i)
            {
                if (i == n) return true;
                for (int c = 0; c < k; c++)
                {
                    bool ok = true;
                    for (int j = 0; j < i && ok; j++)
                        if (colour[j] == c && Crosses(pairs[i], pairs[j])) ok = false;
                    if (!ok) continue;
                    colour[i] = c;
                    if (Extend(i + 1)) return true;
                }
                return false;
            }
            if (Extend(0)) return k;
        }
        return n;
    }

    private static void AssertValidLayers(IReadOnlyList<BasePair> pairs, IReadOnlyList<int> layers, int expected)
    {
        Assert.That(layers, Has.Count.EqualTo(pairs.Count));
        if (pairs.Count > 0) Assert.That(layers.Max() + 1, Is.EqualTo(expected), "layers are 0..k-1");
        Assert.That(layers.Distinct().Count(), Is.EqualTo(expected), "no empty layer");
        for (int a = 0; a < pairs.Count; a++)
            for (int b = a + 1; b < pairs.Count; b++)
                if (layers[a] == layers[b])
                    Assert.That(Crosses(pairs[a], pairs[b]), Is.False, $"pairs {a},{b} share layer {layers[a]} but cross");
    }

    [Test]
    public void RnaPseudoknot001_MinimumLayers_FastPaths()
    {
        Assert.Multiple(() =>
        {
            Assert.That(MinimumPseudoknotLayers(new List<BasePair>()), Is.EqualTo(0), "empty");
            Assert.That(MinimumPseudoknotLayers(Pairs((0, 5))), Is.EqualTo(1), "single pair");
            Assert.That(MinimumPseudoknotLayers(Pairs((0, 5), (1, 4), (6, 9))), Is.EqualTo(1), "nested");
            Assert.That(MinimumPseudoknotLayers(Pairs((0, 2), (1, 3))), Is.EqualTo(2), "H-type ([)]");
            Assert.That(MinimumPseudoknotLayers(Pairs((0, 2), (1, 3), (10, 12), (11, 13))), Is.EqualTo(2), "two components");
            // path of crossings a-b-c (bipartite): (0,4)x(2,6), (2,6)x(5,8)
            Assert.That(MinimumPseudoknotLayers(Pairs((0, 4), (2, 6), (5, 8))), Is.EqualTo(2));
        });
    }

    [Test]
    public void RnaPseudoknot001_MinimumLayers_OddCycleAndCliques()
    {
        // Three mutually crossing chords (triangle) need 3 layers; k mutually crossing chords need k.
        for (int k = 3; k <= 8; k++)
        {
            var clique = Enumerable.Range(0, k).Select(t => (t, t + k)).ToArray();
            var pairs = Pairs(clique);
            Assert.That(MinimumPseudoknotLayers(pairs), Is.EqualTo(k), $"{k} mutually crossing chords");
            AssertValidLayers(pairs, AssignMinimumPseudoknotLayers(pairs), k);
        }
        // Odd cycle C5 without a triangle: chromatic number 3 although the clique number is 2.
        var c5 = Pairs((0, 3), (2, 5), (4, 7), (6, 9), (1, 8));
        Assert.Multiple(() =>
        {
            Assert.That(MinimumPseudoknotLayers(c5), Is.EqualTo(3));
            Assert.That(BruteForceChromaticNumber(c5), Is.EqualTo(3));
        });
    }

    // F21 counterexample: iterated "maximise layer 0" uses 4 layers, the chromatic number is 3.
    [Test]
    public void RnaPseudoknot001_MinimumLayers_F21Counterexample_ThreeWhereIteratedMaxUsesFour()
    {
        var pairs = Pairs((0, 4), (1, 12), (2, 6), (3, 10), (8, 13), (9, 14));

        var iterated = AssignPseudoknotOrders(pairs);
        var layers = AssignMinimumPseudoknotLayers(pairs);

        Assert.Multiple(() =>
        {
            Assert.That(iterated.Max() + 1, Is.EqualTo(4), "AssignPseudoknotOrders (maximise order 0) semantics unchanged");
            Assert.That(MinimumPseudoknotLayers(pairs), Is.EqualTo(3));
            Assert.That(BruteForceChromaticNumber(pairs), Is.EqualTo(3), "independent oracle");
            AssertValidLayers(pairs, layers, 3);
        });
    }

    [Test]
    public void RnaPseudoknot001_MinimumLayers_RandomSets_EqualBruteForce_AndNeverExceedIteratedOrders()
    {
        var rng = new Random(20260912);
        for (int iter = 0; iter < 400; iter++)
        {
            int p = rng.Next(0, 10); // up to 9 pairs: every colour assignment enumerated
            int length = 2 * p + rng.Next(0, 5);
            var pos = Enumerable.Range(0, length).OrderBy(_ => rng.Next()).ToList();
            var pairs = Enumerable.Range(0, p)
                .Select(t => rng.Next(2) == 0 ? Pair(pos[2 * t], pos[2 * t + 1]) : Pair(pos[2 * t + 1], pos[2 * t]))
                .ToList();

            int expected = BruteForceChromaticNumber(pairs);
            var layers = AssignMinimumPseudoknotLayers(pairs);
            int iterated = p == 0 ? 0 : AssignPseudoknotOrders(pairs).Max() + 1;

            Assert.That(MinimumPseudoknotLayers(pairs), Is.EqualTo(expected));
            AssertValidLayers(pairs, layers, expected);
            Assert.That(expected, Is.LessThanOrEqualTo(iterated), "iterated-max layer count is an upper bound");
        }
    }

    [Test]
    public void RnaPseudoknot001_MinimumLayers_LargeSets_AreValidAndNotWorseThanIteratedOrders()
    {
        var rng = new Random(77);
        for (int iter = 0; iter < 10; iter++)
        {
            int p = 60;
            int length = 2 * p + 20;
            var pos = Enumerable.Range(0, length).OrderBy(_ => rng.Next()).ToList();
            var pairs = Enumerable.Range(0, p).Select(t => Pair(pos[2 * t], pos[2 * t + 1])).ToList();
            var layers = AssignMinimumPseudoknotLayers(pairs);
            int k = layers.Max() + 1;
            AssertValidLayers(pairs, layers, k);
            Assert.That(k, Is.LessThanOrEqualTo(AssignPseudoknotOrders(pairs).Max() + 1));
        }
    }

    [Test]
    public void RnaPseudoknot001_MinimumLayers_InvalidInput_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => MinimumPseudoknotLayers(null!));
            Assert.Throws<ArgumentNullException>(() => AssignMinimumPseudoknotLayers(null!));
            Assert.Throws<ArgumentException>(() => MinimumPseudoknotLayers(Pairs((3, 3))));
            Assert.Throws<ArgumentException>(() => MinimumPseudoknotLayers(Pairs((0, 5), (5, 9))));
            Assert.Throws<ArgumentException>(() => AssignMinimumPseudoknotLayers(Pairs((-2, 5))));
        });
    }
}
