using System.Reflection;
using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.Core;
using static Seqeron.Genomics.Annotation.MiRnaAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

/// <summary>
/// MIRNA-PRECURSOR-001 / MIRNA-PAIR-001 (B13 follow-ups FU-1, FU-2):
/// the window scan reads the energies out of <see cref="RnaSecondaryStructure.CalculateWindowMfe"/> (B12 F39) and traces a
/// structure only for windows passing the MFEI screen; the duplex loop term is
/// <see cref="RnaSecondaryStructure.CalculateLoopEnergy"/>. Both must equal the previous implementations exactly.
/// </summary>
[TestFixture]
public class MiRnaAnalyzer_WindowScanEquivalence_Tests
{
    // Previous implementation of the scan: one independent fold per window via the public single-window assessor.
    private static List<PreMiRnaMfe> PerWindowReference(string seq, int min, int max, double mfei, int minLoop)
    {
        string u = SequenceCase.ToUpperRna(seq);
        var list = new List<PreMiRnaMfe>();
        for (int i = 0; i + min <= u.Length; i++)
            for (int len = min; len <= Math.Min(max, u.Length - i); len++)
            {
                var a = AssessHairpinByMfe(u.Substring(i, len), mfei, minLoop);
                if (a != null) list.Add(a.Value with { Start = i, End = i + len - 1 });
            }
        return list;
    }

    private static string Random(Random r, int n, double gc)
    {
        var c = new char[n];
        for (int i = 0; i < n; i++)
        {
            bool g = r.NextDouble() < gc;
            c[i] = g ? (r.Next(2) == 0 ? 'G' : 'C') : (r.Next(2) == 0 ? 'A' : 'U');
        }
        return new string(c);
    }

    private static string Hairpin(Random r, int stem, int loop, int flank)
    {
        string a = Random(r, stem, 0.5);
        string rc = new(a.Reverse().Select(ch => ch switch { 'A' => 'U', 'U' => 'A', 'G' => 'C', _ => 'G' }).ToArray());
        return Random(r, flank, 0.4) + a + Random(r, loop, 0.3) + rc + Random(r, flank, 0.4);
    }

    // Short windows (12-30 nt) keep 200 sequences cheap; the structural thresholds are applied identically, so a
    // lowered Ambros floor is not needed: stems of 16 bp need >= 35 nt, which the 30-40 nt windows reach.
    [Test]
    public void FindPreMiRnaHairpinsByMfe_EqualsPerWindowFold_OnRandomSequences()
    {
        var r = new Random(1301);
        int compared = 0, accepted = 0;
        for (int k = 0; k < 200; k++)
        {
            string s = k % 2 == 0 ? Random(r, r.Next(20, 80), r.NextDouble()) : Hairpin(r, r.Next(14, 22), r.Next(3, 10), r.Next(0, 6));
            if (k % 5 == 0) s = s.Replace('U', 'T');
            if (k % 7 == 0) s = s.ToLowerInvariant();
            double mfei = k % 4 == 0 ? 0.3 : 0.85;
            int min = k % 3 == 0 ? 33 : 40, max = min + 12;
            var expected = PerWindowReference(s, min, max, mfei, 3);
            var actual = FindPreMiRnaHairpinsByMfe(s, min, max, mfei).ToList();
            Assert.That(actual, Is.EqualTo(expected), $"sequence {k}: {s}");
            compared++;
            accepted += actual.Count;
        }
        Assert.That(compared, Is.EqualTo(200));
        Assert.That(accepted, Is.GreaterThan(0), "the comparison must include accepted windows");
    }

    // The five real pri-miRNAs of the cleavage tests (hsa-mir-21, let-7a-1, mir-16-1, mir-155, mir-30a): the default scan
    // equals the per-window fold (each ~1 s on 4 cores).
    [TestCase("CAUCGUGACAUCUCCAUGGCUGUACCACCUUGUCGGGUAGCUUAUCAGACUGAUGUUGACUGUUGAAUCUCAUGGCAACACCAGUCGAUGGGCUGUCUGACAUUUUGGUAUCUUUCAUCUGACCAUCCAUAU")]
    [TestCase("CACCAUUCACCCUGGAUGUUCUCUUCACUGUGGGAUGAGGUAGUAGGUUGUAUAGUUUUAGGGUCACACCCACCACUGGGAGAUAACUAUACAAUCUACUGUCUUUCCUAACGUGAUAGAAAAGUCUGCAUCCAGGCGGU")]
    [TestCase("CUUUUUAUUCAUAGCUCUUAUGAUAGCAAUGUCAGCAGUGCCUUAGCAGCACGUAAAUAUUGGCGUUAAGAUUCUAAAAUUAUCUCCAGUAUUAACUGUGCUGCUGAAGUAAGGUUGACCAUACUCUACAGUUGUGUUUUAAUGUAUAU")]
    [TestCase("UAUAUUGCUGUUGACAGUGAGCGACUGUAAACAUCCUCGACUGGAAGCUGUGAAGCCACAGAUGGGCUUUCAGUCGGAUGUUUGCAGCUGCCUACUGCCUCGGACUUCAAG")]
    [TestCase("GAGUGCUGAAGGCUUGCUGUAGGCUGUAUGCUGUUAAUGCUAAUCGUGAUAGGGGUUUUUGCCUCCAACUGACUCCUACAUAUUAGCAUUAACAGUGUAUGAUGCCUGUUACUAGCAUUCACAUG")]
    public void FindPreMiRnaHairpinsByMfe_EqualsPerWindowFold_OnRealPriMiRnas(string pri)
    {
        var expected = PerWindowReference(pri, 55, 120, 0.85, 3);
        var actual = FindPreMiRnaHairpinsByMfe(pri).ToList();
        Assert.That(expected, Is.Not.Empty);
        Assert.That(actual, Is.EqualTo(expected));
    }

    // Duplex loop term: the previous inline implementation (public char kernels + the NNDB 1-nt-bulge state count).
    private static double PreviousDuplexLoopEnergy(string s, int lm, (int, int) outer, (int, int) inner)
    {
        int k = outer.Item1, ko = lm + outer.Item2, i = inner.Item1, io = lm + inner.Item2;
        int n1 = i - k - 1, n2 = ko - io - 1;
        if (n1 == 0 && n2 == 0)
            return Turner2004Parameters.StackingEnergies.TryGetValue($"{s[k]}{s[i]}/{s[ko]}{s[io]}", out double st) ? st : 0.0;
        if (n1 == 0 || n2 == 0)
        {
            int size = n1 + n2, states = 1;
            char bulged = n1 > 0 ? s[k + 1] : s[ko - 1];
            if (size == 1)
            {
                char a = n1 == 1 ? s[k] : s[ko], b = n1 == 1 ? s[i] : s[io], x = n1 == 1 ? s[k + 1] : s[ko - 1];
                states += (a == x ? 1 : 0) + (b == x ? 1 : 0);
            }
            return RnaSecondaryStructure.CalculateBulgeLoopEnergy(size, bulged, s[k], s[ko], s[i], s[io], states, bulgeOn5PrimeStrand: n1 > 0);
        }
        return RnaSecondaryStructure.CalculateInternalLoopEnergy(n1, n2, s[k], s[ko], s[i], s[io], s[k + 1], s[ko - 1], s[i - 1], s[io + 1]);
    }

    [Test]
    public void DuplexLoopEnergy_BitIdenticalToPreviousKernelComposition_AllLoopShapes()
    {
        var method = typeof(Seqeron.Genomics.Annotation.MiRnaAnalyzer).GetMethod("DuplexLoopEnergy", BindingFlags.NonPublic | BindingFlags.Static)!;
        var r = new Random(1302);
        static bool Pairs(char a, char b) => (a, b) is ('A', 'U') or ('U', 'A') or ('G', 'C') or ('C', 'G') or ('G', 'U') or ('U', 'G');
        string Rand(int n, string al) => new(Enumerable.Range(0, n).Select(_ => al[r.Next(al.Length)]).ToArray());

        int tested = 0;
        var shapes = new HashSet<(int, int)>();
        for (int it = 0; it < 200000 && tested < 3000; it++)
        {
            string al = it % 3 == 0 ? "CCCGA" : it % 3 == 1 ? "GUCA" : "ACGU";
            int lm = r.Next(8, 30), lt = r.Next(8, 40);
            string m = Rand(lm, al), t = Rand(lt, al), s = m + t;
            int n1 = it % 5 == 0 ? r.Next(0, 2) : r.Next(0, 8), n2 = it % 5 == 0 ? r.Next(0, 2) : r.Next(0, 8);
            int k = r.Next(0, lm - n1 - 1), i = k + n1 + 1;
            int l = r.Next(0, lt), j = l - n2 - 1;
            if (i >= lm || j < 0 || !Pairs(m[k], t[l]) || !Pairs(m[i], t[j]))
                continue;

            double expected = PreviousDuplexLoopEnergy(s, lm, (k, l), (i, j));
            double actual = (double)method.Invoke(null, new object[] { s, lm, (k, l), (i, j) })!;
            Assert.That(BitConverter.DoubleToInt64Bits(actual), Is.EqualTo(BitConverter.DoubleToInt64Bits(expected)),
                $"{n1}x{n2} {s} lm={lm} outer=({k},{l}) inner=({i},{j})");
            shapes.Add((Math.Min(n1, 6), Math.Min(n2, 6)));
            tested++;
        }
        Assert.That(tested, Is.EqualTo(3000));
        Assert.That(shapes.Count, Is.GreaterThanOrEqualTo(40), "stacks, bulges and interior loops up to 6x6 must all be covered");
    }
}
