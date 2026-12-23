using FsCheck;
using FsCheck.Fluent;
using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.Infrastructure;
using static Seqeron.Genomics.Annotation.MiRnaAnalyzer;

namespace Seqeron.Genomics.Tests.Properties;

/// <summary>
/// Heavy-tier properties and metamorphic relations of the microPred structure features (MIRNA-MICROPRED-001, F58) and of
/// StatisticsHelper.SymmetricEigenvalues. Every invariant follows from the definition (Laplacian spectrum of a tree graph,
/// Fiedler 1973; linearity of the rescaled Turner energy in T), not from observed output.
/// </summary>
[TestFixture]
[Category("Property")]
[Category("Metamorphic")]
[Category("Annotation")]
public class B13HeavyMicroPred
{
    // Random nested structure made of helices of >= 2 pairs only (so the lone-pair rules do not apply), with loops of 0..3
    // unpaired nucleotides per side and hairpins of 3..6.
    private static string RandomStructure(Random r, int depth)
    {
        int stem = r.Next(2, 5);
        string open = new('(', stem), close = new(')', stem);
        int kind = depth <= 0 ? 0 : r.Next(4);
        if (kind == 0)
            return open + new string('.', r.Next(3, 7)) + close;
        if (kind == 1)
            return open + new string('.', r.Next(0, 4)) + RandomStructure(r, depth - 1) + new string('.', r.Next(0, 4)) + close;
        int branches = r.Next(2, 4);
        var inner = new System.Text.StringBuilder();
        for (int b = 0; b < branches; b++)
            inner.Append(new string('.', r.Next(0, 3))).Append(RandomStructure(r, depth - 1));
        return open + inner + new string('.', r.Next(0, 3)) + close;
    }

    private static Arbitrary<string> StructureArb() =>
        Gen.Choose(0, 1_000_000).Select(seed => RandomStructure(new Random(seed), 3)).ToArbitrary();

    // Chain of k two-nucleotide bulges: path graph P(k+2).
    [FsCheck.NUnit.Property(MaxTest = 120)]
    public Property Df_BulgeChain_EqualsPathGraphFormula()
        => Prop.ForAll(Gen.Choose(0, 40).ToArbitrary(), k =>
        {
            string s = string.Concat(Enumerable.Repeat("((..", k)) + "((...))" + string.Concat(Enumerable.Repeat("))", k));
            return (Math.Abs(CalculateMicroPredFiedlerValue(s) - (2 - 2 * Math.Cos(Math.PI / (k + 2)))) < 1e-10).Label($"k={k}");
        });

    // 0 < dF <= 2 for a tree graph with >= 2 vertices (Fiedler 1973: a(G) <= n/(n-1) * min degree; leaves have degree 1, and a
    // tree has a(G) <= 1 for n >= 3 vertices); relabelled brackets, trailing and leading exterior dots do not change it.
    [FsCheck.NUnit.Property(MaxTest = 200)]
    public Property Df_RandomNestedStructures_BoundedAndInvariant()
        => Prop.ForAll(StructureArb(), s =>
        {
            double df = CalculateMicroPredFiedlerValue(s);
            bool ok = df > 0 && df <= 2 + 1e-12;
            ok &= Math.Abs(CalculateMicroPredFiedlerValue(s.Replace('(', '[').Replace(')', ']')) - df) < 1e-12;
            ok &= Math.Abs(CalculateMicroPredFiedlerValue(s + "...") - df) < 1e-12;
            ok &= Math.Abs(CalculateMicroPredFiedlerValue("..." + s + "..") - df) < 1e-12;
            ok &= Math.Abs(CalculateMicroPredFiedlerValue(s) - df) == 0;
            return ok.Label($"{s} -> {df}");
        });

    // Absorbing a 1x1 mismatch into a helix leaves the graph unchanged: insert ".(" ... ").": replace a helix pair step.
    [FsCheck.NUnit.Property(MaxTest = 150)]
    public Property Df_OneByOneMismatchInsideHelix_DoesNotChangeGraph()
        => Prop.ForAll(StructureArb(), s =>
        {
            int i = s.IndexOf("((", StringComparison.Ordinal);
            int j = FindPartner(s, i);
            if (j < 0 || s[j - 1] != ')') return true.Label("skip");
            // "((" ... "))" -> "(" "." "(" ... ")" "." ")" is a 1x1 mismatch between the two outer pairs
            string t = s[..(i + 1)] + "." + s[(i + 1)..j] + "." + s[j..];
            return (Math.Abs(CalculateMicroPredFiedlerValue(t) - CalculateMicroPredFiedlerValue(s)) < 1e-12).Label($"{s} / {t}");
        });

    private static int FindPartner(string s, int open)
    {
        int depth = 0;
        for (int k = open; k < s.Length; k++)
        {
            if (s[k] == '(') depth++;
            else if (s[k] == ')' && --depth == 0) return k;
        }
        return -1;
    }

    // Fuzz: arbitrary strings over the bracket alphabet are either rejected with ArgumentException or give a finite value in [0, 2].
    [FsCheck.NUnit.Property(MaxTest = 400)]
    public Property Df_ArbitraryBracketStrings_NeverCrash()
    {
        var arb = (from len in Gen.Choose(0, 40)
                   from ch in Gen.Elements("..()()[]".ToCharArray()).ArrayOf(len)
                   select new string(ch)).ToArbitrary();
        return Prop.ForAll(arb, s =>
        {
            try
            {
                double v = CalculateMicroPredFiedlerValue(s);
                return (double.IsFinite(v) && v >= 0 && v <= 2 + 1e-12).Label(s);
            }
            catch (ArgumentException)
            {
                return true.Label("rejected " + s);
            }
        });
    }

    // dS: the rescaled energy is linear in T, so the free energy at a third temperature lies on the line through two others
    // (away from 37 C, where the tabulated model is rounded to 0.01); dS equals 1000 (dH - dG)/310.15; T = U and case do not matter.
    [FsCheck.NUnit.Property(MaxTest = 60)]
    public Property Entropy_RandomHairpins_LinearModelAndNormalisation()
    {
        var arb = Gen.Choose(0, 1_000_000).Select(seed =>
        {
            var r = new Random(seed);
            string left = B13HeavyData.Rna(r, 6, 12);
            string loop = B13HeavyData.Rna(r, 4, 8);
            string right = new(left.Reverse().Select(c => c switch { 'A' => 'U', 'U' => 'A', 'G' => 'C', _ => 'G' }).ToArray());
            return left + loop + right;
        }).ToArbitrary();
        return Prop.ForAll(arb, seq =>
        {
            var f = ComputeMicroPredStructureFeatures(seq);
            bool ok = double.IsFinite(f.Ds) && f.Df >= 0 && f.Df <= 2 + 1e-12;
            ok &= Math.Abs(f.Ds - 1000.0 * (f.Enthalpy - f.FreeEnergy) / 310.15) < 1e-9;
            ok &= Math.Abs(f.DsPerLength - f.Ds / seq.Length) < 1e-12;
            double g1 = RnaSecondaryStructure.CalculateFreeEnergy(seq, f.DotBracket, 290.15);
            double g2 = RnaSecondaryStructure.CalculateFreeEnergy(seq, f.DotBracket, 300.15);
            double g3 = RnaSecondaryStructure.CalculateFreeEnergy(seq, f.DotBracket, 330.15);
            ok &= Math.Abs(g3 - (g1 + (g2 - g1) * 4.0)) < 1e-9;   // (330.15 - 290.15) / (300.15 - 290.15) = 4
            var dna = ComputeMicroPredStructureFeatures(B13HeavyData.ToDna(seq).ToLowerInvariant(), f.DotBracket);
            ok &= dna.Ds == f.Ds && dna.Df == f.Df;
            return ok.Label(seq);
        });
    }

    // Eigenvalue solver: trace and Frobenius norm are preserved, the spectrum is ascending and invariant under a permutation
    // similarity P A P^T.
    [FsCheck.NUnit.Property(MaxTest = 150)]
    public Property SymmetricEigenvalues_TraceNormPermutationInvariants()
        => Prop.ForAll(Gen.Choose(0, 1_000_000).ToArbitrary(), seed =>
        {
            var r = new Random(seed);
            int n = r.Next(1, 12);
            var a = new double[n, n];
            for (int i = 0; i < n; i++)
                for (int j = i; j < n; j++)
                    a[i, j] = a[j, i] = Math.Round((r.NextDouble() - 0.5) * 20, 3);
            double[] w = StatisticsHelper.SymmetricEigenvalues(a);
            double trace = Enumerable.Range(0, n).Sum(i => a[i, i]);
            double frob = Enumerable.Range(0, n).SelectMany(i => Enumerable.Range(0, n).Select(j => a[i, j] * a[i, j])).Sum();
            int[] perm = Enumerable.Range(0, n).OrderBy(_ => r.Next()).ToArray();
            var b = new double[n, n];
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++)
                    b[i, j] = a[perm[i], perm[j]];
            double[] wb = StatisticsHelper.SymmetricEigenvalues(b);
            bool ok = Math.Abs(w.Sum() - trace) < 1e-9 && Math.Abs(w.Sum(x => x * x) - frob) < 1e-8 * Math.Max(1, frob);
            ok &= w.Zip(w.Skip(1), (x, y) => x <= y).All(v => v);
            ok &= w.Zip(wb, (x, y) => Math.Abs(x - y)).All(d => d < 1e-9);
            return ok.Label($"seed={seed} n={n}");
        });

    // Laplacian of a random tree: smallest eigenvalue 0, second in (0, n/(n-1)] (Fiedler 1973, min degree 1), all >= 0.
    [FsCheck.NUnit.Property(MaxTest = 150)]
    public Property SymmetricEigenvalues_RandomTreeLaplacian_FiedlerBounds()
        => Prop.ForAll(Gen.Choose(0, 1_000_000).ToArbitrary(), seed =>
        {
            var r = new Random(seed);
            int n = r.Next(2, 30);
            var lap = new double[n, n];
            for (int v = 1; v < n; v++)
            {
                int u = r.Next(v);
                lap[u, u]++; lap[v, v]++; lap[u, v]--; lap[v, u]--;
            }
            double[] w = StatisticsHelper.SymmetricEigenvalues(lap);
            bool ok = Math.Abs(w[0]) < 1e-10 && w[1] > 1e-6 && w[1] <= (double)n / (n - 1) + 1e-9 && w.All(x => x > -1e-10);
            return ok.Label($"seed={seed} n={n} w1={w[1]}");
        });
}
