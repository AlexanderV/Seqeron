#pragma warning disable
#nullable disable
// ST-S3 work package S3-0, row M6 (pre-registered in PROGRESS-S3.md): are the supermaximal exact matches (SMEM) of the bwa / Li definition and the ESA definition the same set?
//
// Three sets of query intervals [i, j) are computed independently for the same (text, query, L) and compared:
//   (i)   the definition of Li (2013, "Aligning sequence reads ... with BWA-MEM" and bwa fastmap): the inclusion-maximal elements of the family F of all query intervals whose
//         string occurs in the text. F is closed under taking sub-intervals, so an element is inclusion-maximal exactly when F holds neither [i-1, j) nor [i, j+1); each member of F is
//         decided by a substring search of the text (no suffix array, no ms[]).
//   (ii)  the rule on ms[] (ESA): the interval (i, i + ms[i]) with ms[i] >= 1 whose right end is larger than that of i - 1, with ms[] from the production suffix-link walk.
//   (iii) the MEM list of the repository's definition-level code (SuffixTreeAlgorithms.FindMaximalExactMatchesByDefinition, minLength 1), reduced to the intervals that no other MEM
//         interval strictly contains.
// All three are filtered to length >= L. The command prints the counts and the first counterexample, if any.
//
// command:  smem [--cases 100000 --seed 6]
using SuffixTree;

namespace SuffixTree.Esa.S3Probe;

internal static class SmemProbe
{
    internal static int Run(Opts o)
    {
        int cases = o.Int("cases", 100000), seed = o.Int("seed", 6);
        var rng = new Random(seed);
        long done = 0, intervals = 0, d12 = 0, d13 = 0, d23 = 0, adversarial = 0;
        string first = null;
        for (int c = 0; c < cases; c++)
        {
            string text, query;
            int L = rng.Next(1, 9);
            if (c % 10 == 9)
            {
                // adversarial families of M1 (n <= 300), the queries of M1
                text = MsProbe.MakeText(rng, c / 10);
                var qs = MsProbe.MakeQueries(rng, text).ToArray();
                query = qs[rng.Next(qs.Length)];
                adversarial++;
            }
            else
            {
                int alpha = new[] { 2, 4, 20 }[rng.Next(3)];
                int n = rng.Next(1, 61), m = rng.Next(1, 61);
                text = new string(Enumerable.Range(0, n).Select(_ => (char)('A' + rng.Next(alpha))).ToArray());
                query = rng.Next(3) == 0
                    ? new string(Enumerable.Range(0, m).Select(_ => (char)('A' + rng.Next(alpha))).ToArray())
                    : Mutate(text, rng, alpha, m);
            }
            var a = Definition(text, query, L);
            var b = RuleOnMs(text, query, L);
            var d = ByMemList(text, query, L);
            done++;
            intervals += a.Count;
            if (!a.SetEquals(b)) { d12++; first ??= Describe("definition vs rule on ms", text, query, L, a, b); }
            if (!a.SetEquals(d)) { d13++; first ??= Describe("definition vs MEM list", text, query, L, a, d); }
            if (!b.SetEquals(d)) { d23++; first ??= Describe("rule on ms vs MEM list", text, query, L, b, d); }
        }
        Out.Hdr($"M6: {done} cases (seed {seed}; {adversarial} adversarial), {intervals} supermaximal intervals in the definition's sets");
        Out.Row("M6", "cases", done, "count");
        Out.Row("M6", "intervals (definition)", intervals, "count");
        Out.Row("M6", "cases where definition != rule on ms", d12, "count");
        Out.Row("M6", "cases where definition != MEM list", d13, "count");
        Out.Row("M6", "cases where rule on ms != MEM list", d23, "count");
        if (first != null) Out.Hdr("first counterexample: " + first);
        return d12 + d13 + d23 == 0 ? 0 : 1;
    }

    private static string Mutate(string text, Random r, int alpha, int m)
    {
        int w = Math.Min(text.Length, m);
        int at = r.Next(0, text.Length - w + 1);
        var s = text.Substring(at, w).ToCharArray();
        for (int i = 0; i < s.Length; i++) if (r.Next(12) == 0) s[i] = (char)('A' + r.Next(alpha));
        return new string(s);
    }

    private static string Describe(string what, string text, string query, int L, HashSet<(int, int)> x, HashSet<(int, int)> y)
        => $"{what}: text '{text}' query '{query}' L={L}: left {{{string.Join(' ', x.OrderBy(v => v))}}} right {{{string.Join(' ', y.OrderBy(v => v))}}}";

    /// <summary>(i) the inclusion-maximal members of F, decided by substring search.</summary>
    private static HashSet<(int, int)> Definition(string text, string q, int L)
    {
        int m = q.Length;
        bool In(int i, int j) => i >= 0 && j <= m && i < j && text.Contains(q.AsSpan(i, j - i), StringComparison.Ordinal);
        var res = new HashSet<(int, int)>();
        for (int i = 0; i < m; i++)
            for (int j = i + 1; j <= m; j++)
            {
                if (!In(i, j)) break; // F is closed under sub-intervals: no longer interval from i is in F
                if (In(i - 1, j) || In(i, j + 1)) continue;
                if (j - i >= L) res.Add((i, j));
            }
        return res;
    }

    /// <summary>(ii) the rule on ms[] of the production walk.</summary>
    private static HashSet<(int, int)> RuleOnMs(string text, string q, int L)
    {
        using EsaSuffixTree tree = EsaSuffixTreeFactory.CreateEsa(text);
        EsaNavigator nav = tree.Index.CreateNavigator();
        var ms = new int[q.Length];
        var sink = new ArraySink { A = ms };
        MsCore.WalkLinks(ref nav, q, ref sink);
        var res = new HashSet<(int, int)>();
        int prevEnd = 0;
        for (int i = 0; i < q.Length; i++)
        {
            int end = i + ms[i];
            if (ms[i] >= 1 && end > prevEnd && ms[i] >= L) res.Add((i, end));
            if (end > prevEnd) prevEnd = end;
        }
        return res;
    }

    /// <summary>(iii) the intervals of the MEM list that no other MEM interval strictly contains.</summary>
    private static HashSet<(int, int)> ByMemList(string text, string q, int L)
    {
        var mems = SuffixTreeAlgorithms.FindMaximalExactMatchesByDefinition(new StringTextSource(text), q, 1);
        var iv = mems.Select(x => (x.PositionInQuery, x.PositionInQuery + x.Length)).Distinct().ToList();
        var res = new HashSet<(int, int)>();
        foreach (var (a, b) in iv)
        {
            bool contained = iv.Any(t => (t.Item1 != a || t.Item2 != b) && t.Item1 <= a && b <= t.Item2);
            if (!contained && b - a >= L) res.Add((a, b));
        }
        return res;
    }
}
