using ProductMatch = SuffixTree.Esa.StrandMatch;

namespace SuffixTree.Esa.Tests.S3.Wide;

/// <summary>The tallies of one run, one per definition (the lines <c>S33-REPORT</c> print them).</summary>
internal sealed class Tallies
{
    private readonly Dictionary<string, Tally> _byDefinition = new(StringComparer.Ordinal);

    internal Tally Of(string definition)
    {
        if (!_byDefinition.TryGetValue(definition, out Tally? t)) _byDefinition[definition] = t = new Tally();
        return t;
    }

    internal long Differences => _byDefinition.Values.Sum(t => t.Differences);

    internal string? First => _byDefinition.Values.Select(t => t.First).FirstOrDefault(f => f is not null);

    internal void Report(string stage, string backing)
    {
        foreach ((string definition, Tally t) in _byDefinition.OrderBy(p => p.Key, StringComparer.Ordinal)) WideRun.Report(definition, stage, backing, t);
    }
}

/// <summary>The comparisons that the default stage and the Exhaustive category share: the 64-bit code against the `int` code, the by-definition code and the S3.2 strand members.</summary>
internal static class WideChecks
{
    private static readonly MumUniqueness[] Uniquenesses = [MumUniqueness.Both, MumUniqueness.Reference];

    // ------------------------------------------------------------------------------------------------------------------------ the `int` code

    /// <summary>MEM, MUM (both uniquenesses), anchors and the LCS family of one case through the three instantiations against the `int` code of the same tree.</summary>
    internal static void AgainstTheIntCode(Tallies tallies, QueryCase c, EsaSuffixTree tree, string where)
    {
        string label = $"{c} {where}";
        foreach (WideVariant v in WideRun.Variants)
        {
            Compare(tallies.Of("mem"), label, v, WideRun.IntMem(tree, c.Query, c.MinLength), WideRun.Mem(tree, c.Query, c.MinLength, v));
            foreach (MumUniqueness u in Uniquenesses)
                Compare(tallies.Of(u == MumUniqueness.Both ? "mum-both" : "mum-reference"), label, v, WideRun.IntMum(tree, c.Query, c.MinLength, u), WideRun.Mum(tree, c.Query, c.MinLength, u, v));
            Compare(tallies.Of("anchors"), label, v, WideRun.IntAnchors(tree, c.Query, c.MinLength), WideRun.Anchors(tree, c.Query, c.MinLength, v));
        }

        // the order of the suffix array is the same set
        List<WideMatch> sorted = WideRun.Mem(tree, c.Query, c.MinLength, WideVariant.Public);
        List<WideMatch> unordered = WideRun.Mem(tree, c.Query, c.MinLength, WideVariant.Public, MatchOrder.SuffixArray);
        Tally order = tallies.Of("mem-suffix-array-order");
        order.Count(1, 1, unordered.Count);
        unordered.Sort(static (a, b) => a.PositionInQuery != b.PositionInQuery ? a.PositionInQuery.CompareTo(b.PositionInQuery) : a.PositionInText.CompareTo(b.PositionInText));
        if (WideRun.Diff(sorted, unordered) is { } d) order.Differ($"{label}: {d}");
        Lcs(tallies, c, tree, where);
    }

    private static void Compare(Tally tally, string label, WideVariant v, List<WideMatch> expected, List<WideMatch> actual)
    {
        tally.Count(1, 1, expected.Count);
        if (WideRun.Diff(expected, actual) is { } d) tally.Differ($"{label} [{v}]: {d}");
    }

    /// <summary>The LCS family against the `int` code: the string, the info, all, all distinct, and the two passes of the engine on the narrow and the long instantiation.</summary>
    internal static void Lcs(Tallies tallies, QueryCase c, EsaSuffixTree tree, string where)
    {
        Tally t = tallies.Of("lcs");
        string label = $"{c} {where}";
        ReadOnlySpan<char> other = c.Query;
        (string Substring, int PositionInText, int PositionInOther) info = tree.LongestCommonSubstringInfo(c.Query);
        (string Substring, long PositionInText, long PositionInOther) wideInfo = WideMatching.LongestCommonSubstringInfo(tree, other);
        t.Count(1, 1, 4);
        if (wideInfo != (info.Substring, (long)info.PositionInText, (long)info.PositionInOther)) t.Differ($"{label}: info {wideInfo} against {info}");
        if (WideMatching.LongestCommonSubstring(tree, other) != tree.LongestCommonSubstring(c.Query)) t.Differ($"{label}: the string");
        (string s, IReadOnlyList<int> inText, IReadOnlyList<int> inOther) = tree.FindAllLongestCommonSubstrings(c.Query);
        (string ws, IReadOnlyList<long> wText, IReadOnlyList<long> wOther) = WideMatching.FindAllLongestCommonSubstrings(tree, other);
        if (ws != s || !wText.SequenceEqual(inText.Select(p => (long)p)) || !wOther.SequenceEqual(inOther.Select(p => (long)p))) t.Differ($"{label}: all positions");
        var intDistinct = tree.FindAllDistinctLongestCommonSubstrings(c.Query);
        var wideDistinct = WideMatching.FindAllDistinctLongestCommonSubstrings(tree, other);
        bool same = intDistinct.Count == wideDistinct.Count;
        for (int i = 0; same && i < intDistinct.Count; i++)
        {
            same = intDistinct[i].Substring == wideDistinct[i].Substring
                && intDistinct[i].PositionsInText.Select(p => (long)p).SequenceEqual(wideDistinct[i].PositionsInText)
                && intDistinct[i].PositionsInOther.Select(p => (long)p).SequenceEqual(wideDistinct[i].PositionsInOther);
        }

        if (!same) t.Differ($"{label}: all distinct");
        List<(long Query, List<long> Text)> expectedEnds = WideRun.IntLcsEnds(tree, c.Query);
        foreach (WideVariant v in tree.Index.IsNarrow ? new[] { WideVariant.Narrow, WideVariant.Long } : new[] { WideVariant.Long })
        {
            (LcsSummary first, LcsListSink sink) = WideRun.Lcs(tree, other, v);
            t.Count(0, 0, 2 + sink.Ends.Count);
            if (info.Substring.Length != first.Length || (first.Length > 0 && (first.QueryStart != info.PositionInOther || first.TextPosition != info.PositionInText)) || (first.Length == 0 && (first.QueryStart != -1 || first.TextPosition != -1)))
                t.Differ($"{label} [{v}]: first {first} against {info}");
            bool endsEqual = sink.Ends.Count == expectedEnds.Count;
            for (int i = 0; endsEqual && i < expectedEnds.Count; i++)
            {
                List<long> text = [.. sink.Texts[i]];
                text.Sort();
                endsEqual = sink.Ends[i].Query == expectedEnds[i].Query && sink.Ends[i].Length == first.Length && sink.Ends[i].Announced == text.Count && text.SequenceEqual(expectedEnds[i].Text);
            }

            if (!endsEqual) t.Differ($"{label} [{v}]: the occurrences of the longest common substrings");
        }
    }

    // ------------------------------------------------------------------------------------------------------------------------ the by-definition code

    internal static void AgainstTheDefinition(Tallies tallies, QueryCase c, EsaSuffixTree tree, string where)
    {
        var text = new StringTextSource(c.Text);
        string label = $"{c} {where}";
        List<WideMatch> mem = WideRun.Of(SuffixTreeAlgorithms.FindMaximalExactMatchesByDefinition(text, c.Query, c.MinLength));
        foreach (WideVariant v in new[] { WideVariant.Public, WideVariant.Long })
        {
            Compare(tallies.Of("mem-by-definition"), label, v, mem, WideRun.Mem(tree, c.Query, c.MinLength, v));
            foreach (MumUniqueness u in Uniquenesses)
                Compare(tallies.Of("mum-by-definition"), label, v, WideRun.Of(SuffixTreeAlgorithms.FindMaximalUniqueMatchesByDefinition(text, c.Query, c.MinLength, u)), WideRun.Mum(tree, c.Query, c.MinLength, u, v));
        }
    }

    // ------------------------------------------------------------------------------------------------------------------------ the strands

    internal static StrandMode ModeOf(OracleStrandMode mode) => mode switch { OracleStrandMode.Forward => StrandMode.Forward, OracleStrandMode.Reverse => StrandMode.Reverse, _ => StrandMode.Both };

    internal static StrandAlphabet AlphabetOf(OracleAlphabet alphabet) => alphabet.Name == "Rna" ? StrandAlphabet.Rna : StrandAlphabet.Dna;

    private static List<(bool Reverse, long TextStart, long QueryStart, long Length, long ForwardQueryStart)> Key(IEnumerable<ProductMatch> m)
        => [.. m.Select(x => (x.Strand == Strand.Reverse, x.TextStart, x.QueryStart, (long)x.Length, x.ForwardQueryStart))];

    private static List<(bool Reverse, long TextStart, long QueryStart, long Length, long ForwardQueryStart)> Key(IEnumerable<S3.StrandMatch> m)
        => [.. m.Select(x => (x.Strand == OracleStrand.Reverse, (long)x.TextStart, (long)x.QueryStart, (long)x.Length, (long)x.ForwardQueryStart))];

    /// <summary>The strand overloads on the 64-bit walk against the S3.2 members (the 32-bit walk over a reverse-complement string) and the oracle: MEM, MUM both and reference, on one mode; a refusal against a refusal, by name.</summary>
    internal static void StrandCase(Tallies tallies, StrandCase c, EsaSuffixTree tree, OracleStrandMode om, string where)
    {
        StrandMode mode = ModeOf(om);
        StrandAlphabet alphabet = AlphabetOf(c.Alphabet);
        for (int kind = 0; kind < 3; kind++)
        {
            MumUniqueness u = kind == 2 ? MumUniqueness.Reference : MumUniqueness.Both;
            Tally t = tallies.Of(kind == 0 ? "strand-mem" : kind == 1 ? "strand-mum-both" : "strand-mum-reference");
            IReadOnlyList<S3.StrandMatch>? oracle = null;
            try { oracle = kind == 0 ? StrandsByDefinition.Mems(c.Text, c.Query, c.MinLength, om, c.Alphabet) : StrandsByDefinition.Mums(c.Text, c.Query, c.MinLength, u, om, c.Alphabet); }
            catch (ArgumentException) { /* the oracle refuses a query letter without a complement */ }

            IReadOnlyList<ProductMatch>? product = null;
            IReadOnlyList<ProductMatch>? s32 = null;
            string? refusal = null;
            try
            {
                product = kind == 0 ? tree.FindMaximalExactMatchesToList(c.Query.AsSpan(), c.MinLength, mode, alphabet) : tree.FindMaximalUniqueMatchesToList(c.Query.AsSpan(), c.MinLength, mode, alphabet, u);
            }
            catch (ArgumentException e) { refusal = e.Message; }

            try { s32 = kind == 0 ? tree.FindMaximalExactMatches(c.Query, c.MinLength, mode, alphabet) : tree.FindMaximalUniqueMatches(c.Query, c.MinLength, mode, alphabet, u); }
            catch (ArgumentException e) { if (refusal is not null && WithoutParameter(e.Message) != WithoutParameter(refusal)) t.Differ($"{c} {om} {where}: the refusal differs from the S3.2 member's: {refusal} against {e.Message}"); }

            t.Count(1, 1, (4L * (oracle?.Count ?? 0)) + 1);
            if ((oracle is null) != (product is null) || (product is null) != (s32 is null))
            {
                t.Differ($"{c} {om} kind {kind} {where}: refusal differs (oracle refused: {oracle is null}, product: {refusal ?? "answered"}, S3.2: {(s32 is null ? "refused" : "answered")})");
                continue;
            }

            if (oracle is null) continue;
            var expected = Key(oracle);
            if (!expected.SequenceEqual(Key(product!))) t.Differ($"{c} {om} kind {kind} {where}: {string.Join(' ', product!)} against the oracle {string.Join(' ', expected)}");
            if (!Key(s32!).SequenceEqual(Key(product!))) t.Differ($"{c} {om} kind {kind} {where}: the S3.2 member differs from the 64-bit one");
        }
    }

    /// <summary>The text of a refusal without the name of the parameter that the framework appends (the S3.2 member names its own parameter, the 64-bit one its own).</summary>
    internal static string WithoutParameter(string message)
    {
        int at = message.IndexOf(" (Parameter", StringComparison.Ordinal);
        return at < 0 ? message : message[..at];
    }

    /// <summary>The cases of one alphabet, as the strand tests of S3.2 draw them.</summary>
    internal static IEnumerable<StrandCase> StrandCases(bool rna, ulong seed, int count)
    {
        string[] dnaFamilies = [.. S3Cases.StrandFamilies.Where(f => f != "strand/rna")];
        for (int i = 0; i < count; i++) yield return S3Cases.StrandCaseOf(rna ? "strand/rna" : dnaFamilies[i % dnaFamilies.Length], seed, i);
    }
}
