using SuffixTree.Esa.Tests.External;
using ProductMatch = SuffixTree.Esa.StrandMatch;

namespace SuffixTree.Esa.Tests.S3.Strands;

/// <summary>
/// The glue of the tests of work package S3.2 (the strand layer): the mapping of the oracle's enums to the product's, the streams of cases per alphabet, the two kinds of tree (in memory and over an opened container),
/// the comparisons of the product with the S3.1 oracle <see cref="StrandsByDefinition"/> (they call it, they do not copy it) and the printed line of the registered row R2 (<c>S32-REPORT</c>).
/// </summary>
internal static class StrandSupport
{
    /// <summary>Every <see cref="ContainerStride"/>-th case of the default stage is also run over an opened container (the rest in memory only).</summary>
    internal const int ContainerStride = 12;

    internal static StrandMode ModeOf(OracleStrandMode mode) => mode switch
    {
        OracleStrandMode.Forward => StrandMode.Forward,
        OracleStrandMode.Reverse => StrandMode.Reverse,
        _ => StrandMode.Both,
    };

    internal static StrandAlphabet AlphabetOf(OracleAlphabet alphabet) => alphabet.Name == "Rna" ? StrandAlphabet.Rna : StrandAlphabet.Dna;

    internal static Strand StrandOf(OracleStrand strand) => strand == OracleStrand.Forward ? Strand.Forward : Strand.Reverse;

    /// <summary>The stream of one alphabet: Rna is the family <c>strand/rna</c>, Dna the other five families of <see cref="S3Cases"/> in turn; a case is a pure function of (family, seed, index).</summary>
    internal static IEnumerable<StrandCase> Cases(bool rna, ulong seed, int count)
    {
        string[] dnaFamilies = [.. S3Cases.StrandFamilies.Where(f => f != "strand/rna")];
        for (int i = 0; i < count; i++)
            yield return S3Cases.StrandCaseOf(rna ? "strand/rna" : dnaFamilies[i % dnaFamilies.Length], seed, i);
    }

    internal static EsaSuffixTree Memory(string text) => EsaSuffixTreeFactory.CreateEsa(text);

    /// <summary>The same text through a container written and opened by the long entry (null for a text that a container cannot hold: a code unit above 255).</summary>
    internal static EsaSuffixTree? Container(string text) => SesaTestFile.IsByteText(text) ? SesaTestFile.FileTree(text, longEntry: true) : null;

    internal static void Report(string definition, string stage, string alphabet, string backing, Tally tally)
        => TestContext.Out.WriteLine($"S32-REPORT definition={definition} stage={stage} alphabet={alphabet} backing={backing} cases={tally.Cases} patterns={tally.Queries} values={tally.Positions} differences={tally.Differences}");

    /// <summary>The first letter of <paramref name="s"/> (by index) that the alphabet has no complement for, or -1.</summary>
    internal static int FirstRefused(OracleAlphabet alphabet, string s)
    {
        for (int i = 0; i < s.Length; i++)
        {
            if (!alphabet.TryComplement(s[i], out _)) return i;
        }

        return -1;
    }

    /// <summary>Whether the message of a refusal names the letter, its code and its index (the oracle's own sentence says <c>'X' (U+0058) at index 2</c>).</summary>
    internal static bool NamesTheLetter(string message, string s, int index)
        => message.Contains($"'{s[index]}'", StringComparison.Ordinal) && message.Contains($"U+{(int)s[index]:X4}", StringComparison.Ordinal) && message.Contains($"index {index}", StringComparison.Ordinal);

    // ---------------------------------------------------------------------------------------------------------------------------- count and exists

    /// <summary>Count and exists of one case on one mode against the oracle (a refusal against a refusal, by name); the identities of the registered row.</summary>
    internal static void CheckCount(Tally tally, StrandCase c, EsaSuffixTree tree, OracleStrandMode om, string where)
    {
        StrandMode mode = ModeOf(om);
        StrandAlphabet alphabet = AlphabetOf(c.Alphabet);
        IReadOnlyList<OracleHit>? oracle = null;
        try { oracle = StrandsByDefinition.Locate(c.Text, c.Pattern, om, c.Alphabet); }
        catch (ArgumentException) { /* the oracle refuses: the product must too */ }

        tally.Count(1, 1, 2);
        if (oracle is null)
        {
            CheckRefusal(tally, c, tree, om, where);
            return;
        }

        long count = tree.LongCount(c.Pattern, mode, alphabet);
        bool exists = tree.Exists(c.Pattern, mode, alphabet);
        if (count != oracle.Count) tally.Differ($"{c} {om} {where}: count {count} against the oracle {oracle.Count}");
        if (exists != (oracle.Count > 0)) tally.Differ($"{c} {om} {where}: exists {exists} against the oracle {oracle.Count > 0}");
        if (om == OracleStrandMode.Both) CheckIdentity(tally, c, tree, count, where);
    }

    /// <summary>count(Both) = count(p) + count(rc p), and a pattern that is its own reverse complement is counted twice.</summary>
    private static void CheckIdentity(Tally tally, StrandCase c, EsaSuffixTree tree, long both, string where)
    {
        StrandAlphabet alphabet = AlphabetOf(c.Alphabet);
        string rc = alphabet.ReverseComplement(c.Pattern);
        long forward = tree.LongCount(c.Pattern, StrandMode.Forward, alphabet);
        long reverseOfRc = tree.LongCount(rc, StrandMode.Forward, alphabet);
        tally.Count(0, 0, 3);
        if (both != forward + reverseOfRc) tally.Differ($"{c} {where}: count(Both) {both} against count(p) + count(rc p) = {forward} + {reverseOfRc}");
        if (string.Equals(rc, c.Pattern, StringComparison.Ordinal) && both != 2 * forward) tally.Differ($"{c} {where}: a palindrome counted {both} times for {forward} occurrences");
    }

    /// <summary>The oracle refused: every member of the product refuses with the first letter (by index) that has no complement, by name.</summary>
    private static void CheckRefusal(Tally tally, StrandCase c, EsaSuffixTree tree, OracleStrandMode om, string where)
    {
        StrandMode mode = ModeOf(om);
        StrandAlphabet alphabet = AlphabetOf(c.Alphabet);
        int bad = FirstRefused(c.Alphabet, c.Pattern);
        if (bad < 0)
        {
            tally.Differ($"{c} {om} {where}: the oracle refused a pattern whose letters all have a complement");
            return;
        }

        var spans = new StrandHit[4];
        foreach ((string name, Action call) in new (string, Action)[]
        {
            ("LongCount", () => tree.LongCount(c.Pattern, mode, alphabet)),
            ("Exists", () => tree.Exists(c.Pattern, mode, alphabet)),
            ("Locate", () => tree.Locate(c.Pattern, mode, alphabet, 0, spans)),
        })
        {
            try
            {
                call();
                tally.Differ($"{c} {om} {where}: {name} did not refuse");
            }
            catch (ArgumentException e)
            {
                if (!NamesTheLetter(e.Message, c.Pattern, bad)) tally.Differ($"{c} {om} {where}: the refusal of {name} does not name the letter at index {bad}: {e.Message}");
            }
        }
    }

    // ---------------------------------------------------------------------------------------------------------------------------- locate

    /// <summary>The hits of one case on one mode against the oracle: the strands, <c>TextStart</c>, <c>Length</c>, <c>StrandStart</c>, the order of the groups, as sets within a strand.</summary>
    internal static void CheckLocate(Tally tally, StrandCase c, EsaSuffixTree tree, OracleStrandMode om, string where)
    {
        IReadOnlyList<OracleHit>? oracle = null;
        try { oracle = StrandsByDefinition.Locate(c.Text, c.Pattern, om, c.Alphabet); }
        catch (ArgumentException) { /* refusals are compared by CheckCount */ }

        if (oracle is null) return;
        var buffer = new StrandHit[oracle.Count + 3];
        int written = tree.Locate(c.Pattern, ModeOf(om), AlphabetOf(c.Alphabet), 0, buffer);
        tally.Count(1, 1, (3L * oracle.Count) + 1);
        if (written != oracle.Count)
        {
            tally.Differ($"{c} {om} {where}: {written} hits written against the oracle {oracle.Count}");
            return;
        }

        string? difference = Compare(buffer.AsSpan(0, written), oracle);
        if (difference is not null) tally.Differ($"{c} {om} {where}: {difference}");
    }

    /// <summary>Null when the hits equal the oracle's (forward group first, each group as a set ordered by text start); otherwise what differs.</summary>
    internal static string? Compare(ReadOnlySpan<StrandHit> hits, IReadOnlyList<OracleHit> oracle)
    {
        int forwardCount = oracle.Count(h => h.Strand == OracleStrand.Forward);
        for (int i = 0; i < hits.Length; i++)
        {
            Strand expected = i < forwardCount ? Strand.Forward : Strand.Reverse;
            if (hits[i].Strand != expected) return $"hit {i} is on the strand {hits[i].Strand}: the forward hits come first, then the reverse hits";
        }

        foreach (OracleStrand strand in new[] { OracleStrand.Forward, OracleStrand.Reverse })
        {
            (long, int, long)[] want = [.. oracle.Where(h => h.Strand == strand).Select(h => (h.TextStart, h.Length, h.StrandStart)).Order()];
            (long, int, long)[] got = [.. hits.ToArray().Where(h => h.Strand == StrandOf(strand)).Select(h => (h.TextStart, h.Length, h.StrandStart)).Order()];
            if (!want.SequenceEqual(got)) return $"{strand}: {string.Join(' ', got)} against the oracle {string.Join(' ', want)}";
        }

        return null;
    }

    // ---------------------------------------------------------------------------------------------------------------------------- matches of a query

    private static IReadOnlyList<Comparable> Oracle(StrandCase c, int kind, OracleStrandMode om)
    {
        if (kind == 0) return StrandsByDefinition.Mems(c.Text, c.Query, c.MinLength, om, c.Alphabet).Select(Comparable.Of).ToList();
        MumUniqueness u = kind == 1 ? MumUniqueness.Both : MumUniqueness.Reference;
        return StrandsByDefinition.Mums(c.Text, c.Query, c.MinLength, u, om, c.Alphabet).Select(Comparable.Of).ToList();
    }

    private static IReadOnlyList<ProductMatch> Product(StrandCase c, EsaSuffixTree tree, int kind, StrandMode mode)
    {
        StrandAlphabet alphabet = AlphabetOf(c.Alphabet);
        if (kind == 0) return tree.FindMaximalExactMatches(c.Query, c.MinLength, mode, alphabet);
        return tree.FindMaximalUniqueMatches(c.Query, c.MinLength, mode, alphabet, kind == 1 ? MumUniqueness.Both : MumUniqueness.Reference);
    }

    /// <summary>The matches of the query (MEM, MUM both, MUM reference) of one case on one mode against the oracle, in order; a refusal against a refusal.</summary>
    internal static void CheckMatches(Tally tally, StrandCase c, EsaSuffixTree tree, OracleStrandMode om, string where)
    {
        for (int kind = 0; kind < 3; kind++)
        {
            IReadOnlyList<Comparable>? oracle = null;
            try { oracle = Oracle(c, kind, om); }
            catch (ArgumentException) { /* the oracle refuses a query letter without a complement */ }

            IReadOnlyList<ProductMatch>? product = null;
            string? refusal = null;
            try { product = Product(c, tree, kind, ModeOf(om)); }
            catch (ArgumentException e) { refusal = e.Message; }

            tally.Count(1, 1, (4L * (oracle?.Count ?? 0)) + 1);
            if ((oracle is null) != (product is null))
            {
                tally.Differ($"{c} {om} kind {kind} {where}: refusal differs (oracle refused: {oracle is null}, product: {refusal ?? "answered"})");
                continue;
            }

            if (oracle is null) continue;
            if (!oracle.SequenceEqual(product!.Select(Comparable.Of)))
                tally.Differ($"{c} {om} kind {kind} {where}: {string.Join(' ', product!)} against the oracle {string.Join(' ', oracle)}");
        }
    }

    /// <summary>A match of the product or of the oracle in one comparable form.</summary>
    internal readonly record struct Comparable(bool Reverse, long TextStart, long QueryStart, int Length, long ForwardQueryStart)
    {
        internal static Comparable Of(S3.StrandMatch m) => new(m.Strand == OracleStrand.Reverse, m.TextStart, m.QueryStart, m.Length, m.ForwardQueryStart);

        internal static Comparable Of(ProductMatch m) => new(m.Strand == Strand.Reverse, m.TextStart, m.QueryStart, m.Length, m.ForwardQueryStart);
    }
}
