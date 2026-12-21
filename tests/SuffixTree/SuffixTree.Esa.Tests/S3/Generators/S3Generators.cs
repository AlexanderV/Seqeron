using SuffixTree.Esa.Tests.TestSupport;
using System.Text;

namespace SuffixTree.Esa.Tests.S3;

/// <summary>The nine families of texts of the S3-0 programs (M1).</summary>
public enum TextFamily
{
    /// <summary>Random over two letters (a, b).</summary>
    Random2 = 0,

    /// <summary>Random over A, C, G, T.</summary>
    Random4 = 1,

    /// <summary>Random over the twenty protein letters.</summary>
    Random20 = 2,

    /// <summary>The letter a, n times.</summary>
    AllSame = 3,

    /// <summary>(ab)^n.</summary>
    Alternating = 4,

    /// <summary>The Fibonacci word.</summary>
    Fibonacci = 5,

    /// <summary>The Thue-Morse word.</summary>
    ThueMorse = 6,

    /// <summary>A de Bruijn sequence B(2, k), cut and cycled to n.</summary>
    DeBruijn = 7,

    /// <summary>Blocks of A, C, G, T that recur, with a few substitutions.</summary>
    RepeatRich = 8,
}

/// <summary>The query families of S3-0 (M1) and one more (a window with 10 % substitutions).</summary>
public enum QueryKind
{
    /// <summary>Random over the letters of the text.</summary>
    Random = 0,

    /// <summary>A window of the text with 1 % substitutions.</summary>
    Window1Percent = 1,

    /// <summary>A window of the text with 10 % substitutions (an addition of this package).</summary>
    Window10Percent = 2,

    /// <summary>The text itself.</summary>
    TextItself = 3,

    /// <summary>The text reversed.</summary>
    TextReversed = 4,

    /// <summary>The empty query.</summary>
    Empty = 5,

    /// <summary>A query of one letter.</summary>
    OneLetter = 6,
}

/// <summary>A deterministic random source over <see cref="SplitMix64"/>: every case is a pure function of (seed, family tags, index).</summary>
public static class S3Random
{
    /// <summary>A generator for the case (<paramref name="a"/>, <paramref name="b"/>, <paramref name="c"/>) of <paramref name="seed"/>.</summary>
    public static SplitMix64 For(ulong seed, ulong a, ulong b, ulong c)
    {
        unchecked
        {
            var rng = new SplitMix64(seed + (a * 0x9E3779B97F4A7C15UL) + (b * 0xBF58476D1CE4E5B9UL) + (c * 0x94D049BB133111EBUL));
            rng.Next();
            return rng;
        }
    }

    /// <summary>A letter of <paramref name="alphabet"/>.</summary>
    public static char Letter(SplitMix64 rng, string alphabet) => alphabet[rng.NextInt(alphabet.Length)];

    /// <summary>A random string of <paramref name="length"/> letters of <paramref name="alphabet"/>.</summary>
    public static string Word(SplitMix64 rng, string alphabet, int length)
    {
        var c = new char[length];
        for (int i = 0; i < length; i++) c[i] = Letter(rng, alphabet);
        return new string(c);
    }
}

/// <summary>The texts of the nine families (the families of M1 of S3-0).</summary>
public static class TextGenerator
{
    /// <summary>The protein letters.</summary>
    public const string Protein = "ACDEFGHIKLMNPQRSTVWY";

    /// <summary>A text of the family with <paramref name="length"/> letters.</summary>
    public static string Make(TextFamily family, SplitMix64 rng, int length)
    {
        switch (family)
        {
            case TextFamily.Random2: return S3Random.Word(rng, "ab", length);
            case TextFamily.Random4: return S3Random.Word(rng, "ACGT", length);
            case TextFamily.Random20: return S3Random.Word(rng, Protein, length);
            case TextFamily.AllSame: return new string('a', length);
            case TextFamily.Alternating: return string.Concat(Enumerable.Range(0, length).Select(i => i % 2 == 0 ? 'a' : 'b'));
            case TextFamily.Fibonacci: return StringFamilies.Fibonacci(length);
            case TextFamily.ThueMorse: return StringFamilies.ThueMorse(length);
            case TextFamily.DeBruijn:
            {
                int order = Math.Max(2, (int)Math.Ceiling(Math.Log2(length + 1)));
                string sequence = StringFamilies.DeBruijn(2, order);
                return string.Concat(Enumerable.Range(0, length).Select(i => sequence[i % sequence.Length]));
            }

            default:
            {
                string block = S3Random.Word(rng, "ACGT", 3 + rng.NextInt(17));
                var sb = new StringBuilder();
                while (sb.Length < length)
                {
                    if (rng.NextInt(10) == 0) sb.Append(S3Random.Letter(rng, "ACGT"));
                    else sb.Append(block);
                }

                sb.Length = length;
                return sb.ToString();
            }
        }
    }
}

/// <summary>The queries of the families (random, windows with substitutions, the text itself, its reverse, the empty and the one-letter query).</summary>
public static class QueryGenerator
{
    /// <summary>A query of the kind for <paramref name="text"/>, at most about <paramref name="maxLength"/> letters.</summary>
    public static string Make(QueryKind kind, string text, SplitMix64 rng, int maxLength)
    {
        string alphabet = text.Length == 0 ? "ab" : new string([.. text.Distinct().Order()]);
        switch (kind)
        {
            case QueryKind.Random: return S3Random.Word(rng, alphabet, 1 + rng.NextInt(maxLength));
            case QueryKind.Window1Percent: return Window(text, rng, alphabet, 100, maxLength);
            case QueryKind.Window10Percent: return Window(text, rng, alphabet, 10, maxLength);
            case QueryKind.TextItself: return text;
            case QueryKind.TextReversed: return new string([.. text.Reverse()]);
            case QueryKind.Empty: return string.Empty;
            default: return rng.NextInt(2) == 0 ? S3Random.Letter(rng, alphabet).ToString() : "z";
        }
    }

    private static string Window(string text, SplitMix64 rng, string alphabet, int oneIn, int maxLength)
    {
        if (text.Length == 0) return string.Empty;
        int w = 1 + rng.NextInt(Math.Min(text.Length, maxLength));
        int at = rng.NextInt(text.Length - w + 1);
        var c = text.Substring(at, w).ToCharArray();
        for (int i = 0; i < c.Length; i++)
        {
            if (rng.NextInt(oneIn) == 0) c[i] = S3Random.Letter(rng, alphabet);
        }

        return new string(c);
    }
}

/// <summary>A text, a query and a minimum length (the cases of ms[], SMEM and the MEM comparisons).</summary>
public sealed class QueryCase
{
    /// <summary>Creates a case.</summary>
    public QueryCase(string family, long index, string text, string query, int minLength)
    {
        Family = family;
        Index = index;
        Text = text;
        Query = query;
        MinLength = minLength;
    }

    /// <summary>The family of the case.</summary>
    public string Family { get; }

    /// <summary>The index of the case in its stream.</summary>
    public long Index { get; }

    /// <summary>The text.</summary>
    public string Text { get; }

    /// <summary>The query.</summary>
    public string Query { get; }

    /// <summary>The minimum length (1 .. 8).</summary>
    public int MinLength { get; }

    /// <inheritdoc />
    public override string ToString() => $"{Family}#{Index} text='{S3Cases.Short(Text)}' query='{S3Cases.Short(Query)}' min={MinLength}";
}

/// <summary>A text, a pattern and a query over a DNA or RNA alphabet (the cases of the strand layer).</summary>
public sealed class StrandCase
{
    /// <summary>Creates a case.</summary>
    public StrandCase(string family, long index, OracleAlphabet alphabet, string text, string pattern, string query, int minLength)
    {
        Family = family;
        Index = index;
        Alphabet = alphabet;
        Text = text;
        Pattern = pattern;
        Query = query;
        MinLength = minLength;
    }

    /// <summary>The family of the case.</summary>
    public string Family { get; }

    /// <summary>The index of the case in its stream.</summary>
    public long Index { get; }

    /// <summary>The alphabet.</summary>
    public OracleAlphabet Alphabet { get; }

    /// <summary>The text.</summary>
    public string Text { get; }

    /// <summary>The pattern (possibly empty, possibly a palindrome, possibly with a letter that has no complement).</summary>
    public string Pattern { get; }

    /// <summary>The query.</summary>
    public string Query { get; }

    /// <summary>The minimum length (1 .. 6).</summary>
    public int MinLength { get; }

    /// <inheritdoc />
    public override string ToString() => $"{Family}#{Index} {Alphabet.Name} text='{S3Cases.Short(Text)}' pattern='{S3Cases.Short(Pattern)}' query='{S3Cases.Short(Query)}' min={MinLength}";
}

/// <summary>A collection of documents with patterns and the documents of the k-common comparison.</summary>
public sealed class CollectionCase
{
    /// <summary>Creates a case.</summary>
    public CollectionCase(string family, long index, string[] documents, string[] patterns, string[] kCommonDocuments)
    {
        Family = family;
        Index = index;
        Documents = documents;
        Patterns = patterns;
        KCommonDocuments = kCommonDocuments;
    }

    /// <summary>The family of the case.</summary>
    public string Family { get; }

    /// <summary>The index of the case in its stream.</summary>
    public long Index { get; }

    /// <summary>The documents (empty ones included for some families).</summary>
    public string[] Documents { get; }

    /// <summary>Non-empty patterns without the separator, over A, C, G, T, N.</summary>
    public string[] Patterns { get; }

    /// <summary>The documents of the k-common comparison: at most 8 for most cases, up to 40 for some.</summary>
    public string[] KCommonDocuments { get; }

    /// <inheritdoc />
    public override string ToString() => $"{Family}#{Index} r={Documents.Length} docs=[{S3Cases.Short(string.Join('|', Documents), 70)}]";
}

/// <summary>The streams of cases of the package (D of the brief): deterministic from a seed, every case a pure function of (seed, family, index).</summary>
public static class S3Cases
{
    /// <summary>The number of cases per definition in the default stage (at least 5,000 are registered).</summary>
    public const int DefaultCases = 6000;

    /// <summary>The families of collections.</summary>
    public static readonly string[] CollectionFamilies = ["collection/cut", "collection/cut-empty", "collection/many", "collection/independent", "collection/tiny"];

    /// <summary>The families of strand cases.</summary>
    public static readonly string[] StrandFamilies = ["strand/plain-dna", "strand/palindromic", "strand/iupac", "strand/rna", "strand/refused", "strand/repeat"];

    internal static string Short(string s, int max = 40) => s.Length <= max ? s : s[..max] + "..(" + s.Length + ")";

    private static int Length(SplitMix64 rng, int max, bool allowEmpty = true)
    {
        if (allowEmpty && rng.NextInt(100) == 0) return 0;
        return rng.NextInt(20) == 0 ? 1 + rng.NextInt(4) : 1 + rng.NextInt(max);
    }

    /// <summary>The case of <paramref name="kind"/> and <paramref name="family"/> at <paramref name="index"/>.</summary>
    public static QueryCase QueryCaseOf(QueryKind kind, TextFamily family, ulong seed, long index, int maxText = 100, int maxQuery = 80)
    {
        SplitMix64 rng = S3Random.For(seed, 1, ((ulong)kind * 16) + (ulong)family, (ulong)index);
        string text = TextGenerator.Make(family, rng, Length(rng, maxText));
        string query = QueryGenerator.Make(kind, text, rng, maxQuery);
        return new QueryCase($"query/{kind}/{family}", index, text, query, 1 + rng.NextInt(8));
    }

    /// <summary>The default stream: text family index % 9, query kind (index / 9) % 7.</summary>
    public static IEnumerable<QueryCase> QueryCases(ulong seed, int count, int maxText = 100, int maxQuery = 80)
    {
        for (int i = 0; i < count; i++)
            yield return QueryCaseOf((QueryKind)((i / 9) % 7), (TextFamily)(i % 9), seed, i, maxText, maxQuery);
    }

    /// <summary>The larger family: a text of 500 to 3,000 letters (the two periodic families 100 to 400) and a query of 300 to 2,000.</summary>
    public static QueryCase LargerCaseOf(ulong seed, long index)
    {
        var family = (TextFamily)(index % 9);
        SplitMix64 rng = S3Random.For(seed, 2, (ulong)family, (ulong)index);
        bool periodic = family is TextFamily.AllSame or TextFamily.Alternating;
        string text = TextGenerator.Make(family, rng, periodic ? 100 + rng.NextInt(300) : 500 + rng.NextInt(2500));
        var kind = (QueryKind)(1 + ((index / 9) % 4));
        string query = QueryGenerator.Make(kind, text, rng, periodic ? 300 : 2000);
        if (query.Length > 2000) query = query[..2000];
        return new QueryCase($"larger/{family}", index, text, query, 1 + rng.NextInt(8));
    }

    /// <summary>The larger family as a stream.</summary>
    public static IEnumerable<QueryCase> LargerCases(ulong seed, int count)
    {
        for (int i = 0; i < count; i++) yield return LargerCaseOf(seed, i);
    }

    /// <summary>A text of the family (the text families of M1), a pure function of (seed, family, index).</summary>
    public static string TextOf(TextFamily family, ulong seed, long index, int max = 100)
    {
        SplitMix64 rng = S3Random.For(seed, 10, (ulong)family, (ulong)index);
        return TextGenerator.Make(family, rng, Length(rng, max));
    }

    /// <summary>All texts over the first <paramref name="sigma"/> letters up to <paramref name="maxText"/> against all queries up to <paramref name="maxQuery"/> (minimum length cycling 1 .. 4).</summary>
    public static IEnumerable<QueryCase> Enumerated(int sigma, int maxText, int maxQuery)
    {
        long index = 0;
        string[] queries = [.. ExhaustiveStrings.All(sigma, maxQuery)];
        foreach (string text in ExhaustiveStrings.All(sigma, maxText))
        {
            foreach (string query in queries)
            {
                yield return new QueryCase($"enumerated/{sigma}", index, text, query, 1 + (int)(index % 4));
                index++;
            }
        }
    }

    private static string StrandLetters(SplitMix64 rng, string alphabet, int length)
    {
        string weighted = alphabet + alphabet[..4] + alphabet[..4];
        return S3Random.Word(rng, weighted, length);
    }

    /// <summary>A strand case of one of the six families.</summary>
    public static StrandCase StrandCaseOf(string family, ulong seed, long index, int maxText = 100, int maxQuery = 80)
    {
        int f = Array.IndexOf(StrandFamilies, family);
        SplitMix64 rng = S3Random.For(seed, 3, (ulong)f, (ulong)index);
        bool rna = f == 3;
        OracleAlphabet alphabet = rna ? OracleAlphabet.Rna : OracleAlphabet.Dna;
        string four = rna ? "ACGU" : "ACGT";
        string all = rna ? "ACGURYKMBVDHSWN" : "ACGTRYKMBVDHSWN";
        string text;
        switch (f)
        {
            case 1:
            {
                string half = S3Random.Word(rng, four, 1 + rng.NextInt(maxText / 2));
                string middle = rng.NextInt(3) == 0 ? S3Random.Letter(rng, "SWN").ToString() : string.Empty;
                text = half + middle + StrandsByDefinition.ReverseComplement(half, alphabet);
                break;
            }

            case 2:
                text = StrandLetters(rng, all, Length(rng, maxText));
                break;
            case 3:
                text = StrandLetters(rng, rng.NextInt(2) == 0 ? four : all, Length(rng, maxText));
                break;
            case 5:
                text = TextGenerator.Make(TextFamily.RepeatRich, rng, Length(rng, maxText, false));
                break;
            default:
                text = S3Random.Word(rng, four, Length(rng, maxText));
                break;
        }

        string pattern = StrandPattern(rng, alphabet, text, all, f);
        string query = StrandQuery(rng, alphabet, text, four, maxQuery);
        if (f == 4)
        {
            // letters that have no complement: in the pattern, in the query, in the text, a lower-case letter, the other alphabet's letter, the separator
            string bad = rna ? "XaT#" : "XaU#";
            switch (rng.NextInt(3))
            {
                case 0: pattern = Insert(rng, pattern.Length == 0 ? "A" : pattern, S3Random.Letter(rng, bad)); break;
                case 1: query = Insert(rng, query.Length == 0 ? "A" : query, S3Random.Letter(rng, bad)); break;
                default: text = Insert(rng, text.Length == 0 ? "A" : text, S3Random.Letter(rng, bad)); break;
            }
        }

        return new StrandCase(family, index, alphabet, text, pattern, query, 1 + rng.NextInt(6));
    }

    private static string Insert(SplitMix64 rng, string s, char c)
    {
        int at = rng.NextInt(s.Length + 1);
        return s.Insert(at, c.ToString());
    }

    private static string StrandPattern(SplitMix64 rng, OracleAlphabet alphabet, string text, string all, int family)
    {
        switch (rng.NextInt(8))
        {
            case 0: return rng.NextInt(10) == 0 ? string.Empty : S3Random.Word(rng, all, 1 + rng.NextInt(4));
            case 1:
            case 2:
            {
                // a window of the text
                if (text.Length == 0) return "A";
                int w = 1 + rng.NextInt(Math.Min(text.Length, 8));
                return text.Substring(rng.NextInt(text.Length - w + 1), w);
            }

            case 3:
            {
                // the reverse complement of a window of the text (a hit on the reverse strand)
                if (text.Length == 0) return "A";
                int w = 1 + rng.NextInt(Math.Min(text.Length, 8));
                string window = text.Substring(rng.NextInt(text.Length - w + 1), w);
                return StrandsByDefinition.TryReverseComplement(window, alphabet, out string? rc) ? rc! : window;
            }

            case 4:
            {
                // a palindrome: x + rc(x), or x + S/W/N + rc(x)
                string x = S3Random.Word(rng, family == 3 ? "ACGU" : "ACGT", 1 + rng.NextInt(3));
                string middle = rng.NextInt(3) == 0 ? S3Random.Letter(rng, "SWN").ToString() : string.Empty;
                return x + middle + StrandsByDefinition.ReverseComplement(x, alphabet);
            }

            case 5: return family == 3 ? "GAAUUC" : "GAATTC";
            default: return S3Random.Word(rng, family == 3 ? "ACGU" : "ACGT", 1 + rng.NextInt(6));
        }
    }

    private static string StrandQuery(SplitMix64 rng, OracleAlphabet alphabet, string text, string four, int maxQuery)
    {
        if (text.Length == 0) return S3Random.Word(rng, four, 1 + rng.NextInt(10));
        int w = 1 + rng.NextInt(Math.Min(text.Length, maxQuery));
        string window = text.Substring(rng.NextInt(text.Length - w + 1), w);
        string basis = rng.NextInt(3) == 0 ? S3Random.Word(rng, four, w) : window;
        if (rng.NextInt(2) == 0 && StrandsByDefinition.TryReverseComplement(basis, alphabet, out string? rc)) basis = rc!;
        var c = basis.ToCharArray();
        for (int i = 0; i < c.Length; i++)
        {
            if (rng.NextInt(20) == 0) c[i] = S3Random.Letter(rng, four);
        }

        return new string(c);
    }

    /// <summary>The default stream of strand cases: the six families in turn.</summary>
    public static IEnumerable<StrandCase> StrandCases(ulong seed, int count, int maxText = 100, int maxQuery = 80)
    {
        for (int i = 0; i < count; i++)
            yield return StrandCaseOf(StrandFamilies[i % StrandFamilies.Length], seed, i, maxText, maxQuery);
    }

    /// <summary>A collection case of one of the five families.</summary>
    public static CollectionCase CollectionCaseOf(string family, ulong seed, long index, int maxLength = 200)
    {
        int f = Array.IndexOf(CollectionFamilies, family);
        SplitMix64 rng = S3Random.For(seed, 4, (ulong)f, (ulong)index);
        const string Dna = "ACGT";
        var docs = new List<string>();
        switch (f)
        {
            case 0:
            case 1:
            case 2:
            {
                int total = f == 2 ? 300 + rng.NextInt(600) : 8 + rng.NextInt(maxLength);
                int r = f == 2 ? 20 + rng.NextInt(280) : 1 + rng.NextInt(12);
                string baseText = rng.NextInt(4) == 0 ? TextGenerator.Make(TextFamily.RepeatRich, rng, total) : Noise(rng, S3Random.Word(rng, Dna, total));
                var cuts = new List<int> { 0 };
                for (int i = 1; i < r; i++) cuts.Add(f == 0 ? 1 + rng.NextInt(Math.Max(1, total - 1)) : rng.NextInt(total + 1));
                cuts.Add(total);
                cuts.Sort();
                if (f == 0)
                {
                    cuts = [.. cuts.Distinct()];
                }

                for (int i = 0; i + 1 < cuts.Count; i++) docs.Add(baseText[cuts[i]..cuts[i + 1]]);
                if (docs.Count == 0) docs.Add(baseText);
                break;
            }

            case 3:
            {
                string motif = S3Random.Word(rng, Dna, 3 + rng.NextInt(6));
                int r = 1 + rng.NextInt(8);
                for (int i = 0; i < r; i++)
                {
                    string left = S3Random.Word(rng, Dna, rng.NextInt(10)), right = S3Random.Word(rng, Dna, rng.NextInt(10));
                    docs.Add(rng.NextInt(4) == 0 ? left + right : left + motif + right);
                }

                break;
            }

            default:
            {
                int r = 1 + rng.NextInt(3);
                for (int i = 0; i < r; i++) docs.Add(S3Random.Word(rng, "ACGT", rng.NextInt(6)));
                break;
            }
        }

        var patterns = new List<string>();
        for (int i = 0; i < 3; i++) patterns.Add(CollectionPattern(rng, docs));
        string[] forK = f == 2 ? [.. docs.Take(2 + rng.NextInt(39))] : [.. docs.Take(8)];
        return new CollectionCase(family, index, [.. docs], [.. patterns], forK);
    }

    private static string Noise(SplitMix64 rng, string s)
    {
        if (rng.NextInt(6) != 0) return s;
        var c = s.ToCharArray();
        for (int i = 0; i < c.Length; i++)
        {
            if (rng.NextInt(40) == 0) c[i] = 'N';
        }

        return new string(c);
    }

    private static string CollectionPattern(SplitMix64 rng, List<string> docs)
    {
        string[] nonEmpty = [.. docs.Where(d => d.Length > 0)];
        if (nonEmpty.Length > 0 && rng.NextInt(3) != 0)
        {
            string d = nonEmpty[rng.NextInt(nonEmpty.Length)];
            int w = 1 + rng.NextInt(Math.Min(d.Length, 5));
            string window = d.Substring(rng.NextInt(d.Length - w + 1), w);
            return rng.NextInt(3) == 0 && StrandsByDefinition.TryReverseComplement(window, OracleAlphabet.Dna, out string? rc) ? rc! : window;
        }

        return S3Random.Word(rng, "ACGTN", 1 + rng.NextInt(4));
    }

    /// <summary>The default stream of collection cases: the five families in turn.</summary>
    public static IEnumerable<CollectionCase> CollectionCases(ulong seed, int count, int maxLength = 200)
    {
        for (int i = 0; i < count; i++)
            yield return CollectionCaseOf(CollectionFamilies[i % CollectionFamilies.Length], seed, i, maxLength);
    }
}
