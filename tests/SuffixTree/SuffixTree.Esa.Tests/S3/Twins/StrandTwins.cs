using SuffixTree;

namespace SuffixTree.Esa.Tests.S3;

/// <summary>
/// The twin of the complement table: each IUPAC letter is a SET of bases (A, C, G, T; R = AG, Y = CT, K = GT, M = AC, B = CGT, V = ACG, D = AGT, H = ACT, S = CG, W = AT, N = ACGT), and the
/// complement of a letter is the letter whose set is the set of the complements of its bases. RNA reads U where DNA reads T (T is then not a letter, and U is not a letter of DNA).
/// It shares no table with <see cref="OracleAlphabet"/>.
/// </summary>
public static class IupacTwin
{
    private static readonly Dictionary<char, string> Sets = new()
    {
        ['A'] = "A", ['C'] = "C", ['G'] = "G", ['T'] = "T", ['R'] = "AG", ['Y'] = "CT", ['K'] = "GT", ['M'] = "AC",
        ['B'] = "CGT", ['V'] = "ACG", ['D'] = "AGT", ['H'] = "ACT", ['S'] = "CG", ['W'] = "AT", ['N'] = "ACGT",
    };

    private static char BaseComplement(char b) => b switch { 'A' => 'T', 'T' => 'A', 'C' => 'G', _ => 'C' };

    /// <summary>The complement of <paramref name="letter"/> derived from the base sets; false for a letter that is not in the alphabet.</summary>
    public static bool TryComplement(char letter, bool rna, out char complement)
    {
        complement = '\0';
        char key = letter;
        if (rna)
        {
            if (letter == 'T') return false;
            if (letter == 'U') key = 'T';
        }
        else if (letter == 'U')
        {
            return false;
        }

        if (!Sets.TryGetValue(key, out string? set)) return false;
        string wanted = new([.. set.Select(BaseComplement).Order()]);
        foreach (KeyValuePair<char, string> entry in Sets)
        {
            if (!string.Equals(entry.Value, wanted, StringComparison.Ordinal)) continue;
            complement = rna && entry.Key == 'T' ? 'U' : entry.Key;
            return true;
        }

        return false;
    }

    /// <summary>The reverse complement, or null when a letter has no complement.</summary>
    public static string? TryReverseComplement(string s, bool rna)
    {
        var letters = new char[s.Length];
        for (int i = s.Length - 1, k = 0; i >= 0; i--, k++)
        {
            if (!TryComplement(s[i], rna, out letters[k])) return null;
        }

        return new string(letters);
    }

    /// <summary>The reverse complement; a letter without a complement throws.</summary>
    public static string ReverseComplement(string s, bool rna)
        => TryReverseComplement(s, rna) ?? throw new ArgumentException("a letter without a complement", nameof(s));

    /// <summary>The reverse complement in which a letter without a complement stays as it is (such a letter equals no complementable letter, so it can never be matched by a pattern that has a complement).</summary>
    public static string ReverseComplementLenient(string s, bool rna)
    {
        var letters = new char[s.Length];
        for (int i = s.Length - 1, k = 0; i >= 0; i--, k++)
            letters[k] = TryComplement(s[i], rna, out char c) ? c : s[i];
        return new string(letters);
    }
}

/// <summary>
/// The twins of D3b and D3c. Hits: the REVERSE strand is found by scanning rc(T) for the pattern (a hit at s in rc(T) is the reverse hit at text start n - (s + m), strand start s), where the
/// definition scans T for rc(P). Matches of a query: maximal runs on the diagonals of (T, Q) (a run of equal letters that cannot be extended on either side is exactly a left- and right-maximal match),
/// and, for the reverse strand, of (rc(T), Q), where the match (r2, q2, len) is the match (n - (r2 + len), L - (q2 + len), len) of (T, rc(Q)); a MUM is a run whose word occurs once in rc(T) (or T)
/// and, for uniqueness in both, once in Q (the occurrences of the word in rc(Q) are those of its reverse complement in Q, so no rc(Q) is built). Shares no code with <see cref="StrandsByDefinition"/>.
/// </summary>
public static class StrandsTwin
{
    private static IEnumerable<int> Scan(string text, string pattern)
    {
        for (int i = 0; i + pattern.Length <= text.Length; i++)
        {
            int k = 0;
            while (k < pattern.Length && text[i + k] == pattern[k]) k++;
            if (k == pattern.Length) yield return i;
        }
    }

    private static int CountOf(string text, string word) => Scan(text, word).Count();

    /// <summary>The hits by the scan of rc(T) for the reverse strand.</summary>
    public static IReadOnlyList<OracleHit> Locate(string text, string pattern, OracleStrandMode mode, OracleAlphabet alphabet)
    {
        bool rna = alphabet.Name == "Rna";
        if (mode != OracleStrandMode.Forward && IupacTwin.TryReverseComplement(pattern, rna) is null)
        {
            string bad = pattern.First(c => !IupacTwin.TryComplement(c, rna, out _)).ToString();
            throw new ArgumentException($"The letter '{bad}' has no complement in the {alphabet.Name} alphabet.", nameof(pattern));
        }

        int n = text.Length, m = pattern.Length;
        var hits = new List<OracleHit>();
        if (m == 0)
        {
            // the convention for the empty pattern (DEFINITIONS.md section 3): n hits per strand, at the text starts 0 .. n - 1, the strand start of a reverse hit being n - p
            if (mode != OracleStrandMode.Reverse) hits.AddRange(Enumerable.Range(0, n).Select(p => new OracleHit(OracleStrand.Forward, p, 0, p)));
            if (mode != OracleStrandMode.Forward) hits.AddRange(Enumerable.Range(0, n).Select(p => new OracleHit(OracleStrand.Reverse, p, 0, n - p)));
            return hits;
        }

        if (mode != OracleStrandMode.Reverse)
        {
            foreach (int p in Scan(text, pattern)) hits.Add(new OracleHit(OracleStrand.Forward, p, m, p));
        }

        if (mode != OracleStrandMode.Forward)
        {
            string reverseText = IupacTwin.ReverseComplementLenient(text, rna);
            var reverse = new List<OracleHit>();
            foreach (int s in Scan(reverseText, pattern)) reverse.Add(new OracleHit(OracleStrand.Reverse, n - (s + m), m, s));
            reverse.Reverse();
            hits.AddRange(reverse);
        }

        return hits;
    }

    private static List<(int R, int Q, int Length)> Runs(string text, string query, int minLength)
    {
        var runs = new List<(int, int, int)>();
        for (int d = -(query.Length - 1); d < text.Length; d++)
        {
            int r = Math.Max(0, d), q = r - d, start = -1;
            for (; r < text.Length && q < query.Length; r++, q++)
            {
                if (text[r] == query[q])
                {
                    if (start < 0) start = r;
                    continue;
                }

                if (start >= 0 && r - start >= minLength) runs.Add((start, start - d, r - start));
                start = -1;
            }

            if (start >= 0 && r - start >= minLength) runs.Add((start, start - d, r - start));
        }

        return [.. runs.OrderBy(x => x.Item2).ThenBy(x => x.Item1)];
    }

    /// <summary>The MEMs on the strands of <paramref name="mode"/> by diagonal runs.</summary>
    public static IReadOnlyList<StrandMatch> Mems(string text, string query, int minLength, OracleStrandMode mode, OracleAlphabet alphabet)
        => Collect(text, query, minLength, mode, alphabet, null);

    /// <summary>The MUMs on the strands of <paramref name="mode"/> by diagonal runs.</summary>
    public static IReadOnlyList<StrandMatch> Mums(string text, string query, int minLength, MumUniqueness uniqueness, OracleStrandMode mode, OracleAlphabet alphabet)
        => Collect(text, query, minLength, mode, alphabet, uniqueness);

    private static List<StrandMatch> Collect(string text, string query, int minLength, OracleStrandMode mode, OracleAlphabet alphabet, MumUniqueness? uniqueness)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(minLength, 1);
        bool rna = alphabet.Name == "Rna";
        if (mode != OracleStrandMode.Forward && IupacTwin.TryReverseComplement(query, rna) is null)
            throw new ArgumentException($"The query has a letter without a complement in the {alphabet.Name} alphabet.", nameof(query));
        int n = text.Length, length = query.Length;
        var result = new List<StrandMatch>();
        if (mode != OracleStrandMode.Reverse)
        {
            foreach ((int r, int q, int len) in Runs(text, query, minLength))
            {
                string word = query.Substring(q, len);
                if (uniqueness is not null && !Unique(text, query, word, uniqueness.Value)) continue;
                result.Add(new StrandMatch(OracleStrand.Forward, r, q, len, q));
            }
        }

        if (mode != OracleStrandMode.Forward)
        {
            string reverseText = IupacTwin.ReverseComplementLenient(text, rna);
            var reverse = new List<StrandMatch>();
            foreach ((int r2, int q2, int len) in Runs(reverseText, query, minLength))
            {
                string word = query.Substring(q2, len);
                if (uniqueness is not null && !Unique(reverseText, query, word, uniqueness.Value)) continue;
                reverse.Add(new StrandMatch(OracleStrand.Reverse, n - (r2 + len), length - (q2 + len), len, q2));
            }

            result.AddRange(reverse.OrderBy(m => m.QueryStart).ThenBy(m => m.TextStart));
        }

        return result;
    }

    private static bool Unique(string text, string query, string word, MumUniqueness uniqueness)
        => CountOf(text, word) == 1 && (uniqueness == MumUniqueness.Reference || CountOf(query, word) == 1);
}
