using System.Globalization;

namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-SCAFFOLD-001 R25a: ABySS 2.3.7 AdjList (AdjList/AdjList.cpp, Common/SuffixArray.h), verified against the real binary (apt abyss 2.3.7).

/// <summary>Options of <see cref="SequenceAssembler.AbyssAdjList"/>.</summary>
/// <param name="K"><c>-k</c> (required).</param>
/// <param name="MinOverlap"><c>-m</c>: minimum overlap (default 50; 0 means k − 1; values above k − 1 are clamped to it).</param>
/// <param name="StrandSpecific"><c>--SS</c>.</param>
/// <param name="Format">Output format.</param>
/// <param name="CommandLine">The command line printed in the SAM <c>@PG</c> line.</param>
public sealed record AbyssAdjListOptions(int K, int MinOverlap = 50, bool StrandSpecific = false, AbyssGraphFormat Format = AbyssGraphFormat.Adj, string CommandLine = "AdjList")
{
    /// <summary><c>-K</c> (contigs of <c>abyss-paired-dbg</c>; 0 = off): only the first and last K − 1 bases of an end of k − 1 bases are compared, the bases between are ignored.</summary>
    public int SingleKmer { get; init; }
}

public static partial class SequenceAssembler
{
    /// <summary>
    /// ABySS 2.3.7 <c>AdjList -k K [-m M] [--SS]</c>: the contig overlap graph of a contig FASTA. Overlaps of exactly k−1 bases join the suffix of a contig to the prefix of another
    /// (or of its reverse complement); with <c>m &lt; k−1</c> contigs without such an edge are also joined by their longest overlap of at least m bases. Ambiguity codes are replaced by
    /// their first base (an <c>N</c> in the first or last k−1 bases stops the binary), and the vertex coverage is the second field of the FASTA comment.
    /// </summary>
    /// <param name="fastaText">The contigs (id, then <c>length coverage</c> in the comment); every contig must be longer than k − 1.</param>
    /// <param name="options">The command line options.</param>
    /// <returns>The graph in the requested format.</returns>
    public static string AbyssAdjList(string fastaText, AbyssAdjListOptions options)
    {
        ArgumentNullException.ThrowIfNull(fastaText);
        ArgumentNullException.ThrowIfNull(options);
        ArgumentOutOfRangeException.ThrowIfLessThan(options.K, 2);
        ArgumentOutOfRangeException.ThrowIfNegative(options.MinOverlap);
        if (!Enum.IsDefined(options.Format)) throw new ArgumentException("options: unknown graph format.", nameof(options));
        int overlap = options.K - 1;
        int pair = options.SingleKmer > 0 ? options.SingleKmer - 1 : 0;
        if (options.SingleKmer != 0 && (options.SingleKmer < 2 || options.K < 2L * options.SingleKmer))
            throw new ArgumentOutOfRangeException(nameof(options), "options: -K needs 2 <= K and k >= 2K.");
        int minOverlap = options.MinOverlap == 0 ? overlap : Math.Min(options.MinOverlap, overlap);
        var records = ReadAbyssFasta(fastaText);
        var g = new PoGraph { K = options.K };
        var prefixes = new List<string>(2 * records.Count);
        var suffixMap = new Dictionary<string, List<int>>(StringComparer.Ordinal);
        foreach (var (id, comment, raw) in records)
        {
            string seq = FlattenAbyssAmbiguity(raw.ToUpperInvariant());
            if (seq.Length <= overlap) throw new ArgumentException($"AdjList asserts that contig '{id}' is longer than k-1.", nameof(fastaText));
            string prefix = seq[..overlap], suffix = seq[^overlap..];
            if (pair > 0) (prefix, suffix) = (MaskPairGap(prefix, pair), MaskPairGap(suffix, pair));
            prefixes.Add(prefix);
            prefixes.Add(ReverseComplementAbyss(suffix));
            if (!IsAcgtEnd(prefix) || !IsAcgtEnd(suffix))
                throw new InvalidOperationException($"AdjList: error: unexpected character in the first or last k-1 bases of contig '{id}' (baseToCode).");
            var fields = comment.Split([' ', '\t'], StringSplitOptions.RemoveEmptyEntries);
            uint coverage = fields.Length > 1 && uint.TryParse(fields[0], out _) && uint.TryParse(fields[1], NumberStyles.None, CultureInfo.InvariantCulture, out uint c) ? c : 0;
            int u = g.ContigNames.Count * 2;
            g.AddNamedContig(id, (uint)seq.Length, coverage);
            Append(suffixMap, suffix, u);
            Append(suffixMap, ReverseComplementAbyss(prefix), u ^ 1);
        }

        for (int v = 0; v < prefixes.Count; v++)
        {
            if (!suffixMap.TryGetValue(prefixes[v], out var edges)) continue;
            foreach (int u in edges)
            {
                if (options.StrandSpecific && ((u ^ 1) & 1) != ((v ^ 1) & 1)) continue;
                g.AddDirected(v ^ 1, u ^ 1, -overlap);
            }
        }

        if (minOverlap < overlap) AddShortOverlaps(g, prefixes, minOverlap, options.StrandSpecific);
        return g.Write(options.Format, "AdjList", options.CommandLine);

        // KmerPair::str(): the gap is N (and is not checked)
        static string MaskPairGap(string end, int k1) => string.Concat(end.AsSpan(0, k1), new string('N', end.Length - 2 * k1), end.AsSpan(end.Length - k1));

        bool IsAcgtEnd(string end) => pair == 0
            ? end.AsSpan().IndexOfAnyExcept("ACGT") < 0
            : end.AsSpan(0, pair).IndexOfAnyExcept("ACGT") < 0 && end.AsSpan(end.Length - pair).IndexOfAnyExcept("ACGT") < 0;

        static void Append(Dictionary<string, List<int>> map, string key, int u)
        {
            if (!map.TryGetValue(key, out var list)) map[key] = list = [];
            list.Add(u);
        }
    }

    /// <summary><c>addOverlapsSA</c>: the overlaps shorter than k − 1 of the blunt ends, through an array of the proper suffixes of length ≥ m.</summary>
    private static void AddShortOverlaps(PoGraph g, List<string> prefixes, int minOverlap, bool ss)
    {
        var blunt = new List<(string Sequence, int Vertex)>();
        for (int u = 0; u < g.NumVertices; u++)
            if (g.Out[u].Count == 0)
                blunt.Add((ReverseComplementAbyss(prefixes[u ^ 1]), u));

        if (minOverlap <= 1 && blunt.Any(b => b.Sequence.Length > 1))
            throw new InvalidOperationException("AdjList: Assertion `s.length() > 1' failed (chop with m = 1).");

        var bySuffix = new Dictionary<string, List<int>>(StringComparer.Ordinal);
        foreach (var (seq, u) in blunt)
            for (int i = 1; i <= seq.Length - minOverlap; i++)
            {
                string key = seq[i..];
                if (!bySuffix.TryGetValue(key, out var list)) bySuffix[key] = list = [];
                list.Add(u); // ascending vertex order, as the sorted (suffix, vertex) pairs
            }

        foreach (var (seq, u) in blunt)
        {
            int v = u ^ 1;
            string vseq = ReverseComplementAbyss(seq);
            var seen = new HashSet<int>();
            for (int len = vseq.Length - 1; len >= minOverlap; len--)
            {
                if (!bySuffix.TryGetValue(vseq[..len], out var range)) continue;
                foreach (int from in range)
                {
                    if (ss && (from & 1) != (v & 1)) continue;
                    if (seen.Add(from)) g.AddDirected(from, v, -len);
                }
            }
        }
    }

    /// <summary><c>flattenAmbiguityCodes</c>: each ambiguity code except <c>N</c> becomes the first of its bases.</summary>
    private static string FlattenAbyssAmbiguity(string s)
    {
        if (s.AsSpan().IndexOfAnyExcept("ACGT") < 0) return s;
        var a = s.ToCharArray();
        for (int i = 0; i < a.Length; i++)
        {
            a[i] = a[i] switch
            {
                'M' or 'R' or 'W' or 'D' or 'H' or 'V' => 'A',
                'S' or 'Y' or 'B' => 'C',
                'K' => 'G',
                var c => c,
            };
        }

        return new string(a);
    }

    /// <summary>The records of a FASTA file: id (up to the first blank), comment (the rest of the header line) and the sequence.</summary>
    private static List<(string Id, string Comment, string Sequence)> ReadAbyssFasta(string text)
    {
        var records = new List<(string, string, string)>();
        string? id = null;
        string comment = "";
        var seq = new System.Text.StringBuilder();
        void Flush()
        {
            if (id == null) return;
            if (seq.Length == 0) throw new ArgumentException($"error: sequence with ID `{id}' is empty");
            records.Add((id, comment, seq.ToString()));
        }

        foreach (string raw in text.Split('\n'))
        {
            string line = raw.TrimEnd('\r');
            if (line.StartsWith('>'))
            {
                Flush();
                int blank = line.AsSpan(1).IndexOfAny(' ', '\t');
                id = blank < 0 ? line[1..] : line.Substring(1, blank);
                comment = blank < 0 ? "" : line[(blank + 1)..].TrimStart(' ', '\t');
                seq.Clear();
            }
            else if (line.Length > 0)
            {
                if (id == null) throw new ArgumentException("not a FASTA file (expected '>').");
                seq.Append(line);
            }
        }

        Flush();
        return records;
    }

    private sealed partial class PoGraph
    {
        public void AddNamedContig(string name, uint length, uint coverage) => AddNamed(name, length, coverage);
    }
}
