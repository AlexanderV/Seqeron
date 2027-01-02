using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-SCAFFOLD-001 R25a: ABySS 2.3.7 abyss-map (Map/map.cc, FMIndex/FMIndex.h), the read aligner of the abyss-pe pipeline: longest exact
// match of each read (or its reverse complement) against an FM-index of the target FASTA file. Verified against the real binary (apt abyss 2.3.7).

/// <summary>Options of <see cref="SequenceAssembler.AbyssMap"/>.</summary>
/// <param name="MinAlign"><c>-l</c> / <c>-k</c>: minimum length of a match (default 1).</param>
/// <param name="StrandSpecific"><c>--SS</c>: the strand is taken from the read name (<c>/1</c> is reverse).</param>
/// <param name="CommandLine">The command line of the SAM <c>@PG</c> line.</param>
public sealed record AbyssMapOptions(int MinAlign = 1, bool StrandSpecific = false, string CommandLine = "abyss-map");

public static partial class SequenceAssembler
{
    /// <summary>
    /// ABySS 2.3.7 <c>abyss-map -j1 -l L [--SS] QUERY... TARGET</c>: every query is aligned to its longest exact match (at least L bases) on the target sequences, searching the query and its
    /// reverse complement. A match found more than once (or two matches of the same length) gets mapping quality 0 and the first position in suffix-array order; otherwise the quality is the
    /// match length (at most 254); unaligned flanks are soft clipped. Returns the SAM lines (<c>@HD</c>, <c>@PG</c>, one <c>@SQ</c> per target, then one record per query in input order, with
    /// <c>*</c> for sequence and quality).
    /// </summary>
    /// <param name="reads">The queries (name and sequence), in the order of the interleaved input files.</param>
    /// <param name="targetFasta">The target FASTA file, as written (the index covers its bytes).</param>
    /// <param name="options">The command line options.</param>
    public static IReadOnlyList<string> AbyssMap(IEnumerable<(string Id, string Sequence)> reads, string targetFasta, AbyssMapOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentNullException.ThrowIfNull(targetFasta);
        var o = options ?? new AbyssMapOptions();
        ArgumentOutOfRangeException.ThrowIfNegative(o.MinAlign);
        var index = new AbyssFmIndex(targetFasta.ToUpperInvariant());
        var targets = IndexAbyssFasta(targetFasta);
        if (targets.All(t => t.Size == 0)) throw new ArgumentException("abyss-map: the target sequences are all empty.", nameof(targetFasta));
        var sam = new List<string> { "@HD\tVN:1.4", $"@PG\tID:abyss-map\tPN:abyss-map\tVN:{AbyssVersionText}\tCL:{o.CommandLine}" };
        sam.AddRange(targets.Select(t => $"@SQ\tSN:{t.Id}\tLN:{t.Size.ToString(CultureInfo.InvariantCulture)}"));
        var offsets = targets.Select(t => t.Offset).ToArray();

        foreach (var (id, raw) in reads)
        {
            if (string.IsNullOrEmpty(raw)) throw new ArgumentException($"abyss-map: error: the sequence `{id}' is empty", nameof(reads));
            if (string.IsNullOrEmpty(id) || id[0] == '@') throw new ArgumentException($"abyss-map: error: the query ID `{id}' is invalid", nameof(reads));
            string seq = raw.ToUpperInvariant();
            var m = index.Find(seq, o.MinAlign);
            string rcSeq = ReverseComplementKeepCase(seq);
            var rcm = index.Find(rcSeq, o.StrandSpecific ? o.MinAlign : m.Span);
            bool rc;
            if (o.StrandSpecific)
            {
                rc = id.Length > 2 && id.EndsWith("/1", StringComparison.Ordinal);
            }
            else
            {
                rc = rcm.Span > m.Span;
                if (rcm.Span == m.Span) m = m with { Num = m.Num + rcm.Num };
            }

            var best = rc ? rcm : m;
            var sb = new StringBuilder(id).Append('\t');
            if (best.U <= best.L)
            {
                sb.Append("4\t*\t0\t0\t*\t=\t0\t0\t*\t*");
            }
            else
            {
                int position = index.Locate(best.L);
                int contig = Array.BinarySearch(offsets, position);
                if (contig < 0) contig = ~contig - 1;
                int matches = best.End - best.Start;
                int mapq = best.U - best.L > 1 || best.Num > 1 ? 0 : Math.Min(matches, 254);
                sb.Append(rc ? 16 : 0).Append('\t').Append(targets[contig].Id).Append('\t').Append(position - offsets[contig] + 1).Append('\t').Append(mapq).Append('\t');
                if (best.Start > 0) sb.Append(best.Start).Append('S');
                sb.Append(matches).Append('M');
                if (best.End < seq.Length) sb.Append(seq.Length - best.End).Append('S');
                sb.Append("\t*\t0\t0\t*\t*");
            }

            sam.Add(sb.ToString());
        }

        return sam;
    }

    /// <summary><c>FastaIndex::index</c>: id, offset of the sequence and its length (one sequence line per record).</summary>
    private static List<(string Id, int Offset, int Size)> IndexAbyssFasta(string text)
    {
        var result = new List<(string, int, int)>();
        int pos = 0;
        while (pos < text.Length)
        {
            while (pos < text.Length && char.IsWhiteSpace(text[pos])) pos++;
            if (pos >= text.Length) break;
            if (text[pos] != '>') throw new ArgumentException("The target is not a FASTA file with one sequence line per record.", nameof(text));
            int eol = text.IndexOf('\n', pos);
            if (eol < 0) throw new ArgumentException("A FASTA record has no sequence.", nameof(text));
            string header = text[(pos + 1)..eol].TrimStart();
            int blank = header.IndexOfAny([' ', '\t', '\r']);
            string id = blank < 0 ? header : header[..blank];
            int start = eol + 1;
            int end = text.IndexOf('\n', start);
            if (end < 0) end = text.Length;
            result.Add((id, start, end - start));
            pos = end + 1;
        }

        if (result.Count == 0) throw new ArgumentException("The target FASTA has no sequences.", nameof(text));
        return result;
    }

    /// <summary>A match of <c>findSubstring</c>: the suffix-array interval, the matched part [Start, End) of the query and the number of equally long matches.</summary>
    private readonly record struct AbyssFmMatch(int L, int U, int Start, int End, int Num)
    {
        public int Span => End - Start;
    }

    /// <summary>The FM-index of <c>abyss-map</c> over the alphabet <c>-ACGT</c>; every other byte of the file has the code of <c>-</c>.</summary>
    private sealed class AbyssFmIndex
    {
        private const int Alphabet = 5, Sample = 32, Sentinel = 5;
        private readonly int[] _sa;       // _sa[0] = n (the empty suffix)
        private readonly byte[] _bwt;
        private readonly int[][] _checkpoints;
        private readonly int[] _first = new int[Alphabet];

        public AbyssFmIndex(string text)
        {
            int n = text.Length;
            var code = new byte[n];
            for (int i = 0; i < n; i++) code[i] = (byte)Code(text[i]);
            var order = SuffixOrder(code);
            _sa = new int[n + 1];
            _sa[0] = n;
            Array.Copy(order, 0, _sa, 1, n);
            _bwt = new byte[n + 1];
            var counts = new int[Alphabet];
            _checkpoints = new int[(n + 1) / Sample + 1][];
            for (int i = 0; i <= n; i++)
            {
                if (i % Sample == 0) _checkpoints[i / Sample] = (int[])counts.Clone();
                _bwt[i] = _sa[i] == 0 ? (byte)Sentinel : code[_sa[i] - 1];
                if (_bwt[i] < Alphabet) counts[_bwt[i]]++;
            }

            if ((n + 1) % Sample == 0) _checkpoints[(n + 1) / Sample] = (int[])counts.Clone();
            var total = new int[Alphabet];
            foreach (byte c in code) total[c]++;
            _first[0] = 1;
            for (int c = 1; c < Alphabet; c++) _first[c] = _first[c - 1] + total[c - 1];
        }

        private static int Code(char c) => c switch { 'A' => 1, 'C' => 2, 'G' => 3, 'T' => 4, _ => 0 };

        /// <summary>Prefix doubling: the start positions of the suffixes in lexicographic order (a proper prefix first).</summary>
        private static int[] SuffixOrder(byte[] code)
        {
            int n = code.Length;
            var sa = new int[n];
            var rank = new int[n];
            var next = new int[n];
            var key = new long[n];
            for (int i = 0; i < n; i++) rank[i] = code[i];
            int h = 1;
            while (true)
            {
                for (int i = 0; i < n; i++)
                {
                    sa[i] = i;
                    key[i] = ((long)rank[i] << 32) | (uint)(i + h < n ? rank[i + h] + 1 : 0);
                }

                var keys = (long[])key.Clone();
                Array.Sort(keys, sa);
                int r = 0;
                for (int i = 0; i < n; i++)
                {
                    if (i > 0 && keys[i] != keys[i - 1]) r++;
                    next[sa[i]] = r;
                }

                Array.Copy(next, rank, n);
                if (n == 0 || r == n - 1) return sa;
                h *= 2;
            }
        }

        private int Rank(int c, int i)
        {
            int result = _checkpoints[i / Sample][c];
            for (int j = i - i % Sample; j < i; j++)
                if (_bwt[j] == c) result++;
            return result;
        }

        public int Locate(int i) => _sa[i];

        /// <summary><c>findSubstring</c>: the longest exact substring of at least <paramref name="k"/> bases, scanning the end positions from the last.</summary>
        public AbyssFmMatch Find(string query, int k)
        {
            int length = query.Length;
            var best = new AbyssFmMatch(0, 0, 0, k > 0 ? k - 1 : 0, 1);
            var memo = new (int L, int U)[length];
            int memoStart = 0;
            for (int end = length; end > 0; end--)
            {
                if (end < best.Span) return best;
                var match = FindSuffix(query, end, memo, memoStart++);
                if (match.Span > best.Span) best = match;
                else if (match.Span == best.Span) best = best with { Num = best.Num + 1 };
            }

            return best;
        }

        private AbyssFmMatch FindSuffix(string query, int end, (int L, int U)[] memo, int m)
        {
            int l = 0, u = _bwt.Length;
            int i;
            for (i = end - 1; i >= 0 && l < u; i--)
            {
                int c = query[i] switch { 'A' => 1, 'C' => 2, 'G' => 3, 'T' => 4, _ => -1 };
                if (c < 0) break;
                int l1 = _first[c] + Rank(c, l), u1 = _first[c] + Rank(c, u);
                if (l1 >= u1) break;
                l = l1;
                u = u1;
                if (memo[m].L == l && memo[m].U == u) break; // this vertex of the prefix DAWG has been visited
                memo[m++] = (l, u);
            }

            return new AbyssFmMatch(l, u, i + 1, end, 1);
        }
    }
}
