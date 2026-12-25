using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-SCAFFOLD-001 R27c: ABySS 2.3.7 abyss-longseqdist (Scaffold/longseqdist.cpp with Common/SAM.h parseCigar and Graph/SAMIO.h), the estimator of the
// abyss-pe long= stage; verified against the real binary.

public static partial class SequenceAssembler
{
    private readonly record struct AbyssLongHit(string Query, int Vertex, uint ReadStart, uint Length);

    /// <summary>
    /// ABySS 2.3.7 <c>abyss-longseqdist -k K SAM</c>: for every long sequence, each pair of its alignments to two different contigs where the second is not contained
    /// in the first (on the query) is an edge of the contig graph; the estimate has distance and standard deviation <paramref name="minGap"/> and counts the sequences.
    /// Unmapped records and records of mapping quality 0 are skipped; the alignments of one query must be adjacent. The result is the dot graph
    /// (vertex lines with <c>l=</c> included; the <c>abyss-pe</c> recipe removes them).
    /// </summary>
    /// <param name="samLines">The SAM lines, header first (<c>@SQ</c> lines define the contigs).</param>
    /// <param name="k">The k-mer length (<c>-k</c>).</param>
    /// <param name="minGap"><c>--min-gap</c>.</param>
    /// <exception cref="ArgumentException">No <c>@SQ</c> record.</exception>
    /// <exception cref="InvalidOperationException">There are no alignment lines (the binary exits with an error).</exception>
    public static string AbyssLongSeqDist(IEnumerable<string> samLines, int k, int minGap = 200)
    {
        ArgumentNullException.ThrowIfNull(samLines);
        ArgumentOutOfRangeException.ThrowIfLessThan(k, 1);
        var names = new List<string>();
        var lengths = new List<string>();
        var index = new Dictionary<string, int>(StringComparer.Ordinal);
        var edges = new List<List<(int Target, uint Pairs)>>();
        var hits = new List<AbyssLongHit>();
        bool header = true, any = false;

        void Process()
        {
            if (hits.Count <= 1) return;
            LibstdcxxSort.Sort(hits, (a, b) => a.ReadStart < b.ReadStart);
            for (int i = 0; i < hits.Count; i++)
                for (int j = i + 1; j < hits.Count; j++)
                {
                    var x = hits[i];
                    var y = hits[j];
                    if (x.Vertex >> 1 == y.Vertex >> 1 || x.ReadStart + x.Length >= y.ReadStart + y.Length) continue;
                    int u = x.Vertex, v = y.Vertex, at = edges[u].FindIndex(e => e.Target == v);
                    if (at >= 0) { edges[u][at] = (v, edges[u][at].Pairs + 1); continue; } // the complementary edge keeps its own count
                    edges[u].Add((v, 1));
                    if (u != (v ^ 1)) edges[v ^ 1].Add((u ^ 1, 1));
                }
        }

        foreach (string line in samLines)
        {
            if (line.Length == 0) continue;
            if (header && line[0] == '@')
            {
                if (!line.StartsWith("@SQ\t", StringComparison.Ordinal)) continue;
                var t = line.Split('\t');
                if (t.Length < 3 || !t[1].StartsWith("SN:", StringComparison.Ordinal) || !t[2].StartsWith("LN:", StringComparison.Ordinal))
                    throw new ArgumentException("samLines: an @SQ record needs SN and LN.", nameof(samLines));
                if (!index.TryAdd(t[1][3..], names.Count)) throw new ArgumentException("samLines: duplicate @SQ name.", nameof(samLines));
                names.Add(t[1][3..]);
                lengths.Add(t[2][3..]);
                edges.Add([]);
                edges.Add([]);
                continue;
            }

            header = false;
            var f = line.Split('\t');
            if (f.Length < 6 || !int.TryParse(f[1], NumberStyles.None, CultureInfo.InvariantCulture, out int flag)
                || !int.TryParse(f[4], NumberStyles.None, CultureInfo.InvariantCulture, out int mapq))
                throw new ArgumentException("samLines: invalid SAM record.", nameof(samLines));
            any = true;
            var (start, length, targetSpan, querySpan) = ParseAbyssLongCigar(f[5], (flag & 16) != 0);
            if ((flag & 4) != 0 || querySpan < 1 || targetSpan < 1 || mapq == 0) continue;
            if (!index.TryGetValue(f[2], out int contig)) throw new ArgumentException($"samLines: unknown reference '{f[2]}'.", nameof(samLines));
            string query = f[0];
            if (query.Length >= 2 && query[^2] == '/' && query[^1] is '1' or '2' or '3') query = query[..^2];
            if (hits.Count > 0 && hits[0].Query != query)
            {
                Process();
                hits.Clear();
            }

            hits.Add(new AbyssLongHit(query, 2 * contig + ((flag & 16) != 0 ? 1 : 0), start, length));
        }

        if (names.Count == 0) throw new ArgumentException("error: no @SQ records in the SAM header", nameof(samLines));
        if (!any) throw new InvalidOperationException("abyss-longseqdist: there are no alignments");
        Process();

        string Node(int v) => names[v >> 1] + ((v & 1) == 0 ? "+" : "-");
        var sb = new StringBuilder("digraph adj {\n");
        sb.Append(CultureInfo.InvariantCulture, $"graph [k={k}]\nedge [d={1 - k}]\n");
        for (int v = 0; v < edges.Count; v++) sb.Append('"').Append(Node(v)).Append("\" [l=").Append(lengths[v >> 1]).Append("]\n");
        string gap = ((float)minGap).ToString("F1", CultureInfo.InvariantCulture);
        for (int u = 0; u < edges.Count; u++)
            foreach (var (v, pairs) in edges[u])
                sb.Append(CultureInfo.InvariantCulture, $"\"{Node(u)}\" -> \"{Node(v)}\" [d={minGap} e={gap} n={pairs}]\n");
        return sb.Append("}\n").ToString();
    }

    /// <summary><c>SAMAlignment::parseCigar</c> and <c>CigarCoord</c>: the longest <c>M</c> block and its start on the query strand, and the aligned spans.</summary>
    private static (uint Start, uint Length, uint TargetSpan, uint QuerySpan) ParseAbyssLongCigar(string cigar, bool reverse)
    {
        uint clip0 = 0, clip1 = 0, block = 0, target = 0, query = 0, n = 0;
        if (cigar == "*") return (0, 0, 0, 0);
        foreach (char c in cigar)
        {
            if (char.IsAsciiDigit(c)) { n = n * 10 + (uint)(c - '0'); continue; }
            switch (c)
            {
                case 'M':
                    target += n;
                    query += n;
                    if (block < n)
                    {
                        clip0 += block + clip1;
                        block = n;
                        clip1 = 0;
                    }
                    else clip1 += n;
                    break;
                case 'X' or '=':
                    target += n;
                    query += n;
                    clip1 += n;
                    break;
                case 'I':
                    query += n;
                    clip1 += n;
                    break;
                case 'D' or 'N' or 'P': target += n; break;
                case 'H' or 'S': clip1 += n; break;
                default: throw new ArgumentException($"error: invalid CIGAR: `{cigar}'");
            }

            n = 0;
        }

        return (reverse ? clip1 : clip0, block, target, query);
    }
}
