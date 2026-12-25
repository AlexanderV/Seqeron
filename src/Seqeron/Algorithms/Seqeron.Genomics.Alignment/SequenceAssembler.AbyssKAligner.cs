using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-SCAFFOLD-001 R28a: KAligner, ParseAligns and Consensus of ABySS 2.3.7 (KAligner/Aligner.cpp, KAligner.cpp, ParseAligns/ParseAligns.cpp,
// Consensus/Consensus.cpp; read as text only), used by `abyss-pe aligner=kaligner` and `abyss-pe cs=`. Nucleotide space only.

/// <summary>Result of <see cref="SequenceAssembler.AbyssParseAligns"/>: the SAM records of the pairs that span two contigs and the fragment-size histogram
/// (<c>-h</c>: size TAB count, ascending).</summary>
public sealed record AbyssParseAlignsResult(IReadOnlyList<string> Sam, string Histogram);

public static partial class SequenceAssembler
{
    private sealed class KaAlignment(string contig, int contigStart, int readStart, int length, int readLength, bool reverse)
    {
        public readonly string Contig = contig;
        public int ContigStart = contigStart;
        public readonly int ReadStart = readStart, ReadLength = readLength;
        public int Length = length;
        public readonly bool Reverse = reverse;

        public int TargetAtQueryStart => Reverse ? ContigStart + Length + ReadStart : ContigStart - ReadStart;

        public override string ToString() =>
            string.Create(CultureInfo.InvariantCulture, $"{Contig} {ContigStart} {ReadStart} {Length} {ReadLength} {(Reverse ? 1 : 0)}");
    }

    /// <summary>
    /// ABySS 2.3.7 <c>KAligner -j1 -l K [-m] [--seq]</c>: all perfect matches of at least <paramref name="k"/> bases of every read (and its reverse
    /// complement) to the target contigs, one line per read (<c>id [sequence]</c>, then per match TAB <c>contig contig-start read-start length
    /// read-length reverse</c>), after the <c>@HD</c>, <c>@PG</c> and <c>@SQ</c> header lines.
    /// </summary>
    /// <param name="reads">The reads with their ids.</param>
    /// <param name="targetFasta">The contigs.</param>
    /// <param name="k">The minimum match length.</param>
    /// <param name="multimap"><c>-m</c>: keep k-mers that occur more than once in the target (default: they are ignored).</param>
    /// <param name="printSequence"><c>--seq</c>.</param>
    /// <param name="commandLine">The command line of the <c>@PG</c> header.</param>
    public static IReadOnlyList<string> AbyssKAligner(IReadOnlyList<(string Id, string Sequence)> reads, string targetFasta, int k,
        bool multimap = false, bool printSequence = false, string commandLine = "KAligner")
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentNullException.ThrowIfNull(targetFasta);
        ArgumentOutOfRangeException.ThrowIfLessThan(k, 1);
        var targets = ReadAbyssFasta(targetFasta).Select(r => (r.Id, Sequence: r.Sequence.ToUpperInvariant())).ToList();
        var lines = new List<string> { "@HD\tVN:1.0", "@PG\tID:KAligner\tVN:2.3.7\tCL:" + commandLine };

        var unique = new Dictionary<string, (int Contig, int Position, bool Duplicate)>(StringComparer.Ordinal);
        var multi = new Dictionary<string, List<(int Contig, int Position)>>(StringComparer.Ordinal);
        for (int c = 0; c < targets.Count; c++)
        {
            string s = targets[c].Sequence;
            lines.Add(string.Create(CultureInfo.InvariantCulture, $"@SQ\tSN:{targets[c].Id}\tLN:{s.Length}"));
            for (int i = 0; i + k <= s.Length; i++)
            {
                if (s.AsSpan(i, k).IndexOfAnyExcept("ACGT") >= 0) continue;
                string kmer = s.Substring(i, k);
                if (multimap)
                {
                    if (!multi.TryGetValue(kmer, out var list)) multi[kmer] = list = [];
                    list.Add((c, i));
                    continue;
                }

                string rc = DnaSequence.GetReverseComplementString(kmer);
                if (unique.TryGetValue(rc, out var other)) unique[rc] = other with { Duplicate = true };
                else if (unique.TryGetValue(kmer, out var same)) unique[kmer] = same with { Duplicate = true };
                else unique[kmer] = (c, i, false);
            }
        }

        // equal keys of the unordered_multimap come out in reverse order of insertion
        foreach (var list in multi.Values) list.Reverse();

        var output = new StringBuilder();
        foreach (var (id, sequence) in reads)
        {
            string s = sequence.ToUpperInvariant();
            output.Clear().Append(id);
            if (printSequence) output.Append(' ').Append(s);
            for (int strand = 0; strand < 2; strand++)
            {
                bool reverse = strand == 1;
                string query = reverse ? DnaSequence.GetReverseComplementString(s) : s;
                if (query.Length < k) continue;
                var hits = new SortedDictionary<int, List<(int ReadStart, int ContigStart)>>();
                bool good = query.AsSpan().IndexOfAnyExcept("ACGT") < 0;
                int last = query.Length - k;

                void Align(int i)
                {
                    if (!good && query.AsSpan(i, k).IndexOfAnyExcept("ACGT") >= 0) return;
                    string kmer = query.Substring(i, k);
                    int readStart = reverse ? query.Length - i - k : i;
                    void Add(int contig, int position)
                    {
                        if (!hits.TryGetValue(contig, out var list)) hits[contig] = list = [];
                        list.Add((readStart, position));
                    }

                    if (multimap)
                    {
                        if (multi.TryGetValue(kmer, out var positions))
                            foreach (var (contig, position) in positions) Add(contig, position);
                    }
                    else if (unique.TryGetValue(kmer, out var hit) && !hit.Duplicate) Add(hit.Contig, hit.Position);
                }

                Align(0);
                if (last > 0)
                {
                    Align(last);
                    // a read of at most 2k bases whose first and last k-mer agree needs no k-mer in between
                    bool whole = false;
                    if (good && query.Length <= 2 * k && hits.Count == 1 && hits.Values.First() is { Count: 2 } two)
                    {
                        int step = reverse ? two[0].ReadStart - two[1].ReadStart : two[1].ReadStart - two[0].ReadStart;
                        whole = step == last && two[1].ContigStart == two[0].ContigStart + step;
                    }

                    if (!whole)
                        for (int i = 1; i < last; i++) Align(i);
                }

                foreach (var (contig, list) in hits)
                {
                    var order = Enumerable.Range(0, list.Count).ToArray();
                    AbyssStdSort(order, (a, b) => list[a].ReadStart < list[b].ReadStart);
                    var previous = list[order[0]];
                    var current = new KaAlignment(targets[contig].Id, previous.ContigStart, previous.ReadStart, k, query.Length, reverse);
                    for (int n = 1; n < order.Length; n++)
                    {
                        var next = list[order[n]];
                        int step = next.ReadStart - previous.ReadStart;
                        if (next.ContigStart == previous.ContigStart + (reverse ? -step : step) && step <= k)
                        {
                            current.Length += step;
                            if (reverse) current.ContigStart -= step;
                        }
                        else
                        {
                            output.Append('\t').Append(current.ToString());
                            current = new KaAlignment(targets[contig].Id, next.ContigStart, next.ReadStart, k, query.Length, reverse);
                        }

                        previous = next;
                    }

                    output.Append('\t').Append(current.ToString());
                }
            }

            lines.Add(output.ToString());
        }

        return lines;
    }

    private static List<KaAlignment> ParseKaAlignments(string[] fields) => fields.Skip(1).Select(f =>
    {
        var t = f.Split(' ');
        if (t.Length != 6) throw new ArgumentException($"invalid KAligner alignment: '{f}'.");
        return new KaAlignment(t[0], int.Parse(t[1], CultureInfo.InvariantCulture), int.Parse(t[2], CultureInfo.InvariantCulture),
            int.Parse(t[3], CultureInfo.InvariantCulture), int.Parse(t[4], CultureInfo.InvariantCulture), t[5] == "1");
    }).ToList();

    /// <summary>
    /// ABySS 2.3.7 <c>ParseAligns -k K -h HIST</c> on the KAligner format: pairs the reads (<c>/1</c> with <c>/2</c>), collects the fragment sizes of the pairs
    /// within one contig and writes the pairs that join two contigs as SAM records.
    /// </summary>
    /// <param name="lines">The <c>KAligner</c> output lines.</param>
    /// <param name="k">The minimum alignment length.</param>
    public static AbyssParseAlignsResult AbyssParseAligns(IEnumerable<string> lines, int k)
    {
        ArgumentNullException.ThrowIfNull(lines);
        ArgumentOutOfRangeException.ThrowIfLessThan(k, 1);
        var waiting = new Dictionary<string, List<KaAlignment>>(StringComparer.Ordinal);
        var histogram = new SortedDictionary<int, long>();
        var sam = new List<string>();
        long fr = 0, rf = 0, ff = 0;

        // every match lies at its own read positions
        bool Unique(List<KaAlignment> list)
        {
            if (list.Count == 1) return true;
            var covered = new int[list[0].ReadLength - k + 1];
            foreach (var a in list)
                for (int i = a.ReadStart; i < a.ReadStart + a.Length - k + 1; i++)
                    if (++covered[i] > 1) return false;
            return true;
        }

        static KaAlignment Flip(KaAlignment a, string id) => id.EndsWith("F3", StringComparison.Ordinal)
            ? new KaAlignment(a.Contig, a.ContigStart, a.ReadLength - (a.ReadStart + a.Length), a.Length, a.ReadLength, !a.Reverse)
            : a;

        static string Record(KaAlignment a, KaAlignment mate)
        {
            int clip0 = a.ReadStart, clip1 = a.ReadLength - (a.ReadStart + a.Length);
            if (a.Reverse) (clip0, clip1) = (clip1, clip0);
            var cigar = new StringBuilder();
            if (clip0 > 0) cigar.Append(clip0).Append('S');
            cigar.Append(a.Length).Append('M');
            if (clip1 > 0) cigar.Append(clip1).Append('S');
            int flag = 0x1 | (a.Reverse ? 0x10 : 0) | (mate.Reverse ? 0x20 : 0);
            return string.Create(CultureInfo.InvariantCulture,
                $"*\t{flag}\t{a.Contig}\t{a.ContigStart + 1}\t255\t{cigar}\t{(a.Contig == mate.Contig ? "=" : mate.Contig)}\t{mate.ContigStart + 1}\t{mate.TargetAtQueryStart - a.TargetAtQueryStart}\t*\t*");
        }

        foreach (string line in lines)
        {
            if (line.Length == 0 || line[0] == '@') continue;
            var fields = line.Split('\t');
            string id = fields[0].Split(' ')[0];
            var alignments = ParseKaAlignments(fields);
            if (id.EndsWith(".fn", StringComparison.Ordinal) || (id.Length > 6 && id.Substring(id.Length - 6, 5) == ".part")) continue;
            char last = id[^1];
            char other = last switch { '1' => '2', '2' => '1', 'A' => 'B', 'B' => 'A', 'F' => 'R', 'R' => 'F', _ => '\0' };
            if (other == '\0') throw new InvalidOperationException($"ParseAligns: error: unexpected read ID `{id}'");
            string mateId = id[..^1] + other;
            if (!waiting.Remove(mateId, out var first))
            {
                if (!waiting.TryAdd(id, alignments)) throw new InvalidOperationException($"ParseAligns: error: duplicate read ID `{id}'");
                continue;
            }

            if (first.Count == 0 || alignments.Count == 0 || !Unique(first) || !Unique(alignments) || (first.Count > 2 && alignments.Count > 2)) continue;
            foreach (var x in first)
                foreach (var y in alignments)
                {
                    var a0 = Flip(x, mateId);
                    var a1 = Flip(y, id);
                    if (a0.Contig != a1.Contig)
                    {
                        sam.Add(Record(a0, a1));
                        sam.Add(Record(a1, a0));
                    }
                    else if (first.Count == 1 && alignments.Count == 1)
                    {
                        if (a0.Reverse != a1.Reverse)
                        {
                            var forward = a0.Reverse ? a1 : a0;
                            var backward = a0.Reverse ? a0 : a1;
                            int size = backward.TargetAtQueryStart - forward.TargetAtQueryStart;
                            histogram[size] = histogram.GetValueOrDefault(size) + 1;
                            if (size > 0) fr++;
                            else rf++;
                        }
                        else ff++;
                    }
                }
        }

        if (ff > fr && ff > rf) throw new InvalidOperationException("ParseAligns: error: The mate pairs of this library are oriented forward-forward (FF), which is not supported by ABySS.");
        return new AbyssParseAlignsResult(sam, string.Concat(histogram.Select(h => string.Create(CultureInfo.InvariantCulture, $"{h.Key}\t{h.Value}\n"))));
    }

    /// <summary>
    /// ABySS 2.3.7 <c>Consensus -o OUT CONTIGS</c> (nucleotide space): calls every base of every contig from the reads of <c>KAligner --seq</c>; contigs with less
    /// than 90 % agreement or without any covered base are omitted. The records are written in the order of the binary's <c>std::unordered_map</c>.
    /// </summary>
    /// <param name="contigsFasta">The contigs.</param>
    /// <param name="alignments">The <c>KAligner --seq</c> output lines.</param>
    public static string AbyssConsensus(string contigsFasta, IEnumerable<string> alignments)
    {
        ArgumentNullException.ThrowIfNull(contigsFasta);
        ArgumentNullException.ThrowIfNull(alignments);
        var contigs = new Dictionary<string, (string Sequence, string Comment, int[][] Counts)>(StringComparer.Ordinal);
        var ids = new List<string>();
        var fasta = contigsFasta.Split('\n');
        for (int i = 0; i + 1 < fasta.Length; i += 2)
        {
            if (fasta[i].Length == 0 || fasta[i][0] != '>') throw new ArgumentException("contigsFasta: expected one header and one sequence line per record.", nameof(contigsFasta));
            var head = fasta[i][1..].Split([' ', '\t'], 2);
            string sequence = fasta[i + 1];
            var comment = (head.Length > 1 ? head[1] : "").Split([' ', '\t'], 3, StringSplitOptions.RemoveEmptyEntries);
            uint coverage = comment.Length > 1 && uint.TryParse(comment[1], out uint c) ? c : 0;
            string rest = string.Create(CultureInfo.InvariantCulture, $"{sequence.Length} {coverage}") + (comment.Length > 2 ? " " + comment[2].TrimStart() : "");
            if (!contigs.ContainsKey(head[0])) ids.Add(head[0]);
            contigs[head[0]] = (sequence, rest, Enumerable.Range(0, sequence.Length).Select(_ => new int[4]).ToArray());
        }

        if (contigs.Count == 0) throw new ArgumentException("contigsFasta: no contigs.", nameof(contigsFasta));
        foreach (string line in alignments)
        {
            if (line.Length == 0 || line[0] == '@') continue;
            var fields = line.Split('\t');
            var head = fields[0].Split(' ');
            if (head.Length < 2) continue;
            foreach (var a in ParseKaAlignments(fields))
            {
                string s = a.Reverse ? DnaSequence.GetReverseComplementString(head[1]) : head[1];
                int readStart = a.Reverse ? a.ReadLength - (a.ReadStart + a.Length) : a.ReadStart;
                if (!contigs.TryGetValue(a.Contig, out var contig)) throw new InvalidOperationException($"Consensus: error: unexpected contig ID: `{a.Contig}'");
                int from = Math.Max(0, readStart - a.ContigStart);
                int to = Math.Min(a.ReadLength, readStart + contig.Counts.Length - a.ContigStart);
                for (int x = from; x < to; x++)
                {
                    int code = "ACGT".IndexOf(char.ToUpperInvariant(s[x]), StringComparison.Ordinal);
                    if (code >= 0) contig.Counts[a.ContigStart - readStart + x][code]++;
                }
            }
        }

        var result = new StringBuilder();
        foreach (string id in UnorderedMapOrder(ids))
        {
            var (sequence, comment, counts) = contigs[id];
            var called = new char[sequence.Length];
            long best = 0, second = 0;
            for (int x = 0; x < called.Length; x++)
            {
                int bestBase = -1, bestCount = 0, secondCount = 0;
                for (int b = 0; b < 4; b++)
                    if (counts[x][b] > bestCount)
                    {
                        bestBase = b;
                        secondCount = bestCount;
                        bestCount = counts[x][b];
                    }

                best += bestCount;
                second += secondCount;
                char call = bestBase < 0 ? 'N' : "ACGT"[bestBase];
                called[x] = char.IsLower(sequence[x]) ? char.ToLowerInvariant(call) : call;
            }

            if (called.AsSpan().IndexOfAny("ACGT") < 0) continue;
            float agreement = best / (float)(best + second);
            if (float.IsNaN(agreement) || agreement < .9) continue;
            result.Append('>').Append(id).Append(' ').Append(comment).Append('\n').Append(called).Append('\n');
        }

        return result.ToString();
    }

    /// <summary>The iteration order of a libstdc++ <c>std::unordered_map&lt;std::string, T&gt;</c> after inserting the keys in this order.</summary>
    private static IEnumerable<string> UnorderedMapOrder(IReadOnlyList<string> keys)
    {
        // the bucket counts of the default growth policy (max load factor 1, growth 2)
        ReadOnlySpan<int> sizes = [13, 29, 59, 127, 257, 541, 1109, 2357, 5087, 10273, 20753, 42043, 85229, 172933, 351061, 712697, 1447153, 2938679, 5967347, 12117689, 24607243];
        int level = 0, buckets = sizes[0];
        // a bucket that was empty goes to the front of the list; a new node goes to the front of its bucket
        var order = new LinkedList<List<string>>();
        var table = new Dictionary<int, List<string>>();
        var hashes = keys.ToDictionary(k => k, HashString, StringComparer.Ordinal);

        void Put(string key)
        {
            int b = (int)(hashes[key] % (ulong)buckets);
            if (!table.TryGetValue(b, out var bucket))
            {
                table[b] = bucket = [];
                order.AddFirst(bucket);
            }

            bucket.Insert(0, key);
        }

        for (int n = 0; n < keys.Count; n++)
        {
            if (n + 1 > buckets)
            {
                buckets = sizes[++level];
                var old = order.SelectMany(b => b).ToList();
                order.Clear();
                table.Clear();
                foreach (var key in old) Put(key);
            }

            Put(keys[n]);
        }

        return order.SelectMany(b => b);
    }

    /// <summary>libstdc++ <c>std::hash&lt;std::string&gt;</c> (<c>_Hash_bytes</c>, MurmurHash2 64A with the seed <c>0xc70f6907</c>) of an ASCII string.</summary>
    private static ulong HashString(string s)
    {
        const ulong mul = 0xc6a4a7935bd1e995UL;
        var bytes = Encoding.UTF8.GetBytes(s);
        unchecked
        {
            ulong hash = 0xc70f6907UL ^ ((ulong)bytes.Length * mul);
            int aligned = bytes.Length & ~7;
            for (int i = 0; i < aligned; i += 8)
            {
                ulong data = System.Buffers.Binary.BinaryPrimitives.ReadUInt64LittleEndian(bytes.AsSpan(i)) * mul;
                data = (data ^ (data >> 47)) * mul;
                hash = (hash ^ data) * mul;
            }

            if (aligned < bytes.Length)
            {
                ulong data = 0;
                for (int i = bytes.Length - 1; i >= aligned; i--) data = (data << 8) + bytes[i];
                hash = (hash ^ data) * mul;
            }

            hash = (hash ^ (hash >> 47)) * mul;
            return hash ^ (hash >> 47);
        }
    }
}
