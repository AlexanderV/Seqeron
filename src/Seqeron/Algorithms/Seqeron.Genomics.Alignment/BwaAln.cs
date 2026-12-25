using System.Globalization;
using System.Numerics;
using System.Text;

namespace Seqeron.Genomics.Alignment;

// BWA 0.7.17 `bwa aln` + `bwa samse` (bwtaln.c, bwtgap.c, bwase.c, bwaseqio.c; read as text only) over the FM-index of BwaMemIndex (the same .bwt/.sa/.pac
// as `bwa index`), as `abyss-pe aligner=bwa` runs them with the default options. Verified against the real binaries (apt bwa 0.7.17) by
// tools/review/oracles/B10/abyss_aligners_real_oracle.py.

public sealed partial class BwaMemIndex
{
    private const int AlnMismatch = 3, AlnGapOpen = 11, AlnGapExtend = 4, AlnMaxGapOpen = 1, AlnMaxGapExtend = 6, AlnIndelEndSkip = 5, AlnMaxDelOcc = 10;
    private const int AlnMaxEntries = 2000000, AlnMaxSeedDiff = 2, AlnSeedLength = 32, AlnMaxTop2 = 30, AlnChunk = 0x40000;
    private const double AlnMissingProbability = (double)0.04f, AlnErrorRate = 0.02;

    private readonly record struct AlnHit(int Mismatches, int GapOpens, int GapExtensions, int Insertions, int Deletions, long K, long L, int Score);

    private readonly record struct AlnEntry(int Score, int I, long K, long L, int Mismatches, int GapOpens, int GapExtensions, int Insertions, int Deletions, int State, int LastDiff);

    /// <summary><c>bwa_cal_maxdiff</c> (the factorial overflows as the C <c>int</c> does).</summary>
    private static int AlnMaxDiff(int length)
    {
        double lambda = Math.Exp(-length * AlnErrorRate), sum = lambda, y = 1.0;
        int x = 1;
        for (int k = 1; k < 1000; ++k)
        {
            y *= length * AlnErrorRate;
            x = unchecked(x * k);
            sum += lambda * y / x;
            if (1.0 - sum < AlnMissingProbability) return k;
        }

        return 2;
    }

    private void Occ2(long k, long l, Span<long> ck, Span<long> cl)
    {
        Occ4(k - 1, ck);
        Occ4(l, cl);
    }

    /// <summary><c>bwt_cal_width</c>: for every prefix the number of hits of its longest suffix that occurs and the lower bound of differences.</summary>
    private void AlnWidth(ReadOnlySpan<byte> s, long[] width, int[] bid)
    {
        long n = 2 * _lPac, k = 0, l = n;
        int b = 0;
        Span<long> ck = stackalloc long[4];
        Span<long> cl = stackalloc long[4];
        for (int i = 0; i < s.Length; ++i)
        {
            int c = s[i];
            if (c < 4)
            {
                Occ2(k, l, ck, cl);
                k = _l2[c] + ck[c] + 1;
                l = _l2[c] + cl[c];
            }

            if (k > l || c > 3)
            {
                k = 0;
                l = n;
                ++b;
            }

            width[i] = l - k + 1;
            bid[i] = b;
        }

        width[s.Length] = 0;
        bid[s.Length] = b + 1;
    }

    private bool AlnMatchExact(int length, byte[] s, ref long k, ref long l)
    {
        Span<long> ck = stackalloc long[4];
        Span<long> cl = stackalloc long[4];
        for (int i = length - 1; i >= 0; --i)
        {
            int c = s[i];
            if (c > 3) return false;
            Occ2(k, l, ck, cl);
            long nk = _l2[c] + ck[c] + 1, nl = _l2[c] + cl[c];
            if (nk > nl) return false;
            k = nk;
            l = nl;
        }

        return true;
    }

    /// <summary><c>bwt_match_gap</c>: best-first search of the alignments of <paramref name="seq"/> with mismatches and gaps.</summary>
    private List<AlnHit> AlnMatchGap(byte[] seq, long[] width, int[] bid, long[]? seedWidth, int[]? seedBid, int maxDiffOption, int maxGapOpen, Stack<AlnEntry>[] stacks)
    {
        int len = seq.Length;
        static int Score(int m, int o, int e) => m * AlnMismatch + o * AlnGapOpen + e * AlnGapExtend;
        var hits = new List<AlnHit>();
        int bestScore = Score(maxDiffOption + 1, maxGapOpen + 1, AlnMaxGapExtend + 1), bestDiff, maxDiff = maxDiffOption, bestCount = 0;
        int ambiguous = 0;
        foreach (byte c in seq)
            if (c > 3) ++ambiguous;
        if (ambiguous > maxDiff) return hits;
        foreach (var s in stacks) s.Clear();
        int best = stacks.Length, entries = 0;
        int seedLength = len > AlnSeedLength ? AlnSeedLength : int.MaxValue;

        void Push(int i, long k, long l, int nMm, int nGapo, int nGape, int nIns, int nDel, int state, bool isDiff)
        {
            int score = Score(nMm, nGapo, nGape);
            stacks[score].Push(new AlnEntry(score, i, k, l, nMm, nGapo, nGape, nIns, nDel, state, isDiff ? i : 0));
            ++entries;
            if (best > score) best = score;
        }

        const int StateM = 0, StateI = 1, StateD = 2;
        Push(len, 0, 2 * _lPac, 0, 0, 0, 0, 0, StateM, false);
        Span<long> cntK = stackalloc long[4];
        Span<long> cntL = stackalloc long[4];
        while (entries > 0)
        {
            if (entries > AlnMaxEntries) break;
            var e = stacks[best].Pop();
            --entries;
            if (entries == 0) best = stacks.Length;
            else if (stacks[best].Count == 0)
            {
                int i2 = best + 1;
                while (i2 < stacks.Length && stacks[i2].Count == 0) ++i2;
                best = i2;
            }

            long k = e.K, l = e.L;
            int i = e.I;
            if (e.Score > bestScore + AlnMismatch) break;
            int m = maxDiff - (e.Mismatches + e.GapOpens) - e.GapExtensions;
            if (m < 0) continue;
            int mSeed = 0;
            if (seedWidth != null) mSeed = AlnMaxSeedDiff - (e.Mismatches + e.GapOpens) - e.GapExtensions;
            if (i > 0 && m < bid[i - 1]) continue;

            bool found = false;
            if (i == 0) found = true;
            else if (m == 0)
            {
                if (AlnMatchExact(i, seq, ref k, ref l)) found = true;
                else continue;
            }

            if (found)
            {
                int score = Score(e.Mismatches, e.GapOpens, e.GapExtensions);
                if (hits.Count == 0)
                {
                    bestScore = score;
                    bestDiff = e.Mismatches + e.GapOpens + e.GapExtensions;
                    maxDiff = bestDiff + 1 > maxDiffOption ? maxDiffOption : bestDiff + 1;
                }

                if (score == bestScore) bestCount = unchecked(bestCount + (int)(l - k + 1));
                else if (bestCount > AlnMaxTop2) break;
                bool add = true;
                if (e.GapOpens != 0)
                    foreach (var h in hits)
                        if (h.K == k && h.L == l) { add = false; break; }
                if (add)
                {
                    // gap_shadow
                    long x = l - k + 1, max = 2 * _lPac;
                    for (int a = 0, j = 0; a < e.LastDiff; ++a)
                    {
                        if (width[a] > x) width[a] -= x;
                        else if (width[a] == x)
                        {
                            bid[a] = 1;
                            width[a] = max - (++j);
                        }
                    }

                    hits.Add(new AlnHit(e.Mismatches, e.GapOpens, e.GapExtensions, e.Insertions, e.Deletions, k, l, score));
                }

                continue;
            }

            --i;
            Occ2(k, l, cntK, cntL);
            long occ = l - k + 1;
            bool allowDiff = true, allowM = true;
            if (i > 0)
            {
                int ii = unchecked(i - (len - seedLength));
                if (bid[i - 1] > m - 1) allowDiff = false;
                else if (bid[i - 1] == m - 1 && bid[i] == m - 1 && width[i - 1] == width[i]) allowM = false;
                if (seedWidth != null && ii > 0)
                {
                    if (seedBid![ii - 1] > mSeed - 1) allowDiff = false;
                    else if (seedBid[ii - 1] == mSeed - 1 && seedBid[ii] == mSeed - 1 && seedWidth[ii - 1] == seedWidth[ii]) allowM = false;
                }
            }

            int tmp = e.GapOpens + e.GapExtensions;
            if (allowDiff && i >= AlnIndelEndSkip + tmp && len - i >= AlnIndelEndSkip + tmp)
            {
                if (e.State == StateM)
                {
                    if (e.GapOpens < maxGapOpen)
                    {
                        Push(i, k, l, e.Mismatches, e.GapOpens + 1, e.GapExtensions, e.Insertions + 1, e.Deletions, StateI, true);
                        for (int j = 0; j != 4; ++j)
                        {
                            k = _l2[j] + cntK[j] + 1;
                            l = _l2[j] + cntL[j];
                            if (k <= l) Push(i + 1, k, l, e.Mismatches, e.GapOpens + 1, e.GapExtensions, e.Insertions, e.Deletions + 1, StateD, true);
                        }
                    }
                }
                else if (e.State == StateI)
                {
                    if (e.GapExtensions < AlnMaxGapExtend)
                        Push(i, k, l, e.Mismatches, e.GapOpens, e.GapExtensions + 1, e.Insertions + 1, e.Deletions, StateI, true);
                }
                else if (e.GapExtensions < AlnMaxGapExtend && (e.GapExtensions + e.GapOpens < maxDiff || occ < AlnMaxDelOcc))
                {
                    for (int j = 0; j != 4; ++j)
                    {
                        k = _l2[j] + cntK[j] + 1;
                        l = _l2[j] + cntL[j];
                        if (k <= l) Push(i + 1, k, l, e.Mismatches, e.GapOpens, e.GapExtensions + 1, e.Insertions, e.Deletions + 1, StateD, true);
                    }
                }
            }

            if (allowDiff && allowM)
            {
                for (int j = 1; j <= 4; ++j)
                {
                    int c = (seq[i] + j) & 3;
                    bool mm = j != 4 || seq[i] > 3;
                    k = _l2[c] + cntK[c] + 1;
                    l = _l2[c] + cntL[c];
                    if (k <= l) Push(i, k, l, e.Mismatches + (mm ? 1 : 0), e.GapOpens, e.GapExtensions, e.Insertions, e.Deletions, StateM, mm);
                }
            }
            else if (seq[i] < 4)
            {
                int c = seq[i] & 3;
                k = _l2[c] + cntK[c] + 1;
                l = _l2[c] + cntL[c];
                if (k <= l) Push(i, k, l, e.Mismatches, e.GapOpens, e.GapExtensions, e.Insertions, e.Deletions, StateM, false);
            }
        }

        return hits;
    }

    private sealed class AlnRead
    {
        public required string Name;
        public required byte[] Forward;
        public string? Quality;
        public List<AlnHit> Hits = [];
        public bool Mapped;
        public int Mismatches, GapOpens, RefShift, Mapq;
        public int Top1, Top2;
        public long Row, Position;
        public bool Reverse;
    }

    /// <summary>
    /// <c>bwa aln target - | bwa samse target - reads</c> (BWA 0.7.17, default options: <c>-n 0.04 -o 1 -e -1 -i 5 -d 10 -l 32 -k 2 -M 3 -O 11 -E 4</c>, <c>samse -n 3</c>)
    /// for single-end reads: the SAM records (no header; see <see cref="SamHeader"/>) with <c>QNAME FLAG RNAME POS MAPQ CIGAR * 0 0 SEQ QUAL</c>, without the optional fields
    /// (<c>XT NM X0 X1 XM XO XG MD XA</c>). A trailing <c>/1</c> or <c>/2</c> of a name is removed, as <c>bwa</c> does.
    /// </summary>
    /// <param name="reads">Name, bases and FASTQ quality (null = FASTA), in file order (the <c>drand48</c> choice among equally good hits depends on it).</param>
    public IReadOnlyList<string> AlignAlnSamse(IReadOnlyList<(string Name, string Sequence, string? Quality)> reads)
    {
        ArgumentNullException.ThrowIfNull(reads);
        var list = new List<AlnRead>(reads.Count);
        foreach (var (name, sequence, quality) in reads)
        {
            if (string.IsNullOrEmpty(sequence)) throw new ArgumentException("reads: empty sequence.", nameof(reads));
            var forward = new byte[sequence.Length];
            for (int i = 0; i < sequence.Length; i++) forward[i] = (byte)Nt4(sequence[i]);
            string n = name.Length > 2 && name[^2] == '/' && name[^1] is '1' or '2' ? name[..^2] : name;
            list.Add(new AlnRead { Name = n, Forward = forward, Quality = quality });
        }

        // bwa aln: per chunk, the stacks are sized for the longest read
        for (int from = 0; from < list.Count; from += AlnChunk)
        {
            int to = Math.Min(list.Count, from + AlnChunk);
            int maxLength = 0;
            for (int r = from; r < to; r++) maxLength = Math.Max(maxLength, list[r].Forward.Length);
            int chunkDiff = AlnMaxDiff(maxLength), maxGapOpen = Math.Min(AlnMaxGapOpen, chunkDiff);
            var stacks = new Stack<AlnEntry>[(chunkDiff + 1) * AlnMismatch + (maxGapOpen + 1) * AlnGapOpen + (AlnMaxGapExtend + 1) * AlnGapExtend];
            for (int i = 0; i < stacks.Length; i++) stacks[i] = new Stack<AlnEntry>();
            var seedWidth = new long[AlnSeedLength + 1];
            var seedBid = new int[AlnSeedLength + 1];
            for (int r = from; r < to; r++)
            {
                var read = list[r];
                int len = read.Forward.Length;
                var reversed = (byte[])read.Forward.Clone();
                Array.Reverse(reversed);
                var width = new long[len + 1];
                var bid = new int[len + 1];
                AlnWidth(reversed, width, bid);
                bool seeded = len > AlnSeedLength;
                if (seeded) AlnWidth(reversed.AsSpan(len - AlnSeedLength, AlnSeedLength), seedWidth, seedBid);
                for (int i = 0; i < len; i++) reversed[i] = (byte)(reversed[i] > 3 ? 4 : 3 - reversed[i]);
                read.Hits = AlnMatchGap(reversed, width, bid, seeded ? seedWidth : null, seeded ? seedBid : null, AlnMaxDiff(len), maxGapOpen, stacks);
            }
        }

        // bwa samse: srand48(bns->seed = 11), bwa_aln2seq_core in read order
        ulong random = (11UL << 16) | 0x330EUL;
        double Drand48()
        {
            random = (random * 0x5DEECE66DUL + 0xBUL) & 0xFFFFFFFFFFFFUL;
            return random / 281474976710656.0;
        }

        foreach (var read in list)
        {
            if (read.Hits.Count == 0) continue;
            int best = read.Hits[0].Score, count = 0, i;
            for (i = 0; i < read.Hits.Count; ++i)
            {
                var p = read.Hits[i];
                if (p.Score > best) break;
                if (Drand48() * (p.L - p.K + 1 + count) > count)
                {
                    read.Mismatches = p.Mismatches;
                    read.GapOpens = p.GapOpens;
                    read.RefShift = p.Deletions - p.Insertions;
                    read.Row = p.K + (long)((p.L - p.K + 1) * Drand48());
                }

                count = unchecked(count + (int)(p.L - p.K + 1));
            }

            read.Top1 = count;
            for (; i < read.Hits.Count; ++i) count = unchecked(count + (int)(read.Hits[i].L - read.Hits[i].K + 1));
            read.Top2 = count - read.Top1;
            read.Mapped = true;
        }

        var lines = new List<string>(list.Count);
        var matrix = BwaMemKsw.FillScoreMatrix(1, 3);
        foreach (var read in list)
        {
            int len = read.Forward.Length;
            var cigar = new List<(int Length, int Op)>();
            var reverseStrand = new byte[len];
            for (int i = 0; i < len; i++) reverseStrand[i] = (byte)(read.Forward[len - 1 - i] > 3 ? 4 : 3 - read.Forward[len - 1 - i]);
            if (read.Mapped)
            {
                // bwa_approx_mapQ and bwa_sa2pos
                int maxDiff = AlnMaxDiff(len);
                if (read.Top1 == 0) read.Mapq = 23;
                else if (read.Top1 > 1) read.Mapq = 0;
                else if (read.Mismatches == maxDiff) read.Mapq = 25;
                else if (read.Top2 == 0) read.Mapq = 37;
                else
                {
                    int log = (int)(4.343 * Math.Log(Math.Min(read.Top2, 255)) + 0.5);
                    read.Mapq = 23 < log ? 0 : 23 - log;
                }

                int refLength = len + read.RefShift;
                long position = SuffixArrayAt(read.Row);
                if (position < _lPac && _lPac < position + refLength) read.Mapped = false; // bridges the two strands
                else
                {
                    bool isReverseHalf = position >= _lPac;
                    if (isReverseHalf) position = 2 * _lPac - 1 - position;
                    read.Reverse = !isReverseHalf;
                    if (isReverseHalf) position = position + 1 < refLength ? 0 : position - refLength + 1;
                    read.Position = position;
                    if (read.GapOpens != 0) AlnRefine(read, read.Reverse ? reverseStrand : read.Forward, matrix, cigar);
                }
            }

            var sb = new StringBuilder(read.Name);
            string Sequence(bool reverse)
            {
                var s = reverse ? reverseStrand : read.Forward;
                return string.Create(len, s, static (chars, bases) =>
                {
                    for (int i = 0; i < chars.Length; i++) chars[i] = "ACGTN"[Math.Min((int)bases[i], 4)];
                });
            }

            if (read.Mapped)
            {
                long end = read.Position;
                if (cigar.Count == 0) end += len;
                else
                    foreach (var (length, op) in cigar)
                        if (op is 0 or 2) end += length;
                int rid = Pos2Rid(read.Position);
                int flag = 0;
                if (end - _offsets[rid] > _lengths[rid]) flag |= 4; // the alignment bridges two reference sequences
                if (read.Reverse) flag |= 16;
                sb.Append('\t').Append(flag).Append('\t').Append(_names[rid]).Append('\t').Append((int)(read.Position - _offsets[rid] + 1)).Append('\t').Append(read.Mapq).Append('\t');
                if (cigar.Count == 0) sb.Append(len).Append('M');
                else
                    foreach (var (length, op) in cigar) sb.Append(length).Append("MIDS"[op]);
                sb.Append("\t*\t0\t0\t");
            }
            else sb.Append("\t4\t*\t0\t0\t*\t*\t0\t0\t");

            bool flip = read.Mapped && read.Reverse;
            sb.Append(Sequence(flip)).Append('\t');
            if (read.Quality == null) sb.Append('*');
            else if (flip) sb.Append(read.Quality.Reverse().ToArray());
            else sb.Append(read.Quality);
            lines.Add(sb.ToString());
        }

        return lines;
    }

    /// <summary><c>bwa_refine_gapped_core</c>: the CIGAR of a gapped hit by global alignment (1/3/5/1), terminal insertions soft-clipped, terminal deletions removed.</summary>
    private void AlnRefine(AlnRead read, byte[] query, sbyte[] matrix, List<(int Length, int Op)> cigar)
    {
        int len = query.Length;
        long begin = read.Position, end = begin + len + read.RefShift;
        if (end > _lPac || end <= begin) throw new InvalidOperationException("bwa samse: a gapped alignment runs past the end of the reference.");
        var target = new byte[end - begin];
        for (long k = begin; k < end; k++) target[k - begin] = PacBase(k);
        int w = (int)(Math.Abs(target.Length - len) * 1.5);
        BwaMemKswAlign.Global(len, query, target.Length, target, 5, matrix, 5, 1, 5, 1, Math.Max(50, w), cigar);
        if (cigar[^1].Op == 1) cigar[^1] = (cigar[^1].Length, 3);
        if (cigar[0].Op == 1) cigar[0] = (cigar[0].Length, 3);
        if (cigar[^1].Op == 2) cigar.RemoveAt(cigar.Count - 1);
        if (cigar[0].Op == 2)
        {
            read.Position += cigar[0].Length;
            cigar.RemoveAt(0);
        }
    }
}
