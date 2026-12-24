using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Alignment;

/// <summary>The insert-size distribution of one read orientation (<c>mem_pestat_t</c>).</summary>
/// <param name="Orientation">"FF", "FR", "RF" or "RR".</param>
/// <param name="Failed">Too few pairs: this orientation is not used for rescue or pairing.</param>
/// <param name="Low">Lower bound of a proper pair.</param>
/// <param name="High">Upper bound of a proper pair.</param>
/// <param name="Mean">Mean insert size.</param>
/// <param name="StandardDeviation">Standard deviation.</param>
public sealed record BwaMemInsertSizeStats(string Orientation, bool Failed, int Low, int High, double Mean, double StandardDeviation);

/// <summary>The SAM records of one read pair.</summary>
public sealed record BwaMemPairRecords(IReadOnlyList<BwaMemSamRecord> First, IReadOnlyList<BwaMemSamRecord> Second);

/// <summary>The result of <c>bwa mem -p</c>: the records of every read in input order, whether the read was aligned as a mate of a pair, and the insert-size distributions of every batch that has pairs.</summary>
public sealed record BwaMemSmartPairingResult(IReadOnlyList<IReadOnlyList<BwaMemSamRecord>> Reads, IReadOnlyList<bool> Paired, IReadOnlyList<IReadOnlyList<BwaMemInsertSizeStats>> BatchStatistics);

/// <summary>The result of paired-end <c>bwa mem</c>: the records of every pair in input order and, per batch, the four insert-size distributions.</summary>
public sealed record BwaMemPairedResult(IReadOnlyList<BwaMemPairRecords> Pairs, IReadOnlyList<IReadOnlyList<BwaMemInsertSizeStats>> BatchStatistics);

public sealed partial class BwaMemIndex
{
    private const int MinDirectionCount = 10;
    private const double MinSubRatio = 0.8, MinDirectionRatio = 0.05, OutlierBound = 2.0, MappingBound = 3.0, MaxStdDevs = 4.0;

    private struct PeStat
    {
        public bool Failed;
        public int Low, High;
        public double Avg, Std;
    }

    /// <summary>
    /// Paired-end <c>bwa mem</c>: per batch of <see cref="BwaMemSamOptions.BatchBases"/> bases the regions of all reads, the insert-size estimate (<c>mem_pestat</c>), then for every pair mate rescue
    /// (<c>mem_matesw</c>), pairing (<c>mem_pair</c>) and the paired MAPQ and flags (<c>mem_sam_pe</c>).
    /// </summary>
    /// <param name="pairs">The pairs; both ends of a pair must have the same name (after removing <c>/1</c>, <c>/2</c>).</param>
    /// <param name="options">Alignment options (<c>null</c> = defaults).</param>
    /// <param name="samOptions">Output switches.</param>
    /// <exception cref="ArgumentException">The two names of a pair differ.</exception>
    public BwaMemPairedResult AlignPairedEnd(IReadOnlyList<(BwaMemRead First, BwaMemRead Second)> pairs, BwaMemOptions? options = null, BwaMemSamOptions? samOptions = null)
    {
        ArgumentNullException.ThrowIfNull(pairs);
        var opt = options ?? BwaMemOptions.Default;
        var sam = samOptions ?? BwaMemSamOptions.Default;
        if (sam.BatchBases < 1) throw new ArgumentOutOfRangeException(nameof(samOptions), "BatchBases must be positive.");
        var mat = opt.GetMatrix();
        string? rg = ReadGroupId(sam);
        var results = new List<BwaMemPairRecords>(pairs.Count);
        var statistics = new List<IReadOnlyList<BwaMemInsertSizeStats>>();
        int start = 0;
        long processed = 0;
        while (start < pairs.Count)
        {
            var queries = new List<Query>();
            long size = 0;
            int end = start;
            while (end < pairs.Count && size < sam.BatchBases)
            {
                var q1 = Prepare(pairs[end].First);
                var q2 = Prepare(pairs[end].Second);
                if (q1.Name != q2.Name) throw new ArgumentException($"Paired reads have different names: \"{q1.Name}\", \"{q2.Name}\".", nameof(pairs));
                queries.Add(q1);
                queries.Add(q2);
                size += q1.Seq.Length + q2.Seq.Length;
                ++end;
            }

            results.AddRange(AlignPairBatch(opt, sam, mat, rg, queries, processed, statistics));
            processed += queries.Count;
            start = end;
        }

        return new BwaMemPairedResult(results, statistics);
    }

    /// <summary><c>mem_process_seqs</c> of a batch of pairs (ends interleaved): the regions of all reads, the insert-size distribution, then every pair.</summary>
    private List<BwaMemPairRecords> AlignPairBatch(BwaMemOptions opt, BwaMemSamOptions sam, sbyte[] mat, string? rg, List<Query> queries, long processed,
        List<IReadOnlyList<BwaMemInsertSizeStats>> statistics)
    {
        var regs = new List<Reg>[queries.Count];
        for (int i = 0; i < queries.Count; i++) regs[i] = new List<Reg>(AlignCore(opt, mat, queries[i].Seq));
        var pes = sam.InsertSize is { } given ? FixedStatistics(given) : EstimateInsertSizes(opt, regs);
        statistics.Add(Enumerable.Range(0, 4).Select(d => new BwaMemInsertSizeStats(
            new string(new[] { "FR"[d >> 1], "FR"[d & 1] }), pes[d].Failed, pes[d].Low, pes[d].High, pes[d].Avg, pes[d].Std)).ToArray());
        var results = new List<BwaMemPairRecords>(queries.Count >> 1);
        for (int i = 0; i < queries.Count >> 1; i++)
            results.Add(SamPair(opt, sam, mat, rg, pes, (processed >> 1) + i, queries[i << 1], queries[i << 1 | 1], regs[i << 1], regs[i << 1 | 1]));
        return results;
    }

    /// <summary>
    /// <c>bwa mem -p</c> (smart pairing) over one interleaved input: per batch, consecutive reads with the same name form a pair (<c>bseq_classify</c>); the other reads are aligned single-end.
    /// The single reads of a batch are numbered before its pairs; the insert-size distribution comes from the pairs of the batch. Records are returned per read in input order.
    /// </summary>
    /// <param name="reads">The reads.</param>
    /// <param name="options">Alignment options (<c>null</c> = defaults).</param>
    /// <param name="samOptions">Output switches; a batch ends at an even number of reads with at least <see cref="BwaMemSamOptions.BatchBases"/> bases.</param>
    public BwaMemSmartPairingResult AlignSmartPairing(IReadOnlyList<BwaMemRead> reads, BwaMemOptions? options = null, BwaMemSamOptions? samOptions = null)
    {
        ArgumentNullException.ThrowIfNull(reads);
        var opt = options ?? BwaMemOptions.Default;
        var sam = samOptions ?? BwaMemSamOptions.Default;
        if (sam.BatchBases < 1) throw new ArgumentOutOfRangeException(nameof(samOptions), "BatchBases must be positive.");
        var mat = opt.GetMatrix();
        string? rg = ReadGroupId(sam);
        var results = new IReadOnlyList<BwaMemSamRecord>[reads.Count];
        var paired = new bool[reads.Count];
        var statistics = new List<IReadOnlyList<BwaMemInsertSizeStats>>();
        int start = 0;
        while (start < reads.Count)
        {
            var batch = new List<Query>();
            long size = 0;
            while (start + batch.Count < reads.Count)
            {
                var q = Prepare(reads[start + batch.Count]);
                batch.Add(q);
                size += q.Seq.Length;
                if (size >= sam.BatchBases && (batch.Count & 1) == 0) break;
            }

            var single = new List<int>();
            var pairs = new List<int>();
            int next = 0;
            while (next < batch.Count)
            {
                if (next + 1 < batch.Count && batch[next].Name == batch[next + 1].Name) { pairs.Add(next++); pairs.Add(next++); }
                else single.Add(next++);
            }

            for (int k = 0; k < single.Count; k++)
                results[start + single[k]] = AlignOne(opt, sam, mat, rg, batch[single[k]], (long)start + k);
            if (pairs.Count != 0)
            {
                var records = AlignPairBatch(opt, sam, mat, rg, pairs.Select(i => batch[i]).ToList(), (long)start + single.Count, statistics);
                for (int k = 0; k < records.Count; k++)
                {
                    int i = start + pairs[k << 1], j = start + pairs[k << 1 | 1];
                    results[i] = records[k].First;
                    results[j] = records[k].Second;
                    paired[i] = paired[j] = true;
                }
            }

            start += batch.Count;
        }

        return new BwaMemSmartPairingResult(results, paired, statistics);
    }

    private static PeStat[] FixedStatistics(BwaMemInsertSize given)
    {
        var pes = new PeStat[4];
        for (int d = 0; d < 4; d++) pes[d].Failed = true;
        ref var p = ref pes[1];
        p.Failed = false;
        p.Avg = given.Mean;
        p.Std = given.StandardDeviation ?? p.Avg * .1;
        p.High = (int)(p.Avg + 4.0 * p.Std + .499);
        p.Low = (int)(p.Avg - 4.0 * p.Std + .499);
        if (p.Low < 1) p.Low = 1;
        if (given.Max is { } max) p.High = max;
        if (given.Min is { } min) p.Low = min;
        return pes;
    }

    /// <summary><c>mem_infer_dir</c>: the orientation of two hits and their distance.</summary>
    private int InferDirection(long b1, long b2, out long dist)
    {
        bool r1 = b1 >= _lPac, r2 = b2 >= _lPac;
        long p2 = r1 == r2 ? b2 : (_lPac << 1) - 1 - b2;
        dist = p2 > b1 ? p2 - b1 : b1 - p2;
        return (r1 == r2 ? 0 : 1) ^ (p2 > b1 ? 0 : 3);
    }

    private static int CalSub(BwaMemOptions opt, List<Reg> r)
    {
        int j;
        for (j = 1; j < r.Count; ++j)
        {
            int bMax = r[j].Qb > r[0].Qb ? r[j].Qb : r[0].Qb;
            int eMin = r[j].Qe < r[0].Qe ? r[j].Qe : r[0].Qe;
            if (eMin > bMax)
            {
                int minL = r[j].Qe - r[j].Qb < r[0].Qe - r[0].Qb ? r[j].Qe - r[j].Qb : r[0].Qe - r[0].Qb;
                if (eMin - bMax >= minL * opt.MaskLevel) break;
            }
        }

        return j < r.Count ? r[j].Score : opt.MinSeedLength * opt.MatchScore;
    }

    /// <summary><c>mem_pestat</c>.</summary>
    private PeStat[] EstimateInsertSizes(BwaMemOptions opt, List<Reg>[] regs)
    {
        var pes = new PeStat[4];
        var isize = new[] { new List<long>(), new List<long>(), new List<long>(), new List<long>() };
        for (int i = 0; i < regs.Length >> 1; ++i)
        {
            var r0 = regs[i << 1];
            var r1 = regs[i << 1 | 1];
            if (r0.Count == 0 || r1.Count == 0) continue;
            if (CalSub(opt, r0) > MinSubRatio * r0[0].Score) continue;
            if (CalSub(opt, r1) > MinSubRatio * r1[0].Score) continue;
            if (r0[0].Rid != r1[0].Rid) continue;
            int dir = InferDirection(r0[0].Rb, r1[0].Rb, out long dist);
            if (dist != 0 && dist <= opt.MaxInsertSize) isize[dir].Add(dist);
        }

        for (int d = 0; d < 4; ++d)
        {
            var q = isize[d];
            ref var r = ref pes[d];
            if (q.Count < MinDirectionCount) { r.Failed = true; continue; }
            q.Sort();
            int p25 = (int)q[(int)(.25 * q.Count + .499)];
            int p75 = (int)q[(int)(.75 * q.Count + .499)];
            r.Low = (int)(p25 - OutlierBound * (p75 - p25) + .499);
            if (r.Low < 1) r.Low = 1;
            r.High = (int)(p75 + OutlierBound * (p75 - p25) + .499);
            int x = 0;
            r.Avg = 0;
            foreach (long v in q)
                if (v >= r.Low && v <= r.High) { r.Avg += v; ++x; }
            r.Avg /= x;
            r.Std = 0;
            foreach (long v in q)
                if (v >= r.Low && v <= r.High) r.Std += (v - r.Avg) * (v - r.Avg);
            r.Std = Math.Sqrt(r.Std / x);
            r.Low = (int)(p25 - MappingBound * (p75 - p25) + .499);
            r.High = (int)(p75 + MappingBound * (p75 - p25) + .499);
            if (r.Low > r.Avg - MaxStdDevs * r.Std) r.Low = (int)(r.Avg - MaxStdDevs * r.Std + .499);
            if (r.High < r.Avg + MaxStdDevs * r.Std) r.High = (int)(r.Avg + MaxStdDevs * r.Std + .499);
            if (r.Low < 1) r.Low = 1;
        }

        int max = 0;
        for (int d = 0; d < 4; ++d) max = max > isize[d].Count ? max : isize[d].Count;
        for (int d = 0; d < 4; ++d)
            if (!pes[d].Failed && isize[d].Count < max * MinDirectionRatio) pes[d].Failed = true;
        return pes;
    }

    /// <summary><c>mem_matesw</c>: searches the mate of the hit at <paramref name="anchorRb"/> by local alignment in the window the insert-size distribution allows and adds it to <paramref name="ma"/>.</summary>
    private void MateRescue(BwaMemOptions opt, sbyte[] mat, PeStat[] pes, long anchorRb, int anchorRid, byte[] mate, List<Reg> ma)
    {
        int lMs = mate.Length;
        Span<bool> skip = stackalloc bool[4];
        for (int r = 0; r < 4; ++r) skip[r] = pes[r].Failed;
        foreach (var hit in ma)
        {
            int r = InferDirection(anchorRb, hit.Rb, out long dist);
            if (dist >= pes[r].Low && dist <= pes[r].High) skip[r] = true;
        }

        if (skip[0] && skip[1] && skip[2] && skip[3]) return;
        int n = 0;
        byte[]? reverse = null;
        for (int r = 0; r < 4; ++r)
        {
            if (skip[r]) continue;
            bool isRev = r >> 1 != (r & 1);
            bool isLarger = r >> 1 == 0;
            byte[] seq = mate;
            if (isRev)
            {
                if (reverse == null)
                {
                    reverse = new byte[lMs];
                    for (int i = 0; i < lMs; ++i) reverse[lMs - 1 - i] = mate[i] < 4 ? (byte)(3 - mate[i]) : (byte)4;
                }

                seq = reverse;
            }

            long rb, re;
            if (!isRev)
            {
                rb = isLarger ? anchorRb + pes[r].Low : anchorRb - pes[r].High;
                re = (isLarger ? anchorRb + pes[r].High : anchorRb - pes[r].Low) + lMs;
            }
            else
            {
                rb = (isLarger ? anchorRb + pes[r].Low : anchorRb - pes[r].High) - lMs;
                re = isLarger ? anchorRb + pes[r].High : anchorRb - pes[r].Low;
            }

            if (rb < 0) rb = 0;
            if (re > _lPac << 1) re = _lPac << 1;
            int rid = -1;
            byte[] reference = Array.Empty<byte>();
            if (rb < re) reference = FetchSeq(ref rb, (rb + re) >> 1, ref re, out rid);
            if (anchorRid == rid && re - rb >= opt.MinSeedLength)
            {
                int xtra = BwaMemKswAlign.XSubo | BwaMemKswAlign.XStart | (lMs * opt.MatchScore < 250 ? BwaMemKswAlign.XByte : 0) | (opt.MinSeedLength * opt.MatchScore);
                var aln = BwaMemKswAlign.Align(seq, reference, 5, mat, opt.GapOpenDeletion, opt.GapExtendDeletion, opt.GapOpenInsertion, opt.GapExtendInsertion, xtra);
                if (aln.Score >= opt.MinSeedLength && aln.QueryBegin >= 0)
                {
                    var b = new Reg
                    {
                        Rid = anchorRid,
                        Qb = isRev ? lMs - (aln.QueryEnd + 1) : aln.QueryBegin,
                        Qe = isRev ? lMs - aln.QueryBegin : aln.QueryEnd + 1,
                        Rb = isRev ? (_lPac << 1) - (rb + aln.TargetEnd + 1) : rb + aln.TargetBegin,
                        Re = isRev ? (_lPac << 1) - (rb + aln.TargetBegin) : rb + aln.TargetEnd + 1,
                        Score = aln.Score,
                        Csub = aln.SecondScore,
                        Secondary = -1,
                        IsAlt = _isAlt[anchorRid],
                    };
                    b.Seedcov = (int)((b.Re - b.Rb < b.Qe - b.Qb ? b.Re - b.Rb : b.Qe - b.Qb) >> 1);
                    int at;
                    for (at = 0; at < ma.Count; ++at)
                        if (ma[at].Score < b.Score) break;
                    ma.Insert(at, b);
                }

                ++n;
            }

            if (n != 0)
            {
                var arr = ma.ToArray();
                int m = SortDedupPatch(opt, mat, null, arr.Length, arr);
                ma.Clear();
                for (int i = 0; i < m; ++i) ma.Add(arr[i]);
            }
        }
    }

    private static int RawMapq(int diff, int a) => (int)(6.02 * diff / a + .499);

    /// <summary><c>mem_pair</c>: the best proper pair of primary hits and the second-best pair score.</summary>
    private int Pair(BwaMemOptions opt, PeStat[] pes, List<Reg>[] a, int[] nPri, long id, out int sub, out int nSub, int[] z)
    {
        var v = new List<(ulong X, ulong Y)>();
        var u = new List<(ulong X, ulong Y)>();
        for (int r = 0; r < 2; ++r)
        {
            for (int i = 0; i < nPri[r]; ++i)
            {
                var e = a[r][i];
                ulong x = (ulong)(e.Rb < _lPac ? e.Rb : (_lPac << 1) - 1 - e.Rb);
                x = (ulong)(uint)e.Rid << 32 | (x - (ulong)_offsets[e.Rid]);
                ulong y = (ulong)e.Score << 32 | (ulong)i << 2 | (e.Rb >= _lPac ? 2UL : 0UL) | (uint)r;
                v.Add((x, y));
            }
        }

        static bool Less((ulong X, ulong Y) p, (ulong X, ulong Y) q) => p.X < q.X || (p.X == q.X && p.Y < q.Y);
        var va = v.ToArray();
        BwaKsort.IntroSort(va, va.Length, Less);
        Span<int> last = stackalloc int[4] { -1, -1, -1, -1 };
        int shiftedId = unchecked((int)id << 8);
        for (int i = 0; i < va.Length; ++i)
        {
            for (int r = 0; r < 2; ++r)
            {
                int dir = r << 1 | (int)(va[i].Y >> 1 & 1);
                if (pes[dir].Failed) continue;
                int which = r << 1 | (int)((va[i].Y & 1) ^ 1);
                if (last[which] < 0) continue;
                for (int k = last[which]; k >= 0; --k)
                {
                    if ((int)(va[k].Y & 3) != which) continue;
                    long dist = (long)va[i].X - (long)va[k].X;
                    if (dist > pes[dir].High) break;
                    if (dist < pes[dir].Low) continue;
                    double ns = (dist - pes[dir].Avg) / pes[dir].Std;
                    int q = (int)((va[i].Y >> 32) + (va[k].Y >> 32) + .721 * Math.Log(2.0 * StatisticsHelper.Erfc(Math.Abs(ns) * (Math.Sqrt(2.0) / 2.0))) * opt.MatchScore + .499);
                    if (q < 0) q = 0;
                    ulong py = (ulong)k << 32 | (uint)i;
                    u.Add(((ulong)q << 32 | (Hash64(py ^ unchecked((ulong)(long)shiftedId)) & 0xffffffffUL), py));
                }
            }

            last[(int)(va[i].Y & 3)] = i;
        }

        sub = 0;
        nSub = 0;
        if (u.Count == 0) return 0;
        int tmp = opt.MatchScore + opt.MismatchPenalty;
        tmp = tmp > opt.GapOpenDeletion + opt.GapExtendDeletion ? tmp : opt.GapOpenDeletion + opt.GapExtendDeletion;
        tmp = tmp > opt.GapOpenInsertion + opt.GapExtendInsertion ? tmp : opt.GapOpenInsertion + opt.GapExtendInsertion;
        var ua = u.ToArray();
        BwaKsort.IntroSort(ua, ua.Length, Less);
        int bi = (int)(ua[^1].Y >> 32), bk = (int)(uint)ua[^1].Y;
        z[(int)(va[bi].Y & 1)] = (int)((uint)va[bi].Y >> 2);
        z[(int)(va[bk].Y & 1)] = (int)((uint)va[bk].Y >> 2);
        int best = (int)(ua[^1].X >> 32);
        sub = ua.Length > 1 ? (int)(ua[^2].X >> 32) : 0;
        for (int i = ua.Length - 2; i >= 0; --i)
            if (sub - (int)(ua[i].X >> 32) <= tmp) ++nSub;
        return best;
    }

    /// <summary><c>mem_sam_pe</c>.</summary>
    private BwaMemPairRecords SamPair(BwaMemOptions opt, BwaMemSamOptions sam, sbyte[] mat, string? rg, PeStat[] pes, long id, Query s0, Query s1, List<Reg> a0, List<Reg> a1)
    {
        Query[] s = { s0, s1 };
        List<Reg>[] a = { a0, a1 };
        int extraFlag = 1;
        if (!sam.NoRescue)
        {
            var anchors = new[] { new List<(long Rb, int Rid)>(), new List<(long Rb, int Rid)>() };
            for (int i = 0; i < 2; ++i)
                foreach (var r in a[i])
                    if (r.Score >= a[i][0].Score - opt.UnpairedPenalty) anchors[i].Add((r.Rb, r.Rid));
            for (int i = 0; i < 2; ++i)
                for (int j = 0; j < anchors[i].Count && j < opt.MaxMateRescues; ++j)
                    MateRescue(opt, mat, pes, anchors[i][j].Rb, anchors[i][j].Rid, s[1 - i].Seq, a[1 - i]);
        }

        var nPri = new int[2];
        for (int i = 0; i < 2; ++i)
        {
            var arr = a[i].ToArray();
            nPri[i] = MarkPrimary(opt, arr.Length, arr, id << 1 | (uint)i);
            if (sam.PrimaryIsLeftmost) ReorderPrimary5(opt.MinOutputScore, arr);
            a[i] = new List<Reg>(arr);
        }

        var h = new Aln[2];
        var z = new int[2];
        if (!sam.NoPairing && nPri[0] != 0 && nPri[1] != 0)
        {
            int o = Pair(opt, pes, a, nPri, id, out int subo, out int nSub, z);
            bool multi = false;
            for (int i = 0; i < 2 && o > 0; ++i)
            {
                for (int j = 1; j < nPri[i]; ++j)
                    if (a[i][j].Secondary < 0 && a[i][j].Score >= opt.MinOutputScore) { multi = true; break; }
            }

            if (o > 0 && !multi)
            {
                var qSe = new int[2];
                int scoreUnpaired = a[0][0].Score + a[1][0].Score - opt.UnpairedPenalty;
                subo = subo > scoreUnpaired ? subo : scoreUnpaired;
                int qPe = RawMapq(o - subo, opt.MatchScore);
                if (nSub > 0) qPe -= (int)(4.343 * Math.Log(nSub + 1) + .499);
                if (qPe < 0) qPe = 0;
                if (qPe > 60) qPe = 60;
                qPe = (int)(qPe * (1.0 - .5 * (a[0][0].FracRep + a[1][0].FracRep)) + .499);
                if (o > scoreUnpaired)
                {
                    var c = new[] { a[0][z[0]], a[1][z[1]] };
                    for (int i = 0; i < 2; ++i)
                    {
                        if (c[i].Secondary >= 0)
                        {
                            c[i].Sub = a[i][c[i].Secondary].Score;
                            c[i].Secondary = -2;
                        }

                        qSe[i] = ApproximateMapq(ToRegion(c[i]), opt);
                    }

                    for (int i = 0; i < 2; ++i)
                        if (qSe[i] <= qPe) qSe[i] = Math.Min(qPe, qSe[i] + 40);
                    extraFlag |= 2;
                    for (int i = 0; i < 2; ++i)
                    {
                        int cap = RawMapq(c[i].Score - c[i].Csub, opt.MatchScore);
                        qSe[i] = qSe[i] < cap ? qSe[i] : cap;
                    }
                }
                else
                {
                    z[0] = z[1] = 0;
                    qSe[0] = ApproximateMapq(ToRegion(a[0][0]), opt);
                    qSe[1] = ApproximateMapq(ToRegion(a[1][0]), opt);
                }

                for (int i = 0; i < 2; ++i)
                {
                    int k = a[i][z[i]].SecondaryAll;
                    if (k >= 0 && k < nPri[i])       // switch secondary and primary if both are non-ALT
                    {
                        for (int j = 0; j < a[i].Count; ++j)
                            if (a[i][j].SecondaryAll == k || j == k) a[i][j].SecondaryAll = z[i];
                        a[i][z[i]].SecondaryAll = -1;
                    }
                }

                var records = new List<BwaMemSamRecord>[2];
                var xa = new string?[2][];
                for (int i = 0; i < 2; ++i)
                    if (!sam.AllAlignments) xa[i] = GenerateAlternativeHits(opt, mat, s[i].Seq, a[i]);
                var written = new[] { new List<Aln>(2), new List<Aln>(2) };
                for (int i = 0; i < 2; ++i)
                {
                    h[i] = Reg2Aln(opt, mat, s[i].Seq, a[i][z[i]]);
                    h[i].MapQ = qSe[i];
                    h[i].Flag |= 0x40 << i | extraFlag;
                    h[i].Xa = xa[i]?[z[i]];
                    written[i].Add(h[i]);
                    if (nPri[i] < a[i].Count)       // the read has ALT hits: the best one is written as a supplementary record
                    {
                        var p = a[i][nPri[i]];
                        if (p.Score < opt.MinOutputScore || p.Secondary >= 0 || !p.IsAlt) continue;
                        var g = Reg2Aln(opt, mat, s[i].Seq, p);
                        g.Flag |= FlagSupplementary | 0x40 << i | extraFlag;
                        g.Xa = xa[i]?[nPri[i]];
                        written[i].Add(g);
                    }
                }

                for (int i = 0; i < 2; ++i)
                {
                    records[i] = new List<BwaMemSamRecord>(written[i].Count);
                    for (int k = 0; k < written[i].Count; ++k) records[i].Add(ToRecord(sam, rg, s[i], written[i], k, h[1 - i]));
                }

                return new BwaMemPairRecords(records[0], records[1]);
            }
        }

        for (int i = 0; i < 2; ++i)
        {
            Reg? which = null;
            if (a[i].Count != 0)
            {
                if (a[i][0].Score >= opt.MinOutputScore) which = a[i][0];
                else if (nPri[i] < a[i].Count && a[i][nPri[i]].Score >= opt.MinOutputScore) which = a[i][nPri[i]];
            }

            h[i] = Reg2Aln(opt, mat, s[i].Seq, which);
        }

        if (!sam.NoPairing && h[0].Rid == h[1].Rid && h[0].Rid >= 0)
        {
            int d = InferDirection(a[0][0].Rb, a[1][0].Rb, out long dist);
            if (!pes[d].Failed && dist >= pes[d].Low && dist <= pes[d].High) extraFlag |= 2;
        }

        return new BwaMemPairRecords(
            Reg2Sam(opt, sam, mat, rg, s[0], a[0], 0x41 | extraFlag, h[1]),
            Reg2Sam(opt, sam, mat, rg, s[1], a[1], 0x81 | extraFlag, h[0]));
    }
}
