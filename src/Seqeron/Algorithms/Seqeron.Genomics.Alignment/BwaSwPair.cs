namespace Seqeron.Genomics.Alignment;

// bwa bwasw paired-end mode: port of lh3/bwa v0.7.17 bwtsw2_pair.c (read as text).
public sealed partial class BwaMemIndex
{
    /// <summary><c>bsw2_stat</c>: the mean and standard deviation of the insert size of the confident pairs of a batch.</summary>
    private static (bool Failed, double Avg, double Std) SwInsertStats(int n, SwHits[] buf, int maxIns)
    {
        const double outlierBound = 2.0;
        var isize = new ulong[Math.Max(n, 1)];
        int k = 0, maxLen = 0;
        for (int i = 0; i + 1 < n; i += 2)
        {
            if (buf[i].N != 1 || buf[i + 1].N != 1) continue;
            SwHit t0 = buf[i].A[0], t1 = buf[i + 1].A[0];
            if (t0.G2 > 0.8 * t0.G || t1.G2 > 0.8 * t1.G) continue;
            int l = unchecked((int)(t0.K > t1.K ? t0.K - t1.K + t1.Len : t1.K - t0.K + t0.Len));
            if (l >= maxIns) continue;
            maxLen = Math.Max(maxLen, t0.End - t0.Beg);
            maxLen = Math.Max(maxLen, t1.End - t1.Beg);
            isize[k++] = unchecked((ulong)l);
        }

        if (k < 8) return (true, 0, 0);
        Array.Sort(isize, 0, k);
        int p25 = (int)isize[(int)(.25 * k + .499)];
        int p75 = (int)isize[(int)(.75 * k + .499)];
        int tmp = (int)(p25 - outlierBound * (p75 - p25) + .499);
        int low = tmp > maxLen ? tmp : maxLen;
        if (low < 1) low = 1;
        int high = (int)(p75 + outlierBound * (p75 - p25) + .499);
        if (low > high) return (true, 0, 0);
        double avg = 0, std = 0;
        int x = 0;
        for (int i = 0; i < k; ++i)
            if (isize[i] >= (ulong)low && isize[i] <= (ulong)high)
            {
                avg += isize[i];
                ++x;
            }

        if (x == 0) return (true, 0, 0);
        avg /= x;
        for (int i = 0; i < k; ++i)
            if (isize[i] >= (ulong)low && isize[i] <= (ulong)high)
                std += (isize[i] - avg) * (isize[i] - avg);
        return (false, avg, Math.Sqrt(std / x));
    }

    /// <summary><c>bsw2_pair1</c>: the Smith-Waterman alignment of a mate next to the hit of the other read.</summary>
    private void SwPairOne(in SwOpt opt, double avg, double std, SwHit h, string mate, ref SwHit a, sbyte[] mat)
    {
        const double extStdDev = 4.0;
        int lMate = mate.Length;
        a.NSeeds = 1;
        a.Flag |= SwMateSw;
        long beg, end;
        if (!h.IsRev)
        {
            beg = (long)(h.K + avg - extStdDev * std - lMate + .499);
            if (unchecked((ulong)beg < (ulong)h.K)) beg = h.K;
            end = (long)(h.K + avg + extStdDev * std + .499);
            a.IsRev = true;
            a.Flag |= 16;
        }
        else
        {
            beg = (long)(h.K + h.End - h.Beg - avg - extStdDev * std + .499);
            end = (long)(h.K + h.End - h.Beg - avg + extStdDev * std + lMate + .499);
            if (unchecked((ulong)end > (ulong)(h.K + (h.End - h.Beg)))) end = h.K + (h.End - h.Beg);
            a.IsRev = false;
        }

        if (beg < 1) beg = 1;
        if (end > _lPac) end = _lPac;
        if (end - beg < lMate) return;
        var seq = new byte[lMate];
        var reference = new byte[end - beg];
        for (long k = beg; k < end; ++k) reference[k - beg] = PacBase(k);
        for (int i = 0; i < lMate; ++i)
        {
            int c = Nt4(mate[i]);
            if (!h.IsRev) seq[lMate - 1 - i] = (byte)(c > 3 ? 4 : 3 - c);
            else seq[i] = (byte)c;
        }

        int xtra = BwaMemKswAlign.XSubo | BwaMemKswAlign.XStart | (lMate * mat[0] < 250 ? BwaMemKswAlign.XByte : 0) | opt.T;
        var aln = BwaMemKswAlign.Align(seq, reference, 5, mat, opt.Q, opt.R, opt.Q, opt.R, xtra);
        a.G = aln.Score < opt.T ? 0 : aln.Score;
        a.G2 = aln.SecondScore < opt.T ? 0 : aln.SecondScore;
        if (a.G2 != 0) a.Flag |= SwTandem;
        a.K = beg + aln.TargetBegin;
        a.Len = aln.TargetEnd - aln.TargetBegin + 1;
        a.Beg = aln.QueryBegin;
        a.End = aln.QueryEnd + 1;
        if (a.IsRev) (a.Beg, a.End) = (lMate - a.End, lMate - a.Beg);
    }

    /// <summary><c>bsw2_pair</c>.</summary>
    private void SwPair(in SwOpt opt, List<SwRead> reads, int from, int n, SwHits[] hits)
    {
        var (failed, avg, std) = SwInsertStats(n, hits, opt.MaxIns);
        var mat = new sbyte[25];
        for (int i = 0, k = 0; i < 5; ++i)
        {
            for (int j = 0; j < 4; ++j) mat[k++] = (sbyte)(i == j ? opt.A : -opt.B);
            mat[k++] = 0;
        }

        for (int i = 0; i + 1 < n; i += 2)
        {
            var a = new SwHit[2];
            a[0].Flag = 1 << 6;
            a[1].Flag = 1 << 7;
            for (int j = 0; j < 2; ++j)
                for (int k = 0; k < hits[i + j].N; ++k)
                    hits[i + j].A[k].Flag |= 1 << (6 + j);
            if (failed) continue;
            SwHits h0 = hits[i], h1 = hits[i + 1];
            if (h0.N != 1 && h1.N != 1) continue;        // no end has exactly one hit
            if (h0.N > 1 || h1.N > 1) continue;
            if (!opt.SkipSw)
            {
                if (h0.N == 1) SwPairOne(opt, avg, std, h0.A[0], reads[from + i + 1].Sequence, ref a[1], mat);
                if (h1.N == 1) SwPairOne(opt, avg, std, h1.A[0], reads[from + i].Sequence, ref a[0], mat);
            }

            if (h0.N + h1.N == 1)                        // one end mapped, the other not
            {
                SwHits mapped = h0.N == 1 ? h0 : h1, unmapped = h0.N == 1 ? h1 : h0;
                int which = h0.N == 1 ? 1 : 0;
                if (a[which].G == 0) continue;
                a[which].Flag |= SwRescued;
                unmapped.N = 0;
                unmapped.Add(a[which]);
                mapped.A[0].Flag |= 2;
                unmapped.A[0].Flag |= 2;
                continue;
            }

            bool isFixed = false;
            for (int j = 0; j < 2; ++j)                  // wrong mappings and suboptimal scores
            {
                ref SwHit p = ref hits[i + j].A[0];
                if (p.G < a[j].G)
                {
                    a[j].G2 = a[j].G2 > p.G ? a[j].G2 : p.G;
                    p = a[j];
                    isFixed = true;
                }
                else if (p.K != a[j].K && p.G2 < a[j].G) p.G2 = a[j].G;
                else if (p.K == a[j].K && p.G2 < a[j].G2) p.G2 = a[j].G2;
            }

            ref SwHit first = ref h0.A[0];
            ref SwHit second = ref h1.A[0];
            if (first.K == a[0].K && second.K == a[1].K)             // properly paired
            {
                first.Flag |= 2 | (a[0].Flag & SwTandem);
                second.Flag |= 2 | (a[1].Flag & SwTandem);
            }
            else if (first.K == a[0].K || second.K == a[1].K)        // a tandem match
            {
                first.Flag |= 2;
                if (first.K != a[0].K) first.Flag |= SwTandem;
                second.Flag |= 2;
                if (second.K != a[1].K) second.Flag |= SwTandem;
            }
            else if (!isFixed && (a[0].G != 0 || a[1].G != 0))       // one end may move
            {
                if (a[0].G != 0 && a[1].G != 0)
                {
                    int g0 = first.G + a[1].G, g1 = second.G + a[0].G;
                    double diff = Math.Abs((double)(g0 - g1)) / (opt.A + opt.B) / ((first.Len + a[1].Len + second.Len + a[0].Len) / 2.0);
                    if (diff > 0.05) a[g0 > g1 ? 0 : 1].G = 0;
                }

                if (a[0].G == 0 || a[1].G == 0)
                {
                    int which = a[0].G != 0 ? 0 : 1;
                    ref SwHit kept = ref hits[i + 1 - which].A[0];
                    ref SwHit moved = ref hits[i + which].A[0];
                    int isize = unchecked((int)(kept.IsRev ? kept.K + kept.Len - a[which].K : a[which].K + a[which].Len - kept.K));
                    double dev = Math.Abs(isize - avg) / std;
                    double diff = (double)(moved.G - a[which].G) / (opt.A + opt.B) / (moved.End - moved.Beg) * 100.0;
                    if (diff < dev * 2.0)
                    {
                        a[which].G2 = a[which].G;
                        moved = a[which];
                        moved.Flag |= SwMoved | 2;
                        kept.Flag |= 2;
                    }
                }
            }
            else if (isFixed)
            {
                first.Flag |= 2;
                second.Flag |= 2;
            }
        }
    }
}
