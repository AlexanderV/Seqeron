#pragma warning disable S108, S1264, S3358, S3241, S4487, S1144, S1118 // literal port of C code: empty loop bodies, nested ternaries and C-shaped helpers are kept so that the code can be compared line by line with fermi-lite

using System.Runtime.InteropServices;

namespace Seqeron.Genomics.Annotation;

// EPIGEN-CHROM-001 (audit R3-A3.9) — fermi-lite, part 2: the FMD-index of the reads and their reverse complements (misc.c fml_fmi_gen, rld0.c / mrope.c semantics) and
// the construction of the initial unitig graph from it (unitig.c).
//
// The C code builds the BWT with a multi-string rope (BCR-style insertion in "reverse-complement lexicographic order"); the BWT it produces is the one of the rows sorted by
//   (1) the suffix r[i..n) + '$' in the order $ < A < C < G < T,
//   (2) equal suffixes: by the preceding bases read backwards in the order $ < T < G < C < A < N (mrope.c mr_insert_multi_aux with is_comp),
// which is what is built here directly (checked against the C library on random read sets).
public static partial class FermiLiteAssembler
{
    private struct IntV
    {
        public ulong A, B, C;   // x[0], x[1], x[2]
        public ulong Info;

        public readonly ulong Get(int i) => i switch { 0 => A, 1 => B, _ => C };

        public void Set(int i, ulong v)
        {
            switch (i)
            {
                case 0:
                    A = v;
                    break;
                case 1:
                    B = v;
                    break;
                default:
                    C = v;
                    break;
            }
        }
    }

    private sealed class FmIndex
    {
        private const int Block = 32;
        public readonly byte[] L;
        public readonly long[] Cnt = new long[7];
        public readonly long[] Mcnt = new long[7];
        private readonly int[] occ;

        public FmIndex(byte[] bwt)
        {
            L = bwt;
            long[] count = new long[6];
            foreach (byte c in bwt)
                ++count[c];
            Mcnt[0] = bwt.Length;
            for (int i = 0; i < 6; ++i)
                Mcnt[i + 1] = count[i];
            Cnt[0] = 0;
            for (int i = 1; i <= 6; ++i)
                Cnt[i] = Cnt[i - 1] + count[i - 1];
            int blocks = (bwt.Length / Block) + 1;
            occ = new int[blocks * 6];
            var run = new int[6];
            for (int i = 0; i < bwt.Length; ++i)
            {
                if (i % Block == 0)
                    Array.Copy(run, 0, occ, i / Block * 6, 6);
                ++run[bwt[i]];
            }

            if (bwt.Length % Block == 0)
                Array.Copy(run, 0, occ, bwt.Length / Block * 6, 6);
        }

        /// <summary>rld_rank1a: the number of each symbol in L[0..k) into <paramref name="ok"/>; returns the symbol L[k - 1] (-1 for k = 0).</summary>
        public int Rank1a(long k, Span<long> ok)
        {
            if (k == 0)
            {
                ok.Clear();
                return -1;
            }

            int block = (int)(k / Block);
            for (int a = 0; a < 6; ++a)
                ok[a] = occ[(block * 6) + a];
            for (long i = (long)block * Block; i < k; ++i)
                ++ok[L[i]];
            return L[k - 1];
        }

        public void Extend(in IntV ik, IntV[] ok, bool isBack)
        {
            Span<long> tk = stackalloc long[6], tl = stackalloc long[6];
            int nb = isBack ? 0 : 1;
            var lo = ik.Get(nb);
            Rank1a((long)lo, tk);
            Rank1a((long)(lo + ik.C), tl);
            ulong keep = ik.Get(isBack ? 1 : 0);
            Span<ulong> len = stackalloc ulong[6];
            for (int i = 0; i < 6; ++i)
            {
                ok[i] = default;
                ok[i].Set(nb, (ulong)(Cnt[i] + tk[i]));
                len[i] = (ulong)(tl[i] - tk[i]);
                ok[i].C = len[i];
            }

            int ib = isBack ? 1 : 0;
            ok[0].Set(ib, keep);
            ok[4].Set(ib, ok[0].Get(ib) + len[0]);
            ok[3].Set(ib, ok[4].Get(ib) + len[4]);
            ok[2].Set(ib, ok[3].Get(ib) + len[3]);
            ok[1].Set(ib, ok[2].Get(ib) + len[2]);
            ok[5].Set(ib, ok[1].Get(ib) + len[1]);
        }

        /// <summary>rld_extend0: only the symbol 0 (sentinel) interval of the extension.</summary>
        public IntV Extend0(in IntV ik, bool isBack)
        {
            Span<long> tk = stackalloc long[6], tl = stackalloc long[6];
            int nb = isBack ? 0 : 1;
            var lo = ik.Get(nb);
            Rank1a((long)lo, tk);
            Rank1a((long)(lo + ik.C), tl);
            var ok0 = default(IntV);
            ok0.Set(nb, (ulong)tk[0]);
            ok0.Set(isBack ? 1 : 0, ik.Get(isBack ? 1 : 0));
            ok0.C = (ulong)(tl[0] - tk[0]);
            return ok0;
        }

        public IntV SetIntv(int c)
        {
            var ik = default(IntV);
            ik.A = (ulong)Cnt[c];
            ik.C = (ulong)(Cnt[c + 1] - Cnt[c]);
            ik.B = (ulong)Cnt[Comp(c)];
            return ik;
        }
    }

    private static int Comp(int a) => a is >= 1 and <= 4 ? 5 - a : a;

    // fml_fmi_gen: the BWT of the reads (strings with N dropped; an even-length reverse-palindrome loses its last base) and their reverse complements.
    private static FmIndex BuildIndex(IReadOnlyList<Read> reads)
    {
        var texts = new List<byte[]>();
        foreach (var s in reads)
        {
            if (s.Length == 0 || s.Seq == null)
                continue;
            var a = new byte[s.Length];
            bool hasN = false;
            for (int i = 0; i < s.Length; ++i)
            {
                a[i] = Nt6[s.Seq[i]];
                if (a[i] == 5)
                    hasN = true;
            }

            if (hasN)
                continue;
            int l = a.Length;
            bool same = (l & 1) == 0;
            for (int i = 0; same && i < l >> 1; ++i)
                same = a[i] + a[l - 1 - i] == 5;
            if (same)
                l--;
            var fwd = new byte[l];
            Array.Copy(a, fwd, l);
            var rev = new byte[l];
            for (int i = 0; i < l; ++i)
                rev[i] = (byte)(5 - fwd[l - 1 - i]);
            texts.Add(fwd);
            texts.Add(rev);
        }

        if (texts.Count == 0)
            return new FmIndex([]);
        int total = 0;
        foreach (var t in texts)
            total += t.Length + 1;
        var text = new byte[total];
        var start = new int[texts.Count];
        var owner = new int[total];
        int pos = 0;
        for (int j = 0; j < texts.Count; ++j)
        {
            start[j] = pos;
            Array.Copy(texts[j], 0, text, pos, texts[j].Length);
            for (int i = 0; i <= texts[j].Length; ++i)
                owner[pos + i] = j;
            pos += texts[j].Length + 1;
        }

        var rows = new int[total];
        for (int i = 0; i < total; ++i)
            rows[i] = i;
        // rank of the preceding symbol in the tie order $ < T < G < C < A < N
        byte[] rank = [0, 4, 3, 2, 1, 5];
        var ends = new int[texts.Count];
        for (int j = 0; j < texts.Count; ++j)
            ends[j] = start[j] + texts[j].Length;
        int Compare(int p, int q)
        {
            if (p == q)
                return 0;
            int c = text.AsSpan(p, ends[owner[p]] + 1 - p).SequenceCompareTo(text.AsSpan(q, ends[owner[q]] + 1 - q));
            if (c != 0)
                return c;
            int sp = start[owner[p]], sq = start[owner[q]];
            int i = p - 1, j = q - 1;
            while (true)
            {
                int ca = i >= sp ? text[i] : 0, cb = j >= sq ? text[j] : 0;
                if (rank[ca] != rank[cb])
                    return rank[ca] < rank[cb] ? -1 : 1;
                if (i < sp)
                    return 0;
                --i;
                --j;
            }
        }

        Array.Sort(rows, Compare);
        var bwt = new byte[total];
        for (int r = 0; r < total; ++r)
        {
            int p = rows[r];
            bwt[r] = p > start[owner[p]] ? text[p - 1] : (byte)0;
        }

        return new FmIndex(bwt);
    }

    #region unitig.c

    private static readonly ulong[] UtgPrimes = [123457, 234571, 345679, 456791, 567899];

    private static void SetBit(ulong[] bits, ulong x) => bits[x >> 6] |= 1UL << (int)(x & 0x3f);

    private static bool GetBit(ulong[] bits, ulong x) => ((bits[x >> 6] >> (int)(x & 0x3f)) & 1) != 0;

    private static void SetBits(ulong[] bits, in IntV p)
    {
        for (ulong k = 0; k < p.C; ++k)
        {
            SetBit(bits, p.A + k);
            SetBit(bits, p.B + k);
        }
    }

    // fm6_retrieve: the read ending at BWT row x (its symbols, 3'-end first), its bi-interval in k2 and the containment flags.
    private static ulong Retrieve(FmIndex e, ulong x, List<byte> s, out IntV k2, out int contained)
    {
        ulong k = x;
        var ok = new long[6];
        var ok2 = new IntV[6];
        k2 = default;
        s.Clear();
        contained = 0;
        while (true)
        {
            int c = e.Rank1a((long)k + 1, ok);
            k = (ulong)(e.Cnt[c] + ok[c] - 1);
            if (c == 0)
                break;
            if (s.Count > 0)
            {
                if (k2.C == 1)
                {
                    k2.A = k;
                }
                else
                {
                    e.Extend(k2, ok2, true);
                    k2 = ok2[c];
                }
            }
            else
            {
                k2 = e.SetIntv(c);
            }

            s.Add((byte)c);
        }

        if (k2.C != 1)
        {
            e.Extend(k2, ok2, true);
            if (ok2[0].C != k2.C)
                contained |= 1;
            k2 = ok2[0];
        }
        else
        {
            k2.A = k;
        }

        e.Extend(k2, ok2, false);
        if (ok2[0].C != k2.C)
            contained |= 2;
        k2 = ok2[0];
        return k;
    }

    private static IntV OverlapIntv(FmIndex e, int len, List<byte> seq, int off, int min, int j, bool at5, List<IntV> p, bool incSentinel)
    {
        var ok = new IntV[6];
        p.Clear();
        int dir = at5 ? 1 : -1;
        int end = at5 ? len : -1;
        int c = seq[off + j];
        var ik = e.SetIntv(c);
        int depth = 1;
        for (j += dir; j != end; j += dir, ++depth)
        {
            c = at5 ? Comp(seq[off + j]) : seq[off + j];
            e.Extend(ik, ok, !at5);
            if (ok[c].C == 0)
                break;
            if (depth >= min && ok[0].C != 0)
            {
                if (incSentinel)
                {
                    ok[0].Info = unchecked((ulong)(long)(j - dir));
                    p.Add(ok[0]);
                }
                else
                {
                    ik.Info = unchecked((ulong)(long)(j - dir));
                    p.Add(ik);
                }
            }

            ik = ok[c];
        }

        p.Reverse();
        return ik;
    }

    private sealed class UnitigAux(FmIndex e, int minMatch, int minMergeLen, ulong[] used, ulong[] bend)
    {
        public readonly FmIndex E = e;
        public readonly int MinMatch = minMatch, MinMergeLen = minMergeLen;
        public readonly ulong[] Used = used, Bend = bend;
        public readonly List<IntV>[] A = [[], []];
        public readonly List<IntV> Nei = [];
        public int[] Cat = new int[16];
        public readonly List<byte> Str = [];
    }

    private static bool InfoLt(IntV a, IntV b) => a.Info < b.Info;

    // fm6_get_nei: extends s to the right through the reads that overlap its end by at least min_match; returns the start of the overlap in s (or -1) and
    // fills a.Nei with the neighbours. prev / curr are a.A[0] / a.A[1] (or the swapped pair).
    private static int GetNei(UnitigAux a, int beg, List<byte> s, List<IntV> prev, List<IntV> curr, bool useUsed)
    {
        var e = a.E;
        int oriL = s.Count, rbeg, isForked = 0;
        var ok = new IntV[6];
        var nei = a.Nei;
        curr.Clear();
        nei.Clear();
        if (prev.Count == 0)
        {
            OverlapIntv(e, s.Count - beg, s, beg, a.MinMatch, s.Count - beg - 1, false, prev, false);
            if (prev.Count == 0)
                return -1;
            for (int j = 0; j < prev.Count; ++j)
            {
                var t = prev[j];
                t.Info += (ulong)beg;
                prev[j] = t;
            }
        }

        if (a.Cat.Length < prev.Count)
            Array.Resize(ref a.Cat, Math.Max(prev.Count, a.Cat.Length * 2));
        var cat = a.Cat;
        for (int j = 0; j < prev.Count; ++j)
            cat[j] = 0;
        while (prev.Count > 0)
        {
            curr.Clear();
            for (int j = 0; j < prev.Count; ++j)
            {
                var p = prev[j];
                if (cat[j] < 0)
                    continue;
                e.Extend(p, ok, false);
                if (ok[0].C != 0 && oriL != s.Count)
                {
                    var ok0 = e.Extend0(ok[0], true);
                    if (ok0.C != 0)
                    {
                        if (ok[0].C == p.C && p.C == ok0.C)
                        {
                            int cat0 = cat[j];
                            ok0.Info = unchecked((ulong)(oriL - (long)(p.Info & 0xffffffffUL)));
                            for (int i = j; i < prev.Count && cat[i] == cat0; ++i)
                                cat[i] = -1;
                            nei.Add(ok0);
                            continue;
                        }

                        if (useUsed)
                            SetBits(a.Used, ok0);
                    }
                }

                if (cat[j] < 0)
                    continue;
                for (int c = 1; c < 5; ++c)
                {
                    if (ok[c].C != 0)
                    {
                        var ok0 = e.Extend0(ok[c], true);
                        if (ok0.C != 0)
                        {
                            var t = ok[c];
                            t.Info = (p.Info & 0xfffffff0ffffffffUL) | ((ulong)c << 32);
                            curr.Add(t);
                        }
                    }
                }
            }

            if (curr.Count > 0)
            {
                if (a.Cat.Length < curr.Count)
                {
                    Array.Resize(ref a.Cat, Math.Max(curr.Count, a.Cat.Length * 2));
                    cat = a.Cat;
                }

                int c = (int)((curr[0].Info >> 32) & 0xf);
                s.Add((byte)Comp(c));
                BwaKsort.IntroSort(CollectionsMarshal.AsSpan(curr), curr.Count, InfoLt);
                ulong last = curr[0].Info >> 32;
                cat[0] = 0;
                var first = curr[0];
                first.Info &= 0xffffffffUL;
                curr[0] = first;
                uint cat0 = 0;
                for (int j = 1; j < curr.Count; ++j)
                {
                    var t = curr[j];
                    if (t.Info >> 32 != last)
                    {
                        last = t.Info >> 32;
                        cat0 = (uint)j;
                    }

                    cat[j] = (int)cat0;
                    t.Info = (t.Info & 0xffffffffUL) | ((ulong)cat0 << 36);
                    curr[j] = t;
                }

                if (cat0 != 0)
                    isForked = 1;
            }

            (prev, curr) = (curr, prev);
        }

        if (nei.Count == 0)
            return -1;
        rbeg = unchecked((int)(uint)(oriL - (uint)nei[0].Info));
        if (nei.Count == 1 && isForked != 0)
        {
            var ok0 = e.SetIntv(0);
            for (int i = rbeg; i < oriL; ++i)
            {
                e.Extend(ok0, ok, false);
                ok0 = ok[Comp(s[i])];
            }

            int sl = s.Count, ii;
            for (ii = oriL; ii < sl; ++ii)
            {
                int c0 = -1, jj = 0;
                e.Extend(ok0, ok, false);
                for (int c = 1; c < 5; ++c)
                {
                    if (ok[c].C != 0 && ok[c].A <= nei[0].A && ok[c].A + ok[c].C >= nei[0].A + nei[0].C)
                    {
                        ++jj;
                        c0 = c;
                    }
                }

                if (jj == 0 && ok[0].C != 0)
                    break;
                if (jj != 1)
                    throw new InvalidOperationException("fermi-lite: inconsistent bifurcation (assertion j == 1).");
                s[ii] = (byte)Comp(c0);
                ok0 = ok[c0];
            }

            s.RemoveRange(ii, s.Count - ii);
        }

        if (nei.Count > 1)
            s.RemoveRange(oriL, s.Count - oriL);
        return rbeg;
    }

    private static int TryRight(UnitigAux a, int beg, List<byte> s) => GetNei(a, beg, s, a.A[0], a.A[1], true);

    private static int CheckLeftSimple(UnitigAux a, int beg, int rbeg, List<byte> s)
    {
        var ok = new IntV[6];
        var prev = a.A[0];
        var curr = a.A[1];
        OverlapIntv(a.E, s.Count, s, 0, a.MinMatch, rbeg, true, prev, true);
        for (int i = rbeg - 1; i >= beg; --i)
        {
            curr.Clear();
            for (int j = 0; j < prev.Count; ++j)
            {
                var p = prev[j];
                a.E.Extend(p, ok, true);
                if (ok[0].C != 0)
                    SetBits(a.Used, ok[0]);
                if (ok[0].C + ok[s[i]].C != p.C)
                    return -1;
                curr.Add(ok[s[i]]);
            }

            (prev, curr) = (curr, prev);
        }

        return 0;
    }

    private static int CheckLeft(UnitigAux a, int beg, int rbeg, List<byte> s)
    {
        int ret = CheckLeftSimple(a, beg, rbeg, s);
        if (ret == 0)
            return 0;
        var tmp = a.Nei[0];
        a.A[0].Clear();
        a.A[1].Clear();
        a.Nei.Clear();
        a.Str.Clear();
        for (int i = s.Count - 1; i >= rbeg; --i)
            a.Str.Add((byte)Comp(s[i]));
        TryRight(a, 0, a.Str);
        if (a.Nei.Count < 1)
            throw new InvalidOperationException("fermi-lite: inconsistent neighbour search (assertion nei.n >= 1).");
        ret = a.Nei.Count > 1 ? -1 : 0;
        a.Nei.Clear();
        a.Nei.Add(tmp);
        return ret;
    }

    private static int UnitigUnidir(UnitigAux a, List<byte> s, List<byte> cov, int beg0, ulong k0, ref ulong end, out bool isLoop)
    {
        int beg = beg0, oriL = s.Count, nReads = 0, rbeg;
        isLoop = false;
        while ((rbeg = TryRight(a, beg, s)) >= 0)
        {
            if (a.Nei.Count > 1)
            {
                SetBit(a.Bend, end);
                break;
            }

            ulong k = a.Nei[0].A;
            if (k == end)
                break;
            if (GetBit(a.Bend, k) || CheckLeft(a, beg, rbeg, s) < 0)
            {
                SetBit(a.Bend, k);
                break;
            }

            if (k == k0)
            {
                isLoop = true;
                break;
            }

            if (a.Nei[0].B == end)
            {
                a.Nei.Clear();
                break;
            }

            if (unchecked((int)a.Nei[0].Info) < a.MinMergeLen)
                break;
            end = a.Nei[0].B;
            SetBits(a.Used, a.Nei[0]);
            ++nReads;
            while (cov.Count < s.Count)
                cov.Add(0);
            if (cov.Count > s.Count)
                cov.RemoveRange(s.Count, cov.Count - s.Count);
            for (int i = rbeg; i < oriL; ++i)
            {
                if (cov[i] != (byte)'~')
                    ++cov[i];
            }

            for (int i = oriL; i < s.Count; ++i)
                cov[i] = (byte)'"';
            beg = rbeg;
            oriL = s.Count;
            a.A[0].Clear();
            a.A[1].Clear();
        }

        s.RemoveRange(oriL, s.Count - oriL);
        if (cov.Count > oriL)
            cov.RemoveRange(oriL, cov.Count - oriL);
        else
            while (cov.Count < oriL)
                cov.Add(0);
        return nReads;
    }

    private static void CopyNei(List<Ku128> dst, List<IntV> src)
    {
        foreach (var t in src)
            dst.Add(new Ku128 { X = t.A, Y = t.Info });
    }

    private static int Unitig1(UnitigAux a, long seed, List<byte> s, List<byte> cov, ulong[] end, List<Ku128>[] nei, out int nReads)
    {
        nReads = 0;
        nei[0].Clear();
        nei[1].Clear();
        if (GetBit(a.Used, (ulong)seed))
            return -2;
        ulong k = Retrieve(a.E, (ulong)seed, s, out var intv0, out int contained);
        s.Reverse();
        int seedLen = s.Count;
        if (intv0.C > 1 && k != intv0.A)
            return -3;
        SetBits(a.Used, intv0);
        if (contained != 0)
            return -3;
        if (s.Count <= a.MinMatch)
            return -1;
        // fm6_is_contained
        {
            var ok = new IntV[6];
            var ik = OverlapIntv(a.E, s.Count, s, 0, a.MinMatch, s.Count - 1, false, a.A[0], false);
            a.E.Extend(ik, ok, true);
            ik = ok[0];
            a.E.Extend(ik, ok, false);
            intv0 = ok[0];
        }

        nReads = 1;
        cov.Clear();
        for (int i = 0; i < s.Count; ++i)
            cov.Add((byte)'"');
        end[0] = intv0.B;
        end[1] = intv0.A;
        if (a.A[0].Count > 0)
        {
            nReads += UnitigUnidir(a, s, cov, 0, intv0.A, ref end[0], out bool isLoop);
            CopyNei(nei[0], a.Nei);
            if (isLoop)
            {
                nei[1].Add(new Ku128 { X = end[0], Y = a.Nei[0].Info });
                return 0;
            }
        }

        a.A[0].Clear();
        a.A[1].Clear();
        a.Nei.Clear();
        RevComp6(s);
        cov.Reverse();
        nReads += UnitigUnidir(a, s, cov, s.Count - seedLen, intv0.B, ref end[1], out _);
        CopyNei(nei[1], a.Nei);
        return 0;
    }

    private static void RevComp6(List<byte> s)
    {
        s.Reverse();
        for (int i = 0; i < s.Count; ++i)
            s[i] = (byte)Comp(s[i]);
    }

    // fml_fmi2mag_core with one thread: walks the reads in the order of the BWT rows scrambled by a prime and builds a unitig from each unused one.
    private static Mag BuildGraph(FmIndex e, int minMatch, int minMergeLen)
    {
        ulong n = (ulong)e.Mcnt[1];
        var used = new ulong[((n + 63) / 64) + 1];
        var bend = new ulong[used.Length];
        var visited = new ulong[used.Length];
        var a = new UnitigAux(e, minMatch, minMergeLen, used, bend);
        var g = new Mag();
        if (n < 2)
            return g;
        ulong prime = 0;
        foreach (ulong pr in UtgPrimes)
        {
            if (n % pr != 0)
            {
                prime = pr;
                break;
            }
        }

        var s = new List<byte>();
        var cov = new List<byte>();
        var k = new ulong[2];
        var nei = new List<Ku128>[] { [], [] };
        for (ulong i0 = 0; i0 < n; ++i0)
        {
            long i = (long)((prime * i0) % n);
            if (Unitig1(a, i, s, cov, k, nei, out int nsr) < 0)
                continue;
            bool seen = ((visited[k[0] >> 6] & (1UL << (int)(k[0] & 0x3f))) != 0);
            visited[k[0] >> 6] |= 1UL << (int)(k[0] & 0x3f);
            if (seen)
                continue;
            seen = (visited[k[1] >> 6] & (1UL << (int)(k[1] & 0x3f))) != 0;
            visited[k[1] >> 6] |= 1UL << (int)(k[1] & 0x3f);
            if (seen)
                continue;
            var v = new MagV
            {
                Len = s.Count,
                Nsr = nsr,
                K = [k[0], k[1]],
                Seq = [.. s],
                Cov = [.. cov],
            };
            v.Nei[0].AddRange(nei[0]);
            v.Nei[1].AddRange(nei[1]);
            g.V.Add(v);
        }

        g.BuildHash();
        g.Amend();
        return g;
    }

    #endregion
}
