#pragma warning disable S108, S1264, S3358, S3241, S4487, S1144, S1118 // literal port of C code: empty loop bodies, nested ternaries and C-shaped helpers are kept so that the code can be compared line by line with fermi-lite

using System.Runtime.CompilerServices;

namespace Seqeron.Genomics.Annotation;

// EPIGEN-CHROM-001 (audit R3-A3.9) — port of fermi-lite (Heng Li, MIT, in the MACS3 3.1.0 sdist as MACS3/fermi-lite), the local assembler `macs3 callvar --fermi`
// calls through RACollection.fermi_assemble. This part: the k-mer hash table (htab.c), the error corrector / unique-read filter (bfc.c) and the ksort.h routines whose
// unstable orders the graph stages depend on.
public static partial class FermiLiteAssembler
{
    #region ksort.h (introsort / combsort / heap), ported literally so that the order of equal keys is the one of the C code

    internal static void IntroSort<T>(IList<T> a, int n, Func<T, T, bool> lt)
    {
        if (n < 1)
            return;
        if (n == 2)
        {
            if (lt(a[1], a[0]))
                (a[0], a[1]) = (a[1], a[0]);
            return;
        }

        int d;
        for (d = 2; (1L << d) < n; ++d)
        {
        }

        var stack = new (int Left, int Right, int Depth)[(8 * d) + 2];
        int top = 0, s = 0, t = n - 1;
        d <<= 1;
        while (true)
        {
            if (s < t)
            {
                if (--d == 0)
                {
                    CombSort(a, s, t - s + 1, lt);
                    t = s;
                    continue;
                }

                int i = s, j = t, k = i + ((j - i) >> 1) + 1;
                if (lt(a[k], a[i]))
                {
                    if (lt(a[k], a[j]))
                        k = j;
                }
                else
                {
                    k = lt(a[j], a[i]) ? i : j;
                }

                T rp = a[k];
                if (k != t)
                    (a[k], a[t]) = (a[t], a[k]);
                for (; ; )
                {
                    do
                    {
                        ++i;
                    }
                    while (lt(a[i], rp));
                    do
                    {
                        --j;
                    }
                    while (i <= j && lt(rp, a[j]));
                    if (j <= i)
                        break;
                    (a[i], a[j]) = (a[j], a[i]);
                }

                (a[i], a[t]) = (a[t], a[i]);
                if (i - s > t - i)
                {
                    if (i - s > 16)
                        stack[top++] = (s, i - 1, d);
                    s = t - i > 16 ? i + 1 : t;
                }
                else
                {
                    if (t - i > 16)
                        stack[top++] = (i + 1, t, d);
                    t = i - s > 16 ? i - 1 : s;
                }
            }
            else if (top == 0)
            {
                InsertSort(a, 0, n, lt);
                return;
            }
            else
            {
                (s, t, d) = stack[--top];
            }
        }
    }

    private static void InsertSort<T>(IList<T> a, int s, int t, Func<T, T, bool> lt)
    {
        for (int i = s + 1; i < t; ++i)
        {
            for (int j = i; j > s && lt(a[j], a[j - 1]); --j)
                (a[j], a[j - 1]) = (a[j - 1], a[j]);
        }
    }

    private static void CombSort<T>(IList<T> a, int offset, int n, Func<T, T, bool> lt)
    {
        const double shrinkFactor = 1.2473309501039786540366528676643;
        bool doSwap;
        long gap = n;
        do
        {
            if (gap > 2)
            {
                gap = (long)(gap / shrinkFactor);
                if (gap is 9 or 10)
                    gap = 11;
            }

            doSwap = false;
            for (long i = 0; i < n - gap; ++i)
            {
                long j = i + gap;
                if (lt(a[offset + (int)j], a[offset + (int)i]))
                {
                    (a[offset + (int)i], a[offset + (int)j]) = (a[offset + (int)j], a[offset + (int)i]);
                    doSwap = true;
                }
            }
        }
        while (doSwap || gap > 2);
        if (gap != 1)
            InsertSort(a, offset, offset + n, lt);
    }

    private static void HeapDown<T>(List<T> l, int i, int n, Func<T, T, bool> lt)
    {
        int k = i;
        T tmp = l[i];
        while ((k = (k << 1) + 1) < n)
        {
            if (k != n - 1 && lt(l[k], l[k + 1]))
                ++k;
            if (lt(l[k], tmp))
                break;
            l[i] = l[k];
            i = k;
        }

        l[i] = tmp;
    }

    private static void HeapUp<T>(List<T> l, int n, Func<T, T, bool> lt)
    {
        int k = n - 1;
        T tmp = l[k];
        while (k != 0)
        {
            int i = (k - 1) >> 1;
            if (lt(tmp, l[i]))
                break;
            l[k] = l[i];
            k = i;
        }

        l[k] = tmp;
    }

    #endregion

    #region kmer.h

    internal struct Kmer
    {
        public ulong X0, X1, X2, X3;
    }

    private static void KmerAppend(int k, ref Kmer x, int c)
    {
        ulong mask = (1UL << k) - 1;
        x.X0 = ((x.X0 << 1) | (uint)(c & 1)) & mask;
        x.X1 = ((x.X1 << 1) | (uint)(c >> 1)) & mask;
        x.X2 = (x.X2 >> 1) | ((1UL ^ (ulong)(c & 1)) << (k - 1));
        x.X3 = (x.X3 >> 1) | ((1UL ^ (ulong)(c >> 1)) << (k - 1));
    }

    private static void KmerChange(int k, ref Kmer x, int d, int c)
    {
        ulong t = ~(1UL << d);
        x.X0 = ((ulong)(c & 1) << d) | (x.X0 & t);
        x.X1 = ((ulong)(c >> 1) << d) | (x.X1 & t);
        t = ~(1UL << (k - 1 - d));
        x.X2 = ((ulong)(1 ^ (c & 1)) << (k - 1 - d)) | (x.X2 & t);
        x.X3 = ((ulong)(1 ^ (c >> 1)) << (k - 1 - d)) | (x.X3 & t);
    }

    private static ulong Hash64(ulong key, ulong mask)
    {
        key = (~key + (key << 21)) & mask;
        key ^= key >> 24;
        key = (key + (key << 3) + (key << 8)) & mask;
        key ^= key >> 14;
        key = (key + (key << 2) + (key << 4)) & mask;
        key ^= key >> 28;
        key = (key + (key << 31)) & mask;
        return key;
    }

    // bfc_kmer_hash: returns the two hash words (h0 already replaced by (h0 + h1) & mask, as the C code does).
    private static (ulong H0, ulong H1) KmerHash(int k, in Kmer x)
    {
        int t = k >> 1;
        ulong[] v = [x.X0, x.X1, x.X2, x.X3];
        int u = ((v[1] >> t) & 1) > ((v[3] >> t) & 1) ? 1 : 0;
        ulong mask = (1UL << k) - 1;
        ulong h0 = Hash64((v[u << 1] + v[(u << 1) | 1]) & mask, mask);
        ulong h1 = Hash64(h0 ^ v[(u << 1) | 1], mask);
        return ((h0 + h1) & mask, h1);
    }

    #endregion

    #region htab.c

    private const int ChKeyBits = 50;
    private const int ChMaxPre = 20;

    private sealed class CountHash
    {
        private readonly int k;
        private readonly int lPre;
        private readonly Dictionary<ulong, uint>?[] h;

        public CountHash(int k, int lPre)
        {
            if (k * 2 - lPre > ChKeyBits)
                lPre = (k * 2) - ChKeyBits;
            if (lPre > ChMaxPre)
                lPre = ChMaxPre;
            if (lPre < 0)
                lPre = 0;
            this.k = k;
            this.lPre = lPre;
            h = new Dictionary<ulong, uint>?[1 << lPre];
        }

        private (int Index, ulong Key) Sub(ulong x0, ulong x1)
        {
            if (k <= 32)
            {
                int t = (k * 2) - lPre;
                ulong z = (x0 << k) | x1;
                return ((int)(z >> t), z & ((1UL << t) - 1));
            }
            else
            {
                int t = k - lPre;
                int shift = t + k < ChKeyBits ? k : ChKeyBits - t;
                ulong key = (((x0 & ((1UL << t) - 1)) << shift) ^ x1) << 14 | 1;
                return ((int)(x0 >> t), key >> 14);
            }
        }

        public void Insert(in Kmer x, bool isHigh)
        {
            var (h0, h1) = KmerHash(k, x);
            var (index, key) = Sub(h0, h1);
            var table = h[index] ??= [];
            ref uint v = ref System.Runtime.InteropServices.CollectionsMarshal.GetValueRefOrAddDefault(table, key, out bool exists);
            if (!exists)
            {
                v = 1u | (isHigh ? 1u << 8 : 0);
            }
            else
            {
                if ((v & 0xff) != 0xff)
                    ++v;
                if (isHigh && ((v >> 8) & 0x3f) != 0x3f)
                    v += 1u << 8;
            }
        }

        /// <summary>bfc_ch_kmer_occ: the 14-bit counter (count in the low 8 bits, high-quality count above) or -1.</summary>
        public int Occ(in Kmer x)
        {
            var (h0, h1) = KmerHash(k, x);
            var (index, key) = Sub(h0, h1);
            var table = h[index];
            return table != null && table.TryGetValue(key, out uint v) ? (int)(v & 0x3fff) : -1;
        }

        public int Histogram(long[] cnt)
        {
            Array.Clear(cnt);
            foreach (var table in h)
            {
                if (table == null)
                    continue;
                foreach (uint v in table.Values)
                    ++cnt[v & 0xff];
            }

            int maxI = -1;
            long max = 0;
            for (int i = 3; i < 256; ++i)
            {
                if (cnt[i] > max)
                {
                    max = cnt[i];
                    maxI = i;
                }
            }

            return maxI;
        }
    }

    #endregion

    #region bfc.c

    private sealed class BfcOptions
    {
        public int Q = 20, K = -1, LPre = -1, MinCov = 4;
        public int MaxEndExt = 5, WinMultiEc = 10;
        public float MinTrimFrac = .8f;
        public int WEc = 1, WEcHigh = 7, WAbsent = 3, WAbsentHigh = 1, MaxPathDiff = 15, MaxHeap = 100;
    }

    internal sealed class Read
    {
        public byte[]? Seq;
        public byte[]? Qual;
        public int Length;
    }

    private static readonly byte[] Nt6 = BuildNt6();

    private static byte[] BuildNt6()
    {
        var t = new byte[256];
        Array.Fill(t, (byte)5);
        t['A'] = t['a'] = 1;
        t['C'] = t['c'] = 2;
        t['G'] = t['g'] = 3;
        t['T'] = t['t'] = 4;
        return t;
    }

    private static CountHash CountKmers(IReadOnlyList<Read> reads, int k, int q, int lPre)
    {
        var ch = new CountHash(k, lPre);
        ulong mask = (1UL << k) - 1;
        foreach (var s in reads)
        {
            if (s.Seq == null)
                continue;
            var x = default(Kmer);
            ulong qmer = 0;
            int l = 0;
            for (int i = 0; i < s.Length; ++i)
            {
                int c = Nt6[s.Seq[i]] - 1;
                if (c < 4)
                {
                    KmerAppend(k, ref x, c);
                    qmer = ((qmer << 1) | (s.Qual == null || s.Qual[i] - 33 >= q ? 1UL : 0UL)) & mask;
                    if (++l >= k)
                        Insert(ch, x, qmer == mask);
                }
                else
                {
                    l = 0;
                    qmer = 0;
                    x = default;
                }
            }
        }

        return ch;

        static void Insert(CountHash ch, in Kmer x, bool high) => ch.Insert(x, high);
    }

    private struct EcBase
    {
        public int B, Ob;
        public bool Q, Oq;
        public int Lcov, Hcov;
        public bool SolidEnd, HighEnd;
        public bool Ec, Absent;
    }

    private static int BfcSeqConv(byte[] s, byte[]? q, int qthres, ref EcBase[] seq)
    {
        int l = s.Length;
        if (seq.Length < l)
            seq = new EcBase[l];
        for (int i = 0; i < l; ++i)
        {
            ref var c = ref seq[i];
            c = default;
            c.B = c.Ob = Nt6[s[i]] - 1;
            c.Q = c.Oq = q == null || q[i] - 33 >= qthres;
            if (c.B > 3)
                c.Q = c.Oq = false;
        }

        return l;
    }

    private static EcBase Comp(EcBase b)
    {
        b.B = b.B < 4 ? 3 - b.B : 4;
        b.Ob = b.Ob < 4 ? 3 - b.Ob : 4;
        return b;
    }

    private static void RevComp(EcBase[] seq, int n)
    {
        int i;
        for (i = 0; i < n >> 1; ++i)
        {
            var tmp = Comp(seq[i]);
            seq[i] = Comp(seq[n - 1 - i]);
            seq[n - 1 - i] = tmp;
        }

        if ((n & 1) != 0)
            seq[i] = Comp(seq[i]);
    }

    private static int EcGreedyK(int k, int mode, in Kmer x, CountHash ch)
    {
        int max = 0, maxEc = -1, max2 = 0;
        for (int i = 0; i < k; ++i)
        {
            int c = (int)((((x.X1 >> i) & 1) << 1) | ((x.X0 >> i) & 1));
            for (int j = 0; j < 4; ++j)
            {
                if (j == c)
                    continue;
                var y = x;
                KmerChange(k, ref y, i, j);
                int ret = ch.Occ(y);
                if (ret < 0)
                    continue;
                if ((max & 0xff) < (ret & 0xff))
                {
                    max2 = max;
                    max = ret;
                    maxEc = (i << 2) | j;
                }
                else if ((max2 & 0xff) < (ret & 0xff))
                {
                    max2 = ret;
                }
            }
        }

        return (max & 0xff) * 3 > mode && (max2 & 0xff) < 3 ? maxEc : -1;
    }

    private static int EcFirstKmer(int k, EcBase[] s, int n, int start, out Kmer x)
    {
        x = default;
        int i, l;
        for (i = start, l = 0; i < n; ++i)
        {
            if (s[i].B < 4)
            {
                KmerAppend(k, ref x, s[i].B);
                if (++l == k)
                    break;
            }
            else
            {
                l = 0;
                x = default;
            }
        }

        return i;
    }

    private static void EcKcov(int k, int minOcc, EcBase[] s, int n, CountHash ch)
    {
        var x = default(Kmer);
        int l = 0;
        for (int i = 0; i < n; ++i)
        {
            ref var c = ref s[i];
            c.HighEnd = c.SolidEnd = false;
            c.Lcov = c.Hcov = 0;
            if (c.B < 4)
            {
                KmerAppend(k, ref x, c.B);
                if (++l >= k)
                {
                    int r = ch.Occ(x);
                    if (r >= 0)
                    {
                        if (((r >> 8) & 0x3f) >= minOcc + 1)
                            c.HighEnd = true;
                        if ((r & 0xff) >= minOcc)
                        {
                            c.SolidEnd = true;
                            for (int j = i - k + 1; j <= i; ++j)
                            {
                                s[j].Lcov = (s[j].Lcov + 1) & 63;
                                s[j].Hcov = (s[j].Hcov + (c.HighEnd ? 1 : 0)) & 63;
                            }
                        }
                    }
                }
            }
            else
            {
                l = 0;
                x = default;
            }
        }
    }

    private static ulong EcBestIsland(int k, EcBase[] s, int n)
    {
        int i, l, max, maxI;
        for (i = k - 1, max = l = 0, maxI = -1; i < n; ++i)
        {
            if (!s[i].SolidEnd)
            {
                if (l > max)
                {
                    max = l;
                    maxI = i;
                }

                l = 0;
            }
            else
            {
                ++l;
            }
        }

        if (l > max)
        {
            max = l;
            maxI = i;
        }

        return max > 0 ? ((ulong)(uint)(maxI - max - k + 1) << 32) | (uint)maxI : 0;
    }

    private struct EcPenalty
    {
        public bool Ec, EcHigh, Absent, AbsentHigh;
        public int B;
    }

    private sealed class EcHeapItem
    {
        public int TotPen, I, K;
        public int[] EcPosHigh = new int[2];
        public int[] EcPos = new int[5];
        public Kmer X;

        public EcHeapItem Copy()
        {
            var r = (EcHeapItem)MemberwiseClone();
            r.EcPosHigh = (int[])EcPosHigh.Clone();
            r.EcPos = (int[])EcPos.Clone();
            return r;
        }
    }

    private sealed class EcStackItem
    {
        public int Parent, I, TotPen, B;
        public EcPenalty Pen;
        public int Cnt;
    }

    private sealed class Ec1Buffer(BfcOptions opt, CountHash ch)
    {
        public readonly BfcOptions Opt = opt;
        public readonly CountHash Ch = ch;
        public readonly List<EcHeapItem> Heap = [];
        public readonly List<EcStackItem> Stack = [];
        public EcBase[] Seq = [];
        public EcBase[] Ec0 = [], Ec1 = [];
        public int Mode;
    }

    private static int WeightedPenalty(BfcOptions o, in EcPenalty p) =>
        (o.WEc * (p.Ec ? 1 : 0)) + (o.WEcHigh * (p.EcHigh ? 1 : 0)) + (o.WAbsent * (p.Absent ? 1 : 0)) + (o.WAbsentHigh * (p.AbsentHigh ? 1 : 0));

    private static bool HeapLt(EcHeapItem a, EcHeapItem b) => a.TotPen > b.TotPen;

    private static void BufUpdate(Ec1Buffer e, EcHeapItem prev, EcPenalty pen, int cnt)
    {
        var o = e.Opt;
        int b = pen.B;
        var q = new EcStackItem { Parent = prev.K, I = prev.I, B = b, Pen = pen, Cnt = cnt > 0 ? cnt & 0xff : 0 };
        q.TotPen = prev.TotPen + WeightedPenalty(o, pen);
        e.Stack.Add(q);
        var r = new EcHeapItem { I = prev.I + 1, K = e.Stack.Count - 1, X = prev.X };
        if (pen.EcHigh)
        {
            Array.Copy(prev.EcPosHigh, 0, r.EcPosHigh, 1, 1);
            r.EcPosHigh[0] = prev.I;
        }
        else
        {
            Array.Copy(prev.EcPosHigh, r.EcPosHigh, 2);
        }

        if (pen.Ec)
        {
            Array.Copy(prev.EcPos, 0, r.EcPos, 1, 4);
            r.EcPos[0] = prev.I;
        }
        else
        {
            Array.Copy(prev.EcPos, r.EcPos, 5);
        }

        r.TotPen = q.TotPen;
        KmerAppend(o.K, ref r.X, b);
        e.Heap.Add(r);
        HeapUp(e.Heap, e.Heap.Count, HeapLt);
    }

    private static int BufBacktrack(List<EcStackItem> s, int end, EcBase[] seq, int n, EcBase[] path)
    {
        int nAbsent = 0;
        while (end >= 0)
        {
            int i = s[end].I;
            if (i < n)
            {
                path[i].B = s[end].B;
                path[i].Ec = s[end].Pen.Ec;
                path[i].Absent = s[end].Pen.Absent;
                nAbsent += s[end].Pen.Absent ? 1 : 0;
            }

            end = s[end].Parent;
        }

        return nAbsent;
    }

    private static int Ec1Dir(Ec1Buffer e, EcBase[] seq, int n, ref EcBase[] ec, int start, int end, out int maxHeap)
    {
        var o = e.Opt;
        var path = new int[4];
        int nPaths = 0, minPath = -1, minPathPen = int.MaxValue, nFailures = 0, rv = -1;
        e.Heap.Clear();
        e.Stack.Clear();
        maxHeap = 0;
        var z = new EcHeapItem();
        if (ec.Length < n)
            ec = new EcBase[n];
        int l = 0;
        for (z.I = start; z.I < end; ++z.I)
        {
            int c = seq[z.I].B;
            if (c < 4)
            {
                if (++l == o.K)
                    break;
                KmerAppend(o.K, ref z.X, c);
            }
            else
            {
                l = 0;
                z.X = default;
            }
        }

        z.K = -1;
        for (int i = 0; i < 5; ++i)
            z.EcPos[i] = -1;
        for (int i = 0; i < 2; ++i)
            z.EcPosHigh[i] = -1;
        e.Heap.Add(z);
        for (int i = 0; i < n; ++i)
        {
            ec[i].B = seq[i].B;
            ec[i].Ob = seq[i].Ob;
        }

        while (true)
        {
            bool stop = false;
            maxHeap = maxHeap > 255 ? 255 : maxHeap > e.Heap.Count ? maxHeap : e.Heap.Count;
            if (e.Heap.Count == 0)
            {
                rv = -2;
                break;
            }

            z = e.Heap[0];
            e.Heap[0] = e.Heap[^1];
            e.Heap.RemoveAt(e.Heap.Count - 1);
            if (e.Heap.Count > 0)
                HeapDown(e.Heap, 0, e.Heap.Count, HeapLt);
            if (minPath >= 0 && z.TotPen > minPathPen + o.MaxPathDiff)
                break;
            if (z.I - end > o.MaxEndExt)
                stop = true;
            if (!stop)
            {
                bool hasC = z.I < n;
                EcBase c = hasC ? seq[z.I] : default;
                int os = -1, nAdded = 0, otherExt = 0;
                bool fixedBase = false;
                var addedCnt = new int[4];
                var added = new EcPenalty[4];
                if (z.I > end)
                    fixedBase = true;
                if (hasC && c.B < 4)
                {
                    var x = z.X;
                    KmerAppend(o.K, ref x, c.B);
                    os = e.Ch.Occ(x);
                    if (c.Q && (os & 0xff) >= o.MinCov + 1 && c.Lcov >= o.MinCov + 1)
                        fixedBase = true;
                    else if (c.Hcov > o.K * .75)
                        fixedBase = true;
                }

                for (int b = 0; b < 4; ++b)
                {
                    EcPenalty pen;
                    if (fixedBase && hasC && b != c.B)
                        continue;
                    if (!hasC || b != c.B)
                    {
                        var x = z.X;
                        pen = default;
                        pen.B = b;
                        if (hasC)
                        {
                            if (c.Q && z.EcPosHigh[1] >= 0 && z.I - z.EcPosHigh[1] < o.WinMultiEc)
                                continue;
                            if (z.EcPos[4] >= 0 && z.I - z.EcPos[4] < o.WinMultiEc)
                                continue;
                        }

                        KmerAppend(o.K, ref x, b);
                        int s = e.Ch.Occ(x);
                        if (s < 0 || (s & 0xff) < o.MinCov)
                            continue;
                        pen.Ec = hasC && c.B < 4;
                        pen.EcHigh = pen.Ec && c.Oq;
                        pen.Absent = false;
                        pen.AbsentHigh = ((s >> 8) & 0xff) < o.MinCov;
                        addedCnt[nAdded] = s;
                        added[nAdded++] = pen;
                        ++otherExt;
                    }
                    else
                    {
                        pen = default;
                        pen.Absent = os < 0 || (os & 0xff) < o.MinCov;
                        pen.AbsentHigh = os < 0 || ((os >> 8) & 0xff) < o.MinCov;
                        pen.B = b;
                        addedCnt[nAdded] = os;
                        added[nAdded++] = pen;
                    }
                }

                if (!fixedBase && otherExt == 0)
                    ++nFailures;
                if (nFailures > n * 2)
                {
                    rv = -3;
                    break;
                }

                if (hasC || nAdded == 1)
                {
                    if (nAdded > 1 && e.Heap.Count > o.MaxHeap)
                    {
                        int minB = -1, min = int.MaxValue;
                        for (int b = 0; b < nAdded; ++b)
                        {
                            int t = WeightedPenalty(o, added[b]);
                            if (min > t)
                            {
                                min = t;
                                minB = b;
                            }
                        }

                        BufUpdate(e, z, added[minB], addedCnt[minB]);
                    }
                    else
                    {
                        for (int b = 0; b < nAdded; ++b)
                            BufUpdate(e, z, added[b], addedCnt[b]);
                    }
                }
                else
                {
                    if (nAdded == 0)
                        e.Stack[z.K].TotPen += o.WAbsent * (o.MaxEndExt - (z.I - end));
                    stop = true;
                }
            }

            if (stop)
            {
                if (e.Stack[z.K].TotPen < minPathPen)
                {
                    minPathPen = e.Stack[z.K].TotPen;
                    minPath = nPaths;
                }

                path[nPaths++] = z.K;
                if (nPaths == 4)
                    break;
            }
        }

        if (nPaths == 0)
            return rv;
        rv = BufBacktrack(e.Stack, path[minPath], seq, n, ec);
        for (int i = 0; i < n; ++i)
        {
            if (i < start + o.K || i >= end)
                ec[i].B = 4;
        }

        return rv;
    }

    // bfc_ec1: corrects one read in place (seq / qual bytes), returns the C ec_code (0 = corrected).
    private static int Ec1(Ec1Buffer e, byte[] seq, byte[]? qual)
    {
        var o = e.Opt;
        int n = BfcSeqConv(seq, qual, o.Q, ref e.Seq);
        int nN = 0;
        for (int i = 0; i < n; ++i)
        {
            if (e.Seq[i].Ob > 3)
                ++nN;
        }

        if (nN > n * .05)
            return 2;
        EcKcov(o.K, o.MinCov, e.Seq, n, e.Ch);
        ulong r = EcBestIsland(o.K, e.Seq, n);
        int start = 0, end;
        if (r == 0)
        {
            int ec = -1;
            while ((end = EcFirstKmer(o.K, e.Seq, n, start, out var x)) < n)
            {
                ec = EcGreedyK(o.K, e.Mode, x, e.Ch);
                if (ec >= 0)
                    break;
                if (end + (o.K >> 1) >= n)
                    break;
                start = end - (o.K >> 1);
            }

            if (ec >= 0)
            {
                e.Seq[end - (ec >> 2)].B = ec & 3;
                ++end;
                start = end - o.K;
            }
            else
            {
                return 3;
            }
        }
        else
        {
            start = (int)(r >> 32);
            end = (int)(uint)r;
        }

        int rv0 = Ec1Dir(e, e.Seq, n, ref e.Ec0, start, n, out _);
        if (rv0 < 0)
            return rv0 == -2 ? 4 : rv0 == -3 ? 5 : 1;
        RevComp(e.Seq, n);
        int rv1 = Ec1Dir(e, e.Seq, n, ref e.Ec1, n - end, n, out _);
        if (rv1 < 0)
            return rv1 == -2 ? 4 : rv1 == -3 ? 5 : 1;
        RevComp(e.Ec1, n);
        RevComp(e.Seq, n);
        for (int i = 0; i < n; ++i)
        {
            ref var c = ref e.Seq[i];
            if (e.Ec0[i].B == e.Ec1[i].B)
                c.B = e.Ec0[i].B > 3 ? e.Seq[i].B : e.Ec0[i].B;
            else if (e.Ec1[i].B > 3)
                c.B = e.Ec0[i].B;
            else if (e.Ec0[i].B > 3)
                c.B = e.Ec1[i].B;
            else
                c.B = e.Seq[i].Ob;
        }

        for (int i = 0; i < n; ++i)
        {
            bool isDiff = e.Seq[i].B != e.Seq[i].Ob;
            seq[i] = (byte)((isDiff ? "acgtn" : "ACGTN")[e.Seq[i].B]);
            if (qual != null)
                qual[i] = (byte)(isDiff ? 34 + e.Seq[i].Ob : "+?"[e.Seq[i].Q ? 1 : 0]);
        }

        return 0;
    }

    private static ulong MaxStreak(int k, CountHash ch, Read s)
    {
        ulong max = 0, t = 0;
        var x = default(Kmer);
        int l = 0;
        for (int i = 0; i < s.Length; ++i)
        {
            int c = Nt6[s.Seq![i]] - 1;
            if (c < 4)
            {
                KmerAppend(k, ref x, c);
                if (++l >= k)
                {
                    if (ch.Occ(x) > 0)
                        t += 1UL << 32;
                    else
                        t = (ulong)(i + 1);
                }
                else
                {
                    t = (ulong)(i + 1);
                }
            }
            else
            {
                l = 0;
                x = default;
                t = (ulong)(i + 1);
            }

            max = max > t ? max : t;
        }

        return max;
    }

    // fml_correct_core(opt, flt_uniq, n, seq): flt_uniq = false corrects the reads in place; true keeps for every read its longest stretch of k-mers that occur
    // elsewhere (k = min_asm_ovlp) and drops the read if that stretch covers <= 80 % of it. Returns the k-mer coverage.
    private static float CorrectCore(FermiLiteOptions opt, bool fltUniq, IReadOnlyList<Read> reads)
    {
        var bfc = new BfcOptions { K = fltUniq ? opt.MinAssemblyOverlap : opt.ErrorCorrectionK };
        long totLen = 0;
        foreach (var r in reads)
            totLen += r.Length;
        bfc.LPre = (int)(totLen - 8 < 20 ? totLen - 8 : 20);
        var ch = CountKmers(reads, bfc.K, bfc.Q, bfc.LPre);
        var hist = new long[256];
        int mode = ch.Histogram(hist);
        long sumK = 0, totK = 0;
        for (int i = opt.MinCount; i < 256; ++i)
        {
            sumK += hist[i];
            totK += i * hist[i];
        }

        float kcov = (float)totK / sumK;
        bfc.MinCov = (int)((0.1 * kcov) + .499);
        bfc.MinCov = bfc.MinCov < opt.MaxCount ? bfc.MinCov : opt.MaxCount;
        bfc.MinCov = bfc.MinCov > opt.MinCount ? bfc.MinCov : opt.MinCount;
        var e = new Ec1Buffer(bfc, ch) { Mode = mode };
        foreach (var s in reads)
        {
            if (s.Seq == null)
                continue;
            if (fltUniq)
            {
                ulong max = MaxStreak(bfc.K, ch, s);
                if ((max >> 32) != 0 && (double)(((max >> 32) + (ulong)bfc.K) - 1) / s.Length > bfc.MinTrimFrac)
                {
                    int start = (int)(uint)max, end = start + (int)(max >> 32);
                    start -= bfc.K - 1;
                    var seq = new byte[end - start];
                    Array.Copy(s.Seq, start, seq, 0, end - start);
                    s.Seq = seq;
                    if (s.Qual != null)
                    {
                        var qual = new byte[end - start];
                        Array.Copy(s.Qual, start, qual, 0, end - start);
                        s.Qual = qual;
                    }

                    s.Length = end - start;
                }
                else
                {
                    s.Length = 0;
                    s.Seq = null;
                    s.Qual = null;
                }
            }
            else
            {
                Ec1(e, s.Seq, s.Qual);
            }
        }

        return kcov;
    }

    #endregion
}
