using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The hash table <c>idxhash_t</c> of <c>index.c</c> (<c>KHASH_INIT(idx, uint64_t, uint64_t, 1, idx_hash, idx_eq)</c> with <c>idx_hash(a) = a &gt;&gt; 1</c>, truncated to the 32-bit <c>khint_t</c>, and keys equal when they agree above bit 0) on the open-addressing
/// table of <c>khash.h</c> 0.2.8 as shipped with minimap2 2.26: the same bucket count, the same quadratic probing, the same kick-out rehash, so the slot of every key (and with it the order in which <c>mm_idx_dump</c> writes the table) is the program's.
/// </summary>
internal sealed class MinimapIdxHash
{
    private const double HashUpper = 0.77;

    private uint nBuckets, size, nOccupied, upperBound;
    private uint[]? flags;
    private ulong[] keys = [];
    private ulong[] vals = [];

    /// <summary><c>kh_size</c>: the number of keys.</summary>
    internal uint Size => size;

    /// <summary><c>kh_end</c>: the number of slots.</summary>
    internal uint End => nBuckets;

    private static uint Hash(ulong key) => (uint)(key >> 1);

    private static bool Equal(ulong a, ulong b) => a >> 1 == b >> 1;

    private static uint FlagSize(uint m) => m < 16 ? 1 : m >> 4;

    private static bool IsEmpty(uint[] f, uint i) => ((f[i >> 4] >> (int)((i & 0xFU) << 1)) & 2) != 0;

    private static bool IsDeleted(uint[] f, uint i) => ((f[i >> 4] >> (int)((i & 0xFU) << 1)) & 1) != 0;

    private static bool IsEither(uint[] f, uint i) => ((f[i >> 4] >> (int)((i & 0xFU) << 1)) & 3) != 0;

    private static uint RoundUp32(uint x)
    {
        --x;
        x |= x >> 1;
        x |= x >> 2;
        x |= x >> 4;
        x |= x >> 8;
        x |= x >> 16;
        return x + 1;
    }

    /// <summary><c>kh_exist</c>.</summary>
    internal bool Exists(uint slot) => !IsEither(flags!, slot);

    internal ulong KeyAt(uint slot) => keys[slot];

    internal ulong ValueAt(uint slot) => vals[slot];

    internal void SetKey(uint slot, ulong key) => keys[slot] = key;

    internal void SetValue(uint slot, ulong value) => vals[slot] = value;

    /// <summary><c>kh_get</c>: the slot of the key, or <see cref="End"/>.</summary>
    internal uint Get(ulong key)
    {
        if (nBuckets == 0)
            return 0;
        uint mask = nBuckets - 1, step = 0;
        uint i = Hash(key) & mask, last = i;
        while (!IsEmpty(flags!, i) && (IsDeleted(flags!, i) || !Equal(keys[i], key)))
        {
            i = (i + ++step) & mask;
            if (i == last)
                return nBuckets;
        }

        return IsEither(flags!, i) ? nBuckets : i;
    }

    /// <summary><c>kh_resize</c> (the rehash with the kick-out loop of khash 0.2.8).</summary>
    internal void Resize(uint newNBuckets)
    {
        uint[]? newFlags = null;
        bool rehash = true;
        newNBuckets = RoundUp32(newNBuckets);
        if (newNBuckets < 4)
            newNBuckets = 4;
        if (size >= (uint)(newNBuckets * HashUpper + 0.5))
        {
            rehash = false;
        }
        else
        {
            newFlags = new uint[FlagSize(newNBuckets)];
            Array.Fill(newFlags, 0xaaaaaaaaU);
            if (nBuckets < newNBuckets)
            {
                Array.Resize(ref keys, (int)newNBuckets);
                Array.Resize(ref vals, (int)newNBuckets);
            }
        }

        if (!rehash)
            return;
        for (uint j = 0; j != nBuckets; ++j)
        {
            if (IsEither(flags!, j))
                continue;
            ulong key = keys[j], val = vals[j];
            uint newMask = newNBuckets - 1;
            flags![j >> 4] |= 1U << (int)((j & 0xFU) << 1);
            while (true)
            {
                uint step = 0, i = Hash(key) & newMask;
                while (!IsEmpty(newFlags!, i))
                    i = (i + ++step) & newMask;
                newFlags![i >> 4] &= ~(2U << (int)((i & 0xFU) << 1));
                if (i < nBuckets && !IsEither(flags, i))
                {
                    (keys[i], key) = (key, keys[i]);
                    (vals[i], val) = (val, vals[i]);
                    flags[i >> 4] |= 1U << (int)((i & 0xFU) << 1);
                }
                else
                {
                    keys[i] = key;
                    vals[i] = val;
                    break;
                }
            }
        }

        if (nBuckets > newNBuckets)
        {
            Array.Resize(ref keys, (int)newNBuckets);
            Array.Resize(ref vals, (int)newNBuckets);
        }

        flags = newFlags;
        nBuckets = newNBuckets;
        nOccupied = size;
        upperBound = (uint)(nBuckets * HashUpper + 0.5);
    }

    /// <summary><c>kh_put</c>: the slot of the key; <paramref name="absent"/> is the C <c>ret</c> (1 = a new key, 0 = present).</summary>
    internal uint Put(ulong key, out bool absent)
    {
        if (nOccupied >= upperBound)
        {
            if (nBuckets > size << 1)
                Resize(nBuckets - 1);
            else
                Resize(nBuckets + 1);
        }

        uint x = nBuckets, site = nBuckets, mask = nBuckets - 1, step = 0;
        uint i = Hash(key) & mask;
        if (IsEmpty(flags!, i))
        {
            x = i;
        }
        else
        {
            uint last = i;
            while (!IsEmpty(flags!, i) && (IsDeleted(flags!, i) || !Equal(keys[i], key)))
            {
                if (IsDeleted(flags!, i))
                    site = i;
                i = (i + ++step) & mask;
                if (i == last)
                {
                    x = site;
                    break;
                }
            }

            if (x == nBuckets)
                x = IsEmpty(flags!, i) && site != nBuckets ? site : i;
        }

        if (IsEmpty(flags!, x))
        {
            keys[x] = key;
            flags![x >> 4] &= ~(3U << (int)((x & 0xFU) << 1));
            ++size;
            ++nOccupied;
            absent = true;
        }
        else if (IsDeleted(flags!, x))
        {
            keys[x] = key;
            flags![x >> 4] &= ~(1U << (int)((x & 0xFU) << 1));
            ++size;
            absent = true;
        }
        else
        {
            absent = false;
        }

        return x;
    }
}

/// <summary>
/// One part of a minimap2 index (<c>mm_idx_t</c> of <c>index.c</c>): the bucketed minimizer tables (<c>mm_idx_bucket_t</c>: the positions of the minimizers that occur more than once and the hash table of all minimizers), the sequence names and lengths and the packed
/// 4-bit sequences. <see cref="Build"/> is <c>worker_post</c> (the keys of a bucket inserted in ascending minimizer order into a table pre-sized to the number of keys), <see cref="Dump"/> is <c>mm_idx_dump</c>, <see cref="Load"/> is <c>mm_idx_load</c>.
/// </summary>
internal sealed class MinimapIndexPart
{
    internal const string Magic = "MMI\u0002";
    internal const int FlagHpc = 1, FlagNoSeq = 2, FlagNoName = 4;

    private sealed class Bucket
    {
        internal ulong[] P = [];
        internal MinimapIdxHash? H;
    }

    private Bucket[] buckets = [];

    /// <summary>The window size, k-mer size, bucket bits and flags of <c>mm_idx_init</c> (the bucket bits are clamped to <c>2k</c>).</summary>
    internal int W { get; private set; }

    internal int K { get; private set; }

    internal int B { get; private set; }

    internal int Flag { get; private set; }

    /// <summary>The names as the bytes <c>mm_idx_dump</c> writes (up to the first NUL byte); <see langword="null"/> = no name.</summary>
    internal byte[]?[] NameBytes { get; private set; } = [];

    internal uint[] Lengths { get; private set; } = [];

    /// <summary><c>mi-&gt;S</c>: eight bases of four bits (<c>mm_seq4_set</c>), <see langword="null"/> with <see cref="FlagNoSeq"/>.</summary>
    internal uint[]? Packed { get; private set; }

    /// <summary>Whether the index carries no sequences (<c>MM_I_NO_SEQ</c>).</summary>
    internal bool NoSeq => (Flag & FlagNoSeq) != 0;

    private static void Init(MinimapIndexPart part, int w, int k, int b, int flag)
    {
        if (k * 2 < b)
            b = k * 2;
        if (w < 1)
            w = 1;
        part.W = w;
        part.K = k;
        part.B = b;
        part.Flag = flag;
        part.buckets = new Bucket[1 << b];
        for (int i = 0; i < part.buckets.Length; i++)
            part.buckets[i] = new Bucket();
    }

    /// <summary>The index of <c>mm_idx_gen</c> for the given sequences and the minimizer table that <c>mm_sketch</c> produced (<paramref name="index"/>: minimizer hash &gt;&gt; 8 -&gt; the sorted positions).</summary>
    internal static MinimapIndexPart Build(IReadOnlyList<string?> names, IReadOnlyList<string> targets, Dictionary<ulong, List<ulong>> index, int w, int k, int b, int flag)
    {
        var part = new MinimapIndexPart();
        Init(part, w, k, b, flag);
        b = part.B;
        part.NameBytes = [.. names.Select(NameToBytes)];
        part.Lengths = [.. targets.Select(t => (uint)t.Length)];
        if ((flag & FlagNoSeq) == 0)
        {
            ulong sum = 0;
            foreach (var t in targets)
                sum += (ulong)t.Length;
            var s = new uint[(sum + 7) / 8];
            ulong o = 0;
            foreach (var t in targets)
                foreach (char ch in t)
                    s[o >> 3] |= (uint)Minimap2Chaining.Nt4Code(ch) << (int)((o++ & 7) << 2);
            part.Packed = s;
        }

        ulong mask = (1UL << b) - 1;
        var perBucket = new Dictionary<int, List<ulong>>();
        foreach (var key in index.Keys)
        {
            int i = (int)(key & mask);
            if (!perBucket.TryGetValue(i, out var l))
                perBucket[i] = l = [];
            l.Add(key);
        }

        foreach (var (i, list) in perBucket)
        {
            list.Sort();
            var bucket = part.buckets[i];
            int nKeys = list.Count, nPos = 0;
            foreach (var key in list)
                if (index[key].Count > 1)
                    nPos += index[key].Count;
            var h = new MinimapIdxHash();
            h.Resize((uint)nKeys);
            var p = new ulong[nPos];
            int startP = 0;
            foreach (var key in list)
            {
                var positions = index[key];
                uint slot = h.Put(key >> b << 1, out _);
                if (positions.Count == 1)
                {
                    h.SetKey(slot, h.KeyAt(slot) | 1);
                    h.SetValue(slot, positions[0]);
                }
                else
                {
                    for (int j = 0; j < positions.Count; j++)
                        p[startP + j] = positions[j];
                    h.SetValue(slot, ((ulong)startP << 32) | (uint)positions.Count);
                    startP += positions.Count;
                }
            }

            bucket.P = p;
            bucket.H = h;
        }

        return part;
    }

    // mm_idx_dump: strlen as uint8_t (a name of 256 bytes or more wraps) and the name bytes up to the first NUL
    private static byte[]? NameToBytes(string? name)
    {
        if (name is null)
            return null;
        var bytes = Encoding.UTF8.GetBytes(name);
        int nul = Array.IndexOf(bytes, (byte)0);
        return nul >= 0 ? bytes[..nul] : bytes;
    }

    /// <summary><c>mm_idx_dump</c>: the bytes of one index part.</summary>
    internal byte[] Dump()
    {
        using var ms = new MemoryStream();
        using var w = new BinaryWriter(ms, Encoding.Latin1, true);
        ms.Write("MMI\u0002"u8);
        w.Write((uint)W);
        w.Write((uint)K);
        w.Write((uint)B);
        w.Write((uint)NameBytes.Length);
        w.Write((uint)Flag);
        ulong sumLen = 0;
        for (int i = 0; i < NameBytes.Length; i++)
        {
            var name = NameBytes[i];
            if (name is not null)
            {
                byte l = (byte)name.Length;
                w.Write(l);
                w.Write(name, 0, l);
            }
            else
            {
                w.Write((byte)0);
            }

            w.Write(Lengths[i]);
            sumLen += Lengths[i];
        }

        foreach (var b in buckets)
        {
            var h = b.H;
            uint size = h?.Size ?? 0;
            w.Write(b.P.Length);
            foreach (ulong x in b.P)
                w.Write(x);
            w.Write(size);
            if (size == 0)
                continue;
            for (uint k = 0; k < h!.End; ++k)
            {
                if (!h.Exists(k))
                    continue;
                w.Write(h.KeyAt(k));
                w.Write(h.ValueAt(k));
            }
        }

        if ((Flag & FlagNoSeq) == 0)
            foreach (uint x in Packed!)
                w.Write(x);
        w.Flush();
        return ms.ToArray();
    }

    /// <summary>
    /// <c>mm_idx_load</c> at <paramref name="pos"/>: <see langword="null"/> when the magic number or the five header words are missing (the program then stops reading the index) and, as a defined stand-in for the undefined reads of the C code, when the data ends inside a part
    /// (<c>fread</c> results are not checked there: the missing bytes would be uninitialised memory).
    /// </summary>
    internal static MinimapIndexPart? Load(byte[] data, ref int pos)
    {
        int p = pos;
        if (data.Length - p < 4 || data[p] != (byte)'M' || data[p + 1] != (byte)'M' || data[p + 2] != (byte)'I' || data[p + 3] != 2)
            return null;
        p += 4;
        if (data.Length - p < 20)
            return null;
        uint ReadU32() { uint v = BitConverter.ToUInt32(data, p); p += 4; return v; }
        uint w = ReadU32(), k = ReadU32(), b = ReadU32(), nSeq = ReadU32(), flag = ReadU32();
        if (b > 30 || nSeq > (uint)(data.Length - p) / 5)
            return null;
        var part = new MinimapIndexPart();
        Init(part, (int)w, (int)k, (int)b, (int)flag);
        part.NameBytes = new byte[]?[nSeq];
        part.Lengths = new uint[nSeq];
        ulong sumLen = 0;
        for (uint i = 0; i < nSeq; i++)
        {
            if (p >= data.Length)
                return null;
            int l = data[p++];
            if (data.Length - p < l + 4)
                return null;
            if (l > 0)
            {
                int nul = Array.IndexOf(data, (byte)0, p, l);
                part.NameBytes[i] = data[p..(nul >= 0 ? nul : p + l)];
                p += l;
            }

            part.Lengths[i] = ReadU32();
            sumLen += part.Lengths[i];
        }

        for (int i = 0; i < part.buckets.Length; i++)
        {
            var bucket = part.buckets[i];
            if (data.Length - p < 4)
                return null;
            int n = (int)ReadU32();
            if (n < 0 || (long)n * 8 > data.Length - p)
                return null;
            bucket.P = new ulong[n];
            for (int j = 0; j < n; j++)
            {
                bucket.P[j] = BitConverter.ToUInt64(data, p);
                p += 8;
            }

            if (data.Length - p < 4)
                return null;
            uint size = ReadU32();
            if (size == 0)
                continue;
            if ((long)size * 16 > data.Length - p)
                return null;
            var h = new MinimapIdxHash();
            h.Resize(size);
            for (uint j = 0; j < size; j++)
            {
                ulong key = BitConverter.ToUInt64(data, p), val = BitConverter.ToUInt64(data, p + 8);
                p += 16;
                uint slot = h.Put(key, out bool absent);
                if (!absent)
                    return null;            // assert(absent)
                h.SetValue(slot, val);
            }

            bucket.H = h;
        }

        if (((int)flag & FlagNoSeq) == 0)
        {
            long words = (long)((sumLen + 7) / 8);
            if (words * 4 > data.Length - p)
                return null;
            var s = new uint[words];
            for (long j = 0; j < words; j++)
            {
                s[j] = BitConverter.ToUInt32(data, p);
                p += 4;
            }

            part.Packed = s;
        }

        pos = p;
        return part;
    }

    /// <summary>The minimizer table of the part in the form the seeding stage uses: minimizer hash &gt;&gt; 8 -&gt; the positions in ascending order.</summary>
    internal Dictionary<ulong, List<ulong>> ToSeedIndex()
    {
        var index = new Dictionary<ulong, List<ulong>>();
        for (int i = 0; i < buckets.Length; i++)
        {
            var b = buckets[i];
            var h = b.H;
            if (h is null)
                continue;
            for (uint k = 0; k < h.End; ++k)
            {
                if (!h.Exists(k))
                    continue;
                ulong key = h.KeyAt(k), val = h.ValueAt(k);
                ulong minimizer = ((key >> 1) << B) | (uint)i;
                if ((key & 1) != 0)
                {
                    index[minimizer] = [val];
                }
                else
                {
                    var list = new List<ulong>((int)(uint)val);
                    int start = (int)(val >> 32), n = (int)(uint)val;
                    for (int j = 0; j < n; j++)
                        list.Add(b.P[start + j]);
                    index[minimizer] = list;
                }
            }
        }

        return index;
    }

    /// <summary>The sequences as text (A, C, G, T, N from the 4-bit codes of <c>mi-&gt;S</c>); without sequences (<see cref="FlagNoSeq"/>) the codes are not known and every base is N.</summary>
    internal string[] Targets()
    {
        var result = new string[Lengths.Length];
        ulong offset = 0;
        for (int i = 0; i < result.Length; i++)
        {
            var c = new char[Lengths[i]];
            for (uint j = 0; j < c.Length; j++)
            {
                if (Packed is null)
                {
                    c[j] = 'N';
                    continue;
                }

                ulong o = offset + j;
                uint code = (Packed[o >> 3] >> (int)((o & 7) << 2)) & 0xf;
                c[j] = code < 4 ? "ACGT"[(int)code] : 'N';
            }

            offset += Lengths[i];
            result[i] = new string(c);
        }

        return result;
    }

    /// <summary>The names as text (the bytes decoded as UTF-8); a nameless sequence has the empty name.</summary>
    internal string?[] Names() => [.. NameBytes.Select(b => b is null ? null : Encoding.UTF8.GetString(b))];

    /// <summary>The numbers <c>mm_idx_stat</c> prints: distinct minimizers, singletons, the sum of the occurrences and the total sequence length.</summary>
    internal (int Distinct, int Singletons, ulong Occurrences, long TotalLength) Stat()
    {
        int n = 0, n1 = 0;
        ulong sum = 0;
        long len = 0;
        foreach (uint l in Lengths)
            len += l;
        foreach (var b in buckets)
        {
            var h = b.H;
            if (h is null)
                continue;
            n += (int)h.Size;
            for (uint k = 0; k < h.End; ++k)
            {
                if (!h.Exists(k))
                    continue;
                if ((h.KeyAt(k) & 1) != 0)
                {
                    sum += 1;
                    n1++;
                }
                else
                {
                    sum += (uint)h.ValueAt(k);
                }
            }
        }

        return (n, n1, sum, len);
    }
}
