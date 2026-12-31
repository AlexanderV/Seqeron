using System.Collections.Concurrent;
using System.Runtime.CompilerServices;

namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    /// <summary>
    /// The canonical (k+1)-mers of the reads with their counts, 2-bit packed (first nucleotide in the top bits, unused bits zero, A=0 C=1 G=2 T=3, so the numeric order of the words is the ordinal
    /// order of the strings), in the order of their first occurrence in the reads. The reads are counted by <see cref="Environment.ProcessorCount"/> workers, each of which owns the (k+1)-mers of
    /// one hash partition; the partitions are merged by first occurrence, so the result does not depend on the number of workers.
    /// </summary>
    private sealed class KPlusOneMers
    {
        /// <summary>Length of the (k+1)-mers and the number of 64-bit words of one of them.</summary>
        public readonly int Length, Width;
        public int Count { get; private set; }
        private readonly ulong[] _keys;
        private readonly long[] _counts;

        private KPlusOneMers(int length, ulong[] keys, long[] counts, int count)
        {
            Length = length;
            Width = (length + 31) / 32;
            _keys = keys;
            _counts = counts;
            Count = count;
        }

        public ReadOnlySpan<ulong> Key(int i) => _keys.AsSpan(i * Width, Width);
        public long CountOf(int i) => _counts[i];
        /// <summary>Nucleotide <paramref name="j"/> (0..3) of (k+1)-mer <paramref name="i"/>.</summary>
        public int Base(int i, int j) => (int)(_keys[i * Width + (j >> 5)] >> (62 - 2 * (j & 31))) & 3;

        public string Word(int i) => PackedText(Key(i), Length);

        /// <summary>One partition of the table: the keys it owns, their counts and the ordinal of the window that first showed each.</summary>
        private sealed class Partition
        {
            public ulong[] Keys;
            public long[] Counts;
            public long[] First;
            public int Count;
            private int[] _table;
            private readonly int _width;

            public Partition(int width, int capacity)
            {
                _width = width;
                Keys = new ulong[capacity * width];
                Counts = new long[capacity];
                First = new long[capacity];
                _table = new int[2 * capacity];
            }

            /// <summary>Index of the key, or -1.</summary>
            public int Find(ReadOnlySpan<ulong> key, ulong hash)
            {
                int mask = _table.Length - 1, slot = (int)hash & mask;
                while (true)
                {
                    int id = _table[slot] - 1;
                    if (id < 0 || Keys.AsSpan(id * _width, _width).SequenceEqual(key)) return id;
                    slot = (slot + 1) & mask;
                }
            }

            public void Add(ReadOnlySpan<ulong> key, ulong hash, long ordinal, long weight)
            {
                int mask = _table.Length - 1, slot = (int)hash & mask;
                while (true)
                {
                    int id = _table[slot] - 1;
                    if (id < 0) break;
                    if (Keys.AsSpan(id * _width, _width).SequenceEqual(key))
                    {
                        Counts[id] += weight;
                        return;
                    }

                    slot = (slot + 1) & mask;
                }

                if (Count == Counts.Length)
                {
                    Grow();
                    mask = _table.Length - 1;
                    slot = (int)hash & mask;
                    while (_table[slot] != 0) slot = (slot + 1) & mask;
                }

                key.CopyTo(Keys.AsSpan(Count * _width, _width));
                Counts[Count] = weight;
                First[Count] = ordinal;
                _table[slot] = ++Count;
            }

            private void Grow()
            {
                int capacity = checked(2 * Counts.Length);
                Array.Resize(ref Keys, checked(capacity * _width));
                Array.Resize(ref Counts, capacity);
                Array.Resize(ref First, capacity);
                _table = new int[checked(2 * capacity)];
                int mask = _table.Length - 1;
                for (int i = 0; i < Count; i++)
                {
                    int slot = (int)PackedHash(Keys.AsSpan(i * _width, _width)) & mask;
                    while (_table[slot] != 0) slot = (slot + 1) & mask;
                    _table[slot] = i + 1;
                }
            }
        }

        /// <summary>The canonical (k+1)-mers of <paramref name="reads"/> (A, C, G, T only). A reverse-complement palindrome counts twice per occurrence (F2700).</summary>
        [MethodImpl(MethodImplOptions.AggressiveOptimization)]
        public static KPlusOneMers Of(IReadOnlyList<string> reads, int length)
        {
            var starts = new long[reads.Count];        // ordinal of the first window of every read
            long windows = 0;
            for (int r = 0; r < reads.Count; r++)
            {
                starts[r] = windows;
                windows += Math.Max(0, reads[r].Length - length + 1);
            }

            int workers = windows < 1 << 16 ? 1 : Math.Clamp(Environment.ProcessorCount, 1, 16);
            var partitions = new Partition[workers];
            int width = (length + 31) / 32;
            Parallel.For(0, workers, w => partitions[w] = CountPartition(reads, starts, length, w, workers));

            if (workers == 1)
                return new KPlusOneMers(length, partitions[0].Keys, partitions[0].Counts, partitions[0].Count);

            int total = 0;
            foreach (var p in partitions) total = checked(total + p.Count);
            var keys = new ulong[checked(total * width)];
            var counts = new long[total];
            var next = new int[workers];
            var head = new long[workers];
            for (int w = 0; w < workers; w++) head[w] = partitions[w].Count > 0 ? partitions[w].First[0] : long.MaxValue;
            for (int i = 0; i < total; i++)
            {
                int best = 0;
                for (int w = 1; w < workers; w++)
                    if (head[w] < head[best]) best = w;
                var p = partitions[best];
                int at = next[best]++;
                p.Keys.AsSpan(at * width, width).CopyTo(keys.AsSpan(i * width, width));
                counts[i] = p.Counts[at];
                head[best] = at + 1 < p.Count ? p.First[at + 1] : long.MaxValue;
            }

            return new KPlusOneMers(length, keys, counts, total);
        }

        [MethodImpl(MethodImplOptions.AggressiveOptimization)]
        private static Partition CountPartition(IReadOnlyList<string> reads, long[] starts, int length, int worker, int workers)
        {
            int width = (length + 31) / 32;
            var partition = new Partition(width, 1 << 12);
            Span<ulong> forward = stackalloc ulong[width], backward = stackalloc ulong[width];
            int last = width - 1;
            int tail = 62 - 2 * ((length - 1) & 31);        // bit position of the last nucleotide in the last word
            ulong lastMask = ulong.MaxValue << tail;
            for (int r = 0; r < reads.Count; r++)
            {
                string read = reads[r];
                if (read.Length < length) continue;
                forward.Clear();
                backward.Clear();
                for (int i = 0; i < read.Length; i++)
                {
                    int b = KmerBase(read[i]);
                    if (i < length)
                    {
                        forward[i >> 5] |= (ulong)b << (62 - 2 * (i & 31));
                        int j = length - 1 - i;
                        backward[j >> 5] |= (ulong)(3 - b) << (62 - 2 * (j & 31));
                        if (i < length - 1) continue;
                    }
                    else
                    {
                        for (int x = 0; x < last; x++)
                            forward[x] = (forward[x] << 2) | (forward[x + 1] >> 62);
                        forward[last] = (forward[last] << 2) | ((ulong)b << tail);
                        for (int x = last; x > 0; x--)
                            backward[x] = (backward[x] >> 2) | (backward[x - 1] << 62);
                        backward[0] = (backward[0] >> 2) | ((ulong)(3 - b) << 62);
                        backward[last] &= lastMask;
                    }

                    int sign = 0;
                    for (int x = 0; x < width; x++)
                    {
                        if (forward[x] == backward[x]) continue;
                        sign = forward[x] < backward[x] ? -1 : 1;
                        break;
                    }

                    ReadOnlySpan<ulong> canonical = sign <= 0 ? forward : backward;
                    ulong hash = PackedHash(canonical);
                    if (workers > 1 && (int)(((hash >> 40) * (ulong)workers) >> 24) != worker) continue;
                    // PHMCoverageFiller reads every read and its reverse complement and counts the canonical form, so each occurrence of a palindrome counts twice
                    partition.Add(canonical, hash, starts[r] + i - length + 1, sign == 0 ? 2 : 1);
                }
            }

            return partition;
        }

        /// <summary>Appends the canonical (k+1)-mers of the trusted contigs that the reads do not contain, with count 0, in contig order.</summary>
        [MethodImpl(MethodImplOptions.AggressiveOptimization)]
        public KPlusOneMers WithContigs(IReadOnlyList<string> contigs)
        {
            var starts = new long[contigs.Count];
            long windows = 0;
            for (int c = 0; c < contigs.Count; c++)
            {
                starts[c] = windows;
                windows += Math.Max(0, contigs[c].Length - Length + 1);
            }

            var wanted = CountPartition(contigs, starts, Length, 0, 1);        // the distinct canonical (k+1)-mers of the contigs, in contig order
            var present = new bool[wanted.Count];
            Parallel.ForEach(Partitioner.Create(0, Math.Max(1, Count)), range =>
            {
                for (int i = range.Item1; i < Math.Min(range.Item2, Count); i++)
                {
                    int id = wanted.Find(Key(i), PackedHash(Key(i)));
                    if (id >= 0) present[id] = true;
                }
            });

            int added = 0;
            for (int i = 0; i < wanted.Count; i++)
                if (!present[i]) added++;
            if (added == 0) return this;
            var keys = new ulong[checked((Count + added) * Width)];
            var counts = new long[Count + added];
            Array.Copy(_keys, keys, Count * Width);
            Array.Copy(_counts, counts, Count);
            int at = Count;
            for (int i = 0; i < wanted.Count; i++)
                if (!present[i])
                    Array.Copy(wanted.Keys, i * Width, keys, at++ * Width, Width);
            return new KPlusOneMers(Length, keys, counts, at);
        }
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static int KmerBase(char c)
    {
        if (c is not ('A' or 'C' or 'G' or 'T')) throw new InvalidOperationException("SPAdes graph: only A, C, G, T are allowed.");
        return ((c >> 1) ^ (c >> 2)) & 3;        // the ASCII codes of A, C, G, T give 0, 1, 2, 3
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static ulong PackedHash(ReadOnlySpan<ulong> key)
    {
        ulong h = 0;
        foreach (ulong x in key)
        {
            h = (h ^ x) * 0x9E3779B97F4A7C15UL;
            h ^= h >> 32;
        }

        h *= 0xD6E8FEB86659FD93UL;
        return h ^ (h >> 32);
    }

    /// <summary>The text of a packed k-mer (first nucleotide in the top bits).</summary>
    private static string PackedText(ReadOnlySpan<ulong> key, int length)
    {
        Span<char> text = length <= 256 ? stackalloc char[length] : new char[length];
        for (int i = 0; i < length; i++)
            text[i] = "ACGT"[(int)(key[i >> 5] >> (62 - 2 * (i & 31))) & 3];
        return new string(text);
    }
}
