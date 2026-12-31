using System.Collections.Concurrent;
using System.Numerics;
using System.Runtime.CompilerServices;

namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    private sealed partial class SpadesGraph
    {
        /// <summary>
        /// The k-mers of the extension index of a set of (k+1)-mers as integer ids, so that the graph construction works on arrays: every oriented k-mer is one node, its reverse complement is
        /// <see cref="Rc"/>. An arc is a node and the appended nucleotide (0..3 = A, C, G, T, so ascending arcs are the ordinal order of the successor strings). (k+1)-mers are A/C/G/T only
        /// (reads pass <c>SpadesLongestValidRead</c>, trusted contigs <c>FoldToAcgt</c>).
        /// </summary>
        private sealed class KmerNodes
        {
            public readonly List<int> Rc;
            private readonly List<bool> _canonical;
            private string?[] _names = Array.Empty<string?>();        // the k-mers as text, built on demand
            private int[]? _ordinal;
            private readonly int _width, _k;
            private ulong[] _packed;
            private int[] _table;
            /// <summary>Prefix and suffix node of every (k+1)-mer.</summary>
            public readonly int[] Prefix, Suffix;
            public readonly KPlusOneMers Words;

            [MethodImpl(MethodImplOptions.AggressiveOptimization)]
            public KmerNodes(KPlusOneMers words, int k)
            {
                Words = words;
                _k = k;
                Prefix = new int[words.Count];
                Suffix = new int[words.Count];
                _width = (k + 31) / 32;
                _packed = new ulong[Math.Max(16, 2 * words.Count) * _width];
                _table = new int[(int)BitOperations.RoundUpToPowerOf2((uint)Math.Max(16, 4 * words.Count))];
                Rc = new List<int>(2 * words.Count);
                _canonical = new List<bool>(2 * words.Count);
                Span<ulong> prefix = stackalloc ulong[_width], suffix = stackalloc ulong[_width];
                ulong mask = ulong.MaxValue << (62 - 2 * ((k - 1) & 31));        // the nucleotides of the last word of a k-mer
                for (int i = 0; i < words.Count; i++)
                {
                    var w = words.Key(i);
                    w[.._width].CopyTo(prefix);
                    prefix[_width - 1] &= mask;
                    Prefix[i] = Intern(prefix);
                    // the suffix: the (k+1)-mer shifted by one nucleotide
                    for (int x = 0; x < _width; x++)
                        suffix[x] = (w[x] << 2) | (x + 1 < w.Length ? w[x + 1] >> 62 : 0);
                    suffix[_width - 1] &= mask;
                    Suffix[i] = Intern(suffix);
                }
            }

            /// <summary>Id of the packed k-mer in the open-addressing table (0 = free slot, else id + 1).</summary>
            private int Find(ReadOnlySpan<ulong> key)
            {
                int mask = _table.Length - 1;
                int slot = (int)Hash(key) & mask;
                while (true)
                {
                    int id = _table[slot] - 1;
                    if (id < 0 || Packed(id).SequenceEqual(key)) return id;
                    slot = (slot + 1) & mask;
                }
            }

            private static ulong Hash(ReadOnlySpan<ulong> key)
            {
                ulong h = 0;
                foreach (ulong x in key)
                {
                    h = (h ^ x) * 0x9E3779B97F4A7C15UL;
                    h ^= h >> 32;
                }

                return h;
            }

            private void Place(int id)
            {
                int mask = _table.Length - 1, slot = (int)Hash(Packed(id)) & mask;
                while (_table[slot] != 0) slot = (slot + 1) & mask;
                _table[slot] = id + 1;
            }

            private void AddNode(ReadOnlySpan<ulong> key, bool canonical)
            {
                int id = _canonical.Count;
                if ((id + 1) * _width > _packed.Length) Array.Resize(ref _packed, checked(2 * _packed.Length));
                key.CopyTo(_packed.AsSpan(id * _width, _width));
                _canonical.Add(canonical);
                if (2 * _canonical.Count > _table.Length)
                {
                    _table = new int[checked(2 * _table.Length)];
                    for (int x = 0; x < _canonical.Count; x++) Place(x);
                }
                else
                {
                    Place(id);
                }
            }

            private int Intern(ReadOnlySpan<ulong> key)
            {
                int found = Find(key);
                if (found >= 0) return found;
                Span<ulong> reverse = stackalloc ulong[_width];
                ReverseComplementPacked(key, reverse, _k);
                int id = _canonical.Count, sign = key.SequenceCompareTo(reverse);
                AddNode(key, sign <= 0);
                if (sign == 0)
                {
                    Rc.Add(id);
                    return id;
                }

                AddNode(reverse, sign > 0);
                Rc.Add(id + 1);
                Rc.Add(id);
                return id;
            }

            private static void ReverseComplementPacked(ReadOnlySpan<ulong> key, Span<ulong> result, int k)
            {
                // complement and reverse all words, then shift the padding out of the front
                int width = key.Length;
                Span<ulong> full = stackalloc ulong[width];
                for (int i = 0; i < width; i++)
                    full[i] = ReverseBitPairs(~key[width - 1 - i]);
                int shift = 64 * width - 2 * k;
                for (int i = 0; i < width; i++)
                    {
                    ulong carry = shift != 0 && i + 1 < width ? full[i + 1] >> (64 - shift) : 0;
                    result[i] = (full[i] << shift) | carry;
                }
            }

            public int Count => _canonical.Count;

            /// <summary>The k-mer of node <paramref name="v"/>.</summary>
            public string Name(int v)
            {
                if (_names.Length != Count) Array.Resize(ref _names, Count);
                return _names[v] ??= PackedText(Packed(v), _k);
            }

            public int FirstBase(int v) => (int)(_packed[v * _width] >> 62);

            /// <summary><see cref="SpadesKmerIndexOrder.Words"/> of every canonical node, one after the other, and their number.</summary>
            public (ulong[] Words, int Count) CanonicalIndexWords()
            {
                int n = 0;
                for (int v = 0; v < Count; v++)
                    if (_canonical[v]) n++;
                var words = new ulong[n * _width];
                int at = 0;
                for (int v = 0; v < Count; v++)
                {
                    if (!_canonical[v]) continue;
                    for (int i = 0; i < _width; i++)
                        words[at++] = ReverseBitPairs(_packed[v * _width + i]);
                }

                return (words, n);
            }

            /// <summary>The nucleotides of node <paramref name="v"/> as big-endian 2-bit words (first nucleotide in the top bits), unused bits zero.</summary>
            public ReadOnlySpan<ulong> Packed(int v) => _packed.AsSpan(v * _width, _width);

            [MethodImpl(MethodImplOptions.AggressiveInlining)]
            public static int Base(char c)
            {
                if (c is not ('A' or 'C' or 'G' or 'T')) throw new InvalidOperationException("SPAdes graph: only A, C, G, T are allowed.");
                return ((c >> 1) ^ (c >> 2)) & 3;        // the ASCII codes of A, C, G, T give 0, 1, 2, 3
            }

            public bool IsCanonical(int v) => _canonical[v];

            /// <summary>All nodes in ordinal order of their k-mers: the numeric order of the packed big-endian words is the ordinal order.</summary>
            public int[] Ordinal() => _ordinal ??= SortOrdinal();

            private int[] SortOrdinal()
            {
                int n = Count, width = _width;
                var words = _packed;
                var first = new ulong[n];
                var order = new int[n];
                var bucket = new int[n];
                for (int v = 0; v < n; v++)
                {
                    first[v] = words[v * width];
                    order[v] = v;
                    bucket[v] = (int)(first[v] >> 56);
                }

                Comparer<int>? rest = width == 1 ? null        // the k-mers are distinct
                    : Comparer<int>.Create((a, b) => words.AsSpan(a * width + 1, width - 1).SequenceCompareTo(words.AsSpan(b * width + 1, width - 1)));
                return SortByBucketAndWord(order, first, bucket, 256, rest);
            }

            /// <summary>The nodes <paramref name="nodes"/> in the order of the k-mer index (<see cref="SpadesKmerIndexOrder.Compare"/>: segment, then the words of <see cref="SpadesKmerIndexOrder.Words"/>).</summary>
            public int[] IndexOrder(int[] nodes, int segments)
            {
                int width = _width;
                var first = new ulong[nodes.Length];
                var segment = new int[nodes.Length];
                Parallel.ForEach(Partitioner.Create(0, Math.Max(1, nodes.Length)), range =>
                {
                    Span<ulong> words = stackalloc ulong[width];
                    for (int i = range.Item1; i < Math.Min(range.Item2, nodes.Length); i++)
                    {
                        for (int x = 0; x < width; x++)
                            words[x] = ReverseBitPairs(_packed[nodes[i] * width + x]);
                        first[i] = words[0];
                        segment[i] = SpadesKmerIndexOrder.Segment(words, segments);
                    }
                });
                Comparer<int>? rest = width == 1 ? null : Comparer<int>.Create((a, b) =>
                {
                    for (int x = 1; x < width; x++)
                    {
                        int c = ReverseBitPairs(_packed[a * width + x]).CompareTo(ReverseBitPairs(_packed[b * width + x]));
                        if (c != 0) return c;
                    }

                    return 0;
                });
                return SortByBucketAndWord((int[])nodes.Clone(), first, segment, segments, rest);
            }

            /// <summary>Sorts <paramref name="items"/> by (bucket, word, <paramref name="rest"/> of the items); the buckets are sorted in parallel.</summary>
            private static int[] SortByBucketAndWord(int[] items, ulong[] word, int[] bucket, int buckets, Comparer<int>? rest)
            {
                var start = new int[buckets + 1];
                foreach (int b in bucket) start[b + 1]++;
                for (int b = 0; b < buckets; b++) start[b + 1] += start[b];
                var next = start.AsSpan(0, buckets).ToArray();
                var keys = new ulong[items.Length];
                var order = new int[items.Length];
                for (int i = 0; i < items.Length; i++)
                {
                    int at = next[bucket[i]]++;
                    keys[at] = word[i];
                    order[at] = items[i];
                }

                Parallel.For(0, buckets, b =>
                {
                    int from = start[b], to = start[b + 1];
                    Array.Sort(keys, order, from, to - from);
                    if (rest == null) return;
                    for (int s = from, i = from + 1; i <= to; i++)
                    {
                        if (i < to && keys[i] == keys[s]) continue;
                        if (i - s > 1) Array.Sort(order, s, i - s, rest);
                        s = i;
                    }
                });
                return order;
            }
        }

        /// <summary>The in/out links of the nodes: one bit per nucleotide, and per arc the neighbour node.</summary>
        private sealed class KmerLinks
        {
            public readonly byte[] Out, In;
            /// <summary><c>Next[4·v + c]</c> = the successor of <c>v</c> by nucleotide <c>c</c> (set for every bit ever set in <see cref="Out"/>).</summary>
            public readonly int[] Next;

            public KmerLinks(int nodes)
            {
                Out = new byte[nodes];
                In = new byte[nodes];
                Next = new int[4 * nodes];
            }

            /// <summary>The (k+1)-mer <paramref name="word"/> from <paramref name="a"/> to <paramref name="b"/> and its reverse complement.</summary>
            public void Add(KmerNodes nodes, int word, int k)
            {
                int a = nodes.Prefix[word], b = nodes.Suffix[word];
                int first = nodes.Words.Base(word, 0), last = nodes.Words.Base(word, k);
                Link(a, b, first, last);
                Link(nodes.Rc[b], nodes.Rc[a], 3 - last, 3 - first);
            }

            private void Link(int a, int b, int first, int last)
            {
                Out[a] |= (byte)(1 << last);
                In[b] |= (byte)(1 << first);
                Next[4 * a + last] = b;
            }

            public int OutDegree(int v) => BitOperations.PopCount(Out[v]);
            public int InDegree(int v) => BitOperations.PopCount(In[v]);
        }
    }
}
