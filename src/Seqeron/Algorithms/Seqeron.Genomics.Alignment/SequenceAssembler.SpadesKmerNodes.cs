using System.Buffers.Binary;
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
            public readonly List<string> Name = new();
            public readonly List<int> Rc = new();
            private readonly List<bool> _canonical = new();
            private int[]? _ordinal;
            private readonly int _width;
            private ulong[] _packed;
            private int[] _table;
            /// <summary>Prefix and suffix node of every (k+1)-mer.</summary>
            public readonly int[] Prefix, Suffix;
            public readonly string[] Words;

            public KmerNodes(string[] words, int k)
            {
                Words = words;
                Prefix = new int[words.Length];
                Suffix = new int[words.Length];
                _width = (k + 31) / 32;
                _packed = new ulong[Math.Max(16, 2 * words.Length) * _width];
                _table = new int[(int)BitOperations.RoundUpToPowerOf2((uint)Math.Max(16, 4 * words.Length))];
                Span<ulong> prefix = stackalloc ulong[_width], suffix = stackalloc ulong[_width];
                int tail = 62 - 2 * ((k - 1) & 31);        // the bit position of the k-th nucleotide in the last word
                for (int i = 0; i < words.Length; i++)
                {
                    string w = words[i];
                    prefix.Clear();
                    for (int j = 0; j < k; j++)
                        prefix[j >> 5] |= (ulong)Base(w[j]) << (62 - 2 * (j & 31));
                    Prefix[i] = Intern(prefix, w, 0, k);
                    // the suffix: the prefix shifted by one nucleotide, the last one of the (k+1)-mer appended
                    for (int x = 0; x < _width; x++)
                        suffix[x] = (prefix[x] << 2) | (x + 1 < _width ? prefix[x + 1] >> 62 : 0);
                    suffix[_width - 1] |= (ulong)Base(w[k]) << tail;
                    Suffix[i] = Intern(suffix, w, 1, k);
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

            private void AddNode(ReadOnlySpan<ulong> key, string name, bool canonical)
            {
                int id = Name.Count;
                if ((id + 1) * _width > _packed.Length) Array.Resize(ref _packed, checked(2 * _packed.Length));
                key.CopyTo(_packed.AsSpan(id * _width, _width));
                Name.Add(name);
                _canonical.Add(canonical);
                if (2 * Name.Count > _table.Length)
                {
                    _table = new int[checked(2 * _table.Length)];
                    for (int x = 0; x < Name.Count; x++) Place(x);
                }
                else
                {
                    Place(id);
                }
            }

            private int Intern(ReadOnlySpan<ulong> key, string word, int start, int k)
            {
                int found = Find(key);
                if (found >= 0) return found;
                string v = word.Substring(start, k);
                string r = string.Create(k, v, static (span, source) =>
                {
                    for (int i = 0; i < span.Length; i++) span[i] = Complement(source[source.Length - 1 - i]);
                });
                int id = Name.Count, sign = string.CompareOrdinal(v, r);
                AddNode(key, v, sign <= 0);
                if (sign == 0)
                {
                    Rc.Add(id);
                    return id;
                }

                Span<ulong> reverse = stackalloc ulong[_width];
                reverse.Clear();
                for (int j = 0; j < k; j++)
                    reverse[j >> 5] |= (ulong)Base(r[j]) << (62 - 2 * (j & 31));
                AddNode(reverse, r, sign > 0);
                Rc.Add(id + 1);
                Rc.Add(id);
                return id;
            }

            public int Count => Name.Count;

            /// <summary>The nucleotides of node <paramref name="v"/> as big-endian 2-bit words (first nucleotide in the top bits), unused bits zero.</summary>
            public ReadOnlySpan<ulong> Packed(int v) => _packed.AsSpan(v * _width, _width);

            /// <summary>The key of <c>SpadesKmerIndexOrder.Words</c> (first nucleotide in the low bits) of node <paramref name="v"/>.</summary>
            public ulong[] IndexWords(int v)
            {
                var words = new ulong[_width];
                for (int i = 0; i < _width; i++)
                {
                    ulong x = BinaryPrimitives.ReverseEndianness(_packed[v * _width + i]);
                    x = ((x & 0x0F0F0F0F0F0F0F0FUL) << 4) | ((x >> 4) & 0x0F0F0F0F0F0F0F0FUL);
                    words[i] = ((x & 0x3333333333333333UL) << 2) | ((x >> 2) & 0x3333333333333333UL);
                }

                return words;
            }

            [MethodImpl(MethodImplOptions.AggressiveInlining)]
            public static int Base(char c)
            {
                if (c is not ('A' or 'C' or 'G' or 'T')) throw new InvalidOperationException("SPAdes graph: only A, C, G, T are allowed.");
                return ((c >> 1) ^ (c >> 2)) & 3;        // the ASCII codes of A, C, G, T give 0, 1, 2, 3
            }

            private static char Complement(char c) => "TGCA"[Base(c)];

            public bool IsCanonical(int v) => _canonical[v];

            /// <summary>All nodes in ordinal order of their k-mers: the numeric order of the packed big-endian words is the ordinal order.</summary>
            public int[] Ordinal() => _ordinal ??= SortOrdinal();

            private int[] SortOrdinal()
            {
                int n = Count, width = _width;
                var words = _packed;
                var first = new ulong[n];
                var order = new int[n];
                for (int v = 0; v < n; v++)
                {
                    first[v] = words[v * width];
                    order[v] = v;
                }

                Array.Sort(first, order);
                if (width == 1) return order;        // the k-mers are distinct
                var rest = Comparer<int>.Create((a, b) => words.AsSpan(a * width + 1, width - 1).SequenceCompareTo(words.AsSpan(b * width + 1, width - 1)));
                for (int start = 0, i = 1; i <= n; i++)
                {
                    if (i < n && first[i] == first[start]) continue;
                    if (i - start > 1) Array.Sort(order, start, i - start, rest);
                    start = i;
                }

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
                string w = nodes.Words[word];
                int a = nodes.Prefix[word], b = nodes.Suffix[word];
                int first = KmerNodes.Base(w[0]), last = KmerNodes.Base(w[k]);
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
