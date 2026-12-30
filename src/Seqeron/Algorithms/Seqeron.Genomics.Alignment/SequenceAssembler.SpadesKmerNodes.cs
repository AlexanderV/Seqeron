using System.Numerics;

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
            /// <summary>Prefix and suffix node of every (k+1)-mer.</summary>
            public readonly int[] Prefix, Suffix;
            public readonly string[] Words;

            public KmerNodes(string[] words, int k)
            {
                Words = words;
                Prefix = new int[words.Length];
                Suffix = new int[words.Length];
                var ids = new Dictionary<string, int>(words.Length * 2, StringComparer.Ordinal);
                var lookup = ids.GetAlternateLookup<ReadOnlySpan<char>>();
                int Intern(ReadOnlySpan<char> kmer)
                {
                    if (lookup.TryGetValue(kmer, out int id)) return id;
                    string v = new(kmer);
                    string r = string.Create(v.Length, v, static (span, source) =>
                    {
                        for (int i = 0; i < span.Length; i++) span[i] = Complement(source[source.Length - 1 - i]);
                    });
                    id = Name.Count;
                    Name.Add(v);
                    ids[v] = id;
                    if (string.Equals(v, r, StringComparison.Ordinal))
                    {
                        Rc.Add(id);
                        _canonical.Add(true);
                        return id;
                    }

                    bool smaller = string.CompareOrdinal(v, r) < 0;
                    _canonical.Add(smaller);
                    _canonical.Add(!smaller);

                    Name.Add(r);
                    ids[r] = id + 1;
                    Rc.Add(id + 1);
                    Rc.Add(id);
                    return id;
                }

                for (int i = 0; i < words.Length; i++)
                {
                    Prefix[i] = Intern(words[i].AsSpan(0, k));
                    Suffix[i] = Intern(words[i].AsSpan(1, k));
                }
            }

            public int Count => Name.Count;

            public static int Base(char c)
            {
                if (c is not ('A' or 'C' or 'G' or 'T')) throw new InvalidOperationException("SPAdes graph: only A, C, G, T are allowed.");
                return ((c >> 1) ^ (c >> 2)) & 3;        // the ASCII codes of A, C, G, T give 0, 1, 2, 3
            }

            private static char Complement(char c) => "TGCA"[Base(c)];

            public bool IsCanonical(int v) => _canonical[v];

            /// <summary>All nodes in ordinal order of their k-mers: the k-mers are sorted as big-endian 2-bit words (first nucleotide in the top bits), whose numeric order is the ordinal order.</summary>
            public int[] Ordinal() => _ordinal ??= SortOrdinal();

            private int[] SortOrdinal()
            {
                int n = Count, k = n == 0 ? 0 : Name[0].Length, width = (k + 31) / 32;
                var words = new ulong[n * width];
                var first = new ulong[n];
                var order = new int[n];
                for (int v = 0; v < n; v++)
                {
                    string name = Name[v];
                    for (int i = 0; i < k; i++)
                        words[v * width + (i >> 5)] |= (ulong)Base(name[i]) << (62 - 2 * (i & 31));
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
