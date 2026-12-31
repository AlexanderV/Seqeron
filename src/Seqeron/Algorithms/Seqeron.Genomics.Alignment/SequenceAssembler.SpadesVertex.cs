namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    private sealed partial class SpadesGraph
    {
        /// <summary>
        /// A k-mer vertex of the graph (each strand is a vertex of its own), one object per k-mer: the graph refers to vertices by reference, so no k-mer is hashed, compared or
        /// reverse complemented after the vertex is made. A vertex that lost its last edge stays in the table (and gets a new id when it gets an edge again).
        /// </summary>
        private sealed class SpadesVertex
        {
            public readonly string Name;
            /// <summary>The vertex of the reverse complement (itself for a palindrome).</summary>
            public SpadesVertex Conj = null!;
            /// <summary>Outgoing / incoming edge ids; null until the first edge.</summary>
            public SortedSet<int>? Out, In;
            /// <summary>The reference's vertex id, or -1 (no reference ids, or the vertex has no id at the moment).</summary>
            public int Id = -1;

            public SpadesVertex(string name) => Name = name;

            /// <summary>The k-mer of the vertex (<see cref="Name"/> without the <c>|n</c> of a loaded graph).</summary>
            public string Kmer => Name.IndexOf('|', StringComparison.Ordinal) is var bar && bar >= 0 ? Name[..bar] : Name;
        }

        private readonly Dictionary<string, SpadesVertex> _vertices = new(StringComparer.Ordinal);
        // the vertices in the order in which they got their first outgoing / incoming edge
        private readonly List<SpadesVertex> _withOut = new(), _withIn = new();

        /// <summary>Ordinal order of the k-mers.</summary>
        private static readonly Comparer<SpadesVertex> VertexByName = Comparer<SpadesVertex>.Create((a, b) => string.CompareOrdinal(a.Name, b.Name));

        private static int VertexIdOrMax(SpadesVertex v) => v.Id < 0 ? int.MaxValue : v.Id;

        private SpadesVertex Vertex(string kmer)
        {
            if (_vertices.TryGetValue(kmer, out var v)) return v;
            v = new SpadesVertex(kmer);
            _vertices.Add(kmer, v);
            string conjugate = ReverseComplement(kmer);
            if (string.Equals(conjugate, kmer, StringComparison.Ordinal))
            {
                v.Conj = v;
                return v;
            }

            var w = new SpadesVertex(conjugate) { Conj = v };
            _vertices.Add(conjugate, w);
            v.Conj = w;
            return v;
        }
    }
}
