using System.Buffers.Binary;

namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    #region SPAdes edge index kept attached to the graph (KmerFreeEdgeIndex + EdgeInfoUpdater)

    private sealed partial class SpadesGraph
    {
        /// <summary>
        /// The edge index as <c>spades-core</c> holds it from <c>MismatchCorrection</c> on: <c>GraphPack::EnsureBasicMapping</c> refills it once before the correction and never again while it stays attached, so
        /// every later mapping (pair counting, single and long reads, the strand-specific splitter) sees the index as the graph events left it. Null while no correction has changed the graph (then a refill
        /// gives the same index) and after a stage detached it.
        /// </summary>
        private SpadesAttachedEdgeIndex? _edgeIndex;

        /// <summary><c>index.Detach()</c> (and <c>clear()</c>): the next mapping refills the index from the graph.</summary>
        private void DetachEdgeIndex() => _edgeIndex = null;

        /// <summary><c>EnsureIndex</c> before the first graph change of the mismatch correction.</summary>
        private void AttachEdgeIndex()
        {
            if (_edgeIndex == null && _k + 1 <= 128) _edgeIndex = new SpadesAttachedEdgeIndex(this);        // SPAdes has k <= 127
        }

        /// <summary>
        /// <c>EdgeIndex</c> (<c>KmerFreeEdgeIndex</c>): one <c>boomphf::mphf</c> over the canonical (k+1)-mers of all edges <b>with multiplicity</b> (a key that occurs twice falls through every level and is
        /// answered NOT_FOUND), one slot per key holding (edge, offset), empty, or removed for good. A (k+1)-mer that was not in the graph at the refill (a corrected one) hashes to the slot of some other key:
        /// it is stored only when that slot is free at that moment, so most corrected (k+1)-mers are not found by the later mappings.
        /// </summary>
        private sealed class SpadesAttachedEdgeIndex
        {
            private const int Empty = -1, Removed = -2;

            private readonly SpadesGraph _g;
            private readonly List<(ulong Size, Dictionary<ulong, int> Slots)> _levels = new();
            private readonly Dictionary<(ulong, ulong), int> _final = new();
            private readonly int[] _edge;
            private readonly int[] _offset;
            private Dictionary<ReadOnlyMemory<char>, (int edge, int offset)>? _snapshot;

            public SpadesAttachedEdgeIndex(SpadesGraph g)
            {
                _g = g;
                int k1 = g._k + 1;
                var keys = new List<string>();
                var positions = new List<(int Edge, int Offset)>();
                foreach (int e in g.EdgeIds)
                {
                    string s = g._edges[e].Seq;
                    for (int off = 0; off + k1 <= s.Length; off++)
                    {
                        string w = s.Substring(off, k1);
                        if (string.CompareOrdinal(w, ReverseComplement(w)) > 0) continue;        // StoringTypeFilter<InvertableStoring>: minimal k-mers only
                        keys.Add(w);
                        positions.Add((e, off));
                    }
                }

                var hashes = new (ulong High, ulong Low)[keys.Count];
                for (int i = 0; i < keys.Count; i++) hashes[i] = Hash(keys[i]);
                var placed = SpadesKmerIndexOrder.MphfPositions(hashes);
                int levels = 0;
                foreach (var p in placed)
                    if (p.Level < SpadesKmerIndexOrder.MphfLevels) levels = Math.Max(levels, p.Level + 1);
                for (int level = 0; level < levels; level++)
                    _levels.Add((SpadesKmerIndexOrder.MphfLevelSize(keys.Count, level), new Dictionary<ulong, int>()));

                _edge = new int[keys.Count];
                _offset = new int[keys.Count];
                Array.Fill(_edge, Empty);
                // the keys left after all levels: the final hash, where a key inserted twice is set to NOT_FOUND
                var repeated = new HashSet<(ulong, ulong)>();
                for (int i = 0; i < keys.Count; i++)
                {
                    var (level, bit) = placed[i];
                    if (level < SpadesKmerIndexOrder.MphfLevels) _levels[level].Slots[bit] = i;
                    else if (!_final.TryAdd(hashes[i], i)) repeated.Add(hashes[i]);
                }

                foreach (var h in repeated) _final.Remove(h);
                for (int i = 0; i < keys.Count; i++)        // UpdateAll: PutInIndex of every minimal k-mer
                    Put(keys[i], positions[i].Edge, positions[i].Offset);
            }

            private static (ulong High, ulong Low) Hash(string kmer)
            {
                var words = SpadesKmerIndexOrder.Words(kmer);
                Span<byte> bytes = stackalloc byte[words.Length * 8];
                for (int i = 0; i < words.Length; i++) BinaryPrimitives.WriteUInt64LittleEndian(bytes[(i * 8)..], words[i]);
                return SpadesKmerIndexOrder.Xxh3_128(bytes);
            }

            /// <summary><c>mphf::lookup</c> of a canonical k-mer: the slot of the first level whose bit is set, else the final hash; -1 = NOT_FOUND.</summary>
            private int Lookup(string canonical)
            {
                var (high, low) = Hash(canonical);
                ulong s0 = high, s1 = low;
                for (int level = 0; level < _levels.Count; level++)
                {
                    ulong hash = level switch { 0 => high, 1 => low, _ => SpadesKmerIndexOrder.XorshiftNext(ref s0, ref s1) };
                    var (size, slots) = _levels[level];
                    if (slots.TryGetValue(Math.BigMul(hash, size, out _), out int slot)) return slot;
                }

                return _final.TryGetValue((high, low), out int f) ? f : -1;
            }

            /// <summary><c>contains</c>: the slot holds a position whose nucleotides are the k-mer.</summary>
            private bool Holds(int slot, string canonical)
                => _edge[slot] >= 0 && _g._edges[_edge[slot]].Seq.AsSpan(_offset[slot], canonical.Length).SequenceEqual(canonical);

            private void Put(string canonical, int edge, int offset)
            {
                int slot = Lookup(canonical);
                if (slot < 0 || _edge[slot] == Removed) return;
                if (_edge[slot] == Empty)
                {
                    _edge[slot] = edge;
                    _offset[slot] = offset;
                }
                else if (Holds(slot, canonical))
                {
                    _edge[slot] = Removed;
                }
            }

            /// <summary><c>HandleAdd</c>: <c>PutInIndex</c> of the minimal k-mers of the edge.</summary>
            public void HandleAdd(int e)
            {
                _snapshot = null;
                int k1 = _g._k + 1;
                string s = _g._edges[e].Seq;
                for (int off = 0; off + k1 <= s.Length; off++)
                {
                    string w = s.Substring(off, k1);
                    if (string.CompareOrdinal(w, ReverseComplement(w)) <= 0) Put(w, e, off);
                }
            }

            /// <summary><c>HandleDelete</c>: every k-mer of the edge whose entry (seen from that strand) points to the edge is cleared.</summary>
            public void HandleDelete(int e)
            {
                _snapshot = null;
                int k1 = _g._k + 1;
                string s = _g._edges[e].Seq;
                for (int off = 0; off + k1 <= s.Length; off++)
                {
                    string w = s.Substring(off, k1);
                    string rc = ReverseComplement(w);
                    bool minimal = string.CompareOrdinal(w, rc) <= 0;
                    string canonical = minimal ? w : rc;
                    int slot = Lookup(canonical);
                    if (slot < 0 || !Holds(slot, canonical)) continue;
                    int owner = minimal ? _edge[slot] : _g._edges[_edge[slot]].Conj;
                    if (owner == e) _edge[slot] = Empty;
                }
            }

            /// <summary>What <c>EdgeIndex::get</c> answers for every k-mer of both strands.</summary>
            public Dictionary<ReadOnlyMemory<char>, (int edge, int offset)> Snapshot()
            {
                if (_snapshot != null) return _snapshot;
                int k1 = _g._k + 1;
                var index = new Dictionary<ReadOnlyMemory<char>, (int edge, int offset)>(SpadesKmerSliceComparer.Instance);
                for (int slot = 0; slot < _edge.Length; slot++)
                {
                    if (_edge[slot] < 0) continue;
                    var d = _g._edges[_edge[slot]];
                    index[d.Seq.AsMemory(_offset[slot], k1)] = (_edge[slot], _offset[slot]);
                    int mirrored = d.Seq.Length - k1 - _offset[slot];
                    index.TryAdd(_g._edges[d.Conj].Seq.AsMemory(mirrored, k1), (d.Conj, mirrored));        // the reverse complement
                }

                return _snapshot = index;
            }
        }
    }

    #endregion
}
