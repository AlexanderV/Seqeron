namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    /// <summary>
    /// The <c>alignment::BWAReadMapper</c> of SPAdes 3.15.5 (<c>modules/alignment/bwa_index.cpp</c>, <c>bwa_sequence_mapper.hpp</c>): a <c>bwa mem</c> index of the sequences of the canonical edges of the graph (forward strands, in edge id
    /// order; the reverse complement strand is the second half of the BWA reference) and <c>BWAIndex::AlignSequence</c>: <c>mem_align1</c> (<see cref="BwaMemIndex.Align"/>) on the read, then
    /// <c>GetMappingPath</c>: the primary regions longer than k (for a read of at most k bases: covering more than half of it), each as one mapping range of k-mers on the edge (the conjugate edge for the reverse strand);
    /// a region that lies mostly in a vertex (<c>MostlyInVertex</c>) is dropped.
    /// <para>The tie-breaking hash of <c>mem_mark_primary_se</c> uses <c>lrand48()</c> of the process (<c>mem_align1</c>): <paramref name="random"/> is the shared generator of the run, one value per aligned read in the order the reads are mapped.</para>
    /// </summary>
    private sealed class SpadesBwaMapper
    {
        private readonly BwaMemIndex? _index;       // null: a graph without edges maps nothing
        private readonly SpadesDeGraph? _g;
        private readonly int[] _edges;
        private readonly BwaLrand48 _random;
        private readonly BwaMemOptions _options;
        private readonly bool _skipSecondary;      // skip_secondary_: false for AlignmentMode::PacBio / Ont2D

        public SpadesBwaMapper(SpadesDeGraph? g, BwaLrand48 random, BwaMemOptions? options = null, bool skipSecondary = true, IReadOnlyDictionary<string, int>? vertexPositions = null)
        {
            _skipSecondary = skipSecondary;
            _g = g;
            _random = random;
            _options = options ?? BwaMemOptions.Default;
            // BWAIndex: g.canonical_edges() (e <= conjugate(e)) in the order of the vertices' ids, then of their outgoing edges
            _edges = g == null ? Array.Empty<int>() : g.EdgeIds.Where(e => e <= g.Conj(e)).OrderBy(e => vertexPositions?.GetValueOrDefault(g.Start(e), int.MaxValue) ?? 0).ThenBy(e => e).ToArray();
            if (g == null || _edges.Length == 0) return;
            _index = new BwaMemIndex(_edges.Select(e => e.ToString(System.Globalization.CultureInfo.InvariantCulture)).ToList(), _edges.Select(g.Sequence).ToList());
        }

        /// <summary><c>MostlyInVertex</c>: the alignment [rb, re) of an edge of length <paramref name="edgeLength"/> lies mostly in the first or in the last vertex (k bases).</summary>
        private static bool MostlyInVertex(long rb, long re, long edgeLength, long k)
        {
            if (rb < k && 2 * k > re + rb) return true;
            return re > edgeLength && re + rb > 2 * edgeLength;
        }

        /// <summary><c>BWAIndex::AlignSequence</c> (+ <c>GetMappingPath</c> with <c>skip_secondary_</c>): the mapping of a sequence as (edge, read k-mer range, edge k-mer range) in region order.</summary>
        public List<(int edge, int initStart, int initEnd, int mapStart, int mapEnd)> AlignSequence(string seq, bool onlySimple = false)
            => AlignSequenceWithQuality(seq, onlySimple).Select(m => (m.edge, m.initStart, m.initEnd, m.mapStart, m.mapEnd)).ToList();

        /// <summary><see cref="AlignSequence"/> with the <c>MappingRange::quality</c> of each region (score per aligned read base).</summary>
        public List<(int edge, int initStart, int initEnd, int mapStart, int mapEnd, double quality)> AlignSequenceWithQuality(string seq, bool onlySimple = false)
        {
            var result = new List<(int edge, int initStart, int initEnd, int mapStart, int mapEnd, double quality)>();
            if (_index == null || _g == null) return result;
            var regions = _index.Align(seq, _options, _random.Next());
            int k = _g.K;
            bool isShort = seq.Length <= k;
            foreach (var a in regions)
            {
                if (_skipSecondary && a.Secondary >= 0) continue;
                long qLen = a.QueryEnd - a.QueryBegin, rLen = a.ReferenceEnd - a.ReferenceBegin;
                if (isShort)
                {
                    if (qLen * 2 <= seq.Length) continue;
                    if (rLen * 2 <= seq.Length) continue;
                }
                else
                {
                    if (qLen <= k) continue;
                    if (rLen <= k) continue;
                }

                var (rid, pos, rev) = _index.Locate(a);
                int edge = _edges[rid];
                int edgeLength = _g.Length(edge);
                long initialEnd, mappingEnd;
                if (isShort)
                {
                    initialEnd = a.QueryBegin + 1;
                    mappingEnd = pos + 1;
                    if (mappingEnd > edgeLength) continue;
                }
                else
                {
                    initialEnd = a.QueryEnd - k;
                    mappingEnd = pos + rLen - k;
                }

                if (MostlyInVertex(pos, pos + rLen, edgeLength, k)) continue;
                if (!rev)
                {
                    result.Add((edge, a.QueryBegin, (int)initialEnd, (int)pos, (int)mappingEnd, (double)a.Score / (a.QueryEnd - a.QueryBegin)));
                }
                else
                {
                    // Range(pos, mapping_end).Invert(edge length)
                    result.Add((_g.Conj(edge), a.QueryBegin, (int)initialEnd, edgeLength - (int)mappingEnd, edgeLength - (int)pos, (double)a.Score / (a.QueryEnd - a.QueryBegin)));
                }

                if (onlySimple && result.Count > 1) return new List<(int, int, int, int, int, double)>();
            }

            return result;
        }
    }
}
