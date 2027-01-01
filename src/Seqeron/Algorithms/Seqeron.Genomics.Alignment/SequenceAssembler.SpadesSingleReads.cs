using static Seqeron.Genomics.Alignment.SequenceAssembler.PeCore;
using static Seqeron.Genomics.Alignment.SequenceAssembler.PeExtend;

namespace Seqeron.Genomics.Alignment;

/// <summary>A distinct path of the single reads on the final graph (<c>PathStorage</c> entry of <c>LongReadMapper</c>).</summary>
/// <param name="Edges">Edge ids of <see cref="SpadesGraphEdge"/>.</param>
/// <param name="Weight">Number of reads with this path.</param>
public sealed record SpadesReadPath(IReadOnlyList<int> Edges, int Weight);

/// <summary>The single-read library (<c>spades.py -s</c> without a paired-end library) after <c>PairInfoCount</c>: the read paths and the library data PathExtend reads.</summary>
/// <param name="Paths">Distinct read paths, ordered by their edge ids.</param>
/// <param name="TotalNucleotides">Sum of the read lengths.</param>
/// <param name="ReadLength">Longest read.</param>
public sealed record SpadesSingleReadLibrary(IReadOnlyList<SpadesReadPath> Paths, long TotalNucleotides, int ReadLength)
{
    /// <summary>False when the reads were not mapped: the metagenomic pipelines (<c>--meta</c>, <c>--metaplasmid</c>, <c>--metaviral</c>; not <c>--rnaviral</c>) do not use single reads
    /// (<c>pair_info_count.cpp</c> <c>ShouldObtainSingleReadsPaths</c>: "Single reads are not used in metagenomic mode"), so the library has no paths and no extender; its bases still count in the dataset.</summary>
    public bool Mapped { get; init; } = true;

    /// <summary><c>SSCoverageContainer</c> of the library when it is the first library of an <c>--rna</c> dataset without paired libraries; null otherwise.</summary>
    public IReadOnlyDictionary<int, double>? StrandCoverage { get; init; }
}

public static partial class SequenceAssembler
{
    /// <summary>
    /// The unpaired reads (in no pair of a library), per paired library: the reads of <see cref="SpadesPairedLibrary.SingleReadIndices"/> belong to that library; the remaining ones belong to the first
    /// paired-end library (<c>spades.py -1 -2 -s</c> writes the <c>-s</c> file as the <c>single reads</c> of the paired-end library). Without a paired-end library they are the separate
    /// single-read library of <c>spades.py -s</c> (<c>Single</c>).
    /// </summary>
    private static (IReadOnlyList<List<string>> PerLibrary, IReadOnlyList<string> Single) SpadesUnpairedReads(IReadOnlyList<string> folded, IReadOnlyList<SpadesPairedLibrary> libraries,
        bool mergedOfSingleLibraries = true)
    {
        var perLibrary = libraries.Select(_ => new List<string>()).ToList();
        if (libraries.Count == 0) return (perLibrary, folded);
        var used = new bool[folded.Count];
        for (int li = 0; li < libraries.Count; li++)
        {
            var library = libraries[li];
            if (library.Type == SpadesLibraryType.SingleReads)
            {
                // the reads of an --s<i> library are listed only
            }
            else if (library.Pairs == null)
            {
                for (int i = 0; i + 1 < folded.Count; i += 2) used[i] = used[i + 1] = true;
            }
            else
            {
                foreach (var (a, b) in library.Pairs) used[a] = used[b] = true;
            }

            foreach (int i in library.SingleReadIndices ?? Array.Empty<int>())
            {
                if (i < 0 || i >= folded.Count)
                    throw new ArgumentOutOfRangeException(nameof(libraries), "A single-read index refers to a read that does not exist.");
                used[i] = true;
                perLibrary[li].Add(folded[i]);
            }

            // merged reads are neither mates nor single reads (the mismatch corrector does not read them either); in an --s<i> library they are mapped with its
            // single reads (single_binary_readers, including_paired_and_merged)
            foreach (int i in library.MergedReadIndices ?? Array.Empty<int>())
            {
                if (i < 0 || i >= folded.Count) continue;
                used[i] = true;
                if (mergedOfSingleLibraries && library.Type == SpadesLibraryType.SingleReads) perLibrary[li].Add(folded[i]);
            }
        }

        var rest = folded.Where((_, i) => !used[i]).ToList();
        int first = libraries.TakeWhile(l => l.Type != SpadesLibraryType.PairedEnd).Count();
        if (first == libraries.Count || libraries.Any(l => l.SeparateSingleReadLibrary)) return (perLibrary, rest);
        perLibrary[first].AddRange(rest);
        return (perLibrary, Array.Empty<string>());
    }

    private sealed partial class SpadesGraph
    {
        /// <summary>
        /// <c>PairInfoCount::ProcessSingleReads</c> of a single-read library: every read is mapped by <c>BasicSequenceMapper</c> and its path is <c>ReadPathFinder::FindReadPath</c>
        /// (<c>long_read_mapper.cpp</c>): consecutive equal edges are merged, gaps between non-adjacent edges are closed by the first path of at most 70 bases, and a read whose path stays
        /// disconnected is dropped. Equal paths are one entry whose weight is the number of reads.
        /// </summary>
        public SpadesSingleReadLibrary MapSingleReads(IReadOnlyList<string> reads, SpadesBwaMapper? bwa = null)
        {
            long total = reads.Sum(r => (long)r.Length);
            int longest = reads.Count == 0 ? 0 : reads.Max(r => r.Length);
            var edges = PairInfoEdges();
            if (edges.Count == 0) return new SpadesSingleReadLibrary(Array.Empty<SpadesReadPath>(), total, longest);
            int k1 = _k + 1;
            var index = BuildEdgeIndex();
            NormalizeKmerMap();
            var deGraph = new SpadesDeGraph(edges);
            var storage = new Dictionary<string, (List<int> Edges, int Weight)>(StringComparer.Ordinal);
            var closures = new Dictionary<(string, string), List<int>>();
            foreach (string read in reads)
            {
                var path = new List<int>();
                bool contiguous = true;
                int previous = -1;
                foreach (var m in bwa == null ? MapSequence(read, k1, index) : bwa.AlignSequence(read))       // ChooseProperMapper: BWA-mem for --mp libraries
                {
                    if (m.edge == previous) continue;
                    previous = m.edge;
                    if (path.Count > 0 && deGraph.End(path[^1]) != deGraph.Start(m.edge))
                    {
                        var key = (deGraph.End(path[^1]), deGraph.Start(m.edge));
                        if (!closures.TryGetValue(key, out var closure)) closures[key] = closure = TryCloseGap(deGraph, key.Item1, key.Item2);
                        if (closure.Count == 0) contiguous = false;
                        path.AddRange(closure);
                    }

                    path.Add(m.edge);
                }

                if (!contiguous || path.Count == 0) continue;
                string id = string.Join(',', path);
                storage[id] = storage.TryGetValue(id, out var entry) ? (entry.Edges, entry.Weight + 1) : (path, 1);
            }

            var paths = storage.Values.ToList();
            paths.Sort(static (a, b) =>
            {
                for (int i = 0; i < a.Edges.Count && i < b.Edges.Count; i++)
                    if (a.Edges[i] != b.Edges[i]) return a.Edges[i].CompareTo(b.Edges[i]);
                return a.Edges.Count.CompareTo(b.Edges.Count);
            });
            return new SpadesSingleReadLibrary(paths.Select(p => new SpadesReadPath(p.Edges, p.Weight)).ToList(), total, longest);
        }
    }

    /// <summary>
    /// The single-read part of the PathExtend stage (ablab/spades v3.15.5 <c>modules/path_extend/{extension_chooser.hpp,pipeline/{launcher,extenders_logic}.cpp}</c>):
    /// <c>PathExtendLauncher::FillPathContainer</c> (read paths of at least two edges, with their weight, and their conjugates) and <c>LongReadsExtensionChooser</c>.
    /// </summary>
    internal static class PeSingle
    {
        public static PeCoverMap BuildCoverageMap(PeGraph g, SpadesSingleReadLibrary library)
        {
            var container = new PeContainer();
            foreach (var read in library.Paths)
            {
                if (read.Edges.Count <= 1) continue;
                var (p, c) = container.Create(g, read.Edges);
                p.Weight = c.Weight = read.Weight;
            }

            var map = new PeCoverMap();
            map.AddPaths(container, false);
            return map;
        }

        /// <summary><c>LongReadsExtensionChooser</c>: an outgoing edge is supported by the read paths that continue the path through it after matching the whole path backwards and that contain a unique edge
        /// before the branch; the best edge wins when its weight exceeds <c>weight_priority</c> times the second.</summary>
        internal sealed class LongReadsChooser : IExtensionChooser
        {
            private readonly PeGraph _g;
            private readonly PeCoverMap _cov;
            private readonly SpadesLongReadsOptions _o;
            private readonly PeLong.UniqueEdgeAnalyzer _unique;

            public LongReadsChooser(PeGraph g, PeCoverMap cov, SpadesLongReadsOptions options, long maxRepeatLength, bool unevenDepth)
            {
                _g = g; _cov = cov; _o = options;
                _unique = new PeLong.UniqueEdgeAnalyzer(g, cov, options.Filtering, options.UniqueEdgePriority, maxRepeatLength, unevenDepth);
            }

            public bool WeightCounterBased => false;

            private bool UniqueBackPath(PePath path, int pos)
            {
                for (int i = pos; i >= 0; i--)
                    if (_unique.IsUnique(path.At(i)) && _g.Length(path.At(i)) >= _o.MinSignificantOverlap) return true;
                return false;
            }

            public List<(int Edge, int Distance)> Filter(PePath path, List<(int Edge, int Distance)> edges)
            {
                if (edges.Count == 0) return edges;
                var weights = new SortedDictionary<int, double>();
                foreach (var (e, _) in edges) weights.TryAdd(e, 0.0);
                var filtered = new HashSet<int>();
                foreach (var support in _cov.Covering(path.Back))
                {
                    foreach (int pos in support.FindAll(path.Back))
                    {
                        if (pos >= support.Size - 1 || PeLong.FirstNotEqualPosition(path, path.Size - 1, support, pos) != -1) continue;
                        if (!UniqueBackPath(support, pos)) continue;
                        int next = support.At(pos + 1);
                        weights[next] = weights.GetValueOrDefault(next) + support.Weight;
                        filtered.Add(next);
                    }
                }

                var sorted = weights.ToList();
                sorted.Sort(static (a, b) => b.Value.CompareTo(a.Value));
                if (sorted.Count == 0 || sorted[0].Value < _o.Filtering)
                {
                    filtered.Clear();
                }
                else if (sorted.Count > 1)
                {
                    if (sorted[0].Value > _o.WeightPriority * sorted[1].Value)
                    {
                        filtered.Clear();
                        filtered.Add(sorted[0].Key);
                    }
                    else
                    {
                        foreach (var (edge, weight) in sorted)
                            if (weight * _o.WeightPriority < sorted[0].Value) filtered.Remove(edge);
                    }
                }

                return edges.Where(x => filtered.Contains(x.Edge)).ToList();
            }
        }
    }
}
