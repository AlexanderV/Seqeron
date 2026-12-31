using System.Globalization;
using System.Text;
using static Seqeron.Genomics.Alignment.SequenceAssembler.PeCore;

namespace Seqeron.Genomics.Alignment;

// The HMM stage of spades.py --corona / --custom-hmms / --bio, ablab/spades v3.15.5 (read as text): projects/spades/domain_matcher.cpp (DomainMatcher::MatchDomains),
// domain_graph_construction.cpp (vertices, strong edges from the scaffolds, weak edges from short graph paths) and domain_graph.cpp (orderings, gene_clusters.fasta,
// hmm_statistics.txt, domain_graph.dot, bgc_in_gfa/*.gfa through io/graph/gfa_writer.cpp GFAComponentWriter).

public static partial class SequenceAssembler
{
    #region SPAdes HMM stage

    /// <summary>
    /// <c>spades.py --custom-hmms</c> (any mode) and <c>--corona</c> (<paramref name="mode"/> = <see cref="SpadesAssemblyMode.RnaViral"/> with the coronaSPAdes models):
    /// the assembly of <paramref name="mode"/> followed by the <c>DomainGraphConstruction</c> stage over its final paths (for <c>--metaplasmid</c> / <c>--metaviral</c> the
    /// paths of the last coverage cut-off).
    /// </summary>
    /// <param name="reads">The reads (see <see cref="AssembleDeBruijnSpadesPathExtend"/>).</param>
    /// <param name="libraries">The paired libraries.</param>
    /// <param name="matcher">The profile search (<c>Plan7SpadesDomainMatcher</c>).</param>
    /// <param name="kSizes">k list; <c>null</c> = <c>-k auto</c> of the mode.</param>
    /// <param name="mode">The assembly mode.</param>
    /// <param name="domainOptions"><c>hmm_match</c> values; <c>null</c> = <see cref="SpadesDomainOptions.Default"/>.</param>
    /// <param name="careful"><c>--careful</c>.</param>
    /// <param name="coverageCutoff"><c>--cov-cutoff</c>.</param>
    /// <param name="contigLibraries">Long-read and contig libraries.</param>
    /// <param name="mismatchCorrection"><c>--mismatch-correction</c>: the mismatch corrector (<see cref="CorrectSpadesContigMismatches"/>) on contigs and scaffolds; <c>null</c> = as <paramref name="careful"/>.
    /// The domain search runs before it (<c>spades-core</c>), so <see cref="SpadesHmmAssembly.Domains"/> (gene clusters, matches, statistics, graph) is that of the uncorrected assembly, as in <c>spades.py</c>.</param>
    /// <param name="outputFiles">Also return the files of the output directory (<see cref="SpadesHmmAssembly.Files"/>).</param>
    /// <param name="assemblyGraph"><c>--assembly-graph</c>: the text of a GFA file (see <see cref="AssembleDeBruijnSpadesMetaPlasmid"/>).</param>
    /// <param name="options">Construction and simplification options; <c>null</c> = the values of the mode (start from <see cref="SpadesSimplificationOptions.ForMode"/>).</param>
    /// <exception cref="ArgumentException"><c>--careful</c> / <c>--mismatch-correction</c> in a mode that <c>spades.py</c> refuses them in (isolate, metagenomic, RNA).</exception>
    public static SpadesHmmAssembly AssembleDeBruijnSpadesHmm(
        IReadOnlyList<string> reads, IReadOnlyList<SpadesPairedLibrary> libraries, ISpadesDomainMatcher matcher, IReadOnlyList<int>? kSizes = null,
        SpadesAssemblyMode mode = SpadesAssemblyMode.Default, SpadesDomainOptions? domainOptions = null, bool careful = false,
        SpadesCoverageCutoff? coverageCutoff = null, IReadOnlyList<SpadesContigLibrary>? contigLibraries = null, bool? mismatchCorrection = null, bool outputFiles = false,
        string? assemblyGraph = null, SpadesSimplificationOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentNullException.ThrowIfNull(libraries);
        ArgumentNullException.ThrowIfNull(matcher);
        bool correct = mismatchCorrection ?? careful;
        if (correct && mode is SpadesAssemblyMode.Isolate or SpadesAssemblyMode.Meta or SpadesAssemblyMode.MetaPlasmid or SpadesAssemblyMode.MetaViral or SpadesAssemblyMode.RnaViral or SpadesAssemblyMode.Rna)
            throw new ArgumentException("spades.py: you cannot specify --careful or --mismatch-correction in isolate, metagenomic or RNA mode.", nameof(mismatchCorrection));
        var assembly = SpadesPathExtendAssembly(reads, kSizes, libraries, null, null, careful, options, null, null, null, mode, coverageCutoff, false, contigLibraries, assemblyGraph);
        var domains = AnalyzeSpadesDomains(assembly, matcher, domainOptions);       // spades-core: before the corrector of spades.py
        // no k stage ran (every k >= the read length): no files; a graph emptied by ChromosomeRemoval still has its (empty) files
        var files = outputFiles && !assembly.Distances.PairInfo.NoStageRan
            ? SpadesHmmOutput(SpadesOutput(assembly, mode, correct, reads, libraries), domains)
            : null;
        if (correct)
            assembly = assembly with { Scaffolds = CorrectSpadesPaths(assembly.Scaffolds, reads, libraries), Contigs = CorrectSpadesPaths(assembly.Contigs, reads, libraries) };
        return new SpadesHmmAssembly(assembly, domains) { Files = files };
    }

    /// <summary>The output directory of <c>spades.py</c> in the HMM modes (<c>get_output_files</c>: <c>secondary_contigs_name</c> ..., <c>result_gene_clusters_filename = scaffolds.fasta</c>).</summary>
    private static SpadesOutputFiles SpadesHmmOutput(SpadesOutputFiles assembly, SpadesDomainAnalysis domains)
    {
        var files = new SortedDictionary<string, string>(StringComparer.Ordinal);
        foreach (var (name, content) in assembly.Files)
            files[name is "contigs.fasta" or "scaffolds.fasta" or "scaffolds.paths" ? "raw_" + name : name] = content;
        files["scaffolds.fasta"] = domains.GeneClustersFasta();
        files["hmm_statistics.txt"] = domains.HmmStatistics;
        files["domain_graph.dot"] = domains.DomainGraphDot;
        foreach (var cluster in domains.GeneClusters)
            files[string.Create(CultureInfo.InvariantCulture, $"bgc_in_gfa/{cluster.Cluster}_{cluster.Candidate}.gfa")] = cluster.Gfa;
        return assembly with { Files = files };
    }

    /// <summary><c>correction_stage.py</c>: <c>contigs.fasta</c> and <c>scaffolds.fasta</c> are each corrected against all reads; names, order and coverage stay.</summary>
    private static IReadOnlyList<SpadesPathExtendPath> CorrectSpadesPaths(IReadOnlyList<SpadesPathExtendPath> paths, IReadOnlyList<string> reads, IReadOnlyList<SpadesPairedLibrary> libraries)
    {
        if (paths.Count == 0) return paths;
        var corrected = CorrectSpadesContigMismatches(paths.Select(p => p.Sequence).ToList(), reads, libraries);
        return paths.Select((p, i) => p with { Sequence = corrected[i] }).ToList();
    }

    /// <summary>The <c>DomainGraphConstruction</c> stage over the final paths of an assembly made by this port.</summary>
    /// <param name="assembly">A result of <see cref="ExtendSpadesPaths"/> / <see cref="AssembleDeBruijnSpadesPathExtend"/> with repeat resolution.</param>
    /// <param name="matcher">The profile search.</param>
    /// <param name="options"><c>hmm_match</c> values; <c>null</c> = <see cref="SpadesDomainOptions.Default"/>.</param>
    public static SpadesDomainAnalysis AnalyzeSpadesDomains(SpadesPathExtendResult assembly, ISpadesDomainMatcher matcher, SpadesDomainOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(assembly);
        ArgumentNullException.ThrowIfNull(matcher);
        options ??= SpadesDomainOptions.Default;
        if (options.ComponentSizePart < 1) throw new ArgumentOutOfRangeException(nameof(options), "component_size_part must be positive.");
        if (assembly.DomainPaths is not { } state)
        {
            // no exSPAnder paths: nothing is matched
            return new SpadesDomainAnalysis(Array.Empty<SpadesDomainMatch>(), Array.Empty<SpadesGeneCluster>(), "\n", "digraph domain_graph {\n}");
        }

        var matches = MatchSpadesDomains(state.Graph, state.Paths, matcher);
        var graph = new SpadesDomainGraph(state.Graph, state.Paths, options);
        graph.Construct(matches);
        var (clusters, statistics) = graph.FindDomainOrderings();
        return new SpadesDomainAnalysis(matches, clusters, statistics, graph.ExportToDot());
    }

    /// <summary><c>aa::translate</c>: the standard code, <c>X</c> for stop codons, every non-ACGT base read as A.</summary>
    internal static string SpadesTranslate(string sequence, int shift)
    {
        const string codes = "ACDEFGHIKLMNPQRSTVWYX";
        ReadOnlySpan<byte> table =
        [
            8, 11, 8, 11, 16, 16, 16, 16, 14, 15, 14, 15, 7, 7, 10, 7,
            13, 6, 13, 6, 12, 12, 12, 12, 14, 14, 14, 14, 9, 9, 9, 9,
            3, 2, 3, 2, 0, 0, 0, 0, 5, 5, 5, 5, 17, 17, 17, 17,
            20, 19, 20, 19, 15, 15, 15, 15, 20, 1, 18, 1, 9, 4, 9, 4,
        ];
        static int Nt(char c) => c switch { 'C' => 1, 'G' => 2, 'T' => 3, _ => 0 };
        int n = Math.Max(0, (sequence.Length - shift) / 3);
        var sb = new StringBuilder(n);
        for (int i = 0; i < n; i++)
        {
            int p = shift + 3 * i;
            sb.Append(codes[table[(Nt(sequence[p]) << 4) | (Nt(sequence[p + 1]) << 2) | Nt(sequence[p + 2])]]);
        }

        return sb.ToString();
    }

    /// <summary>
    /// <c>DomainMatcher::MatchDomains</c>: every broken scaffold (both strands), model by model, in six frames for a protein model and as it is for a
    /// nucleotide model; <c>Z = 3 × broken scaffolds</c> for both.
    /// </summary>
    private static List<SpadesDomainMatch> MatchSpadesDomains(PeGraph g, PeContainer paths, ISpadesDomainMatcher matcher)
    {
        var broken = PeResolve.BreakScaffolds(g, paths, g.K);
        double z = 3.0 * broken.Count;
        var sequences = new List<(long Id, string Sequence, Lazy<string[]> Frames)>();
        foreach (var (p, c) in broken.Data)
        {
            if (p.Length <= 0) continue;
            foreach (var path in c.Length <= 0 ? new[] { p } : new[] { p, c })
            {
                string s = PeResolve.MakeSequence(g, path);
                sequences.Add((path.Id, s, new Lazy<string[]>(() => new[] { SpadesTranslate(s, 0), SpadesTranslate(s, 1), SpadesTranslate(s, 2) })));
            }
        }

        var result = new List<SpadesDomainMatch>();
        for (int m = 0; m < matcher.Models.Count; m++)
        {
            var model = matcher.Models[m];
            var search = matcher.BeginModel(m);
            int step = model.Nucleotide ? 1 : 3;
            foreach (var (id, sequence, frames) in sequences)
            {
                foreach (var hit in search.Match(model.Nucleotide ? new[] { sequence } : frames.Value, z))
                {
                    foreach (var d in hit.Domains)
                    {
                        if (d.HmmTo - d.HmmFrom < model.Length / 10) continue;        // fragmented hit
                        // the reference's coordinates: 1-based residue positions times 3 plus the frame (frame 0 for a nucleotide model)
                        int first = d.SequenceFrom * step + hit.Target, second = d.SequenceTo * step + hit.Target;
                        if (first > sequence.Length) continue;
                        int count = Math.Min(Math.Max(second - first, g.K + 1), sequence.Length - first);
                        result.Add(new SpadesDomainMatch(id.ToString(CultureInfo.InvariantCulture) + "_" + hit.Target.ToString(CultureInfo.InvariantCulture),
                            model.Name, model.Description, first, second, sequence.Substring(first, count), sequence));
                    }
                }
            }
        }

        return result;
    }

    /// <summary><c>BasicSequenceMapper</c> over the edges of the final graph: the (edge, mapped k+1-mer range) runs of a sequence.</summary>
    private sealed class SpadesDomainMapper
    {
        private readonly PeGraph _g;
        private readonly int _k1;
        private readonly Dictionary<string, (int Edge, int Offset)> _index = new(StringComparer.Ordinal);

        public SpadesDomainMapper(PeGraph g)
        {
            _g = g;
            _k1 = g.K + 1;
            foreach (int e in g.Edges)
            {
                string s = g.Sequence(e);
                for (int i = 0; i + _k1 <= s.Length; i++) _index[s.Substring(i, _k1)] = (e, i);
            }
        }

        public List<(int Edge, int MapStart, int MapEnd)> Map(string sequence)
        {
            var ranges = new List<(int Edge, int InitEnd, int MapStart, int MapEnd)>();
            var lookup = _index.GetAlternateLookup<ReadOnlySpan<char>>();

            bool Find(int pos)
            {
                if (!lookup.TryGetValue(sequence.AsSpan(pos, _k1), out var at)) return false;
                if (ranges.Count == 0 || ranges[^1].Edge != at.Edge || pos != ranges[^1].InitEnd || at.Offset + 1 < ranges[^1].MapEnd)
                    ranges.Add((at.Edge, pos + 1, at.Offset, at.Offset + 1));
                else
                    ranges[^1] = (at.Edge, pos + 1, ranges[^1].MapStart, at.Offset + 1);
                return true;
            }

            bool Thread(int pos)
            {
                var last = ranges[^1];
                char nucleotide = sequence[pos + _k1 - 1];
                if (last.MapEnd < _g.Length(last.Edge))
                {
                    if (_g.Sequence(last.Edge)[last.MapEnd + _k1 - 1] != nucleotide) return false;
                    ranges[^1] = (last.Edge, last.InitEnd + 1, last.MapStart, last.MapEnd + 1);
                    return true;
                }

                foreach (int next in _g.Outgoing(_g.End(last.Edge)))
                {
                    if (_g.Sequence(next)[_k1 - 1] != nucleotide) continue;
                    ranges.Add((next, pos + 1, 0, 1));
                    return true;
                }

                return false;
            }

            bool thread = false;
            for (int pos = 0; pos + _k1 <= sequence.Length; pos++)
            {
                if (!thread) { thread = Find(pos); continue; }
                if (!Thread(pos)) { Find(pos); thread = false; }
            }

            return ranges.Select(r => (r.Edge, r.MapStart, r.MapEnd)).ToList();
        }
    }

    private sealed class SpadesDomainVertex
    {
        public required List<(int Edge, int MapStart, int MapEnd)> Mapping;
        public required List<int> Edges;
        public required string Name, Model, Description;
        public long StartCoord, EndCoord;
        public long MaxVisited = 1, CurrentVisited;
        public bool Visited, WasStarted, NearContigEnd, NearContigStart, Deleted;
        public readonly List<SpadesDomainEdge> Out = new();
    }

    private sealed record SpadesDomainEdge(int From, int To, bool Strong, List<int> Edges, long Length);

    /// <summary><c>DomainGraphConstructor</c> + <c>nrps::DomainGraph</c>: vertex 2i is a domain, vertex 2i+1 its reverse complement.</summary>
    private sealed class SpadesDomainGraph
    {
        private const int NearEnd = 5000;

        private readonly PeGraph _g;
        private readonly PeContainer _paths;
        private readonly SpadesDomainOptions _options;
        private readonly List<SpadesDomainVertex> _v = new();
        private readonly List<SpadesDomainEdge> _edges = new();

        public SpadesDomainGraph(PeGraph g, PeContainer paths, SpadesDomainOptions options)
        {
            _g = g; _paths = paths; _options = options;
        }

        private static int Conj(int v) => v ^ 1;
        private IEnumerable<int> Vertices() => Enumerable.Range(0, _v.Count).Where(i => !_v[i].Deleted);
        private int IncomingCount(int v) => _v[Conj(v)].Out.Count;
        private bool HasStrongEdge(int v) => _v[v].Out.Any(e => e.Strong);
        private bool HasStrongIncomingEdge(int v) => _v[Conj(v)].Out.Any(e => e.Strong);
        private bool Connected(int a, int b) => _v[a].Out.Any(e => e.To == b);

        private void AddEdge(int from, int to, bool strong, List<int> edges, long length)
        {
            var edge = new SpadesDomainEdge(from, to, strong, edges, length);
            _v[from].Out.Add(edge);
            _edges.Add(edge);
            var rc = new SpadesDomainEdge(Conj(to), Conj(from), strong, edges.AsEnumerable().Reverse().Select(_g.Conj).ToList(), length);
            _v[Conj(to)].Out.Add(rc);
            _edges.Add(rc);
        }

        public void Construct(IReadOnlyList<SpadesDomainMatch> matches)
        {
            ConstructNodes(matches);
            ConstructStrongEdges();
            ConstructWeakEdges();
        }

        private void ConstructNodes(IReadOnlyList<SpadesDomainMatch> matches)
        {
            if (matches.Count == 0) return;
            var mapper = new SpadesDomainMapper(_g);
            int id = 1;
            foreach (var match in matches)
            {
                var mapping = mapper.Map(match.Sequence);
                if (mapping.Count == 0) continue;
                string name = match.Contig + "_" + id.ToString(CultureInfo.InvariantCulture);
                var vertex = new SpadesDomainVertex
                {
                    Mapping = mapping, Edges = mapping.Select(m => m.Edge).ToList(), Name = name, Model = match.Model, Description = match.Description,
                    StartCoord = mapping[0].MapStart, EndCoord = mapping[^1].MapEnd,
                };
                var rc = mapping.AsEnumerable().Reverse()
                    .Select(m => (Edge: _g.Conj(m.Edge), MapStart: _g.Length(m.Edge) - m.MapEnd, MapEnd: _g.Length(m.Edge) - m.MapStart)).ToList();
                var conjugate = new SpadesDomainVertex
                {
                    Mapping = rc, Edges = rc.Select(m => m.Edge).ToList(), Name = name + "_rc", Model = match.Model, Description = match.Description,
                    StartCoord = _g.Length(rc[0].Edge) - vertex.EndCoord, EndCoord = _g.Length(rc[^1].Edge) - vertex.StartCoord,
                };
                _v.Add(vertex);
                _v.Add(conjugate);
                id++;
            }

            if (!_options.SetCopyNumber) return;
            foreach (var v in _v) v.MaxVisited = IsInsideRepeat(v) ? 2 : 1;
        }

        private bool IsInsideRepeat(SpadesDomainVertex v)
        {
            if (v.Edges.Count > 1) return false;
            int e = v.Edges[0];
            return _g.InCount(_g.Start(e)) > 1 || _g.OutCount(_g.End(e)) > 1;
        }

        private void SetContigNearEnd(int v)
        {
            _v[v].NearContigEnd = true;
            _v[Conj(v)].NearContigStart = true;
        }

        private void ConstructStrongEdges()
        {
            var covering = new Dictionary<int, List<PePath>>();
            foreach (var (p, c) in _paths.Data)
            {
                foreach (var path in new[] { p, c })
                {
                    foreach (int e in path.Edges.Distinct())
                    {
                        if (!covering.TryGetValue(e, out var list)) covering[e] = list = new List<PePath>();
                        list.Add(path);
                    }
                }
            }

            var mappings = new SortedDictionary<long, SortedDictionary<(long, long), List<int>>>();
            var fromId = new Dictionary<long, PePath>();
            foreach (int current in Vertices().ToList())
            {
                var mapping = _v[current].Mapping;
                if (!covering.TryGetValue(mapping[0].Edge, out var paths)) continue;
                foreach (var path in paths.OrderBy(p => p.Id))
                {
                    fromId[path.Id] = path;
                    if (path.Conj != null) fromId[path.Conj.Id] = path.Conj;
                    int first = FindSubPath(path, mapping);
                    if (first < 0) continue;
                    int last = first + mapping.Count - 1;
                    long start = 0;
                    for (int i = 0; i < first; i++) start += _g.Length(path.At(i)) + path.Gaps[i].Value;
                    long end = start;
                    for (int i = first; i < last; i++) end += _g.Length(path.At(i)) + path.Gaps[i].Value;
                    start += mapping[0].MapStart;
                    end += mapping[^1].MapEnd;
                    if (!mappings.TryGetValue(path.Id, out var byCoordinates)) mappings[path.Id] = byCoordinates = new();
                    if (!byCoordinates.TryGetValue((start, end), out var list)) byCoordinates[(start, end)] = list = new List<int>();
                    list.Add(current);
                    if (end + NearEnd > path.Length) SetContigNearEnd(current);
                    if (start < NearEnd) SetContigNearEnd(Conj(current));
                }
            }

            var removed = new HashSet<int>();
            foreach (var (pathId, byCoordinates) in mappings)
            {
                var path = fromId[pathId];
                if (path.Conj != null && path.Id < path.Conj.Id) continue;        // IsCanonical
                (long Start, long End) prev = (-1, -1);
                int prevVertex = -1;
                foreach (var (coords, vertices) in byCoordinates)
                {
                    foreach (int vertex in vertices)
                    {
                        if (removed.Contains(vertex)) continue;
                        if (prev.Start == -1) { prev = coords; prevVertex = vertex; continue; }
                        if (prev.End > coords.Item1)        // intersecting mappings
                        {
                            removed.Add(Conj(vertex));
                            removed.Add(vertex);
                            if (IncomingCount(vertex) == 0 && _v[vertex].Out.Count == 0)
                                _v[vertex].Deleted = _v[Conj(vertex)].Deleted = true;
                            continue;
                        }

                        if (prev.End < coords.Item1 && coords.Item1 - prev.End < 20000 && !removed.Contains(vertex) && !removed.Contains(prevVertex)
                            && !Connected(prevVertex, vertex))
                            AddEdge(prevVertex, vertex, true, EdgesBetweenMappings(prev.End, coords.Item1, path), coords.Item1 - prev.End);
                        prev = coords;
                        prevVertex = vertex;
                    }
                }
            }
        }

        private static int FindSubPath(PePath path, List<(int Edge, int MapStart, int MapEnd)> domain)
        {
            for (int i = 0; i + domain.Count <= path.Size; i++)
            {
                int j = 0;
                while (j < domain.Count && path.At(i + j) == domain[j].Edge) j++;
                if (j == domain.Count) return i;
            }

            return -1;
        }

        private int IndexFromPosition(long position, PePath path)
        {
            int index = 0;
            for (; index < path.Size; index++)
                if (path.Length - path.LengthAt(index) + _g.Length(path.At(index)) > position) break;
            return index;
        }

        private List<int> EdgesBetweenMappings(long firstEnd, long secondStart, PePath path)
        {
            var answer = new List<int>();
            if (firstEnd < 0 || secondStart < 0) return answer;
            int a = IndexFromPosition(firstEnd, path), b = IndexFromPosition(secondStart, path);
            for (int i = a + 1; i < b; i++)
            {
                if (answer.Count != 0 && _g.End(answer[^1]) != _g.Start(path.At(i)))
                    answer.AddRange(PeResolve.LoopTraverser.BoundedDijkstraPath(_g, _g.End(answer[^1]), _g.Start(path.At(i)), 500, 30));
                answer.Add(path.At(i));
            }

            return answer;
        }

        private void ConstructWeakEdges()
        {
            var forbidden = new List<List<int>>();
            var seen = new HashSet<string>(StringComparer.Ordinal);
            foreach (int v in Vertices())
                if (seen.Add(string.Join(',', _v[v].Edges)))
                    forbidden.Add(_v[v].Edges);

            foreach (int v1 in Vertices().ToList())
            {
                if (HasStrongEdge(v1) || !_v[v1].NearContigEnd) continue;
                var dijkstra = new SpadesDistanceEstimation.Dijkstra(_g.G, 4000, 10000);
                dijkstra.Run(_g.End(_v[v1].Edges[^1]));
                foreach (int v2 in Vertices())
                {
                    if (dijkstra.Dist.ContainsKey(_g.Start(_v[v2].Edges[0])) && v1 != v2 && Conj(v1) != v2 && !Connected(v1, v2)
                        && !HasStrongIncomingEdge(v2) && _v[v2].NearContigStart)
                        ConnectWithWeakEdge(v1, v2, forbidden);
                }
            }
        }

        private void ConnectWithWeakEdge(int v1, int v2, List<List<int>> forbidden)
        {
            long lastMapping = _g.Length(_v[v1].Mapping[^1].Edge) - _v[v1].Mapping[^1].MapEnd;
            long firstMapping = _v[v2].Mapping[0].MapStart;
            if (5000 < lastMapping + firstMapping) return;
            string from = _g.End(_v[v1].Edges[^1]), to = _g.Start(_v[v2].Edges[0]);
            if (from == to)
            {
                AddEdge(v1, v2, false, new List<int>(), lastMapping + firstMapping);
                return;
            }

            long max = 4000 - lastMapping - firstMapping;
            if (max < 0) max = long.MaxValue / 2;        // size_t wrap-around in the reference
            var dijkstra = new SpadesDistanceEstimation.Dijkstra(_g.G, max, 3000);
            dijkstra.Run(from);

            // SetOfForbiddenEdgesPathChooser: shortest path that does not span a domain and whose coverage varies at most 50-fold
            List<int>? answer = null;
            long answerLength = 0;
            SpadesDistanceEstimation.ProcessPaths(_g.G, dijkstra, from, to, 0, max, path =>
            {
                foreach (var domain in forbidden)
                    if (domain.Count > 0 && path.Contains(domain[0]) && path.Contains(domain[^1]))
                        return;
                if (path.Count == 0) return;
                double min = double.MaxValue, best = 0;
                foreach (int e in path)
                {
                    min = Math.Min(min, _g.Coverage(e));
                    best = Math.Max(best, _g.Coverage(e));
                }

                if (XMath.Gr(best / min, 50.0)) return;
                long length = path.Sum(e => (long)_g.Length(e));
                if (answer == null || length < answerLength)
                {
                    answer = new List<int>(path);
                    answerLength = length;
                }
            });
            if (answer != null) AddEdge(v1, v2, false, answer, answerLength + lastMapping + firstMapping);
        }

        // ------------------------------------------------------------------ orderings

        private sealed class Arrangements
        {
            public int ComponentSize;
            public int StrongEdges, WeakEdges;
            public readonly List<List<int>> Orderings = new();
        }

        private SortedSet<int> Component(int start)
        {
            var seen = new SortedSet<int> { start };
            var stack = new Stack<int>();
            stack.Push(start);
            while (stack.Count > 0)
                foreach (var e in _v[stack.Pop()].Out)
                    if (seen.Add(e.To))
                        stack.Push(e.To);
            return seen;
        }

        private Arrangements FindAllPossibleArrangements(int v)
        {
            var component = Component(v);
            var result = new Arrangements { ComponentSize = component.Count };
            foreach (int u in component)
            {
                result.StrongEdges += _v[u].Out.Count(e => e.Strong);
                result.WeakEdges += _v[u].Out.Count(e => !e.Strong);
            }

            if (_options.SetCopyNumber) SetCopyNumber(component);
            foreach (int u in component) _v[u].Visited = _v[Conj(u)].Visited = true;
            FinalDfs(v, result.Orderings, component.Count / _options.ComponentSizePart);
            return result;
        }

        private void SetCopyNumber(SortedSet<int> component)
        {
            double baseCoverage = double.MaxValue;
            foreach (int v in component)
                foreach (int e in _v[v].Edges)
                    if (_g.Length(e) > 500)
                        baseCoverage = Math.Min(baseCoverage, _g.Coverage(e));
            if (baseCoverage == double.MaxValue) return;
            foreach (int v in component)
            {
                double low = _v[v].Edges.Min(_g.Coverage);
                _v[v].MaxVisited = Math.Max(1, (long)Math.Round(low / baseCoverage, MidpointRounding.AwayFromZero));
            }
        }

        // DomainGraph::FinalDFS without recursion; after the limits are hit the reference returns without popping "current", which is kept
        private void FinalDfs(int start, List<List<int>> answer, int acceptedSize)
        {
            var current = new List<int>();
            long iterations = 0;
            var stack = new Stack<(int Vertex, IEnumerator<SpadesDomainEdge> Edges, bool Strong, bool[] Extended)>();

            void Enter(int v)
            {
                iterations++;
                current.Add(v);
                _v[v].CurrentVisited++;
                if (answer.Count > 50 || iterations > 10_000_000) return;
                stack.Push((v, _v[v].Out.GetEnumerator(), HasStrongEdge(v), new bool[1]));
            }

            Enter(start);
            while (stack.Count > 0)
            {
                var (vertex, edges, strong, extended) = stack.Peek();
                if (edges.MoveNext())
                {
                    var edge = edges.Current;
                    if (strong ? !edge.Strong : _v[edge.To].CurrentVisited >= _v[edge.To].MaxVisited) continue;
                    extended[0] = true;
                    Enter(edge.To);
                    continue;
                }

                if (current.Count >= acceptedSize && !extended[0] && (current.Count == 1 || !_v[current[^1]].WasStarted))
                    answer.Add(new List<int>(current));
                _v[vertex].CurrentVisited--;
                current.RemoveAt(current.Count - 1);
                stack.Pop();
            }
        }

        public (List<SpadesGeneCluster> Clusters, string Statistics) FindDomainOrderings()
        {
            var statistics = new StringBuilder();
            var descriptions = new SortedDictionary<string, string>(StringComparer.Ordinal);
            var counts = new SortedDictionary<string, int>(StringComparer.Ordinal);
            foreach (int v in Vertices())
            {
                descriptions[_v[v].Model] = _v[v].Description;
                counts[_v[v].Model] = counts.GetValueOrDefault(_v[v].Model) + 1;
            }

            foreach (var (name, description) in descriptions) statistics.Append(name).Append(" - ").Append(description).Append('\n');
            foreach (var (name, count) in counts) statistics.Append("# ").Append(name).Append("-domains - ").Append(count).Append('\n');
            statistics.Append('\n');

            var starts = Vertices().Where(v => IncomingCount(v) == 0).ToList();
            var additional = _options.StartOnlyFromTips
                ? new List<int>()
                : Vertices().Where(v => !HasStrongIncomingEdge(v) && IncomingCount(v) > 0).ToList();

            var answer = new List<Arrangements>();
            foreach (int v in starts)
            {
                if (_v[v].WasStarted) continue;
                answer.Add(FindAllPossibleArrangements(v));
                _v[v].WasStarted = _v[Conj(v)].WasStarted = true;
            }

            foreach (int v in additional)
            {
                if (_v[v].Visited) continue;
                answer.Add(FindAllPossibleArrangements(v));
            }

            var clusters = new List<SpadesGeneCluster>();
            int component = 1, record = 1;
            foreach (var entry in answer.OrderByDescending(a => a.ComponentSize))
            {
                statistics.Append("BGC subgraph ").Append(component).Append('\n');
                statistics.Append("# domains in the component - ").Append(entry.ComponentSize).Append('\n')
                    .Append("# Strong/weak edges in the component - ").Append(entry.StrongEdges).Append('/').Append(entry.WeakEdges).Append('\n');
                int ordering = 1;
                foreach (var vertices in entry.Orderings)
                {
                    AppendArrangement(statistics, vertices, ordering);
                    var path = PathToSequence(vertices);
                    bool circular = path.Size > 0 && _g.Start(path.Front) == _g.End(path.Back);
                    statistics.Append("Edge order: \n").Append(PathString(path)).Append('\n').Append("Path is ").Append(circular ? "circular" : "linear").Append('\n');
                    string sequence = PeResolve.MakeSequence(_g, path);
                    clusters.Add(new SpadesGeneCluster(
                        string.Create(CultureInfo.InvariantCulture, $"NODE_{record++}_length_{sequence.Length}_cluster_{component}_candidate_{ordering}_domains_{vertices.Count}"),
                        sequence, component, ordering, vertices.Count) { Gfa = ComponentGfa(path) });
                    ordering++;
                }

                component++;
            }

            return (clusters, statistics.ToString());
        }

        private void AppendArrangement(StringBuilder s, List<int> candidate, int id)
        {
            s.Append("BGC candidate ").Append(id).Append('\n');
            bool nrps = false, pks = false;
            for (int i = 0; i < candidate.Count; i++)
            {
                if (i > 0) s.Append('-');
                string name = _v[candidate[i]].Model;
                switch (name)
                {
                    case "AMP": s.Append('A'); nrps = true; break;
                    case "CStart": s.Append('C'); nrps = true; break;
                    case "AT": s.Append("AT"); pks = true; break;
                    case "KR" or "KS": s.Append(name); pks = true; break;
                    default: s.Append(name); break;
                }
            }

            string type = "Custom";
            if (nrps && pks) type = "NRPS/PKS";
            else if (nrps) type = "NRPS";
            else if (pks) type = "PKS";
            s.Append('\n').Append("Predicted type: ").Append(type).Append('\n');
            s.Append("Domain coordinates:").Append('\n');
            long coordinate = 0;
            int back = -1;
            void Push(int e)
            {
                if (back == e) return;
                int gap = back >= 0 && _g.End(back) != _g.Start(e) ? 100 : 0;
                coordinate += _g.Length(e) + gap;
                back = e;
            }

            for (int i = 0; i < candidate.Count; i++)
            {
                var v = _v[candidate[i]];
                foreach (int e in v.Edges) Push(e);
                long sum = v.Edges.Sum(e => (long)_g.Length(e));
                s.Append(unchecked((ulong)(v.StartCoord + coordinate - sum)).ToString(CultureInfo.InvariantCulture)).Append(' ')
                    .Append(unchecked((ulong)(v.EndCoord + coordinate - _g.Length(back))).ToString(CultureInfo.InvariantCulture)).Append('\n');
                if (i == candidate.Count - 1) continue;
                var next = v.Out.FirstOrDefault(e => e.To == candidate[i + 1]);
                if (next == null) continue;
                foreach (int e in next.Edges) Push(e);
            }
        }

        // DomainGraph::PathToSequence. The reference calls LAGapAnalyzer::FixGap between non-adjacent edges but discards its return value and converts the
        // unchanged description (estimated distance -k), which is the default gap: consecutive edges are therefore always joined with a k-base overlap.
        private PePath PathToSequence(List<int> vertices)
        {
            var path = new PePath(_g);

            void Push(int e)
            {
                if (path.Empty || path.Back != e) path.PushBack(e);
            }

            for (int i = 0; i < vertices.Count; i++)
            {
                foreach (int e in _v[vertices[i]].Edges) Push(e);
                if (i == vertices.Count - 1) continue;
                var next = _v[vertices[i]].Out.FirstOrDefault(e => e.To == vertices[i + 1]);
                if (next == null) continue;
                foreach (int e in next.Edges) Push(e);
            }

            return path;
        }

        // DomainGraph::OutputComponent: GraphComponent::FromEdges(path edges, add_conjugate) written by GFAComponentWriter - edges by id, vertices by id
        private string ComponentGfa(PePath path)
        {
            var edges = new SortedSet<int>();
            for (int i = 0; i < path.Size; i++)
            {
                edges.Add(path.At(i));
                edges.Add(_g.Conj(path.At(i)));
            }

            string Id(int e) => (Math.Min(e, _g.Conj(e)) + SpadesPairHashing.IdBias).ToString(CultureInfo.InvariantCulture);
            string Oriented(int e) => Id(e) + (e <= _g.Conj(e) ? "\t+" : "\t-");

            var sb = new StringBuilder();
            foreach (int e in edges)
            {
                if (e > _g.Conj(e)) continue;
                long kmers = (long)Math.Round(_g.Coverage(e) * _g.Length(e));
                sb.Append("S\t").Append(Id(e)).Append('\t').Append(_g.Sequence(e)).Append("\tDP:f:").Append(((double)(float)_g.Coverage(e)).ToString("g6", CultureInfo.InvariantCulture))
                    .Append("\tKC:i:").Append(kmers.ToString(CultureInfo.InvariantCulture)).Append('\n');
            }

            var rank = new Dictionary<string, int>(StringComparer.Ordinal);
            foreach (string v in _g.Vertices()) rank[v] = rank.Count;
            var vertices = new SortedSet<(int Rank, string Vertex)>(edges.SelectMany(e => new[] { _g.Start(e), _g.End(e) }).Select(v => (rank[v], v)));
            foreach (var (position, v) in vertices)
            {
                if (position > rank[PeGraph.ConjVertex(v)]) continue;
                foreach (int incoming in _g.Incoming(v).Where(edges.Contains))
                    foreach (int outgoing in _g.Outgoing(v).Where(edges.Contains))
                        sb.Append("L\t").Append(Oriented(incoming)).Append('\t').Append(Oriented(outgoing)).Append('\t')
                            .Append(_g.K.ToString(CultureInfo.InvariantCulture)).Append("M\n");
            }

            return sb.ToString();
        }

        // PathWriter::ToPathString with the canonical edge ids
        private string PathString(PePath path)
        {
            string Name(int e)
            {
                int c = _g.Conj(e);
                return (Math.Min(e, c) + SpadesPairHashing.IdBias).ToString(CultureInfo.InvariantCulture) + (e <= c ? "+" : "-");
            }

            if (path.Empty) return "";
            var sb = new StringBuilder(Name(path.At(0)));
            for (int i = 1; i < path.Size; i++)
                sb.Append(_g.End(path.At(i - 1)) != _g.Start(path.At(i)) || path.Gaps[i].Value > 0 ? ";\n" : ",").Append(Name(path.At(i)));
            return sb.ToString();
        }

        public string ExportToDot()
        {
            var sb = new StringBuilder("digraph domain_graph {\n");
            foreach (int v in Vertices())
                sb.Append('"').Append(_v[v].Name).Append("\" [label=\"").Append(_v[v].Model).Append(' ').Append(_v[v].Name).Append(' ')
                    .Append(_v[v].MaxVisited).Append("\"];\n");
            foreach (var e in _edges)
                sb.Append('"').Append(_v[e.From].Name).Append("\" -> \"").Append(_v[e.To].Name).Append("\" [label=").Append(e.Length)
                    .Append(" style=").Append(e.Strong ? "bold" : "dotted").Append("];\n");
            return sb.Append('}').ToString();
        }
    }

    #endregion
}
