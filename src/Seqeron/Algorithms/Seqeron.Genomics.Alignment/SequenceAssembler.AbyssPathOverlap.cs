using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// Port of the path logic of ABySS <c>PathOverlap</c> (<c>PathOverlap/PathOverlap.cpp</c>, <c>Graph/ContigGraphAlgorithms.h</c>, <c>Graph/ContigGraph.h</c>, <c>Graph/AdjIO.h</c>, 2.3.7; R20c, F1940):
/// <see cref="AbyssPathOverlap"/> finds paths that overlap by whole contigs, and either reports them unchanged (<c>--overlap</c>), assembles unambiguously overlapping paths (<c>--assemble</c>) or
/// trims the overlapping contigs from the ends of the paths (<c>--trim</c>).
/// </summary>
public static partial class SequenceAssembler
{
    #region ABySS PathOverlap (R20c, F1940)

    /// <summary><c>PathOverlap</c> mode of operation (<c>opt::OVERLAP</c>, <c>ASSEMBLE</c>, <c>TRIM</c>).</summary>
    public enum AbyssPathOverlapMode
    {
        /// <summary><c>--overlap</c> (default): find the overlapping paths and write the input paths unchanged.</summary>
        Overlap,

        /// <summary><c>--assemble</c>: merge unambiguously overlapping paths.</summary>
        Assemble,

        /// <summary><c>--trim</c>: remove the overlapping contigs from the ends of the paths.</summary>
        Trim,
    }

    /// <summary>Options of <see cref="AbyssPathOverlap"/>.</summary>
    /// <param name="Mode">Mode of operation.</param>
    /// <param name="StrandSpecific"><c>--SS</c>: only edges between two forward vertices are assembled.</param>
    /// <param name="K"><c>-k</c>: the k-mer size; the default edge distance is <c>-(k-1)</c> (an edge with that distance is written without <c>[d=...]</c>) and an ambiguous node counts <c>n + k - 1</c> bases.</param>
    public sealed record AbyssPathOverlapOptions(AbyssPathOverlapMode Mode = AbyssPathOverlapMode.Overlap, bool StrandSpecific = false, int K = 25);

    /// <summary>Output of <see cref="AbyssPathOverlap"/>: the paths written to standard output and the contigs removed by <c>--trim</c> (<c>-r</c> file).</summary>
    /// <param name="Paths">Path id and the space-separated path, in output order.</param>
    /// <param name="RepeatContigs">Names of the contigs removed from paths, sorted by contig index and unique (<c>--repeats</c>).</param>
    /// <param name="OverlapRounds">Number of <c>Found N overlaps</c> rounds of <c>--trim</c> (0 for the other modes).</param>
    /// <param name="GraphAdj">The contig adjacency graph in ADJ format that <c>-g FILE</c> writes (for <c>--overlap</c> it is the standard output: <c>--overlap</c> writes no paths): path vertices carry the summed length / coverage, overlap edges the distance <c>-(overlap length)</c>.</param>
    public sealed record AbyssPathOverlapResult(IReadOnlyList<(string Id, string Path)> Paths, IReadOnlyList<string> RepeatContigs, int OverlapRounds, string GraphAdj = "");

    /// <summary>
    /// Runs <c>PathOverlap</c> on a contig adjacency graph in ADJ format (the output of <c>AdjList --adj</c>) and a file of paths (<c>id TAB node node ...</c>, nodes <c>name+</c>, <c>name-</c> or <c>nN</c>).
    /// A path line without nodes removes that contig from the graph. Every pair of consecutive unambiguous nodes of an overlapping stretch must be an edge of the graph (the real binary aborts otherwise).
    /// </summary>
    /// <param name="adjText">Contents of the ADJ file.</param>
    /// <param name="pathText">Contents of the path file.</param>
    /// <param name="options">Mode and <c>--SS</c>.</param>
    public static AbyssPathOverlapResult AbyssPathOverlap(string adjText, string pathText, AbyssPathOverlapOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(adjText);
        ArgumentNullException.ThrowIfNull(pathText);
        var opt = options ?? new AbyssPathOverlapOptions();
        if (!Enum.IsDefined(opt.Mode)) throw new ArgumentException("options: unknown mode.", nameof(options));
        if (opt.K < 1) throw new ArgumentException("options: K (-k) must be at least 1.", nameof(options));
        var g = PoGraph.ReadAdj(adjText, opt.K);
        int sOffset = g.NumVertices / 2;
        var pathIds = new List<string>();
        var paths = new List<List<int>>();
        foreach (string raw in pathText.Split('\n'))
        {
            string line = raw.TrimEnd('\r');
            var tok = line.Split([' ', '\t'], StringSplitOptions.RemoveEmptyEntries);
            if (tok.Length == 0) continue;
            if (tok.Length == 1)
            {
                // an empty path removes the contig from the graph
                int u = 2 * g.FindContig(tok[0]);
                g.ClearVertex(u);
                g.RemoveVertex(u);
                continue;
            }

            pathIds.Add(tok[0]);
            paths.Add(tok.Skip(1).Select(t => g.ParseNode(t)).ToList());
        }

        var st = new PoState(g, paths, pathIds, sOffset, opt);
        int rounds = 0;
        switch (opt.Mode)
        {
            case AbyssPathOverlapMode.Overlap:
                st.FindOverlapsOnly();
                break;
            case AbyssPathOverlapMode.Assemble:
                st.Assemble();
                break;
            default:
                rounds = st.Trim();
                break;
        }

        var outPaths = new List<(string, string)>();
        for (int i = 0; i < paths.Count && opt.Mode != AbyssPathOverlapMode.Overlap; i++) // --overlap clears the paths before the output
        {
            if (paths[i].Count == 0) continue;
            if (paths[i].Count == 1) throw new InvalidOperationException("PathOverlap asserts that an output path has more than one node.");
            outPaths.Add((pathIds[i], string.Join(' ', paths[i].Select(g.NodeName))));
        }

        var repeats = st.TrimmedContigs.Distinct().OrderBy(x => x).Select(x => g.ContigNames[x]).ToList();
        return new AbyssPathOverlapResult(outPaths, repeats, rounds, g.WriteAdj());
    }

    /// <summary>
    /// <c>ContigGraph&lt;DirectedGraph&lt;ContigProperties, Distance&gt;&gt;</c>: two vertices per contig (index = 2 id + sense), directed edges with their distance in insertion order, removed flags, vertex length /
    /// coverage. A <c>ContigNode</c> is the vertex index, an ambiguous node is <c>-length</c>.
    /// </summary>
    private sealed partial class PoGraph : IAbyssGraph
    {
        public readonly List<List<int>> Out = [];
        public readonly List<List<int>> Dist = [];
        public readonly List<bool> Removed = [];
        public readonly List<string> ContigNames = [];
        public readonly List<uint> Length = [];
        public readonly List<uint> Coverage = [];
        private readonly Dictionary<string, int> _ids = [];
        public int K = 25;

        public int NumVertices => Out.Count;

        IReadOnlyList<int> IAbyssGraph.Adj(int u) => Out[u];

        int IAbyssGraph.DistAt(int u, int index) => Dist[u][index];

        uint IAbyssGraph.Len(int u) => Length[u];

        bool IAbyssGraph.IsRemoved(int u) => Removed[u];

        public int DefaultDistance => -K + 1;

        public int FindContig(string name) => _ids.TryGetValue(name, out int id) ? id : throw new ArgumentException($"unknown contig name '{name}'.");

        public int ParseNode(string t)
        {
            char c = t[^1];
            string name = t[..^1];
            if (name.Length == 0) throw new ArgumentException($"invalid path node '{t}'.");
            if (c == 'N') return -int.Parse(name, CultureInfo.InvariantCulture);
            if (c is not ('+' or '-')) throw new ArgumentException($"invalid path node '{t}' (expected name+, name- or nN).");
            return 2 * FindContig(name) + (c == '-' ? 1 : 0);
        }

        public string NodeName(int node)
        {
            if (node < 0) return $"{-node}N";
            return ContigNames[node / 2] + ((node & 1) == 1 ? "-" : "+");
        }

        public static PoGraph ReadAdj(string text, int k)
        {
            var head0 = text.AsSpan().TrimStart();
            if (head0.Length > 0 && head0[0] is '@' or 'd' or 'g' or 'H' or '>') return ReadForeign(head0.ToString(), k); // read_graph dispatches on the first character

            var g = new PoGraph { K = k };
            var lines = text.Split('\n').Select(l => l.TrimEnd('\r')).Where(l => l.Trim().Length > 0).ToList();
            if (lines.Count == 0) throw new ArgumentException("adjText: empty graph.");
            foreach (string line in lines)
            {
                if (line.Count(ch => ch == ';') != 2) throw new ArgumentException("adjText: not an ADJ file (expected two semicolons per line).");
                var head = line.Split(';')[0].Split([' ', '\t'], StringSplitOptions.RemoveEmptyEntries);
                if (head.Length < 3 || !uint.TryParse(head[1], NumberStyles.None, CultureInfo.InvariantCulture, out uint len) || !uint.TryParse(head[2], NumberStyles.None, CultureInfo.InvariantCulture, out uint cov))
                    throw new ArgumentException("adjText: a vertex line must start with 'name length coverage'.");
                g._ids[head[0]] = g.ContigNames.Count;
                g.AddVertex(head[0], len, cov);
            }

            for (int i = 0; i < lines.Count; i++)
            {
                var parts = lines[i].Split(';');
                for (int sense = 0; sense < 2; sense++)
                {
                    string list = parts[sense + 1];
                    int pos = 0;
                    while (pos < list.Length)
                    {
                        while (pos < list.Length && char.IsWhiteSpace(list[pos])) pos++;
                        if (pos >= list.Length) break;
                        int start = pos;
                        while (pos < list.Length && !char.IsWhiteSpace(list[pos])) pos++;
                        int v = g.ParseNode(list[start..pos]);
                        int d = g.DefaultDistance;
                        int q = pos;
                        while (q < list.Length && char.IsWhiteSpace(list[q])) q++;
                        if (q < list.Length && list[q] == '[')
                        {
                            int close = list.IndexOf(']', q);
                            if (close < 0) throw new ArgumentException("adjText: unterminated edge property.");
                            string prop = list[(q + 1)..close].Trim();
                            if (!prop.StartsWith("d=", StringComparison.Ordinal) || !int.TryParse(prop[2..], NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out d))
                                throw new ArgumentException($"adjText: unsupported edge property '{prop}'.");
                            pos = close + 1;
                        }

                        g.AddDirected(2 * i + sense, v ^ sense, d); // Graph::add_edge(u ^ sense, v ^ sense): the base class adds no complement edge
                    }
                }
            }

            return g;
        }

        public int AddVertex(string name, uint length, uint coverage)
        {
            Out.Add([]); Out.Add([]);
            Dist.Add([]); Dist.Add([]);
            Removed.Add(false); Removed.Add(false);
            if (Out.Count / 2 > ContigNames.Count) ContigNames.Add(name);
            else ContigNames[Out.Count / 2 - 1] = name;
            Length.Add(length); Length.Add(length);
            Coverage.Add(coverage); Coverage.Add(coverage);
            return Out.Count - 2;
        }

        public int InDegree(int u) => Out[u ^ 1].Count;

        public bool HasEdge(int u, int v) => Out[u].Contains(v);

        public void AddDirected(int u, int v, int d)
        {
            Out[u].Add(v);
            Dist[u].Add(d);
        }

        /// <summary>The distance of the first edge (u, v) (<c>g[edge(u, v, g)]</c>); an ambiguous end has the default distance.</summary>
        public int EdgeDistance(int u, int v)
        {
            if (u < 0 || v < 0) return DefaultDistance;
            int i = Out[u].IndexOf(v);
            if (i < 0) throw new ArgumentException($"error: no edge {NodeName(u)} -> {NodeName(v)}");
            return Dist[u][i];
        }

        /// <summary><c>ContigGraph::add_edge(u, v, ep)</c>: adds (u, v) and, unless u == ~v, the complement (~v, ~u).</summary>
        public void AddEdge(int u, int v, int d)
        {
            AddDirected(u, v, d);
            if (u != (v ^ 1)) AddDirected(v ^ 1, u ^ 1, d);
        }

        private void RemoveEdgesTo(int u, int target)
        {
            for (int i = Out[u].Count - 1; i >= 0; i--)
            {
                if (Out[u][i] != target) continue;
                Out[u].RemoveAt(i);
                Dist[u].RemoveAt(i);
            }
        }

        /// <summary><c>ContigGraph::remove_edge(u, v)</c>: removes (u, v) and, unless u == ~v, the complement (~v, ~u) (every parallel edge).</summary>
        public void RemoveEdge(int u, int v)
        {
            RemoveEdgesTo(u, v);
            if (u != (v ^ 1)) RemoveEdgesTo(v ^ 1, u ^ 1);
        }

        public void ClearOutEdges(int u)
        {
            foreach (int v in Out[u].ToList())
            {
                int vc = v ^ 1;
                if (vc != u) RemoveEdgesTo(vc, u ^ 1); // G::remove_edge(vc, uc) removes every parallel edge
            }

            Out[u].Clear();
            Dist[u].Clear();
        }

        public void ClearVertex(int v)
        {
            ClearOutEdges(v);
            ClearOutEdges(v ^ 1);
        }

        public void RemoveVertex(int v)
        {
            Removed[v] = true;
            Removed[v ^ 1] = true;
        }

        /// <summary><c>copy_out_edges</c> of <c>ContigGraphAlgorithms.h</c>: the out edges of <paramref name="u"/> are added, with their distances, to <paramref name="uout"/> (through <c>ContigGraph::add_edge</c>).</summary>
        public void CopyOutEdges(int u, int uout)
        {
            bool palindrome = false;
            int palindromeD = 0;
            var targets = Out[u].ToList();
            var dists = Dist[u].ToList();
            for (int i = 0; i < targets.Count; i++)
            {
                int vc = targets[i] ^ 1;
                if (vc == u)
                {
                    palindrome = true;
                    palindromeD = dists[i];
                }
                else AddEdge(uout, targets[i], dists[i]);
            }

            if (palindrome)
            {
                AddEdge(uout, u ^ 1, palindromeD);
                AddEdge(uout, uout ^ 1, palindromeD);
            }
        }

        public void CopyInEdges(int u, int v) => CopyOutEdges(u ^ 1, v ^ 1);

        private (uint Length, uint Coverage) Props(int node) => node < 0 ? ((uint)(-node + K - 1), 0u) : (Length[node], Coverage[node]);

        /// <summary><c>addProp(g, first, last)</c>: the vertex properties of a path with the distances of its edges added to the length (an ambiguous node: <c>n + k - 1</c> bases, no coverage).</summary>
        public (uint Length, uint Coverage) AddProp(IReadOnlyList<int> path, int first, int last)
        {
            var (len, cov) = Props(path[first]);
            for (int i = first + 1; i < last; i++)
            {
                int d = EdgeDistance(path[i - 1], path[i]);
                if ((int)len + d < 0) throw new InvalidOperationException("addProp asserts a non-negative length.");
                len = (uint)((int)len + d);
                var (l2, c2) = Props(path[i]);
                len += l2; cov += c2;
            }

            return (len, cov);
        }

        /// <summary><c>merge(g, first, last)</c>: a new vertex with the summed properties inherits the in edges of the first and the out edges of the last node.</summary>
        public int Merge(IReadOnlyList<int> path)
        {
            var (len, cov) = AddProp(path, 0, path.Count);
            int u = AddVertex("", len, cov);
            CopyInEdges(path[0], u);
            CopyOutEdges(path[^1], u);
            return u;
        }

        public void RemoveVertexIfUnambiguous(IEnumerable<int> nodes)
        {
            var list = nodes.Where(n => n >= 0).ToList();
            foreach (int n in list) ClearVertex(n);
            foreach (int n in list) RemoveVertex(n);
        }

        /// <summary><c>write_adj</c> (AdjIO.h) with <c>opt::format = ADJ</c>: vertex line, then per strand the out edges, an edge property only when it differs from the default distance.</summary>
        public string WriteAdj()
        {
            var sb = new StringBuilder();
            for (int u = 0; u < NumVertices; u++)
            {
                if (Removed[u]) continue;
                int sense = u & 1;
                if (sense == 0) sb.Append(ContigNames[u / 2]).Append(' ').Append(Length[u]).Append(' ').Append(Coverage[u]);
                sb.Append("\t;");
                for (int i = 0; i < Out[u].Count; i++)
                {
                    int v = Out[u][i];
                    if (Removed[v]) throw new InvalidOperationException("an edge leads to a removed vertex.");
                    sb.Append(' ').Append(NodeName(v ^ sense));
                    if (Dist[u][i] != DefaultDistance) sb.Append(" [d=").Append(Dist[u][i]).Append(']');
                }

                if (sense == 1) sb.Append('\n');
            }

            return sb.ToString();
        }
    }

    private readonly record struct PoVertex(int Id, bool Sense);

    private sealed record PoOverlap(PoVertex Source, PoVertex Target, int Overlap, int Distance);

    private sealed class PoState
    {
        private readonly PoGraph _g;
        private readonly List<List<int>> _paths;
        private readonly List<string> _ids;
        private readonly int _offset;
        private readonly AbyssPathOverlapOptions _opt;
        public readonly List<int> TrimmedContigs = [];

        public PoState(PoGraph g, List<List<int>> paths, List<string> ids, int offset, AbyssPathOverlapOptions opt)
        {
            _g = g; _paths = paths; _ids = ids; _offset = offset; _opt = opt;
        }

        private static List<int> ReverseComplement(IEnumerable<int> path)
        {
            var rc = path.Reverse().ToList();
            for (int i = 0; i < rc.Count; i++)
                if (rc[i] >= 0) rc[i] ^= 1;
            return rc;
        }

        private int Descriptor(PoVertex v) => 2 * (_offset + v.Id) + (v.Sense ? 1 : 0);

        private bool IsPath(int node) => node >= 0 && node / 2 >= _offset;

        private List<int> GetPath(int node)
        {
            if (IsPath(node))
            {
                var p = _paths[node / 2 - _offset];
                return (node & 1) == 1 ? ReverseComplement(p) : [.. p];
            }

            return [node];
        }

        private List<PoOverlap> FindOverlaps()
        {
            // SeedMap: multimap<ContigNode, Vertex> ordered by node index, equal keys in insertion order
            var seeds = new SortedDictionary<int, List<PoVertex>>();
            for (int i = 0; i < _paths.Count; i++)
            {
                var p = _paths[i];
                if (p.Count == 0) continue;
                if (p[0] < 0 || p[^1] < 0) throw new InvalidOperationException("PathOverlap asserts that the ends of a path are not ambiguous.");
                if (!seeds.TryGetValue(p[0], out var l1)) seeds[p[0]] = l1 = [];
                l1.Add(new PoVertex(i, false));
                int rcKey = p[^1] ^ 1;
                if (!seeds.TryGetValue(rcKey, out var l2)) seeds[rcKey] = l2 = [];
                l2.Add(new PoVertex(i, true));
            }

            var overlaps = new List<PoOverlap>();
            for (int i = 0; i < _paths.Count; i++)
                foreach (bool sense in new[] { false, true })
                {
                    var v = new PoVertex(i, sense);
                    var path = sense ? ReverseComplement(_paths[i]) : _paths[i];
                    for (int pos = 0; pos < path.Count; pos++)
                    {
                        if (path[pos] < 0 || !seeds.TryGetValue(path[pos], out var range)) continue;
                        foreach (var seed in range)
                        {
                            if (v == seed) continue;
                            var other = seed.Sense ? ReverseComplement(_paths[seed.Id]) : _paths[seed.Id];
                            int len = path.Count - pos;
                            if (len > other.Count) continue;
                            bool eq = true;
                            for (int j = 0; j < len && eq; j++) eq = path[pos + j] == other[j];
                            if (!eq) continue;
                            int distance = -(int)_g.AddProp(path, pos, path.Count).Length; // addProp over [first, last) asserts the edges
                            overlaps.Add(new PoOverlap(v, seed, len, distance));
                        }
                    }
                }

            return overlaps;
        }

        private void RecordTrimmed(IEnumerable<int> nodes)
        {
            foreach (int n in nodes)
                if (n >= 0) TrimmedContigs.Add(n / 2);
        }

        private void RemoveContigs(List<int> path, int first, int last)
        {
            if (first < last)
            {
                RecordTrimmed(path.Take(first));
                RecordTrimmed(path.Skip(last));
                path.RemoveRange(last, path.Count - last);
                path.RemoveRange(0, first);
            }
            else
            {
                RecordTrimmed(path);
                path.Clear();
            }

            if (path.Count > 0 && path[^1] < 0) path.RemoveAt(path.Count - 1);
            if (path.Count > 0 && path[0] < 0) path.RemoveAt(0);
        }

        public int Trim()
        {
            int rounds = 0;
            for (var overlaps = FindOverlaps(); overlaps.Count > 0; overlaps = FindOverlaps())
            {
                rounds++;
                var removed = new[] { new int[_paths.Count], new int[_paths.Count] };
                foreach (var o in overlaps)
                {
                    ref int a = ref removed[o.Source.Sense ? 0 : 1][o.Source.Id];
                    ref int b = ref removed[o.Target.Sense ? 1 : 0][o.Target.Id];
                    a = Math.Max(a, o.Overlap);
                    b = Math.Max(b, o.Overlap);
                }

                for (int i = 0; i < _paths.Count; i++)
                    RemoveContigs(_paths[i], removed[0][i], _paths[i].Count - removed[1][i]);
            }

            foreach (var p in _paths)
                if (p.Count == 1) p.Clear();
            AddPathVertices(); // addPathOverlapEdges(g, paths, pathIDs, Overlaps()): addProp asserts the edges of every remaining path
            return rounds;
        }

        /// <summary><c>--overlap</c>: <c>addPathOverlapEdges(g, paths, pathIDs, findOverlaps(g, paths))</c>; only the checks of the real run matter for the written paths.</summary>
        public void FindOverlapsOnly()
        {
            var overlaps = FindOverlaps();
            AddPathVertices();
            AddOverlapEdges(overlaps, false);
        }

        private void AddPathVertices()
        {
            for (int i = 0; i < _paths.Count; i++)
                if (_paths[i].Count > 0)
                {
                    int u = _g.Merge(_paths[i]);
                    _g.ContigNames[u / 2] = _ids[i];
                }

            foreach (var p in _paths) _g.RemoveVertexIfUnambiguous(p);
        }

        /// <summary>The overlap edges (<c>add_edge(u, v, distance, static_cast&lt;DG&amp;&gt;(g))</c>: one directed edge, no complement); in <c>--overlap</c> / <c>--trim</c> a repeated edge is dropped.</summary>
        private void AddOverlapEdges(IEnumerable<PoOverlap> overlaps, bool allowParallel)
        {
            foreach (var o in overlaps)
            {
                int u = Descriptor(o.Source), v = Descriptor(o.Target);
                if (allowParallel || !_g.HasEdge(u, v)) _g.AddDirected(u, v, o.Distance);
            }
        }

        public void Assemble()
        {
            if (_paths.Count == 0) return;
            var overlaps = FindOverlaps();
            AddPathVertices();
            AddOverlapEdges(overlaps, true); // allowParallelEdge in ASSEMBLE mode
            var overlapMap = new Dictionary<(int, int), int>();
            foreach (var o in overlaps) overlapMap.TryAdd((Descriptor(o.Source), Descriptor(o.Target)), o.Overlap);

            int GetOverlap(int u, int v) => IsPath(u) && IsPath(v) && overlapMap.TryGetValue((u, v), out int n) ? n : 0;

            bool Pred(int source, int target)
            {
                if (source == (target ^ 1)) return false; // IsPalindrome
                bool stranded = true;
                if (_opt.StrandSpecific) stranded = (source & 1) == 0 && (target & 1) == 0;
                return stranded && GetOverlap(source, target) != 0;
            }

            bool ContiguousOut(int u) => _g.Out[u].Count == 1 && _g.InDegree(_g.Out[u][0]) == 1;

            var merges = new List<List<int>>();
            int end = _g.NumVertices;
            for (int u = 0; u < end; u++)
            {
                if (!ContiguousOut(u) || ContiguousOut(u ^ 1) || !Pred(u, _g.Out[u][0])) continue;
                var path = new List<int>();
                int x = u;
                while (ContiguousOut(x))
                {
                    int t = _g.Out[x][0];
                    if (!Pred(x, t)) break;
                    path.Add(x);
                    x = t;
                }

                path.Add(x);
                if (path.Count < 2 || path[0] == path[^1]) throw new InvalidOperationException("assemble_if asserts a path of at least two distinct vertices.");
                _g.Merge(path);
                _g.RemoveVertexIfUnambiguous(path);
                merges.Add(path);
            }

            // setNextContigName(pathIDs.back()): a numeric last id continues the numbering, otherwise g_nextContigName = 0 and the next name is one past the largest numeric contig name
            long next;
            if (long.TryParse(_ids[^1], NumberStyles.None, CultureInfo.InvariantCulture, out long last) && last < uint.MaxValue) next = last + 1;
            else
            {
                long max = 0;
                foreach (string n in _g.ContigNames)
                    if (long.TryParse(n, NumberStyles.None, CultureInfo.InvariantCulture, out long v) && v > max) max = v;
                next = max + 1;
            }

            for (int mi = 0; mi < merges.Count; mi++)
            {
                var merge = merges[mi];
                _ids.Add(next++.ToString(CultureInfo.InvariantCulture));
                _g.ContigNames[_offset + _paths.Count] = _ids[^1]; // put(vertex_name, g, u, name)
                var u = merge[0];
                var path = GetPath(u);
                for (int i = 1; i < merge.Count; i++)
                {
                    int v = merge[i];
                    var vpath = GetPath(v);
                    int overlap = GetOverlap(u, v);
                    if (path.Count <= overlap || vpath.Count <= overlap) throw new InvalidOperationException("mergePaths asserts that the overlap is shorter than both paths.");
                    for (int j = 0; j < overlap; j++)
                        if (path[path.Count - overlap + j] != vpath[j]) throw new InvalidOperationException("mergePaths asserts that the overlapping stretches are equal.");
                    path.AddRange(vpath.Skip(overlap));
                    u = v;
                }

                _paths.Add(path);
                foreach (int n in merge)
                    if (IsPath(n) && n / 2 - _offset < _paths.Count - 1) _paths[n / 2 - _offset].Clear();
            }
        }
    }

    #endregion
}
