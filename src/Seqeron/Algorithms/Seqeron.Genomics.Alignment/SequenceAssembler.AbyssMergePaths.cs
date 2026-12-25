using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// Port of ABySS <c>MergePaths</c> (<c>MergePaths/MergePaths.cpp</c>, <c>Graph/GraphAlgorithms.h</c> <c>remove_transitive_edges</c>, <c>Graph/Assemble.h</c> <c>assembleDFS</c>,
/// <c>Graph/DepthFirstSearch.h</c>, <c>Graph/DotIO.h</c>, <c>Common/ContigPath.h</c>, <c>Common/ContigNode.h</c>, 2.3.7; R23a, F2140): merges the contig paths of <c>x-4.path1</c> into longer paths
/// (<c>x-4.path2</c>). The path overlap graph (<c>--no-greedy</c>, default) or the greedy extension of every path (<c>--greedy</c>) is followed by the removal of tandem repeats and of subsumed paths.
/// </summary>
public static partial class SequenceAssembler
{
    #region ABySS MergePaths (R23a, F2140)

    /// <summary>Options of <see cref="AbyssMergePaths"/> (<c>MergePaths</c> command line).</summary>
    /// <param name="K"><c>-k</c> (required): the k-mer size; a contig of <c>L</c> bases measures <c>L - k + 1</c> k-mers.</param>
    /// <param name="SeedLength"><c>-s</c>: paths whose seed contig is shorter than this many bases (<c>length + k - 1</c>) are ignored.</param>
    /// <param name="GenomeSize"><c>-G</c>: expected genome size (only the NG50 / LG50 columns of the statistics line).</param>
    /// <param name="Greedy"><c>--greedy</c> (default <c>--no-greedy</c>); forced off when <paramref name="WriteGraph"/> is set, as the binary does for <c>-g</c>.</param>
    /// <param name="WriteGraph"><c>-g FILE</c>: also return the path overlap graph in GraphViz dot format.</param>
    /// <param name="OutName">The <c>-o</c> file name printed in the statistics line.</param>
    public sealed record AbyssMergePathsOptions(int K, int SeedLength = 0, long GenomeSize = 0, bool Greedy = false, bool WriteGraph = false, string OutName = "out.path")
    {
        /// <summary>Receives the <c>--db</c> counters.</summary>
        internal SequenceAssembler.AbyssDbCounters? Db { get; init; }
    }

    /// <summary>Output of <see cref="AbyssMergePaths"/>.</summary>
    /// <param name="Paths">The merged paths (<c>-o</c> file): the new contig name (one past the largest numeric contig name) and the space-separated path, sorted by path.</param>
    /// <param name="Stdout">Standard output: the <c>Ignored N paths whose seeds are shorter than S bp.</c> line when <c>-s</c> is positive.</param>
    /// <param name="Stats">The contiguity statistics line (with header) that is written to standard error.</param>
    /// <param name="GraphDot">The <c>-g</c> graph in dot format (empty unless requested).</param>
    public sealed record AbyssMergePathsResult(IReadOnlyList<(string Id, string Path)> Paths, string Stdout, string Stats, string GraphDot);

    /// <summary>
    /// Runs <c>MergePaths -k K [-s S] [-G N] [--greedy] -o OUT LEN PATH</c>. <paramref name="lenText"/> is the contig length file (<c>name length ...</c> per line, e.g. a <c>.fai</c>; lengths in bases),
    /// <paramref name="pathText"/> the paths (<c>seed TAB node node ...</c> with nodes <c>name+</c>, <c>name-</c> or <c>nN</c>). The real binary aborts on invalid input (an unknown contig name, an ambiguous node at the end of a
    /// path, a pivot that repeats in the second path, ...); those cases throw <see cref="InvalidOperationException"/> / <see cref="ArgumentException"/>.
    /// </summary>
    public static AbyssMergePathsResult AbyssMergePaths(string lenText, string pathText, AbyssMergePathsOptions options)
    {
        ArgumentNullException.ThrowIfNull(lenText);
        ArgumentNullException.ThrowIfNull(pathText);
        ArgumentNullException.ThrowIfNull(options);
        if (options.K < 1) throw new ArgumentException("options: K (-k) must be at least 1.", nameof(options));
        if (options.SeedLength < 0) throw new ArgumentException("options: SeedLength (-s) must not be negative.", nameof(options));
        if (options.GenomeSize < 0) throw new ArgumentException("options: GenomeSize (-G) must not be negative.", nameof(options));
        return new MpRun(options).Run(lenText, pathText);
    }

    private enum MpDir { X = 0, F = 1, R = 2, B = 3 }

    private sealed class MpRun
    {
        private readonly AbyssMergePathsOptions _opt;
        private readonly int _k;
        private readonly List<string> _names = [];
        private readonly Dictionary<string, int> _ids = [];
        private readonly List<int> _lengths = []; // in k-mers
        private readonly StringBuilder _stdout = new();

        public MpRun(AbyssMergePathsOptions opt)
        {
            _opt = opt;
            _k = opt.K;
        }

        private static InvalidOperationException Assertion(string what) => new($"MergePaths assertion failed: {what}");

        public AbyssMergePathsResult Run(string lenText, string pathText)
        {
            ReadLengths(lenText);
            var original = ReadPaths(pathText);
            RemoveRepeats(original);
            bool greedy = _opt.Greedy && !_opt.WriteGraph;
            string dot = "";
            PathMap results;
            if (!greedy)
            {
                var g = BuildPathGraph(original);
                if (_opt.WriteGraph) dot = WriteDot(g);
                assembleSeeds(g, original);
                results = original;
            }
            else
            {
                results = RunGreedy(original);
            }

            return Output(results, dot);
        }

        private void assembleSeeds(PoGraph g, PathMap paths)
        {
            // assemblePathGraph
            var seedPaths = SequenceAssembler.AssembleDfs(g);
            var merged = new List<List<int>>();
            foreach (var seedPath in seedPaths) merged.Add(MergePath(paths, seedPath));
            for (int i = 0; i < seedPaths.Count; i++)
            {
                var path = merged[i];
                var pathrc = ReverseComplement(path);
                foreach (int seed in seedPaths[i])
                    if (path.Contains(seed)) paths.Set(seed / 2, (seed & 1) == 1 ? [.. pathrc] : [.. path]);
            }

            RemoveRepeats(paths);
            RemoveSubsumedPaths(paths);
        }

        #region input and output

        private void ReadLengths(string text)
        {
            foreach (string raw in text.Split('\n'))
            {
                var tok = raw.Split([' ', '\t', '\r'], StringSplitOptions.RemoveEmptyEntries);
                if (tok.Length == 0) continue;
                if (tok.Length < 2 || !uint.TryParse(tok[1], NumberStyles.None, CultureInfo.InvariantCulture, out uint len))
                    throw new ArgumentException("lenText: each line must start with 'name length'.");
                if (len < _k) throw Assertion("len >= opt::k");
                if (_ids.ContainsKey(tok[0])) throw Assertion("duplicate contig name");
                _ids[tok[0]] = _names.Count;
                _names.Add(tok[0]);
                _lengths.Add((int)len - _k + 1);
            }

            if (_lengths.Count == 0) throw Assertion("!lengths.empty()");
        }

        private int ParseNode(string t)
        {
            char c = t[^1];
            string name = t[..^1];
            if (name.Length == 0) throw new ArgumentException($"invalid path node '{t}'.");
            if (c == 'N')
            {
                if (!uint.TryParse(name, NumberStyles.None, CultureInfo.InvariantCulture, out uint n) || n == 0) throw Assertion("n > 0");
                return -(int)n;
            }

            if (c is not ('+' or '-')) throw Assertion("c == '+' || c == '-' || c == 'N'");
            if (!_ids.TryGetValue(name, out int id)) throw new ArgumentException($"error: unexpected ID: `{name}'");
            return 2 * id + (c == '-' ? 1 : 0);
        }

        private string NodeName(int node)
        {
            if (node < 0) return $"{-node}N";
            return _names[node / 2] + (((node & 1) == 1) ? "-" : "+");
        }

        private PathMap ReadPaths(string text)
        {
            int tooSmall = 0;
            var paths = new PathMap();
            foreach (string raw in text.Split('\n'))
            {
                var tok = raw.Split([' ', '\t', '\r'], StringSplitOptions.RemoveEmptyEntries);
                if (tok.Length == 0) continue;
                if (!_ids.TryGetValue(tok[0], out int id)) throw new ArgumentException($"error: unexpected ID: `{tok[0]}'");
                var path = tok.Skip(1).Select(ParseNode).ToList();
                long len = (long)_lengths[id] + _k - 1;
                if (len < _opt.SeedLength) { tooSmall++; continue; }
                if (!paths.TryAdd(id, path)) throw Assertion("inserted");
            }

            if (_opt.SeedLength > 0)
                _stdout.Append("Ignored ").Append(tooSmall).Append(" paths whose seeds are shorter than ").Append(_opt.SeedLength).Append(" bp.\n");
            return paths;
        }

        private AbyssMergePathsResult Output(PathMap paths, string dot)
        {
            // outputSortedPaths
            var sorted = paths.Values.ToList();
            sorted.Sort(ComparePaths);
            long max = 0;
            foreach (string n in _names)
                if (long.TryParse(n, NumberStyles.None, CultureInfo.InvariantCulture, out long v) && v <= uint.MaxValue && v > max) max = v;
            long next = max + 1; // createContigName -> setNextContigName
            var outPaths = new List<(string, string)>();
            foreach (var p in sorted)
            {
                if (p.Count == 0) throw Assertion("!o.empty()");
                outPaths.Add((next++.ToString(CultureInfo.InvariantCulture), string.Join(' ', p.Select(NodeName))));
            }

            // reportAssemblyMetrics: the histogram of the path lengths and of the unused contigs
            var hist = new List<int>();
            var used = new bool[_lengths.Count];
            foreach (var p in sorted)
            {
                long total = 0;
                foreach (int n in p)
                {
                    if (n < 0) continue;
                    total += _lengths[n / 2];
                    used[n / 2] = true;
                }

                hist.Add((int)total);
            }

            for (int i = 0; i < _lengths.Count; i++)
                if (!used[i]) hist.Add(_lengths[i]);
            var c = CalculateAbyssContiguityFromLengths(hist, _opt.SeedLength, _opt.GenomeSize);
            return new AbyssMergePathsResult(outPaths, _stdout.ToString(), FormatAbyssContiguity(c, _opt.SeedLength, _opt.OutName), dot);
        }

        private static int ComparePaths(List<int> a, List<int> b)
        {
            int n = Math.Min(a.Count, b.Count);
            for (int i = 0; i < n; i++)
                if (a[i] != b[i]) return a[i] < b[i] ? -1 : 1;
            return a.Count.CompareTo(b.Count);
        }

        private string WriteDot(PoGraph g)
        {
            var sb = new StringBuilder();
            sb.Append("digraph adj {\n");
            sb.Append("graph [k=").Append(_k).Append("]\nedge [d=").Append(-(_k - 1)).Append("]\n");
            for (int u = 0; u < g.NumVertices; u++)
            {
                if (g.Removed[u] || g.Out[u].Count == 0) continue;
                sb.Append('"').Append(NodeName(u)).Append("\" ->");
                if (g.Out[u].Count > 1) sb.Append(" {");
                foreach (int v in g.Out[u]) sb.Append(" \"").Append(NodeName(v)).Append('"');
                if (g.Out[u].Count > 1) sb.Append(" }");
                sb.Append('\n');
            }

            return sb.Append("}\n").ToString();
        }

        #endregion

        #region path map

        /// <summary><c>map&lt;ContigID, ContigPath&gt;</c>: sorted by contig id.</summary>
        private sealed class PathMap
        {
            private readonly SortedList<int, List<int>> _m = [];
            public int Count => _m.Count;
            public IList<int> Keys => _m.Keys;
            public IList<List<int>> Values => _m.Values;
            public bool Contains(int id) => _m.ContainsKey(id);
            public bool TryGet(int id, out List<int> path) => _m.TryGetValue(id, out path!);
            public List<int> Get(int id) => _m[id];
            public bool TryAdd(int id, List<int> p) => _m.TryAdd(id, p);
            public void Set(int id, List<int> p) => _m[id] = p;
            public void Remove(int id) => _m.Remove(id);

            /// <summary>The first key greater than <paramref name="id"/>, or -1 (end).</summary>
            public int NextKey(int id)
            {
                var keys = _m.Keys;
                int lo = 0, hi = keys.Count;
                while (lo < hi)
                {
                    int mid = (lo + hi) / 2;
                    if (keys[mid] <= id) lo = mid + 1; else hi = mid;
                }

                return lo < keys.Count ? keys[lo] : -1;
            }

            public int FirstKey() => _m.Count == 0 ? -1 : _m.Keys[0];
        }

        private static List<int> ReverseComplement(IReadOnlyList<int> path)
        {
            var rc = new List<int>(path.Count);
            for (int i = path.Count - 1; i >= 0; i--) rc.Add(path[i] < 0 ? path[i] : path[i] ^ 1);
            return rc;
        }

        private static List<int> GetPath(PathMap paths, int u)
        {
            if (u < 0 || !paths.TryGet(u / 2, out var p)) throw Assertion("it != paths.end()");
            return (u & 1) == 1 ? ReverseComplement(p) : [.. p];
        }

        #endregion

        #region repeats and subsumed paths

        private static HashSet<int> FindRepeats(PathMap paths)
        {
            var repeats = new HashSet<int>();
            foreach (var path in paths.Values)
            {
                var count = new Dictionary<int, int>();
                foreach (int n in path)
                    if (n >= 0) count[n / 2] = count.GetValueOrDefault(n / 2) + 1;
                foreach (var kv in count)
                    if (kv.Value > 1) repeats.Add(kv.Key);
            }

            return repeats;
        }

        /// <summary>Removes the paths of tandem repeat contigs (unless every path is one: a cyclic sequence). Returns the repeat set (empty in the cyclic case).</summary>
        private static SortedSet<int> RemoveRepeats(PathMap paths)
        {
            var repeats = new SortedSet<int>(FindRepeats(paths));
            int removed = repeats.Count(paths.Contains);
            if (removed == paths.Count)
            {
                repeats.Clear();
                return repeats;
            }

            foreach (int id in repeats) paths.Remove(id);
            return repeats;
        }

        private static bool EqualOrBothAmbiguous(int a, int b) => a == b || (a < 0 && b < 0);

        private static bool EqualIgnoreAmbiguous(List<int> a, List<int> b)
        {
            if (a.Count != b.Count) return false;
            for (int i = 0; i < a.Count; i++)
                if (!EqualOrBothAmbiguous(a[i], b[i])) return false;
            return true;
        }

        private bool IsCycle(List<int> path) => Align(path, path, path[0], same: true, out _).Count > 0;

        private int IdentifySubsumedPaths(int path1Key, PathMap paths, SortedSet<int> outSet, HashSet<int> overlaps)
        {
            outSet.Clear();
            int id = path1Key;
            var path = paths.Get(path1Key);
            foreach (int pivot in path)
            {
                if (pivot < 0 || pivot / 2 == id) continue;
                if (!paths.TryGet(pivot / 2, out var p2)) continue;
                var path2 = (pivot & 1) == 1 ? ReverseComplement(p2) : [.. p2];
                var consensus = Align(path, path2, pivot);
                if (consensus.Count == 0) continue;
                if (EqualIgnoreAmbiguous(consensus, path))
                {
                    outSet.Add(pivot / 2);
                }
                else if (EqualIgnoreAmbiguous(consensus, path2))
                {
                    // This path is larger. Use it as the seed.
                    return IdentifySubsumedPaths(pivot / 2, paths, outSet, overlaps);
                }
                else if (IsCycle(consensus))
                {
                    bool cycle1 = IsCycle(path), cycle2 = IsCycle(path2);
                    if (!cycle1 && !cycle2)
                    {
                        overlaps.Add(id);
                        overlaps.Add(pivot / 2);
                    }
                    else if (cycle1 && cycle2) outSet.Add(pivot / 2);
                    else if (!cycle1) overlaps.Add(id);
                    else overlaps.Add(pivot / 2);
                }
                else
                {
                    overlaps.Add(id);
                    overlaps.Add(pivot / 2);
                }
            }

            return id;
        }

        private HashSet<int> RemoveSubsumedPaths(PathMap paths)
        {
            var overlaps = new HashSet<int>();
            var seen = new HashSet<int>();
            for (int iter = paths.FirstKey(); iter != -1;)
            {
                if (!seen.Contains(iter))
                {
                    var eq = new SortedSet<int>();
                    int seed = IdentifySubsumedPaths(iter, paths, eq, overlaps);
                    int next = paths.NextKey(iter);
                    foreach (int e in eq)
                    {
                        if (next != -1 && e == next) next = paths.NextKey(next);
                        paths.Remove(e);
                    }

                    iter = next;
                    seen.Add(seed);
                }
                else iter = paths.NextKey(iter);
            }

            return overlaps;
        }

        #endregion

        #region greedy

        private PathMap RunGreedy(PathMap original)
        {
            var results = new PathMap();
            foreach (int id in original.Keys.ToList()) ExtendPaths(id, original, results);
            var repeats = RemoveRepeats(results);
            var overlaps = RemoveSubsumedPaths(results);
            if (overlaps.Count > 0 && repeats.Count > 0)
            {
                foreach (int id in repeats) original.Remove(id);
                foreach (int id in overlaps.OrderBy(x => x))
                {
                    if (!original.Contains(id)) continue; // repeat
                    if (!results.Contains(id)) continue; // subsumed
                    results.Remove(id);
                    ExtendPaths(id, original, results);
                }

                RemoveRepeats(results);
                RemoveSubsumedPaths(results);
            }

            return results;
        }

        private static void AppendToMergeQ(List<int> mergeQ, HashSet<int> seen, List<int> path)
        {
            foreach (int n in path)
                if (n >= 0 && seen.Add(n)) mergeQ.Add(n);
        }

        private void ExtendPaths(int id, PathMap paths, PathMap outMap)
        {
            if (!paths.TryGet(id, out var src)) throw Assertion("pathIt != paths.end()");
            var path = new List<int>(src);
            if (!outMap.TryAdd(id, path)) throw Assertion("inserted.second");
            var seen = new HashSet<int> { 2 * id };
            var mergeQ = new List<int>();
            AppendToMergeQ(mergeQ, seen, path);
            while (true)
            {
                var invalid = new List<int>();
                int merged = 0;
                for (int qi = 0; qi < mergeQ.Count; qi++) // mergeQ grows while it is consumed
                {
                    int pivot = mergeQ[qi];
                    if (!paths.TryGet(pivot / 2, out var p2src)) continue;
                    var path2 = (pivot & 1) == 1 ? ReverseComplement(p2src) : [.. p2src];
                    var consensus = Align(path, path2, pivot);
                    if (consensus.Count == 0)
                    {
                        invalid.Add(pivot);
                        continue;
                    }

                    AppendToMergeQ(mergeQ, seen, path2);
                    var merged2 = consensus.ToArray(); // the consensus may be the path itself (a subsumed path)
                    path.Clear();
                    path.AddRange(merged2);
                    merged++;
                }

                mergeQ = invalid;
                if (merged == 0) break;
            }
        }

        #endregion

        #region path overlap graph

        private PoGraph BuildPathGraph(PathMap paths)
        {
            var g = new PoGraph { K = _k };
            for (int i = 0; i < _lengths.Count; i++) g.AddVertex(_names[i], 0, 0);
            for (int c = 0; c < _lengths.Count; c++)
                if (!paths.Contains(c)) g.RemoveVertex(2 * c);
            foreach (int id in paths.Keys.ToList())
            {
                var path1 = paths.Get(id);
                FindPathOverlaps(paths, 2 * id, path1, g);
            }

            var db = _opt.Db;
            AddMissingEdges(g, paths);
            int initial = g.Out.Sum(edges => edges.Count);
            db?.Add("addedMissingEdges", _addedMissingEdges);
            SequenceAssembler.RemoveTransitiveEdges(g);
            int reduced = g.Out.Sum(edges => edges.Count);
            db?.Add("Edges_init", initial);
            db?.Add("Edges_removed_transitive", initial - reduced);
            RemoveSmallOverlaps(g, paths);
            if (db != null)
            {
                db.Add("Edges_removed_small_overlap", reduced - g.Out.Sum(edges => edges.Count));
                AddAbyssGraphStats(db, Enumerable.Range(0, g.NumVertices).Where(u => !g.Removed[u]).Select(u => g.Out[u].Count).ToList(),
                    "V", "E", "degree0pctg", "degree1pctg", "degree234pctg", "degree5pctg", "degree_max");
            }
            return g;
        }

        private void FindPathOverlaps(PathMap paths, int seed1, List<int> path1, PoGraph g)
        {
            foreach (int seed2 in path1)
            {
                if (seed1 == seed2 || seed2 < 0) continue;
                if (!paths.TryGet(seed2 / 2, out var p2)) continue;
                var path2 = (seed2 & 1) == 1 ? ReverseComplement(p2) : [.. p2];
                AddOverlapEdge(g, seed2, seed1, path1, seed2, path2);
            }
        }

        private bool AddOverlapEdge(PoGraph g, int pivot, int seed1, List<int> path1, int seed2, List<int> path2)
        {
            if (seed1 == seed2) throw Assertion("seed1 != seed2");
            var consensus = Align(path1, path2, pivot, same: false, out var orientation);
            if (consensus.Count == 0) return false;
            if (orientation == MpDir.X) throw Assertion("orientation != DIR_X");
            if (orientation == MpDir.B)
            {
                int i1 = consensus.IndexOf(seed1), i2 = consensus.IndexOf(seed2);
                if (i1 < 0) i1 = consensus.Count;
                if (i2 < 0) i2 = consensus.Count;
                orientation = i1 < i2 ? MpDir.F : MpDir.R;
            }

            int u = orientation == MpDir.F ? seed1 : seed2;
            int v = orientation == MpDir.F ? seed2 : seed1;
            if (g.HasEdge(u, v)) return false;
            g.AddEdge(u, v, 0);
            return true;
        }

        private int _addedMissingEdges;

        private void AddMissingEdges(PoGraph g, PathMap paths)
        {
            for (int u = 0; u < g.NumVertices; u++)
            {
                if (g.Out[u].Count < 2) continue;
                var adj = g.Out[u].ToList(); // the iterator range is fixed when the loop starts
                for (int i1 = 0; i1 < adj.Count; i1++)
                {
                    int v1 = adj[i1];
                    if (v1 == u) throw Assertion("v1 != u");
                    var path1 = GetPath(paths, v1);
                    if (!path1.Contains(u)) continue;
                    for (int i2 = i1 + 1; i2 < adj.Count; i2++)
                    {
                        int v2 = adj[i2];
                        if (v2 == u || v1 == v2) throw Assertion("v2 != u && v1 != v2");
                        if (g.HasEdge(v1, v2) || g.HasEdge(v2, v1)) continue;
                        var path2 = GetPath(paths, v2);
                        if (!path2.Contains(u)) continue;
                        if (AddOverlapEdge(g, u, v1, path1, v2, path2)) _addedMissingEdges++;
                    }
                }
            }
        }

        private static void RemoveSmallOverlaps(PoGraph g, PathMap paths)
        {
            var edges = new List<(int, int)>();
            for (int u = 0; u < g.NumVertices; u++)
            {
                if (g.Out[u].Count < 2) continue;
                var pathu = GetPath(paths, u);
                foreach (int v in g.Out[u])
                {
                    if (v == u) throw Assertion("v != u");
                    if (g.InDegree(v) < 2) continue;
                    var pathv = GetPath(paths, v);
                    int back = pathu[^1];
                    if (back < 0) throw Assertion("!ambiguous()");
                    if (back == pathv[0] && paths.Contains(back / 2)) edges.Add((u, v));
                }
            }

            foreach (var (u, v) in edges) g.RemoveEdge(u, v);
        }

        #endregion

        #region merging

        private List<int> MergePath(PathMap paths, List<int> seedPath)
        {
            if (seedPath.Count == 0) throw Assertion("!seedPath.empty()");
            int seed1 = seedPath[0];
            var path = GetPath(paths, seed1);
            for (int i = 1; i < seedPath.Count; i++)
            {
                int seed2 = seedPath[i];
                var path2 = GetPath(paths, seed2);
                int pivot = path.Contains(seed2) ? seed2 : seed1;
                var consensus = Align(path, path2, pivot);
                if (consensus.Count > 0) path = consensus;
                seed1 = seed2;
            }

            return path;
        }

        #endregion

        #region path alignment

        private int GetLength(int u) => u < 0 ? -u : _lengths[u / 2];

        private List<int> Align(List<int> path1, List<int> path2, int pivot) => Align(path1, path2, pivot, same: false, out _);

        /// <summary><c>align(lengths, path1, path2, pivot, orientation)</c>; <paramref name="same"/> is the <c>&amp;path1 == &amp;path2</c> test (a path aligned to itself).</summary>
        private List<int> Align(List<int> path1, List<int> path2, int pivot, bool same, out MpDir orientation)
        {
            orientation = MpDir.X;
            if (same)
            {
                // Ignore the trivial alignment when aligning a path to itself.
            }
            else if (path1.SequenceEqual(path2))
            {
                orientation = MpDir.B;
                return path1;
            }
            else
            {
                int at = IndexOfSub(path1, path2);
                if (at >= 0)
                {
                    if (at == 0) orientation = MpDir.R;
                    else orientation = at + path2.Count == path1.Count ? MpDir.F : MpDir.B;
                    return path1;
                }
            }

            if (!path1.Contains(pivot) || !path2.Contains(pivot))
            {
                int found = int.MinValue;
                foreach (int n in path2)
                {
                    if (n < 0) continue;
                    if (path2.Count(x => x == n) == 1 && path1.Count(x => x == n) == 1)
                    {
                        found = n;
                        break;
                    }
                }

                if (found == int.MinValue) return [];
                pivot = found;
            }

            int it2 = path2.IndexOf(pivot);
            if (!same && path2.IndexOf(pivot, it2 + 1) >= 0) throw Assertion("count(it2 + 1, path2.end(), pivot) == 0");
            var consensus = new List<int>();
            for (int it1 = path1.IndexOf(pivot); it1 >= 0; it1 = it1 + 1 < path1.Count ? path1.IndexOf(pivot, it1 + 1) : -1)
            {
                if (same && it1 == it2) continue;
                consensus = AlignPivots(path1, path2, it1, it2, out var o);
                if (consensus.Count > 0)
                {
                    orientation = o;
                    return consensus;
                }
            }

            return consensus;
        }

        private static int IndexOfSub(List<int> hay, List<int> needle)
        {
            if (needle.Count == 0) return 0;
            for (int i = 0; i + needle.Count <= hay.Count; i++)
            {
                bool eq = true;
                for (int j = 0; j < needle.Count && eq; j++) eq = hay[i + j] == needle[j];
                if (eq) return i;
            }

            return -1;
        }

        private List<int> AlignPivots(List<int> p1, List<int> p2, int pivot1, int pivot2, out MpDir orientation)
        {
            orientation = MpDir.X;
            if (p1[pivot1] != p2[pivot2]) throw Assertion("*pivot1 == *pivot2");
            int[] r1 = new int[pivot1 + 1], r2 = new int[pivot2 + 1];
            for (int i = 0; i <= pivot1; i++) r1[i] = p1[pivot1 - i];
            for (int i = 0; i <= pivot2; i++) r2[i] = p2[pivot2 - i];
            int[] f1 = p1.Skip(pivot1).ToArray(), f2 = p2.Skip(pivot2).ToArray();
            int[] bufR = new int[4 * (r1.Length + r2.Length) + 64], bufF = new int[4 * (f1.Length + f2.Length) + 64];
            int rout = 0, fout = 0;
            var alignedr = AlignSeq(r1, 0, r1.Length, r2, 0, r2.Length, bufR, ref rout);
            var alignedf = AlignSeq(f1, 0, f1.Length, f2, 0, f2.Length, bufF, ref fout);
            var consensus = new List<int>();
            if (alignedr == MpDir.X || alignedf == MpDir.X) return consensus;
            if (fout == 0 || rout == 0) throw Assertion("!alignment.empty()");
            for (int i = rout - 1; i >= 1; i--) consensus.Add(bufR[i]);
            for (int i = 0; i < fout; i++) consensus.Add(bufF[i]);
            int dirs = (int)alignedr << 2 | (int)alignedf;
            MpDir[] table =
            [
                MpDir.X, MpDir.X, MpDir.X, MpDir.X,
                MpDir.X, MpDir.B, MpDir.R, MpDir.R,
                MpDir.X, MpDir.F, MpDir.B, MpDir.F,
                MpDir.X, MpDir.F, MpDir.R, MpDir.B,
            ];
            orientation = table[dirs];
            if (orientation == MpDir.X) throw Assertion("orientation != DIR_X");
            return consensus;
        }

        // The recursive aligner operates on integer index "iterators" into arrays (the reverse alignment uses reversed copies), writing the consensus at buf[o...].

        private MpDir AlignSeq(int[] a1, int it1, int last1, int[] a2, int it2, int last2, int[] buf, ref int o)
        {
            if (it1 == last1 || it2 == last2) throw Assertion("it1 != last1 && it2 != last2");
            while (it1 != last1 && it2 != last2)
                if (!AlignOne(a1, ref it1, last1, a2, ref it2, last2, buf, ref o)) return MpDir.X;
            for (int i = it1; i < last1; i++) buf[o++] = a1[i];
            for (int i = it2; i < last2; i++) buf[o++] = a2[i];
            if (it1 == last1 && it2 == last2) return MpDir.B;
            if (it1 == last1) return MpDir.F;
            return it2 == last2 ? MpDir.R : MpDir.X;
        }

#pragma warning disable S2234 // the roles of the two sequences are swapped on purpose (alignAmbiguous(it2, it1))
        private bool AlignOne(int[] a1, ref int it1, int last1, int[] a2, ref int it2, int last2, int[] buf, ref int o)
        {
            int n1 = last1 - it1, n2 = last2 - it2;
            if (n1 <= n2 && EqualRange(a1, it1, last1, a2, it2))
            {
                for (int i = it1; i < last1; i++) buf[o++] = a1[i];
                it1 += n1;
                it2 += n1;
                return true;
            }

            if (n2 < n1 && EqualRange(a2, it2, last2, a1, it1))
            {
                for (int i = it2; i < last2; i++) buf[o++] = a2[i];
                it1 += n2;
                it2 += n2;
                return true;
            }

            bool amb1 = a1[it1] < 0, amb2 = a2[it2] < 0;
            if (amb1 && amb2)
                return -a1[it1] > -a2[it2]
                    ? AlignAmbiguous(a1, ref it1, last1, a2, ref it2, last2, buf, ref o)
                    : AlignAmbiguous(a2, ref it2, last2, a1, ref it1, last1, buf, ref o);
            if (amb1) return AlignAmbiguous(a1, ref it1, last1, a2, ref it2, last2, buf, ref o);
            if (amb2) return AlignAmbiguous(a2, ref it2, last2, a1, ref it1, last1, buf, ref o);
            buf[o++] = a1[it1];
            return a1[it1++] == a2[it2++];
        }

#pragma warning restore S2234

        private static bool EqualRange(int[] a, int first, int last, int[] b, int bfirst)
        {
            for (int i = first; i < last; i++)
                if (a[i] != b[bfirst + i - first]) return false;
            return true;
        }

        private bool AlignAmbiguous(int[] a1, ref int it1, int last1, int[] a2, ref int it2, int last2, int[] buf, ref int o)
        {
            if (it1 == last1 || a1[it1] >= 0 || it1 + 1 == last1 || it2 == last2) throw Assertion("alignAmbiguous preconditions");
            for (int it1e = it1; it1e != last1; ++it1e)
            {
                if (a1[it1e] < 0) continue;
                if (AlignAtSeed(a1, ref it1, it1e, last1, a2, ref it2, last2, buf, ref o)) return true;
            }

            return AlignCoordinates(a1, ref it1, last1, a2, ref it2, last2, buf, ref o);
        }

        private bool AlignAtSeed(int[] a1, ref int it1, int it1e, int last1, int[] a2, ref int it2, int last2, int[] buf, ref int o)
        {
            if (it1 == last1 || a1[it1] >= 0 || it1 + 1 == last1 || a1[it1e] < 0 || it2 == last2) throw Assertion("alignAtSeed preconditions");
            uint bestLen = uint.MaxValue;
            int bestIt2e = 0;
            for (int it2e = it2; (it2e = FindFrom(a2, it2e, last2, a1[it1e])) != last2; ++it2e)
            {
                int myOut = o;
                if (BuildConsensus(a1, it1, it1e, a2, it2, it2e, buf, ref myOut)
                    && AlignSeq(a1, it1e, last1, a2, it2e, last2, buf, ref myOut) != MpDir.X)
                {
                    uint len = (uint)(myOut - o);
                    if (len <= bestLen)
                    {
                        bestLen = len;
                        bestIt2e = it2e;
                    }
                }
            }

            if (bestLen == uint.MaxValue) return false;
            bool good = BuildConsensus(a1, it1, it1e, a2, it2, bestIt2e, buf, ref o);
            if (!good) throw Assertion("good");
            it1 = it1e;
            it2 = bestIt2e;
            return true;
        }

        /// <summary><c>find(first, last, value)</c>: the index of the first occurrence in [first, last), or last.</summary>
        private static int FindFrom(int[] a, int first, int last, int value)
        {
            for (int i = first; i < last; i++)
                if (a[i] == value) return i;
            return last;
        }

        private bool BuildConsensus(int[] a1, int it1, int it1e, int[] a2, int it2, int it2e, int[] buf, ref int o)
        {
            int it1b = it1 + 1;
            if (a1[it1b] < 0) throw Assertion("!it1b->ambiguous()");
            if (it1b == it1e)
            {
                for (int i = it2; i < it2e; i++) buf[o++] = a2[i];
                return true;
            }

            int it2a = it2e - 1;
            if (it2e == it2 || a2[it2a] >= 0) return false;
            uint ambiguous1 = (uint)-a1[it1];
            uint ambiguous2 = (uint)-a2[it2a];
            uint unambiguous1 = 0, unambiguous2 = 0;
            for (int i = it1b; i < it1e; i++) unambiguous1 += (uint)GetLength(a1[i]);
            for (int i = it2; i < it2a; i++) unambiguous2 += (uint)GetLength(a2[i]);
            if (ambiguous1 < unambiguous2 || ambiguous2 < unambiguous1) return false;
            uint n = Math.Max(1u, Math.Max(ambiguous2 - unambiguous1, ambiguous1 - unambiguous2));
            for (int i = it2; i < it2a; i++) buf[o++] = a2[i];
            buf[o++] = -(int)n;
            for (int i = it1b; i < it1e; i++) buf[o++] = a1[i];
            return true;
        }

        private bool AlignCoordinates(int[] a1, ref int first1, int last1, int[] a2, ref int first2, int last2, int[] buf, ref int result)
        {
            int outp = result;
            int ambiguous1 = 0, ambiguous2 = 0;
            int it1 = first1, it2 = first2;
            while (it1 != last1 && it2 != last2)
            {
                if (a1[it1] < 0)
                {
                    ambiguous1 += -a1[it1];
                    ++it1;
                    if (it1 == last1 || a1[it1] < 0) throw Assertion("!it1->ambiguous()");
                }

                if (a2[it2] < 0)
                {
                    ambiguous2 += -a2[it2];
                    ++it2;
                    if (it2 == last2 || a2[it2] < 0) throw Assertion("!it2->ambiguous()");
                }

                if (ambiguous1 > 0 && ambiguous2 > 0)
                {
                    if (ambiguous1 > ambiguous2)
                    {
                        buf[outp++] = -ambiguous2;
                        ambiguous1 -= ambiguous2;
                        ambiguous2 = 0;
                    }
                    else
                    {
                        buf[outp++] = -ambiguous1;
                        ambiguous2 -= ambiguous1;
                        ambiguous1 = 0;
                    }
                }
                else if (ambiguous1 > 0)
                {
                    ambiguous1 -= GetLength(a2[it2]);
                    buf[outp++] = a2[it2++];
                }
                else if (ambiguous2 > 0)
                {
                    ambiguous2 -= GetLength(a1[it1]);
                    buf[outp++] = a1[it1++];
                }
                else throw Assertion("false");

                if (ambiguous1 == 0 && ambiguous2 == 0) break;
                if (ambiguous1 < 0 || ambiguous2 < 0) return false;
            }

            if (ambiguous1 != 0 && ambiguous2 != 0) throw Assertion("ambiguous1 == 0 || ambiguous2 == 0");
            int ambiguous = ambiguous1 + ambiguous2;
            if (outp <= result) throw Assertion("out > result");
            if (buf[outp - 1] < 0)
            {
                if (ambiguous != 0) throw Assertion("ambiguous == 0");
            }
            else buf[outp++] = -Math.Max(1, ambiguous);
            first1 = it1;
            first2 = it2;
            result = outp;
            return true;
        }

        #endregion
    }

    #endregion
}
