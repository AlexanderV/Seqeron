namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The graph algorithms that ABySS shares between <c>MergePaths</c>, <c>PopBubbles</c> and <c>abyss-scaffold</c> (2.3.7; R23a): <c>depthFirstSearch</c> (<c>Graph/DepthFirstSearch.h</c>), <c>assembleDFS</c>
/// (<c>Graph/Assemble.h</c>), <c>find_transitive_edges</c> / <c>remove_transitive_edges</c> (<c>Graph/GraphAlgorithms.h</c>), <c>discoverBubbles</c> / <c>isBubble</c> / <c>longestPath</c> (<c>Graph/PopBubbles.h</c>),
/// <c>constrainedSearch</c> (<c>Graph/ConstrainedSearch.h</c>) and <c>pruneTips</c> (<c>Graph/ContigGraphAlgorithms.h</c>) on a contig graph: two vertices per contig (vertex = 2 id + sense), the edge (u, v)
/// implies (~v, ~u).
/// </summary>
public static partial class SequenceAssembler
{
    #region ABySS shared graph algorithms (R23a)

    /// <summary>The view of a <c>ContigGraph</c> that the shared algorithms need.</summary>
    private interface IAbyssGraph
    {
        /// <summary><c>num_vertices(g)</c> (removed vertices included).</summary>
        int NumVertices { get; }

        /// <summary>The out edges of <paramref name="u"/>: targets in insertion order.</summary>
        IReadOnlyList<int> Adj(int u);

        /// <summary>The distance property of the <paramref name="index"/>-th out edge of <paramref name="u"/>.</summary>
        int DistAt(int u, int index);

        /// <summary>The length property of vertex <paramref name="u"/>.</summary>
        uint Len(int u);

        /// <summary>The <c>vertex_removed</c> flag.</summary>
        bool IsRemoved(int u);

        /// <summary><c>ContigGraph::remove_edge(u, v)</c>: (u, v) and (~v, ~u) (every parallel edge).</summary>
        void RemoveEdge(int u, int v);
    }

    private static int InDeg(IAbyssGraph g, int u) => g.Adj(u ^ 1).Count;

    private static bool ContiguousOut(IAbyssGraph g, int u) => g.Adj(u).Count == 1 && InDeg(g, g.Adj(u)[0]) == 1;

    /// <summary>
    /// <c>depthFirstSearch</c>: first the vertices with in-degree 0, then those whose in edge is not contiguous, then the rest; the colour is kept per contig (<paramref name="perContig"/>, the
    /// <c>ContigIndexMap</c> of <c>assembleDFS</c>) or per vertex (the topological sort). With <paramref name="ss"/> the first two passes visit only every other (forward) vertex.
    /// </summary>
    private static void DepthFirstSearch(IAbyssGraph g, bool perContig, bool ss, Action<int>? discover, Action<int, int>? examineEdge, Action<int>? finish)
    {
        int n = g.NumVertices;
        var color = new byte[perContig ? n / 2 : n]; // 0 white, 1 gray, 2 black
        int Key(int v) => perContig ? v / 2 : v;

        void Visit(int s)
        {
            color[Key(s)] = 1;
            discover?.Invoke(s);
            var stack = new Stack<(int U, int Ei)>();
            int u = s, ei = 0;
            while (true)
            {
                var adj = g.Adj(u);
                if (ei < adj.Count)
                {
                    int v = adj[ei];
                    examineEdge?.Invoke(u, v);
                    if (color[Key(v)] == 0)
                    {
                        stack.Push((u, ei + 1));
                        u = v;
                        color[Key(u)] = 1;
                        discover?.Invoke(u);
                        ei = 0;
                    }
                    else ei++;
                }
                else
                {
                    color[Key(u)] = 2;
                    finish?.Invoke(u);
                    if (stack.Count == 0) break;
                    (u, ei) = stack.Pop();
                }
            }
        }

        int step = ss ? 2 : 1;
        for (int u = 0; u < n; u += step)
            if (color[Key(u)] == 0 && InDeg(g, u) == 0) Visit(u);
        for (int u = 0; u < n; u += step)
            if (color[Key(u)] == 0 && !ContiguousOut(g, u ^ 1)) Visit(u);

        for (int u = 0; u < n; u++)
            if (color[Key(u)] == 0) Visit(u);
    }

    /// <summary><c>assembleDFS</c>: the maximal unambiguous paths (at least two vertices).</summary>
    private static List<List<int>> AssembleDfs(IAbyssGraph g, bool ss = false)
    {
        var result = new List<List<int>>();
        var path = new List<int>();

        void FinishContig()
        {
            if (path.Count > 1) result.Add([.. path]);
            path.Clear();
        }

        DepthFirstSearch(g, true, ss, u => path.Add(u), (u, v) =>
        {
            if (!(g.Adj(u).Count == 1 && InDeg(g, v) == 1)) FinishContig();
        }, _ => FinishContig());
        return result;
    }

    /// <summary><c>find_transitive_edges</c>: the edges (u, w) for which an intermediate vertex v with the edges (u, v) and (v, w) exists (exactly one intermediate vertex).</summary>
    private static List<(int U, int V)> FindTransitiveEdges(IAbyssGraph g)
    {
        var seen = new bool[g.NumVertices];
        var transitive = new List<(int, int)>();
        for (int u = 0; u < g.NumVertices; u++)
        {
            if (g.IsRemoved(u)) continue;
            foreach (int v in g.Adj(u)) seen[v] = false;
            foreach (int v in g.Adj(u))
            {
                if (u == v) continue;
                foreach (int w in g.Adj(v))
                {
                    if (v == w) continue;
                    seen[w] = true;
                }
            }

            foreach (int v in g.Adj(u))
                if (seen[v]) transitive.Add((u, v));
        }

        return transitive;
    }

    /// <summary><c>remove_transitive_edges</c>.</summary>
    private static void RemoveTransitiveEdges(IAbyssGraph g)
    {
        foreach (var (u, v) in FindTransitiveEdges(g)) g.RemoveEdge(u, v);
    }

    #region constrained search

    private const uint AbyssMaxCost = 100000;
    private const int AbyssMaxPaths = 200;
    private const int AbyssSatisfied = int.MaxValue;

    private static void SetConstraint(List<(int Node, int Dist)> constraints, int index, int dist) => constraints[index] = (constraints[index].Node, dist);

    /// <summary>A pending step of <see cref="ConstrainedSearchPaths"/>: either the constraint <c>Ci</c> to restore, or the next edge of <c>U</c> to follow.</summary>
    private record struct AbyssSearchFrame(int U, int Next, int NextConstraint, int Satisfied, int Distance, int Ci, int Constraint);

    /// <summary>
    /// <c>constrainedSearch</c>: the paths from <paramref name="start"/> through the graph that satisfy the (sorted by node) constraints, added to
    /// <paramref name="solutions"/> until the search ends or exits early. The recursion of the original on an explicit stack: on a cycle of short contigs its depth reaches <paramref name="maxCost"/>
    /// (100000 by default), more than a thread stack holds (<c>abyss-pe</c> runs <c>SimpleGraph</c> with a 64 MB stack).
    /// </summary>
    private static void ConstrainedSearchPaths(IAbyssGraph g, int start, List<(int Node, int Dist)> constraints, List<(int Node, int Dist)> queue,
        List<List<int>> solutions, ref uint visited, uint maxCost)
    {
        var path = new List<int>();
        var stack = new Stack<AbyssSearchFrame>();
        if (!Enter(start, 0, 0, 0, ref visited)) return;
        while (stack.Count > 0)
        {
            var f = stack.Pop();
            if (f.Ci >= 0)
            {
                SetConstraint(constraints, f.Ci, f.Constraint);
                continue;
            }

            var adj = g.Adj(f.U);
            if (f.Next == adj.Count)
            {
                path.RemoveAt(path.Count - 1);
                continue;
            }

            stack.Push(f with { Next = f.Next + 1 });
            path[^1] = adj[f.Next];
            if (!Enter(f.U, f.NextConstraint, f.Satisfied, f.Distance + g.DistAt(f.U, f.Next), ref visited)) return;
        }

        // the body of the recursive function up to its loop over the edges
        bool Enter(int u, int nextConstraint, int satisfied, int distance, ref uint cost)
        {
            while (true)
            {
                if (satisfied >= constraints.Count) throw new InvalidOperationException("constrainedSearch assertion failed: satisfied < constraints.size()");
                if (path.Count == 0) break;
                int v = path[^1];
                int ci = constraints.FindIndex(c => c.Node == v);
                if (ci >= 0 && constraints[ci].Dist != AbyssSatisfied)
                {
                    if (distance > constraints[ci].Dist) return true; // This constraint cannot be met.
                    if (++satisfied == constraints.Count)
                    {
                        solutions.Add([.. path]);
                        return solutions.Count <= AbyssMaxPaths;
                    }

                    stack.Push(new AbyssSearchFrame(0, 0, 0, 0, 0, ci, constraints[ci].Dist));
                    SetConstraint(constraints, ci, AbyssSatisfied);
                    continue;
                }

                if (++cost >= maxCost) return false; // Too complex.
                while (distance > queue[nextConstraint].Dist && constraints.Find(c => c.Node == queue[nextConstraint].Node).Dist == AbyssSatisfied) ++nextConstraint;
                if (distance > queue[nextConstraint].Dist) return true; // This constraint cannot be met.
                distance += (int)g.Len(v);
                u = v;
                break;
            }

            path.Add(0);
            stack.Push(new AbyssSearchFrame(u, 0, nextConstraint, satisfied, distance, -1, 0));
            return true;
        }
    }

    /// <summary><c>constrainedSearch(g, v, constraints, paths, cost)</c>: sorts the constraints by node, searches from <paramref name="v"/>; <paramref name="cost"/> counts the visited vertices.</summary>
    private static List<List<int>> ConstrainedSearch(IAbyssGraph g, int v, List<(int Node, int Dist)> constraints, out uint cost, uint maxCost = AbyssMaxCost)
    {
        cost = 0;
        var paths = new List<List<int>>();
        if (constraints.Count == 0) return paths;
        constraints.Sort((a, b) => a.Node != b.Node ? a.Node.CompareTo(b.Node) : a.Dist.CompareTo(b.Dist));
        var queue = constraints.OrderBy(c => c.Dist).ToList(); // sort by distance (std::sort: ties unordered; the queue only gives the nearest deadline)
        ConstrainedSearchPaths(g, v, constraints, queue, paths, ref cost, maxCost);
        return paths;
    }

    #endregion

    #region bubbles

    /// <summary><c>topologicalSort</c>: reverse finishing order of a per-vertex depth-first search.</summary>
    private static int[] TopologicalSort(IAbyssGraph g)
    {
        var topo = new int[g.NumVertices];
        int pos = topo.Length - 1;
        DepthFirstSearch(g, false, false, null, null, u => topo[pos--] = u);
        return topo;
    }

    /// <summary><c>isBubble</c>: the vertices [first, last) of <paramref name="topo"/> form a bubble.</summary>
    private static bool IsBubble(IAbyssGraph g, int[] topo, int first, int last)
    {
        if (last - first <= 1) throw new InvalidOperationException("isBubble assertion failed: last - first > 1");
        if (last - first == 2) return false; // unambiguous edge
        if (topo[first] == (topo[last - 1] ^ 1)) return false; // palindrome
        var targets = new HashSet<int> { topo[first] };
        for (int i = first; i < last - 1; i++)
            foreach (int v in g.Adj(topo[i])) targets.Add(v);
        var sources = new HashSet<int> { topo[last - 1] };
        for (int i = first + 1; i < last; i++)
            foreach (int t in g.Adj(topo[i] ^ 1)) sources.Add(t ^ 1); // in_edges(v): the complements of the out edges of ~v
        var bubble = new HashSet<int>();
        for (int i = first; i < last; i++) bubble.Add(topo[i]);
        return sources.SetEquals(bubble) && targets.SetEquals(bubble);
    }

    /// <summary><c>discoverBubbles</c>: the vertex sequences (in topological order) of the bubbles.</summary>
    private static List<List<int>> DiscoverBubbles(IAbyssGraph g)
    {
        var topo = TopologicalSort(g);
        var bubbles = new List<List<int>>();
        int first = 0;
        while (first < topo.Length)
        {
            int start = first++;
            int sum = g.Adj(topo[start]).Count;
            if (sum < 2) continue;
            for (int it = start + 1; it < topo.Length; it++)
            {
                int indeg = InDeg(g, topo[it]);
                int outdeg = g.Adj(topo[it]).Count;
                sum -= indeg;
                if (indeg == 0 || sum < 0) break;
                if (sum == 0)
                {
                    int last = it + 1;
                    if (IsBubble(g, topo, start, last))
                    {
                        bubbles.Add(topo.Skip(start).Take(last - start).ToList());
                        first = it; // first = it - 1, then ++first
                    }

                    break;
                }

                if (outdeg == 0) break;
                sum += outdeg;
            }
        }

        return bubbles;
    }

    /// <summary><c>longestPath</c>: the length of the longest path through the bubble (edge weight = distance + length of the target, default 0 for unseen vertices as the <c>unordered_map</c> operator[] gives).</summary>
    private static int LongestPath(IAbyssGraph g, List<int> topo)
    {
        var distance = new Dictionary<int, int> { [topo[0]] = 0 };
        int Get(int v) => distance.GetValueOrDefault(v);
        foreach (int u in topo)
        {
            var adj = g.Adj(u);
            for (int i = 0; i < adj.Count; i++)
            {
                int v = adj[i];
                int weight = g.DistAt(u, i) + (int)g.Len(v);
                if (weight < 0) throw new InvalidOperationException("EdgeWeightMap assertion failed: weight >= 0");
                int du = Get(u);
                distance[v] = Math.Max(Get(v), du + weight);
            }
        }

        int last = topo[^1];
        return Get(last) - (int)g.Len(last);
    }

    #endregion


    #region assemble (ContigGraphAlgorithms.h)

    /// <summary><c>assemble(g, out)</c> / <c>assemble_stranded</c>: merges every maximal unambiguous path (not through a palindromic edge; with <paramref name="strandSpecific"/> only between forward vertices) into a new vertex and removes its contigs; returns the paths.</summary>
    private static List<List<int>> AssembleContigGraph(PoGraph g, bool strandSpecific)
    {
        bool ContigOut(int u) => g.Out[u].Count == 1 && g.InDegree(g.Out[u][0]) == 1;
        bool Pred(int u, int v) => u != (v ^ 1) && (!strandSpecific || ((u & 1) == 0 && (v & 1) == 0));
        var paths = new List<List<int>>();
        int end = g.NumVertices;
        for (int u = 0; u < end; u++)
        {
            if (!ContigOut(u) || ContigOut(u ^ 1) || !Pred(u, g.Out[u][0])) continue;
            var path = new List<int>();
            int x = u;
            while (ContigOut(x))
            {
                int t = g.Out[x][0];
                if (!Pred(x, t)) break;
                path.Add(x);
                x = t;
            }

            path.Add(x);
            if (path.Count < 2 || path[0] == path[^1]) throw new InvalidOperationException("assemble_if assertion failed: path.size() >= 2 && front != back");
            g.Merge(path);
            g.RemoveVertexIfUnambiguous(path);
            paths.Add(path);
        }

        return paths;
    }

    #region shared ContigGraph helpers

    /// <summary>ABySS <c>ContigNode</c> output: <c>name+</c> / <c>name-</c> of vertex <c>2·contig + orientation</c>, <c>nN</c> for a gap (negative vertex).</summary>
    private static string AbyssNodeName(IReadOnlyList<string> names, int node)
    {
        if (node < 0) return $"{-node}N";
        return names[node / 2] + (((node & 1) == 1) ? "-" : "+");
    }

    /// <summary>A path token of ABySS (the inverse of <see cref="AbyssNodeName"/>); <paramref name="idOf"/> returns a negative id for an unknown contig name.</summary>
    private static int AbyssParsePathNode(string t, Func<string, int> idOf, Func<string, InvalidOperationException> assertion)
    {
        char c = t[^1];
        string name = t[..^1];
        if (name.Length == 0) throw new ArgumentException($"invalid path node '{t}'.");
        if (c == 'N')
        {
            if (!uint.TryParse(name, System.Globalization.NumberStyles.None, System.Globalization.CultureInfo.InvariantCulture, out uint n) || n == 0) throw assertion("n > 0");
            return -(int)n;
        }

        if (c is not ('+' or '-')) throw assertion("c == '+' || c == '-' || c == 'N'");
        int id = idOf(name);
        if (id < 0) throw new ArgumentException($"error: unexpected ID: `{name}'");
        return 2 * id + (c == '-' ? 1 : 0);
    }

    /// <summary><c>operator&lt;</c> of two contig paths: lexicographic on the vertex ids, a prefix first.</summary>
    private static int AbyssComparePaths(List<int> a, List<int> b)
    {
        int n = Math.Min(a.Count, b.Count);
        for (int i = 0; i < n; i++)
            if (a[i] != b[i]) return a[i] < b[i] ? -1 : 1;
        return a.Count.CompareTo(b.Count);
    }

    /// <summary>The largest numeric contig name (0 when none): the start of <c>createContigName</c>.</summary>
    private static uint AbyssMaxNumericName(IReadOnlyList<string> names)
    {
        uint max = 0;
        foreach (string n in names)
            if (uint.TryParse(n, System.Globalization.NumberStyles.None, System.Globalization.CultureInfo.InvariantCulture, out uint v) && v > max) max = v;
        return max;
    }

    /// <summary>The FASTA records of a contig file as the ContigGraph tools read them: <paramref name="record"/> gets the first word of each header and the concatenated, trimmed lines.</summary>
    private static void AbyssReadContigRecords(string fastaText, Action<string, string> record)
    {
        string? name = null;
        var seq = new System.Text.StringBuilder();
        void Flush()
        {
            if (name == null) return;
            record(name, seq.ToString());
            seq.Clear();
        }

        foreach (string raw in fastaText.Split('\n'))
        {
            string line = raw.TrimEnd('\r');
            if (line.StartsWith('>'))
            {
                Flush();
                name = line[1..].Split([' ', '\t'], 2)[0];
            }
            else if (name != null) seq.Append(line.Trim());
        }

        Flush();
    }

    /// <summary><c>DG::remove_edge</c>: removes every parallel (<paramref name="u"/>, <paramref name="target"/>) edge of the adjacency lists and its properties.</summary>
    private static void AbyssRemoveDirectedEdges<TEdge>(List<List<int>> outs, List<List<TEdge>> properties, int u, int target)
    {
        for (int i = outs[u].Count - 1; i >= 0; i--)
        {
            if (outs[u][i] != target) continue;
            outs[u].RemoveAt(i);
            properties[u].RemoveAt(i);
        }
    }

    /// <summary><c>ContigGraph::clear_out_edges</c>: removes the out-edges of <paramref name="u"/> and their complements.</summary>
    private static void AbyssClearOutEdges<TEdge>(List<List<int>> outs, List<List<TEdge>> properties, int u)
    {
        foreach (int v in outs[u].ToList())
        {
            int vc = v ^ 1;
            if (vc != u) AbyssRemoveDirectedEdges(outs, properties, vc, u ^ 1); // G::remove_edge(vc, uc) removes every parallel edge
        }

        outs[u].Clear();
        properties[u].Clear();
    }

    #endregion

    /// <summary><c>createContigName</c>: the counter starts at one plus the largest numeric contig name of the graph.</summary>
    private static string CreateAbyssContigName(PoGraph g, ref long next)
    {
        if (next == 0)
        {
            next = g.ContigNames.Count == 0 ? 0 : 1 + (long)AbyssMaxNumericName(g.ContigNames);
        }

        return (next++).ToString(System.Globalization.CultureInfo.InvariantCulture);
    }

    #endregion

    #endregion
}
