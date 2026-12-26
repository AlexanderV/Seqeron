using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>Switches of <c>sga scaffold</c> with the defaults of SGA 0.10.15.</summary>
public sealed record SgaScaffoldOptions
{
    /// <summary><c>-m</c> (0): only contigs of at least this length are used.</summary>
    public int MinContigLength { get; init; }

    /// <summary><c>-u</c> (20): contigs with an A-statistic above this are unique.</summary>
    public double UniqueAStatistic { get; init; } = 20.0;

    /// <summary><c>-c</c>: contigs with a lower estimated copy number are removed. The default is the <c>0.3f</c> of the code (the help text of the program says 0.5).</summary>
    public double MinCopyNumber { get; init; } = 0.3f;

    /// <summary><c>-s</c> (0 = off): collapse structural variation smaller than this.</summary>
    public int MaxSvSize { get; init; }

    /// <summary><c>--remove-conflicting</c>: remove contigs with disagreeing distance estimates.</summary>
    public bool RemoveConflicting { get; init; }

    /// <summary><c>--strict</c>: transitive reduction, cycle destruction and no polymorphism removal or link validation.</summary>
    public bool Strict { get; init; }
}

/// <summary>Result of <see cref="SequenceAssembler.SgaScaffold"/>.</summary>
/// <param name="Scaffolds">Text of the <c>.scaf</c> file: one scaffold per line, the first contig then <c>id,distance,sd,direction,orientation,type</c> links.</param>
/// <param name="ScaffoldCount">Scaffolds written (singletons included).</param>
/// <param name="ContigCount">Contigs in the written scaffolds.</param>
/// <param name="SingletonCount">Scaffolds of one contig.</param>
/// <param name="CycleVertices">Contigs disconnected by the strict cycle check (the <c>scaffold.cycles.out</c> file).</param>
public sealed record SgaScaffoldResult(string Scaffolds, int ScaffoldCount, int ContigCount, int SingletonCount, IReadOnlyList<string> CycleVertices);

public static partial class SequenceAssembler
{
    #region sga scaffold (SGA/scaffold.cpp, Scaffold/*.cpp)

    private enum ScafClass { Unknown, Unique, Repeat, Polymorphic }

    private enum ScafLinkType { DistanceEstimate, Reference, Inferred, None }

    private sealed record ScafLink(string Endpoint, bool Antisense, bool Reverse, int Distance, double StdDev, int SeqLength, ScafLinkType Type)
    {
        public override string ToString() =>
            string.Create(CultureInfo.InvariantCulture, $"{Endpoint},{Distance},{CppDouble(StdDev)},{(Antisense ? 1 : 0)},{(Reverse ? 1 : 0)},{Type switch { ScafLinkType.DistanceEstimate => 'D', ScafLinkType.Reference => 'R', ScafLinkType.Inferred => 'I', _ => 'N' }}");
    }

    private sealed class ScafVertex
    {
        public required string Id;
        public int Order;                  // creation order (std::set<ScaffoldVertex*> order of the program)
        public int Length;
        public double AStatistic;
        public double CopyNumber = -1.0;
        public ScafClass Class = ScafClass.Unknown;
        public SgColor Color = SgColor.White;
        public bool Conflicting;
        public List<ScafEdge> Edges = new();

        public List<ScafEdge> EdgesIn(bool antisense) => Edges.Where(e => e.Antisense == antisense).ToList();
    }

    private sealed class ScafEdge
    {
        public ScafVertex End = null!;
        public ScafEdge Twin = null!;
        public ScafLink Link = null!;
        public SgColor Color = SgColor.White;

        public ScafVertex Start => Twin.End;
        public bool Antisense => Link.Antisense;
        public bool Reverse => Link.Reverse;
    }

    private sealed class ScafGraph
    {
        // google::sparse_hash_map<string, ScaffoldVertex*, std::hash<string>>: the iteration order of the SGA vertex-table model
        private readonly SgaHashVertexTable _order = new();
        private readonly Dictionary<string, ScafVertex> _vertices = new(StringComparer.Ordinal);

        public void Add(string id, int length)
        {
            if (_vertices.ContainsKey(id))
                return;
            _vertices[id] = new ScafVertex { Id = id, Length = length, Order = _vertices.Count };
            _order.Add(id, new SgaVertex { Id = id });
        }

        public ScafVertex? Get(string id) => _vertices.GetValueOrDefault(id);

        public List<ScafVertex> Vertices() => _order.Values().Select(v => _vertices[v.Id]).ToList();

        public void DeleteVertices(ScafClass c)
        {
            foreach (var v in Vertices())
            {
                if (v.Class != c)
                    continue;
                DeleteEdgesAndTwins(v);
                _order.Remove(v.Id);
                _vertices.Remove(v.Id);
            }
        }

        public void SetEdgeColors(SgColor c)
        {
            foreach (var v in _vertices.Values)
                foreach (var e in v.Edges)
                    e.Color = c;
        }

        public void SetVertexColors(SgColor c)
        {
            foreach (var v in _vertices.Values)
                v.Color = c;
        }

        public void DeleteEdgesByColor(SgColor c)
        {
            foreach (var v in Vertices())
                foreach (var e in v.Edges.Where(e => e.Color == c).ToList())
                    if (v.Edges.Contains(e))
                        DeleteEdgeAndTwin(v, e);
        }

        public static void DeleteEdgesAndTwins(ScafVertex v)
        {
            foreach (var e in v.Edges.ToList())
                e.End.Edges.Remove(e.Twin);
            v.Edges.Clear();
        }

        public static void DeleteEdgesAndTwins(ScafVertex v, bool antisense)
        {
            var kept = new List<ScafEdge>();
            foreach (var e in v.Edges.ToList())
            {
                if (e.Antisense == antisense || (e.End == v && e.Twin.Antisense == antisense))
                {
                    if (e.End != v)
                        e.End.Edges.Remove(e.Twin);
                }
                else
                {
                    kept.Add(e);
                }
            }

            v.Edges = kept;
        }

        public static void DeleteEdgeAndTwin(ScafVertex v, ScafEdge e)
        {
            e.End.Edges.Remove(e.Twin);
            v.Edges.Remove(e);
        }
    }

    /// <summary>
    /// <c>sga scaffold</c> (SGA 0.10.15): orders and orients contigs into scaffolds from paired-end and mate-pair distance estimates (the <c>.de</c> files of ABySS <c>DistanceEst</c>,
    /// see <see cref="AbyssDistanceEst"/>) and, optionally, the A-statistic file of <c>sga-astat.py</c>. Vertices are kept in the bucket order of the program's hash map, so the <c>.scaf</c> text equals the program's.
    /// </summary>
    /// <param name="contigs">Contigs (id and sequence).</param>
    /// <param name="pairedEndEstimates">Texts of the <c>--pe</c> files.</param>
    /// <param name="matePairEstimates">Texts of the <c>--mate-pair</c> files.</param>
    /// <param name="aStatistic">Text of the <c>-a</c> file (6 tab-separated columns; columns 5 and 6 are copy number and A-statistic), or null.</param>
    /// <param name="options">Switches (null = program defaults).</param>
    /// <exception cref="FormatException">A distance estimate or A-statistic line is malformed (the program exits).</exception>
    /// <exception cref="InvalidOperationException">An estimate links a contig to itself (the program asserts).</exception>
    public static SgaScaffoldResult SgaScaffold(
        IReadOnlyList<SgaRead> contigs, IReadOnlyList<string>? pairedEndEstimates = null, IReadOnlyList<string>? matePairEstimates = null,
        string? aStatistic = null, SgaScaffoldOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(contigs);
        var opt = options ?? new SgaScaffoldOptions();
        var graph = new ScafGraph();
        foreach (var c in contigs)
        {
            if (c.Id is null || c.Sequence is null)
                throw new ArgumentException("A contig has a null id or sequence.", nameof(contigs));
            if (c.Sequence.Length >= opt.MinContigLength)
                graph.Add(c.Id, c.Sequence.Length);
        }

        foreach (string text in pairedEndEstimates ?? [])
            ScafLoadEstimates(graph, text, matePair: false);
        foreach (string text in matePairEstimates ?? [])
            ScafLoadEstimates(graph, text, matePair: true);

        if (aStatistic != null)
        {
            ScafLoadAStatistic(graph, aStatistic);
            foreach (var v in graph.Vertices())
            {
                if (v.Class == ScafClass.Repeat)
                    continue;
                v.Class = v.AStatistic > opt.UniqueAStatistic ? ScafClass.Unique : ScafClass.Repeat;
                if (v.CopyNumber < opt.MinCopyNumber)
                    v.Class = ScafClass.Repeat;
            }
        }

        graph.DeleteVertices(ScafClass.Repeat);
        if (opt.RemoveConflicting)
        {
            foreach (var v in graph.Vertices())
                if (v.Conflicting)
                    v.Class = ScafClass.Repeat;
            graph.DeleteVertices(ScafClass.Repeat);
        }

        var cycleVertices = new List<string>();
        if (opt.Strict)
        {
            ScafTransitiveReduction(graph);
            ScafDestroyStrictCycles(graph, cycleVertices);
            ScafRemoveMultiEdges(graph);
        }
        else
        {
            bool changed;
            do
                changed = ScafRemovePolymorphisms(graph);
            while (changed);
            if (opt.MaxSvSize > 0)
                ScafResolveStructuralVariation(graph, opt.MaxSvSize);
            ScafValidateLinks(graph);
            graph.DeleteVertices(ScafClass.Repeat);
            ScafRemoveInternalCycles(graph);
        }

        ScafMakeScaffolds(graph);
        ScafRemoveMultiEdges(graph);
        var (text2, scaffolds, count, singletons) = ScafWrite(graph);
        return new SgaScaffoldResult(text2, scaffolds, count, singletons, cycleVertices);
    }

    private static string[] ScafLines(string text)
    {
        var lines = text.Split('\n');
        return lines.Length > 0 && lines[^1].Length == 0 ? lines[..^1] : lines;
    }

    private static void ScafLoadEstimates(ScafGraph graph, string text, bool matePair)
    {
        ArgumentNullException.ThrowIfNull(text);
        foreach (string line in ScafLines(text))
        {
            if (line.StartsWith("Mate", StringComparison.Ordinal))
                throw new FormatException("SGA assertion line.substr(0,4) != \"Mate\" failed.");
            var fields = line.Split(' ').ToList();
            if (fields.Count > 1 && fields[^1].Length == 0)
                fields.RemoveAt(fields.Count - 1);
            string root = fields[0];
            bool antisense = false; // the sense contigs are listed first
            for (int i = 1; i < fields.Count; i++)
            {
                string record = fields[i];
                if (record == ";")
                {
                    antisense = !antisense;
                    continue;
                }

                var parts = record.Split(',');
                if (parts.Length != 4 || parts[0].Length == 0)
                    throw new FormatException($"Distance Estimate record is not formatted correctly: {record}");
                string id = parts[0][..^1];
                bool reverse = parts[0][^1] != '+';
                if (!int.TryParse(parts[1], NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out int distance)
                    || !int.TryParse(parts[2], NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out _)
                    || !double.TryParse(parts[3], NumberStyles.Float, CultureInfo.InvariantCulture, out double stdDev))
                    throw new FormatException($"Distance Estimate record is not formatted correctly: {record}");

                var v1 = graph.Get(root);
                var v2 = graph.Get(id);
                if (v1 == null || v2 == null)
                    continue;
                if (v1 == v2)
                    throw new InvalidOperationException($"Self-edges are not allowed ({root}).");

                var link1 = new ScafLink(id, antisense, reverse, distance, stdDev, v2.Length, ScafLinkType.DistanceEstimate);
                var link2 = new ScafLink(root, !(reverse ? !antisense : antisense), reverse, distance, stdDev, v1.Length, ScafLinkType.DistanceEstimate);
                var existing = v1.Edges.FirstOrDefault(e => e.End.Id == id && e.Link.Type == ScafLinkType.DistanceEstimate);
                if (existing != null)
                {
                    if (!matePair && existing.Link.StdDev < stdDev)
                    {
                        existing.Link = link1;
                        existing.Twin.Link = link2;
                    }
                    else if (Math.Abs(existing.Link.Distance - link1.Distance) > 100)
                    {
                        v1.Conflicting = true;
                        v2.Conflicting = true;
                    }
                }
                else
                {
                    var e1 = new ScafEdge { End = v2, Link = link1 };
                    var e2 = new ScafEdge { End = v1, Link = link2 };
                    e1.Twin = e2;
                    e2.Twin = e1;
                    v1.Edges.Add(e1);
                    v2.Edges.Add(e2);
                }
            }
        }
    }

    private static void ScafLoadAStatistic(ScafGraph graph, string text)
    {
        foreach (string line in ScafLines(text))
        {
            var fields = line.Split('\t');
            if (fields.Length != 6)
                throw new FormatException("SGA assertion fields.size() == 6 failed (A-statistic file).");
            var v = graph.Get(fields[0]);
            if (v == null)
                continue;
            v.CopyNumber = double.TryParse(fields[4], NumberStyles.Float, CultureInfo.InvariantCulture, out double cn) ? cn : 0;
            v.AStatistic = double.TryParse(fields[5], NumberStyles.Float, CultureInfo.InvariantCulture, out double a) ? a : 0;
        }
    }

    private static void ScafRemoveMultiEdges(ScafGraph graph)
    {
        foreach (var v in graph.Vertices())
            foreach (bool dir in new[] { false, true })
                if (v.EdgesIn(dir).Count > 1)
                    ScafGraph.DeleteEdgesAndTwins(v, dir);
    }

    /// <summary><c>ScaffoldPolymorphismVisitor</c> (one pass): the lower-copy member of an ambiguously ordered pair of low total copy number is removed.</summary>
    private static bool ScafRemovePolymorphisms(ScafGraph graph)
    {
        bool modified = false;
        foreach (var v in graph.Vertices())
        {
            if (v.Class == ScafClass.Repeat)
                continue;
            foreach (bool dir in new[] { false, true })
            {
                var edges = v.EdgesIn(dir);
                if (edges.Count <= 1)
                    continue;
                modified = ScafMarkPolymorphic(edges) || modified;
                break;
            }
        }

        graph.DeleteVertices(ScafClass.Polymorphic);
        return modified;
    }

    private static bool ScafMarkPolymorphic(List<ScafEdge> edges)
    {
        for (int i = 0; i < edges.Count; i++)
        {
            for (int j = i + 1; j < edges.Count; j++)
            {
                double mean = edges[i].Link.Distance - edges[j].Link.Distance;
                double variance = Math.Pow(edges[i].Link.StdDev, 2.0) + Math.Pow(edges[j].Link.StdDev, 2.0);
                double t = (0.0 - mean) / (Math.Sqrt(variance) * MathF.Sqrt(2.0f));
                double closer = 0.5 * (1 + Infrastructure.StatisticsHelper.ErfFdlibm(t));
                double wrong = 1.0 - Math.Max(closer, 1.0 - closer);
                if (!(wrong > 0.01))
                    continue;
                var a = edges[i].End;
                var b = edges[j].End;
                if (a.CopyNumber + b.CopyNumber < 1.5)
                {
                    (a.CopyNumber < b.CopyNumber ? a : b).Class = ScafClass.Polymorphic;
                    return true;
                }
            }
        }

        return false;
    }

    /// <summary><c>ScaffoldLinkValidator(100, 0.05)</c>: the edges of a direction whose contigs would overlap by 400 bases or more are cut.</summary>
    private static void ScafValidateLinks(ScafGraph graph)
    {
        graph.SetEdgeColors(SgColor.White);
        foreach (var v in graph.Vertices())
        {
            if (v.Class == ScafClass.Repeat)
                continue;
            foreach (bool dir in new[] { false, true })
            {
                var edges = v.EdgesIn(dir);
                if (edges.Count <= 1)
                    continue;
                int longest = 0;
                for (int i = 0; i < edges.Count; i++)
                    for (int j = i + 1; j < edges.Count; j++)
                    {
                        var a = edges[i].Link;
                        var b = edges[j].Link;
                        int start = Math.Max(a.Distance, b.Distance);
                        int end = Math.Min(a.Distance + a.SeqLength - 1, b.Distance + b.SeqLength - 1);
                        if (start <= end)
                            longest = Math.Max(longest, end - start + 1);
                    }

                if (longest < 400)
                    continue;
                foreach (var e in edges)
                {
                    e.Color = SgColor.Black;
                    foreach (var back in e.End.Edges)
                        if (back.Antisense == e.Twin.Antisense)
                            back.Color = SgColor.Black;
                }
            }
        }

        graph.DeleteEdgesByColor(SgColor.Black);
    }

    /// <summary><c>ScaffoldSearchTree::connectedComponents</c>: breadth first from the vertices in graph order.</summary>
    private static List<List<ScafVertex>> ScafConnectedComponents(ScafGraph graph)
    {
        var all = graph.Vertices();
        var components = new List<List<ScafVertex>>();
        foreach (var v in all)
            v.Color = SgColor.White;
        foreach (var root in all)
        {
            if (root.Color == SgColor.Black)
                continue;
            var component = new List<ScafVertex>();
            var queue = new Queue<ScafVertex>();
            root.Color = SgColor.Gray;
            queue.Enqueue(root);
            while (queue.Count > 0)
            {
                var v = queue.Dequeue();
                component.Add(v);
                v.Color = SgColor.Black;
                foreach (var e in v.Edges)
                {
                    if (e.End.Color == SgColor.White)
                    {
                        e.End.Color = SgColor.Gray;
                        queue.Enqueue(e.End);
                    }
                }
            }

            components.Add(component);
        }

        foreach (var v in all)
            v.Color = SgColor.White;
        return components;
    }

    private static List<ScafVertex> ScafTerminals(List<ScafVertex> component) =>
        component.Where(v => !v.Edges.Any(e => e.Antisense) || !v.Edges.Any(e => !e.Antisense)).ToList();

    private static void ScafRemoveInternalCycles(ScafGraph graph)
    {
        bool done = false;
        while (!done)
        {
            bool found = false;
            graph.SetVertexColors(SgColor.White);
            foreach (var component in ScafConnectedComponents(graph))
            {
                if (component.Count == 1)
                    continue;
                foreach (var terminal in ScafTerminals(component))
                {
                    var back = ScafCheckInternalCycle(terminal);
                    if (back == null)
                        continue;
                    back.Start.Class = ScafClass.Repeat;
                    back.End.Class = ScafClass.Repeat;
                    found = true;
                    break;
                }
            }

            if (found)
                graph.DeleteVertices(ScafClass.Repeat);
            else
                done = true;
        }
    }

    private static ScafEdge? ScafCheckInternalCycle(ScafVertex start)
    {
        bool hasAntisense = start.Edges.Any(e => e.Antisense);
        if (start.Edges.Count == 0)
            return null;
        var visited = new List<ScafVertex> { start };

        // iterative form of _cycleDFS
        var stack = new Stack<(ScafVertex Vertex, List<ScafEdge> Edges, int Next)>();
        start.Color = SgColor.Gray;
        stack.Push((start, start.EdgesIn(hasAntisense), 0));
        ScafEdge? back = null;
        while (stack.Count > 0 && back == null)
        {
            var (v, edges, next) = stack.Pop();
            if (next >= edges.Count)
            {
                v.Color = SgColor.Black;
                continue;
            }

            stack.Push((v, edges, next + 1));
            var e = edges[next];
            if (e.End.Color == SgColor.Gray)
            {
                back = e;
            }
            else if (e.End.Color == SgColor.White)
            {
                visited.Add(e.End);
                e.End.Color = SgColor.Gray;
                stack.Push((e.End, e.End.EdgesIn(!e.Twin.Antisense), 0));
            }
        }

        foreach (var v in visited)
            v.Color = SgColor.White;
        return back;
    }

    private static void ScafDestroyStrictCycles(ScafGraph graph, List<string> written)
    {
        bool done = false;
        while (!done)
        {
            done = true;
            graph.SetVertexColors(SgColor.White);
            graph.SetEdgeColors(SgColor.White);
            foreach (var component in ScafConnectedComponents(graph))
            {
                if (component.Count == 1)
                    continue;
                var cycle = ScafCheckStrictCycle(component[0]);
                if (cycle.Count == 0)
                    continue;
                foreach (var v in cycle)
                {
                    ScafGraph.DeleteEdgesAndTwins(v);
                    written.Add(v.Id);
                }

                done = false;
            }
        }
    }

    private static List<ScafVertex> ScafCheckStrictCycle(ScafVertex start)
    {
        var predecessor = new Dictionary<ScafVertex, ScafEdge?> { [start] = null };

        // iterative form of _cycleDFSBothDir
        var stack = new Stack<(ScafVertex Vertex, List<ScafEdge> Edges, int Next)>();
        start.Color = SgColor.Gray;
        stack.Push((start, start.Edges.ToList(), 0));
        ScafEdge? cycleEdge = null;
        while (stack.Count > 0 && cycleEdge == null)
        {
            var (v, edges, next) = stack.Pop();
            if (next >= edges.Count)
            {
                v.Color = SgColor.Black;
                continue;
            }

            stack.Push((v, edges, next + 1));
            var e = edges[next];
            if (e.Color == SgColor.Red)
                continue;
            if (e.End.Color == SgColor.Gray)
            {
                cycleEdge = e;
            }
            else if (e.End.Color == SgColor.White)
            {
                e.Color = SgColor.Red;
                e.Twin.Color = SgColor.Red;
                predecessor[e.End] = e;
                e.End.Color = SgColor.Gray;
                stack.Push((e.End, e.End.Edges.ToList(), 0));
            }
        }

        var cycle = new List<ScafVertex>();
        for (var current = cycleEdge; current != null; current = predecessor[current.Start])
            cycle.Add(current.Start);
        foreach (var (v, e) in predecessor)
        {
            v.Color = SgColor.White;
            if (e != null)
            {
                e.Color = SgColor.White;
                e.Twin.Color = SgColor.White;
            }
        }

        return cycle;
    }

    /// <summary><c>ScaffoldAlgorithms::makeScaffolds</c>: per connected component, the layout with the most contig bases from a terminal contig keeps its edges.</summary>
    private static void ScafMakeScaffolds(ScafGraph graph)
    {
        graph.SetEdgeColors(SgColor.Black);
        foreach (var component in ScafConnectedComponents(graph))
        {
            if (component.Count == 1)
                continue;
            long best = 0;
            List<ScafEdge>? bestWalk = null;
            foreach (var terminal in ScafTerminals(component))
            {
                foreach (var walk in ScafLayouts(terminal))
                {
                    long sum = terminal.Length;
                    foreach (var e in walk)
                        sum += e.End.Length;
                    if (sum > best)
                    {
                        best = sum;
                        bestWalk = walk;
                    }
                }
            }

            if (bestWalk == null)
                continue;
            foreach (var e in bestWalk)
            {
                e.Color = SgColor.White;
                e.Twin.Color = SgColor.White;
            }
        }

        graph.DeleteEdgesByColor(SgColor.Black);
    }

    private static List<List<ScafEdge>> ScafLayouts(ScafVertex start)
    {
        var walks = new List<List<ScafEdge>>();
        if (start.Edges.Count == 0)
            return walks;
        bool dir = start.Edges.Any(e => e.Antisense);
        var distance = new Dictionary<ScafVertex, int> { [start] = 0 };
        var via = new Dictionary<ScafVertex, ScafEdge?> { [start] = null };
        var terminals = new HashSet<ScafVertex>();
        var queue = new Queue<(ScafEdge Edge, int Distance)>();
        foreach (var e in start.EdgesIn(dir))
        {
            distance[e.End] = e.Link.Distance;
            via[e.End] = e;
            queue.Enqueue((e, e.Link.Distance));
        }

        while (queue.Count > 0)
        {
            var (xy, d) = queue.Dequeue();
            var y = xy.End;
            var next = y.EdgesIn(!xy.Twin.Antisense);
            if (next.Count == 0)
                terminals.Add(y);
            foreach (var yz in next)
            {
                int zd = unchecked(d + yz.Link.Distance);
                if (!distance.TryGetValue(yz.End, out int have) || have > zd)
                {
                    distance[yz.End] = zd;
                    via[yz.End] = yz;
                    queue.Enqueue((yz, zd));
                }
            }
        }

        foreach (var terminal in terminals.OrderBy(v => v.Order))
        {
            var edges = new List<ScafEdge>();
            var current = terminal;
            while (current != start)
            {
                var e = via[current] ?? throw new InvalidOperationException("SGA assertion pEdge != NULL failed (computeLayout).");
                if (edges.Count > distance.Count)
                    throw new InvalidOperationException("The layout predecessor chain is cyclic (the program does not terminate here).");
                edges.Add(e);
                current = e.Start;
            }

            edges.Reverse();
            walks.Add(edges);
        }

        return walks;
    }

    private static (string Text, int Scaffolds, int Contigs, int Singletons) ScafWrite(ScafGraph graph)
    {
        graph.SetVertexColors(SgColor.White);
        var sb = new StringBuilder();
        int scaffolds = 0, contigs = 0, singletons = 0;
        foreach (var v in graph.Vertices())
        {
            if (v.Color == SgColor.Red || v.Edges.Count > 1)
                continue;
            v.Color = SgColor.Red;
            int members = 1;
            sb.Append(v.Id);
            if (v.Edges.Count == 1)
            {
                var xy = v.Edges[0];
                while (true)
                {
                    sb.Append('\t').Append(xy.Link.ToString());
                    var y = xy.End;
                    if (y.Color == SgColor.Red)
                        break;
                    y.Color = SgColor.Red;
                    members++;
                    var next = y.EdgesIn(!xy.Twin.Antisense);
                    if (next.Count != 1)
                        break;
                    xy = next[0];
                }
            }

            sb.Append('\n');
            scaffolds++;
            contigs += members;
            if (members == 1)
                singletons++;
        }

        return (sb.ToString(), scaffolds, contigs, singletons);
    }

    // ---------------------------------------------------------------- --strict and -s: GraphSearchTree over the scaffold graph

    /// <summary><c>ScaffoldSearch::findVariantWalks</c>: expand until one contig lies in all branches, then the walks up to it.</summary>
    private static List<List<ScafEdge>> ScafVariantWalks(ScafVertex x, bool antisense, long maxDistance)
    {
        var tree = new SgaSearchTree<ScafVertex, ScafEdge>(x, null, antisense, maxDistance, 10000,
            (v, dir) => v.EdgesIn(dir), e => e.End, e => !e.Twin.Antisense, e => e.Link.Distance);
        bool done = false;
        while (!done)
        {
            done = !tree.StepOnce();
            if (tree.Aborted)
                break;
            if (tree.HasConverged(out var converged))
                return tree.WalksContaining(converged!);
        }

        return new List<List<ScafEdge>>();
    }

    private static int ScafIndexInWalk(ScafVertex start, List<ScafEdge> walk, ScafVertex v)
    {
        if (v == start)
            return 0;
        for (int i = 0; i < walk.Count; i++)
            if (walk[i].End == v)
                return i + 1;
        return -1;
    }

    private static void ScafTransitiveReduction(ScafGraph graph)
    {
        graph.SetEdgeColors(SgColor.White);
        foreach (var v in graph.Vertices())
        {
            if (v.Class == ScafClass.Repeat)
                continue;
            foreach (bool dir in new[] { false, true })
            {
                var edges = v.EdgesIn(dir);
                if (edges.Count <= 1)
                    continue;
                int keep = -1;
                bool found = false;
                foreach (var walk in ScafVariantWalks(v, dir, 1000000))
                {
                    bool all = true;
                    int lowest = int.MaxValue;
                    keep = -1;
                    for (int j = 0; j < edges.Count; j++)
                    {
                        int at = ScafIndexInWalk(v, walk, edges[j].End);
                        if (at == -1)
                        {
                            all = false;
                            break;
                        }

                        bool orientation = false;
                        if (edges[j].End != v)
                        {
                            foreach (var e in walk)
                            {
                                if (e.Reverse)
                                    orientation = !orientation;
                                if (e.End == edges[j].End)
                                    break;
                            }
                        }

                        if (orientation != edges[j].Reverse)
                        {
                            all = false;
                            break;
                        }

                        if (at < lowest)
                        {
                            lowest = at;
                            keep = j;
                        }
                    }

                    if (all)
                    {
                        found = true;
                        break;
                    }
                }

                if (!found)
                    continue;
                for (int i = 0; i < edges.Count; i++)
                    if (i != keep)
                    {
                        edges[i].Color = SgColor.Black;
                        edges[i].Twin.Color = SgColor.Black;
                    }
            }
        }

        graph.DeleteEdgesByColor(SgColor.Black);
    }

    private static void ScafResolveStructuralVariation(ScafGraph graph, int maxSize)
    {
        graph.SetEdgeColors(SgColor.White);
        foreach (var v in graph.Vertices())
        {
            if (v.Class == ScafClass.Repeat)
                continue;
            foreach (bool dir in new[] { false, true })
            {
                var edges = v.EdgesIn(dir);
                if (edges.Count <= 1)
                    continue;
                var walks = ScafVariantWalks(v, dir, 50000);
                var covering = walks.FirstOrDefault(w => edges.All(e => ScafIndexInWalk(v, w, e.End) != -1));
                if (covering == null)
                    continue;
                int maxDiff = 0, closestIndex = 0, closest = int.MaxValue;
                for (int i = 0; i < edges.Count; i++)
                {
                    int distance = 0;
                    foreach (var e in covering)
                    {
                        distance += e.Link.Distance;
                        if (e.End == edges[i].End)
                            break;
                        distance += e.End.Length;
                    }

                    maxDiff = Math.Max(maxDiff, Math.Abs(distance - edges[i].Link.Distance));
                    if (distance < closest)
                    {
                        closest = distance;
                        closestIndex = i;
                    }
                }

                if (maxDiff > maxSize)
                    continue;
                for (int i = 0; i < edges.Count; i++)
                    if (i != closestIndex)
                    {
                        edges[i].Color = SgColor.Black;
                        edges[i].Twin.Color = SgColor.Black;
                    }
            }
        }

        graph.DeleteEdgesByColor(SgColor.Black);
    }

    #endregion

    #region GraphSearchTree (StringGraph/GraphSearchTree.h)

    /// <summary>SGA's breadth-first walk tree shared by the scaffolder and <c>scaffold2fasta</c>.</summary>
    private sealed class SgaSearchTree<TVertex, TEdge>
        where TVertex : class
    {
        private sealed record Node(TVertex Vertex, bool Direction, Node? Parent, TEdge? Edge, long Distance, int Order);

        private readonly Func<TVertex, bool, List<TEdge>> _edges;
        private readonly Func<TEdge, TVertex> _end;
        private readonly Func<TEdge, bool> _nextDirection;
        private readonly Func<TEdge, long> _length;
        private readonly Node _root;
        private readonly TVertex? _goal;
        private readonly long _distanceLimit;
        private readonly int _nodeLimit;
        private readonly List<Node> _goalQueue = new();
        private List<Node> _expand = new();
        private readonly List<Node> _done = new();
        private int _total = 1;

        public SgaSearchTree(TVertex start, TVertex? goal, bool antisense, long distanceLimit, int nodeLimit,
            Func<TVertex, bool, List<TEdge>> edges, Func<TEdge, TVertex> end, Func<TEdge, bool> nextDirection, Func<TEdge, long> length)
        {
            _root = new Node(start, antisense, null, default, 0, 0);
            _goal = goal;
            _distanceLimit = distanceLimit;
            _nodeLimit = nodeLimit;
            _edges = edges;
            _end = end;
            _nextDirection = nextDirection;
            _length = length;
            _expand.Add(_root);
        }

        public bool Aborted { get; private set; }

        public bool StepOnce()
        {
            if (_expand.Count == 0)
                return false;
            if (_total > _nodeLimit)
            {
                _done.AddRange(_expand);
                _expand.Clear();
                Aborted = true;
                return false;
            }

            var incoming = new List<Node>();
            foreach (var node in _expand)
            {
                if (ReferenceEquals(node.Vertex, _goal))
                {
                    _goalQueue.Add(node);
                }
                else if (node.Distance > _distanceLimit)
                {
                    _done.Add(node);
                }
                else
                {
                    var edges = _edges(node.Vertex, node.Direction);
                    foreach (var e in edges)
                        incoming.Add(new Node(_end(e), _nextDirection(e), node, e, node.Distance + _length(e), _total++));
                    if (edges.Count == 0)
                        _done.Add(node);
                }
            }

            _expand = incoming;
            return true;
        }

        private List<Node> Leaves() => [.. _expand, .. _goalQueue, .. _done];

        private Node? FindInBranch(Node? node, TVertex v)
        {
            for (; node != null; node = node.Parent)
                if (ReferenceEquals(node.Vertex, v) && !ReferenceEquals(node, _root))
                    return node;
            return null;
        }

        public bool HasConverged(out TVertex? converged)
        {
            var leaves = Leaves();
            foreach (var node in _expand)
            {
                if (ReferenceEquals(node.Vertex, _root.Vertex))
                    continue;
                if (leaves.TrueForAll(leaf => FindInBranch(leaf, node.Vertex) != null))
                {
                    converged = node.Vertex;
                    return true;
                }
            }

            converged = null;
            return false;
        }

        private static List<TEdge> Walk(Node leaf)
        {
            var edges = new List<TEdge>();
            for (var n = leaf; n.Parent != null; n = n.Parent)
                edges.Add(n.Edge!);
            edges.Reverse();
            return edges;
        }

        public List<List<TEdge>> WalksToGoal() => _goalQueue.Select(Walk).ToList();

        public List<List<TEdge>> WalksContaining(TVertex target)
        {
            // std::set<node*>: unique nodes in address (creation) order
            var found = new SortedDictionary<int, Node>();
            foreach (var leaf in Leaves())
            {
                var node = FindInBranch(leaf, target) ?? throw new InvalidOperationException("SGA assertion pFoundNode != NULL failed.");
                found[node.Order] = node;
            }

            return found.Values.Select(Walk).ToList();
        }
    }

    #endregion
}
