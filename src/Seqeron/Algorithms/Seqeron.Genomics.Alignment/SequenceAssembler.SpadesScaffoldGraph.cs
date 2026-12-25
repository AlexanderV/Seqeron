using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>The <c>pe_params.info</c> <c>scaffold_graph</c> block (ablab/spades v3.15.5). The shipped configurations have <c>construct false</c> / <c>output false</c>: the graph is an
/// output of the run only and changes no contig or scaffold. A non-null <see cref="SpadesPathExtendOptions.ScaffoldGraph"/> switches both on.</summary>
public sealed record SpadesScaffoldGraphOptions
{
    /// <summary><c>always_add</c> (40): a connection with at least this weight is added (when it also reaches <see cref="NeverAdd"/>).</summary>
    public int AlwaysAdd { get; init; } = 40;

    /// <summary><c>never_add</c> (5): a connection below this weight is never added.</summary>
    public int NeverAdd { get; init; } = 5;

    /// <summary><c>relative_threshold</c> (0.25): otherwise a connection needs this share of the heaviest connection from the same edge to a unique edge.</summary>
    public double RelativeThreshold { get; init; } = 0.25;

    /// <summary><c>use_graph_connectivity</c> (false): also connect edges that the assembly graph connects within <see cref="MaxPathLength"/> (weight 1, lib index <see cref="SpadesScaffoldGraph.GraphConnectionLibrary"/>).</summary>
    public bool UseGraphConnectivity { get; init; }

    /// <summary><c>max_path_length</c> (10000).</summary>
    public int MaxPathLength { get; init; } = 10000;
}

/// <summary>A vertex of the scaffold graph: an edge of the assembly graph.</summary>
/// <param name="Id">Reference edge id (<c>EdgeId::int_id()</c>).</param>
/// <param name="ConjugateId">Id of the reverse-complement edge.</param>
/// <param name="Length">Edge length in k-mers.</param>
/// <param name="Coverage">Edge coverage.</param>
/// <param name="Unique">The edge is in the unique-edge storage (drawn white; the others yellow).</param>
public sealed record SpadesScaffoldVertex(int Id, int ConjugateId, int Length, double Coverage, bool Unique);

/// <summary>A connection of the scaffold graph.</summary>
/// <param name="Id">The reference's scaffold edge id (a counter that rejected duplicates also advance).</param>
/// <param name="Start">Id of the first edge.</param>
/// <param name="End">Id of the second edge.</param>
/// <param name="Library">Index of the paired library, or <see cref="SpadesScaffoldGraph.GraphConnectionLibrary"/>.</param>
/// <param name="Weight">Paired-info weight (1 for a graph connection).</param>
public sealed record SpadesScaffoldEdge(long Id, int Start, int End, ulong Library, double Weight);

/// <summary><c>path_extend::scaffold_graph::ScaffoldGraph</c>: the files <c>K&lt;k&gt;/path_extend/scaffold_graph.data</c> (<see cref="ToData"/>) and <c>scaffold_graph_single.dot</c> (<see cref="ToDot"/>).</summary>
/// <param name="Vertices">Vertices in id order (<c>std::set&lt;EdgeId&gt;</c>).</param>
/// <param name="Edges">Edges in the iteration order of the reference's <c>std::unordered_map</c>.</param>
public sealed record SpadesScaffoldGraph(IReadOnlyList<SpadesScaffoldVertex> Vertices, IReadOnlyList<SpadesScaffoldEdge> Edges)
{
    /// <summary><c>(size_t) -1</c>: the library index of an assembly-graph connection.</summary>
    public const ulong GraphConnectionLibrary = ulong.MaxValue;

    private static string General(double x) => x.ToString("g6", CultureInfo.InvariantCulture);        // operator<<(double): 6 significant digits
    private static string Fixed(double x) => x.ToString("F6", CultureInfo.InvariantCulture);          // std::to_string(double)

    /// <summary><c>ScaffoldGraph::Print</c> (<c>scaffold_graph.data</c>).</summary>
    public string ToData()
    {
        var text = new StringBuilder();
        foreach (var v in Vertices)
            text.Append(CultureInfo.InvariantCulture, $"Vertex {v.Id} ~ {v.ConjugateId}: len = {v.Length}, cov = {General(v.Coverage)}\n");
        foreach (var e in Edges)
            text.Append(CultureInfo.InvariantCulture, $"Edge {e.Id}: {e.Start} -> {e.End}, lib index = {e.Library}, weight {General(e.Weight)}\n");
        return text.ToString();
    }

    /// <summary><c>ScaffoldGraphVisualizer</c> with its colourers (<c>scaffold_graph_single.dot</c>; without a reference genome there are no extra vertex labels).</summary>
    public string ToDot()
    {
        string[] colors = { "red", "blue", "green", "magenta", "orange", "cyan" };
        var text = new StringBuilder("digraph graph_picture {\nnode[fontname=<Courier> penwidth=<1.8> ]\n");
        foreach (var v in Vertices)
            text.Append(CultureInfo.InvariantCulture, $"vertex_{v.Id}[label=\"ID: {v.Id}\\n Len: {v.Length}\\n Cov: {Fixed(v.Coverage)}\n\" ,style=<filled> ,color=<black> ,fillcolor=<{(v.Unique ? "white" : "yellow")}> ]\n");
        foreach (var e in Edges)
            text.Append(CultureInfo.InvariantCulture, $"vertex_{e.Start}->vertex_{e.End}[label=\"ID: {e.Id}\\n Weight: {Fixed(e.Weight)}\\n Lib#: {e.Library}\" ,color=<{(e.Library < (ulong)colors.Length ? colors[e.Library] : "black")}> ]\n");
        return text.Append("}\n").ToString();
    }
}

public static partial class SequenceAssembler
{
    /// <summary><c>PathExtendLauncher::ConstructScaffoldGraph</c>: <c>DefaultScaffoldGraphConstructor</c> over the unique edges, then over the edges of at least the unique length (every edge when no
    /// unique-edge storage was filled), with a <c>ScaffoldGraphPairedConnectionCondition</c> per paired library in dataset order (F1288).</summary>
    private static SpadesScaffoldGraph BuildSpadesScaffoldGraph(PeCore.PeGraph g, IReadOnlyList<(int Library, PeExtend.PeLib Lib)> libraries, PeMate.UniqueStorage unique, SpadesScaffoldGraphOptions o)
    {
        int minLength = unique.MinLength;
        var vertices = new SortedSet<int>();
        var order = new LibstdcxxUnorderedKeys<long>(id => (ulong)id);
        var edges = new Dictionary<long, SpadesScaffoldEdge>();
        var present = new HashSet<(int, int, ulong, double)>();
        var outgoing = new HashSet<int>();
        var incoming = new HashSet<int>();
        long counter = 0;

        var conditions = new List<(ulong Library, Func<int, SortedDictionary<int, double>> ConnectedWith)>();
        foreach (var (index, lib) in libraries.OrderBy(x => x.Library))
        {
            int leftDelta = lib.IsMax, rightDelta = Math.Max(5 * (int)lib.IsVariation, lib.IsMax);
            conditions.Add(((ulong)index, e =>
            {
                int from = g.Length(e) - leftDelta, to = g.Length(e) + rightDelta;
                var jump = lib.FindJumpEdges(e, from, to).Where(x => x != e && x != g.Conj(e)).Select(x => (Edge: x, Weight: lib.CountPairedInfo(e, x, from, to))).ToList();
                double max = 0;
                foreach (var (edge, w) in jump)
                    if (unique.Edges.Contains(edge) && XMath.Gr(w, max)) max = w;
                double threshold = Math.Max((double)o.NeverAdd, Math.Min((double)o.AlwaysAdd, max * o.RelativeThreshold));
                return new SortedDictionary<int, double>(jump.Where(x => XMath.Ge(x.Weight, threshold)).ToDictionary(x => x.Edge, x => x.Weight));
            }));
        }

        if (o.UseGraphConnectivity)
        {
            var interesting = new PeMate.UniqueStorage();
            interesting.Edges.UnionWith(unique.Edges);
            interesting.Edges.UnionWith(g.Edges.Where(e => g.Length(e) >= minLength));
            var graph = new PeMate.AssemblyGraphConnectionCondition(g, o.MaxPathLength, interesting);
            conditions.Add((SpadesScaffoldGraph.GraphConnectionLibrary, e => new SortedDictionary<int, double>(graph.ConnectedWith(e).ToDictionary(x => x, _ => 1.0))));
        }

        void AddVertex(int e)
        {
            vertices.Add(e);
            vertices.Add(g.Conj(e));
        }

        void Connect()
        {
            foreach (var (library, connectedWith) in conditions)
            {
                bool terminalOnly = library == SpadesScaffoldGraph.GraphConnectionLibrary;
                foreach (int v in vertices)
                {
                    if (terminalOnly && outgoing.Contains(v)) continue;
                    foreach (var (connected, weight) in connectedWith(v))
                    {
                        if (!vertices.Contains(connected) || (terminalOnly && incoming.Contains(connected))) continue;
                        long id = counter++;        // the ScaffoldEdge is constructed before the duplicate check
                        if (!present.Add((v, connected, library, weight))) continue;
                        edges[id] = new SpadesScaffoldEdge(id, v + SpadesPairHashing.IdBias, connected + SpadesPairHashing.IdBias, library, weight);
                        order.Add(id);
                        outgoing.Add(v);
                        incoming.Add(connected);
                    }
                }
            }
        }

        foreach (int e in unique.Edges) AddVertex(e);
        Connect();
        foreach (int e in g.Edges)
            if (g.Length(e) >= minLength) AddVertex(e);
        Connect();

        return new SpadesScaffoldGraph(
            vertices.Select(v => new SpadesScaffoldVertex(v + SpadesPairHashing.IdBias, g.Conj(v) + SpadesPairHashing.IdBias, g.Length(v), g.Coverage(v), unique.Edges.Contains(v))).ToList(),
            order.Keys.Select(id => edges[id]).ToList());
    }
}
