using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// Port of ABySS <c>abyss-scaffold</c> (<c>Scaffold/scaffold.cc</c>, <c>Graph/ContigGraphAlgorithms.h</c>, <c>Graph/PopBubbles.h</c>, <c>Graph/GraphAlgorithms.h</c>, <c>Graph/AdjIO.h</c>, <c>Graph/DotIO.h</c>, <c>Common/Estimate.h</c>,
/// 2.3.7; R23a, F2145): scaffolds contigs on the distance estimate graph (the <c>DistanceEst</c> output): invalid and poorly supported edges and short contigs are removed, cycles, repeats, tips, transitive
/// edges (<c>--complex</c>: every edge that has an alternative path), bubbles and weak edges are resolved, and the unambiguous paths are the scaffolds; <c>-n A-B:S</c> / <c>-s A-B</c> search the
/// parameters that maximise the scaffold N50 (grid or line search).
/// </summary>
public static partial class SequenceAssembler
{
    #region ABySS abyss-scaffold (R23a, F2145)

    /// <summary>Options of <see cref="AbyssScaffold"/> (<c>abyss-scaffold</c> command line).</summary>
    /// <param name="K"><c>-k</c> (required).</param>
    /// <param name="MinPairs"><c>-n</c>: minimum number of pairs of an edge (or the start of <c>-n A-B:S</c>).</param>
    /// <param name="MinPairsEnd"><c>-n A-B:S</c>: the end B (equal to <paramref name="MinPairs"/> for a single value).</param>
    /// <param name="MinPairsStep"><c>-n A-B:S</c>: the step S.</param>
    /// <param name="SeedLength"><c>-s</c>: minimum contig length (default 1000; or the start of <c>-s A-B</c>).</param>
    /// <param name="SeedLengthEnd"><c>-s A-B</c>: the end B (equal to <paramref name="SeedLength"/> for a single value).</param>
    /// <param name="LineSearch"><c>--line</c> (default <c>--grid</c>): the optimiser.</param>
    /// <param name="GenomeSize"><c>-G</c>: expected genome size (NG50 / LG50 columns).</param>
    /// <param name="MinGap"><c>--min-gap</c>: minimum scaffold gap length to output (default 50).</param>
    /// <param name="MaxGap"><c>--max-gap</c>: maximum scaffold gap length (default -1: no maximum).</param>
    /// <param name="Complex"><c>--complex</c>: remove complex transitive edges.</param>
    /// <param name="StrandSpecific"><c>--SS</c>: expect contigs to be oriented correctly.</param>
    /// <param name="WriteGraph"><c>-g FILE</c>: also return the final graph in dot format.</param>
    public sealed record AbyssScaffoldOptions(int K, int MinPairs = 0, int MinPairsEnd = -1, int MinPairsStep = 1, int SeedLength = 1000, int SeedLengthEnd = -1, bool LineSearch = false,
        long GenomeSize = 0, int MinGap = 50, int MaxGap = -1, bool Complex = false, bool StrandSpecific = false, bool WriteGraph = false)
    {
        /// <summary>Receives the <c>--db</c> counters (of the first evaluated parameters, as the first value of a column is kept).</summary>
        internal SequenceAssembler.AbyssDbCounters? Db { get; init; }
    }

    /// <summary>Output of <see cref="AbyssScaffold"/>.</summary>
    /// <param name="Paths">The scaffold paths (<c>-o</c> / standard output): new contig name and the path with the <c>nN</c> gaps.</param>
    /// <param name="Stderr">Standard error: the warning, the contiguity statistics table (and, for a parameter search, every evaluated row and the best parameters).</param>
    /// <param name="GraphDot">The <c>-g</c> graph in dot format (empty unless requested).</param>
    /// <param name="BestPairs">The value of <c>n</c> that was used.</param>
    /// <param name="BestSeedLength">The value of <c>s</c> that was used.</param>
    public sealed record AbyssScaffoldResult(IReadOnlyList<(string Id, string Path)> Paths, string Stderr, string GraphDot, int BestPairs, int BestSeedLength);

    /// <summary>The largest number of <c>-n</c> values one <see cref="AbyssScaffold"/> search tries.</summary>
    public const int AbyssScaffoldMaxPairTrials = 100_000;

    /// <summary>
    /// Runs <c>abyss-scaffold -k K [options] FAI|ADJ DIST...</c>. <paramref name="inputs"/> are the graph files in the order of the command line: the first defines the contigs (a <c>.fai</c>-style file <c>name length ...</c>
    /// or an ADJ file), the others add edges (<c>DistanceEst</c> <c>.dist</c> files, or GraphViz dot files with <c>"a+" -> "b+" [d=... e=... n=...]</c> edges). Missing complementary edges are added.
    /// The real binary aborts on invalid input; those cases throw.
    /// </summary>
    public static AbyssScaffoldResult AbyssScaffold(IReadOnlyList<string> inputs, AbyssScaffoldOptions options)
    {
        ArgumentNullException.ThrowIfNull(inputs);
        ArgumentNullException.ThrowIfNull(options);
        if (inputs.Count == 0) throw new ArgumentException("inputs: at least one graph file is required.", nameof(inputs));
        if (options.K < 1) throw new ArgumentException("options: K (-k) must be at least 1.", nameof(options));
        if (options.MinPairs < 0 || options.MinPairsStep < 1) throw new ArgumentException("options: MinPairs (-n) must not be negative and its step must be positive.", nameof(options));
        // every value of the -n range is one whole scaffolding trial with a line of output
        if (options.MinPairsEnd >= 0 && ((long)options.MinPairsEnd - options.MinPairs) / options.MinPairsStep >= AbyssScaffoldMaxPairTrials)
            throw new ArgumentException($"options: the -n range has more than {AbyssScaffoldMaxPairTrials} values to try.", nameof(options));
        if (options.SeedLength < 0) throw new ArgumentException("options: SeedLength (-s) must not be negative.", nameof(options));
        return new ScRun(options).Run(inputs);
    }

    private readonly record struct ScEp(int Distance, uint NumPairs, float StdDev);

    /// <summary><c>ContigGraph&lt;DirectedGraph&lt;Length, DistanceEst&gt;&gt;</c>.</summary>
    private sealed class ScGraph : IAbyssGraph
    {
        public readonly List<List<int>> Out = [];
        public readonly List<List<ScEp>> Ep = [];
        public readonly List<bool> Removed = [];
        public readonly List<uint> Length = [];
        public readonly List<string> Names = [];
        public int K = 25;

        public int NumVertices => Out.Count;

        public ScEp DefaultEp => new(-K + 1, 0, 0);

        IReadOnlyList<int> IAbyssGraph.Adj(int u) => Out[u];

        int IAbyssGraph.DistAt(int u, int index) => Ep[u][index].Distance;

        uint IAbyssGraph.Len(int u) => Length[u];

        bool IAbyssGraph.IsRemoved(int u) => Removed[u];

        public ScGraph Clone()
        {
            var c = new ScGraph { K = K };
            c.Names.AddRange(Names);
            c.Length.AddRange(Length);
            c.Removed.AddRange(Removed);
            for (int u = 0; u < Out.Count; u++)
            {
                c.Out.Add([.. Out[u]]);
                c.Ep.Add([.. Ep[u]]);
            }

            return c;
        }

        public void AddContig(string name, uint length)
        {
            Names.Add(name);
            for (int i = 0; i < 2; i++)
            {
                Out.Add([]);
                Ep.Add([]);
                Removed.Add(false);
                Length.Add(length);
            }
        }

        public int InDegree(int u) => Out[u ^ 1].Count;

        public bool HasEdge(int source, int target) => Out[source].Contains(target);

        public int FindEdge(int u, int v) => Out[u].IndexOf(v);

        public ScEp EdgeEp(int u, int v)
        {
            int i = Out[u].IndexOf(v);
            if (i < 0) throw new InvalidOperationException("error: no edge");
            return Ep[u][i];
        }

        /// <summary><c>DG::add_edge(u, v, ep)</c>: the directed graph only.</summary>
        public void AddDirected(int u, int v, ScEp ep)
        {
            Out[u].Add(v);
            Ep[u].Add(ep);
        }

        /// <summary><c>ContigGraph::add_edge(u, v, ep)</c>.</summary>
        public void AddEdge(int u, int v, ScEp ep)
        {
            AddDirected(u, v, ep);
            if (u != (v ^ 1)) AddDirected(v ^ 1, u ^ 1, ep);
        }

        public void RemoveEdge(int u, int v)
        {
            AbyssRemoveDirectedEdges(Out, Ep, u, v);
            if (u != (v ^ 1)) AbyssRemoveDirectedEdges(Out, Ep, v ^ 1, u ^ 1);
        }

        public void ClearOutEdges(int u) => AbyssClearOutEdges(Out, Ep, u);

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

        public int NumEdges() => Out.Sum(l => l.Count);
    }

    private sealed class ScRun
    {
        private readonly AbyssScaffoldOptions _opt;
        private readonly int _k;
        private ScGraph _g0 = null!;
        private readonly StringBuilder _stderr = new();
        private long _nextName;

        public ScRun(AbyssScaffoldOptions opt)
        {
            _opt = opt;
            _k = opt.K;
        }

        private static InvalidOperationException Assertion(string what) => new($"abyss-scaffold assertion failed: {what}");

        private string NodeName(int node)
        {
            if (node < 0) return $"{-node}N";
            return _g0.Names[node / 2] + (((node & 1) == 1) ? "-" : "+");
        }

        #region input

        private int FindVertex(string token)
        {
            if (token.Length < 2) throw new ArgumentException($"invalid vertex name '{token}'.");
            char c = token[^1];
            string name = token[..^1];
            if (c is not ('+' or '-')) throw Assertion("c == '+' || c == '-'");
            int id = _g0.Names.IndexOf(name);
            if (id < 0) throw new ArgumentException($"error: unexpected ID: `{name}'");
            return 2 * id + (c == '-' ? 1 : 0);
        }

        private static ScEp Better(ScEp a, ScEp b)
        {
            bool which = a.StdDev != b.StdDev ? a.StdDev < b.StdDev : a.Distance > b.Distance;
            var x = which ? a : b;
            return x with { NumPairs = a.NumPairs + b.NumPairs };
        }

        private void AddEdgeBetter(int u, int v, ScEp ep)
        {
            int i = _g0.FindEdge(u, v);
            if (i >= 0) _g0.Ep[u][i] = Better(_g0.Ep[u][i], ep);
            else _g0.AddDirected(u, v, ep);
        }

        private static ScEp ParseGraphvizEp(string prop, ScEp def)
        {
            // d=D [e=E n=N] (also ", e =" separators)
            var ep = def;
            var parts = prop.Replace(",", " ").Split([' ', '\t'], StringSplitOptions.RemoveEmptyEntries);
            foreach (string part in parts)
            {
                int eq = part.IndexOf('=');
                if (eq < 0) throw Assertion("edge property");
                string key = part[..eq], val = part[(eq + 1)..];
                switch (key)
                {
                    case "d": ep = ep with { Distance = int.Parse(val, CultureInfo.InvariantCulture) }; break;
                    case "e": ep = ep with { StdDev = float.Parse(val, CultureInfo.InvariantCulture) }; break;
                    case "n": ep = ep with { NumPairs = uint.Parse(val, CultureInfo.InvariantCulture) }; break;
                    default: throw Assertion("edge property key");
                }
            }

            return ep;
        }

        private void ReadGraph(string text)
        {
            string trimmed = text.TrimStart();
            if (trimmed.StartsWith('d') || trimmed.StartsWith('g')) { ReadDot(trimmed); return; }
            if (trimmed.StartsWith('>') || trimmed.StartsWith('@') || trimmed.StartsWith('H')) { ReadSequenceGraph(trimmed); return; }
            var lines = text.Split('\n').Select(l => l.TrimEnd('\r')).Where(l => l.Trim().Length > 0).ToList();
            if (lines.Count == 0)
            {
                if (_g0.NumVertices == 0) throw Assertion("num_vertices(g) > 0");
                return;
            }

            int semicolons = lines[0].Count(c => c == ';');
            if (semicolons > 2) throw new ArgumentException($"error: expected 0, 1 or 2 semicolons and saw {semicolons}");
            bool fai = semicolons == 0, adj = semicolons == 2;
            if (fai || adj)
            {
                if (_g0.NumVertices != 0) throw Assertion("num_vertices(g) == 0");
                foreach (string line in lines)
                {
                    var head = (adj ? line.Split(';')[0] : line).Split([' ', '\t'], StringSplitOptions.RemoveEmptyEntries);
                    if (head.Length < 2 || !uint.TryParse(head[1], NumberStyles.None, CultureInfo.InvariantCulture, out uint len)) throw new ArgumentException("a vertex line must start with 'name length'.");
                    _g0.AddContig(head[0], len);
                }
            }

            if (_g0.NumVertices == 0) throw Assertion("num_vertices(g) > 0");
            if (fai) return;
            foreach (string line in lines)
            {
                var segs = line.Split(';');
                string name = segs[0].Split([' ', '\t'], StringSplitOptions.RemoveEmptyEntries)[0];
                int u = FindVertex(name + "+");
                for (int sense = 0; sense < 2; sense++)
                {
                    string list;
                    if (adj) list = segs[1 + sense];
                    else if (sense == 0) list = string.Join(' ', segs[0].Split([' ', '\t'], StringSplitOptions.RemoveEmptyEntries).Skip(1));
                    else list = segs[1];
                    if (adj) ReadAdjEdges(list, u ^ sense, sense);
                    else ReadDistEdges(list, u ^ sense, sense);
                }
            }
        }

        private void ReadAdjEdges(string list, int u, int sense)
        {
            int pos = 0;
            while (pos < list.Length)
            {
                while (pos < list.Length && char.IsWhiteSpace(list[pos])) pos++;
                if (pos >= list.Length) break;
                int start = pos;
                while (pos < list.Length && !char.IsWhiteSpace(list[pos])) pos++;
                int v = FindVertex(list[start..pos]) ^ sense;
                var ep = _g0.DefaultEp;
                int q = pos;
                while (q < list.Length && char.IsWhiteSpace(list[q])) q++;
                if (q < list.Length && list[q] == '[')
                {
                    int close = list.IndexOf(']', q);
                    if (close < 0) throw new ArgumentException("unterminated edge property.");
                    ep = ParseGraphvizEp(list[(q + 1)..close], _g0.DefaultEp);
                    pos = close + 1;
                }

                if (_g0.HasEdge(u, v)) throw Assertion("!edge(u ^ sense, v ^ sense, g).second");
                _g0.AddDirected(u, v, ep);
            }
        }

        private void ReadDistEdges(string list, int u, int sense)
        {
            foreach (string tok in list.Split([' ', '\t'], StringSplitOptions.RemoveEmptyEntries))
            {
                var parts = tok.Split(',');
                if (parts.Length != 4) throw new ArgumentException($"invalid distance estimate '{tok}'.");
                int v = FindVertex(parts[0]) ^ (u & 1);
                var ep = new ScEp(int.Parse(parts[1], CultureInfo.InvariantCulture), uint.Parse(parts[2], CultureInfo.InvariantCulture), float.Parse(parts[3], CultureInfo.InvariantCulture));
                AddEdgeBetter(u, v, ep);
            }

            _ = sense;
        }

        /// <summary>
        /// <c>read_gfa</c> / <c>read_asqg</c> / <c>read_sam_header</c> / <c>read_fasta</c> into the estimate graph: the contigs come from the shared graph reader; an overlap edge of GFA or ASQG
        /// becomes <c>DistanceEst(d)</c>, whose standard deviation is d itself (<c>Common/Estimate.h</c>), a GFA 2 gap line carries its full estimate.
        /// </summary>
        private void ReadSequenceGraph(string text)
        {
            if (text[0] == '@')
            {
                if (_g0.NumVertices != 0) return;
                foreach (string raw in text.Split('\n'))
                {
                    var t = raw.TrimEnd('\r').Split([' ', '\t'], StringSplitOptions.RemoveEmptyEntries);
                    if (t.Length == 0) continue;
                    if (t[0][0] != '@') throw Assertion("in.eof() (abyss-scaffold does not read the alignment lines of a SAM graph)");
                    if (t[0] == "@SQ") _g0.AddContig(t[1][3..], uint.Parse(t[2].AsSpan(3), CultureInfo.InvariantCulture));
                }

                return;
            }

            if (_g0.NumVertices == 0)
            {
                var graph = PoGraph.ReadAdj(text, _g0.K);
                for (int u = 0; u < graph.NumVertices; u += 2) _g0.AddContig(graph.ContigNames[u / 2], graph.Length[u]);
            }

            bool gfa = text.StartsWith("H\t", StringComparison.Ordinal), asqg = text.StartsWith("HT", StringComparison.Ordinal);
            if (!gfa && !asqg) return; // a SAM header or a FASTA has contigs only
            foreach (string raw in text.Split('\n'))
            {
                var t = raw.TrimEnd('\r').Split(gfa ? ['\t'] : new[] { '\t', ' ' }, StringSplitOptions.RemoveEmptyEntries);
                if (t.Length == 0) continue;
                if (gfa && t[0] == "L")
                {
                    int u = FindVertex(t[1] + t[2]), v = FindVertex(t[3] + t[4]);
                    if (t[5] == "*") _g0.AddEdge(u, v, _g0.DefaultEp);
                    else
                    {
                        int d = -int.Parse(t[5].TrimEnd('M'), CultureInfo.InvariantCulture);
                        _g0.AddEdge(u, v, new ScEp(d, 0, d));
                    }
                }
                else if (gfa && t[0] == "E")
                {
                    int d = -(int.Parse(t[5].TrimEnd('$'), CultureInfo.InvariantCulture) - int.Parse(t[4].TrimEnd('$'), CultureInfo.InvariantCulture));
                    _g0.AddEdge(FindVertex(t[2]), FindVertex(t[3]), new ScEp(d, 0, d));
                }
                else if (gfa && t[0] == "G")
                {
                    int u = FindVertex(t[2]), v = FindVertex(t[3]);
                    var ep = new ScEp(int.Parse(t[4], CultureInfo.InvariantCulture), 0, 0);
                    if (t.Length > 5 && t[5] != "*") ep = ep with { StdDev = float.Parse(t[5], CultureInfo.InvariantCulture) };
                    if (t.Length > 6 && t[6].StartsWith("FC:i:", StringComparison.Ordinal)) ep = ep with { NumPairs = uint.Parse(t[6][5..], CultureInfo.InvariantCulture) };
                    int i = _g0.FindEdge(u, v);
                    if (i >= 0) _g0.Ep[u][i] = Better(_g0.Ep[u][i], ep);
                    else _g0.AddEdge(u, v, ep);
                }
                else if (asqg && t[0] == "ED")
                {
                    int s1 = int.Parse(t[3], CultureInfo.InvariantCulture), e1 = int.Parse(t[4], CultureInfo.InvariantCulture), s2 = int.Parse(t[6], CultureInfo.InvariantCulture);
                    int d = -(e1 - s1 + 1);
                    int u = FindVertex(t[1] + (s1 == 0 ? "-" : "+")), v = FindVertex(t[2] + (s2 > 0 ? "-" : "+"));
                    if (!_g0.HasEdge(u, v)) _g0.AddEdge(u, v, new ScEp(d, 0, d));
                }
            }
        }

        private void ReadDot(string text)
        {
            bool addVertices = _g0.NumVertices == 0; // a graph with vertex lines (name+ and name- of every contig) may be the first input
            var defaultEp = _g0.DefaultEp;
            foreach (string raw in text.Split('\n'))
            {
                string line = raw.Trim().TrimEnd(';').Trim();
                if (line.Length == 0 || line.StartsWith("digraph", StringComparison.Ordinal) || line == "}") continue;
                if (line.StartsWith("graph", StringComparison.Ordinal)) continue;
                if (line.StartsWith("edge", StringComparison.Ordinal))
                {
                    int o = line.IndexOf('['), c = line.IndexOf(']');
                    if (c < o + 1) throw Assertion("dot line");
                    defaultEp = ParseGraphvizEp(line[(o + 1)..c], _g0.DefaultEp);
                    continue;
                }

                if (!line.StartsWith('"')) throw Assertion("dot line");
                int q1 = line.IndexOf('"', 1);
                if (q1 < 0) throw Assertion("dot line");
                string uname = line[1..q1];
                string rest = line[(q1 + 1)..].TrimStart();
                if (!rest.StartsWith("->", StringComparison.Ordinal))
                {
                    if (!addVertices || !uname.EndsWith('+')) continue; // a vertex line
                    uint length = 0;
                    foreach (string a in rest.Split([' ', '[', ']', ','], StringSplitOptions.RemoveEmptyEntries))
                        if (a.StartsWith("l=", StringComparison.Ordinal)) length = uint.Parse(a.AsSpan(2), CultureInfo.InvariantCulture);
                    _g0.AddContig(uname[..^1], length);
                    continue;
                }

                if (_g0.NumVertices == 0) throw new ArgumentException("a dot file needs the contigs from a previous input.");
                rest = rest[2..].TrimStart();
                int u = FindVertex(uname);
                if (rest.StartsWith('{'))
                {
                    foreach (string v in rest.Trim('{', '}', ' ').Split('"', StringSplitOptions.RemoveEmptyEntries).Where(t => t.Trim().Length > 0))
                        _g0.AddDirected(u, FindVertex(v.Trim()), defaultEp);
                    continue;
                }

                int v1 = rest.IndexOf('"', 1);
                if (v1 < 0) throw Assertion("dot line");
                int vv = FindVertex(rest[1..v1]);
                var ep = defaultEp;
                int ob = rest.IndexOf('[');
                if (ob >= 0)
                {
                    int close = rest.IndexOf(']');
                    if (close < ob + 1) throw Assertion("dot line");
                    ep = ParseGraphvizEp(rest[(ob + 1)..close], defaultEp);
                }
                AddEdgeBetter(u, vv, ep);
            }
        }

        #endregion

        public AbyssScaffoldResult Run(IReadOnlyList<string> inputs)
        {
            _g0 = new ScGraph { K = _k };
            var db = _opt.Db;
            db?.Add("K", _k);
            foreach (string text in inputs)
            {
                ReadGraph(text);
                if (db != null)
                    AddAbyssGraphStats(db, Degrees(_g0), "V_readGraph", "E_readGraph", "degree0_readGraph", "degree1_readGraph", "degree234_readGraph",
                        "degree5_readGraph", "max_readGraph");
            }

            // Add any missing complementary edges.
            int read = _g0.NumEdges();
            AddComplementaryEdges();
            db?.Add("add_complement_edges", _g0.NumEdges() - read);

            // Remove invalid edges.
            int before = _g0.NumEdges();
            for (int u = 0; u < _g0.NumVertices; u++)
            {
                for (int i = _g0.Out[u].Count - 1; i >= 0; i--)
                {
                    int v = _g0.Out[u][i];
                    int d = _g0.Ep[u][i].Distance;
                    int ul = (int)_g0.Length[u], vl = (int)_g0.Length[v];
                    if (d + ul <= 0 || d + vl <= 0)
                    {
                        _g0.Out[u].RemoveAt(i);
                        _g0.Ep[u].RemoveAt(i);
                    }
                }
            }

            int removed = before - _g0.NumEdges();
            db?.Add("Edges_invalid", removed);
            if (removed > 0) _stderr.Append("warning: Removed ").Append(removed).Append(" invalid edges.\n");

            int nEnd = _opt.MinPairsEnd < 0 ? _opt.MinPairs : _opt.MinPairsEnd;
            int sEnd = _opt.SeedLengthEnd < 0 ? _opt.SeedLength : _opt.SeedLengthEnd;
            var paths = new List<(string, string)>();
            string dot = "";
            int usedN, usedS;
            if (_opt.MinPairs == nEnd && _opt.SeedLength == sEnd)
            {
                var result = ScaffoldOnce(_opt.MinPairs, _opt.SeedLength, true, paths, ref dot);
                _stderr.Append(StatsHeader()).Append(result.Metrics);
                usedN = _opt.MinPairs;
                usedS = _opt.SeedLength;
            }
            else
            {
                (int n, int s, uint n50, string metrics) best;
                if (!_opt.LineSearch) best = OptimizeGrid((_opt.MinPairs, nEnd), (_opt.SeedLength, sEnd));
                else best = OptimizeLine((_opt.MinPairs, nEnd), (_opt.SeedLength, sEnd));
                var result = ScaffoldOnce(best.n, best.s, true, paths, ref dot);
                _stderr.Append('\n').Append("Best scaffold N50 is ").Append(best.n50).Append(" at n=").Append(best.n).Append(" s=").Append(best.s).Append(".\n");
                _stderr.Append('\n').Append(StatsHeader()).Append(result.Metrics);
                usedN = best.n;
                usedS = best.s;
            }

            return new AbyssScaffoldResult(paths, _stderr.ToString(), dot, usedN, usedS);
        }

        private string StatsHeader()
        {
            var sb = new StringBuilder("n\tn:").Append(AbyssToEng(_opt.SeedLength)).Append("\tL50\t");
            if (_opt.GenomeSize > 0) sb.Append("LG50\tNG50\t");
            return sb.Append("min\tN75\tN50\tN25\tE-size\tmax\tsum\tname\n").ToString();
        }

        private void AddComplementaryEdges()
        {
            for (int u = 0; u < _g0.NumVertices; u++)
            {
                for (int i = 0; i < _g0.Out[u].Count; i++)
                {
                    int v = _g0.Out[u][i];
                    var ep = _g0.Ep[u][i];
                    int uc = u ^ 1, vc = v ^ 1;
                    int j = _g0.FindEdge(vc, uc);
                    if (j < 0) _g0.AddDirected(vc, uc, ep);
                    else if (!ep.Equals(_g0.Ep[vc][j]))
                    {
                        var better = Better(ep, _g0.Ep[vc][j]);
                        _g0.Ep[u][i] = better;
                        _g0.Ep[vc][j] = better;
                    }
                }
            }
        }

        private static List<int> Degrees(ScGraph g) => Enumerable.Range(0, g.NumVertices).Where(u => !g.Removed[u]).Select(u => g.Out[u].Count).ToList();

        private sealed record ScaffoldRes(int N, int S, uint N50, string Metrics);

        private ScaffoldRes ScaffoldOnce(int minEdgeWeight, int minContigLength, bool output, List<(string, string)> paths, ref string dot)
        {
            var g = _g0.Clone();
            var db = _opt.Db;
            FilterGraph(g, minEdgeWeight, minContigLength, db);
            int edges = g.NumEdges();
            RemoveCycles(g);
            db?.Add("E_removed_cyclic", edges - g.NumEdges());
            int resolved = ResolveForks(g);
            db?.Add("E_added_ambig", resolved);
            int tips = PruneTips(g);
            db?.Add("Tips_removed", tips);
            var (cleared, dropped) = RemoveRepeats(g);
            db?.Add("V_cleared_ambg", cleared);
            db?.Add("V_removed_ambg", dropped);
            edges = g.NumEdges();
            if (_opt.Complex) RemoveComplexTransitiveEdges(g);
            else SequenceAssembler.RemoveTransitiveEdges(g);
            db?.Add("Edges_transitive", edges - g.NumEdges());
            PruneTips(g);
            int popped = PopBubblesG(g);
            db?.Add("Vertices_bubblePopped", popped);
            edges = g.NumEdges();
            RemoveWeakEdges(g);
            db?.Add("E_removed_weak", edges - g.NumEdges());
            if (_opt.MaxGap >= 0) RemoveLongEdges(g);

            var contigPaths = SequenceAssembler.AssembleDfs(g, _opt.StrandSpecific);
            contigPaths.Sort(AbyssComparePaths);
            if (output)
            {
                foreach (var p in contigPaths)
                    paths.Add((CreateContigName(), string.Join(' ', AddDistEst(g, p).Select(NodeName))));
                if (_opt.WriteGraph) dot = WriteDot(g);
            }

            // Compute contiguity metrics.
            var hist = BuildScaffoldLengthHistogram(g, contigPaths);
            var c = CalculateAbyssContiguityFromLengths(hist, _opt.SeedLength, _opt.GenomeSize); // STATS_MIN_LENGTH = opt::minContigLength (the start of -s)
            string metrics = FormatAbyssContiguity(c, _opt.SeedLength, $"n={minEdgeWeight} s={minContigLength}", header: false);
            if (db != null)
            {
                db.Add("contigs_assembled", 0); // counted only with -v
                db.Add("scaffolds_assembled", contigPaths.Count);
                db.Add("n", c.Count);
                db.Add("n200", c.CountAtLeastMin);
                db.Add("nN50", c.L50);
                db.Add("min", c.Min);
                db.Add("N75", c.N75);
                db.Add("N50", c.N50);
                db.Add("N25", c.N25);
                db.Add("Esize", c.ESize);
                db.Add("max", c.Max);
                db.Add("sum", c.Sum);
            }

            return new ScaffoldRes(minEdgeWeight, minContigLength, (uint)c.N50, metrics);
        }

        private string CreateContigName()
        {
            if (_nextName == 0)
            {
                _nextName = _g0.Names.Count == 0 ? 0 : 1 + (long)AbyssMaxNumericName(_g0.Names);
            }

            return (_nextName++).ToString(CultureInfo.InvariantCulture);
        }

        #region graph steps

        private static void FilterGraph(ScGraph g, int minEdgeWeight, int minContigLength, AbyssDbCounters? db)
        {
            int removedVertices = 0;
            for (int u = 0; u < g.NumVertices; u++)
            {
                if (g.Length[u] < (uint)minContigLength) g.ClearVertex(u);
                if (g.Out[u].Count == 0 && g.InDegree(u) == 0)
                {
                    g.RemoveVertex(u);
                    removedVertices++;
                }
            }

            int edges = g.NumEdges();

            for (int u = 0; u < g.NumVertices; u++)
                for (int i = g.Out[u].Count - 1; i >= 0; i--)
                    if (g.Ep[u][i].NumPairs < (uint)minEdgeWeight)
                    {
                        g.Out[u].RemoveAt(i);
                        g.Ep[u].RemoveAt(i);
                    }

            db?.Add("V_removed", removedVertices);
            db?.Add("E_removed", edges - g.NumEdges());
        }

        private static void RemoveCycles(ScGraph g)
        {
            var cycles = new List<(int, int)>();
            for (int u = 0; u < g.NumVertices; u++)
                foreach (int v in g.Out[u])
                    if (g.HasEdge(v, u)) cycles.Add((u, v));
            foreach (var (u, v) in cycles) g.RemoveEdge(u, v);
        }

        private int ResolveForks(ScGraph g)
        {
            int added = 0;
            for (int u = 0; u < g.NumVertices; u++)
            {
                if (g.Out[u].Count < 2) continue;
                var adj = g.Out[u].ToList(); // the iterator range is fixed when the loop starts
                for (int i1 = 0; i1 < adj.Count; i1++)
                {
                    int v1 = adj[i1];
                    if (v1 == u) throw Assertion("v1 != u");
                    for (int i2 = i1 + 1; i2 < adj.Count; i2++)
                    {
                        int v2 = adj[i2];
                        if (v2 == u || v1 == v2) throw Assertion("v2 != u && v1 != v2");
                        if (g.HasEdge(v1, v2) || g.HasEdge(v2, v1)) continue;
                        int e12 = _g0.FindEdge(v1, v2), e21 = _g0.FindEdge(v2, v1);
                        if (e12 >= 0 && e21 >= 0) continue; // cycle
                        if (e12 >= 0) g.AddEdge(v1, v2, _g0.Ep[v1][e12]);
                        else if (e21 >= 0) g.AddEdge(v2, v1, _g0.Ep[v2][e21]);
                        if (e12 >= 0 || e21 >= 0) added++;
                    }
                }
            }

            return added;
        }

        private static int PruneTips(ScGraph g)
        {
            var tips = new List<int>();
            for (int u = 0; u < g.NumVertices; u++)
            {
                if (g.Out[u].Count < 2) continue;
                foreach (int v in g.Out[u])
                    if (g.Out[v].Count == 0 && g.InDegree(v) == 1) tips.Add(v);
            }

            foreach (int v in tips) g.ClearVertex(v);
            foreach (int v in tips) g.RemoveVertex(v);
            return tips.Count;
        }

        private static (int Cleared, int Removed) RemoveRepeats(ScGraph g)
        {
            var repeats = new List<int>();
            foreach (var (u, w1) in FindTransitiveEdges(g))
            {
                foreach (int v in g.Out[u])
                {
                    if (u == v) throw Assertion("u != v");
                    if (!g.HasEdge(v, w1)) continue;
                    foreach (int w2 in g.Out[v])
                    {
                        if (v == w2) throw Assertion("v != w2");
                        if (w1 != w2 && !g.HasEdge(w1, w2) && !g.HasEdge(w2, w1)) // edge(w1, w2) / edge(w2, w1)
                        {
                            repeats.Add(v);
                            break;
                        }
                    }
                }
            }

            repeats.Sort();
            repeats = repeats.Distinct().ToList();
            int removed = 0;
            for (int i = 0; i < repeats.Count; i++)
            {
                int u = repeats[i];
                int uc = u ^ 1;
                g.ClearOutEdges(u);
                if (i > 0 && repeats[i - 1] == uc)
                {
                    g.RemoveVertex(u);
                    removed++;
                }
            }

            return (repeats.Count, removed);
        }

        private static void RemoveComplexTransitiveEdges(ScGraph g)
        {
            var transitive = new List<(int, int)>();
            for (int u = 0; u < g.NumVertices; u++)
                foreach (int v in g.Out[u].ToList())
                {
                    var cs = new List<(int Node, int Dist)> { (v, 100000) };
                    var cp = ConstrainedSearch(g, u, cs, out _);
                    if (cp.Count > 1) transitive.Add((u, v));
                }

            foreach (var (u, v) in transitive) g.RemoveEdge(u, v);
        }

        private static int PopBubblesG(ScGraph g)
        {
            var popped = new List<int>();
            foreach (var bubble in DiscoverBubbles(g))
            {
                if (bubble.Count <= 2) throw Assertion("bubble.size() > 2");
                int u = bubble[0], w = bubble[^1];
                if (!g.HasEdge(u, w))
                {
                    if (!IsBubble(g, bubble.ToArray(), 0, bubble.Count)) throw Assertion("isBubble");
                    int d = Math.Max(LongestPath(g, bubble), 1);
                    g.AddEdge(u, w, new ScEp(d, 0, d));
                }

                popped.AddRange(bubble.Skip(1).Take(bubble.Count - 2));
            }

            foreach (int u in popped)
            {
                g.ClearVertex(u);
                g.RemoveVertex(u);
            }

            return popped.Count;
        }

        private static void RemoveWeakEdges(ScGraph g)
        {
            var weak = new List<(int, int)>();
            for (int u1 = 0; u1 < g.NumVertices; u1++)
            {
                for (int idx = 0; idx < g.Out[u1].Count; idx++)
                {
                    int v2 = g.Out[u1][idx];
                    if (g.Out[u1].Count != 2 || g.InDegree(v2) != 2) continue;
                    int v1 = g.Out[u1][0] == v2 ? g.Out[u1][1] : g.Out[u1][0];
                    int u1v1Idx = g.Out[u1][0] == v2 ? 1 : 0;
                    if (v1 == v2) throw Assertion("v1 != v2");
                    if (g.InDegree(v1) != 1) continue;
                    // in_edges(v2): the complements of the out edges of ~v2
                    var ins = g.Out[v2 ^ 1].Select(t => t ^ 1).ToList();
                    int u2 = ins[0] == u1 ? ins[1] : ins[0];
                    if (u1 == u2) throw Assertion("u1 != u2");
                    if (g.Out[u2].Count != 1) continue;
                    uint n = g.Ep[u1][idx].NumPairs;
                    uint nu1v1 = g.Ep[u1][u1v1Idx].NumPairs;
                    uint nu2v2 = g.EdgeEp(u2, v2).NumPairs;
                    if (n < nu1v1 && n < nu2v2) weak.Add((u1, v2));
                }
            }

            foreach (var (u, v) in weak) g.RemoveEdge(u, v);
        }

        private void RemoveLongEdges(ScGraph g)
        {
            var longEdges = new List<(int, int)>();
            for (int u = 0; u < g.NumVertices; u++)
                for (int i = 0; i < g.Out[u].Count; i++)
                    if (g.Ep[u][i].Distance > _opt.MaxGap) longEdges.Add((u, g.Out[u][i]));
            foreach (var (u, v) in longEdges) g.RemoveEdge(u, v);
        }

        private List<int> AddDistEst(ScGraph g1, List<int> path)
        {
            var o = new List<int>(path.Count * 2) { path[0] };
            int u = path[0];
            for (int i = 1; i < path.Count; i++)
            {
                int v = path[i];
                int e0 = _g0.FindEdge(u, v), e1 = g1.FindEdge(u, v);
                if (e0 < 0 && e1 < 0) throw Assertion("e0.second || e1.second");
                var ep = e0 >= 0 ? _g0.Ep[u][e0] : g1.Ep[u][e1];
                if (ep.StdDev == 0)
                {
                    if (ep.Distance >= 0) throw Assertion("d.distance < 0");
                }
                else
                {
                    int distance = Math.Max(ep.Distance, _opt.MinGap);
                    int numN = distance + _k - 1;
                    if (numN < 0) throw Assertion("numN >= 0");
                    o.Add(-Math.Max(numN, 1));
                }

                o.Add(v);
                u = v;
            }

            return o;
        }

        private static List<int> BuildScaffoldLengthHistogram(ScGraph g, List<List<int>> paths)
        {
            var h = new List<int>();
            for (int u = 0; u < g.NumVertices; u++) g.Removed[u] = false;
            foreach (var path in paths)
            {
                uint length = g.Length[path[0]];
                for (int i = 1; i < path.Count; i++)
                {
                    int d = g.EdgeEp(path[i - 1], path[i]).Distance;
                    unchecked
                    {
                        length += (uint)Math.Min(0, d);
                        length += g.Length[path[i]];
                    }
                }

                h.Add((int)length);
                foreach (int n in path) g.ClearVertex(n);
                foreach (int n in path) g.RemoveVertex(n);
            }

            for (int u = 0; u < g.NumVertices; u += 2)
                if (!g.Removed[u]) h.Add((int)g.Length[u]);
            return h;
        }

        private string WriteDot(ScGraph g)
        {
            var sb = new StringBuilder();
            sb.Append("digraph adj {\n").Append("graph [k=").Append(_k).Append("]\nedge [d=").Append(-(_k - 1)).Append("]\n");
            for (int u = 0; u < g.NumVertices; u++)
            {
                if (g.Removed[u]) continue;
                sb.Append('"').Append(NodeName(u)).Append("\" [l=").Append(g.Length[u]).Append("]\n");
            }

            for (int u = 0; u < g.NumVertices; u++)
            {
                if (g.Removed[u]) continue;
                for (int i = 0; i < g.Out[u].Count; i++)
                {
                    int v = g.Out[u][i];
                    if (g.Removed[v]) throw Assertion("!vertex_removed(target)");
                    sb.Append('"').Append(NodeName(u)).Append("\" -> \"").Append(NodeName(v)).Append('"');
                    var ep = g.Ep[u][i];
                    if (!ep.Equals(g.DefaultEp)) sb.Append(" [").Append(FormatEp(ep)).Append(']');
                    sb.Append('\n');
                }
            }

            return sb.Append("}\n").ToString();
        }

        private static string FormatEp(ScEp ep)
        {
            var sb = new StringBuilder("d=").Append(ep.Distance.ToString(CultureInfo.InvariantCulture));
            if (ep.StdDev > 0 || ep.NumPairs > 0)
                sb.Append(" e=").Append(((double)ep.StdDev).ToString("F1", CultureInfo.InvariantCulture)).Append(" n=").Append(ep.NumPairs);
            return sb.ToString();
        }

        #endregion

        #region optimisation

        private readonly Dictionary<(int, int), ScaffoldRes> _memo = [];

        private ScaffoldRes Memoized(int n, int s)
        {
            if (_memo.TryGetValue((n, s), out var r)) return r with { Metrics = "" };
            string dot = "";
            var res = ScaffoldOnce(n, s, false, [], ref dot);
            _memo[(n, s)] = res;
            _stderr.Append(res.Metrics);
            return res;
        }

        private ScaffoldRes OptimizeN((int First, int Second) minEdgeWeight, int minContigLength)
        {
            var table = new StringBuilder();
            int bestn = 0;
            uint bestN50 = 0;
            for (int n = minEdgeWeight.First; n <= minEdgeWeight.Second; n += _opt.MinPairsStep)
            {
                var r = Memoized(n, minContigLength);
                table.Append(r.Metrics);
                if (r.N50 > bestN50)
                {
                    bestN50 = r.N50;
                    bestn = n;
                }
            }

            return new ScaffoldRes(bestn, minContigLength, bestN50, table.ToString());
        }

        private ScaffoldRes OptimizeS(int minEdgeWeight, (int First, int Second) minContigLength)
        {
            var table = new StringBuilder();
            int bests = 0;
            uint bestN50 = 0;
            const double step = 2.154434690031884; // cbrt(10), the compile-time (correctly rounded) constant of the binary; glibc's runtime cbrt(10) is one ulp lower
            uint ilast = (uint)Math.Round(Math.Log(minContigLength.Second) / Math.Log(step), MidpointRounding.AwayFromZero);
            for (uint i = (uint)Math.Round(Math.Log(minContigLength.First) / Math.Log(step), MidpointRounding.AwayFromZero); i <= ilast; ++i)
            {
                uint s = (uint)Math.Pow(step, (int)i);
                double nearestDecade = Math.Pow(10, Math.Floor(Math.Log10(s)));
                s = (uint)(Math.Round(s / nearestDecade, MidpointRounding.AwayFromZero) * nearestDecade);
                var r = Memoized(minEdgeWeight, (int)s);
                table.Append(r.Metrics);
                if (r.N50 > bestN50)
                {
                    bestN50 = r.N50;
                    bests = (int)s;
                }
            }

            return new ScaffoldRes(minEdgeWeight, bests, bestN50, table.ToString());
        }

        private (int n, int s, uint n50, string metrics) OptimizeGrid((int, int) minEdgeWeight, (int, int) minContigLength)
        {
            _stderr.Append(StatsHeader());
            var table = new StringBuilder();
            var best = new ScaffoldRes(0, 0, 0, "");
            for (int n = minEdgeWeight.Item1; n <= minEdgeWeight.Item2; n += _opt.MinPairsStep)
            {
                var r = OptimizeS(n, minContigLength);
                table.Append(r.Metrics);
                if (r.N50 > best.N50) best = r;
            }

            return (best.N, best.S, best.N50, table.ToString());
        }

        private (int n, int s, uint n50, string metrics) OptimizeLine((int First, int Second) minEdgeWeight, (int First, int Second) minContigLength)
        {
            _stderr.Append(StatsHeader());
            var table = new StringBuilder();
            var best = new ScaffoldRes((minEdgeWeight.First + minEdgeWeight.Second) / 2, minContigLength.Second, 0, "");
            int maxIterations = 1 + (minEdgeWeight.Second - minEdgeWeight.First) / _opt.MinPairsStep;
            for (int i = 0; i < maxIterations; ++i)
            {
                int previousS = best.S;
                best = OptimizeS(best.N, minContigLength);
                table.Append(best.Metrics);
                if (best.S == previousS) break;
                int previousN = best.N;
                best = OptimizeN(minEdgeWeight, best.S);
                table.Append(best.Metrics);
                if (best.N == previousN) break;
            }

            _stderr.Append("\nLine search converged in ").Append(_memo.Count).Append(" iterations.\n");
            return (best.N, best.S, best.N50, table.ToString());
        }

        #endregion
    }

    #endregion
}
