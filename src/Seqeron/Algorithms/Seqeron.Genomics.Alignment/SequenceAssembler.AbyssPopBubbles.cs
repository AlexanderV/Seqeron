using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// Port of ABySS <c>PopBubbles</c> (<c>PopBubbles/PopBubbles.cpp</c>, <c>Graph/PopBubbles.h</c>, <c>Graph/ContigGraphAlgorithms.h</c> <c>assemble</c> / <c>assemble_stranded</c>, <c>Align/alignGlobal.cc</c>, 2.3.7; R23a, F2144): finds the
/// simple bubbles of the contig adjacency graph (a vertex whose out edges lead through single-contig branches to one tail), pops the lower-coverage branches that are similar enough (global alignment identity)
/// and optionally scaffolds over the other bubbles. In the <c>abyss-pe</c> pipeline the popped contigs (<c>x-2.path</c>) are removed by <c>MergeContigs</c> into <c>x-3.fa</c> (the unitigs).
/// </summary>
public static partial class SequenceAssembler
{
    #region ABySS PopBubbles (R23a, F2144)

    /// <summary>Options of <see cref="AbyssPopBubbles"/> (<c>PopBubbles</c> command line).</summary>
    /// <param name="K"><c>-k</c> (required).</param>
    /// <param name="MaxBranches"><c>-a</c>: maximum number of branches of a popped bubble (default 2).</param>
    /// <param name="BubbleLength"><c>-b</c>: pop bubbles whose branches are shorter than this (default 10000 bp).</param>
    /// <param name="Identity"><c>-p</c>: minimum identity of the aligned branches (default 0.9; 0 pops without aligning and then needs no sequences).</param>
    /// <param name="MinCoverage"><c>-c</c>: remove contigs with a mean k-mer coverage below this (default 0).</param>
    /// <param name="Scaffold"><c>--scaffold</c>: scaffold over the bubbles that are not popped.</param>
    /// <param name="StrandSpecific"><c>--SS</c>: assemble only the forward strand (<c>assemble_stranded</c>) when writing the graph.</param>
    /// <param name="WriteGraph"><c>-g FILE</c>: remove the popped contigs, assemble the unambiguous paths and return the updated graph (standard output then lists the paths, not the popped contigs).</param>
    /// <param name="BubbleGraph"><c>--bubble-graph</c>: write a dot graph of the bubbles instead of the popped contig names.</param>
    public sealed record AbyssPopBubblesOptions(int K, int MaxBranches = 2, int BubbleLength = 10000, float Identity = 0.9f, float MinCoverage = 0f, bool Scaffold = false, bool StrandSpecific = false,
        bool WriteGraph = false, bool BubbleGraph = false);

    /// <summary>Output of <see cref="AbyssPopBubbles"/>.</summary>
    /// <param name="Stdout">Standard output: the popped contig names (sorted by contig index), or the bubble graph, or (with <see cref="AbyssPopBubblesOptions.WriteGraph"/>) the names and paths of the assembled contigs.</param>
    /// <param name="GraphAdj">The <c>-g</c> graph in ADJ format (empty unless requested).</param>
    /// <param name="Popped">Names of the popped contigs (sorted by contig index, unique).</param>
    /// <param name="Bubbles">Counters as the verbose summary line prints them: bubbles, popped, scaffolded, complex, too long, too many, dissimilar (each (n + 1) / 2).</param>
    public sealed record AbyssPopBubblesResult(string Stdout, string GraphAdj, IReadOnlyList<string> Popped, (int Bubbles, int Popped, int Scaffolds, int Complex, int TooLong, int TooMany, int Dissimilar) Bubbles);

    /// <summary>
    /// Runs <c>PopBubbles -k K [-a A] [-b B] [-p P] [-c C] [--scaffold] [--SS] [-g GRAPH] [--bubble-graph] FASTA ADJ</c>. <paramref name="fastaText"/> is needed (and read) only when the identity is positive; its
    /// records must be in the order of the vertex lines of <paramref name="adjText"/>, records that are not in the graph are ignored.
    /// </summary>
    public static AbyssPopBubblesResult AbyssPopBubbles(string fastaText, string adjText, AbyssPopBubblesOptions options)
    {
        ArgumentNullException.ThrowIfNull(fastaText);
        ArgumentNullException.ThrowIfNull(adjText);
        ArgumentNullException.ThrowIfNull(options);
        if (options.K < 1) throw new ArgumentException("options: K (-k) must be at least 1.", nameof(options));
        if (options.MaxBranches < 0 || options.BubbleLength < 0) throw new ArgumentException("options: MaxBranches (-a) and BubbleLength (-b) must not be negative.", nameof(options));
        return new PbRun(options).Run(fastaText, adjText);
    }

    private sealed class PbRun
    {
        private readonly AbyssPopBubblesOptions _opt;
        private readonly int _k;
        private PoGraph _g = null!;
        private readonly List<string> _contigs = [];
        private readonly List<int> _popped = [];
        private int _bubbles, _poppedCount, _scaffold, _notSimple, _tooLong, _tooMany, _dissimilar;
        private readonly StringBuilder _out = new();

        public PbRun(AbyssPopBubblesOptions opt)
        {
            _opt = opt;
            _k = opt.K;
        }

        private static InvalidOperationException Assertion(string what) => new($"PopBubbles assertion failed: {what}");

        private string NodeName(int node)
        {
            if (node < 0) return $"{-node}N";
            return _g.ContigNames[node / 2] + (((node & 1) == 1) ? "-" : "+");
        }

        public AbyssPopBubblesResult Run(string fastaText, string adjText)
        {
            _g = PoGraph.ReadAdj(adjText, _k);
            if (_opt.Identity > 0) ReadContigs(fastaText);

            // Remove contigs with insufficient coverage.
            if (_opt.MinCoverage > 0) FilterGraph();

            if (_opt.BubbleGraph) _out.Append("digraph bubbles {\n");
            foreach (var bubble in SequenceAssembler.DiscoverBubbles(_g)) PopOrScaffoldBubble(bubble);

            // Each bubble should be identified twice. Remove the duplicate.
            var popped = _popped.Distinct().OrderBy(x => x).ToList();
            if (_opt.BubbleGraph) _out.Append("}\n");
            else
                foreach (int id in popped) _out.Append(_g.ContigNames[id]).Append('\n');

            string graph = "";
            if (_opt.WriteGraph)
            {
                foreach (int id in popped)
                {
                    _g.ClearVertex(2 * id);
                    _g.RemoveVertex(2 * id);
                }

                graph = AssembleAndWrite();
            }

            var counts = ((_bubbles + 1) / 2, (_poppedCount + 1) / 2, (_scaffold + 1) / 2, (_notSimple + 1) / 2, (_tooLong + 1) / 2, (_tooMany + 1) / 2, (_dissimilar + 1) / 2);
            return new AbyssPopBubblesResult(_out.ToString(), graph, popped.Select(i => _g.ContigNames[i]).ToList(), counts);
        }

        private void ReadContigs(string fastaText)
        {
            string? name = null;
            var seq = new StringBuilder();
            void Flush()
            {
                if (name == null) return;
                int id = _g.ContigNames.IndexOf(name);
                if (id >= 0)
                {
                    if (_contigs.Count != id) throw Assertion("contigs.size() == get(g_contigNames, rec.id)");
                    _contigs.Add(seq.ToString());
                }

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
            if (_contigs.Count == 0) throw Assertion("!contigs.empty()");
        }

        private void FilterGraph()
        {
            for (int u = 0; u < _g.NumVertices; u++)
            {
                if (_g.Removed[u]) continue;
                uint length = _g.Length[u];
                if (length < _k) throw Assertion("vp.length >= opt::k");
                float mean = (float)_g.Coverage[u] / (length - (uint)_k + 1);
                if (mean < _opt.MinCoverage)
                {
                    _g.ClearVertex(u);
                    _g.RemoveVertex(u);
                    _popped.Add(u / 2);
                }
            }
        }

        private void PopOrScaffoldBubble(List<int> bubble)
        {
            _bubbles++;
            if (!PopSimpleBubble(bubble[0]) && _opt.Scaffold)
            {
                _scaffold++;
                ScaffoldBubble(bubble);
            }
        }

        private void ScaffoldBubble(List<int> bubble)
        {
            if (bubble.Count <= 2) throw Assertion("bubble.size() > 2");
            int u = bubble[0], w = bubble[^1];
            if (_g.HasEdge(u, w)) return; // Already scaffolded.
            var topo = bubble.ToArray();
            if (!SequenceAssembler.IsBubble(_g, topo, 0, topo.Length)) throw Assertion("isBubble");
            for (int i = 1; i < bubble.Count - 1; i++) _popped.Add(bubble[i] / 2);
            _g.AddEdge(u, w, Math.Max(SequenceAssembler.LongestPath(_g, bubble), 1));
        }

        private int GetDistance(int u, int v) => _g.EdgeDistance(u, v);

        private bool PopSimpleBubble(int v)
        {
            var adj = _g.Out[v].ToList();
            int nbranches = adj.Count;
            if (nbranches < 2) throw Assertion("nbranches >= 2");
            int v1 = adj[0];
            if (_g.Out[v1].Count != 1)
            {
                _notSimple++;
                return false;
            }

            int tail = _g.Out[v1][0];
            if (v == (tail ^ 1) || _g.InDegree(tail) != nbranches)
            {
                _notSimple++;
                return false;
            }

            // Check that every branch is simple and ends at the same node.
            foreach (int b in adj)
            {
                if (_g.Out[b].Count != 1 || _g.InDegree(b) != 1)
                {
                    _notSimple++;
                    return false;
                }

                if (_g.Out[b][0] != tail)
                {
                    _notSimple++;
                    return false;
                }
            }

            if (nbranches > _opt.MaxBranches)
            {
                _tooMany++;
                return false;
            }

            uint maxLength = adj.Max(b => _g.Length[b]);
            if (maxLength >= (uint)_opt.BubbleLength)
            {
                _tooLong++;
                return false;
            }

            float identity = _opt.Identity == 0 ? 0 : GetAlignmentIdentity(v, tail, adj);
            if (identity < _opt.Identity)
            {
                _dissimilar++;
                return false;
            }

            _poppedCount++;
            PopBubble(v, tail, adj);
            return true;
        }

        private void PopBubble(int v, int tail, List<int> adj)
        {
            if (adj.Count <= 1 || adj.Count != _g.InDegree(tail)) throw Assertion("nbranches > 1 && nbranches == in_degree(tail)");
            // std::sort by decreasing coverage (libstdc++ introsort above 16 branches: ties are not stable there)
            var sorted = adj.ToList();
            LibstdcxxSort.Sort(sorted, (x, y) => _g.Coverage[x] > _g.Coverage[y]);
            if (_opt.BubbleGraph)
            {
                _out.Append('"').Append(NodeName(v)).Append("\" -> {");
                foreach (int b in sorted) _out.Append(" \"").Append(NodeName(b)).Append('"');
                _out.Append(" } -> \"").Append(NodeName(tail)).Append("\"\n");
            }

            foreach (int b in sorted.Skip(1)) _popped.Add(b / 2);
        }

        private string GetSequence(int u)
        {
            int i = u / 2;
            if (i >= _contigs.Count) throw Assertion("i < g_contigs.size()");
            string seq = _contigs[i];
            return (u & 1) == 1 ? ReverseComplementKeepCase(seq) : seq;
        }

        private float GetAlignmentIdentity(int t, int v, List<int> branches)
        {
            var inDists = branches.Select(b => GetDistance(t, b)).ToList();
            var outDists = branches.Select(b => GetDistance(b, v)).ToList();
            var insertLens = branches.Select(b => GetDistance(t, b) + (int)_g.Length[b] + GetDistance(b, v)).ToList();
            int maxInOverlap = -inDists.Min();
            if (maxInOverlap < 0) throw Assertion("max_in_overlap >= 0");
            int maxOutOverlap = -outDists.Min();
            if (maxOutOverlap < 0) throw Assertion("max_out_overlap >= 0");
            int minInsertLen = insertLens.Min(), maxInsertLen = insertLens.Max();
            float maxIdentity = (float)(minInsertLen + maxInOverlap + maxOutOverlap) / (maxInsertLen + maxInOverlap + maxOutOverlap);
            if (minInsertLen <= 0 || maxIdentity < _opt.Identity) return maxIdentity;

            var seqs = branches.Select(GetSequence).ToList();
            for (int i = 0; i < seqs.Count; i++)
            {
                int n = seqs[i].Length;
                int l = -inDists[i], r = -outDists[i];
                if (n <= l + r) throw Assertion("n > l + r");
                seqs[i] = seqs[i].Substring(l, n - l - r);
            }

            var (matches, consensusSize, _) = AbyssAlignSeqs(seqs);
            return (float)(matches + maxInOverlap + maxOutOverlap) / (consensusSize + maxInOverlap + maxOutOverlap);
        }

        #region assemble

        private string AssembleAndWrite()
        {
            int numContigs = _g.NumVertices / 2;
            PoGraph? orig = _opt.Scaffold ? CloneGraph() : null;
            var paths = AssembleContigGraph(_g, _opt.StrandSpecific);
            long next = 0;
            for (int i = 0; i < paths.Count; i++)
            {
                string name = CreateAbyssContigName(_g, ref next);
                _g.ContigNames[numContigs + i] = name;
                _out.Append(name).Append('\t').Append(string.Join(' ', (orig != null ? AddDistance(orig, paths[i]) : paths[i]).Select(NodeName))).Append('\n');
            }

            return _g.WriteAdj();
        }

        private PoGraph CloneGraph()
        {
            var c = new PoGraph { K = _g.K };
            for (int i = 0; i < _g.NumVertices / 2; i++) c.AddVertex(_g.ContigNames[i], _g.Length[2 * i], _g.Coverage[2 * i]);
            for (int u = 0; u < _g.NumVertices; u++)
            {
                c.Removed[u] = _g.Removed[u];
                c.Out[u].AddRange(_g.Out[u]);
                c.Dist[u].AddRange(_g.Dist[u]);
            }

            return c;
        }

        private List<int> AddDistance(PoGraph g, List<int> path)
        {
            var o = new List<int>(path.Count) { path[0] };
            int u = path[0];
            for (int i = 1; i < path.Count; i++)
            {
                int v = path[i];
                int distance = g.EdgeDistance(u, v);
                if (distance >= 0)
                {
                    int numN = distance + _k - 1;
                    o.Add(-Math.Max(numN, 1));
                }

                o.Add(v);
                u = v;
            }

            return o;
        }

        #endregion
    }

    #endregion
}
