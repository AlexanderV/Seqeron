using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// Port of ABySS <c>abyss-filtergraph</c> (<c>FilterGraph/FilterGraph.cc</c>, <c>Graph/ContigGraphAlgorithms.h</c> <c>pruneTips_if</c> / <c>removeIslands_if</c> / <c>assemble</c>, <c>Common/ContigPath.h</c> <c>markSeenInPath</c>,
/// 2.3.7; R23a, F2146): removes contigs from the contig adjacency graph (listed contigs, shims that add no sequence, islands, tips, short / long contigs, low / high coverage, edges whose overlap disagrees with the
/// sequences) and optionally assembles the unambiguous paths.
/// </summary>
public static partial class SequenceAssembler
{
    #region ABySS abyss-filtergraph (R23a, F2146)

    /// <summary>Options of <see cref="AbyssFilterGraph"/> (<c>abyss-filtergraph</c> command line).</summary>
    /// <param name="K"><c>-k</c> (required).</param>
    /// <param name="MinCoverage"><c>-c</c>: remove contigs with a mean k-mer coverage below this.</param>
    /// <param name="MaxCoverage"><c>-C</c>: remove contigs with a mean k-mer coverage of at least this (the binary also clears the vertices that are already removed or ignored).</param>
    /// <param name="MinLength"><c>-l</c>: remove contigs shorter than this.</param>
    /// <param name="MaxLength"><c>-L</c>: remove contigs longer than this.</param>
    /// <param name="MinOverlap"><c>-m</c>: the minimum overlap allowed between two contigs after a shim is removed (default 10).</param>
    /// <param name="IslandLength"><c>-T</c>: remove island contigs shorter than this.</param>
    /// <param name="TipLength"><c>-t</c>: remove tips shorter than this.</param>
    /// <param name="Shim"><c>--shim</c> (default) / <c>--no-shim</c>: remove short contigs that do not contribute any sequence.</param>
    /// <param name="ShimMaxDegree"><c>--shim-max-degree</c>: only shims whose smaller degree is at most this are removed (default 1).</param>
    /// <param name="Assemble"><c>--assemble</c>: assemble the unambiguous paths (standard output).</param>
    /// <param name="StrandSpecific"><c>--SS</c>: assemble only forward vertices.</param>
    public sealed record AbyssFilterGraphOptions(int K, float MinCoverage = 0, float MaxCoverage = 0, int MinLength = 0, int MaxLength = 0, int MinOverlap = 10, int IslandLength = 0, int TipLength = 0,
        bool Shim = true, int ShimMaxDegree = 1, bool Assemble = false, bool StrandSpecific = false);

    /// <summary>Output of <see cref="AbyssFilterGraph"/>.</summary>
    /// <param name="GraphAdj">The filtered graph in ADJ format (the <c>-g</c> file; it is written before the paths are assembled).</param>
    /// <param name="Stdout">The assembled paths (<c>name TAB path</c>), empty without <c>--assemble</c>.</param>
    public sealed record AbyssFilterGraphResult(string GraphAdj, string Stdout);

    /// <summary>
    /// Runs <c>abyss-filtergraph -k K [options] [-i IGNORE] [-r REMOVE] ADJ [FASTA]</c>. <paramref name="ignoreText"/> is a path file whose contigs are never removed (<c>-i</c>), <paramref name="removeText"/> a list of
    /// contig names to remove first (<c>-r</c>); with <paramref name="fastaText"/> the edges whose overlap disagrees with the contig sequences are removed.
    /// </summary>
    public static AbyssFilterGraphResult AbyssFilterGraph(string adjText, AbyssFilterGraphOptions options, string? ignoreText = null, string? removeText = null, string? fastaText = null)
    {
        ArgumentNullException.ThrowIfNull(adjText);
        ArgumentNullException.ThrowIfNull(options);
        if (options.K < 1) throw new ArgumentException("options: K (-k) must be at least 1.", nameof(options));
        if (options.MinOverlap < 0) throw new ArgumentException("options: MinOverlap (-m) must not be negative.", nameof(options));
        return new FgRun(options).Run(adjText, ignoreText, removeText, fastaText);
    }

    private sealed class FgRun
    {
        private readonly AbyssFilterGraphOptions _opt;
        private readonly int _k;
        private PoGraph _g = null!;
        private bool[] _seen = [];
        private readonly List<string> _contigs = [];

        public FgRun(AbyssFilterGraphOptions opt)
        {
            _opt = opt;
            _k = opt.K;
        }

        private static InvalidOperationException Assertion(string what) => new($"abyss-filtergraph assertion failed: {what}");

        private int ContigIndex(string name)
        {
            int id = _g.ContigNames.IndexOf(name);
            if (id < 0) throw new ArgumentException($"error: unexpected ID: `{name}'");
            return id;
        }

        public AbyssFilterGraphResult Run(string adjText, string? ignoreText, string? removeText, string? fastaText)
        {
            _g = PoGraph.ReadAdj(adjText, _k);
            _seen = new bool[_g.NumVertices / 2];
            if (ignoreText != null) MarkSeenInPath(ignoreText);

            if (removeText != null)
                foreach (string name in removeText.Split([' ', '\t', '\n', '\r'], StringSplitOptions.RemoveEmptyEntries)) RemoveContig(2 * ContigIndex(name));

            if (_opt.Shim) RemoveShims();

            if (_opt.IslandLength > 0)
            {
                for (int u = 0; u < _g.NumVertices; u++)
                {
                    if (_g.Removed[u]) continue;
                    if (ShorterThan(u, _opt.IslandLength) && _g.InDegree(u) == 0 && _g.Out[u].Count == 0)
                    {
                        _g.ClearVertex(u);
                        _g.RemoveVertex(u);
                    }
                }
            }

            if (_opt.TipLength > 0)
            {
                int prev;
                do
                {
                    prev = PruneTipsCount();
                }
                while (prev > 0);
            }

            if (_opt.MinLength > 0) RemoveContigsIf(u => ShorterThan(u, _opt.MinLength));
            if (_opt.MaxLength > 0) RemoveContigsIf(u => _g.Length[u] > (uint)_opt.MaxLength && !_g.Removed[u] && !_seen[u / 2]);
            if (_opt.MinCoverage > 0) RemoveContigsIf(u => CoverageLessThan(u, _opt.MinCoverage));
            if (_opt.MaxCoverage > 0) RemoveContigsIf(u => !CoverageLessThan(u, _opt.MaxCoverage));

            if (fastaText != null)
            {
                ReadContigs(fastaText);
                RemoveInconsistentEdges();
            }

            string graph = _g.WriteAdj();
            var stdout = new StringBuilder();
            if (_opt.Assemble)
            {
                int numContigs = _g.NumVertices / 2;
                var paths = AssembleContigGraph(_g, _opt.StrandSpecific);
                long next = 0;
                for (int i = 0; i < paths.Count; i++)
                {
                    string name = CreateAbyssContigName(_g, ref next);
                    _g.ContigNames[numContigs + i] = name;
                    stdout.Append(name).Append('\t').Append(string.Join(' ', paths[i].Select(NodeName))).Append('\n');
                }
            }

            return new AbyssFilterGraphResult(graph, stdout.ToString());
        }

        private string NodeName(int node)
        {
            if (node < 0) return $"{-node}N";
            return _g.ContigNames[node / 2] + (((node & 1) == 1) ? "-" : "+");
        }

        /// <summary><c>markSeenInPath</c>: a line <c>id TAB path</c> marks the contigs of the path (the seed id itself only when the path is empty).</summary>
        private void MarkSeenInPath(string text)
        {
            foreach (string raw in text.Split('\n'))
            {
                var tok = raw.Split([' ', '\t', '\r'], StringSplitOptions.RemoveEmptyEntries);
                if (tok.Length == 0) continue;
                if (tok.Length == 1) _seen[ContigIndex(tok[0])] = true;
                foreach (string t in tok.Skip(1))
                {
                    char c = t[^1];
                    if (c == 'N') continue;
                    _seen[ContigIndex(t[..^1])] = true;
                }
            }
        }

        private void RemoveContig(int v)
        {
            _g.ClearVertex(v);
            _g.RemoveVertex(v);
        }

        private bool ShorterThan(int u, int x) => _g.Length[u] < (uint)x && !_g.Removed[u] && !_seen[u / 2];

        private bool CoverageLessThan(int u, float minCov)
        {
            float mean = (float)_g.Coverage[u] / (_g.Length[u] - (uint)_k + 1);
            return mean < minCov && !_g.Removed[u] && !_seen[u / 2];
        }

        private void RemoveContigsIf(Func<int, bool> p)
        {
            var sc = new List<int>();
            for (int u = 0; u < _g.NumVertices; u++)
                if (p(u)) sc.Add(u);
            foreach (int v in sc) _g.ClearVertex(v);
            foreach (int v in sc) _g.RemoveVertex(v);
        }

        /// <summary><c>pruneTips_if(g, result, ShorterThanX)</c> once; returns the number of removed tips (duplicates included).</summary>
        private int PruneTipsCount()
        {
            var tips = new List<int>();
            for (int u = 0; u < _g.NumVertices; u++)
            {
                if (_g.Out[u].Count < 2) continue;
                foreach (int v in _g.Out[u])
                    if (_g.Out[v].Count == 0 && ShorterThan(v, _opt.TipLength)) tips.Add(v);
            }

            foreach (int v in tips) _g.ClearVertex(v);
            foreach (int v in tips) _g.RemoveVertex(v);
            return tips.Count;
        }

        #region shims

        private bool Removable(int v)
        {
            if (_g.Removed[v]) return false;
            int outDeg = _g.Out[v].Count, inDeg = _g.InDegree(v);
            int minDegree = Math.Min(outDeg, inDeg);
            if (minDegree == 0) return false; // tails
            if (minDegree > _opt.ShimMaxDegree) return false; // too complex
            foreach (int w in _g.Out[v])
                if (v == w || (v ^ 1) == w) return false; // self adjacent

            // the in edges of v are the complements of the out edges of ~v
            var ins = _g.Out[v ^ 1];
            int maxuv = 0;
            for (int i = 0; i < ins.Count; i++)
                if (InDist(v, maxuv) < InDist(v, i)) maxuv = i;
            int maxvw = 0;
            for (int i = 0; i < _g.Out[v].Count; i++)
                if (_g.Dist[v][maxvw] < _g.Dist[v][i]) maxvw = i;
            return InDist(v, maxuv) + (int)_g.Length[v] + _g.Dist[v][maxvw] <= -_opt.MinOverlap;
        }

        /// <summary>The distance of the <paramref name="index"/>-th in edge of <paramref name="v"/>: the edge (source, v) with source = (the index-th target of ~v) ^ 1.</summary>
        private int InDist(int v, int index) => _g.EdgeDistance(_g.Out[v ^ 1][index] ^ 1, v);

        private void RemoveShims()
        {
            var shortContigs = new List<int>();
            for (int u = 0; u < _g.NumVertices; u++)
                if (!_seen[u / 2] && Removable(u)) shortContigs.Add(u);
            while (shortContigs.Count > 0)
            {
                shortContigs.Sort((a, b) =>
                {
                    int dega = _g.Out[a].Count * _g.InDegree(a), degb = _g.Out[b].Count * _g.InDegree(b);
                    if (dega != degb) return dega.CompareTo(degb);
                    if (_g.Length[a] != _g.Length[b]) return _g.Length[a].CompareTo(_g.Length[b]);
                    return a.CompareTo(b);
                });
                shortContigs = RemoveContigs(shortContigs);
            }
        }

        private List<int> RemoveContigs(List<int> sc)
        {
            var next = new List<int>();
            var marked = new bool[_g.NumVertices];
            foreach (int v in sc)
            {
                if (marked[v])
                {
                    next.Add(v);
                    continue;
                }

                if (!Removable(v)) continue;
                var eds = new List<(int U, int W, int X)>();
                var toMark = new List<int>();
                var ins = _g.Out[v ^ 1];
                for (int i = 0; i < ins.Count; i++)
                {
                    int u = ins[i] ^ 1;
                    for (int j = 0; j < _g.Out[v].Count; j++)
                    {
                        int x = InDist(v, i) + (int)_g.Length[v] + _g.Dist[v][j];
                        if (x > 0) throw Assertion("x <= 0");
                        int w = _g.Out[v][j];
                        eds.Add((u, w, x));
                        if (_g.Out[v].Count > 1) toMark.Add(u);
                        if (_g.InDegree(v) > 1) toMark.Add(w);
                    }
                }

                foreach (int m in toMark) marked[m] = true;
                foreach (var (u, w, x) in eds)
                {
                    if (_g.HasEdge(u, w)) continue; // Don't add parallel edges!
                    if (x > -_opt.MinOverlap) throw Assertion("distance <= -opt::minOverlap");
                    _g.AddEdge(u, w, x);
                }

                RemoveContig(v);
            }

            return next;
        }

        #endregion

        #region inconsistent edges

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
        }

        private string GetSequence(int u)
        {
            if (u / 2 >= _contigs.Count) throw Assertion("i < g_contigs.size()");
            string seq = _contigs[u / 2];
            return (u & 1) == 1 ? ReverseComplementKeepCase(seq) : seq;
        }

        private void RemoveInconsistentEdges()
        {
            var bad = new List<(int, int)>();
            for (int u = 0; u < _g.NumVertices; u++)
            {
                for (int i = 0; i < _g.Out[u].Count; i++)
                {
                    int v = _g.Out[u][i];
                    int overlap = _g.Dist[u][i];
                    if (overlap >= 0) throw Assertion("overlap < 0");
                    string su = GetSequence(u), sv = GetSequence(v);
                    int start = su.Length + overlap;
                    for (int j = 0; j < -overlap; j++)
                    {
                        if ((AbyssAmbiguityToBitmask(su[start + j]) & AbyssAmbiguityToBitmask(sv[j])) == 0)
                        {
                            bad.Add((u, v));
                            break;
                        }
                    }
                }
            }

            foreach (var (u, v) in bad) _g.RemoveEdge(u, v);
        }

        #endregion
    }

    #endregion
}
