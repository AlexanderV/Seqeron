namespace Seqeron.Genomics.Analysis;

public static partial class RnaSecondaryStructure
{
    #region Minimum pseudoknot layers (exact chromatic number of the crossing graph)

    /// <summary>
    /// The minimum number of pseudoknot-free (nested) layers needed to hold a base-pair set: the exact chromatic
    /// number of its crossing graph (vertices = pairs, edges = crossing pairs i &lt; i' &lt; j &lt; j'). This is the
    /// "minimum number of decompositions" / pseudoknot order + 1 of Antczak et al. (2018) and the exact value of
    /// what <see cref="AssignPseudoknotOrders"/> only bounds from above.
    /// </summary>
    /// <remarks>
    /// <para>
    /// Relation to <see cref="AssignPseudoknotOrders"/>: that procedure maximises layer 0 (biotite / Smit et al. 2008)
    /// and repeats on the removed pairs; its layer count is an upper bound and is one larger than the chromatic number
    /// on some inputs (e.g. pairs (0,4),(1,12),(2,6),(3,10),(8,13),(9,14): 4 layers there, 3 here). Its semantics
    /// (order 0 = maximum nested subset) are unchanged; this method answers a different question.
    /// </para>
    /// <para>
    /// Algorithm, per connected component of the crossing graph (the chromatic number is the maximum over components):
    /// no crossing → 1 layer; bipartite → 2 layers (breadth-first 2-colouring, polynomial; Garey, Johnson, Miller &amp;
    /// Papadimitriou 1980); otherwise exact DSATUR branch and bound (Brélaz 1979) with a greedy-clique lower bound,
    /// bitset adjacency, and the first depth-first dive (plain DSATUR) as the initial upper bound. Colouring circle
    /// graphs with k colours is NP-complete for every k ≥ 4 (Unger 1988), so the worst case is exponential; typical
    /// RNA structures (sparse crossing graphs, a handful of layers) are solved in negligible time. A polynomial
    /// 3-colouring procedure was claimed by Unger (1992) but a counterexample to it is published ("On 3-Coloring Circle
    /// Graphs", GD 2023 / JGAA), so k = 3 has no polynomial fast path here and is
    /// decided by the exact search.
    /// </para>
    /// </remarks>
    /// <param name="basePairs">Base pairs (either orientation, any order).</param>
    /// <returns>0 for an empty set, 1 for a nested set, otherwise the chromatic number of the crossing graph.</returns>
    /// <param name="cancellationToken">
    /// Observed once per vertex pair row of the crossing-graph build and once per search node / DSATUR step of the exact colouring
    /// (the node itself costs O(n·k/64), so the poll is negligible); a cancelled token throws
    /// <see cref="OperationCanceledException"/> promptly, which matters because the exact search is exponential in the worst case.
    /// </param>
    /// <exception cref="ArgumentNullException"><paramref name="basePairs"/> is null.</exception>
    /// <exception cref="ArgumentException">A pair has equal or negative ends, or a position occurs in more than one pair.</exception>
    /// <exception cref="OperationCanceledException"><paramref name="cancellationToken"/> was cancelled.</exception>
    public static int MinimumPseudoknotLayers(IReadOnlyList<BasePair> basePairs, CancellationToken cancellationToken = default)
    {
        var layers = AssignMinimumPseudoknotLayers(basePairs, cancellationToken);
        return layers.Count == 0 ? 0 : layers.Max() + 1;
    }

    /// <summary>
    /// A layer (0-based) for every base pair using the minimum possible number of layers
    /// (<see cref="MinimumPseudoknotLayers"/>): pairs in the same layer never cross, so each layer is a nested
    /// secondary structure. Unlike <see cref="AssignPseudoknotOrders"/> layer 0 is not required to be a maximum
    /// nested subset, and among optimal colourings no particular one is promised (it is deterministic).
    /// </summary>
    /// <param name="basePairs">Base pairs (either orientation, any order).</param>
    /// <returns>The layer of each input pair, index-aligned with <paramref name="basePairs"/>, using layers 0..k−1.</returns>
    /// <param name="cancellationToken">
    /// Observed once per vertex pair row of the crossing-graph build and once per search node / DSATUR step of the exact colouring
    /// (the node itself costs O(n·k/64), so the poll is negligible); a cancelled token throws
    /// <see cref="OperationCanceledException"/> promptly, which matters because the exact search is exponential in the worst case.
    /// </param>
    /// <exception cref="ArgumentNullException"><paramref name="basePairs"/> is null.</exception>
    /// <exception cref="ArgumentException">A pair has equal or negative ends, or a position occurs in more than one pair.</exception>
    /// <exception cref="OperationCanceledException"><paramref name="cancellationToken"/> was cancelled.</exception>
    public static IReadOnlyList<int> AssignMinimumPseudoknotLayers(IReadOnlyList<BasePair> basePairs, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(basePairs);
        int m = basePairs.Count;
        var lo = new int[m];
        var hi = new int[m];
        int maxPos = -1;
        for (int t = 0; t < m; t++)
        {
            lo[t] = Math.Min(basePairs[t].Position1, basePairs[t].Position2);
            hi[t] = Math.Max(basePairs[t].Position1, basePairs[t].Position2);
            maxPos = Math.Max(maxPos, hi[t]);
        }
        BuildPartnerTable(maxPos + 1, basePairs.Select(bp => (bp.Position1, bp.Position2)), nameof(basePairs)); // validation only

        int words = (m + 63) >> 6;
        var adj = new ulong[m][];
        for (int t = 0; t < m; t++) adj[t] = new ulong[words];
        for (int a = 0; a < m; a++)
        {
            cancellationToken.ThrowIfCancellationRequested();
            for (int b = a + 1; b < m; b++)
                if ((lo[a] < lo[b] && lo[b] < hi[a] && hi[a] < hi[b]) ||
                    (lo[b] < lo[a] && lo[a] < hi[b] && hi[b] < hi[a]))
                {
                    adj[a][b >> 6] |= 1UL << (b & 63);
                    adj[b][a >> 6] |= 1UL << (a & 63);
                }
        }

        var layer = new int[m];
        var seen = new bool[m];
        for (int s = 0; s < m; s++)
        {
            if (seen[s]) continue;
            var comp = new List<int> { s };
            seen[s] = true;
            for (int h = 0; h < comp.Count; h++)
                foreach (int w in Neighbours(adj[comp[h]], m))
                    if (!seen[w]) { seen[w] = true; comp.Add(w); }
            var colours = ColourComponent(comp, adj, cancellationToken);
            for (int h = 0; h < comp.Count; h++) layer[comp[h]] = colours[h];
        }
        return layer;
    }

    private static IEnumerable<int> Neighbours(ulong[] row, int count)
    {
        for (int w = 0; w < row.Length; w++)
        {
            ulong bits = row[w];
            while (bits != 0)
            {
                int bit = System.Numerics.BitOperations.TrailingZeroCount(bits);
                bits &= bits - 1;
                int v = (w << 6) + bit;
                if (v < count) yield return v;
            }
        }
    }

    // Optimal colouring of one connected component (global vertex ids in comp, adjacency over global ids).
    private static int[] ColourComponent(List<int> comp, ulong[][] adjGlobal, CancellationToken ct)
    {
        int n = comp.Count;
        var colour = new int[n];
        if (n == 1) return colour;

        var index = new Dictionary<int, int>(n);
        for (int h = 0; h < n; h++) index[comp[h]] = h;
        int words = (n + 63) >> 6;
        var adj = new ulong[n][];
        var degree = new int[n];
        for (int h = 0; h < n; h++)
        {
            adj[h] = new ulong[words];
            foreach (int w in Neighbours(adjGlobal[comp[h]], adjGlobal.Length))
            {
                int k = index[w];
                adj[h][k >> 6] |= 1UL << (k & 63);
                degree[h]++;
            }
        }

        // Fast path: bipartite component → 2 layers (BFS 2-colouring).
        Array.Fill(colour, -1);
        colour[0] = 0;
        var queue = new Queue<int>();
        queue.Enqueue(0);
        bool bipartite = true;
        while (queue.Count > 0 && bipartite)
        {
            int v = queue.Dequeue();
            foreach (int w in Neighbours(adj[v], n))
            {
                if (colour[w] < 0) { colour[w] = 1 - colour[v]; queue.Enqueue(w); }
                else if (colour[w] == colour[v]) { bipartite = false; break; }
            }
        }
        if (bipartite) return colour;

        return new ExactColouring(adj, degree, ct).Solve();
    }

    // Exact graph colouring of a non-bipartite connected component (lower bound >= 3).
    //  1. lower bound: largest clique found greedily from every start vertex;
    //  2. upper bound and fallback: plain DSATUR (Brélaz 1979);
    //  3. for k = lower .. upper-1 the decision "is the graph k-colourable?" is solved exactly by backtracking with
    //     per-vertex colour-domain bitsets, forward checking, minimum-remaining-values vertex choice (DSATUR rule
    //     generalised: fewest remaining colours, ties by degree), the clique pre-coloured with colours 0..w-1 and the
    //     interchangeable never-used colours collapsed to one branch (symmetry breaking). The first satisfiable k is
    //     the chromatic number. Exponential in the worst case (k-colouring circle graphs is NP-complete for k >= 4,
    //     Unger 1988).
    private sealed class ExactColouring
    {
        private readonly int _n;
        private readonly ulong[][] _adj;
        private readonly int[] _degree;
        private readonly CancellationToken _ct;
        private readonly int[][] _neighbours;
        private int _k, _dw;
        private ulong[] _dom = null!;        // _n × _dw colour-domain words
        private int[] _colour = null!;
        private int[] _classSize = null!;
        private readonly List<(int Vertex, int Colour)> _trail = new();

        public ExactColouring(ulong[][] adj, int[] degree, CancellationToken ct)
        {
            _ct = ct;
            _adj = adj;
            _degree = degree;
            _n = adj.Length;
            _neighbours = new int[_n][];
            for (int v = 0; v < _n; v++) _neighbours[v] = Neighbours(adj[v], _n).ToArray();
        }

        public int[] Solve()
        {
            var clique = GreedyClique();
            var best = Dsatur(out int bestCount);
            for (int k = Math.Max(3, clique.Count); k < bestCount; k++)
            {
                var found = Decide(k, clique);
                if (found != null) return found;
            }
            return best;
        }

        // Plain DSATUR heuristic colouring.
        private int[] Dsatur(out int count)
        {
            var colour = new int[_n];
            Array.Fill(colour, -1);
            var neighbourColours = new HashSet<int>[_n];
            for (int v = 0; v < _n; v++) neighbourColours[v] = new HashSet<int>();
            count = 0;
            for (int step = 0; step < _n; step++)
            {
                _ct.ThrowIfCancellationRequested();
                int v = -1;
                for (int u = 0; u < _n; u++)
                    if (colour[u] < 0 && (v < 0 || neighbourColours[u].Count > neighbourColours[v].Count ||
                        (neighbourColours[u].Count == neighbourColours[v].Count && _degree[u] > _degree[v])))
                        v = u;
                int c = 0;
                while (neighbourColours[v].Contains(c)) c++;
                colour[v] = c;
                count = Math.Max(count, c + 1);
                foreach (int w in _neighbours[v]) neighbourColours[w].Add(c);
            }
            return colour;
        }

        // Is the graph k-colourable? Returns a colouring or null.
        private int[]? Decide(int k, List<int> clique)
        {
            _k = k;
            _dw = (k + 63) >> 6;
            _dom = new ulong[_n * _dw];
            for (int v = 0; v < _n; v++)
            {
                for (int c = 0; c < k; c++) _dom[v * _dw + (c >> 6)] |= 1UL << (c & 63);
            }
            _colour = new int[_n];
            Array.Fill(_colour, -1);
            _classSize = new int[k];
            _trail.Clear();
            for (int i = 0; i < clique.Count; i++)
                if (!Assign(clique[i], i)) return null;
            return Search(clique.Count) ? (int[])_colour.Clone() : null;
        }

        private bool Has(int v, int c) => (_dom[v * _dw + (c >> 6)] & (1UL << (c & 63))) != 0;

        // Colours v with c and removes c from its uncoloured neighbours' domains; false if one becomes empty
        // (the trail still records every removal so Undo restores the state).
        private bool Assign(int v, int c)
        {
            _colour[v] = c;
            _classSize[c]++;
            bool ok = true;
            foreach (int u in _neighbours[v])
            {
                if (_colour[u] >= 0 || !Has(u, c)) continue;
                _dom[u * _dw + (c >> 6)] &= ~(1UL << (c & 63));
                _trail.Add((u, c));
                if (ok && DomainSize(u) == 0) ok = false;
            }
            return ok;
        }

        private void Undo(int v, int mark)
        {
            for (int t = _trail.Count - 1; t >= mark; t--)
            {
                var (u, c) = _trail[t];
                _dom[u * _dw + (c >> 6)] |= 1UL << (c & 63);
            }
            _trail.RemoveRange(mark, _trail.Count - mark);
            _classSize[_colour[v]]--;
            _colour[v] = -1;
        }

        private int DomainSize(int v)
        {
            int size = 0;
            for (int w = 0; w < _dw; w++) size += System.Numerics.BitOperations.PopCount(_dom[v * _dw + w]);
            return size;
        }

        private bool Search(int coloured)
        {
            _ct.ThrowIfCancellationRequested(); // one poll per search node
            if (coloured == _n) return true;
            int v = -1, vSize = int.MaxValue;
            for (int u = 0; u < _n; u++)
            {
                if (_colour[u] >= 0) continue;
                int size = DomainSize(u);
                if (size < vSize || (size == vSize && _degree[u] > _degree[v])) { v = u; vSize = size; }
            }
            bool triedFresh = false;
            for (int c = 0; c < _k; c++)
            {
                if (!Has(v, c)) continue;
                if (_classSize[c] == 0)
                {
                    if (triedFresh) continue; // never-used colours are interchangeable
                    triedFresh = true;
                }
                int mark = _trail.Count;
                bool ok = Assign(v, c) && Search(coloured + 1);
                if (ok) return true;
                Undo(v, mark);
            }
            return false;
        }

        // Largest clique found greedily from every start vertex (candidates taken by decreasing degree).
        private List<int> GreedyClique()
        {
            var order = Enumerable.Range(0, _n).OrderByDescending(v => _degree[v]).ToArray();
            List<int> best = new() { 0 };
            int words = _adj[0].Length;
            for (int s = 0; s < _n; s++)
            {
                _ct.ThrowIfCancellationRequested();
                var cand = (ulong[])_adj[s].Clone();
                var clique = new List<int> { s };
                foreach (int v in order)
                {
                    if ((cand[v >> 6] & (1UL << (v & 63))) == 0) continue;
                    clique.Add(v);
                    for (int w = 0; w < words; w++) cand[w] &= _adj[v][w];
                }
                if (clique.Count > best.Count) best = clique;
            }
            return best;
        }
    }

    #endregion
}
