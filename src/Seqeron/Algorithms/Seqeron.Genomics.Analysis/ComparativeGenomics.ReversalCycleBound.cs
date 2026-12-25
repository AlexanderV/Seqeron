namespace Seqeron.Genomics.Analysis;

public static partial class ComparativeGenomics
{
    /// <summary>
    /// Caprara's alternating-cycle bound. A bicoloured graph with as many black as grey edges (the breakpoint graph
    /// of a partially signed permutation) is relaxed to the linear program over its alternating cycles:
    /// maximise Σ x_C subject to Σ μ(e,C)·x_C ≤ 1 for every edge e, x ≥ 0, where C ranges over the surrogate
    /// alternating cycles (closed walks alternating black and grey that may use an edge twice, μ = 2). This is the
    /// relaxation (5)–(7) of Caprara, Lancia &amp; Ng (INFORMS J. Comput. 13, 2001); its value is an upper bound on
    /// the number of cycles of every alternating-cycle decomposition, and <c>d ≥ b − c</c> (Bafna &amp; Pevzner 1996).
    /// </summary>
    /// <remarks>
    /// Solved by column generation with a primal simplex method. The duals stay non-negative, so the pricing
    /// problem (a cycle of weight below 1, their Theorem 5: a directed cycle of the graph whose arcs are a black
    /// edge followed by a grey edge) is solved exactly by shortest paths. The value returned is certified from the
    /// duals: with w the minimum cycle weight, duals divided by min(1, w) are dual feasible, so
    /// Σ duals / min(1, w) bounds the optimum from above whatever the rounding of the simplex iterations.
    /// </remarks>
    private sealed class AlternatingCycleLp
    {
        private const double Tolerance = 1e-9;

        private readonly int _edges;                  // black edges = grey edges; rows: black 0…m−1, grey m…2m−1
        private readonly int _rows;
        private readonly int[] _arcStart;             // arcs of the directed graph, per tail vertex
        private readonly (int Head, int Black, int Grey)[] _arcs;
        private readonly double[] _inverse;           // basis inverse, row-major
        private readonly double[] _primal;            // values of the basic variables
        private readonly double[] _dual;
        private readonly int[] _basis;                // column index ≥ 0, or ~row for a slack
        private readonly List<int[]> _columns = new(); // rows of each cycle, an edge used twice listed twice
        private readonly List<int[]> _walks = new();  // arcs of each cycle
        private readonly HashSet<string> _known = new(StringComparer.Ordinal);
        private readonly double[] _direction;
        private readonly double[] _distance;
        private readonly int[] _via;
        private readonly PriorityQueue<int, double> _queue = new();

        /// <summary>Simplex and pricing work done, in elementary operations.</summary>
        public long Work { get; private set; }

        public AlternatingCycleLp(int vertices, (int U, int V)[] black, (int U, int V)[] grey)
        {
            _edges = black.Length;
            _rows = 2 * _edges;

            var greyAt = new List<(int Other, int Edge)>[vertices];
            for (int i = 0; i < vertices; i++)
                greyAt[i] = new List<(int, int)>(2);
            for (int g = 0; g < grey.Length; g++)
            {
                greyAt[grey[g].U].Add((grey[g].V, g));
                greyAt[grey[g].V].Add((grey[g].U, g));
            }

            var from = new List<(int Head, int Black, int Grey)>[vertices];
            for (int i = 0; i < vertices; i++)
                from[i] = new List<(int, int, int)>(4);
            for (int b = 0; b < black.Length; b++)
            {
                var (u, v) = black[b];
                foreach (var (head, g) in greyAt[v])
                    from[u].Add((head, b, g));
                foreach (var (head, g) in greyAt[u])
                    from[v].Add((head, b, g));
            }

            _arcStart = new int[vertices + 1];
            for (int i = 0; i < vertices; i++)
                _arcStart[i + 1] = _arcStart[i] + from[i].Count;
            _arcs = from.SelectMany(a => a).ToArray();

            _inverse = new double[_rows * _rows];
            _primal = new double[_rows];
            _dual = new double[_rows];
            _basis = new int[_rows];
            _direction = new double[_rows];
            _distance = new double[vertices];
            _via = new int[vertices];
            for (int r = 0; r < _rows; r++)
            {
                _inverse[r * _rows + r] = 1;
                _primal[r] = 1;
                _basis[r] = ~r;
            }
        }

        /// <summary>
        /// Upper bound on the optimum of the relaxation. Stops as soon as the bound is below
        /// <paramref name="target"/>, or the optimum is known to reach it; pass NaN to solve to optimality.
        /// </summary>
        public double Solve(double target)
        {
            double bound = double.PositiveInfinity;
            while (true)
            {
                double weight = Price(out int added);
                if (weight > Tolerance)
                {
                    double sum = 0;
                    foreach (double d in _dual)
                        sum += Math.Max(0, d);
                    bound = Math.Min(bound, sum / Math.Min(1, weight));
                }

                if (bound < target || added == 0)
                    return bound;
                if (Optimize() >= target)
                    return bound;
            }
        }

        /// <summary>
        /// Calls <paramref name="turn"/> (black edge, grey edge, value) for every two consecutive edges of every
        /// cycle of positive value in the current solution.
        /// </summary>
        public void ForEachUsedTurn(Action<int, int, double> turn)
        {
            for (int r = 0; r < _rows; r++)
            {
                int column = _basis[r];
                if (column < 0 || _primal[r] <= Tolerance)
                    continue;

                int[] walk = _walks[column];
                for (int k = 0; k < walk.Length; k++)
                {
                    var arc = _arcs[walk[k]];
                    turn(arc.Black, arc.Grey, _primal[r]);
                    turn(_arcs[walk[(k + 1) % walk.Length]].Black, arc.Grey, _primal[r]);
                }
            }
        }

        /// <summary>
        /// Shortest cycle through every vertex (as its smallest one); those lighter than 1 become columns.
        /// Returns the minimum cycle weight, capped at 1.
        /// </summary>
        private double Price(out int added)
        {
            added = 0;
            double minimum = 1;
            int vertices = _distance.Length;
            for (int root = 0; root < vertices; root++)
            {
                Array.Fill(_distance, double.PositiveInfinity, root, vertices - root);
                _queue.Clear();
                double best = 1;
                int closing = -1, closingTail = -1;
                _distance[root] = 0;
                _queue.Enqueue(root, 0);
                while (_queue.TryDequeue(out int tail, out double distance))
                {
                    if (distance > _distance[tail] || distance >= best)
                        continue;

                    for (int a = _arcStart[tail]; a < _arcStart[tail + 1]; a++)
                    {
                        var (head, black, grey) = _arcs[a];
                        if (head < root)
                            continue;

                        double next = distance + Math.Max(0, _dual[black]) + Math.Max(0, _dual[_edges + grey]);
                        if (head == root)
                        {
                            if (next < best)
                                (best, closing, closingTail) = (next, a, tail);
                        }
                        else if (next < _distance[head])
                        {
                            _distance[head] = next;
                            _via[head] = a;
                            _queue.Enqueue(head, next);
                        }
                    }
                }

                Work += _arcs.Length;
                minimum = Math.Min(minimum, best);
                if (closing < 0 || best >= 1 - Tolerance)
                    continue;

                var walk = new List<int> { closing };
                for (int v = closingTail; v != root; v = Tail(_via[v]))
                    walk.Add(_via[v]);
                walk.Reverse();

                var rows = new int[2 * walk.Count];
                for (int k = 0; k < walk.Count; k++)
                {
                    rows[2 * k] = _arcs[walk[k]].Black;
                    rows[2 * k + 1] = _edges + _arcs[walk[k]].Grey;
                }

                var sorted = (int[])rows.Clone();
                Array.Sort(sorted);
                if (_known.Add(string.Join(',', sorted)))
                {
                    _columns.Add(rows);
                    _walks.Add(walk.ToArray());
                    added++;
                }
            }

            return minimum;
        }

        private int Tail(int arc)
        {
            int v = Array.BinarySearch(_arcStart, arc);
            if (v < 0)
                return ~v - 1;
            while (_arcStart[v + 1] == arc)
                v++;
            return v;
        }

        /// <summary>Primal simplex over the columns found so far; returns the objective value.</summary>
        private double Optimize()
        {
            int degenerate = 0;
            for (int iteration = 0; iteration < 50 * (_rows + _columns.Count); iteration++)
            {
                // Entering variable: largest reduced cost, or the first one (Bland) while the pivots are degenerate.
                bool bland = degenerate > _rows;
                int entering = int.MinValue;
                double gain = Tolerance;
                for (int c = 0; c < _columns.Count; c++)
                {
                    double reduced = 1;
                    foreach (int row in _columns[c])
                        reduced -= _dual[row];
                    if (reduced > gain)
                    {
                        (entering, gain) = (c, reduced);
                        if (bland)
                            break;
                    }
                }

                if (!bland || entering == int.MinValue)
                {
                    for (int r = 0; r < _rows; r++)
                    {
                        if (-_dual[r] > gain)
                        {
                            (entering, gain) = (~r, -_dual[r]);
                            if (bland)
                                break;
                        }
                    }
                }

                if (entering == int.MinValue)
                    break;

                for (int r = 0; r < _rows; r++)
                {
                    int offset = r * _rows;
                    double value = 0;
                    if (entering >= 0)
                    {
                        foreach (int row in _columns[entering])
                            value += _inverse[offset + row];
                    }
                    else
                    {
                        value = _inverse[offset + ~entering];
                    }

                    _direction[r] = value;
                }

                int leaving = -1;
                double ratio = double.PositiveInfinity;
                for (int r = 0; r < _rows; r++)
                {
                    if (_direction[r] <= Tolerance)
                        continue;

                    double candidate = Math.Max(0, _primal[r]) / _direction[r];
                    if (candidate < ratio - Tolerance
                        || (candidate <= ratio + Tolerance && leaving >= 0 && Order(_basis[r]) < Order(_basis[leaving])))
                    {
                        (leaving, ratio) = (r, candidate);
                    }
                }

                if (leaving < 0)
                    break;

                degenerate = ratio <= Tolerance ? degenerate + 1 : 0;
                Pivot(leaving, entering, gain, ratio);
                Work += (long)_rows * _rows / 4 + _columns.Count;
            }

            double objective = 0;
            for (int r = 0; r < _rows; r++)
            {
                if (_basis[r] >= 0)
                    objective += _primal[r];
            }

            return objective;
        }

        private static long Order(int variable) => variable >= 0 ? variable : int.MaxValue + (long)~variable;

        private void Pivot(int leaving, int entering, double gain, double step)
        {
            int pivotRow = leaving * _rows;
            double pivot = _direction[leaving];
            for (int j = 0; j < _rows; j++)
                _inverse[pivotRow + j] /= pivot;

            for (int r = 0; r < _rows; r++)
            {
                double factor = _direction[r];
                if (r == leaving || factor == 0)
                    continue;

                int offset = r * _rows;
                for (int j = 0; j < _rows; j++)
                    _inverse[offset + j] -= factor * _inverse[pivotRow + j];
                _primal[r] -= step * factor;
            }

            for (int j = 0; j < _rows; j++)
                _dual[j] += gain * _inverse[pivotRow + j];
            _primal[leaving] = step;
            _basis[leaving] = entering;
        }
    }
}
