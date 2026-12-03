namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    private sealed partial class UnitigGraph
    {
        /// <summary>
        /// Velvet Tour Bus bubble removal (<c>correctedGraph.c</c> <c>correctGraph</c>; Zerbino &amp; Birney 2008):
        /// a Dijkstra-like walk over the unitig graph (arc time = length of the origin / arc multiplicity,
        /// so the path of higher multiplicity is the "fast" one); where two paths reach the same node
        /// (<c>comparePaths</c>) and their spelled sequences agree (<c>compareSequences</c>) the slow path is
        /// merged into the fast one: its nodes disappear, their coverage and arc multiplicities are added to
        /// the aligned fast nodes. Returns true when a bubble was removed.
        /// </summary>
        public bool RemoveBubbles(int maxBranchLength, double maxDivergence, int maxGaps)
            => new TourBusRun(this, maxBranchLength, maxDivergence, maxGaps).Run();

        private sealed class TourBusRun
        {
            private readonly UnitigGraph _g;
            private readonly int _maxReadLength;
            private readonly int _maxNodeLength;
            private readonly double _maxDivergence;
            private readonly int _maxGaps;
            private readonly int _n;
            private readonly double[] _times;
            private readonly int[] _previous;
            private readonly int[] _status;
            private readonly bool[] _inHeap;
            private readonly SortedSet<(double Time, int Node)> _heap = new();
            private int _active;
            private int _startingNode;
            private bool _changed;

            public TourBusRun(UnitigGraph g, int maxReadLength, double maxDivergence, int maxGaps)
            {
                _g = g;
                _maxReadLength = maxReadLength;
                _maxNodeLength = 2 * maxReadLength;
                _maxDivergence = maxDivergence;
                _maxGaps = maxGaps;
                _n = g._removed.Length;
                _times = new double[_n];
                Array.Fill(_times, -1.0);
                _previous = new int[_n];
                Array.Fill(_previous, -1);
                _status = new int[_n];
                _inHeap = new bool[_n];
            }

            public bool Run()
            {
                // determineEligibleStartingPoints: highest outgoing arc multiplicity first (ties: node number).
                var starts = Enumerable.Range(0, _n)
                    .Where(i => !_g._removed[i])
                    .Select(i => (Node: i, Max: _g.Arcs(i, true).Select(d => _g.ArcMultiplicity(i, d)).DefaultIfEmpty(0).Max()))
                    .OrderByDescending(x => x.Max).ThenBy(x => x.Node)
                    .Select(x => x.Node)
                    .ToList();

                foreach (int start in starts)
                {
                    if (_g._removed[start] || _status[start] > 0)
                        continue;
                    TourBus(start);
                    UpdateNodeStatus(_startingNode);
                }

                return _changed;
            }

            private void TourBus(int start)
            {
                _startingNode = start;
                _times[start] = 0;
                _previous[start] = start;
                int current = start;
                while (current >= 0)
                {
                    _inHeap[current] = false;
                    TourBusNode(current);
                    current = PopHeap();
                }
            }

            private int PopHeap()
            {
                while (_heap.Count > 0)
                {
                    var min = _heap.Min;
                    _heap.Remove(min);
                    if (!_g._removed[min.Node])
                        return min.Node;
                }

                return -1;
            }

            private void HeapSet(int node, double time)
            {
                if (_inHeap[node])
                    _heap.Remove((_times[node], node));
                _times[node] = time;
                _heap.Add((time, node));
                _inHeap[node] = true;
            }

            private void HeapRemove(int node)
            {
                if (!_inHeap[node])
                    return;
                _heap.Remove((_times[node], node));
                _inHeap[node] = false;
            }

            /// <summary>Velvet <c>updateNodeStatus</c>: nodes reached in this tour become done (status 1).</summary>
            private void UpdateNodeStatus(int start)
            {
                _status[start] = 1;
                var queue = new Queue<int>();
                queue.Enqueue(start);
                while (queue.Count > 0)
                {
                    int cur = queue.Dequeue();
                    foreach (int d in _g.Arcs(cur, true))
                    {
                        if (_status[d] > 1)
                        {
                            _status[d] = 1;
                            queue.Enqueue(d);
                        }
                    }
                }
            }

            private void TourBusNode(int node)
            {
                _status[node] = 2;
                _active = node;
                double nodeTime = _times[node];
                var todo = new SortedSet<int>(_g.Arcs(node, true).Where(d => d != node));
                var done = new HashSet<int>();
                while (todo.Count > 0)
                {
                    int d = todo.Min;
                    todo.Remove(d);
                    if (_previous[d] == _active)
                        continue;           // nextTodoTicket: already reached through the active node
                    done.Add(d);
                    if (_g._removed[d] || !_g.Arcs(_active, true).Contains(d))
                        continue;

                    int before = _active;
                    TourBusArc(_active, d, nodeTime);
                    if (_active != before)
                    {
                        // concatenateTodoLists: the new active node's tickets join the remaining ones.
                        foreach (int t in _g.Arcs(_active, true))
                        {
                            if (t != _active && !done.Contains(t))
                                todo.Add(t);
                        }
                    }
                }
            }

            private void TourBusArc(int origin, int destination, double originTime)
            {
                int oldPrevious = _previous[destination];
                if (oldPrevious == origin || _status[destination] == 1)
                    return;

                double arcTime = (double)_g._length[origin] / _g.ArcMultiplicity(origin, destination);
                double totalTime = originTime + arcTime;
                double destinationTime = _times[destination];

                if (destinationTime == -1)
                {
                    HeapSet(destination, totalTime);
                    _previous[destination] = origin;
                }
                else if (destinationTime > totalTime)
                {
                    if (!_inHeap[destination])
                        return;             // already expanded
                    HeapSet(destination, totalTime);
                    _previous[destination] = origin;
                    ComparePaths(destination, oldPrevious);
                }
                else
                {
                    if (destinationTime == _times[origin] && IsPreviousToNode(destination, origin))
                        return;
                    ComparePaths(destination, origin);
                }
            }

            /// <summary>Velvet <c>isPreviousToNode</c>.</summary>
            private bool IsPreviousToNode(int previous, int target)
            {
                if (target < 0)
                    return false;
                int current = target, prior = -1;
                double targetTime = _times[target];
                while (true)
                {
                    if (current == previous)
                        return true;
                    if (current == prior || current < 0)
                        return false;
                    if (_times[current] != targetTime)
                        return false;
                    prior = current;
                    current = _previous[current];
                }
            }

            /// <summary>Velvet <c>comparePaths</c>.</summary>
            private void ComparePaths(int destination, int origin)
            {
                int slowLength = 0, fastLength = 0;
                int fast = destination, slow = origin;
                int guard = 0;

                while (fast != slow)
                {
                    if (fast < 0 || slow < 0 || ++guard > 4 * _n + 8)
                        return;
                    if (_times[fast] > _times[slow])
                    {
                        fastLength++;
                        fast = _previous[fast];
                    }
                    else if (_times[fast] < _times[slow])
                    {
                        slowLength++;
                        slow = _previous[slow];
                    }
                    else if (IsPreviousToNode(slow, fast))
                    {
                        while (fast != slow)
                        {
                            if (fast < 0 || ++guard > 4 * _n + 8)
                                return;
                            fastLength++;
                            fast = _previous[fast];
                        }
                    }
                    else if (IsPreviousToNode(fast, slow))
                    {
                        while (slow != fast)
                        {
                            if (slow < 0 || ++guard > 4 * _n + 8)
                                return;
                            slowLength++;
                            slow = _previous[slow];
                        }
                    }
                    else
                    {
                        fastLength++;
                        fast = _previous[fast];
                        slowLength++;
                        slow = _previous[slow];
                    }

                    if (slowLength > _maxNodeLength || fastLength > _maxNodeLength)
                        return;
                }

                if (fastLength == 0)
                    return;

                // Backtracking to record the actual paths (marker lists start at the meeting node).
                var fastPath = new List<int> { destination };
                for (int i = 0; i < fastLength; i++)
                    fastPath.Insert(0, _previous[fastPath[0]]);
                var slowPath = new List<int> { origin };
                for (int i = 0; i < slowLength; i++)
                    slowPath.Insert(0, _previous[slowPath[0]]);
                slowPath.Add(destination);
                // slowPath = [meeting, ..., origin, destination]
                if (fastPath.Contains(-1) || slowPath.Contains(-1) || fastPath[0] != slowPath[0])
                    return;
                if (fastPath.Distinct().Count() != fastPath.Count || slowPath.Distinct().Count() != slowPath.Count)
                    return;

                string? fastSequence = ExtractSequence(fastPath);
                string? slowSequence = ExtractSequence(slowPath);
                if (fastSequence == null || slowSequence == null)
                    return;

                int[,]? matrix = CompareSequences(fastSequence, slowSequence);
                if (matrix == null)
                    return;

                CleanUpRedundancy(fastPath, slowPath, fastSequence, slowSequence, matrix);
            }

            /// <summary>Velvet <c>extractSequence</c>: the first <i>length</i> characters of every node after the path start.</summary>
            private string? ExtractSequence(List<int> path)
            {
                long total = 0;
                for (int i = 1; i < path.Count; i++)
                    total += _g._length[path[i]];
                if (total > _maxReadLength)
                    return null;

                var sb = new System.Text.StringBuilder();
                for (int i = 1; i < path.Count; i++)
                    sb.Append(_g._spelled[path[i]], 0, _g._length[path[i]]);
                return sb.ToString();
            }

            /// <summary>
            /// Velvet <c>compareSequences</c>: score = longest common subsequence (match 1, mismatch and indel 0);
            /// identical enough when LCS &gt;= maxLength - MAXGAPS and 1 - LCS / maxLength &lt;= MAXDIVERGENCE.
            /// Returns the score matrix, or null when the paths differ.
            /// </summary>
            private int[,]? CompareSequences(string sequence1, string sequence2)
            {
                int length1 = sequence1.Length, length2 = sequence2.Length;
                if (length1 == 0 || length2 == 0)
                    return null;
                int maxLength = Math.Max(length1, length2);
                int wordLength = _g._k;
                if (length1 < wordLength || length2 < wordLength)
                {
                    if (maxLength - length1 > _maxGaps || maxLength - length2 > _maxGaps)
                        return null;
                    if (wordLength - length1 > _maxGaps || wordLength - length2 > _maxGaps)
                        return null;
                }

                var f = new int[length1 + 1, length2 + 1];
                for (int i = 1; i <= length1; i++)
                {
                    for (int j = 1; j <= length2; j++)
                    {
                        int c1 = f[i - 1, j - 1] + (sequence1[i - 1] == sequence2[j - 1] ? 1 : 0);
                        f[i, j] = Math.Max(c1, Math.Max(f[i - 1, j], f[i, j - 1]));
                    }
                }

                int maxScore = f[length1, length2];
                if (maxScore < maxLength - _maxGaps)
                    return null;
                if (1 - (double)maxScore / maxLength > _maxDivergence)
                    return null;
                return f;
            }

            /// <summary>Velvet <c>mapSlowOntoFast</c> (slow index -> fast index, by traceback of the LCS matrix).</summary>
            private static int[] MapSlowOntoFast(int[,] f, string fast, string slow)
            {
                int slowIndex = slow.Length, fastIndex = fast.Length;
                var slowToFast = new int[slow.Length + 1];
                while (slowIndex > 0 && fastIndex > 0)
                {
                    int sim = fast[fastIndex - 1] == slow[slowIndex - 1] ? 1 : 0;
                    if (f[fastIndex, slowIndex] == f[fastIndex - 1, slowIndex - 1] + sim)
                    {
                        --fastIndex;
                        slowToFast[--slowIndex] = fastIndex;
                    }
                    else if (f[fastIndex, slowIndex] == f[fastIndex - 1, slowIndex])
                        --fastIndex;
                    else
                        slowToFast[--slowIndex] = fastIndex - 1;
                }

                while (slowIndex > 0)
                    slowToFast[--slowIndex] = -1;
                slowToFast[slow.Length] = fast.Length;
                return slowToFast;
            }

            /// <summary>
            /// Velvet <c>cleanUpRedundancy</c>: walk both marker lists in step; nodes that coincide stay, a slow
            /// node of the same aligned length is remapped onto its fast counterpart (coverage and arc
            /// multiplicities added), slow nodes that bypass fast ones (or vice versa) are reduced. The fast
            /// sequence always survives. Node-splitting remaps (<c>remapBackOfNodeOntoNeighbour</c>, unequal
            /// aligned lengths) are approximated by dropping the slow node (its unaligned slow tail, which
            /// Velvet keeps as a new node, is not kept).
            /// </summary>
            private void CleanUpRedundancy(List<int> fastPath, List<int> slowPath, string fastSeq, string slowSeq, int[,] matrix)
            {
                int[] slowToFast = MapSlowOntoFast(matrix, fastSeq, slowSeq);
                int m = slowPath.Count - 1, n = fastPath.Count - 1;

                var slowFinish = new int[m + 1];
                int total = 0;
                for (int i = 1; i <= m; i++)
                {
                    total += _g._length[slowPath[i]];
                    slowFinish[i] = total;
                }

                var fastFinish = new int[n + 1];
                total = 0;
                for (int j = 1; j <= n; j++)
                {
                    total += _g._length[fastPath[j]];
                    fastFinish[j] = total;
                }

                int finalLength = total;
                var remove = new List<int>();
                var pairs = new List<(int Slow, int Fast)> { (0, 0) };
                var remaps = new List<(int Slow, int Fast)>();
                int si = 1, fi = 1, slowConstraint = 0, fastConstraint = 0;

                while (si <= m && fi <= n)
                {
                    int slowLength;
                    if (si == m)
                        slowLength = finalLength;
                    else
                    {
                        slowLength = slowFinish[si] != 0 ? slowToFast[slowFinish[si] - 1] : slowToFast[0];
                        if (slowLength < slowConstraint)
                            slowLength = slowConstraint;
                    }

                    int fastLength = fastFinish[fi] - 1;
                    if (fastLength < fastConstraint)
                        fastLength = fastConstraint;

                    int slowNode = slowPath[si], fastNode = fastPath[fi];
                    if (slowNode == fastNode)
                    {
                        if (fastLength > slowLength)
                            slowConstraint = fastLength;
                        else if (fastLength < slowLength)
                            fastConstraint = slowLength;
                        pairs.Add((si, fi));
                        si++;
                        fi++;
                    }
                    else if (slowNode == _g._twin[fastNode])
                    {
                        return;             // symmetrical (palindromic) bubble: Velvet folds the node; left untouched here
                    }
                    else if (slowPath.IndexOf(fastNode, si) is int ahead && ahead >= 0)
                    {
                        for (int x = si; x < ahead; x++)
                            remove.Add(slowPath[x]);
                        si = ahead;
                    }
                    else if (fastPath.IndexOf(slowNode, fi) is int skip && skip >= 0)
                    {
                        fi = skip;
                    }
                    else if (slowLength == fastLength)
                    {
                        remaps.Add((slowNode, fastNode));
                        pairs.Add((si, fi));
                        si++;
                        fi++;
                    }
                    else if (slowLength < fastLength)
                    {
                        remove.Add(slowNode);
                        si++;
                    }
                    else
                    {
                        remove.Add(slowNode);
                        fi++;
                    }
                }

                for (; si <= m; si++)
                {
                    if (!fastPath.Contains(slowPath[si]))
                        remove.Add(slowPath[si]);
                }

                var toRemove = remove.Concat(remaps.Select(r => r.Slow)).Distinct().ToList();
                if (toRemove.Count == 0)
                    return;
                // never remove a node of the fast path, nor take a fast node's twin away with it
                foreach (int r in toRemove)
                {
                    if (fastPath.Contains(r) || (_g._twin[r] >= 0 && fastPath.Contains(_g._twin[r])))
                        return;
                }

                // Multiplicity and coverage to the fast path (remapNodeArcsOntoNeighbour, virtual coverage).
                var coverageAdds = remaps.Select(r => (Target: r.Fast, Add: _g._coverage[r.Slow])).ToList();
                var arcAdds = new List<(int FromF, int ToF, long Mult)>();
                for (int p = 0; p + 1 < pairs.Count; p++)
                {
                    var a = pairs[p];
                    var b = pairs[p + 1];
                    if (b.Slow != a.Slow + 1 || b.Fast != a.Fast + 1)
                        continue;
                    int sa = slowPath[a.Slow], sb = slowPath[b.Slow];
                    int fa = fastPath[a.Fast], fb = fastPath[b.Fast];
                    if (sa == fa && sb == fb)
                        continue;
                    arcAdds.Add((fa, fb, _g.ArcMultiplicity(sa, sb)));
                }

                foreach (var (target, add) in coverageAdds)
                    _g.AddCoverage(target, add);
                foreach (var (from, to, mult) in arcAdds)
                    _g.AddArcMultiplicity(from, to, mult);

                // Node removal with the Dijkstra state repaired (remapNodeTimes..., heap references).
                foreach (int r in toRemove)
                {
                    int target = remaps.Any(x => x.Slow == r) ? remaps.First(x => x.Slow == r).Fast : -1;
                    int twinR = _g._twin[r];
                    int twinTarget = target >= 0 && _g._twin[target] >= 0 ? _g._twin[target] : -1;
                    int fallback = fastPath[Math.Max(0, n - 1)];
                    RemapTimes(r, target, fallback);
                    if (twinR >= 0)
                        RemapTimes(twinR, twinTarget, _g._twin[fallback] >= 0 ? _g._twin[fallback] : fallback);
                }

                foreach (int r in toRemove)
                    _g.Remove(r);
                _changed = true;
            }

            /// <summary>Velvet <c>remapNodeTimesOntoNeighbour</c> / <c>transferNodeData</c>: carry the Dijkstra state of a removed node.</summary>
            private void RemapTimes(int source, int target, int fallbackActive)
            {
                bool sourceInHeap = _inHeap[source];
                HeapRemove(source);
                if (_active == source)
                    _active = target >= 0 ? target : fallbackActive;
                if (_startingNode == source)
                    _startingNode = target >= 0 ? target : fallbackActive;

                if (target >= 0 && _times[source] != -1)
                {
                    double nodeTime = _times[source];
                    int prev = _previous[source];
                    bool take = false;
                    int newPrevious = prev;
                    if (prev == source)
                    {
                        take = true;
                        newPrevious = target;
                    }
                    else if (_times[target] == -1 || _times[target] > nodeTime
                        || (_times[target] == nodeTime && !IsPreviousToNode(target, prev)))
                    {
                        take = true;
                        newPrevious = prev != _g._twin[source] || _g._twin[target] < 0 ? prev : _g._twin[target];
                    }

                    if (take)
                    {
                        bool targetInHeap = _inHeap[target];
                        HeapRemove(target);
                        _times[target] = nodeTime;
                        _previous[target] = newPrevious;
                        if (targetInHeap || (sourceInHeap && _status[target] != 2))
                        {
                            _heap.Add((nodeTime, target));
                            _inHeap[target] = true;
                        }
                    }
                }

                for (int d = 0; d < _n; d++)
                {
                    if (d != source && _previous[d] == source)
                        _previous[d] = target;
                }

                _previous[source] = -1;
            }
        }

        private void AddCoverage(int node, long add)
        {
            if (add == 0)
                return;
            _coverage[node] += add;
            if (_twin[node] >= 0 && _twin[node] != node)
                _coverage[_twin[node]] += add;
            string key = _spelled[node][.._k];
            _kmerCounts[key] = _kmerCounts.GetValueOrDefault(key) + (int)add;
        }

        private void AddArcMultiplicity(int from, int to, long mult)
        {
            if (mult == 0)
                return;
            string w = string.Concat(_spelled[from].AsSpan(_spelled[from].Length - _k), _spelled[to].AsSpan(_k - 1, 1));
            _arcCounts[w] = _arcCounts.GetValueOrDefault(w) + (int)mult;
        }
    }
}
