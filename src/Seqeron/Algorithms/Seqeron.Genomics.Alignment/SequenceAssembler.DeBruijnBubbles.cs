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
        /// the aligned fast nodes. Returns true when a bubble was removed. This is the unitig-graph model (arcs derived from the
        /// k-mer set); since R4-WP8b the default is the explicit node / arc port of <see cref="VelvetCorrectedGraph"/>, this model
        /// remains for <c>explicitTourBus: false</c> and for the single-strand model (no twin nodes), and it compares the join node as well
        /// (Velvet's <c>extractSequence</c> does not).
        /// </summary>
        public bool RemoveBubbles(int maxBranchLength, double maxDivergence, int maxGaps)
            => new TourBusRun(this, maxBranchLength, maxDivergence, maxGaps).Run();

        /// <summary>
        /// Velvet's node / twin model on the unitig graph. A unitig is a Velvet node; its reverse-complement unitig is the twin node
        /// (<c>getTwinNode</c>, id -n for node n); a self-complementary unitig is already two twin nodes joined by a hairpin arc.
        /// Velvet numbers a node pair once and tries +n then -n everywhere (<c>determineEligibleStartingPoints</c>,
        /// <c>initializeTodoLists</c>), so here pair j = the j-th pair in the ordinal order of the spelled unitigs, +j = the pair's
        /// smaller spelling. The single-strand model (<c>includeReverseComplement: false</c>) has no twins: ids are 1..n and only
        /// +n is ever tried.
        /// </summary>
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
            private readonly int[] _vid;                         // Velvet's signed node id
            private readonly VelvetFibHeap.Entry?[] _dheapNodes;  // dheapNodes[]
            private readonly VelvetFibHeap _dheap = new();        // dheap (dfib.c)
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
                _dheapNodes = new VelvetFibHeap.Entry?[_n];
                _vid = new int[_n];
                int pair = 0;
                for (int i = 0; i < _n; i++)
                {
                    if (g._removed[i] || (g._twin[i] >= 0 && g._twin[i] < i))
                        continue;
                    _vid[i] = ++pair;
                    if (g._twin[i] >= 0)
                        _vid[g._twin[i]] = -pair;
                }
            }

            public bool Run()
            {
                // determineEligibleStartingPoints: +n then -n inserted into the Fibonacci heap (key = -(highest outgoing
                // arc multiplicity)); the order they leave the heap is the starting order.
                var startHeap = new VelvetFibHeap();
                for (int i = 0; i < _n; i++)
                {
                    if (_g._removed[i] || _vid[i] <= 0)
                        continue;
                    startHeap.Insert(-MaxMultiplicity(i), i);
                    if (_g._twin[i] >= 0)
                        startHeap.Insert(-MaxMultiplicity(_g._twin[i]), _g._twin[i]);
                }

                var starts = new List<int>();
                int s;
                while ((s = startHeap.ExtractMin()) >= 0)
                    starts.Add(s);

                foreach (int start in starts)
                {
                    if (_g._removed[start] || _status[start] > 0)
                        continue;
                    TourBus(start);
                    UpdateNodeStatus(_startingNode);
                }

                return _changed;
            }

            private long MaxMultiplicity(int node) =>
                _g.Arcs(node, true).Select(d => _g.ArcMultiplicity(node, d)).DefaultIfEmpty(0).Max();

            private void TourBus(int start)
            {
                _startingNode = start;
                _times[start] = 0;
                _previous[start] = start;
                int current = start;
                while (current >= 0)
                {
                    _dheapNodes[current] = null;
                    TourBusNode(current);
                    current = PopHeap();
                }
            }

            private int PopHeap()
            {
                int node;
                while ((node = _dheap.ExtractMin()) >= 0)
                {
                    if (!_g._removed[node])
                        return node;
                }

                return -1;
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
                // the tickets of a node are sorted by the signed id of the destination (initializeTodoLists)
                var byId = Comparer<int>.Create((a, b) => _vid[a].CompareTo(_vid[b]));
                var todo = new SortedSet<int>(_g.Arcs(node, true).Where(d => d != node), byId);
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
                    _times[destination] = totalTime;
                    _dheapNodes[destination] = _dheap.Insert(totalTime, destination);
                    _previous[destination] = origin;
                }
                else if (destinationTime > totalTime)
                {
                    if (_dheapNodes[destination] == null)
                        return;             // already expanded
                    _times[destination] = totalTime;
                    _dheap.ReplaceKey(_dheapNodes[destination]!, totalTime);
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

            /// <summary>A passage marker of the compared paths (Velvet <c>PassageMarkerI</c> with start / finish in path coordinates).</summary>
            private sealed class PathMarker
            {
                public int Node;
                public long Start, Finish;
                public PathMarker? Prev, Next;
                public int Origin;                                  // index in the original path (fast: + 1000), -5 for a split-off piece

                public PathMarker(int node, int origin)
                {
                    Node = node;
                    Origin = origin;
                }
            }

            private static PathMarker[] LinkPath(List<int> nodes, int originBase)
            {
                var markers = nodes.Select((n, i) => new PathMarker(n, originBase + i)).ToArray();
                for (int i = 0; i + 1 < markers.Length; i++)
                {
                    markers[i].Next = markers[i + 1];
                    markers[i + 1].Prev = markers[i];
                }

                return markers;
            }

            /// <summary>C integer division (truncation toward zero), as in Velvet's <c>Coordinate</c> arithmetic.</summary>
            private static long Div(long a, long b) => a / b;

            /// <summary>Velvet <c>mapSlowOntoFast</c>: traceback of the LCS matrix into both mappings.</summary>
            private static (int[] SlowToFast, int[] FastToSlow) MapBoth(int[,] f, string fast, string slow)
            {
                int slowIndex = slow.Length, fastIndex = fast.Length;
                var slowToFast = new int[slow.Length + 1];
                var fastToSlow = new int[fast.Length + 1];
                while (slowIndex > 0 && fastIndex > 0)
                {
                    int sim = fast[fastIndex - 1] == slow[slowIndex - 1] ? 1 : 0;
                    if (f[fastIndex, slowIndex] == f[fastIndex - 1, slowIndex - 1] + sim)
                    {
                        fastToSlow[--fastIndex] = --slowIndex;
                        slowToFast[slowIndex] = fastIndex;
                    }
                    else if (f[fastIndex, slowIndex] == f[fastIndex - 1, slowIndex])
                        fastToSlow[--fastIndex] = slowIndex - 1;
                    else
                        slowToFast[--slowIndex] = fastIndex - 1;
                }

                while (slowIndex > 0)
                    slowToFast[--slowIndex] = -1;
                while (fastIndex > 0)
                    fastToSlow[--fastIndex] = -1;
                slowToFast[slow.Length] = fast.Length;
                fastToSlow[fast.Length] = slow.Length;
                return (slowToFast, fastToSlow);
            }

            private static bool MarkerLeadsToNode(PathMarker? marker, int node)
            {
                for (; marker != null; marker = marker.Next)
                {
                    if (marker.Node == node)
                        return true;
                }

                return false;
            }

            /// <summary>
            /// Velvet <c>cleanUpRedundancy</c>: the loop over the two marker lists. Coinciding nodes stay; a slow node of the same aligned length
            /// is remapped onto its fast counterpart (<c>remapNodeOntoNeighbour</c>: coverage and arc multiplicities added, Dijkstra state
            /// moved); when the aligned lengths differ <c>remapBackOfNodeOntoNeighbour</c> splits the longer node at the halfway
            /// point of the other (the front goes to the shorter node, the virtual coverage is shared in proportion, both node
            /// lengths are updated) and the loop continues with the remainder; a slow node that is the twin of a fast node is
            /// folded (<c>foldSymmetricalNode</c>: Dijkstra state merged, both strands continue); slow nodes that bypass fast ones (or
            /// vice versa) are reduced. The fast sequence always survives, so the k-mers of the nodes that held slow sequence go.
            /// Unmodelled (the unitig graph derives its arcs from the k-mer set, so arcs cannot be re-pointed): the arc moves of a split
            /// or folded node, <c>remapEmptyPathOntoMiddlePath</c> and the ticket-list merging of <c>concatenateTodoLists</c>.
            /// </summary>
            private void CleanUpRedundancy(List<int> fastPath, List<int> slowPath, string fastSeq, string slowSeq, int[,] matrix)
            {
                var (slowToFast, fastToSlow) = MapBoth(matrix, fastSeq, slowSeq);
                var slow = LinkPath(slowPath, 0);
                var fast = LinkPath(fastPath, 1000);
                long total = 0;
                for (int i = 1; i < slow.Length; i++)
                {
                    slow[i].Start = total;
                    total += _g._length[slow[i].Node];
                    slow[i].Finish = total;
                }

                total = 0;
                for (int i = 1; i < fast.Length; i++)
                {
                    fast[i].Start = total;
                    total += _g._length[fast[i].Node];
                    fast[i].Finish = total;
                }

                long finalLength = total;
                var allNodes = slowPath.Concat(fastPath).Distinct().ToList();
                var length = allNodes.ToDictionary(n => n, n => (long)_g._length[n]);
                var coverage = new Dictionary<int, long>();
                foreach (int n in allNodes)
                    coverage[PairOf(n)] = _g._coverage[n];
                var owner = new Dictionary<int, int>();           // node holding a piece of fast sequence -> fast pair
                var remove = new List<int>();
                var remaps = new List<(int Slow, int Fast)>();
                var pairs = new List<(int Slow, int Fast)> { (0, 1000) };
                PathMarker? slowMarker = slow[1], fastMarker = fast[1];
                long slowConstraint = 0, fastConstraint = 0;

                while (slowMarker != null && fastMarker != null)
                {
                    long slowLength;
                    if (slowMarker.Next == null)
                        slowLength = finalLength;
                    else
                    {
                        slowLength = slowMarker.Finish != 0 ? slowToFast[slowMarker.Finish - 1] : slowToFast[0];
                        if (slowLength < slowConstraint)
                            slowLength = slowConstraint;
                    }

                    long fastLength = fastMarker.Finish - 1;
                    if (fastLength < fastConstraint)
                        fastLength = fastConstraint;

                    int slowNode = slowMarker.Node, fastNode = fastMarker.Node;
                    if (slowNode == fastNode)
                    {
                        if (fastLength > slowLength)
                            slowConstraint = fastLength;
                        else if (fastLength < slowLength)
                            fastConstraint = slowLength;
                        pairs.Add((slowMarker.Origin, fastMarker.Origin));
                        slowMarker = slowMarker.Next;
                        fastMarker = fastMarker.Next;
                    }
                    else if (_g._twin[fastNode] >= 0 && slowNode == _g._twin[fastNode])
                    {
                        if (fastLength > slowLength)
                            slowConstraint = fastLength;
                        else if (fastLength < slowLength)
                            fastConstraint = slowLength;
                        slowMarker = slowMarker.Next;
                        fastMarker = fastMarker.Next;
                        FoldSymmetricalNode(fastNode);
                    }
                    else if (MarkerLeadsToNode(slowMarker, fastNode))
                    {
                        while (slowMarker!.Node != fastNode)
                        {
                            remove.Add(slowMarker.Node);
                            slowMarker = slowMarker.Next;
                        }
                    }
                    else if (MarkerLeadsToNode(fastMarker, slowNode))
                    {
                        while (fastMarker!.Node != slowNode)
                            fastMarker = fastMarker.Next;
                    }
                    else if (slowLength == fastLength)
                    {
                        remaps.Add((slowNode, fastNode));
                        pairs.Add((slowMarker.Origin, fastMarker.Origin));
                        coverage[PairOf(fastNode)] += coverage[PairOf(slowNode)];
                        coverage[PairOf(slowNode)] = 0;
                        slowMarker = slowMarker.Next;
                        fastMarker = fastMarker.Next;
                    }
                    else if (slowLength < fastLength)
                    {
                        RemapBackOfNode(fastNode, fastMarker, slowNode, slowMarker, false, fastToSlow, slowToFast, length, coverage, owner);
                        remove.Add(slowNode);
                        slowMarker = slowMarker.Next;
                    }
                    else
                    {
                        RemapBackOfNode(slowNode, slowMarker, fastNode, fastMarker, true, slowToFast, fastToSlow, length, coverage, owner);
                        fastMarker = fastMarker.Next;
                    }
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

                // Coverage: every fast pair ends up with the virtual coverage of the nodes that hold its sequence.
                var coverageAdds = new List<(int Node, long Add)>();
                var seenPairs = new HashSet<int>();
                foreach (int node in fastPath.Skip(1))
                {
                    int pair = PairOf(node);
                    if (!seenPairs.Add(pair))
                        continue;
                    long got = coverage[pair] + owner.Where(o => o.Value == pair).Sum(o => coverage[PairOf(o.Key)]);
                    long add = got - _g._coverage[node];
                    if (add != 0)
                        coverageAdds.Add((node, add));
                }

                // Arc multiplicities of the aligned equal-length pairs (remapNodeArcsOntoNeighbour).
                var arcAdds = new List<(int FromF, int ToF, long Mult)>();
                for (int p = 0; p + 1 < pairs.Count; p++)
                {
                    var a = pairs[p];
                    var b = pairs[p + 1];
                    if (b.Slow != a.Slow + 1 || b.Fast != a.Fast + 1)
                        continue;
                    int sa = slowPath[a.Slow], sb = slowPath[b.Slow];
                    int fa = fastPath[a.Fast - 1000], fb = fastPath[b.Fast - 1000];
                    if (sa == fa && sb == fb)
                        continue;
                    arcAdds.Add((fa, fb, _g.ArcMultiplicity(sa, sb)));
                }

                foreach (var (target, add) in coverageAdds)
                    _g.AddCoverage(target, add);
                foreach (var (from, to, mult) in arcAdds)
                    _g.AddArcMultiplicity(from, to, mult);

                // Node removal with the Dijkstra state repaired.
                int fallback = fastPath[Math.Max(0, fastPath.Count - 2)];
                var remapOf = remaps.ToDictionary(r => r.Slow, r => r.Fast);
                foreach (int r in toRemove)
                {
                    if (remapOf.TryGetValue(r, out int target))
                        RemapNodeOntoNeighbour(r, target);
                    else
                    {
                        RemoveTimes(r, fallback);
                        if (_g._twin[r] >= 0)
                            RemoveTimes(_g._twin[r], _g._twin[fallback] >= 0 ? _g._twin[fallback] : fallback);
                    }
                }

                foreach (int r in toRemove)
                    _g.Remove(r);
                _changed = true;
            }

            private int PairOf(int node) => _g._twin[node] >= 0 ? Math.Min(node, _g._twin[node]) : node;

            /// <summary>
            /// Velvet <c>remapBackOfNodeMarkersOntoNeighbour</c> for the path marker of <paramref name="source"/> (the longer, aligned
            /// part-wise shorter node): the halfway point in the source node, the marker split at the breakpoint (the front becomes a
            /// marker on <paramref name="target"/>), the virtual coverage in proportion, and <c>splitNodeDescriptor</c>'s lengths
            /// (source keeps the back, the target of a fast-to-slow split takes the front).
            /// </summary>
            private void RemapBackOfNode(
                int source, PathMarker sourceMarker, int target, PathMarker targetMarker, bool slowToFast,
                int[] sourceToTarget, int[] targetToSource,
                Dictionary<int, long> length, Dictionary<int, long> coverage, Dictionary<int, int> owner)
            {
                if (sourceMarker.Prev != null && sourceMarker.Prev.Node == target)
                    return;                                     // "to avoid making loops"
                long alignedSource = sourceMarker.Finish - sourceMarker.Start;
                long realSource = length[source];
                long halfway = 0;
                if (alignedSource > 0 && targetMarker.Finish > 0)
                    halfway = Div((targetToSource[targetMarker.Finish - 1] - sourceMarker.Start + 1) * realSource, alignedSource);
                halfway = Math.Clamp(halfway, 0, realSource);
                long offset = realSource - halfway;

                long breakpoint = sourceMarker.Start;
                if (realSource > 0)
                {
                    breakpoint = Div(halfway * alignedSource, realSource);
                    if (breakpoint > alignedSource)
                        breakpoint = alignedSource;
                    breakpoint += sourceMarker.Start;
                }

                var piece = new PathMarker(target, -5) { Start = sourceMarker.Start, Finish = breakpoint };
                sourceMarker.Start = breakpoint;
                piece.Prev = sourceMarker.Prev;
                piece.Next = sourceMarker;
                if (sourceMarker.Prev != null)
                    sourceMarker.Prev.Next = piece;
                sourceMarker.Prev = piece;

                if (alignedSource != 0)
                {
                    long share = Div(coverage[PairOf(source)] * halfway, alignedSource);
                    coverage[PairOf(target)] += share;
                    coverage[PairOf(source)] -= share;
                }

                length[source] = offset;
                if (!slowToFast)
                {
                    length[target] = halfway;
                    owner[target] = PairOf(source);              // the slow node now holds the front of the fast node's sequence
                }
            }

            /// <summary>
            /// Velvet <c>foldSymmetricalNode</c> (Dijkstra state block): the node and its twin become one self-twin node; the node with the
            /// fewer arcs gives its state to the other. Marker, read-start and arc moves have no effect on the k-mer set.
            /// </summary>
            private void FoldSymmetricalNode(int node)
            {
                int twin = _g._twin[node];
                if (_g.Arcs(node, true).Count() < _g.Arcs(twin, true).Count())
                    (node, twin) = (twin, node);
                int action = FoldAction(node, twin);
                switch (action)
                {
                    case 1:
                        _times[node] = _times[twin];
                        break;
                    case 2:
                        _times[twin] = _times[node];
                        _previous[twin] = _previous[node];
                        break;
                    case 3:
                        _times[twin] = _times[node];
                        _previous[twin] = twin;
                        break;
                    case 4:
                        _previous[twin] = _previous[node];
                        break;
                    case 5:
                        _times[node] = _times[twin];
                        break;
                }

                _previous[node] = twin;
                foreach (int d in _g.Arcs(twin, true))
                {
                    if (d != node && d != twin && _previous[d] == twin)
                        _previous[d] = node;
                }

                if (twin == _active)
                    _active = node;
                if (_startingNode == node)
                    _startingNode = twin;
            }

            /// <summary>The branch <c>foldSymmetricalNode</c> takes for the Dijkstra state of the node pair (the order of the tests is Velvet's).</summary>
            private int FoldAction(int node, int twin)
            {
                if (_times[node] == -1 && _times[twin] == -1)
                    return 0;
                if (_times[node] == -1)
                    return 1;
                if (_times[twin] == -1)
                    return 2;
                if (_previous[node] == node)
                    return 3;
                if (_times[node] < _times[twin])
                    return 2;
                if (_times[node] == _times[twin] && IsPreviousToNode(node, twin))
                    return 4;
                return 5;
            }

            /// <summary>Velvet <c>remapNodeTimesOntoTargetNode</c> + <c>remapNodeInwardReferencesOntoNode</c>.</summary>
            private void RemapTimesOntoTarget(int source, int destination)
            {
                double nodeTime = _times[source];
                int prior = _previous[source];
                double destinationTime = _times[destination];
                if (nodeTime == -1)
                    return;
                if (prior == source)
                {
                    _times[destination] = nodeTime;
                    _previous[destination] = destination;
                }
                else if (destinationTime == -1 || destinationTime > nodeTime
                    || (destinationTime == nodeTime && !IsPreviousToNode(destination, prior)))
                {
                    _times[destination] = nodeTime;
                    _previous[destination] = prior != _g._twin[source] ? prior : _g._twin[destination];
                }

                foreach (int d in _g.Arcs(source, true))
                {
                    if (d != destination && d != source && _previous[d] == source)
                        _previous[d] = destination;
                }

                _previous[source] = -1;
            }

            /// <summary>Velvet <c>remapNodeFibHeapReferencesOntoNode</c>.</summary>
            private void RemapHeapReferences(int source, int target)
            {
                var sourceEntry = _dheapNodes[source];
                if (sourceEntry == null)
                    return;
                var targetEntry = _dheapNodes[target];
                if (targetEntry == null)
                {
                    _dheapNodes[target] = sourceEntry;
                    sourceEntry.Data = target;
                }
                else if (targetEntry.Key > sourceEntry.Key)
                {
                    _dheapNodes[target] = sourceEntry;
                    sourceEntry.Data = target;
                    _dheap.Delete(targetEntry);
                }
                else
                    _dheap.Delete(sourceEntry);

                _dheapNodes[source] = null;
            }

            /// <summary>Velvet <c>remapNodeOntoNeighbour</c>, graph-state part: times of the node and its twin, active node, heap references of the twin then the node, starting node.</summary>
            private void RemapNodeOntoNeighbour(int source, int target)
            {
                int twinSource = _g._twin[source], twinTarget = _g._twin[target];
                RemapTimesOntoTarget(source, target);
                if (twinSource >= 0)
                    RemapTimesOntoTarget(twinSource, twinTarget);
                if (_active == source)
                    _active = target;
                if (twinSource >= 0 && _active == twinSource)
                    _active = twinTarget;
                if (twinSource >= 0)
                    RemapHeapReferences(twinSource, twinTarget);
                RemapHeapReferences(source, target);
                if (_startingNode == source)
                    _startingNode = target;
                if (twinSource >= 0 && _startingNode == twinSource)
                    _startingNode = twinTarget;
            }

            /// <summary>A node that disappears without a target (reduced slow node): leave the heap, hand the active / starting role to the fallback.</summary>
            private void RemoveTimes(int source, int fallback)
            {
                var entry = _dheapNodes[source];
                if (entry != null)
                {
                    _dheap.Delete(entry);
                    _dheapNodes[source] = null;
                }

                if (_active == source)
                    _active = fallback;
                if (_startingNode == source)
                    _startingNode = fallback;
                for (int d = 0; d < _n; d++)
                {
                    if (d != source && _previous[d] == source)
                        _previous[d] = -1;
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
