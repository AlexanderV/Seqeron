using static Seqeron.Genomics.Alignment.SequenceAssembler.VelvetGraph;

namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    /// <summary>
    /// Velvet 1.2.10 Pebble (<c>shortReadPairs.c</c>, <c>scaffold.c</c>) on the explicit node graph <see cref="VelvetGraph"/> with its per-node
    /// <see cref="VelvetGraph.ShortReadMarker"/> arrays (R9-WP1): the connection list (<c>scaffold</c>) is built once per round (<c>buildScaffold</c>: read-to-node mapping,
    /// <c>estimateMissingInsertLengths</c>, <c>projectFromNode</c> into the splay trees, <c>splayToList</c>, <c>removeUnreliableConnections</c>) and is then kept up to date
    /// <i>incrementally</i> while nodes are absorbed (<c>recenterNode</c>, <c>recenterLocalScaffold</c>, <c>absorbExtensionInScaffold</c>); the walk
    /// (<c>markInterestingNodes</c>, <c>findOppositeNode</c>, <c>pathIsClear</c>, <c>pushNeighbours</c>) changes the graph itself (descriptors, arcs, read starts, gap markers).
    /// Single-precision connection fields, integer divisions and the iteration order of the connection lists are those of the C text. Long-read passage markers (R10-WP16) are handled as in <c>scaffold.c</c> / <c>shortReadPairs.c</c>: <c>projectFromLongRead</c>, <c>concatenateLongReads</c>, <c>adjustLongReads</c>; paired long reads (<c>-longPaired</c>) are not modelled.
    /// </summary>
    internal sealed class VelvetPebble
    {
        private const int Backtrack = 100;

        /// <summary>Velvet <c>struct connection_st</c>: tree children (<c>left</c>/<c>right</c>) while the scaffold is built, list neighbours afterwards.</summary>
        internal sealed class Connection
        {
            public Node Destination = null!;
            public Connection? Right, Left, Twin;
            public float Distance, Variance;
            public long Direct, Paired;
            public bool Clean;
            public long DistanceCoordinate => CoordinateOf(Distance);
        }

        private sealed class Mini
        {
            public Connection? Front, Back;
            public LinkedListNode<Node>? NodeList;
            public int Distance;
            public float Variance;
        }

        /// <summary>The read library state the C globals hold (<c>readSet</c> categories, mates, insert lengths, shadows, dubious reads).</summary>
        internal sealed class Setup
        {
            public int[] Categories = Array.Empty<int>();     // per read (0-based): 2·library + 1 for a paired read, 0 otherwise
            public int[] Mates = Array.Empty<int>();          // readPairs: index of the mate, -1 = none
            // per library, the last slot (index CATEGORIES) is the long-read library (velveth -longPaired, velvetg -ins_length_long)
            public long[] InsertLength = { -1, -1, -1 };
            public long[] InsertDeviation = { -1, -1, -1 };
            public bool[] Shadow = { false, false, false };
            public bool[] Dubious = Array.Empty<bool>();
            public bool[] Auto = { false, false, false };     // library without a given insert length (estimated at the start of each round, forgotten at its end)
            public long MinPairCount = 5;                     // UNRELIABLE_CONNECTION_CUTOFF
            public double PairedExpFraction = 0.1;
            public bool SingleReads = true;
            public bool ForceJumps = true;
            public bool LocalCorrection = true;
            public int MaxBranchLength = VelvetDefaultMaxBranchLength;   // -max_branch_length (setLocalMaxReadLength)
            public double MaxDivergence = VelvetDefaultMaxDivergence;    // -max_divergence
            public int MaxGapCount = VelvetDefaultMaxGapCount;           // -max_gap_count
        }

        private readonly VelvetGraph _g;
        private readonly Setup _s;
        private readonly int _n;
        private readonly int _k;
        private int _round;                                    // PEBBLE_ROUND_NUM
        private Connection?[] _scaffold = Array.Empty<Connection?>();
        private Mini[] _local = Array.Empty<Mini>();
        private readonly LinkedList<Node> _marked = new();
        private readonly bool[] _estimated = new bool[PebbleMaxLibraries + 1];
        private VelvetLocalCorrection? _correction;

        public VelvetPebble(VelvetGraph graph, Setup setup)
        {
            _g = graph;
            _s = setup;
            _n = graph.NodeCount;
            _k = graph.WordLength;
        }

        private int Index(int nodeId) => nodeId + _n;
        private Node NodeOf(int id) => _g.GetNode(id)!;

        private double InsertVariance(int lib) => (double)(_s.InsertDeviation[lib] * _s.InsertDeviation[lib]);

        // ------------------------------------------------------------------------------------------------ rounds

        /// <summary><c>exploitShortReadPairs</c> once (one Pebble round).</summary>
        public void ExploitShortReadPairs()
        {
            foreach (var node in _g.LiveNodes())
                node.Status = node.Twin.Status = 0;
            BuildScaffold();
            _local = new Mini[2 * _n + 1];
            for (int i = 0; i < _local.Length; i++)
                _local[i] = new Mini();
            _correction = _s.LocalCorrection ? new VelvetLocalCorrection(_g, _s.MaxBranchLength, _s.MaxDivergence, _s.MaxGapCount) : null;
            bool modified = true;
            while (modified)
                modified = ExpandLongNodes();
            // cleanScaffoldMemory: the estimated insert lengths are forgotten (libraries 0 … CATEGORIES, the last one is the long-read library)
            for (int lib = 0; lib <= PebbleMaxLibraries; lib++)
                if (_estimated[lib])
                {
                    _s.InsertLength[lib] = -1;
                    _s.InsertDeviation[lib] = -1;
                }

            _g.SortGapMarkers();
        }

        // ------------------------------------------------------------------------------------------------ scaffold.c

        private List<(int Node, long Position, long Offset)>[] _readNodes = Array.Empty<List<(int, long, long)>>();

        private void ComputeReadToNodeMappings()
        {
            _readNodes = new List<(int, long, long)>[_g.SequenceLengths.Length + 1];
            for (int id = -_n; id <= _n; id++)
            {
                var node = _g.GetNode(id);
                if (id == 0 || node == null)
                    continue;
                var array = _g.GetNodeReads(node);
                if (array == null)
                    continue;
                foreach (var marker in array)
                    (_readNodes[marker.ReadId] ??= new()).Add((id, marker.Position, marker.Offset));
            }

            // computePartialReadToNodeMappingLong: a long read is listed once per node it has a (forward) marker on; a second marker on the same node blurs the entry
            for (int id = -_n; id <= _n; id++)
            {
                var node = _g.GetNode(id);
                if (id == 0 || node == null)
                    continue;
                var seen = new HashSet<int>();
                for (var marker = node.Marker; marker != null; marker = marker.NextInNode)
                {
                    int readIndex = marker.SequenceId;
                    if (readIndex <= 0 || _g.IsReference(readIndex))   // scaffold.c: reference sequences are left out of the read-to-node tables
                        continue;
                    if (!seen.Add(readIndex))
                    {
                        var list = _readNodes[readIndex]!;
                        list[^1] = (list[^1].Node, -1, -1);
                    }
                    else
                        (_readNodes[readIndex] ??= new()).Add((id, GetStartOffset(marker), marker.Start));
                }
            }
        }

        private List<(int Node, long Position, long Offset)> Occurrences(int readId) => _readNodes[readId] ?? new();

        private void EstimateMissingInsertLengths()
        {
            for (int lib = 0; lib <= PebbleMaxLibraries; lib++)
                _estimated[lib] = false;
            var observations = new List<long>[PebbleMaxLibraries + 1];
            for (int readIndex = 0; readIndex < _s.Categories.Length; readIndex++)
            {
                int mate = _s.Mates[readIndex];
                if (mate < readIndex)
                    continue;
                int lib = _s.Categories[readIndex] / 2;
                if (_s.InsertLength[lib] > -1)
                    continue;
                var read = Occurrences(readIndex + 1);
                var pair = Occurrences(mate + 1);
                int x = 0, y = pair.Count - 1;
                while (x < read.Count && y >= 0)
                {
                    if (read[x].Node == -pair[y].Node)
                    {
                        if (read[x].Position > 0 && pair[y].Position > 0)
                        {
                            long value = NodeOf(read[x].Node).Length + _k - 1 - (read[x].Position - read[x].Offset) - (pair[y].Position - pair[y].Offset);
                            (observations[lib] ??= new()).Add(value);
                            break;
                        }

                        x++;
                        y--;
                    }
                    else if (read[x].Node < -pair[y].Node)
                        x++;
                    else
                        y--;
                }
            }

            for (int lib = 0; lib <= PebbleMaxLibraries; lib++)
            {
                var obs = observations[lib];
                if (obs == null || obs.Count == 0)
                    continue;
                obs.Sort();
                long median = obs[obs.Count / 2];
                long variance = 0;
                int counter = 0;
                foreach (long v in obs)
                    if (v > 0 && v < 5 * median)
                    {
                        variance += (v - median) * (v - median);
                        counter++;
                    }

                if (counter > 0)
                    variance /= counter;
                else
                {
                    variance = 0;
                    foreach (long v in obs)
                        variance += (v - median) * (v - median);
                    variance /= obs.Count;
                }

                if (variance == 0)
                    variance = 1;
                _s.InsertLength[lib] = median;
                _s.InsertDeviation[lib] = (long)Math.Sqrt(variance);
                _estimated[lib] = true;
            }
        }

        // ---- the connection splay trees and lists

        private static Connection RotateWithLeft(Connection k2)
        {
            var k1 = k2.Left!;
            k2.Left = k1.Right;
            k1.Right = k2;
            return k1;
        }

        private static Connection RotateWithRight(Connection k1)
        {
            var k2 = k1.Right!;
            k1.Right = k2.Left;
            k2.Left = k1;
            return k2;
        }

        private static Connection? Splay(Connection? t, int nodeId)
        {
            if (t == null)
                return null;
            var header = new Connection();
            Connection leftMax = header, rightMin = header;
            while (nodeId != t.Destination.Id)
            {
                if (nodeId < t.Destination.Id)
                {
                    if (t.Left == null)
                        break;
                    if (nodeId < t.Left.Destination.Id)
                        t = RotateWithLeft(t);
                    if (t.Left == null)
                        break;
                    rightMin.Left = t;
                    rightMin = t;
                    t = t.Left;
                }
                else
                {
                    if (t.Right == null)
                        break;
                    if (nodeId > t.Right.Destination.Id)
                        t = RotateWithRight(t);
                    if (t.Right == null)
                        break;
                    leftMax.Right = t;
                    leftMax = t;
                    t = t.Right;
                }
            }

            leftMax.Right = t.Left;
            rightMin.Left = t.Right;
            t.Left = header.Right;
            t.Right = header.Left;
            return t;
        }

        private Connection FindOrCreateConnection(int nodeId, int node2Id)
        {
            int index = Index(nodeId);
            if (_scaffold[index] == null)
            {
                var created = new Connection();
                _scaffold[index] = created;
                return created;
            }

            var root = Splay(_scaffold[index], node2Id)!;
            int destinationId = root.Destination.Id;
            if (destinationId == node2Id)
            {
                _scaffold[index] = root;
                return root;
            }

            var fresh = new Connection();
            if (node2Id < destinationId)
            {
                fresh.Left = root.Left;
                fresh.Right = root;
                root.Left = null;
            }
            else
            {
                fresh.Right = root.Right;
                fresh.Left = root;
                root.Right = null;
            }

            _scaffold[index] = fresh;
            return fresh;
        }

        private Connection? FindConnection(int nodeId, int node2Id)
        {
            int index = Index(nodeId);
            if (_scaffold[index] == null)
                return null;
            _scaffold[index] = Splay(_scaffold[index], node2Id);
            return _scaffold[index]!.Destination.Id == node2Id ? _scaffold[index] : null;
        }

        private static float F(double x) => (float)x;

        /// <summary>
        /// <c>(Coordinate) connect-&gt;distance</c> as the x86-64 binary converts it: a NaN or out-of-range float becomes <c>INT64_MIN</c>. Two
        /// connections of variance 0 (insert length deviation 0, also insert / 10 below 10) merge to the distance 0/0 = NaN.
        /// </summary>
        private static long CoordinateOf(float distance) =>
            distance >= long.MinValue && distance < -(float)long.MinValue ? (long)distance : long.MinValue;

        /// <summary><c>readjustConnectionInTree</c> / <c>readjustConnection</c>: the products with the Coordinate distance are single-precision (C promotes the integer to float).</summary>
        private static void Readjust(Connection c, long distance, double variance, long direct, long paired)
        {
            c.Direct += direct;
            c.Paired += paired;
            double newDistance = (variance * (double)c.Distance + (double)((float)distance * c.Variance)) / (variance + (double)c.Variance);
            double newVariance = (variance * (double)c.Variance) / (variance + (double)c.Variance);
            c.Distance = F(newDistance);
            c.Variance = F(newVariance);
            if (c.Twin != null)
            {
                c.Twin.Direct = c.Direct;
                c.Twin.Paired = c.Paired;
                c.Twin.Distance = c.Distance;
                c.Twin.Variance = c.Variance;
            }
        }

        private static void Fill(Connection c, Node destination, long direct, long paired, long distance, double variance)
        {
            c.Destination = destination;
            c.Direct = direct;
            c.Paired = paired;
            c.Distance = F((double)distance);
            c.Variance = F(variance);
        }

        private void CreateConnection(int nodeId, int node2Id, long direct, long paired, long distance, double variance)
        {
            var destination = NodeOf(node2Id);
            if (destination.Unique && node2Id < nodeId)
                return;
            var connect = FindOrCreateConnection(nodeId, node2Id);
            if (connect.Destination == null)
            {
                Fill(connect, destination, direct, paired, distance, variance);
                if (destination.Unique)
                {
                    int twinOwner = node2Id, twinTarget = nodeId;
                    var twin = FindOrCreateConnection(twinOwner, twinTarget);
                    if (twin.Destination == null)
                    {
                        Fill(twin, NodeOf(nodeId), connect.Direct, connect.Paired, CoordinateOf(connect.Distance), connect.Variance);
                        twin.Twin = connect;
                        connect.Twin = twin;
                    }
                    else
                        Readjust(twin, CoordinateOf(connect.Distance), connect.Variance, connect.Direct, connect.Paired);
                }
                else
                    connect.Twin = null;
            }
            else
                Readjust(connect, distance, variance, direct, paired);
        }

        /// <summary><c>createNewConnection</c> (list stage): a connection at the head of the list of <paramref name="nodeId"/>, with its twin when the destination is unique.</summary>
        private Connection CreateNewConnection(int nodeId, int node2Id, long direct, long paired, long distance, double variance)
        {
            var destination = NodeOf(node2Id);
            int index = Index(nodeId);
            var connect = new Connection { Destination = destination, Direct = direct, Paired = paired, Distance = F((double)distance), Variance = F(variance) };
            connect.Left = null;
            connect.Right = _scaffold[index];
            if (_scaffold[index] != null)
                _scaffold[index]!.Left = connect;
            _scaffold[index] = connect;
            if (destination.Unique)
            {
                int index2 = Index(node2Id);
                var twin = new Connection
                {
                    Distance = connect.Distance, Variance = connect.Variance, Direct = connect.Direct, Paired = connect.Paired,
                    Destination = NodeOf(nodeId), Twin = connect
                };
                connect.Twin = twin;
                twin.Left = null;
                twin.Right = _scaffold[index2];
                if (_scaffold[index2] != null)
                    _scaffold[index2]!.Left = twin;
                _scaffold[index2] = twin;
            }
            else
                connect.Twin = null;
            return connect;
        }

        private void DestroyConnection(Connection? connect, int nodeId)
        {
            if (connect == null)
                return;
            var previous = connect.Left;
            var next = connect.Right;
            if (previous != null)
                previous.Right = next;
            if (next != null)
                next.Left = previous;
            if (_scaffold[Index(nodeId)] == connect)
                _scaffold[Index(nodeId)] = next;
            if (connect.Twin != null)
            {
                connect.Twin.Twin = null;
                DestroyConnection(connect.Twin, connect.Destination.Id);
            }
        }

        private void SplayToList(int index)
        {
            var root = _scaffold[index];
            if (root == null)
                return;
            var stack = new Stack<Connection>();
            Connection? list = null;
            for (var current = root; current != null; current = stack.Count > 0 ? stack.Pop() : null)
            {
                var right = current.Right;
                if (right != null)
                    stack.Push(right);
                var left = current.Left;
                if (left != null)
                    stack.Push(left);
                if (list != null)
                    list.Left = current;
                current.Right = list;
                list = current;
            }

            list!.Left = null;
            _scaffold[index] = list;
        }

        private void SetAllConnectionsClean()
        {
            for (int index = 2 * _n; index >= 0; index--)
            {
                var stack = new Stack<Connection>();
                var root = _scaffold[index];
                if (root == null)
                    continue;
                for (var current = root; current != null; current = stack.Count > 0 ? stack.Pop() : null)
                {
                    current.Clean = true;
                    if (current.Right != null)
                        stack.Push(current.Right);
                    if (current.Left != null)
                        stack.Push(current.Left);
                }
            }
        }

        private static long ConnectionDistance(Connection c) => CoordinateOf(c.Distance);

        private void ProjectFromSingleRead(Node node, (int Node, long Position, long Offset) occurrence, long position, long offset, long length)
        {
            var target = NodeOf(-occurrence.Node);
            if (target == node.Twin || target == node)
                return;
            foreach (var (from, to, distance, variance) in ProjectSingleRead(node.Id, node.Length, target.Id, target.Length, position, offset, length, occurrence.Position, occurrence.Offset))
                CreateConnection(from, to, 1, 0, distance, variance);
        }

        private void ProjectFromReadPair(Node node, (int Node, long Position, long Offset) occurrence, long position, long offset, long insertLength, double insertVariance, bool doMatePairs)
        {
            long distance = insertLength;
            long variance = (long)insertVariance;
            var target = NodeOf(occurrence.Node);
            if (target == node.Twin || target == node)
                return;
            int nodeId = node.Id, node2Id = target.Id;
            if (target.Unique && node2Id < nodeId)
                return;
            if (doMatePairs)
            {
                var reverse = FindConnection(-nodeId, -node2Id);
                if (reverse != null && reverse.Clean && reverse.Paired + reverse.Direct >= _s.MinPairCount)
                    return;
            }

            if (position < 0)
                variance += (long)node.Length * node.Length / 16;
            else
                distance += position - offset - node.Length / 2;
            if (occurrence.Position < 0)
                variance += (long)target.Length * target.Length / 16;
            else
                distance += occurrence.Position - occurrence.Offset - target.Length / 2;
            if (distance - node.Length / 2 - target.Length / 2 < -6 * Math.Sqrt(insertVariance))
                return;
            if (distance < node.Length / 2 + target.Length / 2)
                distance = node.Length / 2 + target.Length / 2;
            CreateConnection(nodeId, node2Id, 0, 1, distance, variance);
        }

        private void ProjectFromShortRead(Node node, ShortReadMarker marker, bool doMatePairs, int thisCat)
        {
            int readId = marker.ReadId;
            long position = marker.Position, offset = marker.Offset;
            long length = _g.SequenceLengths[readId - 1];
            var occurrences = Occurrences(readId);
            if (!doMatePairs && _s.SingleReads && occurrences.Count > 1)
                foreach (var occurrence in occurrences)
                    ProjectFromSingleRead(node, occurrence, position, offset, length);
            int mateIndex = _s.Mates[readId - 1] + 1;
            if (mateIndex == 0)
                return;
            int cat = _s.Categories[readId - 1] / 2;
            long insertLength = _s.InsertLength[cat];
            double insertVariance = InsertVariance(cat);
            if (_s.Shadow[cat] && cat > _round)
                return;
            if (!_s.Shadow[cat] && !doMatePairs)
            {
                foreach (var occurrence in Occurrences(mateIndex))
                    ProjectFromReadPair(node, occurrence, position, offset, insertLength, insertVariance, false);
            }
            else if (_s.Shadow[cat] && doMatePairs && cat == thisCat)
            {
                foreach (var occurrence in Occurrences(mateIndex))
                    ProjectFromReadPair(node, occurrence, position, offset, insertLength, insertVariance, true);
            }
        }

        private void ProjectFromNode(int nodeId, bool doMatePairs, int thisCat)
        {
            var node = _g.GetNode(nodeId);
            if (nodeId == 0 || node == null || !node.Unique)
                return;
            var array = _g.GetNodeReads(node);
            if (array != null)
            {
                foreach (var marker in array)
                {
                    if (_s.Dubious.Length >= marker.ReadId && _s.Dubious[marker.ReadId - 1])
                        continue;
                    ProjectFromShortRead(node, marker, doMatePairs, thisCat);
                }
            }

            if (!doMatePairs)
                for (var marker = node.Marker; marker != null; marker = marker.NextInNode)
                    if (marker.SequenceId > 0)
                        ProjectFromLongRead(node, marker);
        }

        /// <summary>
        /// <c>projectFromLongRead</c>: the single-read connections of a long read, then (<c>-longPaired</c>) the connections to the nodes of its mate, with the insert length of the long-read library
        /// (<c>getInsertLength(graph, cat)</c> with the category 2 * CATEGORIES + 1: library CATEGORIES). Reads without a mate (<c>readPairs[readIndex - 1] + 1 == 0</c>) stop after the first part.
        /// </summary>
        private void ProjectFromLongRead(Node node, Marker marker)
        {
            int readIndex = marker.SequenceId;
            long position = GetStartOffset(marker);
            long offset = marker.Start;
            long length = _g.SequenceLengths[readIndex - 1];
            var occurrences = Occurrences(readIndex);
            if (_s.SingleReads && occurrences.Count > 1 && position > 0)
                foreach (var occurrence in occurrences)
                    ProjectFromSingleRead(node, occurrence, position, offset, length);
            int mateIndex = _s.Mates[readIndex - 1] + 1;
            if (mateIndex == 0)
                return;
            int lib = _s.Categories[readIndex - 1] / 2;
            long insertLength = _s.InsertLength[lib];
            double insertVariance = InsertVariance(lib);
            foreach (var occurrence in Occurrences(mateIndex))
                ProjectFromReadPair(node, occurrence, position, offset, insertLength, insertVariance, false);
        }

        private void ComputeNodeToNodeMappings()
        {
            _scaffold = new Connection?[2 * _n + 1];
            for (int id = -_n; id <= _n; id++)
                ProjectFromNode(id, false, 0);
            if (_s.Shadow.Any(x => x))
                for (int cat = 0; cat < PebbleMaxLibraries; cat++)
                {
                    SetAllConnectionsClean();
                    if (!_s.Shadow[cat])
                        continue;
                    for (int id = -_n; id <= _n; id++)
                        ProjectFromNode(id, true, cat);
                }

            for (int index = 2 * _n; index >= 0; index--)
                SplayToList(index);
            _round++;
        }

        private static double Norm(double x) => 0.4 * Math.Exp(-x * x / 2);

        private static double NormInt(double x, double y) =>
            (Seqeron.Genomics.Infrastructure.StatisticsHelper.ErfAccurate(0.7 * y) - Seqeron.Genomics.Infrastructure.StatisticsHelper.ErfAccurate(0.7 * x)) / 2;

        private int ExpectedNumberOfConnections(int idA, Connection connect, long[][] counts, int lib)
        {
            var a = NodeOf(idA);
            var b = connect.Destination;
            // testConnection passes the LIBRARY index as `cat`, while getInsertLength / getInsertLength_var (graph.c) read insertLengths[cat / 2]:
            // library 2 is judged with library 1's insert length and variance (only its read counts are its own). Reproduced as velvetg does (F5700).
            long mu = _s.InsertLength[lib / 2];
            double sigma = Math.Sqrt(InsertVariance(lib / 2));
            if (mu <= 0)
                return 0;
            long longLength, shortLength, longCount;
            if (a.Length < b.Length)
            {
                longLength = b.Length;
                shortLength = a.Length;
                longCount = counts[lib]?[Index(b.Id)] ?? 0;
            }
            else
            {
                longLength = a.Length;
                shortLength = b.Length;
                longCount = counts[lib]?[Index(idA)] ?? 0;
            }

            long d = ConnectionDistance(connect) - (longLength + shortLength) / 2;
            double m = (d - mu) / sigma, n = (d + shortLength - mu) / sigma, o = (d + longLength - mu) / sigma, p = (d + shortLength + longLength - mu) / sigma;
            double left = ((Norm(m) - Norm(n)) - m * NormInt(m, n)) * sigma;
            double middle = shortLength * NormInt(n, o);
            double right = ((Norm(o) - Norm(p)) - p * NormInt(o, p)) * (-sigma);
            double result = (longCount * (left + middle + right)) / longLength;
            // (IDnum) result: int32; the binary's cvttsd2si gives INT32_MIN beyond it. That happens for a NaN distance (INT64_MIN, the
            // subtractions wrap) judged with another library's non-zero deviation; the negative total then keeps the connection.
            if (!(result > 0))
                return 0;
            return result < -(double)int.MinValue ? (int)result : int.MinValue;
        }

        private bool TestConnection(int idA, Connection connect, long[][] counts)
        {
            if (!connect.Destination.Unique)
                return true;
            if (connect.Paired + connect.Direct < _s.MinPairCount)
                return false;
            int total = 0;   // IDnum: int32, wraps
            for (int lib = 0; lib < PebbleMaxLibraries; lib++)
                if (!_s.Shadow[lib] || lib <= _round)
                    total += ExpectedNumberOfConnections(idA, connect, counts, lib);
            return connect.Paired >= total * _s.PairedExpFraction;
        }

        /// <summary><c>countShortReads</c>: per library and signed node, the paired reads whose marker is in the node's array (only unique nodes; only libraries with an insert length &gt; 0 — library 2 shares the allocation test of library 1, as in C).</summary>
        private long[][] CountShortReads()
        {
            var counts = new long[PebbleMaxLibraries][];
            for (int lib = 0; lib < PebbleMaxLibraries; lib++)
                counts[lib] = new long[2 * _n + 1];
            for (int id = -_n; id <= _n; id++)
            {
                var node = _g.GetNode(id);
                if (id == 0 || node == null || !node.Unique)
                    continue;
                var array = _g.GetNodeReads(node);
                if (array == null)
                    continue;
                foreach (var marker in array)
                {
                    int cat = _s.Categories[marker.ReadId - 1];
                    if (cat % 2 == 1)
                        counts[cat / 2][Index(id)]++;
                }
            }

            return counts;
        }

        private void RemoveUnreliableConnections()
        {
            var counts = CountShortReads();
            for (int index = 0; index < 2 * _n + 1; index++)
            {
                Connection? next;
                for (var connect = _scaffold[index]; connect != null; connect = next)
                {
                    next = connect.Right;
                    if (!TestConnection(index - _n, connect, counts))
                        DestroyConnection(connect, index - _n);
                }
            }
        }

        private void BuildScaffold()
        {
            ComputeReadToNodeMappings();
            EstimateMissingInsertLengths();
            ComputeNodeToNodeMappings();
            RemoveUnreliableConnections();
            _readNodes = Array.Empty<List<(int, long, long)>>();
        }

        // ------------------------------------------------------------------------------------------------ shortReadPairs.c

        private Connection? GetConnection(Node node) => _scaffold[Index(node.Id)];

        private LinkedListNode<Node> RecordNode(Node node) => _marked.AddFirst(node);

        private Node? PopNodeRecord()
        {
            var first = _marked.First;
            if (first == null)
                return null;
            var node = first.Value;
            _marked.RemoveFirst();
            _local[Index(node.Id)].NodeList = null;
            return node;
        }

        private void ResetMiniConnection(Node node, Mini lc, long distance, double variance, Connection? front, Connection? back, int status)
        {
            node.Status = status;
            lc.Distance = (int)distance;
            lc.Variance = F(variance);
            lc.Front = front;
            lc.Back = back;
            lc.NodeList = RecordNode(node);
        }

        private void SetEmptyMiniConnection(Node node)
        {
            var lc = _local[Index(node.Id)];
            lc.Distance = 0;
            lc.Variance = 1;
            lc.Front = null;
            lc.Back = null;
            lc.NodeList = RecordNode(node);
            node.Status = 1;
        }

        private static void ReadjustMiniConnection(Node node, Mini lc, long distance, long minDistance, double variance, Connection? front, Connection? back)
        {
            double newDistance = (variance * (double)lc.Distance + (double)((float)distance * lc.Variance)) / (variance + (double)lc.Variance);
            double newVariance = (variance * (double)lc.Variance) / (variance + (double)lc.Variance);
            // C (x86-64 cvttsd2si): a NaN or out-of-range value becomes INT32_MIN, not .NET's saturated value
            lc.Distance = newDistance >= int.MinValue && newDistance < -(double)int.MinValue ? (int)newDistance : int.MinValue;
            lc.Variance = F(newVariance);
            if (front != null)
                lc.Front = front;
            if (back != null)
                lc.Back = back;
            node.Status = lc.Distance > minDistance ? 1 : -1;
        }

        private void IntegrateDerivativeDistances(Connection connect, long minDistance, bool direction)
        {
            var reference = connect.Destination;
            if (!reference.Unique)
                return;
            long baseDistance = ConnectionDistance(connect);
            double baseVariance = connect.Variance;
            for (var connect2 = GetConnection(reference); connect2 != null; connect2 = connect2.Right)
            {
                if (connect2 == connect.Twin)
                    continue;
                var destination = connect2.Destination;
                if (!direction)
                    destination = destination.Twin;
                long distance = direction ? baseDistance - ConnectionDistance(connect2) : ConnectionDistance(connect2) - baseDistance;
                double variance = (double)connect2.Variance + baseVariance;
                var lc = _local[Index(destination.Id)];
                if (distance < minDistance)
                    continue;
                if (destination.Status != 0)
                    ReadjustMiniConnection(destination, lc, distance, minDistance, variance, null, null);
                else
                    ResetMiniConnection(destination, lc, distance, variance, null, null, 1);
            }
        }

        private void MarkInterestingNodes(Node node)
        {
            long minDistance = node.Length / 2 - Backtrack;
            SetEmptyMiniConnection(node);
            for (var connect = GetConnection(node); connect != null; connect = connect.Right)
            {
                var destination = connect.Destination.Twin;
                var lc = _local[Index(destination.Id)];
                if (destination.Status != 0)
                {
                    ReadjustMiniConnection(destination, lc, ConnectionDistance(connect), minDistance, connect.Variance, connect, null);
                    lc.Back = null;
                }
                else
                    ResetMiniConnection(destination, lc, ConnectionDistance(connect), connect.Variance, connect, null, 1);
                IntegrateDerivativeDistances(connect, minDistance, true);
            }

            for (var connect = GetConnection(node.Twin); connect != null; connect = connect.Right)
            {
                var destination = connect.Destination;
                var lc = _local[Index(destination.Id)];
                if (destination.Status != 0)
                    ReadjustMiniConnection(destination, lc, -ConnectionDistance(connect), minDistance, connect.Variance, null, connect);
                else
                    ResetMiniConnection(destination, lc, -ConnectionDistance(connect), connect.Variance, null, connect, -1);
                IntegrateDerivativeDistances(connect, minDistance, false);
            }
        }

        private void UnmarkNode(Node node, Mini lc)
        {
            if (lc.Front != null || lc.Back != null)
                node.Status = node.Status > 0 ? 10 : -10;
            else
            {
                node.Status = 0;
                if (lc.NodeList != null)
                    _marked.Remove(lc.NodeList);
                lc.Front = null;
                lc.Back = null;
                lc.NodeList = null;
            }
        }

        private void AbsorbExtension(Node node, Node extension)
        {
            _g.AppendNodeGaps(node, extension);
            AppendDescriptors(node, extension);
            while (node.FirstArc != null)
                DestroyArc(node.FirstArc);
            for (var arc = extension.FirstArc; arc != null; arc = arc.Next)
                _g.CreateAnalogousArc(node, arc.Destination, arc);
        }

        private void AbsorbExtensionInScaffold(Node node, Node source)
        {
            int nodeId = node.Id, sourceId = source.Id;
            int sourceIndex = Index(sourceId);
            var twinSource = source.Twin;
            int twinSourceIndex = Index(twinSource.Id);
            long distanceShift = (node.Length - source.Length) / 2;
            long minDistance = node.Length / 2 - Backtrack;
            Connection? connect;
            while ((connect = GetConnection(source)) != null)
            {
                var destination = connect.Destination.Twin;
                if (destination == node.Twin)
                {
                    var lcTwin = _local[twinSourceIndex];
                    lcTwin.Front = null;
                    UnmarkNode(twinSource, lcTwin);
                    DestroyConnection(connect, sourceId);
                    continue;
                }

                if (destination == node)
                {
                    var lcSource = _local[sourceIndex];
                    lcSource.Back = null;
                    UnmarkNode(source, lcSource);
                    DestroyConnection(connect, sourceId);
                    continue;
                }

                int destinationId = destination.Id;
                var lc = _local[Index(destinationId)];
                connect.Distance += (float)distanceShift;
                long distance = ConnectionDistance(connect);
                double variance = connect.Variance;
                long direct = connect.Direct, paired = connect.Paired;
                if (destination.Status != 0)
                {
                    ReadjustMiniConnection(destination, lc, distance, minDistance, variance, null, null);
                    var original = lc.Front;
                    if (original != null)
                        Readjust(original, distance, variance, direct, paired);
                    else
                        lc.Front = CreateNewConnection(nodeId, -destinationId, direct, paired, distance, variance);
                }
                else
                {
                    var created = CreateNewConnection(nodeId, -destinationId, direct, paired, distance, variance);
                    ResetMiniConnection(destination, lc, distance, variance, created, null, 1);
                }

                IntegrateDerivativeDistances(connect, minDistance, true);
                DestroyConnection(connect, sourceId);
            }

            while ((connect = GetConnection(twinSource)) != null)
            {
                var destination = connect.Destination;
                if (destination == node)
                {
                    var lcSource = _local[sourceIndex];
                    lcSource.Front = null;
                    UnmarkNode(source, lcSource);
                    DestroyConnection(connect, -sourceId);
                    continue;
                }

                if (destination == node.Twin)
                {
                    var lcTwin = _local[twinSourceIndex];
                    lcTwin.Back = null;
                    UnmarkNode(twinSource, lcTwin);
                    DestroyConnection(connect, -sourceId);
                    continue;
                }

                int destinationId = destination.Id;
                var lc = _local[Index(destinationId)];
                connect.Distance += (float)(-distanceShift);
                long distance = ConnectionDistance(connect);
                double variance = connect.Variance;
                long direct = connect.Direct, paired = connect.Paired;
                if (distance > minDistance && destination.Status < 0)
                {
                    ReadjustMiniConnection(destination, lc, -distance, minDistance, variance, null, null);
                    var original = lc.Back;
                    if (original != null)
                        Readjust(original, distance, variance, direct, paired);
                }
                else if (destination.Status < 0)
                {
                    var original = lc.Back;
                    if (original != null)
                    {
                        DestroyConnection(original, -nodeId);
                        lc.Back = null;
                    }

                    UnmarkNode(destination, lc);
                }
                else if (destination.Status > 0)
                {
                    var original = lc.Front;
                    if (original != null)
                    {
                        DestroyConnection(original, nodeId);
                        lc.Front = null;
                    }

                    UnmarkNode(destination, lc);
                }
                else if (distance > minDistance)
                {
                    var created = CreateNewConnection(-nodeId, destinationId, direct, paired, distance, variance);
                    ResetMiniConnection(destination, lc, -distance, variance, null, created, -1);
                    IntegrateDerivativeDistances(connect, minDistance, true);
                }

                DestroyConnection(connect, -sourceId);
            }
        }

        private void RecenterNode(Node node, long oldLength)
        {
            int nodeId = node.Id;
            long distanceShift = (node.Length - oldLength) / 2;
            long minDistance = node.Length / 2 - Backtrack;
            Connection? next;
            for (var connect = GetConnection(node); connect != null; connect = next)
            {
                next = connect.Right;
                connect.Distance += (float)(-distanceShift);
                if (ConnectionDistance(connect) < minDistance)
                {
                    var lc = _local[Index(-connect.Destination.Id)];
                    lc.Front = null;
                    UnmarkNode(connect.Destination.Twin, lc);
                    DestroyConnection(connect, nodeId);
                }
                else if (connect.Twin != null)
                    connect.Twin.Distance += (float)(-distanceShift);
            }

            for (var connect = GetConnection(node.Twin); connect != null; connect = next)
            {
                next = connect.Right;
                connect.Distance += (float)distanceShift;
                if (connect.Twin != null)
                    connect.Twin.Distance += (float)distanceShift;
            }
        }

        private void RecenterLocalScaffold(Node node, long oldLength)
        {
            long distanceShift = (node.Length - oldLength) / 2;
            long minDistance = node.Length / 2 - Backtrack;
            for (var item = _marked.First; item != null;)
            {
                var next = item.Next;
                var node2 = item.Value;
                if (node2 == node)
                {
                    node2.Status = 1;
                    item = next;
                    continue;
                }

                var lc = _local[Index(node2.Id)];
                lc.Distance -= (int)distanceShift;
                if (lc.Distance < minDistance && lc.Back == null && lc.Front == null)
                    UnmarkNode(node2, lc);
                else if (node2.Status > 0)
                    node2.Status = 1;
                else if (node2.Status < 0)
                    node2.Status = -1;
                item = next;
            }
        }

        private void AdjustShortReads(Node target, long nodeLength)
        {
            if (!_g.ReadStartsActivated)
                return;
            var array = _g.GetNodeReads(target.Twin);
            if (array == null)
                return;
            for (int index = 0; index < array.Count; index++)
                if (array[index].Position != -1)
                    array[index] = array[index] with { Position = array[index].Position + nodeLength };
        }

        private List<Node>? PathIsClear(Node node, Node? oppositeNode, long distance)
        {
            long extensionDistance = 0;
            int maxRepeat = 1;
            Node? repeatEntrance = null;
            var path = new List<Node>();
            node.Status = 2;
            var current = node;
            while (true)
            {
                Node? candidate = null;
                for (var arc = current.FirstArc; arc != null; arc = arc.Next)
                {
                    var dest = arc.Destination;
                    if (dest == node || dest == node.Twin)
                        continue;
                    if (dest.Status <= 0)
                        continue;
                    if (candidate == null || candidate.Status > dest.Status
                        || (candidate.Status == dest.Status && extensionDistance > (long)_local[Index(dest.Id)].Distance - dest.Length / 2))
                    {
                        extensionDistance = (long)_local[Index(dest.Id)].Distance - dest.Length / 2;
                        candidate = dest;
                    }
                }

                if (candidate == null)
                {
                    for (var arc = current.FirstArc; arc != null; arc = arc.Next)
                    {
                        var dest = arc.Destination;
                        if (dest.Status == 0)
                            continue;
                        if (dest == node || dest == node.Twin)
                            continue;
                        if (candidate == null || candidate.Status < dest.Status
                            || (candidate.Status == dest.Status && extensionDistance < (long)_local[Index(dest.Id)].Distance - dest.Length / 2))
                        {
                            extensionDistance = (long)_local[Index(dest.Id)].Distance - dest.Length / 2;
                            candidate = dest;
                        }
                    }
                }

                if (candidate == null)
                    return null;
                int status = Math.Abs(candidate.Status);
                if (candidate == repeatEntrance && status == maxRepeat + 1)
                    return null;
                else if (status > maxRepeat)
                {
                    maxRepeat = status;
                    repeatEntrance = candidate;
                }
                else if (status == 1)
                {
                    maxRepeat = 1;
                    repeatEntrance = null;
                }

                candidate.Status += candidate.Status > 0 ? 1 : -1;
                if (Math.Abs(candidate.Status) > 100)
                    return null;
                if (candidate.Unique && oppositeNode != null && candidate != oppositeNode && extensionDistance > distance)
                    return null;
                path.Add(candidate);
                if (candidate.Unique)
                    return path;
                current = candidate;
            }
        }

        private void ReleaseAbsorbed(Node node, Node absorbed)
        {
            foreach (var n in new[] { absorbed, absorbed.Twin })
            {
                if (n.Status != 0)
                {
                    var lc = _local[Index(n.Id)];
                    if (lc.Front != null)
                    {
                        DestroyConnection(lc.Front, node.Id);
                        lc.Front = null;
                    }

                    if (lc.Back != null)
                    {
                        DestroyConnection(lc.Back, -node.Id);
                        lc.Back = null;
                    }

                    UnmarkNode(n, lc);
                }
            }
        }

        /// <summary><c>adjustLongReads</c> (<c>shortReadPairs.c</c>): every marker of the node ends further from the node end by <paramref name="nodeLength"/>.</summary>
        private static void AdjustLongReads(Node target, long nodeLength)
        {
            for (var marker = target.Marker; marker != null; marker = marker.NextInNode)
                IncrementFinishOffset(marker, nodeLength);
        }

        private static bool GoesToNode(Marker marker, Node node)
        {
            var start = marker.Node;
            for (var current = GetNextInSequence(marker); current != null; current = GetNextInSequence(current))
            {
                if (current.Node == node)
                    return true;
                if (current.Node == start)
                    continue;
                if (current.Node!.Unique)
                    return false;
            }

            return false;
        }

        private static bool ComesFromNode(Marker marker, Node node)
        {
            var source = marker.Twin.Node;
            var target = node.Twin;
            for (var current = GetNextInSequence(marker.Twin); current != null; current = GetNextInSequence(current))
            {
                if (current.Node == target)
                    return true;
                if (current.Node == source)
                    continue;
                if (current.Node!.Unique)
                    return false;
            }

            return false;
        }

        /// <summary><c>reconnectPassageMarker</c>: the read comes back to <paramref name="node"/> through the absorbed stretch, so the markers in between are joined into the one of <paramref name="node"/> (<paramref name="ptr"/> is the caller's loop cursor).</summary>
        private static void ReconnectPassageMarker(Marker marker, Node node, ref Marker? ptr)
        {
            var next = GetNextInSequence(marker);
            var current = marker;
            while (current.Node != node)
                current = GetPreviousInSequence(current)!;

            SetPreviousInSequence(current, next);
            ConcatenatePassageMarkers(current, marker);

            // Removing node and all intermediaries
            while (marker != current)
            {
                var previous = GetPreviousInSequence(marker)!;
                if (ptr == marker || ptr == marker.Twin)
                    ptr = ptr!.NextInNode;
                SetNextInSequence(marker, null);
                SetPreviousInSequence(null, marker);
                DestroyPassageMarker(marker);
                marker = previous;
            }
        }

        /// <summary><c>concatenateLongReads</c> (<c>shortReadPairs.c</c>): the long-read markers of the absorbed <paramref name="candidate"/> are handed to <paramref name="node"/>.</summary>
        private static void ConcatenateLongReads(Node node, Node candidate)
        {
            // Passage marker management in node
            for (var marker = node.Marker; marker != null; marker = marker.NextInNode)
            {
                if (!GoesToNode(marker, candidate))
                    IncrementFinishOffset(marker, candidate.Length);
            }

            // Swapping new born passage markers from candidate to node
            Marker? tmp;
            for (var marker = candidate.Marker; marker != null; marker = tmp)
            {
                tmp = marker.NextInNode;
                if (!ComesFromNode(marker, node))
                {
                    ExtractPassageMarker(marker);
                    IncrementStartOffset(marker, node.Length);
                    TransposePassageMarker(marker, node);
                    IncrementFinishOffset(marker.Twin, node.Length);
                }
                else
                {
                    ReconnectPassageMarker(marker, node, ref tmp);
                }
            }
        }

        private bool PushNeighbours(Node node, Node? oppositeNode, long distance)
        {
            long oldLength = node.Length;
            var path = PathIsClear(node, oppositeNode, distance);
            if (path != null)
            {
                foreach (var candidate in path)
                {
                    if (candidate.Unique)
                    {
                        _g.ConcatenateReadStarts(node, candidate);
                        ConcatenateLongReads(node, candidate);
                        AbsorbExtension(node, candidate);
                        RecenterNode(node, oldLength);
                        RecenterLocalScaffold(node, oldLength);
                        AbsorbExtensionInScaffold(node, candidate);
                        AddCoverage(node, candidate);
                        ReleaseAbsorbed(node, candidate);
                        _g.DestroyNode(candidate);
                        return true;
                    }

                    AdjustShortReads(node, candidate.Length);
                    AdjustLongReads(node, candidate.Length);
                    AbsorbExtension(node, candidate);
                }
            }

            if (_s.ForceJumps && oppositeNode != null && Math.Abs(oppositeNode.Id) < Math.Abs(node.Id))
            {
                distance -= node.Length / 2;
                distance -= oppositeNode.Length / 2;
                long gap = distance > 10 ? distance : 10;
                AdjustShortReads(node, gap);
                AdjustLongReads(node, gap);
                _g.AppendGap(node, gap);
                _g.ConcatenateReadStarts(node, oppositeNode);
                ConcatenateLongReads(node, oppositeNode);
                AbsorbExtension(node, oppositeNode);
                RecenterNode(node, oldLength);
                RecenterLocalScaffold(node, oldLength);
                AbsorbExtensionInScaffold(node, oppositeNode);
                AddCoverage(node, oppositeNode, original: false);
                ReleaseAbsorbed(node, oppositeNode);
                _g.DestroyNode(oppositeNode);
            }

            return false;
        }

        private void UnmarkInterestingNodes()
        {
            Node? node;
            while ((node = PopNodeRecord()) != null)
            {
                node.Status = 0;
                var lc = _local[Index(node.Id)];
                lc.Front = null;
                lc.Back = null;
                lc.NodeList = null;
            }
        }

        private (Node? Opposite, long Distance) FindOppositeNode(Node node)
        {
            Node? opposite = null;
            long distance = 0;
            for (var item = _marked.First; item != null; item = item.Next)
            {
                var node2 = item.Value;
                var lc = _local[Index(node2.Id)];
                if (node2 == node || !node2.Unique || lc.Distance < 0)
                    continue;
                if (opposite == null || distance > lc.Distance)
                {
                    opposite = node2;
                    distance = lc.Distance;
                }
            }

            return (opposite, distance);
        }

        private bool ExpandLongNode(Node node)
        {
            bool hit = true, modified = false;
            MarkInterestingNodes(node);
            while (hit)
            {
                _correction?.CorrectGraphLocally(node, _marked.ToList());
                var (opposite, distance) = FindOppositeNode(node);
                hit = PushNeighbours(node, opposite, distance);
                modified = modified || hit;
            }

            UnmarkInterestingNodes();
            return modified;
        }

        private bool ExpandLongNodes()
        {
            bool modified = false;
            for (int id = 1; id <= _n; id++)
            {
                var node = _g.GetNode(id);
                if (node != null && node.Unique)
                {
                    modified = ExpandLongNode(node) || modified;
                    modified = ExpandLongNode(node.Twin) || modified;
                }
            }

            return modified;
        }

        /// <summary>The scaffold in text form (<c>node: destination distance variance direct paired</c> per list entry), the oracle's comparison format.</summary>
        internal List<string> SnapshotScaffold()
        {
            var lines = new List<string>();
            for (int index = 0; index < _scaffold.Length; index++)
            {
                var items = new List<string>();
                for (var c = _scaffold[index]; c != null; c = c.Right)
                    items.Add($"{c.Destination.Id}:{c.Distance:R}:{c.Variance:R}:{c.Direct}:{c.Paired}");
                if (items.Count > 0)
                    lines.Add($"{index - _n} {string.Join(" ", items)}");
            }

            return lines;
        }
    }
}
