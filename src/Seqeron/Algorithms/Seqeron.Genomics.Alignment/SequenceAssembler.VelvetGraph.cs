namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    /// <summary>
    /// Velvet's explicit node / arc graph (<c>graph.c</c>, <c>passageMarker.c</c>, <c>concatenatedGraph.c</c>), 1.2.10, as far as the
    /// Tour Bus of <c>correctedGraph.c</c> uses it: bidirected nodes with a twin, a descriptor (one nucleotide per k-mer: the last
    /// nucleotide of the k-mer; the twin holds the complement of the first ones, so both are plain strings here), a virtual
    /// coverage, and a doubly linked list of arcs with multiplicity whose twin arc lives at the twin of the destination (a hairpin
    /// arc between a node and its twin is its own twin). Passage markers are the two-orientation list elements of <c>passageMarker.c</c>
    /// (a marker and its twin marker; the marker list of a node is mirrored on its twin). The unit-graph builder
    /// (<see cref="UnitigGraph.ToVelvetGraph"/>) gives a graph without read markers and without read starts, which is the graph
    /// <c>velvetg</c> has when read tracking is off; the only markers that ever exist are the two path markers of <c>comparePaths</c>.
    /// </summary>
    internal sealed partial class VelvetGraph
    {
        internal sealed class Arc
        {
            public Node Destination = null!;
            public long Multiplicity;
            public Arc Twin = null!;
            public Arc? Next, Previous;
        }

        internal sealed class Node
        {
            public int Id;
            public Node Twin = null!;
            public Arc? FirstArc;
            public int ArcCount;
            public string Descriptor = "";
            /// <summary>Velvet <c>virtualCoverage[cat]</c> / <c>originalVirtualCoverage[cat]</c> (<c>CATEGORIES</c> = 2, the read category / 2 of the reads that crossed the node); the twin shares the arrays (<c>incrementVirtualCoverage</c> keeps the two equal).</summary>
            public long[] CategoryCoverage = new long[Categories];
            public long[] OriginalCategoryCoverage = new long[Categories];

            /// <summary><c>getTotalCoverage</c>: the sum over the categories.</summary>
            public long Coverage => CategoryCoverage[0] + CategoryCoverage[1];
            public int Status;
            public bool Unique;
            public Marker? Marker;
            public int Length => Descriptor.Length;
        }

        /// <summary><c>passageMarker.c</c> marker: one oriented view of a path element; <c>Twin</c> is the same element seen from the twin node.</summary>
        internal sealed class Marker
        {
            public Node? Node;
            public Marker? NextInNode, PreviousInNode;
            public Marker Twin = null!;
            public Marker? NextInSequence;
            public long Start;
            public long FinishOffset;
            public int SequenceId;
            public bool Status;
        }

        private Node?[] _nodes;

        public int NodeCount { get; private set; }

        /// <summary>
        /// Size of the Tour Bus alignment buffers: <paramref name="maxLength"/> (<c>-max_branch_length</c>), but no more than the
        /// longest sequence a path of this graph can spell (every node and its twin once), so that a huge limit does not
        /// allocate <c>(limit + 1)^2</c> cells.
        /// </summary>
        public int ComparedSequenceBound(int maxLength)
        {
            long total = 2L * WordLength;
            foreach (var node in LiveNodes())
                total += 2L * node.Length;
            return (int)Math.Min(maxLength, total);
        }
        public int WordLength { get; }

        public VelvetGraph(int nodeCount, int wordLength)
        {
            NodeCount = nodeCount;
            WordLength = wordLength;
            _nodes = new Node?[nodeCount + 1];
        }

        /// <summary>Velvet <c>CATEGORIES</c> (default build): the number of coverage categories.</summary>
        public const int Categories = 2;

        public Node AddNodePair(int id, string forwardDescriptor, string twinDescriptor, long coverage)
        {
            var node = new Node { Id = id, Descriptor = forwardDescriptor };
            var twin = new Node { Id = -id, Descriptor = twinDescriptor, CategoryCoverage = node.CategoryCoverage, OriginalCategoryCoverage = node.OriginalCategoryCoverage };
            node.CategoryCoverage[0] = coverage;
            node.OriginalCategoryCoverage[0] = coverage;
            node.Twin = twin;
            twin.Twin = node;
            _nodes[id] = node;
            return node;
        }

        /// <summary><c>getNodeInGraph</c>: null for a destroyed node.</summary>
        public Node? GetNode(int id)
        {
            if (id == 0)
                return null;
            var node = _nodes[Math.Abs(id)];
            if (node == null)
                return null;
            return id > 0 ? node : node.Twin;
        }

        public IEnumerable<Node> LiveNodes()
        {
            for (int id = 1; id <= NodeCount; id++)
            {
                if (_nodes[id] != null)
                    yield return _nodes[id]!;
            }
        }

        // ---------------------------------------------------------------------------------------------------- arcs

        public static Arc? GetArcBetweenNodes(Node origin, Node destination)
        {
            for (var arc = origin.FirstArc; arc != null; arc = arc.Next)
            {
                if (arc.Destination == destination)
                    return arc;
            }

            return null;
        }

        private static void Link(Node origin, Arc arc)
        {
            arc.Previous = null;
            arc.Next = origin.FirstArc;
            if (origin.FirstArc != null)
                origin.FirstArc.Previous = arc;
            origin.FirstArc = arc;
            origin.ArcCount++;
        }

        /// <summary>Test / builder hook: an arc pair (or a hairpin arc) with an exact multiplicity.</summary>
        public void CreateArcWithMultiplicity(Node origin, Node destination, long multiplicity)
        {
            if (GetArcBetweenNodes(origin, destination) != null)
                return;
            var arc = new Arc { Destination = destination, Multiplicity = multiplicity };
            Link(origin, arc);
            var destinationTwin = destination.Twin;
            if (destinationTwin == origin)
            {
                arc.Twin = arc;
                return;
            }

            var twinArc = new Arc { Destination = origin.Twin, Multiplicity = multiplicity };
            Link(destinationTwin, twinArc);
            arc.Twin = twinArc;
            twinArc.Twin = arc;
        }

        /// <summary><c>createArc</c> (graph.c): multiplicity 1, +1 on an existing arc, hairpin arc gets 2.</summary>
        public Arc CreateArc(Node origin, Node destination)
        {
            var arc = GetArcBetweenNodes(origin, destination);
            if (arc != null)
            {
                arc.Multiplicity++;
                arc.Twin.Multiplicity++;
                return arc;
            }

            arc = new Arc { Destination = destination, Multiplicity = 1 };
            Link(origin, arc);
            var destinationTwin = destination.Twin;
            if (destinationTwin == origin)
            {
                arc.Multiplicity++;
                arc.Twin = arc;
                return arc;
            }

            var twinArc = new Arc { Destination = origin.Twin, Multiplicity = 1 };
            Link(destinationTwin, twinArc);
            arc.Twin = twinArc;
            twinArc.Twin = arc;
            return arc;
        }

        /// <summary><c>createAnalogousArc</c> (graph.c): an arc with the multiplicity of <paramref name="reference"/>, merged into an existing arc.</summary>
        public void CreateAnalogousArc(Node origin, Node destination, Arc reference)
        {
            var arc = GetArcBetweenNodes(origin, destination);
            if (arc != null)
            {
                if (reference.Twin != reference)
                {
                    arc.Multiplicity += reference.Multiplicity;
                    arc.Twin.Multiplicity += reference.Multiplicity;
                }
                else
                {
                    arc.Multiplicity += reference.Multiplicity / 2;
                    arc.Twin.Multiplicity += reference.Multiplicity / 2;
                }

                return;
            }

            arc = new Arc { Destination = destination, Multiplicity = reference.Multiplicity };
            Link(origin, arc);
            var destinationTwin = destination.Twin;
            if (destinationTwin == origin)
            {
                arc.Twin = arc;
                if (reference.Twin != reference)
                    arc.Multiplicity *= 2;
                return;
            }

            var twinArc = new Arc { Destination = origin.Twin, Multiplicity = reference.Multiplicity };
            Link(destinationTwin, twinArc);
            arc.Twin = twinArc;
            twinArc.Twin = arc;
        }

        private static void Unlink(Node owner, Arc arc)
        {
            if (owner.FirstArc == arc)
            {
                owner.FirstArc = arc.Next;
                if (owner.FirstArc != null)
                    owner.FirstArc.Previous = null;
            }
            else
            {
                arc.Previous!.Next = arc.Next;
                if (arc.Next != null)
                    arc.Next.Previous = arc.Previous;
            }

            owner.ArcCount--;
        }

        /// <summary><c>destroyArc</c> (graph.c): the arc and its twin arc leave their lists.</summary>
        public static void DestroyArc(Arc arc)
        {
            var twinArc = arc.Twin;
            var origin = twinArc.Destination.Twin;
            var destination = arc.Destination.Twin;
            Unlink(origin, arc);
            if (destination == origin)
                return;
            Unlink(destination, twinArc);
        }

        public static int SimpleArcCount(Node node) => node.ArcCount;

        public static bool HasSingleArc(Node node) => node.ArcCount == 1;

        // ---------------------------------------------------------------------------------------------- descriptors

        public static void IncrementCoverage(Node node, long coverage, int category = 0, bool original = false)
        {
            node.CategoryCoverage[category] += coverage;
            if (original)
                node.OriginalCategoryCoverage[category] += coverage;
        }

        /// <summary>The "Read coverage" / "Virtual reads" blocks of the merges: <c>incrementVirtualCoverage(target, cat, getVirtualCoverage(source, cat))</c> for every category, with the original coverage too when <paramref name="original"/>.</summary>
        public static void AddCoverage(Node target, Node source, bool original = true)
        {
            for (int cat = 0; cat < Categories; cat++)
            {
                target.CategoryCoverage[cat] += source.CategoryCoverage[cat];
                if (original)
                    target.OriginalCategoryCoverage[cat] += source.OriginalCategoryCoverage[cat];
            }
        }

        /// <summary><c>splitNodeDescriptor</c> (graph.c): the source keeps its last <paramref name="offset"/> nucleotides; the target (if any) takes the front.</summary>
        public static void SplitNodeDescriptor(Node source, Node? target, long offset)
        {
            int originalLength = source.Length;
            int backLength = originalLength - (int)offset;
            string forward = source.Descriptor;
            string twinDescriptor = source.Twin.Descriptor;

            if (target != null)
            {
                target.Descriptor = "";
                target.Twin.Descriptor = "";
            }

            if (backLength == 0)
            {
                source.Descriptor = forward;
                source.Twin.Descriptor = twinDescriptor;
                return;
            }

            if (target != null)
            {
                target.Descriptor = forward.Substring(0, backLength);
                target.Twin.Descriptor = twinDescriptor.Substring((int)offset, originalLength - (int)offset);
            }

            source.Descriptor = forward.Substring(backLength, originalLength - backLength);
            source.Twin.Descriptor = twinDescriptor.Substring(0, (int)offset);
        }

        /// <summary><c>appendDescriptors</c> / <c>directlyAppendDescriptors</c>: forward + forward, twin: source twin first.</summary>
        public static void AppendDescriptors(Node destination, Node source)
        {
            if (source.Length == 0)
                return;
            string forward = destination.Descriptor + source.Descriptor;
            string twin = source.Twin.Descriptor + destination.Twin.Descriptor;
            destination.Descriptor = forward;
            destination.Twin.Descriptor = twin;
        }

        public static void ReduceNode(Node node)
        {
            node.Descriptor = "";
            node.Twin.Descriptor = "";
        }

        // ---------------------------------------------------------------------------------------------- markers

        public static Marker? GetNextInSequence(Marker? marker) => marker?.NextInSequence;

        public static Marker? GetPreviousInSequence(Marker? marker)
        {
            if (marker == null)
                return null;
            var twin = marker.Twin;
            return twin.NextInSequence?.Twin;
        }

        public static void SetNextInSequence(Marker? previous, Marker? next)
        {
            if (previous != null)
                previous.NextInSequence = next;
        }

        public static void SetPreviousInSequence(Marker? previous, Marker? next)
        {
            if (next == null)
                return;
            next.Twin.NextInSequence = previous?.Twin;
        }

        public static void ConnectPassageMarkers(Marker? previous, Marker? next)
        {
            if (previous != null)
                SetNextInSequence(previous, next);
            if (next != null)
                SetPreviousInSequence(previous, next);
        }

        public static bool IsTerminal(Marker? marker) => marker != null && marker.NextInSequence == null;

        public static bool IsInitial(Marker? marker) => marker != null && marker.Twin.NextInSequence == null;

        public static long GetFinish(Marker marker) => marker.Twin.Start;

        public static void SetFinish(Marker marker, long finish) => marker.Twin.Start = finish;

        public static long GetStartOffset(Marker marker) => marker.Twin.FinishOffset;

        public static void SetStartOffset(Marker marker, long offset) => marker.Twin.FinishOffset = offset;

        public static long GetMarkerLength(Marker marker)
        {
            var twin = marker.Twin;
            if (marker.Start == -10 || twin.Start == -10)
                return 0;
            return marker.SequenceId > 0 ? twin.Start - marker.Start : marker.Start - twin.Start;
        }

        public static int Direction(Marker marker) => marker.SequenceId > 0 ? 1 : -1;

        public static void SetMarkerStatus(Marker marker, bool status)
        {
            marker.Status = status;
            marker.Twin.Status = status;
        }

        private static void SetTopOfTheNode(Marker? marker)
        {
            if (marker != null)
                marker.PreviousInNode = marker;
        }

        public static void SetNextInNode(Marker? marker, Marker? next)
        {
            if (marker == null)
                return;
            if (next == null)
            {
                marker.NextInNode = null;
                marker.Twin.NextInNode = null;
            }
            else
            {
                marker.NextInNode = next;
                marker.Twin.NextInNode = next.Twin;
                next.PreviousInNode = marker;
                next.Twin.PreviousInNode = marker.Twin;
            }
        }

        public static void SetMarker(Node node, Marker? marker)
        {
            if (marker == null)
            {
                node.Marker = null;
                node.Twin.Marker = null;
                return;
            }

            node.Marker = marker;
            SetTopOfTheNode(marker);
            node.Twin.Marker = marker.Twin;
            SetTopOfTheNode(marker.Twin);
        }

        private static void InsertPassageMarker(Marker marker, Node destination)
        {
            SetTopOfTheNode(marker);
            SetNextInNode(marker, destination.Marker);
            destination.Marker = marker;
        }

        public static void ExtractPassageMarker(Marker? marker)
        {
            if (marker == null || marker.Node == null)
                return;
            if (marker.PreviousInNode == marker)
                SetMarker(marker.Node, marker.NextInNode);
            else
                SetNextInNode(marker.PreviousInNode, marker.NextInNode);

            marker.PreviousInNode = null;
            marker.NextInNode = null;
            marker.Node = null;
            var twin = marker.Twin;
            twin.NextInNode = null;
            twin.PreviousInNode = null;
            twin.Node = null;
        }

        public static void TransposePassageMarker(Marker marker, Node node)
        {
            var twinMarker = marker.Twin;
            InsertPassageMarker(marker, node);
            marker.Node = node;
            InsertPassageMarker(twinMarker, node.Twin);
            twinMarker.Node = node.Twin;
        }

        public static void DestroyPassageMarker(Marker? marker)
        {
            if (marker == null)
                return;
            var twin = marker.Twin;
            ExtractPassageMarker(marker);
            if (marker.NextInSequence != null && marker.NextInSequence.Twin.NextInSequence == twin)
                marker.NextInSequence.Twin.NextInSequence = null;
            if (twin.NextInSequence != null && twin.NextInSequence.Twin.NextInSequence == marker)
                twin.NextInSequence.Twin.NextInSequence = null;
        }

        /// <summary><c>addUncertainPassageMarker</c>: start / finish unknown (-10), pushed on the node's marker list.</summary>
        public static Marker AddUncertainPassageMarker(int sequenceId, Node node)
        {
            var marker = new Marker { SequenceId = sequenceId, Start = -10, Node = node };
            var twin = new Marker { SequenceId = -sequenceId, Start = -10, Node = node.Twin };
            marker.Twin = twin;
            twin.Twin = marker;
            SetNextInNode(marker, node.Marker);
            SetMarker(node, marker);
            return marker;
        }

        /// <summary><c>addPassageMarker</c>: known start; the twin's start is start + node length.</summary>
        public static Marker AddPassageMarker(int sequenceId, long start, Node node)
        {
            var marker = new Marker { SequenceId = sequenceId, Start = start, Node = node };
            var twin = new Marker { SequenceId = -sequenceId, Start = start + node.Length, Node = node.Twin };
            marker.Twin = twin;
            twin.Twin = marker;
            SetNextInNode(marker, node.Marker);
            SetMarker(node, marker);
            return marker;
        }

        public static void DisconnectNextPassageMarker(Marker marker)
        {
            var middle = GetNextInSequence(marker)!;
            var next = GetNextInSequence(middle);
            SetPreviousInSequence(marker, next);
            // concatenatePassageMarkers(marker, middle)
            marker.FinishOffset = middle.FinishOffset;
            marker.Twin.Start = middle.Twin.Start;
            marker.NextInSequence = middle.NextInSequence;
            SetNextInSequence(middle, null);
            SetPreviousInSequence(null, middle);
        }

        // ------------------------------------------------------------------------------------------------ nodes

        /// <summary><c>destroyNode</c>: arcs of the node and its twin, markers, then the pair leaves the graph.</summary>
        public void DestroyNode(Node node)
        {
            var twin = node.Twin;
            int id = Math.Abs(node.Id);
            while (node.FirstArc != null)
                DestroyArc(node.FirstArc);
            while (twin.FirstArc != null)
                DestroyArc(twin.FirstArc);
            while (node.Marker != null)
                DestroyPassageMarker(node.Marker);
            if (_nodeReads != null)
            {
                _nodeReads.Remove(id);
                _nodeReads.Remove(-id);
            }

            _nodes[id] = null;
        }

        // ------------------------------------------------------------------------------------- concatenatedGraph.c

        /// <summary><c>concatenateStringOfNodes</c> (<c>concatenatedGraph.c</c>; the passage markers of the absorbed node are moved or joined by <see cref="ConcatenateMarkers"/>, its read starts are appended with <see cref="ConcatenateReadStarts"/>).</summary>
        private void ConcatenateStringOfNodes(Node nodeA)
        {
            var twinA = nodeA.Twin;
            var nodeB = nodeA;
            while (SimpleArcCount(nodeB) == 1
                   && SimpleArcCount(nodeB.FirstArc!.Destination.Twin) == 1
                   && nodeB.FirstArc.Destination != nodeB.Twin
                   && nodeB.FirstArc.Destination != nodeA)
            {
                nodeB = nodeB.FirstArc.Destination;
            }

            var twinB = nodeB.Twin;
            var currentNode = nodeA;
            while (currentNode != nodeB)
            {
                currentNode = currentNode.FirstArc!.Destination;
                ConcatenateMarkers(nodeA, currentNode);
                ConcatenateReadStarts(nodeA, currentNode);
                AppendNodeGaps(nodeA, currentNode);
                nodeA.Unique = nodeA.Twin.Unique = nodeA.Unique || currentNode.Unique;
                AddCoverage(nodeA, currentNode);
                AppendDescriptors(nodeA, currentNode);
            }

            for (var arc = nodeB.FirstArc; arc != null; arc = arc.Next)
            {
                if (arc.Destination != twinB)
                    CreateAnalogousArc(nodeA, arc.Destination, arc);
                else
                    CreateAnalogousArc(nodeA, twinA, arc);
            }

            currentNode = nodeB.Twin;
            while (currentNode != twinA)
            {
                var next = currentNode.FirstArc!.Destination;
                DestroyNode(currentNode);
                currentNode = next;
            }
        }

        /// <summary><c>concatenateGraph</c>: merges every chain of simple nodes (note Velvet's loop bound <c>nodeIndex &lt; nodeCount</c>).</summary>
        public void ConcatenateGraph(bool renumber = false)
        {
            for (int index = 1; index < NodeCount; index++)
            {
                var node = GetNode(index);
                if (node == null)
                    continue;
                var twin = node.Twin;
                while (SimpleArcCount(node) == 1 && SimpleArcCount(node.FirstArc!.Destination.Twin) == 1)
                {
                    if (node.FirstArc.Destination == twin || node.FirstArc.Destination == node)
                        break;
                    ConcatenateStringOfNodes(node);
                }

                while (SimpleArcCount(twin) == 1 && SimpleArcCount(twin.FirstArc!.Destination.Twin) == 1)
                {
                    if (twin.FirstArc.Destination == node || twin.FirstArc.Destination == twin)
                        break;
                    ConcatenateStringOfNodes(twin);
                }
            }

            if (renumber)
            {
                RenumberNodes();
                SortGapMarkers();
            }
        }

// ------------------------------------------------------------------------------------------------ read starts (graph.c)

        /// <summary>Velvet's <c>ShortReadMarker</c>: the read, the coordinate of its first k-mer on the node (−1 = blurred) and the index of that k-mer in the read (−1 = blurred).</summary>
        internal readonly record struct ShortReadMarker(int ReadId, long Position, int Offset);

        private Dictionary<int, List<ShortReadMarker>>? _nodeReads;

        /// <summary><c>getSequenceLengths</c> (<c>readSet.c</c>): read length − (k − 1) per read, index = read id − 1.</summary>
        public int[] SequenceLengths { get; private set; } = Array.Empty<int>();

        /// <summary><c>readStartsAreActivated</c>.</summary>
        public bool ReadStartsActivated => _nodeReads != null;

        /// <summary><c>activateReadStarts</c>.</summary>
        public void ActivateReadStarts(int[] sequenceLengths)
        {
            _nodeReads = new Dictionary<int, List<ShortReadMarker>>();
            SequenceLengths = sequenceLengths;
        }

        /// <summary>The array of a node (<c>nodeReads[ID + nodeCount]</c>); null where Velvet holds NULL (a count of 0 is a NULL array).</summary>
        public List<ShortReadMarker>? GetNodeReads(Node? node)
        {
            if (_nodeReads == null || node == null)
                return null;
            return _nodeReads.TryGetValue(node.Id, out var list) && list.Count > 0 ? list : null;
        }

        private void SetNodeReads(Node node, List<ShortReadMarker>? list)
        {
            if (list == null || list.Count == 0)
                _nodeReads!.Remove(node.Id);
            else
                _nodeReads![node.Id] = list;
        }

        /// <summary><c>addReadStart</c>: appends the marker of a read (the offset is a C <c>ShortLength</c>).</summary>
        public void AddReadStart(Node node, int sequenceId, long position, long offset)
        {
            if (!_nodeReads!.TryGetValue(node.Id, out var list))
                _nodeReads[node.Id] = list = new List<ShortReadMarker>();
            list.Add(new ShortReadMarker(sequenceId, position, (short)offset));
        }

        /// <summary><c>blurLastShortReadMarker</c>: the last marker of the node loses its position (a read that meets the node twice).</summary>
        public void BlurLastShortReadMarker(Node node)
        {
            if (!_nodeReads!.TryGetValue(node.Id, out var list) || list.Count == 0)
                throw new InvalidOperationException("blurLastShortReadMarker on a node without read starts (Velvet aborts).");
            list[^1] = list[^1] with { Position = -1 };
        }

        /// <summary><c>createNodeReadStartArrays</c>: the arrays are lists here (the counting pass of Velvet only sizes them).</summary>
        public void CreateNodeReadStartArrays()
        {
            // Velvet allocates one array per node from the counts of the ghost pass; AddReadStart appends to growing lists, so there is nothing to size.
        }

        /// <summary><c>orderNodeReadStartArrays</c>: every array ascending by read id.</summary>
        public void OrderNodeReadStartArrays()
        {
            if (_nodeReads == null)
                return;
            foreach (int key in _nodeReads.Keys.ToList())
                _nodeReads[key] = _nodeReads[key].OrderBy(m => m.ReadId).ToList();
        }

        /// <summary>The read-start arrays of the live nodes as text (<c>R id read:position:offset ...</c>), nodes by id, node before its twin; the comparison format of the oracle.</summary>
        public List<string> SnapshotReadStarts()
        {
            var lines = new List<string>();
            for (int id = 1; id <= NodeCount; id++)
            {
                var node = _nodes[id];
                if (node == null)
                    continue;
                foreach (var n in new[] { node, node.Twin })
                {
                    var list = GetNodeReads(n);
                    if (list != null)
                        lines.Add($"R {n.Id} " + string.Join(" ", list.Select(m => $"{m.ReadId}:{m.Position}:{m.Offset}")));
                }
            }

            return lines;
        }

        /// <summary><c>commonNodeReads</c>: the union of the read ids of two nodes, every marker blurred (NULL when the graph tracks no reads or either node has no array).</summary>
        public List<ShortReadMarker>? CommonNodeReads(Node? nodeA, Node? nodeB)
        {
            if (_nodeReads == null || nodeA == null || nodeB == null)
                return null;
            var target = GetNodeReads(nodeA);
            var source = GetNodeReads(nodeB);
            if (source == null || target == null)
                return null;
            var merge = new List<ShortReadMarker>(source.Count + target.Count);
            int s = 0, t = 0;
            while (s < source.Count && t < target.Count)
            {
                int sourceVal = source[s].ReadId, targetVal = target[t].ReadId;
                if (sourceVal < targetVal)
                {
                    merge.Add(new ShortReadMarker(sourceVal, -1, -1));
                    s++;
                }
                else if (sourceVal == targetVal)
                {
                    merge.Add(new ShortReadMarker(sourceVal, -1, -1));
                    s++;
                    t++;
                }
                else
                {
                    merge.Add(new ShortReadMarker(targetVal, -1, -1));
                    t++;
                }
            }

            for (; s < source.Count; s++)
                merge.Add(new ShortReadMarker(source[s].ReadId, -1, -1));
            for (; t < target.Count; t++)
                merge.Add(new ShortReadMarker(target[t].ReadId, -1, -1));
            return merge;
        }

        /// <summary>
        /// <c>extractFrontOfNodeReads</c>: removes from the node's array the reads that start before the breakpoint (counted from the node's back end) and returns
        /// those that reach past it, with their coordinates on the new node. As in the C text the returned <paramref name="length"/> does not count the
        /// "saddle" reads that start on the near side and finish beyond the breakpoint (the array holds them, the count does not).
        /// </summary>
        public List<ShortReadMarker>? ExtractFrontOfNodeReads(Node? node, long breakpoint, out int length, Marker? sourceMarker)
        {
            length = 0;
            if (_nodeReads == null || node == null)
                return null;
            if (breakpoint == 0)
            {
                var previous = sourceMarker == null ? null : GetPreviousInSequence(sourceMarker)?.Node;
                var common = CommonNodeReads(node, previous?.Twin);
                length = common?.Count ?? 0;
                return common;
            }

            var source = GetNodeReads(node);
            if (source == null)
                return null;
            long revBreakpoint = node.Length - breakpoint;
            var merge = new List<ShortReadMarker>();
            var fresh = new List<ShortReadMarker>();
            int mergeLength = 0;
            foreach (var marker in source)
            {
                if (marker.Position == -1)
                {
                    merge.Add(new ShortReadMarker(marker.ReadId, -1, -1));
                    mergeLength++;
                    fresh.Add(new ShortReadMarker(marker.ReadId, -1, -1));
                }
                else
                {
                    long finish = marker.Position - marker.Offset + SequenceLengths[marker.ReadId - 1];
                    if (marker.Position < revBreakpoint)
                    {
                        fresh.Add(marker);
                        if (finish > revBreakpoint)
                            merge.Add(new ShortReadMarker(marker.ReadId, 0, (short)(marker.Offset + revBreakpoint - marker.Position)));
                    }
                    else if (finish > revBreakpoint)
                    {
                        merge.Add(new ShortReadMarker(marker.ReadId, marker.Position - revBreakpoint, marker.Offset));
                        mergeLength++;
                    }
                }
            }

            SetNodeReads(node, fresh);
            length = mergeLength;
            return merge;
        }

        /// <summary><c>extractBackOfNodeReads</c>: the counterpart of <see cref="ExtractFrontOfNodeReads"/> for the back of the node (breakpoint counted from its start); the returned count is exact.</summary>
        public List<ShortReadMarker>? ExtractBackOfNodeReads(Node? node, long breakpoint, out int length, Marker? sourceMarker)
        {
            length = 0;
            if (_nodeReads == null || node == null)
                return null;
            if (breakpoint == 0)
            {
                var previous = sourceMarker == null ? null : GetPreviousInSequence(sourceMarker)?.Node;
                var common = CommonNodeReads(previous, node);
                length = common?.Count ?? 0;
                return common;
            }

            var source = GetNodeReads(node);
            if (source == null)
                return null;
            var merge = new List<ShortReadMarker>();
            var fresh = new List<ShortReadMarker>();
            foreach (var marker in source)
            {
                if (marker.Position == -1)
                {
                    merge.Add(new ShortReadMarker(marker.ReadId, -1, -1));
                    fresh.Add(new ShortReadMarker(marker.ReadId, -1, -1));
                }
                else
                {
                    long finish = marker.Position - marker.Offset + SequenceLengths[marker.ReadId - 1];
                    if (marker.Position < breakpoint)
                    {
                        merge.Add(marker);
                        if (finish > breakpoint)
                            fresh.Add(new ShortReadMarker(marker.ReadId, 0, (short)(marker.Offset + breakpoint - marker.Position)));
                    }
                    else if (finish > breakpoint)
                    {
                        fresh.Add(new ShortReadMarker(marker.ReadId, marker.Position - breakpoint, marker.Offset));
                    }
                }
            }

            SetNodeReads(node, fresh);
            length = merge.Count;
            return merge;
        }

        /// <summary><c>spreadReadIDs</c>: the ids of <paramref name="reads"/> (first <paramref name="count"/>) are added to the node, blurred; the node's other markers are kept.</summary>
        public void SpreadReadIDs(List<ShortReadMarker>? reads, int count, Node? node)
        {
            if (_nodeReads == null || reads == null || node == null)
                return;
            var target = GetNodeReads(node);
            var merge = new List<ShortReadMarker>();
            if (target == null)
            {
                for (int i = 0; i < count; i++)
                    merge.Add(new ShortReadMarker(reads[i].ReadId, -1, -1));
                SetNodeReads(node, merge);
                return;
            }

            int s = 0, t = 0;
            while (s < count && t < target.Count)
            {
                int sourceVal = reads[s].ReadId, targetVal = target[t].ReadId;
                if (sourceVal < targetVal)
                {
                    merge.Add(new ShortReadMarker(sourceVal, -1, -1));
                    s++;
                }
                else if (sourceVal == targetVal)
                {
                    merge.Add(new ShortReadMarker(sourceVal, -1, -1));
                    s++;
                    t++;
                }
                else
                {
                    merge.Add(target[t]);
                    t++;
                }
            }

            for (; s < count; s++)
                merge.Add(new ShortReadMarker(reads[s].ReadId, -1, -1));
            for (; t < target.Count; t++)
                merge.Add(target[t]);
            SetNodeReads(node, merge);
        }

        /// <summary><c>injectShortReads</c>: merges the first <paramref name="count"/> markers of a sorted array into the node; a read in both keeps the smaller position and offset of the non-blurred ones.</summary>
        public void InjectShortReads(List<ShortReadMarker> source, int count, Node target)
        {
            if (count == 0)
                return;
            var targetArray = GetNodeReads(target);
            if (targetArray == null)
            {
                SetNodeReads(target, source.Take(count).ToList());
                return;
            }

            var merge = new List<ShortReadMarker>();
            int s = 0, t = 0;
            while (s < count && t < targetArray.Count)
            {
                var sm = source[s];
                var tm = targetArray[t];
                if (sm.ReadId < tm.ReadId)
                {
                    merge.Add(sm);
                    s++;
                }
                else if (sm.ReadId == tm.ReadId)
                {
                    if (sm.Position == -1 && tm.Position == -1)
                        merge.Add(new ShortReadMarker(sm.ReadId, -1, -1));
                    else if (sm.Position == -1)
                        merge.Add(tm);
                    else if (tm.Position == -1)
                        merge.Add(sm);
                    else
                        merge.Add(new ShortReadMarker(sm.ReadId, Math.Min(sm.Position, tm.Position), Math.Min(sm.Offset, tm.Offset)));
                    s++;
                    t++;
                }
                else
                {
                    merge.Add(tm);
                    t++;
                }
            }

            for (; s < count; s++)
                merge.Add(source[s]);
            for (; t < targetArray.Count; t++)
                merge.Add(targetArray[t]);
            SetNodeReads(target, merge);
        }

        /// <summary><c>mergeNodeReads</c>: the array of <paramref name="source"/> is injected into <paramref name="target"/> and the source loses it.</summary>
        public void MergeNodeReads(Node? target, Node? source)
        {
            if (_nodeReads == null || source == null || target == null)
                return;
            var array = GetNodeReads(source);
            if (array == null)
                return;
            _nodeReads.Remove(source.Id);
            InjectShortReads(array, array.Count, target);
        }

        /// <summary><c>foldSymmetricalNodeReads</c>: a node folded onto its twin: both get the union of their read ids, every marker blurred.</summary>
        public void FoldSymmetricalNodeReads(Node? node)
        {
            if (_nodeReads == null || node == null)
                return;
            var source = GetNodeReads(node);
            var target = GetNodeReads(node.Twin);
            if (source == null && target == null)
                return;
            var ids = new List<int>();
            int s = 0, t = 0, sl = source?.Count ?? 0, tl = target?.Count ?? 0;
            while (s < sl && t < tl)
            {
                int sourceVal = source![s].ReadId, targetVal = target![t].ReadId;
                if (sourceVal < targetVal)
                {
                    ids.Add(sourceVal);
                    s++;
                }
                else if (sourceVal == targetVal)
                {
                    ids.Add(sourceVal);
                    s++;
                    t++;
                }
                else
                {
                    ids.Add(targetVal);
                    t++;
                }
            }

            for (; s < sl; s++)
                ids.Add(source![s].ReadId);
            for (; t < tl; t++)
                ids.Add(target![t].ReadId);
            SetNodeReads(node.Twin, ids.Select(i => new ShortReadMarker(i, -1, -1)).ToList());
            SetNodeReads(node, ids.Select(i => new ShortReadMarker(i, -1, -1)).ToList());
        }

        /// <summary><c>shareReadStarts</c> (<c>graph.c</c>): the read ids of <paramref name="source"/> are spread onto <paramref name="target"/>.</summary>
        public void ShareReadStarts(Node? target, Node? source)
        {
            if (_nodeReads == null || target == null || source == null)
                return;
            var array = GetNodeReads(source);
            if (array != null)
                SpreadReadIDs(array, array.Count, target);
        }

        /// <summary><c>concatenateReadStarts</c> (<c>concatenatedGraph.c</c>): the reads of <paramref name="source"/> follow those of <paramref name="target"/> (coordinates shifted by the target's length; on the twin strand the target's twin reads shift by the source's length), the arrays are merged.</summary>
        public void ConcatenateReadStarts(Node? target, Node? source)
        {
            if (_nodeReads == null || target == null || source == null)
                return;
            var sourceArray = GetNodeReads(source);
            long nodeLength = target.Length;
            if (sourceArray != null)
            {
                for (int i = 0; i < sourceArray.Count; i++)
                {
                    if (sourceArray[i].Position != -1)
                        sourceArray[i] = sourceArray[i] with { Position = sourceArray[i].Position + nodeLength };
                }
            }

            var targetArray = GetNodeReads(target.Twin);
            nodeLength = source.Length;
            if (targetArray != null)
            {
                for (int i = 0; i < targetArray.Count; i++)
                {
                    if (targetArray[i].Position != -1)
                        targetArray[i] = targetArray[i] with { Position = targetArray[i].Position + nodeLength };
                }
            }

            MergeNodeReads(target, source);
            MergeNodeReads(target.Twin, source.Twin);
        }


        // ------------------------------------------------------------------------------------------------ graphStats.c

        /// <summary>
        /// <c>expandNode</c> (<c>graph.c</c>, what <c>exportLongNodeSequences</c> prints): the first k characters are the complement of the twin descriptor read from
        /// its end, the rest are the descriptor from index 1. The two descriptors are not forced to agree, so where a Tour Bus re-pointed an arc between nodes of
        /// different overlap the contig is not the spelling of any k-mer of the reads. Valid for nodes of at least k k-mers (Velvet exports nothing shorter).
        /// </summary>
        public string ExpandNode(Node node)
        {
            int k = WordLength, length = node.Length;
            var chars = new char[length + k - 1];
            for (int index = 0; index < k; index++)
                chars[index] = Complement(node.Twin.Descriptor[length - index - 1]);
            for (int index = 1; index < length; index++)
                chars[index + k - 1] = node.Descriptor[index];
            return new string(chars);
        }

        /// <summary><c>getTotalCoverage</c> / <c>getNodeLength</c> as a double (<c>compareNodeCovs</c>).</summary>
        private static double CoveragePerKmer(Node node) => node.Coverage / (double)node.Length;

        /// <summary>
        /// <c>estimated_cov</c>: nodes (one per twin pair) by coverage per k-mer, the first whose cumulative length reaches half the total length (integer
        /// division) gives the result; 0 for an empty graph.
        /// </summary>
        public double EstimatedCoverage()
        {
            var nodes = LiveNodes().Where(n => n.Length > 0).OrderBy(CoveragePerKmer).ToList();
            if (nodes.Count == 0)
                return 0;
            long half = nodes.Sum(n => (long)n.Length) / 2;
            long sum = 0;
            foreach (var node in nodes)
            {
                sum += node.Length;
                if (sum >= half)
                    return CoveragePerKmer(node);
            }

            return -1;
        }

        /// <summary>
        /// <c>removeLowCoverageNodesAndDenounceDubiousReads</c> (the part that shapes the graph): every node (positive id order) whose <i>integer</i> quotient
        /// total coverage / length is below <paramref name="cutoff"/> is destroyed, <c>concatenateGraph</c>, the same pass again, <c>concatenateGraph</c>.
        /// </summary>
        public void RemoveLowCoverageNodes(double cutoff, bool renumber = false, bool[]? dubiousReads = null)
        {
            for (int pass = 0; pass < 2; pass++)
            {
                for (int id = 1; id <= NodeCount; id++)
                {
                    var node = _nodes[id];
                    if (node == null || node.Length == 0)
                        continue;
                    if (node.Coverage / node.Length < cutoff && !ProtectedByReference(node, pass))
                        RemoveNodeAndDenounceDubiousReads(node, dubiousReads);
                }

                ConcatenateGraph(renumber);
            }
        }

        /// <summary>
        /// <c>removeHighCoverageNodes</c> (<c>-max_coverage</c>, a cut-off ≥ 0; <c>run2.c</c> runs it after both low-coverage removals): every node whose integer quotient total coverage / length is
        /// <i>above</i> the cut-off is destroyed with its markers (no reference guard, no dubious reads), then <c>concatenateGraph</c>.
        /// </summary>
        public void RemoveHighCoverageNodes(double maxCoverage, bool renumber = true)
        {
            if (maxCoverage < 0)
                return;
            for (int id = 1; id <= NodeCount; id++)
            {
                var node = GetNode(id);
                if (node != null && node.Length > 0 && node.Coverage / node.Length > maxCoverage)
                    RemoveNodeAndDenounceDubiousReads(node, null);
            }

            ConcatenateGraph(renumber);
        }

        // ------------------------------------------------------------------------------------------------ export

        private static char Complement(char c) => SequenceExtensions.ComplementAcgt(c);

        /// <summary>
        /// The spelling of a node: position j of the first k-mer's prefix (j &lt; length) is the complement of the twin descriptor read backwards, the last
        /// nucleotide of k-mer j is the descriptor; a node shorter than k-1 takes the gap from its first predecessor (null when it cannot be filled).
        /// </summary>
        /// <summary>The spelling of a node of any length (see <see cref="Spell(Node, int)"/>); null when a node shorter than k - 1 cannot take the gap from a predecessor.</summary>
        public string? SpellNode(Node node) => Spell(node, 0);

        private string? Spell(Node node, int depth)
        {
            int k = WordLength, length = node.Length;
            if (length == 0 || depth > 2 * k)
                return null;
            var chars = new char[length + k - 1];
            for (int j = 0; j < length; j++)
                chars[j] = Complement(node.Twin.Descriptor[length - 1 - j]);
            for (int j = 0; j < length; j++)
                chars[j + k - 1] = node.Descriptor[j];
            if (length < k - 1)
            {
                var predecessorArc = node.Twin.FirstArc;
                string? predecessor = predecessorArc == null ? null : Spell(predecessorArc.Destination.Twin, depth + 1);
                if (predecessor == null || predecessor.Length < k - 1)
                    return null;
                for (int j = length; j < k - 1; j++)
                    chars[j] = predecessor[predecessor.Length - (k - 1) + j];
            }

            return new string(chars);
        }

        /// <summary>The k-mers of the spelling of every live pair's positive node (the twin's k-mers are their reverse complements; windows that cover an unknown position are skipped).</summary>
        public List<(Node Node, List<string> Kmers)> SpellKmers()
        {
            int k = WordLength;
            var result = new List<(Node, List<string>)>();
            foreach (var node in LiveNodes())
            {
                string? s = Spell(node, 0);
                if (s == null)
                    continue;
                var list = new List<string>();
                foreach (var window in s.AsSpan().EnumerateKmers(k))
                    list.Add(window.ToString());
                result.Add((node, list));
            }

            return result;
        }

        /// <summary>Deterministic text snapshot (for the oracle comparison): node, length, descriptors, coverage, arcs.</summary>
        public List<string> Snapshot(bool includeCoverage = true)
        {
            var lines = new List<string>();
            for (int id = 1; id <= NodeCount; id++)
            {
                var node = _nodes[id];
                if (node == null)
                    continue;
                lines.Add($"N {id} {node.Length} {node.Descriptor} {node.Twin.Descriptor}" + (includeCoverage ? $" {node.Coverage}" : ""));
                foreach (var n in new[] { node, node.Twin })
                {
                    foreach (var arc in ArcsOrdered(n))
                        lines.Add($"A {n.Id} {arc.Destination.Id} {arc.Multiplicity}");
                }
            }

            return lines;
        }

        /// <summary>Like <see cref="Snapshot"/>, but the arcs of a node in the order of its arc list (the order Velvet's loops and heap see).</summary>
        public List<string> SnapshotOrdered()
        {
            var lines = new List<string>();
            for (int id = 1; id <= NodeCount; id++)
            {
                var node = _nodes[id];
                if (node == null)
                    continue;
                lines.Add($"N {id} {node.Length} {node.Descriptor} {node.Twin.Descriptor} {node.Coverage}");
                foreach (var n in new[] { node, node.Twin })
                {
                    for (var arc = n.FirstArc; arc != null; arc = arc.Next)
                        lines.Add($"A {n.Id} {arc.Destination.Id} {arc.Multiplicity}");
                }
            }

            return lines;
        }

        private static IEnumerable<Arc> ArcsOrdered(Node node)
        {
            var list = new List<Arc>();
            for (var arc = node.FirstArc; arc != null; arc = arc.Next)
                list.Add(arc);
            return list.OrderBy(a => a.Destination.Id);
        }
    }
}
