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
    internal sealed class VelvetGraph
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
            public long Coverage;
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

        private readonly Node?[] _nodes;

        public int NodeCount { get; }
        public int WordLength { get; }

        public VelvetGraph(int nodeCount, int wordLength)
        {
            NodeCount = nodeCount;
            WordLength = wordLength;
            _nodes = new Node?[nodeCount + 1];
        }

        public Node AddNodePair(int id, string forwardDescriptor, string twinDescriptor, long coverage)
        {
            var node = new Node { Id = id, Descriptor = forwardDescriptor, Coverage = coverage };
            var twin = new Node { Id = -id, Descriptor = twinDescriptor, Coverage = coverage };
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

        public static void IncrementCoverage(Node node, long coverage)
        {
            node.Coverage += coverage;
            node.Twin.Coverage = node.Coverage;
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
            _nodes[id] = null;
        }

        // ------------------------------------------------------------------------------------- concatenatedGraph.c

        /// <summary><c>concatenateStringOfNodes</c> for a graph without read markers.</summary>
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
                IncrementCoverage(nodeA, currentNode.Coverage);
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
        public void ConcatenateGraph()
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
        }

        // ------------------------------------------------------------------------------------------------ export

        private static char Complement(char c) => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => c };

        /// <summary>
        /// The spelling of a node: position j of the first k-mer's prefix (j &lt; length) is the complement of the twin descriptor read backwards, the last
        /// nucleotide of k-mer j is the descriptor; a node shorter than k-1 takes the gap from its first predecessor (null when it cannot be filled).
        /// </summary>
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
                for (int j = 0; j + k <= s.Length; j++)
                    list.Add(s.Substring(j, k));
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
