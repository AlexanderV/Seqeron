using static Seqeron.Genomics.Alignment.SequenceAssembler.VelvetGraph;

namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    /// <summary>
    /// Velvet 1.2.10 <c>readCoherentGraph.c</c> (Rock Band) on the explicit node graph <see cref="VelvetGraph"/> with its long-read passage markers, function by function:
    /// <c>isUniqueSolexa</c>, <c>identifyUniqueNodes</c>, <c>uniqueNodesConnect</c>, <c>goesToNode</c>, <c>updateMembers</c>, <c>admitGroupies</c>, <c>adjustShortReads</c>,
    /// <c>bypass</c>, <c>trimLongReadTips</c>, <c>readCoherentGraph</c>. <c>appendSequence</c> spells the stretch of the guiding long read, so the reads' text is needed.
    /// </summary>
    internal sealed class VelvetReadCoherent
    {
        private const int LongNodeCutoff = 50;
        private const double Ln2 = 0.693147;
        private const int ProbabilityCutoff = 5;

        private sealed class Connection
        {
            public Node Node = null!;
            public Marker? Marker;
            public Connection? Next;
            public long Multiplicity;
        }

        private readonly VelvetGraph _graph;
        private readonly IReadOnlyList<string> _sequences;
        private readonly double _expectedCoverage;
        private readonly int _multiplicityCutoff;
        private readonly int _k;
        private Marker? _path;

        public VelvetReadCoherent(VelvetGraph graph, IReadOnlyList<string> sequences, double expectedCoverage, int multiplicityCutoff)
        {
            _graph = graph;
            _sequences = sequences;
            _expectedCoverage = expectedCoverage;
            _multiplicityCutoff = multiplicityCutoff;
            _k = graph.WordLength;
        }

        /// <summary><c>isUniqueSolexa</c>.</summary>
        public static bool IsUniqueSolexa(Node node, double expectedCoverage)
        {
            long length = node.Length;
            if (length > LongNodeCutoff)
            {
                double density = node.Coverage / (double)length;
                double probability = Ln2 / 2 + length / (2 * expectedCoverage) * (expectedCoverage * expectedCoverage - density * density / 2);
                return probability > ProbabilityCutoff;
            }

            return false;
        }

        private bool UniqueNodesConnect(Node startingNode)
        {
            Node? destination = null;
            Connection? list = null;
            bool multipleHits = false;
            long twoWords = 2L * _k;

            if (startingNode.ArcCount == 0)
                return false;
            if (startingNode.Marker == null)
                return false;

            // Checking for multiple destinations
            for (var startMarker = startingNode.Marker; startMarker != null; startMarker = startMarker.NextInNode)
            {
                if (startMarker.FinishOffset > twoWords)
                    continue;
                for (var current = GetNextInSequence(startMarker); current != null; current = GetNextInSequence(current))
                {
                    var node = current.Node!;
                    if (!node.Unique)
                        continue;
                    if (node.Status != 0)
                    {
                        if (GetStartOffset(current) > twoWords)
                            break;
                        Connection? found = null;
                        for (var c = list; c != null; c = c.Next)
                        {
                            if (c.Node == node)
                            {
                                c.Multiplicity++;
                                found = c;
                                break;
                            }
                        }

                        if (found == null)
                            throw new InvalidOperationException("uniqueNodesConnect: a marked node without a connection (Velvet aborts).");
                        break;
                    }

                    if (GetStartOffset(current) > twoWords)
                        break;
                    node.Status = 1;
                    list = new Connection { Node = node, Multiplicity = 1, Marker = startMarker, Next = list };
                    break;
                }
            }

            while (list != null)
            {
                var entry = list;
                list = entry.Next;
                entry.Node.Status = 0;
                if (entry.Multiplicity >= _multiplicityCutoff)
                {
                    if (destination == null)
                    {
                        destination = entry.Node;
                        _path = entry.Marker;
                    }
                    else if (destination != entry.Node)
                        multipleHits = true;
                }
            }

            if (multipleHits)
            {
                SetUniqueness(startingNode, false);
                return false;
            }

            if (destination == null || destination == startingNode || destination == startingNode.Twin)
                return false;

            // Check for reciprocity
            for (var startMarker = destination.Twin.Marker; startMarker != null; startMarker = startMarker.NextInNode)
            {
                if (startMarker.FinishOffset > twoWords)
                    continue;
                for (var current = GetNextInSequence(startMarker); current != null; current = GetNextInSequence(current))
                {
                    var node = current.Node!;
                    if (!node.Unique)
                        continue;
                    if (node.Status != 0)
                    {
                        if (GetStartOffset(current) > twoWords)
                            break;
                        Connection? found = null;
                        for (var c = list; c != null; c = c.Next)
                        {
                            if (c.Node == node)
                            {
                                c.Multiplicity++;
                                found = c;
                                break;
                            }
                        }

                        if (found == null)
                            throw new InvalidOperationException("uniqueNodesConnect: a marked node without a connection (Velvet aborts).");
                        break;
                    }

                    if (GetStartOffset(current) > twoWords)
                        break;
                    node.Status = 1;
                    list = new Connection { Node = node, Multiplicity = 1, Next = list };
                    break;
                }
            }

            while (list != null)
            {
                var entry = list;
                list = entry.Next;
                entry.Node.Status = 0;
                if (entry.Multiplicity >= _multiplicityCutoff && entry.Node != startingNode.Twin)
                    multipleHits = true;
            }

            if (multipleHits)
            {
                SetUniqueness(destination, false);
                return false;
            }

            return true;
        }

        private static bool GoesToNode(Marker marker, Node node)
        {
            var start = marker.Node!;
            var twinStart = start.Twin;
            for (var current = GetNextInSequence(marker); current != null; current = GetNextInSequence(current))
            {
                var currentNode = current.Node!;
                if (currentNode == start || currentNode == twinStart)
                    return false;
                if (currentNode == node)
                    return true;
                if (currentNode.Unique)
                    return false;
            }

            return false;
        }

        private static void UpdateMembers(Node bypass, Node nextNode)
        {
            long nextLength = nextNode.Length;
            Marker? tmp;
            for (var marker = bypass.Marker; marker != null; marker = tmp)
            {
                tmp = marker.NextInNode;
                if (!IsTerminal(marker) && GetNextInSequence(marker)!.Node == nextNode)
                {
                    // Marker steps right into target
                    var next = GetNextInSequence(marker)!;
                    DisconnectNextPassageMarker(marker);
                    DestroyPassageMarker(next);
                }
                else if (nextNode.Unique && GoesToNode(marker, nextNode))
                {
                    // Marker goes indirectly to target
                    while (GetNextInSequence(marker)!.Node != nextNode)
                    {
                        var next = GetNextInSequence(marker)!;
                        DisconnectNextPassageMarker(marker);
                        DestroyPassageMarker(next);
                    }

                    var last = GetNextInSequence(marker)!;
                    DisconnectNextPassageMarker(marker);
                    DestroyPassageMarker(last);
                }
                else if (!IsTerminal(marker) && marker.FinishOffset == 0)
                {
                    // Marker goes somewhere else than to target
                    IncrementFinishOffset(marker, nextLength);
                }
                else
                {
                    // Marker goes nowhere
                    IncrementFinishOffset(marker, nextLength);
                }
            }
        }

        private static void AdmitGroupies(Node source, Node bypass)
        {
            Marker? tmp;
            for (var marker = source.Marker; marker != null; marker = tmp)
            {
                tmp = marker.NextInNode;
                ExtractPassageMarker(marker);
                TransposePassageMarker(marker, bypass);
                IncrementFinishOffset(marker.Twin, bypass.Length);
            }
        }

        /// <summary><c>adjustShortReads</c> (<c>readCoherentGraph.c</c>): the reads of the twin shift by the length of the spelled stretch.</summary>
        private void AdjustShortReads(Node target, Marker pathMarker)
        {
            if (!_graph.ReadStartsActivated)
                return;
            var array = _graph.GetNodeReads(target.Twin);
            if (array == null)
                return;
            long nodeLength = GetMarkerLength(pathMarker);
            for (int index = 0; index < array.Count; index++)
                array[index] = array[index] with { Position = array[index].Position + nodeLength };
        }

        private Node? Bypass()
        {
            var bypass = _path!.Node!;
            Node? next = null;

            // Remove unwanted arcs
            while (bypass.FirstArc != null)
                DestroyArc(bypass.FirstArc);

            // Update extensive variables (length + descriptors + passage markers)
            while (!IsTerminal(_path))
            {
                var nextMarker = GetNextInSequence(_path);
                next = nextMarker?.Node;
                while (next == bypass)
                {
                    DisconnectNextPassageMarker(_path);
                    DestroyPassageMarker(nextMarker);
                    nextMarker = GetNextInSequence(_path);
                    next = nextMarker?.Node;
                }

                if (next == null)
                    return bypass;

                // Overall node update
                if (!next.Unique)
                {
                    AdjustShortReads(bypass, GetNextInSequence(_path)!);
                    AppendSequence(bypass, _sequences, GetNextInSequence(_path)!, _k);
                }
                else
                {
                    _graph.ConcatenateReadStarts(bypass, next);
                    IncrementCoverage(bypass, next.Coverage);
                    AppendDescriptors(bypass, next);
                }

                // Members
                UpdateMembers(bypass, next);

                // Termination
                if (IsTerminal(_path) || next.Unique)
                    break;
            }

            // Remove unique groupies from arrival
            AdmitGroupies(next!, bypass);

            // Copy destination arcs
            for (var arc = next!.FirstArc; arc != null; arc = arc.Next)
            {
                if (arc.Destination == next)
                    continue;
                if (arc.Destination == next.Twin)
                    _graph.CreateAnalogousArc(bypass, bypass.Twin, arc);
                else
                    _graph.CreateAnalogousArc(bypass, arc.Destination, arc);
            }

            _graph.DestroyNode(next);
            return bypass;
        }

        private void TrimLongReadTips()
        {
            for (int index = 1; index <= _graph.NodeCount; index++)
            {
                var node = _graph.GetNode(index);
                if (node == null || node.Unique)
                    continue;

                var marker = node.Marker;
                while (marker != null)
                {
                    var next = marker.NextInNode;
                    if (IsInitial(marker) || IsTerminal(marker))
                    {
                        if (IsTerminal(marker))
                            marker = marker.Twin;

                        while (!marker.Node!.Unique)
                        {
                            if (next != null && (marker == next || marker == next.Twin))
                                next = next.NextInNode;
                            if (GetNextInSequence(marker) != null)
                            {
                                marker = GetNextInSequence(marker)!;
                                DestroyPassageMarker(GetPreviousInSequence(marker));
                            }
                            else
                            {
                                DestroyPassageMarker(marker);
                                break;
                            }
                        }
                    }

                    marker = next;
                }
            }
        }

        /// <summary><c>readCoherentGraph</c>: unique nodes, long-read tip trimming, then the bypass loop with a <c>renumberNodes</c> after every sweep.</summary>
        public void Run()
        {
            foreach (var node in _graph.LiveNodes())
                node.Status = node.Twin.Status = 0;
            foreach (var node in _graph.LiveNodes())
                SetUniqueness(node, IsUniqueSolexa(node, _expectedCoverage));

            TrimLongReadTips();

            int previousNodeCount = 0;
            while (previousNodeCount != _graph.NodeCount)
            {
                previousNodeCount = _graph.NodeCount;
                for (int nodeIndex = 1; nodeIndex <= _graph.NodeCount; nodeIndex++)
                {
                    var node = _graph.GetNode(nodeIndex);
                    if (node == null || !node.Unique)
                        continue;

                    while (UniqueNodesConnect(node))
                        node = Bypass()!;
                    node = node.Twin;
                    while (UniqueNodesConnect(node))
                        node = Bypass()!;
                }

                _graph.RenumberNodes();
            }
        }
    }
}
