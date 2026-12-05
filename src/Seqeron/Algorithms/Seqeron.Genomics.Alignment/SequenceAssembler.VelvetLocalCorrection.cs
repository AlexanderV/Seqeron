using static Seqeron.Genomics.Alignment.SequenceAssembler.VelvetGraph;

namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    /// <summary>
    /// Velvet 1.2.10 <c>locallyCorrectedGraph.c</c> on the explicit graph: <c>correctGraphLocally(start)</c>, the local Tour Bus that <c>shortReadPairs.c</c> (Pebble,
    /// <c>expandLongNode</c>) runs inside the node area it has marked. A marked node has status 1; the routine never changes the graph structure, it only
    /// <i>handicaps</i> nodes (<c>handicapNode</c>: status 10 / -10) that are dead ends of the marked area (<c>clipTipsVeryHardLocally</c>, unique nodes excepted) or that lie on the slow
    /// branch of a bubble (<c>cleanUpRedundancy_local</c>), so that the Pebble walk ignores them. Differences from the global Tour Bus (all in the C text): no ticket lists (the
    /// arcs are walked directly, destinations of status other than 1 are skipped, the walk stops when the node itself was handicapped), no <c>status == 1</c> / visited test in
    /// <c>tourBusArc_local</c>, <c>compareSequences</c> without the <c>WORDLENGTH - length</c> test. The marked-area bookkeeping (<c>markInterestingNodes</c>, scaffold connections) belongs to the Pebble module and is the caller's.
    /// </summary>
    internal sealed class VelvetLocalCorrection
    {
        private readonly VelvetGraph _graph;
        private readonly int _n;
        private readonly int _wordLength;
        private readonly int _maxReadLength;
        private readonly int _maxNodeLength;
        private readonly double _maxDivergence;
        private readonly int _maxGaps;
        private readonly double[] _times;
        private readonly Node?[] _previous;
        private readonly VelvetFibHeap.Entry?[] _dheapNodes;
        private readonly VelvetFibHeap _dheap = new();
        private readonly int[,] _fmatrix;
        private Marker? _fastPath, _slowPath;
        private IReadOnlyList<Node> _marked = Array.Empty<Node>();

        /// <summary><c>prepareGraphForLocalCorrections</c> with <c>setLocalMaxReadLength</c> / <c>setLocalMaxGaps</c> / <c>setLocalMaxDivergence</c>.</summary>
        public VelvetLocalCorrection(VelvetGraph graph, int maxReadLength = 100, double maxDivergence = 0.2, int maxGaps = 3)
        {
            _graph = graph;
            _n = graph.NodeCount;
            _wordLength = graph.WordLength;
            _maxReadLength = maxReadLength;
            _maxNodeLength = 2 * maxReadLength;
            _maxDivergence = maxDivergence;
            _maxGaps = maxGaps;
            _times = new double[2 * _n + 1];
            Array.Fill(_times, -1.0);
            _previous = new Node?[2 * _n + 1];
            _dheapNodes = new VelvetFibHeap.Entry?[2 * _n + 1];
            _fmatrix = new int[maxReadLength + 1, maxReadLength + 1];
        }

        private int Ix(Node node) => node.Id + _n;

        private double GetTime(Node node) => _times[Ix(node)];

        private Node? GetPrevious(Node node) => _previous[Ix(node)];

        /// <summary><c>handicapNode</c> (shortReadPairs.c).</summary>
        private static void Handicap(Node node) => node.Status = node.Status > 0 ? 10 : -10;

        /// <summary><c>correctGraphLocally(start)</c> over the marked node list (nodes of status 1).</summary>
        public void CorrectGraphLocally(Node start, IReadOnlyList<Node> markedNodes)
        {
            _marked = markedNodes;
            ClipTipsVeryHardLocally();
            foreach (var node in _marked)
            {
                int index = Ix(node);
                _times[index] = -1;
                _dheapNodes[index] = null;
                _previous[index] = null;
            }

            TourBusLocal(start);
        }

        private static bool IsLocalDeadEnd(Node node)
        {
            for (var arc = node.FirstArc; arc != null; arc = arc.Next)
            {
                if (arc.Destination.Status == 1)
                    return false;
            }

            return true;
        }

        private static bool IsLocalTwinDeadEnd(Node node)
        {
            for (var arc = node.Twin.FirstArc; arc != null; arc = arc.Next)
            {
                if (arc.Destination.Twin.Status == 1)
                    return false;
            }

            return true;
        }

        private void ClipTipsVeryHardLocally()
        {
            bool modified = true;
            while (modified)
            {
                modified = false;
                foreach (var current in _marked)
                {
                    if (current.Status != 1 || current.Unique)
                        continue;
                    if (IsLocalDeadEnd(current) || IsLocalTwinDeadEnd(current))
                    {
                        Handicap(current);
                        modified = true;
                    }
                }
            }
        }

        private void TourBusLocal(Node startingPoint)
        {
            Node? currentNode = startingPoint;
            int nodeId = Ix(startingPoint);
            _times[nodeId] = 0;
            _previous[nodeId] = currentNode;
            while (currentNode != null)
            {
                _dheapNodes[Ix(currentNode)] = null;
                TourBusNodeLocal(currentNode);
                currentNode = RemoveNextNodeFromDHeap();
            }
        }

        private Node? RemoveNextNodeFromDHeap()
        {
            int data;
            while ((data = _dheap.ExtractMin()) >= 0)
            {
                var node = _graph.GetNode(data - _n);
                if (node != null)
                    return node;
            }

            return null;
        }

        private void TourBusNodeLocal(Node node)
        {
            double nodeTime = GetTime(node);
            for (var arc = node.FirstArc; arc != null; arc = arc.Next)
            {
                if (arc.Destination.Status != 1)
                    continue;
                TourBusArcLocal(node, arc, nodeTime);
                if (node.Status != 1)
                    break;
            }
        }

        private void TourBusArcLocal(Node origin, Arc arc, double originTime)
        {
            var destination = arc.Destination;
            int nodeIndex = Ix(destination);
            var oldPrevious = _previous[nodeIndex];
            if (oldPrevious == origin)
                return;

            double arcTime = (double)origin.Length / (double)arc.Multiplicity;
            double totalTime = originTime + arcTime;
            double destinationTime = _times[nodeIndex];

            if (destinationTime == -1)
            {
                _times[nodeIndex] = totalTime;
                _dheapNodes[nodeIndex] = _dheap.Insert(totalTime, nodeIndex);
                _previous[nodeIndex] = origin;
            }
            else if (destinationTime > totalTime)
            {
                if (_dheapNodes[nodeIndex] == null)
                    return;
                _times[nodeIndex] = totalTime;
                _dheap.ReplaceKey(_dheapNodes[nodeIndex]!, totalTime);
                _previous[nodeIndex] = origin;
                ComparePathsLocal(destination, oldPrevious!);
            }
            else
                ComparePathsLocal(destination, origin);
        }

        private bool IsPreviousToNode(Node? candidate, Node chainEnd)
        {
            Node? currentNode = chainEnd;
            Node? previousNode = null;
            double targetTime = GetTime(chainEnd);
            while (true)
            {
                if (currentNode == candidate)
                    return true;
                if (currentNode == previousNode || currentNode == null)
                    return false;
                if (GetTime(currentNode) != targetTime)
                    return false;
                previousNode = currentNode;
                currentNode = GetPrevious(currentNode);
            }
        }

        private void DestroyPaths()
        {
            while (_slowPath != null)
            {
                var marker = _slowPath;
                _slowPath = GetNextInSequence(marker);
                DestroyPassageMarker(marker);
            }

            while (_fastPath != null)
            {
                var marker = _fastPath;
                _fastPath = GetNextInSequence(marker);
                DestroyPassageMarker(marker);
            }
        }

        private void ComparePathsLocal(Node destination, Node origin)
        {
            int slowLength = 0, fastLength = 0;
            Node? fastNode = destination, slowNode = origin;
            while (fastNode != slowNode)
            {
                if (fastNode == null || slowNode == null)
                    return;
                if (GetTime(fastNode) > GetTime(slowNode))
                {
                    fastLength++;
                    fastNode = GetPrevious(fastNode);
                }
                else if (GetTime(fastNode) < GetTime(slowNode))
                {
                    slowLength++;
                    slowNode = GetPrevious(slowNode);
                }
                else if (IsPreviousToNode(slowNode, fastNode))
                {
                    while (fastNode != slowNode)
                    {
                        if (fastNode == null)
                            return;
                        fastLength++;
                        fastNode = GetPrevious(fastNode);
                    }
                }
                else if (IsPreviousToNode(fastNode, slowNode))
                {
                    while (slowNode != fastNode)
                    {
                        if (slowNode == null)
                            return;
                        slowLength++;
                        slowNode = GetPrevious(slowNode);
                    }
                }
                else
                {
                    fastLength++;
                    fastNode = GetPrevious(fastNode);
                    slowLength++;
                    slowNode = GetPrevious(slowNode);
                }

                if (slowLength > _maxNodeLength || fastLength > _maxNodeLength)
                    return;
            }

            if (fastLength == 0)
                return;

            _fastPath = AddUncertainPassageMarker(1, destination);
            SetMarkerStatus(_fastPath, true);
            for (int i = 0; i < fastLength; i++)
            {
                var prior = GetPrevious(_fastPath.Node!);
                if (prior == null)
                {
                    DestroyPaths();
                    return;
                }

                var marker = AddUncertainPassageMarker(1, prior);
                SetMarkerStatus(marker, true);
                ConnectPassageMarkers(marker, _fastPath);
                _fastPath = marker;
            }

            _slowPath = AddUncertainPassageMarker(2, destination);
            SetMarkerStatus(_slowPath, true);
            var m = AddUncertainPassageMarker(2, origin);
            SetMarkerStatus(m, true);
            ConnectPassageMarkers(m, _slowPath);
            _slowPath = m;
            for (int i = 0; i < slowLength; i++)
            {
                var prior = GetPrevious(_slowPath.Node!);
                if (prior == null)
                {
                    DestroyPaths();
                    return;
                }

                var marker = AddUncertainPassageMarker(2, prior);
                SetMarkerStatus(marker, true);
                ConnectPassageMarkers(marker, _slowPath);
                _slowPath = marker;
            }

            if (!ExtractSequence(_fastPath, out string fastSequence) || !ExtractSequence(_slowPath, out string slowSequence))
            {
                DestroyPaths();
                return;
            }

            if (CompareSequences(fastSequence, slowSequence))
            {
                // cleanUpRedundancy_local: the slow branch is handicapped, nothing is merged
                for (var current = GetNextInSequence(_slowPath); current != null && !IsTerminal(current); current = GetNextInSequence(current))
                    Handicap(current.Node!);
                DestroyPaths();
                return;
            }

            DestroyPaths();
        }

        private bool ExtractSequence(Marker path, out string sequence)
        {
            sequence = "";
            long seqLength = 0;
            for (var marker = GetNextInSequence(path); marker != null && !IsTerminal(marker); marker = GetNextInSequence(marker))
                seqLength += marker.Node!.Length;
            if (seqLength > _maxReadLength)
                return false;
            var sb = new System.Text.StringBuilder();
            for (var marker = GetNextInSequence(path); marker != null && !IsTerminal(marker); marker = GetNextInSequence(marker))
                sb.Append(marker.Node!.Descriptor);
            sequence = sb.ToString();
            return true;
        }

        private bool CompareSequences(string sequence1, string sequence2)
        {
            int length1 = sequence1.Length, length2 = sequence2.Length;
            if (length1 == 0 || length2 == 0)
                return false;
            long maxLength = Math.Max(length1, length2);
            if ((length1 < _wordLength || length2 < _wordLength) && (maxLength - length1 > _maxGaps || maxLength - length2 > _maxGaps))
                return false;

            for (int i = 0; i <= length1; i++)
                _fmatrix[i, 0] = 0;
            for (int j = 0; j <= length2; j++)
                _fmatrix[0, j] = 0;
            for (int i = 1; i <= length1; i++)
            {
                for (int j = 1; j <= length2; j++)
                {
                    int choice1 = _fmatrix[i - 1, j - 1] + (sequence1[i - 1] == sequence2[j - 1] ? 1 : 0);
                    _fmatrix[i, j] = Math.Max(choice1, Math.Max(_fmatrix[i - 1, j], _fmatrix[i, j - 1]));
                }
            }

            double maxScore = _fmatrix[length1, length2];
            if (maxScore < maxLength - _maxGaps)
                return false;
            return !(1 - maxScore / maxLength > _maxDivergence);
        }
    }
}
