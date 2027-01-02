using static Seqeron.Genomics.Alignment.SequenceAssembler.VelvetGraph;

namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    // Helpers common to correctedGraph.c (VelvetCorrectedGraph) and the local correction (VelvetLocalCorrection).

    /// <summary>The next node of the Tour Bus heap that still exists (heap data = node id + <paramref name="nodeCount"/>), or null.</summary>
    private static VelvetGraph.Node? RemoveNextVelvetNode(VelvetFibHeap heap, VelvetGraph graph, int nodeCount)
    {
        int data;
        while ((data = heap.ExtractMin()) >= 0)
        {
            var node = graph.GetNode(data - nodeCount);
            if (node != null)
                return node;
        }

        return null;
    }

    /// <summary>Destroys the passage markers of a comparison path and clears the reference to it.</summary>
    private static void DestroyVelvetPath(ref VelvetGraph.Marker? path)
    {
        while (path != null)
        {
            var marker = path;
            path = VelvetGraph.GetNextInSequence(marker);
            VelvetGraph.DestroyPassageMarker(marker);
        }
    }

    /// <summary><c>extractSequence</c>: the nodes after the path start and before the terminal marker (the join node is not compared); false above <paramref name="maxReadLength"/>.</summary>
    private static bool TryExtractVelvetSequence(VelvetGraph.Marker path, long maxReadLength, out string sequence)
    {
        sequence = "";
        long seqLength = 0;
        for (var marker = VelvetGraph.GetNextInSequence(path); marker != null && !VelvetGraph.IsTerminal(marker); marker = VelvetGraph.GetNextInSequence(marker))
            seqLength += marker.Node!.Length;
        if (seqLength > maxReadLength)
            return false;
        var sb = new System.Text.StringBuilder();
        for (var marker = VelvetGraph.GetNextInSequence(path); marker != null && !VelvetGraph.IsTerminal(marker); marker = VelvetGraph.GetNextInSequence(marker))
            sb.Append(marker.Node!.Descriptor);
        sequence = sb.ToString();
        return true;
    }

    /// <summary>
    /// Velvet 1.2.10 <c>correctedGraph.c</c> on the explicit node / arc graph <see cref="VelvetGraph"/>: <c>correctGraph</c> (Tour Bus + <c>concatenateGraph</c> +
    /// <c>clipTipsHard</c>) as a function-by-function port. Every function keeps Velvet's name in its summary. The C globals are the fields
    /// (<c>times</c>, <c>previous</c>, <c>dheapNodes</c>, <c>dheap</c>, <c>activeNode</c>, <c>startingNode</c>, <c>fastPath</c> / <c>slowPath</c>, the
    /// two mappings, <c>ticketLists</c> / <c>ticketHead</c> / <c>done</c> / <c>progressStatus</c>). The sorted ticket lists of
    /// <c>initializeTodoLists</c> are real linked lists, merged by <c>concatenateTodoLists</c> exactly as in C. The two path markers
    /// of <c>comparePaths</c> are real two-orientation passage markers, so the marker moves of <c>remapBackOfNodeMarkersOntoNeighbour</c>,
    /// <c>foldSymmetricalNode</c> and <c>concatenateNodesAndVaccinate</c> act on the same structures as in Velvet. Read markers
    /// and read starts are modelled when the graph tracks them (<c>ReadStartsActivated</c>, F730-F731); long-read markers sit on the node lists like the others (R10-WP16, builder <c>longReadStart</c>); not modelled: reference sequences (<c>pathContainsReference</c> is false).
    /// </summary>
    internal sealed class VelvetCorrectedGraph
    {
        private sealed class Ticket
        {
            public Ticket? Next;
            public int IdA;
        }

        private readonly VelvetGraph _graph;
        private readonly int _n;
        private readonly int _wordLength;
        private readonly int _maxReadLength;
        private readonly long _maxNodeLength;
        private readonly double _maxDivergence;
        private readonly int _maxGaps;

        private readonly double[] _times;
        private readonly Node?[] _previous;
        private readonly VelvetFibHeap.Entry?[] _dheapNodes;
        private readonly VelvetFibHeap _dheap = new();
        private string _fastSequence = "", _slowSequence = "";
        private Node? _activeNode, _startingNode;
        private Marker? _fastPath, _slowPath;
        private int[] _eligibleStartingPoints = Array.Empty<int>();
        private int _startCounter;
        private readonly int[,] _fmatrix;
        private readonly long[] _slowToFast, _fastToSlow;
        private readonly Ticket?[] _ticketLists;
        private int _todo;
        private Ticket? _done;
        private readonly bool[] _progressStatus;

        /// <summary>Number of bubbles merged (calls of <c>cleanUpRedundancy</c>).</summary>
        public int Merges { get; private set; }

        /// <summary>How often each remap operation ran (diagnostics and corpus statistics).</summary>
        public Dictionary<string, int> Stats { get; } = new();

        private void Stat(string name) => Stats[name] = Stats.GetValueOrDefault(name) + 1;

        /// <summary>Event log of the merge decisions (diagnostics).</summary>
        public List<string> Trace { get; } = new();

        public VelvetCorrectedGraph(VelvetGraph graph, int maxReadLength = 100, double maxDivergence = 0.2, int maxGaps = 3)
        {
            _graph = graph;
            _n = graph.NodeCount;
            _wordLength = graph.WordLength;
            _maxReadLength = maxReadLength;
            _maxNodeLength = 2L * maxReadLength;
            _maxDivergence = maxDivergence;
            _maxGaps = maxGaps;
            int size = 2 * _n + 1;
            _times = new double[size];
            Array.Fill(_times, -1.0);
            _previous = new Node?[size];
            _dheapNodes = new VelvetFibHeap.Entry?[size];
            _ticketLists = new Ticket?[size];
            _progressStatus = new bool[size];
            int compared = graph.ComparedSequenceBound(maxReadLength);
            _slowToFast = new long[compared + 2];
            _fastToSlow = new long[compared + 2];
            _fmatrix = new int[compared + 1, compared + 1];
        }

        private int Ix(Node node) => node.Id + _n;

        private double GetNodeTime(Node node) => _times[Ix(node)];

        private void SetNodeTime(Node node, double time) => _times[Ix(node)] = time;

        private Node? GetNodePrevious(Node node) => _previous[Ix(node)];

        /// <summary><c>setNodePrevious(previousNode, node)</c>.</summary>
        private void SetNodePrevious(Node? previousNode, Node node) => _previous[Ix(node)] = previousNode;

        /// <summary><c>correctGraph</c>: Tour Bus, <c>concatenateGraph</c>, <c>clipTipsHard</c> (<paramref name="conserveLong"/> has no markers to look at).</summary>
        public void CorrectGraph(bool clipTips = true)
        {
            RunTourBus();
            _graph.ConcatenateGraph(RenumberOnConcatenate);
            if (clipTips)
                ClipTipsHard();
        }

        /// <summary>The loop of <c>correctGraph</c> between <c>resetNodeStatus</c> and <c>concatenateGraph</c>.</summary>
        public void RunTourBus()
        {
            foreach (var node in _graph.LiveNodes())
            {
                node.Status = 0;
                node.Twin.Status = 0;
            }

            DetermineEligibleStartingPoints();
            InitializeTodoLists();
            while ((_startingNode = NextStartingPoint()) != null)
            {
                TourBus(_startingNode);
                UpdateNodeStatus(_startingNode!);
            }
        }

        // ------------------------------------------------------------------------------------------- starting points

        private void DetermineEligibleStartingPoints()
        {
            var heap = new VelvetFibHeap();
            for (int index = 1; index <= _n; index++)
            {
                var node = _graph.GetNode(index);
                if (node == null)
                    continue;
                heap.Insert(-MaxMultiplicity(node), Ix(node));
                var twin = node.Twin;
                heap.Insert(-MaxMultiplicity(twin), Ix(twin));
            }

            var list = new List<int>();
            int data;
            while ((data = heap.ExtractMin()) >= 0)
                list.Add(data - _n);
            _eligibleStartingPoints = list.ToArray();
        }

        private static long MaxMultiplicity(Node node)
        {
            long max = 0;
            for (var arc = node.FirstArc; arc != null; arc = arc.Next)
            {
                if (arc.Multiplicity > max)
                    max = arc.Multiplicity;
            }

            return max;
        }

        private Node? NextStartingPoint()
        {
            Node? result = null;
            while (result == null || result.Status > 0)
            {
                if (_startCounter >= _n * 2)
                    return null;
                result = _graph.GetNode(_eligibleStartingPoints[_startCounter++]);
            }

            return result;
        }

        private static void UpdateNodeStatus(Node node)
        {
            var heap = new SortedDictionary<int, Node>();
            var current = node;
            current.Status = 1;
            current.Twin.Status = 1;
            while (current != null)
            {
                for (var arc = current.FirstArc; arc != null; arc = arc.Next)
                {
                    var destination = arc.Destination;
                    if (destination.Status > 1)
                    {
                        destination.Status = 1;
                        destination.Twin.Status = 1;
                        heap[destination.Id] = destination;
                    }
                }

                current = null;
                if (heap.Count > 0)
                {
                    var first = heap.First();
                    heap.Remove(first.Key);
                    current = first.Value;
                }
            }
        }

        // ------------------------------------------------------------------------------------------- ticket lists

        private void InitializeTodoLists()
        {
            for (int index = -_n; index <= _n; index++)
            {
                var node = _graph.GetNode(index);
                if (node == null)
                    continue;
                ref Ticket? currentList = ref _ticketLists[index + _n];
                currentList = null;
                for (var arc = node.FirstArc; arc != null; arc = arc.Next)
                {
                    var destination = arc.Destination;
                    if (destination == node)
                        continue;
                    var tkt = new Ticket { IdA = destination.Id };
                    var currentTicket = currentList;
                    if (currentTicket == null || currentTicket.IdA > tkt.IdA)
                    {
                        tkt.Next = currentTicket;
                        currentList = tkt;
                        continue;
                    }

                    while (currentTicket.Next != null && currentTicket.Next.IdA < tkt.IdA)
                        currentTicket = currentTicket.Next;
                    var tmp = currentTicket.Next;
                    currentTicket.Next = tkt;
                    tkt.Next = tmp;
                }
            }
        }

        private void ConcatenateCommonTodoLists(Node nodeA, Node nodeB)
        {
            Stat("ticket_merge_common");
            ref Ticket? listA = ref _ticketLists[Ix(nodeA)];
            ref Ticket? listB = ref _ticketLists[Ix(nodeB)];
            Ticket? head = null, tail = null, tmp;
            int targetId = nodeA.Id;

            if (listB == null)
                return;
            if (listA == null)
            {
                listA = listB;
                listB = null;
                return;
            }

            while (listA != null && listB != null)
            {
                int idA = listA.IdA, idB = listB.IdA;
                int indexA = idA + _n, indexB = idB + _n;
                if (_previous[indexA] == nodeA)
                {
                    listA = listA.Next;
                    continue;
                }

                if (idB == targetId || _previous[indexB] == nodeA)
                {
                    listB = listB.Next;
                    continue;
                }

                if (idA > idB)
                {
                    tmp = listB;
                    listB = listB.Next;
                }
                else if (idA < idB)
                {
                    tmp = listA;
                    listA = listA.Next;
                }
                else
                {
                    listB = listB.Next;
                    tmp = listA;
                    listA = listA.Next;
                }

                if (tail == null)
                {
                    tail = tmp;
                    head = tail;
                }
                else
                {
                    tail.Next = tmp;
                    tail = tail.Next;
                }
            }

            while (listA != null)
            {
                int indexA = listA.IdA + _n;
                if (_previous[indexA] == nodeA)
                    listA = listA.Next;
                else if (tail != null)
                {
                    tail.Next = listA;
                    listA = listA.Next;
                    tail = tail.Next;
                }
                else
                {
                    head = listA;
                    listA = listA.Next;
                    tail = head;
                }
            }

            while (listB != null)
            {
                int idB = listB.IdA;
                int indexB = idB + _n;
                if (idB == targetId || _previous[indexB] == nodeA)
                    listB = listB.Next;
                else if (tail != null)
                {
                    tail.Next = listB;
                    listB = listB.Next;
                    tail = tail.Next;
                }
                else
                {
                    head = listB;
                    listB = listB.Next;
                    tail = head;
                }
            }

            if (tail != null)
                tail.Next = null;
            listA = head;
            listB = null;
        }

        private void ConcatenateTodoListIntoActive(Node nodeB)
        {
            Stat("ticket_merge_active");
            ref Ticket? listB = ref _ticketLists[Ix(nodeB)];
            ref Ticket? todo = ref _ticketLists[_todo];
            Ticket? head = null, tail = null, tmp;
            int activeId = _activeNode!.Id;

            if (listB == null)
                return;
            if (todo == null)
            {
                todo = listB;
                listB = null;
                return;
            }

            while (todo != null && listB != null)
            {
                int idA = todo.IdA, idB = listB.IdA;
                int indexA = idA + _n, indexB = idB + _n;
                if (_previous[indexA] == _activeNode || _progressStatus[indexA])
                {
                    todo = todo.Next;
                    continue;
                }

                if (idB == activeId || _previous[indexB] == _activeNode || _progressStatus[indexB])
                {
                    listB = listB.Next;
                    continue;
                }

                if (idA > idB)
                {
                    tmp = listB;
                    listB = listB.Next;
                }
                else if (idA < idB)
                {
                    tmp = todo;
                    todo = todo.Next;
                }
                else
                {
                    listB = listB.Next;
                    tmp = todo;
                    todo = todo.Next;
                }

                if (tail == null)
                {
                    tail = tmp;
                    head = tail;
                }
                else
                {
                    tail.Next = tmp;
                    tail = tmp;
                }
            }

            while (todo != null)
            {
                int indexA = todo.IdA + _n;
                if (_previous[indexA] == _activeNode || _progressStatus[indexA])
                    todo = todo.Next;
                else if (tail != null)
                {
                    tail.Next = todo;
                    todo = todo.Next;
                    tail = tail.Next;
                }
                else
                {
                    head = todo;
                    todo = todo.Next;
                    tail = head;
                }
            }

            while (listB != null)
            {
                int idB = listB.IdA;
                int indexB = idB + _n;
                if (idB == activeId || _previous[indexB] == _activeNode || _progressStatus[indexB])
                    listB = listB.Next;
                else if (tail != null)
                {
                    tail.Next = listB;
                    listB = listB.Next;
                    tail = tail.Next;
                }
                else
                {
                    head = listB;
                    listB = listB.Next;
                    tail = head;
                }
            }

            if (tail != null)
                tail.Next = null;
            todo = head;
            listB = null;
        }

        private void ConcatenateTodoLists(Node nodeA, Node nodeB)
        {
            if (nodeA == _activeNode)
                ConcatenateTodoListIntoActive(nodeB);
            else
                ConcatenateCommonTodoLists(nodeA, nodeB);
        }

        private int NextTodoTicket()
        {
            while (_ticketLists[_todo] != null)
            {
                var tkt = _ticketLists[_todo]!;
                _ticketLists[_todo] = tkt.Next;
                int index = tkt.IdA + _n;
                if (_previous[index] == _activeNode)
                    continue;
                _progressStatus[index] = true;
                tkt.Next = _done;
                _done = tkt;
                return tkt.IdA;
            }

            return 0;
        }

        private void FreeDoneTickets()
        {
            while (_done != null)
            {
                var tkt = _done;
                _done = tkt.Next;
                _progressStatus[tkt.IdA + _n] = false;
            }
        }

        private void SetActive(Node node)
        {
            _activeNode = node;
            _todo = Ix(node);
        }

        // ------------------------------------------------------------------------------------------------ Dijkstra

        private bool IsPreviousToNode(Node? candidate, Node chainEnd)
        {
            Node? currentNode = chainEnd;
            Node? previousNode = null;
            double targetTime = GetNodeTime(chainEnd);
            while (true)
            {
                if (currentNode == candidate)
                    return true;
                if (currentNode == previousNode || currentNode == null)
                    return false;
                if (GetNodeTime(currentNode) != targetTime)
                    return false;
                previousNode = currentNode;
                currentNode = GetNodePrevious(currentNode);
            }
        }

        private void TourBus(Node startingPoint)
        {
            Node? currentNode = startingPoint;
            int nodeId = startingPoint.Id + _n;
            _times[nodeId] = 0;
            _previous[nodeId] = currentNode;
            while (currentNode != null)
            {
                _dheapNodes[Ix(currentNode)] = null;
                TourBusNode(currentNode);
                currentNode = RemoveNextVelvetNode(_dheap, _graph, _n);
            }
        }

        private void TourBusNode(Node node)
        {
            double nodeTime = GetNodeTime(node);
            Trace.Add($"visit {node.Id} t={nodeTime.ToString("G12", System.Globalization.CultureInfo.InvariantCulture)} tickets={TicketText(_ticketLists[Ix(node)])}");
            node.Status = 2;
            SetActive(node);
            _done = null;
            int id;
            while ((id = NextTodoTicket()) != 0)
            {
                var destination = _graph.GetNode(id);
                if (destination == null)
                    continue;
                var arc = GetArcBetweenNodes(_activeNode!, destination);
                if (arc == null)
                    continue;
                TourBusArc(_activeNode!, arc, nodeTime);
            }

            FreeDoneTickets();
        }

        private void TourBusArc(Node origin, Arc arc, double originTime)
        {
            var destination = arc.Destination;
            int nodeIndex = Ix(destination);
            var oldPrevious = _previous[nodeIndex];
            if (oldPrevious == origin || destination.Status == 1)
                return;

            double arcTime = (double)origin.Length / (double)arc.Multiplicity;
            double totalTime = originTime + arcTime;
            double destinationTime = _times[nodeIndex];

            if (destinationTime == -1)
            {
                SetNodeTime(destination, totalTime);
                _dheapNodes[nodeIndex] = _dheap.Insert(totalTime, nodeIndex);
                _previous[nodeIndex] = origin;
            }
            else if (destinationTime > totalTime)
            {
                if (_dheapNodes[nodeIndex] == null)
                    return;
                SetNodeTime(destination, totalTime);
                _dheap.ReplaceKey(_dheapNodes[nodeIndex]!, totalTime);
                _previous[nodeIndex] = origin;
                ComparePaths(destination, oldPrevious!);
            }
            else
            {
                if (destinationTime == GetNodeTime(origin) && IsPreviousToNode(destination, origin))
                    return;
                ComparePaths(destination, origin);
            }
        }

        // ------------------------------------------------------------------------------------------------ paths

        private void DestroyPaths()
        {
            DestroyVelvetPath(ref _slowPath);
            DestroyVelvetPath(ref _fastPath);
        }

        /// <summary>
        /// <c>pathContainsReference</c>: another marker on an inner node of the path (neither the first nor the terminal one) is of a reference sequence; the two path markers (sequence
        /// ids 1 and 2) are on the nodes as well and count, as in C, when those ids are references.
        /// </summary>
        private bool PathContainsReference(Marker path)
        {
            for (var marker = GetNextInSequence(path); marker != null && !IsTerminal(marker); marker = GetNextInSequence(marker))
            {
                for (var marker2 = marker.Node!.Marker; marker2 != null; marker2 = marker2.NextInNode)
                {
                    if (marker2 != marker && _graph.IsReference(marker2.SequenceId))
                        return true;
                }
            }

            return false;
        }

        private void ComparePaths(Node destination, Node origin)
        {
            int slowLength = 0, fastLength = 0;
            Node? fastNode = destination, slowNode = origin;

            while (fastNode != slowNode)
            {
                if (fastNode == null || slowNode == null)
                    return;
                if (GetNodeTime(fastNode) > GetNodeTime(slowNode))
                {
                    fastLength++;
                    fastNode = GetNodePrevious(fastNode);
                }
                else if (GetNodeTime(fastNode) < GetNodeTime(slowNode))
                {
                    slowLength++;
                    slowNode = GetNodePrevious(slowNode);
                }
                else if (IsPreviousToNode(slowNode, fastNode))
                {
                    while (fastNode != slowNode)
                    {
                        if (fastNode == null)
                            return;
                        fastLength++;
                        fastNode = GetNodePrevious(fastNode);
                    }
                }
                else if (IsPreviousToNode(fastNode, slowNode))
                {
                    while (slowNode != fastNode)
                    {
                        if (slowNode == null)
                            return;
                        slowLength++;
                        slowNode = GetNodePrevious(slowNode);
                    }
                }
                else
                {
                    fastLength++;
                    fastNode = GetNodePrevious(fastNode);
                    slowLength++;
                    slowNode = GetNodePrevious(slowNode);
                }

                if (slowLength > _maxNodeLength || fastLength > _maxNodeLength)
                    return;
            }

            if (fastLength == 0)
                return;

            // Backtracking to record actual paths
            _fastPath = AddUncertainPassageMarker(1, destination);
            SetMarkerStatus(_fastPath, true);
            for (int i = 0; i < fastLength; i++)
            {
                var prior = GetNodePrevious(_fastPath.Node!);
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
                var prior = GetNodePrevious(_slowPath.Node!);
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

            // Avoid merging parallel Reference sequences
            if (PathContainsReference(_fastPath) && PathContainsReference(_slowPath))
            {
                DestroyPaths();
                return;
            }

            if (!TryExtractVelvetSequence(_fastPath, _maxReadLength, out _fastSequence) || !TryExtractVelvetSequence(_slowPath, _maxReadLength, out _slowSequence))
            {
                DestroyPaths();
                return;
            }

            if (CompareSequences(_fastSequence, _slowSequence))
            {
                CleanUpRedundancy();
                return;
            }

            DestroyPaths();
        }

        private bool CompareSequences(string sequence1, string sequence2)
        {
            int length1 = sequence1.Length, length2 = sequence2.Length;
            if (length1 == 0 || length2 == 0)
                return false;
            long maxLength = Math.Max(length1, length2);
            if (length1 < _wordLength || length2 < _wordLength)
            {
                if (maxLength - length1 > _maxGaps || maxLength - length2 > _maxGaps)
                    return false;
                if (_wordLength - length1 > _maxGaps || _wordLength - length2 > _maxGaps)
                    return false;
            }

            for (int i = 0; i <= length1; i++)
                _fmatrix[i, 0] = 0;
            for (int j = 0; j <= length2; j++)
                _fmatrix[0, j] = 0;
            for (int i = 1; i <= length1; i++)
            {
                for (int j = 1; j <= length2; j++)
                {
                    int choice1 = _fmatrix[i - 1, j - 1] + (sequence1[i - 1] == sequence2[j - 1] ? 1 : 0);
                    int choice2 = _fmatrix[i - 1, j];
                    int choice3 = _fmatrix[i, j - 1];
                    _fmatrix[i, j] = Math.Max(choice1, Math.Max(choice2, choice3));
                }
            }

            double maxScore = _fmatrix[length1, length2];
            if (maxScore < maxLength - _maxGaps)
                return false;
            if (1 - maxScore / maxLength > _maxDivergence)
                return false;
            return true;
        }

        private void MapSlowOntoFast()
        {
            int slowIndex = _slowSequence.Length;
            int fastIndex = _fastSequence.Length;
            if (slowIndex == 0)
            {
                _slowToFast[0] = fastIndex;
                while (fastIndex >= 0)
                    _fastToSlow[fastIndex--] = 0;
                return;
            }

            if (fastIndex == 0)
            {
                while (slowIndex >= 0)
                    _slowToFast[slowIndex--] = 0;
                _fastToSlow[0] = slowIndex;
                return;
            }

            while (slowIndex > 0 && fastIndex > 0)
            {
                int sim = _fastSequence[fastIndex - 1] == _slowSequence[slowIndex - 1] ? 1 : 0;
                if (_fmatrix[fastIndex, slowIndex] == _fmatrix[fastIndex - 1, slowIndex - 1] + sim)
                {
                    _fastToSlow[--fastIndex] = --slowIndex;
                    _slowToFast[slowIndex] = fastIndex;
                }
                else if (_fmatrix[fastIndex, slowIndex] == _fmatrix[fastIndex - 1, slowIndex])
                    _fastToSlow[--fastIndex] = slowIndex - 1;
                else if (_fmatrix[fastIndex, slowIndex] == _fmatrix[fastIndex, slowIndex - 1])
                    _slowToFast[--slowIndex] = fastIndex - 1;
                else
                    throw new InvalidOperationException("Velvet mapSlowOntoFast: inconsistent matrix");
            }

            while (slowIndex > 0)
                _slowToFast[--slowIndex] = -1;
            while (fastIndex > 0)
                _fastToSlow[--fastIndex] = -1;
            _slowToFast[_slowSequence.Length] = _fastSequence.Length;
            _fastToSlow[_fastSequence.Length] = _slowSequence.Length;
        }

        /// <summary>
        /// What the real velvetg 1.2.10 reads at <c>slowToFastMapping[-1]</c>: the glibc chunk-size field of the <c>calloc(MAXREADLENGTH + 1, sizeof(Coordinate))</c> array (Coordinate is 8 bytes):
        /// the request rounded up with the 8-byte header to a multiple of 16 (at least 32), plus the PREV_INUSE bit (the array follows a live allocation); 817 for the default 100.
        /// </summary>
        internal static long MappingArrayChunkHeader(int maxReadLength)
        {
            long request = 8L * (maxReadLength + 1);
            long chunk = Math.Max(32, (request + 8 + 15) & ~15L);
            if (chunk >= 128 * 1024)
                return ((chunk + 8 + 4095) & ~4095L) | 2;   // glibc mmap threshold: a page-rounded mapping with the IS_MMAPPED bit
            return chunk | 1;
        }

        private static long At(long[] map, long index) => index >= 0 && index < map.Length ? map[index] : 0;

        private long MapDistancesOntoPaths()
        {
            long totalDistance = 0;
            var marker = _slowPath!;
            while (!IsTerminal(marker))
            {
                marker = GetNextInSequence(marker)!;
                marker.Start = totalDistance;
                totalDistance += marker.Node!.Length;
                SetFinish(marker, totalDistance);
            }

            totalDistance = 0;
            marker = _fastPath!;
            while (!IsTerminal(marker))
            {
                marker = GetNextInSequence(marker)!;
                marker.Start = totalDistance;
                totalDistance += marker.Node!.Length;
                SetFinish(marker, totalDistance);
            }

            return totalDistance;
        }

        private static bool MarkerLeadsToNode(Marker? marker, Node node)
        {
            for (var current = marker; current != null; current = GetNextInSequence(current))
            {
                if (current.Node == node)
                    return true;
            }

            return false;
        }

        // ------------------------------------------------------------------------------------- cleanUpRedundancy

        private void CleanUpRedundancy()
        {
            Merges++;
            Trace.Add($"merge fast={FastPathText()} slow={SlowPathText()}");
            var slowMarker = GetNextInSequence(_slowPath);
            var fastMarker = GetNextInSequence(_fastPath);
            long fastConstraint = 0, slowConstraint = 0;

            MapSlowOntoFast();
            long finalLength = MapDistancesOntoPaths();

            while (slowMarker != null && fastMarker != null)
            {
                long slowLength, fastLength;
                if (IsTerminal(slowMarker))
                    slowLength = finalLength;
                else
                {
                    // Published text: `finish != 0` guard. The packaged velvetg 1.2.10 binary has no guard: a slow node that is empty at the front (finish 0, e.g. beside the A^k
                    // self-loop node after an earlier merge emptied it) reads the malloc header just before the array. Opt-in emulation (F1190, F1068).
                    if (GetFinish(slowMarker) != 0)
                        slowLength = At(_slowToFast, GetFinish(slowMarker) - 1);
                    else
                        slowLength = _graph.EmulatePackagedUnguardedRead ? MappingArrayChunkHeader(_maxReadLength) : At(_slowToFast, 0);
                    if (slowLength < slowConstraint)
                        slowLength = slowConstraint;
                }

                fastLength = GetFinish(fastMarker) - 1;
                if (fastLength < fastConstraint)
                    fastLength = fastConstraint;

                var slowNode = slowMarker.Node!;
                var fastNode = fastMarker.Node!;

                if (slowNode == fastNode)
                {
                    if (fastLength > slowLength)
                        slowConstraint = fastLength;
                    else if (fastLength < slowLength)
                        fastConstraint = slowLength;
                    slowMarker = GetNextInSequence(slowMarker);
                    fastMarker = GetNextInSequence(fastMarker);
                }
                else if (slowNode == fastNode.Twin)
                {
                    if (fastLength > slowLength)
                        slowConstraint = fastLength;
                    else if (fastLength < slowLength)
                        fastConstraint = slowLength;
                    slowMarker = GetNextInSequence(slowMarker);
                    fastMarker = GetNextInSequence(fastMarker);
                    FoldSymmetricalNode(fastNode);
                }
                else if (MarkerLeadsToNode(slowMarker, fastNode))
                {
                    ReduceSlowNodes(slowMarker, fastNode);
                    RemapEmptyPathOntoMiddlePath(fastMarker, slowMarker);
                    while (slowMarker!.Node != fastNode)
                        slowMarker = GetNextInSequence(slowMarker);
                }
                else if (MarkerLeadsToNode(fastMarker, slowNode))
                {
                    RemapEmptyPathOntoMiddlePath(slowMarker, fastMarker);
                    while (fastMarker!.Node != slowNode)
                        fastMarker = GetNextInSequence(fastMarker);
                }
                else if (slowLength == fastLength)
                {
                    RemapNodeOntoNeighbour(slowNode, slowMarker, fastNode, fastMarker);
                    slowMarker = GetNextInSequence(slowMarker);
                    fastMarker = GetNextInSequence(fastMarker);
                }
                else if (slowLength < fastLength)
                {
                    RemapBackOfNodeOntoNeighbour(fastNode, fastMarker, slowNode, slowMarker, false);
                    slowMarker = GetNextInSequence(slowMarker);
                }
                else
                {
                    RemapBackOfNodeOntoNeighbour(slowNode, slowMarker, fastNode, fastMarker, true);
                    fastMarker = GetNextInSequence(fastMarker);
                }
            }

            while (!IsInitial(_slowPath))
                _slowPath = GetPreviousInSequence(_slowPath);
            while (!IsInitial(_fastPath))
                _fastPath = GetPreviousInSequence(_fastPath);

            if (slowMarker != null)
                ConcatenatePathNodes(_slowPath);
            else
                ConcatenatePathNodes(_fastPath);

            DestroyPaths();
        }

        private static string TicketText(Ticket? t)
        {
            var parts = new List<string>();
            for (; t != null; t = t.Next)
                parts.Add(t.IdA.ToString());
            return string.Join(",", parts);
        }

        private static string PathText(Marker? p)
        {
            var parts = new List<string>();
            for (var m = p; m != null; m = GetNextInSequence(m))
                parts.Add(m.Node!.Id.ToString());
            return string.Join(",", parts);
        }

        private string FastPathText() => PathText(_fastPath);

        private string SlowPathText() => PathText(_slowPath);

        private static void ReduceSlowNodes(Marker slowMarker, Node finish)
        {
            for (var marker = slowMarker; marker.Node != finish; marker = GetNextInSequence(marker)!)
                ReduceNode(marker.Node!);
        }

        // ------------------------------------------------------------------------------------------ node remaps

        private void RemapNodeArcsOntoTarget(Node source, Node target)
        {
            if (source == _activeNode)
                SetActive(target);
            ConcatenateTodoLists(target, source);
            var arc = source.FirstArc;
            while (arc != null)
            {
                _graph.CreateAnalogousArc(target, arc.Destination, arc);
                DestroyArc(arc);
                arc = source.FirstArc;
            }
        }

        private void RemapNodeArcsOntoNeighbour(Node source, Node target)
        {
            RemapNodeArcsOntoTarget(source, target);
            RemapNodeArcsOntoTarget(source.Twin, target.Twin);
        }

        private void RemapNodeMarkersOntoNeighbour(Node source, Marker sourceMarker, Node target, Marker targetMarker)
        {
            long targetStart = targetMarker.Start;
            long targetFinish = GetFinish(targetMarker);
            long sourceStart = sourceMarker.Start;
            long sourceFinish = GetFinish(sourceMarker);
            long alignedTargetLength = targetFinish - targetStart;
            long alignedSourceLength = sourceFinish - sourceStart;
            long realTargetLength = target.Length;
            long realSourceLength = source.Length;

            while (source.Marker != null)
            {
                var marker = source.Marker;
                ExtractPassageMarker(marker);
                TransposePassageMarker(marker, target);
                long offset;
                if (realSourceLength != 0 && alignedTargetLength != 0)
                {
                    if (IsInitial(marker))
                    {
                        offset = GetStartOffset(marker);
                        offset *= alignedSourceLength;
                        offset /= realSourceLength;
                        offset += sourceStart;
                        offset = At(_slowToFast, offset);
                        offset -= targetStart;
                        offset *= realTargetLength;
                        offset /= alignedTargetLength;
                        if (offset < 0)
                            offset = 0;
                        if (offset > realTargetLength)
                            offset = realTargetLength;
                    }
                    else
                        offset = 0;
                    SetStartOffset(marker, offset);

                    if (IsTerminal(marker))
                    {
                        offset = marker.FinishOffset;
                        offset *= alignedSourceLength;
                        offset /= realSourceLength;
                        offset = sourceFinish - offset;
                        offset = At(_slowToFast, offset);
                        offset = targetFinish - offset;
                        offset *= realTargetLength;
                        offset /= alignedTargetLength;
                        if (offset < 0)
                            offset = 0;
                        if (offset > realTargetLength)
                            offset = realTargetLength;
                    }
                    else
                        offset = 0;
                    marker.FinishOffset = offset;
                }
                else
                {
                    SetStartOffset(marker, 0);
                    marker.FinishOffset = 0;
                }
            }

            // Short read markers (graph.c ShortReadMarker arrays): the coordinates of the source's reads are mapped onto the target, then the arrays merge
            if (_graph.ReadStartsActivated)
            {
                RemapReadPositions(source, target, alignedSourceLength, alignedTargetLength, realSourceLength, realTargetLength, sourceStart, targetStart, twin: false);
                _graph.MergeNodeReads(target, source);
                RemapReadPositions(source.Twin, target.Twin, alignedSourceLength, alignedTargetLength, realSourceLength, realTargetLength, sourceStart, targetStart, twin: true);
                _graph.MergeNodeReads(target.Twin, source.Twin);
            }

            AddCoverage(target, source, original: false);
        }

        /// <summary>The position update of <c>remapNodeMarkersOntoNeighbour</c> for the reads of <paramref name="source"/> (<paramref name="twin"/>: the symmetrical loop, positions measured from the other end).</summary>
        private void RemapReadPositions(
            Node source, Node target, long alignedSourceLength, long alignedTargetLength, long realSourceLength, long realTargetLength,
            long sourceStart, long targetStart, bool twin)
        {
            var array = _graph.GetNodeReads(source);
            if (array == null)
                return;
            for (int index = 0; index < array.Count; index++)
            {
                long position = array[index].Position;
                if (position > -1)
                {
                    if (realSourceLength > 0 && alignedTargetLength > 0)
                    {
                        if (twin)
                            position = realSourceLength - position;
                        position *= alignedSourceLength;
                        position /= realSourceLength;
                        position += sourceStart;
                        position = At(_slowToFast, position);
                        position -= targetStart;
                        position *= realTargetLength;
                        position /= alignedTargetLength;
                        if (twin)
                            position = realTargetLength - position;
                        if (position < 0)
                            position = 0;
                        if (position > realTargetLength)
                            position = realTargetLength;
                    }
                    else
                        position = 0;
                }

                array[index] = array[index] with { Position = position };
            }
        }

        private void RemapNodeInwardReferencesOntoNode(Node source, Node target)
        {
            for (var arc = source.FirstArc; arc != null; arc = arc.Next)
            {
                var destination = arc.Destination;
                if (destination == target || destination == source)
                    continue;
                if (GetNodePrevious(destination) == source)
                    SetNodePrevious(target, destination);
            }
        }

        private void RemapNodeTimesOntoTargetNode(Node source, Node target)
        {
            double nodeTime = GetNodeTime(source);
            var previous = GetNodePrevious(source);
            double targetTime = GetNodeTime(target);
            if (nodeTime == -1)
                return;

            if (previous == source)
            {
                SetNodeTime(target, nodeTime);
                SetNodePrevious(target, target);
            }
            else if (targetTime == -1 || targetTime > nodeTime || (targetTime == nodeTime && !IsPreviousToNode(target, previous!)))
            {
                SetNodeTime(target, nodeTime);
                if (previous != source.Twin)
                    SetNodePrevious(previous, target);
                else
                    SetNodePrevious(target.Twin, target);
            }

            RemapNodeInwardReferencesOntoNode(source, target);
            SetNodePrevious(null, source);
        }

        private void RemapNodeTimesOntoNeighbour(Node source, Node target)
        {
            RemapNodeTimesOntoTargetNode(source, target);
            RemapNodeTimesOntoTargetNode(source.Twin, target.Twin);
        }

        private void RemapNodeFibHeapReferencesOntoNode(Node source, Node target)
        {
            var sourceEntry = _dheapNodes[Ix(source)];
            var targetEntry = _dheapNodes[Ix(target)];
            if (sourceEntry == null)
                return;
            if (targetEntry == null)
            {
                _dheapNodes[Ix(target)] = sourceEntry;
                sourceEntry.Data = Ix(target);
            }
            else if (targetEntry.Key > sourceEntry.Key)
            {
                _dheapNodes[Ix(target)] = sourceEntry;
                sourceEntry.Data = Ix(target);
                _dheap.Delete(targetEntry);
            }
            else
                _dheap.Delete(sourceEntry);

            _dheapNodes[Ix(source)] = null;
        }

        private void RemapNodeOntoNeighbour(Node source, Marker sourceMarker, Node target, Marker targetMarker)
        {
            Stat("equal_length_remap");
            RemapNodeMarkersOntoNeighbour(source, sourceMarker, target, targetMarker);
            RemapNodeTimesOntoNeighbour(source, target);
            RemapNodeArcsOntoNeighbour(source, target);
            RemapNodeFibHeapReferencesOntoNode(source.Twin, target.Twin);
            RemapNodeFibHeapReferencesOntoNode(source, target);
            if (_startingNode == source)
                _startingNode = target;
            if (_startingNode == source.Twin)
                _startingNode = target.Twin;
            _graph.DestroyNode(source);
        }

        // ------------------------------------------------------------------------------------- back of a node

        private void RemapBackOfNodeArcsOntoNeighbour(Node source, Node target)
        {
            RemapNodeArcsOntoTarget(source.Twin, target.Twin);
            for (var arc = source.FirstArc; arc != null; arc = arc.Next)
                _graph.CreateAnalogousArc(target, source, arc);
        }

        private long RemapBackOfNodeMarkersOntoNeighbour(Node source, Marker sourceMarker, Node target, Marker targetMarker, bool slowToFast)
        {
            long targetStart = targetMarker.Start;
            long targetFinish = GetFinish(targetMarker);
            long sourceStart = sourceMarker.Start;
            long sourceFinish = GetFinish(sourceMarker);
            long alignedTargetLength = targetFinish - targetStart;
            long alignedSourceLength = sourceFinish - sourceStart;
            long realTargetLength = target.Length;
            long realSourceLength = source.Length;
            long[] targetToSourceMapping = slowToFast ? _fastToSlow : _slowToFast;
            long[] sourceToTargetMapping = slowToFast ? _slowToFast : _fastToSlow;

            long halfwayPoint;
            if (alignedSourceLength > 0 && targetFinish > 0)
            {
                halfwayPoint = At(targetToSourceMapping, targetFinish - 1) - sourceStart + 1;
                halfwayPoint *= realSourceLength;
                halfwayPoint /= alignedSourceLength;
            }
            else
                halfwayPoint = 0;

            if (halfwayPoint < 0)
                halfwayPoint = 0;
            if (halfwayPoint > realSourceLength)
                halfwayPoint = realSourceLength;
            long halfwayPointOffset = realSourceLength - halfwayPoint;

            Marker? nextMarker;
            for (var marker = source.Marker; marker != null; marker = nextMarker)
            {
                nextMarker = marker.NextInNode;

                if (GetPreviousInSequence(marker)?.Node == target)
                    continue;

                if (GetStartOffset(marker) > halfwayPoint)
                {
                    SetStartOffset(marker, GetStartOffset(marker) - halfwayPoint);
                    continue;
                }

                if (marker.FinishOffset > halfwayPointOffset)
                {
                    long newFinishOffset;
                    if (slowToFast)
                    {
                        if (realSourceLength > 0 && alignedTargetLength > 0)
                        {
                            newFinishOffset = marker.FinishOffset - halfwayPointOffset;
                            newFinishOffset *= alignedSourceLength;
                            newFinishOffset /= realSourceLength;
                            newFinishOffset *= realTargetLength;
                            newFinishOffset /= alignedTargetLength;
                            if (newFinishOffset < 0)
                                newFinishOffset = 0;
                            else if (newFinishOffset > realTargetLength)
                                newFinishOffset = realTargetLength;
                        }
                        else
                            newFinishOffset = 0;
                    }
                    else
                        newFinishOffset = marker.FinishOffset - halfwayPointOffset;

                    marker.FinishOffset = newFinishOffset;
                    ExtractPassageMarker(marker);
                    TransposePassageMarker(marker, target);
                    continue;
                }

                // Markers on both sides of the divide
                var newMarker = AddPassageMarker(marker.SequenceId, marker.Start, target);
                newMarker.Start = marker.Start;
                SetMarkerStatus(newMarker, marker.Status);

                long breakpoint;
                if (realSourceLength - GetStartOffset(marker) - marker.FinishOffset > 0)
                {
                    breakpoint = halfwayPoint - GetStartOffset(marker);
                    breakpoint *= GetMarkerLength(marker);
                    breakpoint /= realSourceLength - GetStartOffset(marker) - marker.FinishOffset;
                    if (breakpoint > GetMarkerLength(marker))
                        breakpoint = GetMarkerLength(marker);
                    breakpoint *= Direction(marker);
                    breakpoint += marker.Start;
                }
                else
                    breakpoint = marker.Start;

                SetFinish(newMarker, breakpoint);
                marker.Start = breakpoint;

                long newStartOffset;
                if (slowToFast)
                {
                    if (realSourceLength != 0 && alignedTargetLength != 0)
                    {
                        newStartOffset = GetStartOffset(marker);
                        newStartOffset *= alignedSourceLength;
                        newStartOffset /= realSourceLength;
                        newStartOffset *= realTargetLength;
                        newStartOffset /= alignedTargetLength;
                        if (newStartOffset < 0)
                            newStartOffset = 0;
                        else if (newStartOffset > realTargetLength)
                            newStartOffset = realTargetLength;
                    }
                    else
                        newStartOffset = 0;
                }
                else
                    newStartOffset = GetStartOffset(marker);

                SetStartOffset(newMarker, newStartOffset);
                newMarker.FinishOffset = 0;
                SetStartOffset(marker, 0);

                var previousMarker = GetPreviousInSequence(marker);
                SetNextInSequence(previousMarker, newMarker);
                SetPreviousInSequence(previousMarker, newMarker);
                SetPreviousInSequence(newMarker, marker);
                SetNextInSequence(newMarker, marker);
            }

            // Read starts
            if (_graph.ReadStartsActivated)
            {
                var selected = _graph.ExtractBackOfNodeReads(source, halfwayPoint, out int selectedCount, sourceMarker);
                MapSelectedReads(selected, selectedCount, slowToFast, twin: false, sourceToTargetMapping, sourceStart, targetStart,
                    alignedSourceLength, alignedTargetLength, realSourceLength, realTargetLength);
                if (selected != null)
                    _graph.InjectShortReads(selected, selectedCount, target);

                selected = _graph.ExtractFrontOfNodeReads(source.Twin, halfwayPoint, out selectedCount, sourceMarker);
                MapSelectedReads(selected, selectedCount, slowToFast, twin: true, sourceToTargetMapping, sourceStart, targetStart,
                    alignedSourceLength, alignedTargetLength, realSourceLength, realTargetLength);
                if (selected != null)
                    _graph.InjectShortReads(selected, selectedCount, target.Twin);
            }

            if (alignedSourceLength != 0)
            {
                for (int cat = 0; cat < VelvetGraph.Categories; cat++)
                {
                    long coverage = source.CategoryCoverage[cat];
                    coverage *= halfwayPoint;
                    coverage /= alignedSourceLength;
                    IncrementCoverage(target, coverage, cat);
                    IncrementCoverage(source, -coverage, cat);
                    long original = source.OriginalCategoryCoverage[cat];
                    original *= halfwayPoint;
                    original /= alignedSourceLength;
                    source.OriginalCategoryCoverage[cat] -= original;
                }
            }

            return halfwayPointOffset;
        }

        /// <summary>The coordinate mapping of the selected read starts in <c>remapBackOfNodeMarkersOntoNeighbour</c> (only slow-to-fast moves coordinates; fast-to-slow keeps them).</summary>
        private void MapSelectedReads(
            List<VelvetGraph.ShortReadMarker>? selected, int count, bool slowToFast, bool twin, long[] sourceToTargetMapping, long sourceStart, long targetStart,
            long alignedSourceLength, long alignedTargetLength, long realSourceLength, long realTargetLength)
        {
            if (!slowToFast || selected == null)
                return;
            for (int i = 0; i < count; i++)
            {
                long position = selected[i].Position;
                if (position > -1)
                {
                    if (realSourceLength > 0 && alignedTargetLength > 0)
                    {
                        if (twin)
                            position = realSourceLength - position;
                        position *= alignedSourceLength;
                        position /= realSourceLength;
                        position += sourceStart;
                        position = At(sourceToTargetMapping, position);
                        position -= targetStart;
                        position *= realTargetLength;
                        position /= alignedTargetLength;
                        if (twin)
                            position = realTargetLength - position;
                        if (position < 0)
                            position = 0;
                        if (position > realTargetLength)
                            position = realTargetLength;
                    }
                    else
                        position = 0;
                }

                selected[i] = selected[i] with { Position = position };
            }
        }

        /// <summary><c>remapBackOfNodeTimesOntoNeighbour</c>: the source's previous becomes the target (the Dijkstra identity swap).</summary>
        private void RemapBackOfNodeTimesOntoNeighbour(Node source, Node target)
        {
            double targetTime = GetNodeTime(target);
            double nodeTime = GetNodeTime(source);
            var twinTarget = target.Twin;
            var twinSource = source.Twin;

            if (nodeTime != -1)
            {
                var previous = GetNodePrevious(source);
                if (previous == source)
                {
                    SetNodeTime(target, nodeTime);
                    SetNodePrevious(target, target);
                }
                else if (targetTime == -1 || targetTime > nodeTime || (targetTime == nodeTime && !IsPreviousToNode(target, previous!)))
                {
                    SetNodeTime(target, nodeTime);
                    if (previous != twinSource)
                        SetNodePrevious(previous, target);
                    else
                        SetNodePrevious(twinTarget, target);
                }

                SetNodePrevious(target, source);
            }

            targetTime = GetNodeTime(twinTarget);
            nodeTime = GetNodeTime(twinSource);
            if (nodeTime != -1
                && (targetTime == -1 || targetTime > nodeTime || (targetTime == nodeTime && !IsPreviousToNode(twinTarget, twinSource))))
            {
                SetNodeTime(twinTarget, nodeTime);
                SetNodePrevious(twinSource, twinTarget);
            }

            RemapNodeInwardReferencesOntoNode(twinSource, twinTarget);
        }

        private void RemapBackOfNodeOntoNeighbour(Node source, Marker sourceMarker, Node target, Marker targetMarker, bool slowToFast)
        {
            Stat(slowToFast ? "back_slow_to_fast" : "back_fast_to_slow");
            long offset = RemapBackOfNodeMarkersOntoNeighbour(source, sourceMarker, target, targetMarker, slowToFast);
            SplitNodeDescriptor(source, slowToFast ? null : target, offset);
            RemapBackOfNodeTimesOntoNeighbour(source, target);
            RemapBackOfNodeArcsOntoNeighbour(source, target);
            RemapNodeFibHeapReferencesOntoNode(source.Twin, target.Twin);
            if (source.Twin == _startingNode)
                _startingNode = target.Twin;
        }

        // ------------------------------------------------------------------------------------------ fold

        private void FoldSymmetricalNode(Node node)
        {
            Stat("fold");
            var twinNode = node.Twin;
            var oldMarker = node.Marker;

            if (SimpleArcCount(node) < SimpleArcCount(twinNode))
                (node, twinNode) = (twinNode, node);

            SetMarker(node, null);

            while (oldMarker != null)
            {
                var currentMarker = oldMarker;
                oldMarker = currentMarker.NextInNode;
                var previousMarker = GetPreviousInSequence(currentMarker);

                if (previousMarker?.Node != twinNode)
                {
                    var newMarker = AddUncertainPassageMarker(currentMarker.SequenceId, twinNode);
                    SetMarkerStatus(newMarker, currentMarker.Status);
                    newMarker.Start = currentMarker.Start;

                    if (currentMarker == _slowPath)
                        _slowPath = newMarker;
                    else if (currentMarker == _fastPath)
                        _fastPath = newMarker;

                    long halfwayPoint = (currentMarker.Start + GetFinish(currentMarker)) / 2;
                    SetFinish(newMarker, halfwayPoint);
                    currentMarker.Start = halfwayPoint;
                    SetStartOffset(newMarker, GetStartOffset(currentMarker));
                    newMarker.FinishOffset = 0;
                    SetStartOffset(currentMarker, 0);

                    SetPreviousInSequence(previousMarker, newMarker);
                    SetNextInSequence(previousMarker, newMarker);
                    SetPreviousInSequence(newMarker, currentMarker);
                    SetNextInSequence(newMarker, currentMarker);
                }

                TransposePassageMarker(currentMarker, node);
            }

            // Read start info
            _graph.FoldSymmetricalNodeReads(node);

            // References (the order of the tests is Velvet's; the first and the last branch coincide in effect)
#pragma warning disable S1871
            if (GetNodeTime(node) == -1 && GetNodeTime(twinNode) == -1)
            {
                // neither strand was reached: nothing to move
            }
            else if (GetNodeTime(node) == -1)
                SetNodeTime(node, GetNodeTime(twinNode));
            else if (GetNodeTime(twinNode) == -1)
            {
                SetNodeTime(twinNode, GetNodeTime(node));
                SetNodePrevious(GetNodePrevious(node), twinNode);
            }
            else if (GetNodePrevious(node) == node)
            {
                SetNodeTime(twinNode, GetNodeTime(node));
                SetNodePrevious(twinNode, twinNode);
            }
            else if (GetNodeTime(node) < GetNodeTime(twinNode))
            {
                SetNodeTime(twinNode, GetNodeTime(node));
                SetNodePrevious(GetNodePrevious(node), twinNode);
            }
            else if (GetNodeTime(node) == GetNodeTime(twinNode) && IsPreviousToNode(node, twinNode))
                SetNodePrevious(GetNodePrevious(node), twinNode);
            else
                SetNodeTime(node, GetNodeTime(twinNode));
#pragma warning restore S1871

            SetNodePrevious(node, twinNode);
            RemapNodeInwardReferencesOntoNode(twinNode, node);

            if (twinNode == _activeNode)
                SetActive(node);
            ConcatenateTodoLists(node, twinNode);

            // Remap arcs properly
            var arc = twinNode.FirstArc;
            long totalMult = 0;
            while (arc != null)
            {
                var destination = arc.Destination;
                if (destination != node)
                    _graph.CreateAnalogousArc(node, destination, arc);
                totalMult += arc.Multiplicity;
                DestroyArc(arc);
                arc = twinNode.FirstArc;
            }

            arc = _graph.CreateArc(twinNode, node);
            arc.Multiplicity = totalMult;
            arc.Twin.Multiplicity = totalMult;

            if (_startingNode == node)
                _startingNode = twinNode;
        }

        // ------------------------------------------------------------------------------------- empty paths

        private void RemapNodeTimesOntoForwardMiddlePath(Node source, Marker path)
        {
            double nodeTime = GetNodeTime(source);
            var previousNode = GetNodePrevious(source);
            Marker marker = path;
            while (marker.Node != source)
            {
                var target = marker.Node!;
                double targetTime = GetNodeTime(target);
                if (targetTime == -1 || targetTime > nodeTime || (targetTime == nodeTime && !IsPreviousToNode(target, previousNode!)))
                {
                    SetNodeTime(target, nodeTime);
                    SetNodePrevious(previousNode, target);
                }

                previousNode = target;
                marker = GetNextInSequence(marker)!;
            }

            SetNodePrevious(previousNode, source);
        }

        private void RemapNodeTimesOntoTwinMiddlePath(Node source, Marker path)
        {
            var previousNode = source.Twin;
            var limit = GetPreviousInSequence(path)!.Twin;
            double nodeTime = GetNodeTime(limit.Node!);

            var marker = path;
            while (marker.Node != source)
                marker = GetNextInSequence(marker)!;
            marker = marker.Twin;

            while (marker != limit)
            {
                marker = GetNextInSequence(marker)!;
                var target = marker.Node!;
                double targetTime = GetNodeTime(target);
                if (targetTime == -1 || targetTime > nodeTime || (targetTime == nodeTime && !IsPreviousToNode(target, previousNode)))
                {
                    SetNodeTime(target, nodeTime);
                    SetNodePrevious(previousNode, target);
                }

                previousNode = target;
            }
        }

        private void RemapEmptyPathArcsOntoMiddlePathSimple(Marker emptyPath, Marker targetPath)
        {
            var start = GetPreviousInSequence(emptyPath)!.Node!;
            var finish = emptyPath.Node!;
            var previousNode = start;
            var originalArc = GetArcBetweenNodes(start, finish);
            if (originalArc == null)
                return;

            for (var pathMarker = targetPath; pathMarker.Node != finish; pathMarker = GetNextInSequence(pathMarker)!)
            {
                var currentNode = pathMarker.Node!;
                _graph.CreateAnalogousArc(previousNode, currentNode, originalArc);
                previousNode = currentNode;
            }

            _graph.CreateAnalogousArc(previousNode, finish, originalArc);
            DestroyArc(originalArc);
        }

        private void RemapEmptyPathMarkersOntoMiddlePathSimple(Marker emptyPath, Marker targetPath)
        {
            var start = GetPreviousInSequence(emptyPath)!.Node!;
            var finish = emptyPath.Node!;
            var oldMarker = finish.Marker;
            var intersectionReads = _graph.CommonNodeReads(start, finish);
            var twinIntersectionReads = _graph.CommonNodeReads(start.Twin, finish.Twin);

            SetMarker(finish, null);
            while (oldMarker != null)
            {
                var marker = oldMarker;
                oldMarker = marker.NextInNode;
                var newMarker = GetPreviousInSequence(marker);

                if (newMarker?.Node != start)
                {
                    TransposePassageMarker(marker, finish);
                    continue;
                }

                long markerStart = marker.Start;
                for (var pathMarker = targetPath; pathMarker.Node != finish; pathMarker = GetNextInSequence(pathMarker)!)
                {
                    var previousMarker = newMarker;
                    newMarker = AddUncertainPassageMarker(marker.SequenceId, pathMarker.Node!);
                    SetMarkerStatus(newMarker, marker.Status);
                    newMarker.Start = markerStart;
                    SetFinish(newMarker, markerStart);
                    SetNextInSequence(previousMarker, newMarker);
                    SetPreviousInSequence(previousMarker, newMarker);
                    SetStartOffset(newMarker, 0);
                    newMarker.FinishOffset = 0;
                }

                SetNextInSequence(newMarker, marker);
                SetPreviousInSequence(newMarker, marker);
                TransposePassageMarker(marker, finish);
            }

            if (_graph.ReadStartsActivated)
            {
                for (var pathMarker = targetPath; pathMarker.Node != finish; pathMarker = GetNextInSequence(pathMarker)!)
                {
                    _graph.SpreadReadIDs(intersectionReads, intersectionReads?.Count ?? 0, pathMarker.Node);
                    _graph.SpreadReadIDs(twinIntersectionReads, twinIntersectionReads?.Count ?? 0, pathMarker.Node!.Twin);
                }
            }
        }

        private static bool MarkerFollowsPath(Marker marker, Marker start, Marker finish)
        {
            Marker? path = start;
            Marker? current = marker;
            while (true)
            {
                if (current == null || path == finish || path == null)
                    return true;
                if (current.Node != path.Node)
                    return false;
                current = GetNextInSequence(current);
                path = GetNextInSequence(path);
            }
        }

        private static List<Marker> GetAnchors(Marker marker, Node nodeA, Node nodeB)
        {
            var twinA = nodeA.Twin;
            var twinB = nodeB.Twin;
            var result = new List<Marker>();
            Marker? current = marker;
            while (current != null)
            {
                var next = GetNextInSequence(current);
                if (current.Node == nodeA && next?.Node == nodeB)
                    result.Insert(0, next!);
                if (current.Node == twinB && next?.Node == twinA)
                    result.Insert(0, current.Twin);
                current = next;
            }

            return result;
        }

        private static void RemapEmptyPathMarkersOntoMiddlePathDevious(Marker emptyPath, Marker targetPath)
        {
            var start = GetPreviousInSequence(emptyPath)!.Node!;
            var finish = emptyPath.Node!;
            var anchors = GetAnchors(targetPath, start, finish);
            bool untouchable = false;

            for (var marker = finish.Marker; marker != null; marker = marker.NextInNode)
            {
                var newMarker = GetPreviousInSequence(marker);
                if (newMarker?.Node != start)
                    continue;

                foreach (var anchor in anchors)
                {
                    if (MarkerFollowsPath(marker, anchor, targetPath))
                    {
                        untouchable = true;
                        break;
                    }
                }

                if (untouchable)
                    continue;

                long markerStart = marker.Start;
                for (var pathMarker = targetPath; pathMarker.Node != finish; pathMarker = GetNextInSequence(pathMarker)!)
                {
                    var previousMarker = newMarker;
                    newMarker = AddUncertainPassageMarker(marker.SequenceId, pathMarker.Node!);
                    SetMarkerStatus(newMarker, marker.Status);
                    newMarker.Start = markerStart;
                    SetFinish(newMarker, markerStart);
                    SetNextInSequence(previousMarker, newMarker);
                    SetPreviousInSequence(previousMarker, newMarker);
                    SetStartOffset(newMarker, 0);
                    newMarker.FinishOffset = 0;
                }

                SetNextInSequence(newMarker, marker);
                SetPreviousInSequence(newMarker, marker);
            }
        }

        private static bool MarkerLeadsToArc(Marker marker, Node nodeA, Node nodeB)
        {
            var twinA = nodeA.Twin;
            var twinB = nodeB.Twin;
            Marker? current = marker;
            while (current != null)
            {
                var next = GetNextInSequence(current);
                if (current.Node == nodeA && next?.Node == nodeB)
                    return true;
                if (current.Node == twinB && next?.Node == twinA)
                    return true;
                current = next;
            }

            return false;
        }

        private void RemapEmptyPathOntoMiddlePath(Marker emptyPath, Marker targetPath)
        {
            var start = GetPreviousInSequence(emptyPath)!.Node!;
            var finish = emptyPath.Node!;

            if (!MarkerLeadsToArc(targetPath, start, finish))
            {
                Stat("empty_path_simple");
                RemapEmptyPathArcsOntoMiddlePathSimple(emptyPath, targetPath);
                RemapEmptyPathMarkersOntoMiddlePathSimple(emptyPath, targetPath);
            }
            else
            {
                Stat("empty_path_devious");
                RemapEmptyPathMarkersOntoMiddlePathDevious(emptyPath, targetPath);
            }

            if (GetNodePrevious(finish) == start)
                RemapNodeTimesOntoForwardMiddlePath(finish, targetPath);
            if (GetNodePrevious(start.Twin) == finish.Twin)
                RemapNodeTimesOntoTwinMiddlePath(finish, targetPath);
        }

        // ------------------------------------------------------------------------------------- concatenation

        private void TransferNodeData(Node source, Node target)
        {
            var twinSource = source.Twin;
            var twinTarget = target.Twin;

            if (GetNodePrevious(source) == source)
            {
                SetNodeTime(target, GetNodeTime(source));
                SetNodePrevious(target, target);
            }

            if (GetNodeTime(twinSource) == -1)
            {
                // the twin was not reached: no outward reference to move
            }
            else if (GetNodePrevious(twinSource) == twinSource)
            {
                SetNodeTime(twinTarget, GetNodeTime(twinSource));
                SetNodePrevious(twinTarget, twinTarget);
            }
            else if (GetNodeTime(twinTarget) == -1
                     || GetNodeTime(twinSource) < GetNodeTime(twinTarget)
                     || (GetNodeTime(twinSource) == GetNodeTime(twinTarget) && !IsPreviousToNode(twinTarget, twinSource)))
            {
                SetNodeTime(twinTarget, GetNodeTime(twinSource));
                SetNodePrevious(GetNodePrevious(twinSource), twinTarget);
            }

            if (GetNodePrevious(twinTarget) == source)
                SetNodePrevious(target, twinTarget);

            for (var arc = source.FirstArc; arc != null; arc = arc.Next)
            {
                var destination = arc.Destination;
                if (GetNodePrevious(destination) == source)
                    SetNodePrevious(target, destination);
            }

            RemapNodeFibHeapReferencesOntoNode(source, target);
            RemapNodeFibHeapReferencesOntoNode(twinSource, twinTarget);

            if (_startingNode == source)
                _startingNode = target;
            else if (_startingNode == twinSource)
                _startingNode = twinTarget;

            if (_slowPath?.Node == twinSource)
                _slowPath = GetNextInSequence(_slowPath);
            if (_fastPath?.Node == twinSource)
                _fastPath = GetNextInSequence(_fastPath);

            if (source == _activeNode)
                SetActive(target);
            ConcatenateTodoLists(target, source);

            if (twinSource == _activeNode)
                SetActive(twinTarget);
        }

        private void ConcatenateNodesAndVaccinate(Node nodeA, Node nodeB)
        {
            var twinA = nodeA.Twin;
            var twinB = nodeB.Twin;

            while (nodeA.FirstArc != null)
                DestroyArc(nodeA.FirstArc);
            for (var arc = nodeB.FirstArc; arc != null; arc = arc.Next)
            {
                if (arc.Destination != twinB)
                    _graph.CreateAnalogousArc(nodeA, arc.Destination, arc);
                else
                    _graph.CreateAnalogousArc(nodeA, twinA, arc);
            }

            for (var marker = nodeA.Marker; marker != null; marker = marker.NextInNode)
            {
                if (IsTerminal(marker))
                    marker.FinishOffset += nodeB.Length;
            }

            Marker? tmpMarker;
            for (var marker = nodeB.Marker; marker != null; marker = tmpMarker)
            {
                tmpMarker = marker.NextInNode;
                if (IsInitial(marker))
                {
                    ExtractPassageMarker(marker);
                    TransposePassageMarker(marker, nodeA);
                    marker.Twin.FinishOffset += nodeA.Length;
                }
                else
                    DisconnectNextPassageMarker(GetPreviousInSequence(marker)!);
            }

            _graph.ConcatenateReadStarts(nodeA, nodeB);
            AppendDescriptors(nodeA, nodeB);
            AddCoverage(nodeA, nodeB);
            _graph.DestroyNode(nodeB);
        }

        private void SimplifyNode(Node node)
        {
            Stat("simplify_called");
            var twin = node.Twin;
            if (!HasSingleArc(node))
                return;

            var destination = node.FirstArc!.Destination;
            var twinDestination = destination.Twin;
            while (HasSingleArc(node) && HasSingleArc(twinDestination) && destination != twin && destination != node)
            {
                TransferNodeData(destination, node);
                ConcatenateNodesAndVaccinate(node, destination);
                if (!HasSingleArc(node))
                    return;
                destination = node.FirstArc!.Destination;
                twinDestination = destination.Twin;
            }
        }

        private void ConcatenatePathNodes(Marker? pathStart)
        {
            for (var pathMarker = pathStart; pathMarker != null; pathMarker = GetNextInSequence(pathMarker))
            {
                if (pathMarker.Node != null)
                    SimplifyNode(pathMarker.Node);
            }
        }

        // ---------------------------------------------------------------------------------------- clipTipsHard

        private static long GetTipLength(Node node)
        {
            Node? current = node.Twin;
            long length = 0;
            if (SimpleArcCount(current) > 1)
                return node.Length;
            while (current != null && SimpleArcCount(current.Twin) < 2 && SimpleArcCount(current) < 2)
            {
                length += current.Length;
                current = current.FirstArc?.Destination;
            }

            return length;
        }

        /// <summary>The marker loop of <c>clipTipsHard</c>: an interior marker is cut out of its sequence (<c>deleteNextPassageMarker</c>) before it is destroyed, so a read / reference keeps its chain across the clipped node.</summary>
        private static void DestroyNodeMarkers(Node node)
        {
            Marker? marker;
            while ((marker = node.Marker) != null)
            {
                if (!IsInitial(marker) && !IsTerminal(marker))
                    DeleteNextPassageMarker(GetPreviousInSequence(marker)!);
                DestroyPassageMarker(marker);
            }
        }

        /// <summary><c>clipTipsHard</c> (markers of the clipped nodes are cut out of their sequences first, <see cref="DestroyNodeMarkers"/>).</summary>
        public void ClipTipsHard(long cutoff = 0)
        {
            long limit = cutoff > 0 ? cutoff : 2L * _wordLength;
            bool modified = true;
            while (modified)
            {
                modified = false;
                for (int index = 1; index <= _graph.NodeCount; index++)
                {
                    var current = _graph.GetNode(index);
                    if (current == null)
                        continue;
                    var twin = current.Twin;
                    if (ConserveLong && current.Marker != null)
                        continue;   // velvetg -conserveLong yes: a node that carries a long read (or reference) is not clipped
                    if (current.FirstArc == null && GetTipLength(current) < limit)
                    {
                        DestroyNodeMarkers(current);
                        _graph.DestroyNode(current);
                        modified = true;
                    }
                    else if (twin.FirstArc == null && GetTipLength(twin) < limit)
                    {
                        DestroyNodeMarkers(current);   // as in C, the markers of `current` also when the twin is the tip
                        _graph.DestroyNode(twin);
                        modified = true;
                    }
                }
            }

            _graph.ConcatenateGraph(RenumberOnConcatenate);
        }

        /// <summary>Velvet's <c>concatenateGraph</c> ends with <c>renumberNodes</c> (ids shrink, <c>nodeCount</c> with them); the Pebble pipeline of <see cref="VelvetPebble"/> asks for it.</summary>
        public bool RenumberOnConcatenate { get; set; }

        /// <summary><c>clipTipsHard(graph, conserveLong)</c>: nodes with a passage marker are kept (<c>velvetg -conserveLong yes</c>).</summary>
        public bool ConserveLong { get; set; }
    }
}
