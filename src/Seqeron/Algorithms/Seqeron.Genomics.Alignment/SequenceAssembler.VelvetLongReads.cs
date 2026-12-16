namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    /// <summary>
    /// Long-read passage markers of Velvet's node graph (<c>passageMarker.c</c>, <c>graphReConstruction.c</c> <c>threadSequenceThroughGraph</c>, <c>graph.c</c> <c>appendSequence</c>,
    /// <c>graphStats.c</c> <c>removeNodeAndDenounceDubiousReads</c> / <c>removeLowLongCoverageNodesAndDenounceDubiousReads</c>): a read declared <c>velveth -long</c> is not counted into the
    /// node coverage and has no read start; it is a chain of passage markers, one per stay in a node (marker start = k-mer index in the read, start offset = k-mer coordinate on the node,
    /// finish offset = k-mers left on the node after the stay), which <c>readCoherentGraph.c</c> (Rock Band, <see cref="VelvetReadCoherent"/>) and Pebble (<c>projectFromLongRead</c>,
    /// <c>concatenateLongReads</c>, <c>adjustLongReads</c>) use. Rock Band and Pebble used to keep their own marker model on unitig strings (<see cref="RockBandGraph"/>, <see cref="PebbleGraph"/>).
    /// </summary>
    internal sealed partial class VelvetGraph
    {
        /// <summary><c>newPassageMarker</c>: a marker pair outside any node (<c>transposePassageMarker</c> puts it on one).</summary>
        public static Marker NewPassageMarker(int sequenceId, long start, long finish, long startOffset, long finishOffset)
        {
            var marker = new Marker { SequenceId = sequenceId, Start = start, FinishOffset = finishOffset };
            var twin = new Marker { SequenceId = -sequenceId, Start = finish, FinishOffset = startOffset };
            marker.Twin = twin;
            twin.Twin = marker;
            return marker;
        }

        /// <summary><c>incrementFinishOffset</c>.</summary>
        public static void IncrementFinishOffset(Marker marker, long offset) => marker.FinishOffset += offset;

        /// <summary><c>incrementStartOffset</c>.</summary>
        public static void IncrementStartOffset(Marker marker, long offset) => marker.Twin.FinishOffset += offset;

        /// <summary><c>concatenatePassageMarkers</c>.</summary>
        public static void ConcatenatePassageMarkers(Marker? marker, Marker? next)
        {
            if (marker == null || next == null)
                return;
            marker.FinishOffset = next.FinishOffset;
            marker.Twin.Start = next.Twin.Start;
            marker.NextInSequence = next.NextInSequence;
        }

        /// <summary><c>getPassageMarkerFinish</c> (−10 when unknown).</summary>
        public static long GetPassageMarkerFinish(Marker marker) => marker.Twin.Start == -10 ? -10 : marker.Twin.Start;

        /// <summary><c>deleteNextPassageMarker</c>: the marker after <paramref name="marker"/> is cut out of its sequence (the read skips it).</summary>
        public static void DeleteNextPassageMarker(Marker marker)
        {
            var middle = GetNextInSequence(marker)!;
            var next = GetNextInSequence(middle);
            SetPreviousInSequence(marker, next);
            SetNextInSequence(marker, next);
            SetNextInSequence(middle, null);
            SetPreviousInSequence(null, middle);
        }

        /// <summary><c>getMarkerCount</c> helper: the markers on a node.</summary>
        public static IEnumerable<Marker> MarkersOf(Node node)
        {
            for (var marker = node.Marker; marker != null; marker = marker.NextInNode)
                yield return marker;
        }

        /// <summary><c>setUniqueness</c> (node and twin).</summary>
        public static void SetUniqueness(Node node, bool value) => node.Unique = node.Twin.Unique = value;

        /// <summary><c>setNodeStatus</c> (node and twin).</summary>
        public static void SetNodeStatus(Node node, int status) => node.Status = node.Twin.Status = status;

        /// <summary>
        /// <c>appendSequence</c> (<c>graph.c</c>): the node grows by the stretch of the read the <paramref name="guide"/> marker spans (forward: the last nucleotides of the k-mers start + 1 … finish, i.e.
        /// read positions start + k − 1 …; reverse: the complement of the read positions start − 1 downwards); the twin gets the same stretch of the twin marker in front of its descriptor.
        /// </summary>
        public static void AppendSequence(Node node, IReadOnlyList<string> reads, Marker guide, int wordLength)
        {
            long sourceLength = GetMarkerLength(guide);
            if (sourceLength == 0)
                return;
            node.Descriptor += CopyDownSequence(reads, guide, wordLength);
            node.Twin.Descriptor = CopyDownSequence(reads, guide.Twin, wordLength) + node.Twin.Descriptor;
        }

        private static string CopyDownSequence(IReadOnlyList<string> reads, Marker marker, int wordLength)
        {
            int id = marker.SequenceId > 0 ? marker.SequenceId : -marker.SequenceId;
            string sequence = reads[id - 1];
            long start = marker.Start, finish = GetPassageMarkerFinish(marker);
            bool forward = start < finish;
            long length = forward ? finish - start : start - finish;
            var chars = new char[length];
            for (long index = 0; index < length; index++)
                chars[index] = forward ? sequence[(int)(start + wordLength - 1 + index)] : Complement(sequence[(int)(start - index - 1)]);
            return new string(chars);
        }

        /// <summary>The marker of a node with its twin's view: the number of markers on the node.</summary>
        public static int MarkerCount(Node node)
        {
            int count = 0;
            for (var marker = node.Marker; marker != null; marker = marker.NextInNode)
                count++;
            return count;
        }

        /// <summary><c>getLongCoverage</c> (<c>graphStats.c</c>): the total length of the markers of a node.</summary>
        public static long LongCoverage(Node node)
        {
            long total = 0;
            for (var marker = node.Marker; marker != null; marker = marker.NextInNode)
                total += GetMarkerLength(marker);
            return total;
        }

        /// <summary>The markers of a node as text (<c>seq start finish startOffset finishOffset</c>), the comparison format of the oracle.</summary>
        public List<string> SnapshotMarkers()
        {
            var lines = new List<string>();
            foreach (var node in LiveNodes())
                foreach (var n in new[] { node, node.Twin })
                    foreach (var marker in MarkersOf(n))
                        lines.Add($"{n.Id}:{marker.SequenceId}:{marker.Start}:{GetPassageMarkerFinish(marker)}:{GetStartOffset(marker)}:{marker.FinishOffset}");
            return lines;
        }

        /// <summary><c>isLocallyInitial</c> (<c>concatenatedGraph.c</c>): the marker has no predecessor or its predecessor does not end where it starts.</summary>
        private static bool IsLocallyInitial(Marker marker)
        {
            var previous = GetPreviousInSequence(marker);
            return previous == null || GetPassageMarkerFinish(previous) != marker.Start;
        }

        /// <summary>
        /// The passage-marker part of <c>concatenateStringOfNodes</c> for one absorbed node: a marker of <paramref name="nodeA"/> that does not step straight into
        /// <paramref name="currentNode"/> grows its finish offset by the node length; a marker of <paramref name="currentNode"/> that does not continue a marker of
        /// <paramref name="nodeA"/> moves to <paramref name="nodeA"/>, one that does is joined to it (<c>disconnectNextPassageMarker</c>).
        /// </summary>
        private static void ConcatenateMarkers(Node nodeA, Node currentNode)
        {
            for (var marker = nodeA.Marker; marker != null; marker = marker.NextInNode)
            {
                var next = GetNextInSequence(marker);
                if (next == null || next.Node != currentNode || marker.FinishOffset != 0 || GetStartOffset(next) != 0
                    || GetPassageMarkerFinish(marker) != next.Start)
                    IncrementFinishOffset(marker, currentNode.Length);
            }

            Marker? tmp;
            for (var marker = currentNode.Marker; marker != null; marker = tmp)
            {
                tmp = marker.NextInNode;
                var previous = GetPreviousInSequence(marker);
                if (IsLocallyInitial(marker) || previous!.Node != nodeA || GetStartOffset(marker) != 0 || previous.FinishOffset != 0
                    || marker.Start != GetPassageMarkerFinish(previous))
                {
                    ExtractPassageMarker(marker);
                    IncrementFinishOffset(marker.Twin, nodeA.Length);
                    TransposePassageMarker(marker, nodeA);
                }
                else
                {
                    DisconnectNextPassageMarker(previous);
                }
            }
        }

        /// <summary>
        /// <c>removeNodeAndDenounceDubiousReads</c>: the reads that start on the node (and its twin) become dubious, the markers of the node are removed with the read skipping the node
        /// (<c>destroyNodePassageMarkers</c>: an interior marker is cut out of its sequence, <c>deleteNextPassageMarker</c>), then the node is destroyed.
        /// </summary>
        public void RemoveNodeAndDenounceDubiousReads(Node node, bool[]? dubiousReads)
        {
            if (dubiousReads != null && _nodeReads != null)
            {
                foreach (var n in new[] { node, node.Twin })
                    if (GetNodeReads(n) is { } array)
                        foreach (var marker in array)
                            dubiousReads[marker.ReadId - 1] = true;
            }

            Marker? top;
            while ((top = node.Marker) != null)
            {
                if (!IsInitial(top) && !IsTerminal(top))
                    DeleteNextPassageMarker(GetPreviousInSequence(top)!);
                DestroyPassageMarker(top);
            }

            // velvetg -exportFiltered yes: a node longer than the minimum contig length is printed (exportLongNodeSequence) before it is destroyed
            if (RemovedNodeSink != null && node.Length > RemovedNodeMinLength)
                RemovedNodeSink.Add(ExpandNodeWithGaps(node));
            DestroyNode(node);
        }

        /// <summary>Where <c>-exportFiltered yes</c> collects the nodes the cut-offs remove (null = not exported) and the node length they must exceed (<c>minContigKmerLength</c>).</summary>
        internal List<string>? RemovedNodeSink { get; set; }

        internal int RemovedNodeMinLength { get; set; }

        /// <summary>
        /// Opt-in (default false = the published text, <c>if (finish != 0) slowToFast[finish - 1] else slowToFast[0]</c>): reproduce the packaged velvetg 1.2.10 binary, which indexes
        /// <c>slowToFastMapping[finish - 1]</c> unguarded and reads the malloc header at index -1 (<see cref="VelvetCorrectedGraph.MappingArrayChunkHeader"/>, F1190).
        /// </summary>
        internal bool EmulatePackagedUnguardedRead { get; set; }

        /// <summary><c>exportLongNodeSequence</c> without a case mask: <see cref="ExpandNode"/> with N over the gap markers.</summary>
        internal string ExpandNodeWithGaps(Node node)
        {
            var chars = ExpandNode(node).ToCharArray();
            var gap = GetGap(node);
            for (int position = WordLength; position < chars.Length; position++)
            {
                long index = position - WordLength + 1;
                while (gap != null && index >= gap.Position + gap.Length)
                    gap = gap.Next;
                if (gap != null && index >= gap.Position)
                    chars[position] = 'N';
            }

            return new string(chars);
        }

        /// <summary>
        /// <c>removeLowLongCoverageNodesAndDenounceDubiousReads</c> (<c>-long_cov_cutoff</c>, a cut-off ≥ 0): every node whose long coverage per k-mer (integer quotient) is below it is removed
        /// (<see cref="RemoveNodeAndDenounceDubiousReads"/>), the graph is concatenated, the pass repeated, and concatenated again.
        /// </summary>
        public void RemoveLowLongCoverageNodes(double cutoff, bool[]? dubiousReads, bool renumber = true)
        {
            if (cutoff < 0)
                return;
            for (int pass = 0; pass < 2; pass++)
            {
                for (int id = 1; id <= NodeCount; id++)
                {
                    var node = GetNode(id);
                    if (node == null || node.Length == 0)
                        continue;
                    if (LongCoverage(node) / node.Length < cutoff && !ProtectedByReference(node, pass))
                        RemoveNodeAndDenounceDubiousReads(node, dubiousReads);
                }

                ConcatenateGraph(renumber);
            }
        }
    }
}
