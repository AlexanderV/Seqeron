namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    internal sealed partial class VelvetGraph
    {
        /// <summary>Velvet <c>GapMarker</c> (<c>graph.c</c>): a run of <see cref="Length"/> unknown positions at descriptor index <see cref="Position"/> of the node (kept on the positive strand).</summary>
        internal sealed class GapMarker
        {
            public long Position;
            public long Length;
            public GapMarker? Next;
        }

        private Dictionary<int, GapMarker?>? _gaps;

        /// <summary><c>activateGapMarkers</c> (run2.c calls it before the Pebble rounds).</summary>
        public void ActivateGapMarkers() => _gaps = new Dictionary<int, GapMarker?>();

        /// <summary><c>getGap</c>: the gap list of the node pair (the twin shares the positive node's list).</summary>
        public GapMarker? GetGap(Node node)
        {
            if (_gaps == null)
                return null;
            return _gaps.GetValueOrDefault(Math.Abs(node.Id));
        }

        /// <summary><c>appendGap</c>: <paramref name="length"/> unknown positions after the end of <paramref name="node"/> (before it, in the positive orientation, for a twin); the descriptors grow by <c>addBufferToDescriptor</c> (adenine on the node side, thymine in front of the twin descriptor).</summary>
        public void AppendGap(Node node, long length)
        {
            int id = node.Id;
            var marker = new GapMarker { Length = length };
            if (id > 0)
            {
                marker.Position = node.Length;
                var gaps = _gaps!;
                marker.Next = gaps.GetValueOrDefault(id);
                gaps[id] = marker;
            }
            else
            {
                var gaps = _gaps!;
                for (var tmp = gaps.GetValueOrDefault(-id); tmp != null; tmp = tmp.Next)
                    tmp.Position += length;
                marker.Position = 0;
                marker.Next = gaps.GetValueOrDefault(-id);
                gaps[-id] = marker;
            }

            // addBufferToDescriptor: adenine appended on the node side, thymine (the complement) in front of the twin descriptor
            node.Descriptor += new string('A', (int)length);
            node.Twin.Descriptor = new string('T', (int)length) + node.Twin.Descriptor;
        }

        /// <summary><c>appendNodeGaps</c>: the gaps of <paramref name="source"/> move to <paramref name="destination"/> (before the descriptors are appended); a no-op while the gap markers are not activated.</summary>
        public void AppendNodeGaps(Node destination, Node source)
        {
            if (_gaps == null)
                return;
            int destinationId = destination.Id, sourceId = source.Id;
            if (destinationId > 0 && sourceId > 0)
            {
                for (var m = _gaps.GetValueOrDefault(sourceId); m != null; m = m.Next)
                    m.Position += destination.Length;
            }
            else if (destinationId > 0 && sourceId < 0)
            {
                sourceId = -sourceId;
                for (var m = _gaps.GetValueOrDefault(sourceId); m != null; m = m.Next)
                    m.Position = source.Length + destination.Length - m.Position - m.Length;
            }
            else if (destinationId < 0 && sourceId > 0)
            {
                destinationId = -destinationId;
                for (var m = _gaps.GetValueOrDefault(destinationId); m != null; m = m.Next)
                    m.Position += source.Length;
                for (var m = _gaps.GetValueOrDefault(sourceId); m != null; m = m.Next)
                    m.Position = source.Length - m.Position - m.Length;
            }
            else
            {
                destinationId = -destinationId;
                sourceId = -sourceId;
                for (var m = _gaps.GetValueOrDefault(destinationId); m != null; m = m.Next)
                    m.Position += source.Length;
            }

            var sourceList = _gaps.GetValueOrDefault(sourceId);
            var destinationList = _gaps.GetValueOrDefault(destinationId);
            if (destinationList == null)
                _gaps[destinationId] = sourceList;
            else
            {
                var tail = destinationList;
                while (tail.Next != null)
                    tail = tail.Next;
                tail.Next = sourceList;
            }

            _gaps[sourceId] = null;
        }

        /// <summary><c>sortGapMarkers</c>: every list ascending by position.</summary>
        public void SortGapMarkers()
        {
            if (_gaps == null)
                return;
            foreach (int id in _gaps.Keys.ToList())
            {
                var items = new List<GapMarker>();
                for (var m = _gaps[id]; m != null; m = m.Next)
                    items.Add(m);
                items = items.OrderBy(m => m.Position).ToList();
                for (int i = 0; i < items.Count; i++)
                    items[i].Next = i + 1 < items.Count ? items[i + 1] : null;
                _gaps[id] = items.Count > 0 ? items[0] : null;
            }
        }

        /// <summary>
        /// <c>renumberNodes</c> (<c>graph.c</c>): the live nodes close up the gaps left by destroyed ones, in order; the identifiers, the read-start arrays and the gap lists follow, <see cref="NodeCount"/> shrinks.
        /// </summary>
        public void RenumberNodes()
        {
            int counter = 0;
            int nodes = NodeCount;
            for (int index = 1; index <= nodes; index++)
            {
                var current = _nodes[index];
                if (current == null)
                {
                    counter++;
                    continue;
                }

                if (counter == 0)
                    continue;
                int newIndex = index - counter;
                current.Id = newIndex;
                current.Twin.Id = -newIndex;
                _nodes[newIndex] = current;
                if (_nodeReads != null)
                {
                    foreach (int sign in new[] { 1, -1 })
                    {
                        if (_nodeReads.Remove(sign * index, out var list))
                            _nodeReads[sign * newIndex] = list;
                        else
                            _nodeReads.Remove(sign * newIndex);
                    }
                }

                if (_gaps != null)
                {
                    _gaps[newIndex] = _gaps.GetValueOrDefault(index);
                    _gaps[index] = null;
                }
            }

            if (counter == 0)
                return;
            NodeCount -= counter;
            Array.Resize(ref _nodes, NodeCount + 1);
        }

        /// <summary>The nodes with their read-start arrays and gaps (diagnostic text: <c>id length cov uniq gaps</c>).</summary>
        public List<string> SnapshotGaps()
        {
            var lines = new List<string>();
            foreach (var node in LiveNodes())
            {
                var text = new List<string>();
                for (var m = GetGap(node); m != null; m = m.Next)
                    text.Add($"{m.Position}+{m.Length}");
                lines.Add($"{node.Id} {node.Length} {node.Coverage} {string.Join(",", text)}");
            }

            return lines;
        }
    }
}
