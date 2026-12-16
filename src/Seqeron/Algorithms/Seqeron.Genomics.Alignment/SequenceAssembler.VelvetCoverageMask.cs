namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    /// <summary>
    /// Velvet 1.2.10 <c>velvetg -coverage_mask</c> (<c>graphStats.c</c>: <c>getShortReadCoords</c>, <c>getShortReadTwinCoords</c>, <c>getLongReadCoords</c>,
    /// <c>sortCoords</c>, <c>lowCoverageRegions</c>, <c>exportLongNodeSequence</c>): the regions of a node that fewer than <c>cutoff</c> read positions cover are written in
    /// lower case. A short-read marker gives one interval (start = marker position, stop = start − offset + read length in k-mers − 1), the twin node's markers give the intervals
    /// seen from the other strand, a (non-reference) long read gives (start offset, node length − 1 − finish offset), a reference marker the empty interval (−5, −10).
    /// The two sorted coordinate lists are walked exactly as in C, including its asymmetric first-region handling (<c>lastRegion</c> null).
    /// </summary>
    internal static class VelvetCoverageMask
    {
        /// <summary>
        /// The lower-case walk of <c>exportLongNodeSequence</c> for the k-mer indices 1 … <paramref name="nodeLength"/> (position − k + 1 of the spelled text): a region is dropped once the index reaches
        /// its finish, an index at or after the start of the current region is masked.
        /// </summary>
        internal static bool[] CaseMask(IReadOnlyList<(long Start, long Finish)> regions, long nodeLength)
        {
            var masked = new bool[nodeLength];
            int region = 0;
            for (long index = 1; index <= nodeLength; index++)
            {
                while (region < regions.Count && index >= regions[region].Finish)
                    region++;
                masked[index - 1] = region < regions.Count && index >= regions[region].Start;
            }

            return masked;
        }

        /// <summary>The mask regions [start, finish) of <c>lowCoverageRegions</c> (finish = node length for a region left open).</summary>
        internal static List<(long Start, long Finish)> LowCoverageRegions(long[] starts, long[] stops, long cutoff, long nodeLength)
        {
            int length = starts.Length;
            int indexStart = 0, indexStop = 0;
            long currentValue = 0;
            var regions = new List<(long Start, long Finish)>();
            bool openMask = false;

            while (indexStart < length && indexStop < length)
            {
                if (starts[indexStart] == stops[indexStop])
                {
                    indexStart++;
                    indexStop++;
                }
                else if (starts[indexStart] < stops[indexStop])
                {
                    if (currentValue == cutoff - 1 && regions.Count > 0)
                    {
                        regions[^1] = (regions[^1].Start, starts[indexStart] - 1);
                        openMask = false;
                    }

                    currentValue++;
                    indexStart++;
                }
                else
                {
                    if (currentValue == cutoff && stops[indexStop] != nodeLength)
                    {
                        regions.Add((stops[indexStop], stops[indexStop]));
                        openMask = true;
                    }

                    currentValue--;
                    indexStop++;
                }
            }

            while (indexStart < length)
            {
                if (currentValue == cutoff - 1 && regions.Count > 0)
                {
                    regions[^1] = (regions[^1].Start, starts[indexStart] - 1);
                    openMask = false;
                }
                else if (currentValue >= cutoff)
                {
                    break;
                }

                currentValue++;
                indexStart++;
            }

            while (indexStop < length)
            {
                if (currentValue == cutoff + 1)
                {
                    regions.Add((stops[indexStop], stops[indexStop]));
                    openMask = true;
                }
                else if (currentValue < cutoff)
                {
                    break;
                }

                currentValue--;
                indexStop++;
            }

            if (openMask)
                regions[^1] = (regions[^1].Start, nodeLength);
            return regions;
        }
    }

    /// <summary><c>findLowCoverageRegions</c>: the read intervals of <paramref name="node"/> (short reads, short reads of its twin, long-read markers) and the low-coverage regions they leave.</summary>
    internal static List<(long Start, long Finish)> FindLowCoverageRegions(VelvetGraph graph, VelvetGraph.Node node, long cutoff, Func<int, bool>? isReference = null)
    {
        var starts = new List<long>();
        var stops = new List<long>();
        var reads = graph.GetNodeReads(node);
        if (reads != null)
            foreach (var marker in reads)
            {
                long start = marker.Position;
                starts.Add(start);
                stops.Add(start - marker.Offset + graph.SequenceLengths[marker.ReadId - 1] - 1);
            }

        var twinReads = graph.GetNodeReads(node.Twin);
        if (twinReads != null)
            foreach (var marker in twinReads)
            {
                long stop = node.Length - 1 - marker.Position;
                stops.Add(stop);
                starts.Add(stop + marker.Offset - graph.SequenceLengths[marker.ReadId - 1] + 1);
            }

        for (var marker = node.Marker; marker != null; marker = marker.NextInNode)
        {
            if (isReference == null || !isReference(Math.Abs(marker.SequenceId)))
            {
                starts.Add(VelvetGraph.GetStartOffset(marker));
                stops.Add(node.Length - 1 - marker.FinishOffset);
            }
            else
            {
                starts.Add(-5);
                stops.Add(-10);
            }
        }

        starts.Sort();
        stops.Sort();
        return VelvetCoverageMask.LowCoverageRegions(starts.ToArray(), stops.ToArray(), cutoff, node.Length);
    }
}
