using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    internal sealed partial class VelvetGraph
    {
        /// <summary>
        /// <c>exportGraph</c> (<c>graph.c</c>, the files <c>Graph2</c> after <c>correctGraph</c> and <c>LastGraph</c> at the end of <c>velvetg</c>): the header, a <c>NODE</c> block per node (virtual and original
        /// coverage per category, the node text and the twin text), the <c>ARC</c> lines (each node's arcs and its twin's, stable-sorted by destination id), the <c>SEQ</c> blocks of the long-read / reference markers and the
        /// <c>NR</c> blocks of the read starts (node ids −N … N, every read as id, position, offset).
        /// </summary>
        /// <summary>
        /// <c>sortNodeArcs</c> (<c>graph.c</c>): the arc list of <paramref name="owner"/> in order of increasing destination id (stable merge sort), in place. <c>exportGraph</c> does this to the graph for every node and its twin,
        /// so the <c>Graph2</c> export that <c>velvetg</c> always writes after <c>correctGraph</c> fixes the arc order the Pebble candidate choice (<c>pathIsClear</c>: the first of equally good arcs wins) sees (F1992).
        /// </summary>
        internal static void SortArcs(Node owner)
        {
            var arcs = new List<Arc>();
            for (var arc = owner.FirstArc; arc != null; arc = arc.Next)
                arcs.Add(arc);
            if (arcs.Count == 0)
                return;
            arcs = arcs.OrderBy(a => a.Destination.Id).ToList();
            Arc? previous = null;
            foreach (var arc in arcs)
            {
                arc.Previous = previous;
                if (previous != null)
                    previous.Next = arc;
                previous = arc;
            }

            previous!.Next = null;
            owner.FirstArc = arcs[0];
        }

        /// <summary><see cref="SortArcs"/> on every node and twin of the graph (the arc part of <c>exportGraph</c>).</summary>
        internal void SortAllArcs()
        {
            for (int id = 1; id <= NodeCount; id++)
                if (_nodes[id] is { } node)
                {
                    SortArcs(node);
                    SortArcs(node.Twin);
                }
        }

        public string ExportGraphText(int sequenceCount, bool doubleStranded)
        {
            var sb = new StringBuilder();
            sb.Append(NodeCount).Append('\t').Append(sequenceCount).Append('\t').Append(WordLength).Append('\t').Append(doubleStranded ? 1 : 0).Append('\n');
            for (int id = 1; id <= NodeCount; id++)
            {
                var node = _nodes[id];
                if (node == null)
                    continue;
                sb.Append("NODE\t").Append(id).Append('\t').Append(node.Length);
                for (int cat = 0; cat < Categories; cat++)
                    sb.Append('\t').Append(node.CategoryCoverage[cat]).Append('\t').Append(node.OriginalCategoryCoverage[cat]);
                sb.Append('\n').Append(node.Descriptor).Append('\n').Append(node.Twin.Descriptor).Append('\n');
            }

            for (int id = 1; id <= NodeCount; id++)
            {
                var node = _nodes[id];
                if (node == null)
                    continue;
                foreach (var owner in new[] { node, node.Twin })
                {
                    SortArcs(owner);   // sortNodeArcs: exportGraph sorts the arc lists of the graph itself (F1992)
                    for (var arc = owner.FirstArc; arc != null; arc = arc.Next)
                    {
                        int origin = -arc.Twin.Destination.Id, destination = arc.Destination.Id;
                        if (Math.Abs(destination) < Math.Abs(origin) || (origin == destination && origin < 0))
                            continue;
                        sb.Append("ARC\t").Append(origin).Append('\t').Append(destination).Append('\t').Append(arc.Multiplicity).Append('\n');
                    }
                }
            }

            for (int id = 1; id <= NodeCount; id++)
            {
                var node = _nodes[id];
                if (node == null)
                    continue;
                for (var marker = node.Marker; marker != null; marker = marker.NextInNode)
                {
                    Marker? current;
                    if (marker.SequenceId > 0)
                        current = IsInitial(marker) ? marker : null;
                    else
                        current = IsTerminal(marker) ? marker.Twin : null;
                    if (current == null)
                        continue;
                    sb.Append("SEQ\t").Append(current.SequenceId).Append('\n');
                    for (; current != null; current = current.NextInSequence)
                        sb.Append(current.Node!.Id).Append('\t').Append(GetStartOffset(current)).Append('\t').Append(current.Start).Append('\t').Append(GetFinish(current)).Append('\t').Append(current.FinishOffset).Append('\n');
                }
            }

            if (ReadStartsActivated)
            {
                for (int id = -NodeCount; id <= NodeCount; id++)
                {
                    if (id == 0 || !_nodeReads!.TryGetValue(id, out var reads) || reads.Count == 0)
                        continue;
                    sb.Append("NR\t").Append(id).Append('\t').Append(reads.Count).Append('\n');
                    foreach (var r in reads)
                        sb.Append(r.ReadId).Append('\t').Append(r.Position).Append('\t').Append(r.Offset).Append('\n');
                }
            }

            return sb.ToString();
        }

        private static string F6(double value) => value.ToString("F6", CultureInfo.InvariantCulture);

        /// <summary>The arc counter <c>stats.txt</c> prints (F1653): <c>createAnalogousArc</c> of an arc into the node's own twin (a palindromic hairpin) adds the arc and its twin to the same list head and the counter twice, so the printed
        /// number is the list length plus one per such self-twin arc (real velvetg 1.2.10: node of length 2 with the arcs -1 -> 6, -3 -> 6, 6 -> -6 prints out 2 in 2; <c>LastGraph</c> lists the one arc once).</summary>
        private static int StatsArcCount(Node node)
        {
            int count = node.ArcCount;
            for (var arc = node.FirstArc; arc != null; arc = arc.Next)
                if (arc.Twin == arc)
                    count++;
            return count;
        }

        /// <summary><c>displayGeneralStatistics</c> (<c>stats.txt</c>): per node id, length, out and in arcs, long-read coverage, short coverage and original coverage per category, number of markers, and the number of read starts per category (N/A without read tracking).</summary>
        public string ExportStatsText(IReadOnlyList<int> readCategories)
        {
            var sb = new StringBuilder("ID\tlgth\tout\tin\tlong_cov");
            for (int cat = 0; cat < Categories; cat++)
                sb.Append("\tshort").Append(cat + 1).Append("_cov\tshort").Append(cat + 1).Append("_Ocov");
            sb.Append("\tlong_nb");
            for (int cat = 0; cat < Categories; cat++)
                sb.Append("\tshort").Append(cat + 1).Append("_nb");
            sb.Append('\n');
            for (int id = 1; id <= NodeCount; id++)
            {
                var node = _nodes[id];
                if (node == null)
                    continue;
                sb.Append(id).Append('\t').Append(node.Length).Append('\t').Append(StatsArcCount(node)).Append('\t').Append(StatsArcCount(node.Twin));
                if (node.Length > 0)
                {
                    sb.Append('\t').Append(F6(LongCoverage(node) / (double)node.Length));
                    for (int cat = 0; cat < Categories; cat++)
                        sb.Append('\t').Append(F6(node.CategoryCoverage[cat] / (double)node.Length)).Append('\t').Append(F6(node.OriginalCategoryCoverage[cat] / (double)node.Length));
                }
                else
                {
                    sb.Append("\tInf");
                    for (int cat = 0; cat < Categories; cat++)
                        sb.Append("\tInf\tInf");
                }

                int markers = 0;
                for (var marker = node.Marker; marker != null; marker = marker.NextInNode)
                    markers++;
                sb.Append('\t').Append(markers);
                if (!ReadStartsActivated)
                {
                    for (int cat = 0; cat < Categories; cat++)
                        sb.Append("\tN/A");
                }
                else
                {
                    var counts = new int[Categories];
                    if (GetNodeReads(node) is { } array)
                        foreach (var read in array)
                            counts[readCategories[read.ReadId - 1] / 2]++;
                    foreach (int count in counts)
                        sb.Append('\t').Append(count);
                }

                sb.Append('\n');
            }

            return sb.ToString();
        }

        /// <summary><c>expandNodeFragment</c> (<c>graph.c</c>): the node text from <paramref name="start"/> to <paramref name="finish"/>, preceded by the k − 1 nucleotides the twin holds before it (when the fragment is at least k − 1 long).</summary>
        public string ExpandNodeFragment(Node node, long start, long finish)
        {
            long length = finish - start;
            int shift = WordLength - 1;
            var sb = new StringBuilder();
            if (length >= shift)
            {
                for (int index = 0; index < shift; index++)
                    sb.Append(Complement(node.Twin.Descriptor[(int)(node.Twin.Length - start - index - 1)]));
            }

            for (long index = 0; index < length; index++)
                sb.Append(node.Descriptor[(int)(start + index)]);
            return sb.ToString();
        }


        /// <summary>The contig-alignment lines of <c>exportLongNodeMappings</c> for one reference-coordinate table (<paramref name="references"/>, ids 1 … n, as <see cref="VelvetReferenceCoordinate"/>).</summary>
        public string ExportAlignmentsText(long minKmers, IReadOnlyList<VelvetReferenceCoordinate> references)
        {
            var sb = new StringBuilder();
            int wordLength = WordLength;
            foreach (var node in LiveNodes())
            {
                if (node.Length < minKmers)
                    continue;
                sb.Append(">contig_").Append(node.Id).Append('\n');
                var rows = new List<(long Start, long Finish, int Id, long RefStart, long RefFinish)>();
                for (var marker = node.Marker; marker != null; marker = marker.NextInNode)
                    if (IsReference(marker.SequenceId))
                        rows.Add((GetStartOffset(marker), node.Length - marker.FinishOffset, marker.SequenceId, marker.Start, GetFinish(marker)));
                foreach (var m in rows.OrderBy(r => r.Start))   // qsort on the start only; glibc's merge sort is stable
                {
                    var coord = references[Math.Abs(m.Id) - 1];
                    long start, finish;
                    if (m.Id > 0)
                    {
                        if (coord.Positive)
                        {
                            start = coord.Start + m.RefStart;
                            finish = coord.Start + m.RefFinish + wordLength - 2;
                        }
                        else
                        {
                            start = coord.Finish - m.RefStart + wordLength - 1;
                            finish = coord.Finish - m.RefFinish + 1;
                        }
                    }
                    else if (coord.Positive)
                    {
                        start = coord.Start + m.RefStart + wordLength - 1;
                        finish = coord.Start + m.RefFinish + 1;
                    }
                    else
                    {
                        start = coord.Finish - m.RefStart;
                        finish = coord.Finish - m.RefFinish + wordLength;
                    }

                    sb.Append(m.Start + 1).Append('\t').Append(m.Finish + wordLength - 1).Append('\t').Append(coord.Name).Append('\t').Append(start).Append('\t').Append(finish).Append('\n');
                }
            }

            return sb.ToString();
        }

        /// <summary>
        /// <c>exportAMOSContigs</c> (<c>velvet_asm.afg</c>): the <c>LIB</c> blocks of the libraries with a known insert length, the <c>FRG</c> blocks and the <c>RED</c> blocks of the reads, then for every node of
        /// at least <paramref name="minKmers"/> k-mers one <c>CTG</c> per gap-free stretch (the gaps of the node split it; a <c>SCF</c> block lists the stretches) with the long-read markers and the read starts of the node and its twin.
        /// </summary>
        public string ExportAmosText(IReadOnlyList<string> reads, IReadOnlyList<int> categories, IReadOnlyList<long> insertLength, IReadOnlyList<long> insertDeviation, long minKmers)
        {
            var sb = new StringBuilder();
            int wordShift = WordLength - 1;
            for (int cat = 0; cat <= Categories; cat++)
            {
                long distance = insertLength[cat];
                if (distance == -1)
                    continue;
                double variance = (double)insertDeviation[cat] * insertDeviation[cat];
                sb.Append("{LIB\niid:").Append(cat + 1).Append("\n{DST\nmea:").Append(distance).Append("\nstd:").Append((long)Math.Sqrt(variance)).Append("\n}\n}\n");
            }

            bool Paired(int index) => categories[index - 1] % 2 != 0 && insertLength[categories[index - 1] / 2] >= 0;
            int fragment = 1;
            while (fragment <= reads.Count)
            {
                if (Paired(fragment))
                {
                    sb.Append("{FRG\nlib:").Append(categories[fragment - 1] / 2 + 1).Append("\nrds:").Append(fragment).Append(',').Append(fragment + 1)
                        .Append("\neid:").Append(fragment).Append("\niid:").Append(fragment).Append("\ntyp:I\n}\n");
                    fragment++;
                }

                fragment++;
            }

            int read = 1;
            while (read <= reads.Count)
            {
                if (Paired(read))
                {
                    AppendAmosRead(sb, reads[read - 1], read, read);
                    read++;
                    AppendAmosRead(sb, reads[read - 1], read, read - 1);
                }
                else
                {
                    AppendAmosRead(sb, reads[read - 1], read, -1);
                }

                read++;
            }

            int iid = 1;
            foreach (var node in LiveNodes())
            {
                if (node.Length < minKmers)
                    continue;
                long start = 0;
                int smallIndex = 0;
                int contigIndex = iid;
                var gaps = new List<GapMarker>();
                for (var gap = GetGap(node); gap != null; gap = gap.Next)
                    gaps.Add(gap);
                foreach (var gap in gaps)
                {
                    AppendAmosContig(sb, reads, node, start, gap.Position, iid++, smallIndex++);
                    start = gap.Position + gap.Length;
                }

                AppendAmosContig(sb, reads, node, start, node.Length, iid++, smallIndex);
                if (gaps.Count == 0)
                    continue;
                start = 0;
                sb.Append("{SCF\neid:").Append(node.Id).Append('\n');
                foreach (var gap in gaps)
                {
                    sb.Append("{TLE\noff:").Append(start).Append("\nclr:0,").Append(gap.Position - start + wordShift).Append("\nsrc:").Append(contigIndex++).Append("\n}\n");
                    start = gap.Position + gap.Length;
                }

                sb.Append("{TLE\noff:").Append(start).Append("\nclr:0,").Append(node.Length - start).Append("\nsrc:").Append(contigIndex).Append("\n}\n}\n");
            }

            return sb.ToString();
        }

        private static void AppendAmosRead(StringBuilder sb, string read, int index, int fragment)
        {
            sb.Append("{RED\niid:").Append(index).Append("\neid:").Append(index).Append('\n');
            if (fragment > 0)
                sb.Append("frg:").Append(fragment).Append('\n');
            for (int pass = 0; pass < 2; pass++)
            {
                sb.Append(pass == 0 ? "seq:\n" : "qlt:\n");
                for (int start = 0; start <= read.Length; start += 60)
                    sb.Append(read.AsSpan(start, Math.Min(60, read.Length - start))).Append('\n');
                sb.Append(".\n");
            }

            sb.Append("}\n");
        }

        private void AppendAmosContig(StringBuilder sb, IReadOnlyList<string> reads, Node node, long contigStart, long contigFinish, int iid, int internalIndex)
        {
            int wordShift = WordLength - 1;
            string text = ExpandNodeFragment(node, contigStart, contigFinish);
            long length = contigFinish - contigStart + wordShift;
            sb.Append("{CTG\niid:").Append(iid).Append("\neid:").Append(node.Id).Append('-').Append(internalIndex).Append('\n');
            for (int pass = 0; pass < 2; pass++)
            {
                sb.Append(pass == 0 ? "seq:\n" : "qlt:\n");
                for (long start = 0; start <= length; start += 60)
                {
                    int from = (int)Math.Min(start, text.Length);
                    sb.Append(text.AsSpan(from, Math.Min(60, text.Length - from))).Append('\n');
                }

                sb.Append(".\n");
            }

            for (var marker = node.Marker; marker != null; marker = marker.NextInNode)
            {
                if (GetStartOffset(marker) >= contigFinish || marker.FinishOffset > node.Length - contigStart)
                    continue;
                long sequenceStart = marker.Start;
                if (contigStart > GetStartOffset(marker))
                    sequenceStart += marker.SequenceId > 0 ? contigStart - GetStartOffset(marker) : -(contigStart - GetStartOffset(marker));
                long sequenceFinish = GetFinish(marker);
                if (node.Length - contigFinish > marker.FinishOffset)
                    sequenceFinish += marker.SequenceId > 0 ? -(node.Length - contigFinish - marker.FinishOffset) : node.Length - contigFinish - marker.FinishOffset;
                if (marker.SequenceId > 0)
                    sequenceFinish += wordShift;
                else
                    sequenceStart += wordShift;
                sb.Append("{TLE\nsrc:").Append(Math.Abs(marker.SequenceId)).Append("\noff:").Append(GetStartOffset(marker) > contigStart ? GetStartOffset(marker) - contigStart : 0)
                    .Append("\nclr:").Append(sequenceStart).Append(',').Append(sequenceFinish).Append("\n}\n");
            }

            if (ReadStartsActivated)
            {
                if (GetNodeReads(node) is { } forward)
                {
                    foreach (var read in forward)
                    {
                        long offset = read.Position - read.Offset;
                        int readLength = reads[read.ReadId - 1].Length;
                        if (read.Position == -1 || offset >= contigFinish || offset + readLength < contigStart)
                            continue;
                        sb.Append("{TLE\nsrc:").Append(read.ReadId).Append("\noff:").Append(offset - contigStart).Append("\nclr:0,").Append(readLength).Append("\n}\n");
                    }
                }

                if (GetNodeReads(node.Twin) is { } reverse)
                {
                    foreach (var read in reverse)
                    {
                        int readLength = reads[read.ReadId - 1].Length;
                        long offset = node.Length - read.Position + read.Offset - readLength + wordShift;
                        if (read.Position == -1 || offset >= contigFinish || offset + readLength < contigStart)
                            continue;
                        sb.Append("{TLE\nsrc:").Append(read.ReadId).Append("\noff:").Append(offset - contigStart).Append("\nclr:").Append(readLength).Append(",0\n}\n");
                    }
                }
            }

            sb.Append("}\n");
        }
    }

    /// <summary>One entry of the reference-coordinate table <c>exportLongNodeMappings</c> builds from the <c>Sequences</c> file (<c>collectReferenceCoords</c>): <see cref="Name"/>, the stretch <see cref="Start"/> ≤ <see cref="Finish"/> (1 and −1 for a whole sequence) and its strand.</summary>
    internal sealed record VelvetReferenceCoordinate(string Name, long Start, long Finish, bool Positive)
    {
        /// <summary>
        /// The table of the <c>Sequences</c> header lines Velvet writes for the references: <c>&gt;name\tid\t6</c>, the name being the FASTA header up to its first blank. A line with a colon is split at <c>:</c> and <c>-</c>
        /// (<c>name:start-finish</c>, start &gt; finish = reverse strand), any other line keeps everything after the <c>&gt;</c>, so the tab-separated id and category stay in the name, as in the real <c>contig-alignments.psa</c>.
        /// </summary>
        public static List<VelvetReferenceCoordinate> FromFastaHeaders(IReadOnlyList<string> headers)
        {
            var result = new List<VelvetReferenceCoordinate>(headers.Count);
            for (int i = 0; i < headers.Count; i++)
            {
                string header = headers[i].TrimStart('>');
                int blank = header.IndexOfAny([' ', '\t']);
                string line = ">" + (blank < 0 ? header : header[..blank]) + "\t" + (i + 1) + "\t6";
                if (line.Contains(':'))
                {
                    var t = line.Split([':', '-', '\r', '\n'], StringSplitOptions.RemoveEmptyEntries);
                    string name = t[0][1..];
                    long a = ParseLeadingInteger(t[1]), b = ParseLeadingInteger(t[2]);
                    result.Add(a <= b ? new VelvetReferenceCoordinate(name, a, b, true) : new VelvetReferenceCoordinate(name, b, a, false));
                }
                else
                {
                    result.Add(new VelvetReferenceCoordinate(line[1..], 1, -1, true));
                }
            }

            return result;
        }

        private static long ParseLeadingInteger(string s)
        {
            int n = 0;
            while (n < s.Length && char.IsDigit(s[n]))
                n++;
            return n == 0 ? 0 : long.Parse(s.AsSpan(0, n), CultureInfo.InvariantCulture);
        }
    }
}
