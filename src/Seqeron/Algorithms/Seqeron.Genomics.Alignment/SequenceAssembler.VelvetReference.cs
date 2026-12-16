namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    /// <summary>
    /// Reference sequences of <c>velveth -reference</c> (category <c>REFERENCE</c> = 2 * CATEGORIES + 2): the first <see cref="Count"/> sequences of the read list. <see cref="Masks"/> holds,
    /// per reference, the runs of non-ACGT characters (<c>scanReferenceSequences</c>: an 'N' run is a <c>Mask</c> with start and last position); the k-mers around them are not hashed.
    /// </summary>
    internal sealed record VelvetReferences(int Count, IReadOnlyList<IReadOnlyList<(int Start, int Finish)>> Masks)
    {
        /// <summary>The masks of the raw reference sequences (every character other than A, C, G, T in either case is the 'N' of <c>readSet.c</c>).</summary>
        public static VelvetReferences FromRaw(IReadOnlyList<string> rawReferences)
        {
            var masks = new List<IReadOnlyList<(int Start, int Finish)>>(rawReferences.Count);
            foreach (string raw in rawReferences)
            {
                var runs = new List<(int Start, int Finish)>();
                bool open = false;
                for (int i = 0; i < raw.Length; i++)
                {
                    char c = char.ToUpperInvariant(raw[i]);
                    if (c is 'A' or 'C' or 'G' or 'T')
                    {
                        open = false;
                    }
                    else if (open)
                    {
                        runs[^1] = (runs[^1].Start, i);
                    }
                    else
                    {
                        runs.Add((i, i));
                        open = true;
                    }
                }

                masks.Add(runs);
            }

            return new VelvetReferences(rawReferences.Count, masks);
        }
    }

    /// <summary>One line of the <c>SEQ</c> blocks of the <c>PreGraph</c> file: the reference stretch [<see cref="ReferenceStart"/>, + <see cref="Length"/>) lies on pre-node <see cref="NodeId"/> (signed) from its k-mer <see cref="NodeStart"/>.</summary>
    internal readonly record struct VelvetReferenceMapping(int ReferenceId, int NodeId, long NodeStart, long ReferenceStart, long Length);

    /// <summary>The reference k-mer table of <c>splayTable.c</c> (<c>KmerOccurenceTable</c>): canonical k-mer to its (signed reference id, k-mer index) occurrences, and the read lookups that use it.</summary>
    private sealed class VelvetReferenceKmers
    {
        private readonly Dictionary<string, List<(int Seq, int Pos)>> _table = new(StringComparer.Ordinal);
        private readonly int _k;

        public VelvetReferenceKmers(IReadOnlyList<string> sequences, VelvetReferences references, int k)
        {
            _k = k;
            for (int sid = 1; sid <= references.Count; sid++)
                Record(sequences[sid - 1], references.Masks[sid - 1], sid);
        }

        /// <summary><c>countReferenceKmers</c> > 0: Velvet allocates the table only then.</summary>
        public static bool AnyKmer(IReadOnlyList<string> sequences, VelvetReferences references, int k)
        {
            for (int sid = 1; sid <= references.Count; sid++)
                if (sequences[sid - 1].Length >= k)
                    return true;
            return false;
        }

        /// <summary><c>inputReferenceIntoSplayTable</c>: every k-mer is recorded under its canonical strand except those the N masks cover (a mask hides the k-mers ending from k - 1 before its start up to k - 1 after its finish).</summary>
        private void Record(string reference, IReadOnlyList<(int Start, int Finish)> masks, int sid)
        {
            int k = _k;
            if (reference.Length < k)
                return;
            int mask = 0;
            int kmerIndex = 0;
            for (int r = k - 1; r < reference.Length; r++, kmerIndex++)
            {
                if (mask < masks.Count && masks[mask].Start - k + 1 <= r)
                {
                    while (mask < masks.Count && masks[mask].Finish + k - 1 < r)
                        mask++;
                    if (mask < masks.Count && masks[mask].Finish + k - 1 >= r)
                        continue;
                }

                string word = reference.Substring(r - k + 1, k);
                string anti = ReverseComplement(word);
                bool direct = string.CompareOrdinal(word, anti) <= 0;
                string canonical = direct ? word : anti;
                if (!_table.TryGetValue(canonical, out var list))
                    _table[canonical] = list = new List<(int, int)>();
                list.Add((direct ? sid : -sid, kmerIndex));
            }
        }

        private bool TryGet(string canonical, out List<(int Seq, int Pos)> occurrences) => _table.TryGetValue(canonical, out occurrences!);

        /// <summary>
        /// <c>computeClearHSPs</c> (reads without mapping information): the unambiguous reference k-mers of the read (the k-mers that occur once in the references) as signed reference id and
        /// "coordinate" (<c>hitPosition - readIndex</c>, for a reverse hit <c>hitPosition + readIndex - length + 1</c>); the first k-mer after a poly-A / poly-T start is the first to be looked
        /// at, and a break of continuity blanks the next k - 1 positions (coordinate -1: they go through the splay tree).
        /// </summary>
        public (int[] Ids, int[] Coords) ClearHsps(string read)
        {
            int k = _k, length = read.Length;
            var ids = new int[length];
            var coords = new int[length];
            if (length < k)
                return (ids, coords);
            int idx = k - 1;
            while (idx < length && IsPolyWindow(read, idx))
                idx++;
            while (idx < length)
            {
                string word = read.Substring(idx - k + 1, k);
                string anti = ReverseComplement(word);
                bool direct = string.CompareOrdinal(word, anti) <= 0;
                (int Seq, int Pos) hit = default;
                bool hasHit = false;
                if (TryGet(direct ? word : anti, out var occurrences) && occurrences.Count == 1)
                {
                    hit = occurrences[0];
                    hasHit = true;
                }

                if (hasHit)
                    ids[idx] = direct ? hit.Seq : -hit.Seq;
                if (ids[idx] != 0)
                    coords[idx] = ids[idx] > 0 ? hit.Pos - idx : hit.Pos + idx - length + 1;
                if (ids[idx - 1] != 0 && (ids[idx] != ids[idx - 1] || coords[idx] != coords[idx - 1]))
                {
                    ids[idx] = 0;
                    coords[idx] = -1;
                    idx++;
                    for (int penalty = 0; penalty < k - 1 && idx < length; penalty++)
                    {
                        ids[idx] = 0;
                        coords[idx] = -1;
                        idx++;
                    }
                }
                else
                {
                    idx++;
                }
            }

            return (ids, coords);
        }

        /// <summary>The "Kill silly poly-T beginnings" test: the k-mer window read so far (k - 1 nucleotides for the first one, zero-padded) is all A or the reverse complement is (all T).</summary>
        private bool IsPolyWindow(string read, int idx)
        {
            int lo = Math.Max(0, idx - _k);
            bool allA = true, allT = true;
            for (int i = lo; i < idx; i++)
            {
                if (read[i] != 'A')
                    allA = false;
                if (read[i] != 'T')
                    allT = false;
            }

            return allA || allT;
        }

        /// <summary>
        /// The reference branch of <c>findOrInsertOccurenceInSplayTable</c>: false = the k-mer goes through the splay tree (the caller inserts / finds it). <paramref name="seqId"/> and
        /// <paramref name="coord"/> carry the read's own (signed) id and write coordinate in, the annotation target out. <paramref name="position"/> is the argument <c>getNearestHSPIndex</c>
        /// is given: Velvet passes <c>*position</c>, the write coordinate of the read (not the read index).
        /// </summary>
        public bool TryResolve(string canonical, bool direct, int idx, int length, int[] ids, int[] coords, ref int seqId, ref int coord)
        {
            if (ids[idx] != 0)
            {
                seqId = direct ? ids[idx] : -ids[idx];
                coord = ids[idx] > 0 ? coords[idx] + idx : coords[idx] - idx + length - 1;
                return true;
            }

            if (coords[idx] != 0)
                return false;
            if (!TryGet(canonical, out var occurrences))
                return false;
            if (occurrences.Count == 1)
            {
                seqId = occurrences[0].Seq;
                coord = occurrences[0].Pos;
                return true;
            }

            int hsp = NearestHspIndex(coord, ids, length);
            if (hsp > 0)
            {
                var best = MostAppropriateHit(idx, length, direct, occurrences, ids[hsp], coords[hsp]);
                if (best is { } hit)
                {
                    seqId = hit.Seq;
                    coord = hit.Pos;
                    return true;
                }
            }

            return false;
        }

        /// <summary><c>getNearestHSPIndex</c>, as written.</summary>
        private static int NearestHspIndex(int position, int[] ids, int length)
        {
            int back = 1;
            for (; position - back > 0; back++)
                if (ids[position - back] != 0)
                    break;
            int front = 1;
            for (; position + front < length; front++)
                if (ids[position + front] != 0)
                    break;
            if (back == position && position + front == length)
                return -1;
            if (back == position)
                return position + front;
            if (front + position == length)
                return position - back;
            return back < front ? position - back : position + front;
        }

        /// <summary><c>getMostAppropriateHit</c> with one mapping (the anchoring HSP): the occurrence on the HSP's sequence and strand whose position is the expected one; two of them = no answer.</summary>
        private (int Seq, int Pos)? MostAppropriateHit(int readCoord, int readLength, bool direct, List<(int Seq, int Pos)> occurrences, int mapSeq, int mapCoord)
        {
            (int Seq, int Pos)? best = null;
            foreach (var current in occurrences)
            {
                if ((direct && current.Seq != mapSeq) || (!direct && current.Seq != -mapSeq))
                    continue;
                int expected = mapSeq < 0 ? mapCoord + readLength - readCoord - 1 : mapCoord + readCoord - _k + 1;
                int error = current.Pos - expected;
                if (error < 1 && error > -1)
                {
                    if (best != null)
                        return null;
                    best = current;
                }
            }

            return best;
        }
    }

    private sealed partial class VelvetReadGraphBuilder
    {
        /// <summary><c>PreMarker</c> (<c>preGraph.c</c>): a stretch of a reference on a pre-node, chained with its neighbours along the reference.</summary>
        private sealed class PreMarker
        {
            public PreMarker? Previous, Next;
            public long ReferenceStart;
            public long Length;
            public long PreNodeStart;
            public int PreNodeId;
            public int ReferenceId;
        }

        private enum MarkerJoin { HeadToTail, HeadToHead, TailToTail, TailToHead }

        private List<List<PreMarker>>? _nodeMarkers;

        private bool ReferenceMarkersActive => _nodeMarkers != null;

        /// <summary><c>hasPreMarkers</c>.</summary>
        private bool HasPreMarkers(int id) => _nodeMarkers![Math.Abs(id)].Count > 0;

        /// <summary><c>allocatePreMarkerCountSpace_pg</c> / <c>allocatePreMarkerSpace_pg</c>.</summary>
        private void AllocateMarkers()
        {
            _nodeMarkers = new List<List<PreMarker>>(Count + 1);
            for (int i = 0; i <= Count; i++)
                _nodeMarkers.Add(new List<PreMarker>());
        }

        /// <summary><c>addPreMarker_pg</c>.</summary>
        private PreMarker AddPreMarker(int nodeId, int sequenceId, ref long start, PreMarker? previous)
        {
            var marker = new PreMarker
            {
                Previous = previous,
                ReferenceStart = start,
                Length = _length[nodeId],
                PreNodeStart = 0,
                PreNodeId = nodeId,
                ReferenceId = sequenceId,
            };
            if (previous != null)
                previous.Next = marker;
            _nodeMarkers![nodeId].Add(marker);
            start += marker.Length;
            return marker;
        }

        /// <summary><c>createPreMarkers</c> for the references (their roadmaps have no annotations: one marker per internal pre-node).</summary>
        private void CreatePreMarkers(int referenceCount, int[] chains, int total, int sequenceCount)
        {
            AllocateMarkers();
            for (int sid = 1; sid <= referenceCount; sid++)
            {
                long position = 0;
                PreMarker? previous = null;
                int next = ChooseNextInternal(chains[sid] - 1, sid, chains, total, sequenceCount);
                while (next != 0)
                {
                    previous = AddPreMarker(next, sid, ref position, previous);
                    next = ChooseNextInternal(next, sid, chains, total, sequenceCount);
                }
            }
        }

        private static int ChooseNextInternal(int current, int sid, int[] chains, int total, int sequenceCount)
        {
            if (current >= total)
                return 0;
            if (sid >= sequenceCount)
                return current + 1;
            return current + 1 < chains[sid + 1] ? current + 1 : 0;
        }

        /// <summary><c>concatenateReferenceMarkers_pg</c>: the markers of pre-node <paramref name="bId"/> (signed: the end at which it joins) go to <paramref name="aId"/> (signed likewise).</summary>
        private void ConcatenateReferenceMarkers(int aId, int bId, long totalOffset)
        {
            if (!ReferenceMarkersActive)
                return;
            if (aId > 0 && bId > 0)
                ConcatenateMarkers(MarkerJoin.HeadToTail, aId, bId, totalOffset);
            else if (aId > 0)
                ConcatenateMarkers(MarkerJoin.HeadToHead, aId, -bId, totalOffset);
            else if (bId > 0)
                ConcatenateMarkers(MarkerJoin.TailToTail, -aId, bId, totalOffset);
            else
                ConcatenateMarkers(MarkerJoin.TailToHead, -aId, -bId, totalOffset);
        }

        /// <summary>
        /// <c>concatenateReferenceMarkers_{H2T,H2H,T2T,T2H}_pg</c> (one body, the four texts differ in three places): a marker of A whose neighbour along the reference is on B absorbs it
        /// (length, and for the other direction the reference start; T2T / T2H take the pre-node start of the absorbed one), the other markers of A at the tail join shift by B's length, and
        /// the markers of B that were not absorbed move to A (H2T: start + length of A; H2H / T2T: reversed strand and mirrored start; T2H: as they are).
        /// </summary>
        private void ConcatenateMarkers(MarkerJoin join, int a, int b, long totalOffset)
        {
            var listA = _nodeMarkers![a];
            var listB = _nodeMarkers[b];
            int countA = listA.Count;
            long lengthA = _length[a] + totalOffset;
            long lengthB = _length[b];
            bool headOfA = join is MarkerJoin.HeadToTail or MarkerJoin.HeadToHead;
            bool sameSense = join is MarkerJoin.HeadToTail or MarkerJoin.TailToHead;
            for (int index = 0; index < countA; index++)
            {
                var markerA = listA[index];
                bool forward = headOfA ? markerA.PreNodeId > 0 : markerA.PreNodeId < 0;
                var next = forward ? markerA.Next : markerA.Previous;
                int expected = Math.Sign(markerA.PreNodeId) * (sameSense ? b : -b);
                if (next == null || next.PreNodeId != expected)
                {
                    if (!headOfA)
                        markerA.PreNodeStart += lengthB;
                    continue;
                }

                next.ReferenceId = 0;
                next.PreNodeId = 0;
                markerA.Length += next.Length;
                if (join == MarkerJoin.TailToTail)
                    markerA.PreNodeStart = lengthB - next.PreNodeStart - next.Length;
                else if (join == MarkerJoin.TailToHead)
                    markerA.PreNodeStart = next.PreNodeStart;
                if (forward)
                {
                    markerA.Next = next.Next;
                    if (next.Next != null)
                        next.Next.Previous = markerA;
                }
                else
                {
                    markerA.Previous = next.Previous;
                    if (next.Previous != null)
                        next.Previous.Next = markerA;
                    markerA.ReferenceStart = next.ReferenceStart;
                }

                next.Next = null;
                next.Previous = null;
            }

            foreach (var marker in listB.Where(m => m.ReferenceId != 0).ToList())
            {
                marker.PreNodeId = marker.PreNodeId > 0 ? a : -a;
                switch (join)
                {
                    case MarkerJoin.HeadToTail:
                        marker.PreNodeStart += lengthA;
                        break;
                    case MarkerJoin.HeadToHead:
                        marker.PreNodeId = -marker.PreNodeId;
                        marker.PreNodeStart = lengthA + lengthB - marker.PreNodeStart - marker.Length;
                        break;
                    case MarkerJoin.TailToTail:
                        marker.PreNodeId = -marker.PreNodeId;
                        marker.PreNodeStart = lengthB - marker.PreNodeStart - marker.Length;
                        break;
                }

                listA.Add(marker);
            }

            listB.Clear();
        }

        /// <summary><c>renumberPreNodes_pg</c> for the markers: the lists follow their pre-node, the signed ids are re-mapped.</summary>
        private void RenumberMarkers(List<int> alive, Dictionary<int, int> map)
        {
            if (_nodeMarkers == null)
                return;
            var lists = new List<List<PreMarker>> { new() };
            foreach (int old in alive)
            {
                var list = _nodeMarkers[old];
                foreach (var marker in list)
                    marker.PreNodeId = Math.Sign(marker.PreNodeId) * map[Math.Abs(marker.PreNodeId)];
                lists.Add(list);
            }

            _nodeMarkers = lists;
        }

        /// <summary><c>exportPreReference_pg</c>: the reference-to-pre-node mappings of every reference, each reference's chain from its first marker.</summary>
        public List<VelvetReferenceMapping> ReferenceMappings(int referenceCount)
        {
            var result = new List<VelvetReferenceMapping>();
            if (_nodeMarkers == null)
                return result;
            for (int reference = 1; reference <= referenceCount; reference++)
            {
                for (int node = 1; node <= Count; node++)
                {
                    foreach (var marker in _nodeMarkers[node])
                    {
                        if (marker.ReferenceId != reference || marker.Previous != null)
                            continue;
                        for (var p = marker; p != null; p = p.Next)
                            result.Add(new VelvetReferenceMapping(reference, p.PreNodeId, p.PreNodeStart, p.ReferenceStart, p.Length));
                    }
                }
            }

            return result;
        }
    }
}

public static partial class SequenceAssembler
{
    internal sealed partial class VelvetGraph
    {
        /// <summary>Number of <c>-reference</c> sequences: sequence ids 1 … ReferenceCount are of category <c>REFERENCE</c> (they come first in the read list, <c>splayTable.c</c> insists on it).</summary>
        public int ReferenceCount { get; init; }

        /// <summary><c>reads->categories[id - 1] == REFERENCE</c> for an absolute sequence id.</summary>
        public bool IsReference(int sequenceId) => Math.Abs(sequenceId) <= ReferenceCount;

        /// <summary><c>hasReferenceMarker</c>: a marker of a reference sequence sits on the node.</summary>
        public bool HasReferenceMarker(Node node)
        {
            for (var marker = node.Marker; marker != null; marker = marker.NextInNode)
                if (IsReference(marker.SequenceId))
                    return true;
            return false;
        }

        /// <summary><c>terminalReferenceMarker</c>: a reference marker that starts or ends its sequence (no next or no previous marker).</summary>
        public bool TerminalReferenceMarker(Node node)
        {
            for (var marker = node.Marker; marker != null; marker = marker.NextInNode)
                if (IsReference(marker.SequenceId) && (GetNextInSequence(marker) == null || GetPreviousInSequence(marker) == null))
                    return true;
            return false;
        }

        /// <summary>The guard of the cut-off removals: <c>!hasReferenceMarker</c> in the first pass, <c>!terminalReferenceMarker</c> in the second (<c>graphStats.c</c>).</summary>
        private bool ProtectedByReference(Node node, int pass) => ReferenceCount > 0 && (pass == 0 ? HasReferenceMarker(node) : TerminalReferenceMarker(node));

        /// <summary><c>removeLowArcs</c> (<c>run2.c</c>: with a reference first in the read set): every arc of multiplicity ≤ the cut-off goes (with its twin), then <c>concatenateGraph</c>.</summary>
        public void RemoveLowArcs(double cutoff, bool renumber = true)
        {
            for (int id = 1; id <= NodeCount; id++)
            {
                var node = GetNode(id);
                if (node == null)
                    continue;
                foreach (var owner in new[] { node, node.Twin })
                {
                    var arc = owner.FirstArc;
                    while (arc != null)
                    {
                        if (arc.Multiplicity <= cutoff)
                        {
                            DestroyArc(arc);
                            arc = owner.FirstArc;
                        }
                        else
                        {
                            arc = arc.Next;
                        }
                    }
                }
            }

            ConcatenateGraph(renumber);
        }

        /// <summary>
        /// <c>removeLowCoverageReferenceNodes</c>: after the last <c>concatenateGraph</c> every node with a reference marker whose coverage per k-mer is below <paramref name="minCoverage"/> or whose
        /// long-read coverage per k-mer is below <paramref name="minLongCoverage"/> (integer quotients) is destroyed with its markers; then <c>concatenateGraph</c>.
        /// </summary>
        public void RemoveLowCoverageReferenceNodes(double minCoverage, double minLongCoverage, bool renumber = true)
        {
            for (int id = 1; id <= NodeCount; id++)
            {
                var node = GetNode(id);
                if (node == null || node.Length == 0)
                    continue;
                if ((node.Coverage / node.Length < minCoverage || LongCoverage(node) / node.Length < minLongCoverage) && HasReferenceMarker(node))
                    RemoveNodeAndDenounceDubiousReads(node, null);
            }

            ConcatenateGraph(renumber);
        }
    }
}
