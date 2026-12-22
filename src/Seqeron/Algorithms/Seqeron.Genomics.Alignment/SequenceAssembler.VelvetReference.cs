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
                    char c = SequenceCase.ToUpperAscii(raw[i]);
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

    /// <summary>
    /// What <c>velveth</c> adds to the hashing of the reads besides the k-mer size: <paramref name="SecondInPair"/> (<c>-strand_specific</c>, <c>table-&gt;double_strand = false</c>; one flag per read of the list,
    /// true = the second read of a pair, hashed as its reverse complement under the negated id; null = the default double-strand hashing) and <paramref name="Mappings"/> (the <c>M</c> lines
    /// of <c>-sam</c> / <c>-bam</c> reads: signed reference id and the 0-based coordinate of the read start on the reference, per read of the list; the last read of the set always loses them, as <c>splayTable.c</c> only
    /// stores a read's count when the next header line arrives); <paramref name="Library"/> the coverage category (<c>category / 2</c>: 0 for <c>-short</c> and <c>-shortPaired</c>, 1 for <c>-shortPaired2</c>) of every read (null = all 0); <paramref name="HashedCount"/> (F1990) the number of leading sequences velveth hashed: it stops (exit 0) at a <c>-reference</c> sequence that follows another read, so the later sequences have no ROADMAP block and no pre-graph node, and velvetg only threads them through the graph (null = all).
    /// </summary>
    internal sealed record VelvetReadOptions(bool[]? SecondInPair, IReadOnlyList<IReadOnlyList<(int Id, int Coord)>>? Mappings, int[]? Library = null, bool[]? IsLong = null, int? HashedCount = null)
    {
        public bool DoubleStrand => SecondInPair == null;
    }

    /// <summary>Test hook: the <c>Roadmaps</c> and <c>PreGraph</c> files <c>velveth</c> / <c>velvetg</c> write for the sequences (the first <paramref name="referenceCount"/> are references).</summary>
    internal static (string Roadmaps, string PreGraph) VelvetReferenceStages(IReadOnlyList<string> rawSequences, int k, int referenceCount, bool clipTips = true, VelvetReadOptions? options = null)
    {
        var folded = rawSequences.Select(FoldToAcgt).ToList();
        var references = referenceCount > 0 ? VelvetReferences.FromRaw(rawSequences.Take(referenceCount).ToList()) : null;
        return VelvetReadGraphBuilder.Stages(folded, k, clipTips, 2L * k, references, options);
    }

    /// <summary>One line of the <c>SEQ</c> blocks of the <c>PreGraph</c> file: the reference stretch [<see cref="ReferenceStart"/>, + <see cref="Length"/>) lies on pre-node <see cref="NodeId"/> (signed) from its k-mer <see cref="NodeStart"/>.</summary>
    internal readonly record struct VelvetReferenceMapping(int ReferenceId, int NodeId, long NodeStart, long ReferenceStart, long Length);

    /// <summary>
    /// The sorted k-mer table of <c>kmerOccurenceTable.c</c> shared by the reference table of <c>splayTable.c</c> and the node k-mer table of <c>graphReConstruction.c</c>: entries sorted by k-mer
    /// (stable, as <c>qsort</c> of glibc's merge sort), found by the binary search inside the acceleration bucket of the first 12 nucleotides (<c>newKmerOccurenceTable(24, k)</c>).
    /// <c>sortKmerOccurenceTable</c> computes the run offsets one element behind, so the last element of the table never gets its offset: a group of equal k-mers at the very end of the table
    /// loses its last occurrence, and <c>findKmerInKmerOccurenceTable</c> returns the first of a group except when its probe lands on that last element.
    /// </summary>
    private sealed class VelvetKmerOccurrenceTable
    {
        public readonly (string Kmer, int Seq, int Pos)[] Table;
        public readonly int[] Offset;
        private readonly int _prefix;

        public VelvetKmerOccurrenceTable(IEnumerable<(string Kmer, int Seq, int Pos)> entries, int k)
        {
            _prefix = Math.Min(24, 2 * k) / 2;
            Table = entries.OrderBy(e => e.Kmer, StringComparer.Ordinal).ToArray();
            Offset = new int[Table.Length];
            // sortKmerOccurenceTable: "for (index = 1; index < size; index++)" walks one element behind, so element size - 1 keeps offset 0
            for (int j = 1; j <= Table.Length - 2; j++)
                Offset[j] = Table[j].Kmer == Table[j - 1].Kmer ? Offset[j - 1] + 1 : 0;
        }

        private int LowerBound(string prefix, bool strict)
        {
            int lo = 0, hi = Table.Length;
            while (lo < hi)
            {
                int mid = (lo + hi) / 2;
                int c = string.CompareOrdinal(Table[mid].Kmer, 0, prefix, 0, _prefix);
                if (strict ? c <= 0 : c < 0)
                    lo = mid + 1;
                else
                    hi = mid;
            }

            return lo;
        }

        /// <summary><c>findKmerInKmerOccurenceTable</c>: the index of the hit (the first of its group, or the last element of the table), -1 when absent.</summary>
        public int Find(string kmer)
        {
            string prefix = kmer.Substring(0, _prefix);
            int left = LowerBound(prefix, false), right = LowerBound(prefix, true);
            while (true)
            {
                int middle = (right + left) / 2;
                if (left >= right)
                    return -1;
                int diff = string.CompareOrdinal(Table[middle].Kmer, kmer);
                if (diff == 0)
                    return middle - Offset[middle];
                if (left == middle)
                    return -1;
                if (diff > 0)
                    right = middle;
                else
                    left = middle;
            }
        }
    }

    /// <summary>
    /// The reference k-mer table of <c>splayTable.c</c> (<c>kmerOccurenceTable.c</c>): every canonical k-mer of the references with its (signed reference id, k-mer index), sorted by k-mer
    /// (stable, as <c>qsort</c> of glibc's merge sort), found by the binary search inside the acceleration bucket of its first 12 nucleotides (<c>newKmerOccurenceTable(24, k)</c>). The text
    /// has two quirks that decide what a read sees: <c>sortKmerOccurenceTable</c> computes the run offsets one element behind, so the last element of the table never gets its offset
    /// (a group of equal k-mers at the very end of the table loses its last occurrence, and a pair there looks unique), and <c>findKmerInKmerOccurenceTable</c> returns the first of the group
    /// except when its probe lands on that last element.
    /// </summary>
    private sealed class VelvetReferenceKmers
    {
        private readonly VelvetKmerOccurrenceTable _core;
        private (string Kmer, int Seq, int Pos)[] _table => _core.Table;
        private int[] _offset => _core.Offset;
        private readonly int _k;
        private readonly bool _doubleStrand;

        /// <param name="doubleStrand">false = <c>velveth -strand_specific</c> (<c>table-&gt;double_strand</c>): the references are recorded as written (no canonical form), a read looks up its own strand (first of a pair) or its reverse complement (second of a pair).</param>
        public VelvetReferenceKmers(IReadOnlyList<string> sequences, VelvetReferences references, int k, bool doubleStrand = true)
        {
            _doubleStrand = doubleStrand;
            _k = k;
            var entries = new List<(string Kmer, int Seq, int Pos)>();
            long allocated = 0;
            for (int sid = 1; sid <= references.Count; sid++)
            {
                Record(entries, sequences[sid - 1], references.Masks[sid - 1], sid);
                if (sequences[sid - 1].Length >= k)
                    allocated += sequences[sid - 1].Length - k + 1;   // countReferenceKmers: masked k-mers are counted too
            }

            // allocateKmerOccurences(kmerCount) calloc's one slot per reference k-mer, masked ones included: a slot that was never recorded keeps the all-zero k-mer (poly-A), node id 0, position 0
            // and sorts in with the real entries (stable), so a read k-mer of poly-A / poly-T finds "reference 0" (printAnnotations then stops the read: "Forbidden k-mer").
            for (long i = entries.Count; i < allocated; i++)
                entries.Add((new string('A', k), 0, 0));
            _core = new VelvetKmerOccurrenceTable(entries, k);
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
        private void Record(List<(string Kmer, int Seq, int Pos)> entries, string reference, IReadOnlyList<(int Start, int Finish)> masks, int sid)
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
                if (!_doubleStrand)
                {
                    entries.Add((word, sid, kmerIndex));
                    continue;
                }

                bool direct = string.CompareOrdinal(word, anti) <= 0;
                entries.Add((direct ? word : anti, direct ? sid : -sid, kmerIndex));
            }
        }

        private int Find(string canonical) => _core.Find(canonical);

        /// <summary>The hit and its <c>getNextKmerOccurence</c> chain (the next element continues the run while its offset is not 0 and it is a recorded k-mer).</summary>
        private bool TryGet(string canonical, out List<(int Seq, int Pos)> occurrences)
        {
            occurrences = new List<(int, int)>();
            int index = Find(canonical);
            if (index < 0)
                return false;
            occurrences.Add((_table[index].Seq, _table[index].Pos));
            for (int next = index + 1; next < _table.Length && _offset[next] != 0 && _table[next].Seq != 0; next++)   // getNextKmerOccurence: node id 0 (a never-recorded slot) or offset 0 ends the run
                occurrences.Add((_table[next].Seq, _table[next].Pos));
            return true;
        }

        /// <summary>
        /// <c>computeClearHSPs</c> (reads without mapping information): the unambiguous reference k-mers of the read (the k-mers that occur once in the references) as signed reference id and
        /// "coordinate" (<c>hitPosition - readIndex</c>, for a reverse hit <c>hitPosition + readIndex - length + 1</c>); the first k-mer after a poly-A / poly-T start is the first to be looked
        /// at, and a break of continuity blanks the next k - 1 positions (coordinate -1: they go through the splay tree).
        /// </summary>
        public (int[] Ids, int[] Coords) ClearHsps(string read, bool secondInPair = false, IReadOnlyList<(int Id, int Coord)>? mappings = null)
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
                bool direct = _doubleStrand ? string.CompareOrdinal(word, anti) <= 0 : !secondInPair;
                (int Seq, int Pos) hit = default;
                bool hasHit = false;
                if (TryGet(direct ? word : anti, out var occurrences))
                {
                    // getMostAppropriateHit: one hit is taken as it is; several only by a read that carries mapping information (velveth -sam / -bam: the "M" lines)
                    if (occurrences.Count == 1)
                    {
                        hit = occurrences[0];
                        hasHit = true;
                    }
                    else if (mappings is { Count: > 0 } && MostAppropriateHit(idx, length, direct, occurrences, mappings) is { } best)
                    {
                        hit = best;
                        hasHit = true;
                    }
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
                var best = MostAppropriateHit(idx, length, direct, occurrences, new[] { (ids[hsp], coords[hsp]) });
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

        /// <summary><c>getMostAppropriateHit</c> over the mappings of the read (the anchoring HSP, or the <c>M</c> lines of a SAM / BAM read): the occurrence on a mapped sequence and strand whose position is the expected one; two of them = no answer.</summary>
        private (int Seq, int Pos)? MostAppropriateHit(int readCoord, int readLength, bool direct, List<(int Seq, int Pos)> occurrences, IReadOnlyList<(int Id, int Coord)> maps)
        {
            (int Seq, int Pos)? best = null;
            foreach (var current in occurrences)
            {
                foreach (var (mapSeq, mapCoord) in maps)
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

        /// <summary>
        /// The two intermediate files of <c>velveth</c> / <c>velvetg</c> as text (test hook, byte-comparable with the real programs): the <c>Roadmaps</c> file
        /// (<c>printAnnotations</c> of every sequence) and the <c>PreGraph</c> file (<c>exportPreGraph_pg</c> after <c>concatenatePreGraph_pg</c> and, with <paramref name="clipTips"/>,
        /// <c>clipTips_pg</c>: the nodes and the <c>SEQ</c> blocks of the references).
        /// </summary>
        public static (string Roadmaps, string PreGraph) Stages(IReadOnlyList<string> reads, int k, bool clipTips, long tipCutoff, VelvetReferences? references, VelvetReadOptions? options = null)
        {
            int referenceCount = references?.Count ?? 0;
            var roadmaps = new System.Text.StringBuilder();
            roadmaps.Append(reads.Count).Append('\t').Append(referenceCount).Append('\t').Append(k).Append(options?.DoubleStrand == false ? "\t0\n" : "\t1\n");
            var annotations = Roadmaps(reads, k, references, options);
            for (int sid = 1; sid <= annotations.Count; sid++)
            {
                roadmaps.Append("ROADMAP ").Append(sid).Append('\n');
                foreach (var a in annotations[sid - 1])
                    roadmaps.Append(a.Reference).Append('\t').Append(a.Position).Append('\t').Append(a.Start).Append('\t').Append(a.Finish).Append('\n');
            }

            var pg = BuildPreGraph(reads, k, references, options);
            pg.Concatenate();
            if (clipTips)
                pg.ClipTips(tipCutoff);
            var file = new System.Text.StringBuilder();
            file.Append(pg.Count).Append('\t').Append(reads.Count).Append('\t').Append(k).Append(options?.DoubleStrand == false ? "\t0\n" : "\t1\n");
            for (int id = 1; id <= pg.Count; id++)
                file.Append("NODE\t").Append(id).Append('\t').Append(pg._length[id]).Append('\n').Append(pg._seq[id]).Append('\n');
            int lastReference = 0;
            foreach (var m in pg.ReferenceMappings(referenceCount))
            {
                for (; lastReference < m.ReferenceId; lastReference++)
                    file.Append("SEQ\t").Append(lastReference + 1).Append('\n');
                file.Append(m.NodeId).Append('\t').Append(m.NodeStart).Append('\t').Append(m.ReferenceStart).Append('\t').Append(m.Length).Append('\n');
            }

            for (; lastReference < referenceCount; lastReference++)
                file.Append("SEQ\t").Append(lastReference + 1).Append('\n');
            return (roadmaps.ToString(), file.ToString());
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
