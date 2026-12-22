namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    /// <summary>
    /// Velvet 1.2.10's construction of the node graph from reads, in the order of its programs: <c>velveth</c> roadmaps (<c>splayTable.c</c>
    /// <c>printAnnotations</c>), <c>preGraphConstruction.c</c> (pre-nodes numbered in read order, arcs created while the reads are walked),
    /// <c>concatenatedPreGraph.c</c> (<c>concatenatePreGraph_pg</c>, <c>clipTips_pg</c>), <c>preGraph.c</c> (<c>renumberPreNodes_pg</c>) and
    /// <c>graphReConstruction.c</c> (<c>importPreGraph</c>: nodes from the pre-graph file, arcs, coverage and arc order from threading every read).
    /// The node numbering of the result is Velvet's, which is what decides the Tour Bus heap order and the starting strand.
    /// </summary>
    /// <remarks>
    /// Two properties of the text that the k-mer-set model does not have: a stretch of novel k-mers after the last annotation (or insertion marker) of
    /// its read gets no pre-node (the k-mers seen once at the end of a read are not in the graph), and a read stops being threaded at its first k-mer
    /// that is not in the graph once it has met a node. Reads must be upper-case ACGT (<see cref="FoldToAcgt"/>), double-stranded, odd k.
    /// </remarks>
    private sealed partial class VelvetReadGraphBuilder
    {
        private sealed class PreArc
        {
            public int Left, Right;
            public long Multiplicity;
        }

        private readonly int _k;
        private readonly List<string?> _seq = new() { null };
        private readonly List<int> _length = new() { 0 };
        private Dictionary<int, List<PreArc>> _lists = new();

        private VelvetReadGraphBuilder(int k) => _k = k;

        private int Count => _seq.Count - 1;

        private List<PreArc> List(int id)
        {
            if (!_lists.TryGetValue(id, out var list))
                _lists[id] = list = new List<PreArc>();
            return list;
        }

        private PreArc? First(int id)
        {
            var list = List(id);
            return list.Count > 0 ? list[0] : null;
        }

        private static int Dest(PreArc? arc, int id)
        {
            if (arc == null)
                return 0;
            return id == arc.Left ? -arc.Right : -arc.Left;
        }

        private static int OtherEnd(PreArc arc, int id) => id == arc.Left ? arc.Right : arc.Left;

        private bool Single(int id) => List(id).Count == 1;

        private static bool IsLoop(PreArc arc) => arc.Left == arc.Right || arc.Left == -arc.Right;

        private PreArc? ArcBetween(int origin, int destination)
        {
            if (origin == 0 || destination == 0)
                return null;
            foreach (var arc in List(origin))
            {
                if (Dest(arc, origin) == destination)
                    return arc;
            }

            return null;
        }

        private void CreatePreArc(int origin, int destination)
        {
            if (origin == 0 || destination == 0)
                return;
            var existing = ArcBetween(origin, destination);
            if (existing != null)
            {
                existing.Multiplicity++;
                if (destination == -origin)
                    existing.Multiplicity++;
                return;
            }

            var arc = new PreArc { Left = origin, Right = -destination, Multiplicity = 1 };
            List(origin).Insert(0, arc);
            if (destination == -origin)
            {
                arc.Multiplicity++;
                return;
            }

            List(-destination).Insert(0, arc);
        }

        private void CreateAnalogousPreArc(int origin, int destination, PreArc reference)
        {
            if (origin == 0 || destination == 0)
                return;
            var existing = ArcBetween(origin, destination);
            if (existing != null)
            {
                existing.Multiplicity += reference.Multiplicity;
                return;
            }

            var arc = new PreArc { Left = origin, Right = -destination, Multiplicity = reference.Multiplicity };
            List(origin).Insert(0, arc);
            if (destination == -origin)
                return;
            List(-destination).Insert(0, arc);
        }

        private void DestroyPreArc(PreArc arc)
        {
            List(arc.Left).Remove(arc);
            if (arc.Right != arc.Left)
                List(arc.Right).Remove(arc);
        }

        private void DestroyPreNode(int id)
        {
            id = Math.Abs(id);
            while (List(-id).Count > 0)
                DestroyPreArc(List(-id)[0]);
            while (List(id).Count > 0)
                DestroyPreArc(List(id)[0]);
            _seq[id] = null;
        }

        private string Oriented(int id) => id > 0 ? _seq[id]! : ReverseComplement(_seq[-id]!);

        /// <summary><c>renumberPreNodes_pg</c>: the surviving pre-nodes keep their order.</summary>
        private void Renumber()
        {
            var map = new Dictionary<int, int>();
            var alive = new List<int>();
            for (int i = 1; i <= Count; i++)
            {
                if (_seq[i] != null)
                {
                    alive.Add(i);
                    map[i] = alive.Count;
                }
            }

            var arcs = new HashSet<PreArc>();
            foreach (int old in alive)
            {
                foreach (var arc in List(old))
                    arcs.Add(arc);
                foreach (var arc in List(-old))
                    arcs.Add(arc);
            }

            foreach (var arc in arcs)
            {
                arc.Left = Math.Sign(arc.Left) * map[Math.Abs(arc.Left)];
                arc.Right = Math.Sign(arc.Right) * map[Math.Abs(arc.Right)];
            }

            var lists = new Dictionary<int, List<PreArc>>();
            foreach (int old in alive)
            {
                lists[map[old]] = List(old);
                lists[-map[old]] = List(-old);
            }

            var seq = new List<string?> { null };
            var length = new List<int> { 0 };
            foreach (int old in alive)
            {
                seq.Add(_seq[old]);
                length.Add(_length[old]);
            }

            RenumberMarkers(alive, map);
            _lists = lists;
            _seq.Clear();
            _seq.AddRange(seq);
            _length.Clear();
            _length.AddRange(length);
        }

        /// <summary><c>concatenatePreNodes</c>: the chain from <paramref name="aId"/> becomes one pre-node under |aId|.</summary>
        private void ConcatenatePreNodes(int aId, PreArc arc)
        {
            int k = _k;
            int b = aId;
            while (Single(b) && Single(OtherEnd(arc, b)) && !IsLoop(arc) && Dest(arc, b) != aId)
            {
                b = Dest(arc, b);
                arc = First(b)!;
            }

            // Reference marker management (the pre-node lengths are those before the join)
            if (ReferenceMarkersActive)
            {
                long totalOffset = 0;
                var markerArc = First(aId);
                int step = Dest(markerArc, aId);
                for (; step != b; step = Dest(markerArc, step))
                {
                    ConcatenateReferenceMarkers(aId, step, totalOffset);
                    markerArc = First(step);
                    totalOffset += _length[Math.Abs(step)];
                }

                ConcatenateReferenceMarkers(aId, step, totalOffset);
            }

            var builder = new System.Text.StringBuilder(Oriented(aId));
            int current = Dest(First(aId), aId);
            while (current != b)
            {
                builder.Append(Oriented(current), k - 1, _length[Math.Abs(current)]);
                current = Dest(First(current), current);
            }

            builder.Append(Oriented(b), k - 1, _length[Math.Abs(b)]);
            string walk = builder.ToString();
            int index = Math.Abs(aId);
            _seq[index] = aId > 0 ? walk : ReverseComplement(walk);
            _length[index] = walk.Length - (k - 1);
            foreach (var preArc in List(b).ToList())
            {
                if (Dest(preArc, b) != -b)
                    CreateAnalogousPreArc(aId, Dest(preArc, b), preArc);
                else
                    CreateAnalogousPreArc(aId, -aId, preArc);
            }

            current = -b;
            while (current != -aId)
            {
                int next = Dest(First(current), current);
                DestroyPreNode(current);
                current = next;
            }
        }

        /// <summary><c>concatenatePreGraph_pg</c> (the index loop stops before the last pre-node, as in the C text).</summary>
        private void Concatenate()
        {
            for (int index = 1; index < Count; index++)
            {
                if (_seq[index] == null)
                    continue;
                var arc = First(index);
                while (Single(index) && Single(OtherEnd(arc!, index)))
                {
                    if (IsLoop(arc!))
                        break;
                    ConcatenatePreNodes(index, arc!);
                    arc = First(index);
                }

                arc = First(-index);
                while (Single(-index) && Single(OtherEnd(arc!, -index)))
                {
                    if (IsLoop(arc!))
                        break;
                    ConcatenatePreNodes(-index, arc!);
                    arc = First(-index);
                }
            }

            Renumber();
        }

        private bool IsEligibleTip(int index, long cutoff)
        {
            int current = -index;
            long total = 0;
            PreArc? active = null;
            if (First(index) != null)
                return false;
            while (current != 0 && List(-current).Count < 2 && List(current).Count < 2 && (!ReferenceMarkersActive || !HasPreMarkers(current)))
            {
                total += _length[Math.Abs(current)];
                active = First(current);
                current = Dest(active, current);
            }

            if (total >= cutoff)
                return false;
            if (current == 0)
                return true;
            if (List(-current).Count < 2)
                return false;
            if (active != null && active.Multiplicity == 1)
                return true;
            long max = 0;
            foreach (var arc in List(-current))
                max = Math.Max(max, arc.Multiplicity);
            return max > (active?.Multiplicity ?? 0);
        }

        /// <summary><c>clipTips_pg</c> (cut-off = 2 k in Velvet).</summary>
        private void ClipTips(long cutoff)
        {
            bool modified = true;
            while (modified)
            {
                modified = false;
                for (int index = 1; index <= Count; index++)
                {
                    if (_seq[index] == null)
                        continue;
                    if (IsEligibleTip(index, cutoff) || IsEligibleTip(-index, cutoff))
                    {
                        DestroyPreNode(index);
                        modified = true;
                    }
                }
            }

            Concatenate();
        }

        private sealed class Annotation
        {
            public int Reference;
            public int Position;
            public int Start, Finish;
            public int StartId, FinishId;
        }

        /// <summary>
        /// <c>printAnnotations</c> for every read in order (double strand). With <paramref name="references"/> (<c>-reference</c>, the first reads) the references only fill the
        /// reference k-mer table (<see cref="VelvetReferenceKmers"/>, empty roadmap) and every other read is annotated against it first (<c>computeClearHSPs</c>,
        /// <c>findOrInsertOccurenceInSplayTable</c>), then against the splay table of its own novel k-mers.
        /// </summary>
        private static List<List<Annotation>> Roadmaps(IReadOnlyList<string> reads, int k, VelvetReferences? references = null, VelvetReadOptions? options = null)
        {
            reads = HashedPrefix(reads, options);
            var table = new Dictionary<string, (int Sequence, int Coordinate)>(StringComparer.Ordinal);
            var result = new List<List<Annotation>>(reads.Count);
            int referenceCount = references?.Count ?? 0;
            bool doubleStrand = options?.DoubleStrand ?? true;
            var referenceKmers = references != null && VelvetReferenceKmers.AnyKmer(reads, references, k) ? new VelvetReferenceKmers(reads, references, k, doubleStrand) : null;
            for (int sid = 1; sid <= reads.Count; sid++)
            {
                string read = reads[sid - 1];
                var annotations = new List<Annotation>();
                result.Add(annotations);
                if (read.Length < k || sid <= referenceCount)
                    continue;
                int[]? ids = null, coords = null;
                if (referenceKmers != null)
                    (ids, coords) = referenceKmers.ClearHsps(read, !doubleStrand && options!.SecondInPair![sid - 1], options?.Mappings?[sid - 1]);
                int write = 0;
                bool closed = true;
                int reference = 0, position = 0, start = 0, finish = 0;
                for (int i = k - 1; i < read.Length; i++)
                {
                    string word = read.Substring(i - k + 1, k);
                    string anti = ReverseComplement(word);
                    // findOrInsertOccurenceInSplayTable is given the k-mer as written (first of a pair, or unpaired) or its reverse complement (second of a pair) with -strand_specific, the canonical one otherwise
                    bool direct = doubleStrand ? string.CompareOrdinal(word, anti) <= 0 : !options!.SecondInPair![sid - 1];
                    string canonical = direct ? word : anti;
                    int s = direct ? sid : -sid, c = write;
                    bool found = referenceKmers != null && referenceKmers.TryResolve(canonical, direct, i, read.Length, ids!, coords!, ref s, ref c);
                    if (!found)
                    {
                        s = direct ? sid : -sid;
                        c = write;
                        if (table.TryGetValue(canonical, out var hit))
                        {
                            (s, c) = hit;
                            found = true;
                        }
                        else
                        {
                            table[canonical] = (s, c);
                        }
                    }

                    if (!direct)
                        s = -s;
                    if (found && s == 0)
                        break;   // "Forbidden k-mer": a k-mer that hit a never-recorded slot of the reference table (node id 0) ends the annotation of the read
                    if (!found)
                    {
                        write++;
                        if (!closed)
                            annotations.Add(new Annotation { Reference = reference, Position = position, Start = start, Finish = finish });
                        closed = true;
                    }
                    else if (closed)
                    {
                        reference = s;
                        position = write;
                        start = finish = c;
                        finish += reference > 0 ? 1 : -1;
                        closed = false;
                    }
                    else if (s == reference && c == finish)
                    {
                        finish += reference > 0 ? 1 : -1;
                    }
                    else
                    {
                        annotations.Add(new Annotation { Reference = reference, Position = position, Start = start, Finish = finish });
                        reference = s;
                        position = write;
                        start = finish = c;
                        finish += reference > 0 ? 1 : -1;
                    }
                }

                if (!closed)
                    annotations.Add(new Annotation { Reference = reference, Position = position, Start = start, Finish = finish });
            }

            return result;
        }

        /// <summary>The sequences velveth hashed (<see cref="VelvetReadOptions.HashedCount"/>): the later ones of the read set have no roadmap and no pre-graph node.</summary>
        private static IReadOnlyList<string> HashedPrefix(IReadOnlyList<string> reads, VelvetReadOptions? options)
            => options?.HashedCount is { } hashed && hashed < reads.Count ? reads.Take(hashed).ToList() : reads;

        /// <summary><c>newPreGraph_pg</c>: insertion markers, pre-node creation in read order, marker conversion, arcs by walking every read.</summary>
        private static VelvetReadGraphBuilder BuildPreGraph(IReadOnlyList<string> reads, int k, VelvetReferences? references = null, VelvetReadOptions? options = null)
        {
            reads = HashedPrefix(reads, options);
            var roadmaps = Roadmaps(reads, k, references, options);
            int referenceCount = references?.Count ?? 0;
            int n = reads.Count;
            // Insertion markers: (annotation, isStart) per referenced sequence; a negative annotation's coordinates are shifted by one.
            var markers = new List<(Annotation Annotation, bool IsStart)>[n + 1];
            for (int s = 1; s <= n; s++)
                markers[s] = new List<(Annotation, bool)>();
            foreach (var annotations in roadmaps)
            {
                foreach (var a in annotations)
                {
                    int target = Math.Abs(a.Reference);
                    if (a.Reference < 0)
                    {
                        a.Start++;
                        a.Finish++;
                    }

                    markers[target].Add((a, true));
                    markers[target].Add((a, false));
                }
            }

            static int MarkerPosition((Annotation Annotation, bool IsStart) m) => m.IsStart ? m.Annotation.Start : m.Annotation.Finish;
            for (int s = 1; s <= n; s++)
                markers[s] = markers[s].OrderBy(MarkerPosition).ToList();

            var pg = new VelvetReadGraphBuilder(k);
            var chains = new int[n + 2];
            int nextId = 1;
            for (int sid = 1; sid <= n; sid++)
            {
                string read = reads[sid - 1];
                var mk = markers[sid];
                var annotations = roadmaps[sid - 1];
                int mi = 0, ai = 0;
                if (read.Length < k)
                {
                    chains[sid] = nextId;
                    continue;
                }

                int consumed = k - 1, current = 0, latest = 0;
                void ConvertMarkersAt(int stop)
                {
                    while (mi < mk.Count && MarkerPosition(mk[mi]) == stop)
                    {
                        if (mk[mi].IsStart)
                            mk[mi].Annotation.StartId = latest;
                        else
                            mk[mi].Annotation.FinishId = latest;
                        mi++;
                    }
                }

                void AddNode(int stop)
                {
                    int length = stop - current;
                    pg._seq.Add(read.Substring(consumed - (k - 1), length + k - 1));
                    pg._length.Add(length);
                    consumed += length;
                    if (latest == 0)
                        chains[sid] = nextId;
                    latest = nextId++;
                    current = stop;
                }

                while (ai < annotations.Count)
                {
                    int stop = mi == mk.Count || annotations[ai].Position <= MarkerPosition(mk[mi]) ? annotations[ai].Position : MarkerPosition(mk[mi]);
                    if (current != stop)
                        AddNode(stop);
                    ConvertMarkersAt(stop);
                    while (ai < annotations.Count && annotations[ai].Position == stop)
                    {
                        var a = annotations[ai];
                        consumed += a.Reference > 0 ? a.Finish - a.Start : a.Start - a.Finish;
                        ai++;
                    }
                }

                while (mi < mk.Count)
                {
                    if (current == MarkerPosition(mk[mi]))
                    {
                        if (mk[mi].IsStart)
                            mk[mi].Annotation.StartId = latest;
                        else
                            mk[mi].Annotation.FinishId = latest;
                        mi++;
                    }
                    else
                    {
                        AddNode(MarkerPosition(mk[mi]));
                    }
                }

                if (latest == 0)
                    chains[sid] = nextId;
            }

            chains[n + 1] = nextId;

            // convertInsertionMarkers
            for (int s = 1; s <= n; s++)
            {
                foreach (var (a, isStart) in markers[s])
                {
                    if (a.Reference > 0)
                    {
                        if (isStart)
                            a.StartId = a.StartId == 0 ? chains[s] : a.StartId + 1;
                    }
                    else if (isStart)
                    {
                        a.StartId = -a.StartId;
                    }
                    else
                    {
                        a.FinishId = a.FinishId == 0 ? -chains[s] : -a.FinishId - 1;
                    }
                }
            }

            // connectPreNodes
            int total = pg.Count;
            for (int sid = 1; sid <= n; sid++)
            {
                var annotations = roadmaps[sid - 1];
                int ai = 0, currentInternalPosition = 0, current = 0;
                int Choose(int cur)
                {
                    if (cur >= total)
                        return 0;
                    if (sid >= n)
                        return cur + 1;
                    return cur + 1 < chains[sid + 1] ? cur + 1 : 0;
                }

                bool isReference = sid <= referenceCount;
                void Connect(int next)
                {
                    if (next == 0)
                        return;
                    if (!isReference && current != 0)
                        pg.CreatePreArc(current, next);
                    current = next;
                }

                int nextInternal = Choose(chains[sid] - 1);
                while (ai < annotations.Count || nextInternal != 0)
                {
                    if (ai == annotations.Count || (nextInternal != 0 && currentInternalPosition < annotations[ai].Position))
                    {
                        Connect(nextInternal);
                        nextInternal = Choose(current);
                        currentInternalPosition += pg._length[Math.Abs(current)];
                    }
                    else
                    {
                        var a = annotations[ai];
                        Connect(a.StartId);
                        int guard = 0;
                        while (current != a.FinishId)
                        {
                            Connect(current + 1);
                            if (++guard > total + 2)
                                throw new InvalidOperationException("Inconsistent roadmap annotation.");
                        }

                        ai++;
                    }
                }
            }

            if (referenceCount > 0)
                pg.CreatePreMarkers(referenceCount, chains, total, n);
            return pg;
        }

        /// <summary><c>findReferenceMapping</c>: the mapping of <paramref name="referenceId"/> (sign ignored) that contains the coordinate, null when none does.</summary>
        private static VelvetReferenceMapping? FindReferenceMapping(VelvetReferenceMapping[] mappings, int referenceId, long coordinate)
        {
            int id = Math.Abs(referenceId);
            int left = 0, right = mappings.Length - 1;
            while (left <= right)
            {
                int middle = (left + right) / 2;
                var m = mappings[middle];
                if (m.ReferenceId < id || (m.ReferenceId == id && m.ReferenceStart + m.Length <= coordinate))
                    left = middle + 1;
                else if (m.ReferenceId > id || m.ReferenceStart > coordinate)
                    right = middle - 1;
                else
                    return m;
            }

            return null;
        }

        /// <summary>
        /// The graph Velvet's <c>velvetg</c> hands to <c>correctGraph</c>: <c>newPreGraph_pg</c>, <c>concatenatePreGraph_pg</c>, <c>clipTips_pg</c> (when
        /// <paramref name="clipTips"/>), <c>importPreGraph</c>. <paramref name="kmers"/> = the k-mers of the pre-graph nodes and their reverse complements.
        /// </summary>
        public static VelvetGraph Build(
            IReadOnlyList<string> reads, int k, bool clipTips, long tipCutoff, out HashSet<string> kmers, out int[] preNodeCounts, bool readTracking = false,
            int longReadStart = int.MaxValue, VelvetReferences? references = null, VelvetReadOptions? options = null)
        {
            var pg = BuildPreGraph(reads, k, references, options);
            int referenceCount = references?.Count ?? 0;
            int c0 = pg.Count;
            pg.Concatenate();
            int c1 = pg.Count;
            if (clipTips)
                pg.ClipTips(tipCutoff);
            preNodeCounts = new[] { c0, c1, pg.Count };

            int n = pg.Count;
            var graph = new VelvetGraph(n, k) { ReferenceCount = referenceCount };
            // computeReferenceMappings / computeNodeMasks: the SEQ blocks of the PreGraph file (null when there are no references or no mapping line)
            var mappings = pg.ReferenceMappings(referenceCount);
            VelvetReferenceMapping[]? referenceMappings = mappings.Count > 0 ? mappings.OrderBy(m => m.ReferenceId).ThenBy(m => m.ReferenceStart).ToArray() : null;
            var masks = referenceMappings?.Select(m => (Node: Math.Abs(m.NodeId), Start: m.NodeStart, Finish: m.NodeStart + m.Length)).OrderBy(m => m.Node).ThenBy(m => m.Start).ToArray();
            int maskIndex = 0;
            bool graphDoubleStrand = options?.DoubleStrand ?? true;
            var occurrences = new List<(string Kmer, int Seq, int Pos)>();
            kmers = new HashSet<string>(StringComparer.Ordinal);
            for (int i = 1; i <= n; i++)
            {
                string s = pg._seq[i]!;
                int length = pg._length[i];
                graph.AddNodePair(i, s[(k - 1)..], ReverseComplement(s)[(k - 1)..], 0);
                for (int j = 0; j < length; j++)
                {
                    string w = s.Substring(j, k);
                    string a = ReverseComplement(w);
                    kmers.Add(w);
                    kmers.Add(a);
                    // referenceGraphKmers: the k-mers a reference maps onto are not hashed (the mask list advances by at most one entry per k-mer, as in C)
                    if (masks != null && maskIndex < masks.Length)
                    {
                        if (masks[maskIndex].Node < i || (masks[maskIndex].Node == i && j >= masks[maskIndex].Finish))
                            maskIndex++;
                        if (maskIndex < masks.Length && masks[maskIndex].Node == i && j >= masks[maskIndex].Start && j < masks[maskIndex].Finish)
                            continue;
                    }

                    // referenceGraphKmers: without -strand_specific the canonical strand is recorded, with it the k-mer as the node spells it
                    if (!graphDoubleStrand || string.CompareOrdinal(w, a) <= 0)
                        occurrences.Add((w, i, j));
                    else
                        occurrences.Add((a, -i, length - 1 - j));
                }
            }

            // sortKmerOccurenceTable / findKmerInKmerOccurenceTable: a k-mer that two nodes spell (a strand-specific graph holds A^k and its twin T^k as separate nodes) is found as the FIRST
            // of its group (stable sort, lowest node first), not the last one recorded
            var table = new VelvetKmerOccurrenceTable(occurrences, k);

            // Annotations of the reads as velveth wrote them (BuildPreGraph shifted its own copy): used to map reads onto the reference mappings
            var roadmaps = referenceMappings != null ? Roadmaps(reads, k, references, options) : null;

            // Read tracking (velvetg -read_trkg yes, implied by Pebble / Rock Band): ghost threading counts the nodes of every read, the second pass adds one
            // marker per (read, node) at the coordinate of the read's first k-mer on the node; the arrays are ordered by read id at the end (fillUpGraph).
            if (readTracking)
                graph.ActivateReadStarts(reads.Select(r => r.Length - (k - 1)).ToArray());
            int readId = 0;
            foreach (string read in reads)
            {
                readId++;
                if (read.Length < k)
                    continue;
                bool isReference = readId <= referenceCount;
                bool isLong = options?.IsLong is { } longMask ? longMask[readId - 1] : readId > longReadStart;
                bool markers = isReference || isLong;
                var pile = readTracking && !markers ? new HashSet<VelvetGraph.Node>() : null;
                var annotations = roadmaps != null && !isReference && readId <= roadmaps.Count ? roadmaps[readId - 1] : null;
                int annotationCount = annotations?.Count ?? 0, annotationIndex = 0, annotatedKmers = 0, uniqueIndex = 0, referenceIndex = 0;
                VelvetGraph.Node? node = null, previous = null;
                VelvetGraph.Marker? marker = null, previousMarker = null;
                int coord = 0, previousCoord = 0;
                for (int i = k - 1; i < read.Length; i++)
                {
                    // threadSequenceThroughGraph: the annotation the k-mer falls in (a finished one is left first)
                    if (annotationIndex < annotationCount && annotatedKmers == Math.Abs(annotations![annotationIndex].Finish - annotations[annotationIndex].Start))
                    {
                        annotationIndex++;
                        annotatedKmers = 0;
                    }

                    var annotation = annotationIndex < annotationCount ? annotations![annotationIndex] : null;
                    bool inAnnotation = annotation != null && uniqueIndex >= annotation.Position;
                    if (isReference)
                    {
                        var mapping = referenceMappings == null ? null : FindReferenceMapping(referenceMappings, readId, referenceIndex);
                        if (mapping is { } rm)
                        {
                            node = graph.GetNode(rm.NodeId);
                            coord = rm.NodeId > 0
                                ? (int)(rm.NodeStart + (referenceIndex - rm.ReferenceStart))
                                : (int)(node!.Length - rm.NodeStart - rm.Length + (referenceIndex - rm.ReferenceStart));
                        }
                        else
                        {
                            node = null;
                        }
                    }
                    else if (inAnnotation && Math.Abs(annotation!.Reference) <= referenceCount)
                    {
                        int refId = annotation.Reference;
                        long refCoord = refId > 0 ? annotation.Start + annotatedKmers : annotation.Start - annotatedKmers;
                        var mapping = FindReferenceMapping(referenceMappings!, refId, refCoord);
                        if (mapping is { } rm)
                        {
                            if (refId > 0)
                            {
                                node = graph.GetNode(rm.NodeId);
                                coord = rm.NodeId > 0
                                    ? (int)(rm.NodeStart + (refCoord - rm.ReferenceStart))
                                    : (int)(node!.Length - rm.NodeStart - rm.Length + (refCoord - rm.ReferenceStart));
                            }
                            else
                            {
                                node = graph.GetNode(-rm.NodeId);
                                coord = rm.NodeId > 0
                                    ? (int)(node!.Length - rm.NodeStart - (refCoord - rm.ReferenceStart) - 1)
                                    : (int)(rm.NodeStart + rm.Length - (refCoord - rm.ReferenceStart) - 1);
                            }
                        }
                        else
                        {
                            node = null;
                            if (previous != null)
                                break;
                        }
                    }
                    else
                    {
                        string w = read.Substring(i - k + 1, k);
                        string a = ReverseComplement(w);
                        bool reversed = graphDoubleStrand ? string.CompareOrdinal(w, a) > 0 : options!.SecondInPair![readId - 1];
                        int hit = table.Find(reversed ? a : w);
                        if (hit >= 0)
                        {
                            var occurrence = (Node: table.Table[hit].Seq, Position: table.Table[hit].Pos);
                            if (!reversed)
                            {
                                node = graph.GetNode(occurrence.Node);
                                coord = occurrence.Position;
                            }
                            else
                            {
                                node = graph.GetNode(-occurrence.Node);
                                coord = node!.Length - occurrence.Position - 1;
                            }
                        }
                        else
                        {
                            node = null;
                            if (previous != null)
                                break;
                        }
                    }

                    if (inAnnotation)
                        annotatedKmers++;
                    else
                        uniqueIndex++;

                    if (node != null)
                    {
                        int kmerIndex = i - k + 1;
                        if (previous == node && previousCoord == coord - 1)
                        {
                            if (markers)
                            {
                                // threadSequenceThroughGraph: the stay in the node goes on (setPassageMarkerFinish, setFinishOffset); a long read adds no coverage
                                marker!.Twin.Start = kmerIndex + 1;
                                marker.FinishOffset = node.Length - coord - 1;
                            }
                            else
                                VelvetGraph.IncrementCoverage(node, 1, options?.Library?[readId - 1] ?? 0, original: true);
                        }
                        else
                        {
                            if (markers)
                            {
                                marker = VelvetGraph.NewPassageMarker(readId, kmerIndex, kmerIndex + 1, coord, node.Length - coord - 1);
                                VelvetGraph.TransposePassageMarker(marker, node);
                                VelvetGraph.ConnectPassageMarkers(previousMarker, marker);
                                previousMarker = marker;
                            }
                            else
                            {
                                if (readTracking)
                                {
                                    if (pile!.Add(node))
                                        graph.AddReadStart(node, readId, coord, kmerIndex);
                                    else
                                        graph.BlurLastShortReadMarker(node);
                                }

                                VelvetGraph.IncrementCoverage(node, 1, options?.Library?[readId - 1] ?? 0, original: true);
                            }

                            if (previous != null && !isReference)
                                graph.CreateArc(previous, node);
                        }

                        previous = node;
                        previousCoord = coord;
                    }

                    referenceIndex++;
                }
            }

            if (readTracking)
                graph.OrderNodeReadStartArrays();
            return graph;
        }
    }

    /// <summary>Velvet's graph of a read set (<see cref="VelvetReadGraphBuilder"/>), with the node numbering of <c>preGraphConstruction.c</c>.</summary>
    internal static VelvetGraph BuildVelvetReadGraph(IReadOnlyList<string> reads, int k, bool clipTips, long tipCutoff, out HashSet<string> kmers, bool readTracking = false)
        => VelvetReadGraphBuilder.Build(reads, k, clipTips, tipCutoff, out kmers, out _, readTracking);

    /// <summary>The Tour Bus run of an oracle case on the read-order graph: the ordered initial snapshot, the graph states, the exported k-mers.</summary>
    internal sealed record VelvetReadGraphRun(
        int[] PreNodeCounts, IReadOnlyList<string> Initial, int Merges, IReadOnlyList<string> TourBus, IReadOnlyList<string> Concatenated,
        IReadOnlyList<string> Clipped, IReadOnlyList<string> Kmers, IReadOnlyDictionary<string, int> Stats,
        IReadOnlyList<string>? InitialReads = null, IReadOnlyList<string>? TourBusReads = null, IReadOnlyList<string>? ConcatenatedReads = null,
        IReadOnlyList<string>? ClippedReads = null);

    internal static VelvetReadGraphRun RunVelvetReadGraphTourBus(
        IReadOnlyList<string> reads, int k, bool clipTips, int maxBubbleLength = 100, double maxBubbleDivergence = 0.2, int maxBubbleGaps = 3,
        bool readTracking = false, bool emulatePackagedVelvetgUnguardedRead = false)
    {
        var graph = VelvetReadGraphBuilder.Build(reads, k, clipTips, 2L * k, out var inputKmers, out var counts, readTracking);
        graph.EmulatePackagedUnguardedRead = emulatePackagedVelvetgUnguardedRead;
        var initial = graph.SnapshotOrdered();
        var initialReads = readTracking ? graph.SnapshotReadStarts() : null;
        var tourBus = new VelvetCorrectedGraph(graph, maxBubbleLength, maxBubbleDivergence, maxBubbleGaps);
        tourBus.RunTourBus();
        var afterTourBus = graph.Snapshot();
        var tourBusReads = readTracking ? graph.SnapshotReadStarts() : null;
        graph.ConcatenateGraph();
        var afterConcatenate = graph.Snapshot();
        var concatenatedReads = readTracking ? graph.SnapshotReadStarts() : null;
        var exported = new SortedSet<string>(StringComparer.Ordinal);
        foreach (var (_, nodeKmers) in graph.SpellKmers())
        {
            foreach (string kmer in nodeKmers.Where(inputKmers.Contains))
            {
                exported.Add(kmer);
                exported.Add(ReverseComplement(kmer));
            }
        }

        tourBus.ClipTipsHard();
        return new VelvetReadGraphRun(counts, initial, tourBus.Merges, afterTourBus, afterConcatenate, graph.Snapshot(), exported.ToList(), tourBus.Stats,
            initialReads, tourBusReads, concatenatedReads, readTracking ? graph.SnapshotReadStarts() : null);
    }
}
