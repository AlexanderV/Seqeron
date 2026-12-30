namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    /// <summary>Data structures of the SPAdes PathExtend stage: the graph view, <c>Gap</c>, <c>BidirectionalPath</c> (with its conjugate listener), <c>PathContainer</c> and <c>GraphCoverageMap</c>.</summary>
    internal static class PeCore
    {
        public const int InvalidGap = int.MinValue;
        public const int BasicNCount = 100;

        /// <summary>The graph as PathExtend sees it: edges with both strands, vertices identified by their k-mer.</summary>
        internal sealed class PeGraph
        {
            public readonly SpadesDeGraph G;
            public readonly int K;
            public readonly List<int> Edges;
            private readonly List<string> _vertices;

            /// <summary><c>cfg::get().pd</c> (<c>--plasmid</c>): a multiple short loop of less than 1000 bases is unrolled completely by <c>ShortLoopResolver</c>.</summary>
            public bool PlasmidFullLoops { get; set; }

            private long _pathIds;
            public long NextPathId() => ++_pathIds;

            public PeGraph(SpadesDeGraph g, IReadOnlyDictionary<string, int>? vertexPositions = null)
            {
                G = g;
                K = g.K;
                Edges = g.EdgeIds.ToList();
                _vertices = Edges.SelectMany(e => new[] { g.Start(e), g.End(e) }).Distinct(StringComparer.Ordinal)
                    .OrderBy(x => vertexPositions?.GetValueOrDefault(x, int.MaxValue) ?? 0).ThenBy(x => x, StringComparer.Ordinal).ToList();
            }

            public int Length(int e) => G.Length(e);
            public int Conj(int e) => G.Conj(e);
            public double Coverage(int e) => G.Coverage(e);
            public string Start(int e) => G.Start(e);
            public string End(int e) => G.End(e);
            public string Sequence(int e) => G.Sequence(e);
            public double StartFlank(int e) => G.FlankingCoverage(e);
            public double EndFlank(int e) => G.FlankingCoverage(G.Conj(e));
            public static int IntId(int e) => e + 1;
            public IReadOnlyList<int> Outgoing(string v) => G.Outgoing(v);
            public IReadOnlyList<int> Incoming(string v) => G.Incoming(v);
            public int OutCount(string v) => G.Outgoing(v).Count;
            public int InCount(string v) => G.Incoming(v).Count;
            public IReadOnlyList<string> Vertices() => _vertices;
            public static string ConjVertex(string v) => ReverseComplement(v);
            public IEnumerable<int> CanonicalEdges() => Edges.Where(e => e <= Conj(e));
            public List<int> EdgesBetween(string u, string v) => Outgoing(u).Where(e => End(e) == v).ToList();
            private static string ReverseComplement(string s) => SequenceExtensions.ReverseComplementAcgt(s, 'N');
        }

        /// <summary><c>path_extend::Gap</c>: distance, nucleotides trimmed from the previous / current edge, finality flag, optional filling sequence.</summary>
        internal sealed class Gap
        {
            public int Value;
            public uint TrashPrevious, TrashCurrent;
            public bool IsFinal;
            public string? Sequence;

            public Gap(int gap = 0, uint prev = 0, uint cur = 0, bool isFinal = true, string? seq = null)
            {
                Value = gap; TrashPrevious = prev; TrashCurrent = cur; IsFinal = isFinal; Sequence = seq;
            }

            public Gap Clone() => new(Value, TrashPrevious, TrashCurrent, IsFinal, Sequence);
            public Gap Conjugate(Func<string, string> rc) => new(Value, TrashCurrent, TrashPrevious, IsFinal, Sequence == null ? null : rc(Sequence));
            public bool Same(Gap o) => Value == o.Value && TrashPrevious == o.TrashPrevious && TrashCurrent == o.TrashCurrent && IsFinal == o.IsFinal;
            public int OverlapAfterTrim(int k) => k - Value - (int)TrashCurrent - (int)TrashPrevious;
        }

        internal interface IPathListener
        {
            void FrontAdded(int e, PePath p);
            void BackAdded(int e, PePath p, Gap gap);
            void FrontRemoved(int e, PePath p);
            void BackRemoved(int e, PePath p);
        }


        /// <summary><c>BidirectionalPath</c>: the conjugate path listens to every back push / pop and mirrors it at its front.</summary>
        internal sealed class PePath : IPathListener
        {
            public readonly PeGraph G;
            public readonly List<int> Edges = new();
            public readonly List<Gap> Gaps = new();
            // BidirectionalPath::cumulative_len_ (length from position i to the end) kept as start coordinates and one end coordinate, so that growing either end is O(1)
            private readonly List<long> _starts = new();
            private long _end;
            public readonly List<IPathListener> Listeners = new();
            public PePath? Conj;
            public readonly long Id;
            public double Weight = 1.0;
            public int CycleOverlapping = -1;

            public PePath(PeGraph g) { G = g; Id = g.NextPathId(); }

            public int Size => Edges.Count;
            public bool Empty => Edges.Count == 0;
            public int At(int i) => Edges[i];
            public int Back => Edges[^1];
            public int Front => Edges[0];
            public long Length => Edges.Count == 0 ? 0 : _end - _starts[0];
            public long LengthAt(int i) => _end - _starts[i];
            public long ShiftLength(int i) => Gaps[i].Value + G.Length(Edges[i]);
            public bool IsCycle => CycleOverlapping >= 0;

            public double Coverage()
            {
                double cov = 0.0;
                foreach (int e in Edges) cov += G.Coverage(e) * G.Length(e);
                return cov / Length;
            }

            public void PushBack(int e, Gap? gap = null)
            {
                gap ??= new Gap();
                if (IsCycle)
                {
                    if (e != Edges[CycleOverlapping]) throw new InvalidOperationException("VERIFY(e == edges_[cycle_overlapping_]) failed.");
                    CycleOverlapping++;
                }

                Edges.Add(e);
                Gaps.Add(gap);
                int ln = G.Length(e);
                _end += ln + gap.Value;
                _starts.Add(_end - ln);
                foreach (var l in Listeners.ToArray()) l.BackAdded(e, this, gap);
            }

            public void PushBackPath(PePath other, Gap? gap = null)
            {
                if (other.Size == 0) return;
                PushBack(other.At(0), gap);
                for (int i = 1; i < other.Size; i++) PushBack(other.At(i), other.Gaps[i]);
            }

            public void PopBack(int count = 1)
            {
                for (int c = 0; c < count; c++)
                {
                    if (Edges.Count == 0) return;
                    int e = Edges[^1];
                    long ln = G.Length(e) + Gaps[^1].Value;
                    _end -= ln;
                    _starts.RemoveAt(_starts.Count - 1);
                    Edges.RemoveAt(Edges.Count - 1);
                    Gaps.RemoveAt(Gaps.Count - 1);
                    foreach (var l in Listeners.ToArray()) l.BackRemoved(e, this);
                    if (CycleOverlapping >= 0) CycleOverlapping--;
                }
            }

            public void Clear()
            {
                while (Edges.Count > 0) PopBack();
            }

            private void PushFront(int e, Gap gap)
            {
                if (IsCycle)
                {
                    if (e != Edges[Size - CycleOverlapping - 1]) throw new InvalidOperationException("VERIFY failed in PushFront.");
                    CycleOverlapping++;
                }

                if (Edges.Count > 0) Gaps[0] = gap;
                Edges.Insert(0, e);
                Gaps.Insert(0, new Gap());
                int ln = G.Length(e);
                _starts.Insert(0, _starts.Count == 0 ? _end - ln : _starts[0] - ln - gap.Value);
                foreach (var l in Listeners.ToArray()) l.FrontAdded(e, this);
            }

            private void PopFront()
            {
                int e = Edges[0];
                _starts.RemoveAt(0);
                Edges.RemoveAt(0);
                Gaps.RemoveAt(0);
                if (Edges.Count > 0) Gaps[0] = new Gap();
                foreach (var l in Listeners.ToArray()) l.FrontRemoved(e, this);
                if (CycleOverlapping >= 0) CycleOverlapping--;
            }

            void IPathListener.FrontAdded(int e, PePath p) { }
            void IPathListener.BackAdded(int e, PePath p, Gap gap) => PushFront(G.Conj(e), gap.Conjugate(Rc));
            void IPathListener.FrontRemoved(int e, PePath p) { }
            void IPathListener.BackRemoved(int e, PePath p) => PopFront();

            private static string Rc(string s) => SequenceExtensions.ReverseComplementAcgt(s, 'N');

            public int FindFirst(int e) => Edges.IndexOf(e);
            public int FindLast(int e) => Edges.LastIndexOf(e);
            public List<int> FindAll(int e)
            {
                var r = new List<int>();
                for (int i = 0; i < Edges.Count; i++) if (Edges[i] == e) r.Add(i);
                return r;
            }

            public bool CompareFrom(int from, PePath sample)
            {
                if (from + sample.Size > Size) return false;
                for (int i = 0; i < sample.Size; i++) if (Edges[from + i] != sample.Edges[i]) return false;
                return true;
            }

            public int FindFirstPath(PePath sample, int from = 0)
            {
                if (sample.Size > Size) return -1;
                for (int i = from; i <= Size - sample.Size; i++) if (CompareFrom(i, sample)) return i;
                return -1;
            }

            public int FindLastPath(PePath sample)
            {
                if (sample.Size > Size) return -1;
                for (int i = Size - sample.Size; i >= 0; i--) if (CompareFrom(i, sample)) return i;
                return -1;
            }

            public PePath SubPath(int from, int? to = null)
            {
                int t = to ?? Size;
                var r = new PePath(G);
                if (from < t)
                {
                    r.PushBack(Edges[from], new Gap());
                    for (int i = from + 1; i < t; i++) r.PushBack(Edges[i], Gaps[i]);
                }

                return r;
            }

            public PePath ConjugateCopy()
            {
                var r = new PePath(G);
                if (Empty) return r;
                r.PushBack(G.Conj(Back));
                for (int i = Size - 2; i >= 0; i--) r.PushBack(G.Conj(Edges[i]), Gaps[i + 1].Conjugate(Rc));
                r.CycleOverlapping = CycleOverlapping;
                return r;
            }

            public PePath Clone()
            {
                var r = new PePath(G);
                r.Edges.AddRange(Edges);
                r.Gaps.AddRange(Gaps.Select(x => x.Clone()));
                r._starts.AddRange(_starts);
                r._end = _end;
                r.Weight = Weight;
                r.CycleOverlapping = CycleOverlapping;
                return r;
            }

            public bool SetCycleOverlapping(int n)
            {
                if (Size < n) return false;
                for (int i = 0; i < n; i++)
                    if (Edges[i] != Edges[Size - n + i] || !Gaps[i].Same(Gaps[Size - n + i])) return false;
                CycleOverlapping = n;
                if (Conj != null) Conj.CycleOverlapping = n;
                return true;
            }
        }

        public static void Link(PePath p, PePath cp)
        {
            p.Conj = cp;
            cp.Conj = p;
            p.Listeners.Add(cp);
            cp.Listeners.Add(p);
        }

        /// <summary><c>PathContainer</c>: pairs (path, conjugate path).</summary>
        internal sealed class PeContainer
        {
            public List<(PePath P, PePath C)> Data = new();
            public int Count => Data.Count;

            public (PePath P, PePath C) Add(PePath p)
            {
                var cp = p.Conj != null ? p.Conj.Clone() : p.ConjugateCopy();
                var pair = (p, cp);
                Data.Add(pair);
                Link(p, cp);
                return pair;
            }

            public (PePath P, PePath C) Create(PeGraph g, IEnumerable<int> edges)
            {
                var p = new PePath(g);
                foreach (int e in edges) p.PushBack(e);
                return Add(p);
            }

            public void SortByLength(bool desc = true)
            {
                bool Lt((PePath P, PePath C) a, (PePath P, PePath C) b)
                {
                    var p1 = a.P; var p2 = b.P;
                    if (p1.Empty || p2.Empty || p1.Length != p2.Length) return desc ? p1.Length > p2.Length : p1.Length < p2.Length;
                    return PeGraph.IntId(p1.Front) < PeGraph.IntId(p2.Front);
                }

                int Compare(((PePath P, PePath C) x, int i) a, ((PePath P, PePath C) x, int i) b)
                {
                    if (Lt(a.x, b.x)) return -1;
                    return Lt(b.x, a.x) ? 1 : a.i.CompareTo(b.i);
                }

                // stable sort by the strict weak order Lt (std::stable_sort)
                Data = Data.Select((x, i) => (x, i)).OrderBy(t => t, Comparer<((PePath P, PePath C) x, int i)>.Create(Compare)).Select(t => t.x).ToList();
            }

            public void FilterEmpty() => Data = Data.Where(d => !d.P.Empty).ToList();

            /// <summary><c>PathContainer::FilterPaths(pred)</c>: removes every pair whose path satisfies the predicate (<c>VERIFY(pred(conjugate))</c>).</summary>
            public void FilterPaths(Func<PePath, bool> pred)
            {
                foreach (var (p, c) in Data)
                    if (pred(p) && !pred(c)) throw new InvalidOperationException("VERIFY(pred(*pp.second)) failed.");
                Data = Data.Where(d => !pred(d.P)).ToList();
            }

            /// <summary><c>PathContainer(begin, end)</c>: a copy of every pair.</summary>
            public PeContainer CopyPairs()
            {
                var res = new PeContainer();
                foreach (var (p, _) in Data) res.Add(p.Clone());
                return res;
            }
        }

        /// <summary><c>GraphCoverageMap</c>: for every edge the paths that traverse it, with the number of traversals.</summary>
        internal sealed class PeCoverMap : IPathListener
        {
            private readonly Dictionary<int, Dictionary<long, (PePath P, int N)>> _m = new();

            private void Add(int e, PePath p)
            {
                if (!_m.TryGetValue(e, out var d)) _m[e] = d = new Dictionary<long, (PePath, int)>();
                d[p.Id] = d.TryGetValue(p.Id, out var cur) ? (p, cur.N + 1) : (p, 1);
            }

            private void Remove(int e, PePath p)
            {
                if (!_m.TryGetValue(e, out var d) || !d.TryGetValue(p.Id, out var cur)) return;
                if (cur.N > 1) d[p.Id] = (cur.P, cur.N - 1); else d.Remove(p.Id);
            }

            public void Process(PePath p, bool subscribe)
            {
                if (subscribe) p.Listeners.Add(this);
                foreach (int e in p.Edges) Add(e, p);
            }

            public void SubscribePair((PePath P, PePath C) pair) { Process(pair.P, true); Process(pair.C, true); }

            public void AddPaths(PeContainer c, bool subscribe = false)
            {
                foreach (var (p, cp) in c.Data) { Process(p, subscribe); Process(cp, subscribe); }
            }

            void IPathListener.BackAdded(int e, PePath p, Gap gap) => Add(e, p);
            void IPathListener.FrontAdded(int e, PePath p) => Add(e, p);
            void IPathListener.BackRemoved(int e, PePath p) => Remove(e, p);
            void IPathListener.FrontRemoved(int e, PePath p) => Remove(e, p);

            public List<PePath> Covering(int e) => _m.TryGetValue(e, out var d) ? d.Values.Select(v => v.P).OrderBy(p => p.Id).ToList() : new List<PePath>();
            public List<(PePath P, int N)> EdgePaths(int e) => _m.TryGetValue(e, out var d) ? d.Values.ToList() : new List<(PePath, int)>();
            public int CoverageOf(int e) => _m.TryGetValue(e, out var d) ? d.Count : 0;

            /// <summary><c>GraphCoverageMap::size()</c>: the number of edges that ever carried a path.</summary>
            public int EdgeCount => _m.Count;
            public bool IsCovered(PePath p) => p.Edges.All(e => CoverageOf(e) > 0);
        }

        public static PePath CreatePath(PeContainer container, PeCoverMap map, PePath path)
        {
            var pair = container.Add(path);
            map.SubscribePair(pair);
            return pair.P;
        }
    }
}
