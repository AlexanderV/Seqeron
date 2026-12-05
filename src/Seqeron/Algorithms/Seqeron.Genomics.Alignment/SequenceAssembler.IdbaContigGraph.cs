namespace Seqeron.Genomics.Alignment;

/// <summary>Opt-in IDBA-UD contig-graph stages of <see cref="SequenceAssembler.AssembleDeBruijnMultiK"/> (<c>idba_ud</c> options <c>--no_bubble</c>, <c>--no_coverage</c>, <c>--no_local</c>, <c>--inner_mink</c>, <c>--inner_step</c>).</summary>
/// <param name="Bubble">Bubble removal and <c>MergeSimilarPath</c> after the dead-end removal (false = <c>--no_bubble</c>).</param>
/// <param name="Coverage">Low-coverage removal (<c>RemoveLocalLowCoverage</c>, <c>IterateLocalCoverage</c>; false = <c>--no_coverage</c>).</param>
/// <param name="LocalAssembly">Local assembly of the reads whose mate aligns near a contig end (false = <c>--no_local</c>).</param>
/// <param name="InnerMinK">First k of the local assembler's iteration (<c>--inner_mink</c>, default 10).</param>
/// <param name="InnerStep">Step of the local assembler's k (<c>--inner_step</c>, default 5).</param>
/// <param name="PreCorrection">IDBA <c>--pre_correction</c> (default false): before the main loop one assembly at k = (mink + maxk) / 2 (<c>BuildHashGraph</c> + <c>Assemble</c>), the read alignment to its contigs and <c>CorrectReads</c>; the corrected reads feed the whole main loop (no effect with <c>correctReads: false</c>, i.e. <c>--no_correct</c>).</param>
public sealed record IdbaContigGraphOptions(bool Bubble = true, bool Coverage = true, bool LocalAssembly = true, int InnerMinK = 10, int InnerStep = 5, bool PreCorrection = false)
{
    internal void Validate()
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(InnerMinK, 2);
        ArgumentOutOfRangeException.ThrowIfLessThan(InnerStep, 1);
    }
}

public static partial class SequenceAssembler
{
    #region IDBA-UD ContigGraph

    /// <summary><c>ContigInfo</c> (<c>graph/contig_info.h</c>): k-mer size (uint16, 0 for the palindromic single k-mer contigs of <c>ContigGraph::Assemble</c>), k-mer count sum, per-k-mer counts and edge masks.</summary>
    internal sealed class IdbaCgInfo
    {
        public int KmerSize;
        public long KmerCount;
        public List<int> Counts = new();
        public int In;
        public int Out;

        public IdbaCgInfo Clone() => new() { KmerSize = KmerSize, KmerCount = KmerCount, Counts = new List<int>(Counts), In = In, Out = Out };
    }

    /// <summary><c>ContigGraphVertex</c>: a contig, its info and the status flags (dead, lock owner id; −1 = unlocked).</summary>
    internal sealed class IdbaCgVertex
    {
        public string Contig = "";
        public IdbaCgInfo Info = new();
        public int Id;
        public bool Dead;
        public int Lock = -1;

        public int NumKmer => Contig.Length - Info.KmerSize + 1;
        public double Coverage => 1.0 * Info.KmerCount / (Contig.Length - Info.KmerSize + 1);
    }

    /// <summary><c>ContigGraphVertexAdaptor</c>: a vertex seen from one strand (the reverse strand swaps in/out edges and reverses contig and counts).</summary>
    internal readonly record struct IdbaCgAdaptor(IdbaCgVertex V, bool Rev)
    {
        public string Contig => Rev ? ReverseComplement(V.Contig) : V.Contig;
        public int Size => V.Contig.Length;
        public int In
        {
            get => Rev ? V.Info.Out : V.Info.In;
            set
            {
                if (Rev)
                    V.Info.Out = value;
                else
                    V.Info.In = value;
            }
        }

        public int Out
        {
            get => Rev ? V.Info.In : V.Info.Out;
            set
            {
                if (Rev)
                    V.Info.In = value;
                else
                    V.Info.Out = value;
            }
        }

        public List<int> Counts
        {
            get
            {
                var c = new List<int>(V.Info.Counts);
                if (Rev)
                    c.Reverse();
                return c;
            }
        }

        public string Begin(int k) => Rev ? ReverseComplement(V.Contig.Substring(V.Contig.Length - k)) : V.Contig.Substring(0, k);
        public string End(int k) => Rev ? ReverseComplement(V.Contig.Substring(0, k)) : V.Contig.Substring(V.Contig.Length - k);
        public IdbaCgAdaptor Reversed() => new(V, !Rev);
    }

    /// <summary><c>ContigGraphPath</c>.</summary>
    internal sealed class IdbaCgPath
    {
        public List<IdbaCgAdaptor> Vertices = new();
        public List<int> Distances = new();

        public IdbaCgPath Copy() => new() { Vertices = new List<IdbaCgAdaptor>(Vertices), Distances = new List<int>(Distances) };

        public void Append(IdbaCgAdaptor a, int d)
        {
            Vertices.Add(a);
            if (Vertices.Count > 1)
                Distances.Add(d);
        }

        public void Pop()
        {
            Vertices.RemoveAt(Vertices.Count - 1);
            if (Distances.Count > 0)
                Distances.RemoveAt(Distances.Count - 1);
        }

        public IdbaCgAdaptor Back => Vertices[^1];
        public IdbaCgAdaptor Front => Vertices[0];

        public void ReverseComplementPath()
        {
            Vertices.Reverse();
            for (int i = 0; i < Vertices.Count; i++)
                Vertices[i] = Vertices[i].Reversed();
            Distances.Reverse();
        }

        public int InternalSize(int k)
        {
            if (Vertices.Count <= 1)
                return Vertices.Count;
            int size = k + 1;
            for (int i = 1; i + 1 < Vertices.Count; i++)
                size += Vertices[i].Size;
            return size + Distances.Sum();
        }

        public long KmerCount => Vertices.Sum(a => a.V.Info.KmerCount);

        /// <summary><c>ContigBuilder::Append(adaptor, d)</c> along the path (distances ≤ 0 only: the contig graph overlaps by k − 1).</summary>
        public (string Contig, IdbaCgInfo Info) Assemble()
        {
            var a0 = Vertices[0];
            var contig = new System.Text.StringBuilder(a0.Contig);
            var info = new IdbaCgInfo { KmerSize = a0.V.Info.KmerSize, KmerCount = a0.V.Info.KmerCount, Counts = a0.Counts, In = a0.In, Out = a0.Out };
            for (int i = 1; i < Vertices.Count; i++)
            {
                var x = Vertices[i];
                int d = Distances[i - 1];
                if (d > 0)
                    throw new NotSupportedException("Gaps do not occur in the contig graph.");
                contig.Append(x.Contig.AsSpan(Math.Min(-d, x.Size)));
                info.Out = x.Out;
                info.KmerCount += x.V.Info.KmerCount;
                info.Counts.AddRange(x.Counts.Skip(Math.Min(-d - info.KmerSize + 1, x.V.Info.Counts.Count)));
            }

            return (contig.ToString(), info);
        }
    }

    /// <summary>libstdc++ <c>std::sort</c> (<c>bits/stl_algo.h</c>: introsort with median-of-three pivot, heap-sort fallback at depth 2·⌊lg n⌋, final insertion sort), so that ties order as in a gcc build.</summary>
    internal static void IdbaStdSort<T>(List<T> a, Func<T, T, bool> comp)
    {
        int n = a.Count;
        if (n < 2)
            return;
        int lg = 0;
        for (int m = n; m > 1; m >>= 1)
            lg++;
        IntroSortLoop(a, 0, n, 2 * lg, comp);
        FinalInsertionSort(a, 0, n, comp);
    }

    private static void IntroSortLoop<T>(List<T> a, int first, int last, int depth, Func<T, T, bool> comp)
    {
        while (last - first > 16)
        {
            if (depth == 0)
            {
                HeapSort(a, first, last, comp);
                return;
            }

            depth--;
            int mid = first + (last - first) / 2;
            MedianToFirst(a, first, first + 1, mid, last - 1, comp);
            int lo = first + 1, hi = last;
            int cut;
            while (true)
            {
                while (comp(a[lo], a[first])) lo++;
                hi--;
                while (comp(a[first], a[hi])) hi--;
                if (lo >= hi) { cut = lo; break; }
                (a[lo], a[hi]) = (a[hi], a[lo]);
                lo++;
            }

            IntroSortLoop(a, cut, last, depth, comp);
            last = cut;
        }
    }

    private static void MedianToFirst<T>(List<T> a, int result, int x, int y, int z, Func<T, T, bool> comp)
    {
        if (comp(a[x], a[y]))
        {
            if (comp(a[y], a[z])) (a[result], a[y]) = (a[y], a[result]);
            else if (comp(a[x], a[z])) (a[result], a[z]) = (a[z], a[result]);
            else (a[result], a[x]) = (a[x], a[result]);
        }
        else if (comp(a[x], a[z])) (a[result], a[x]) = (a[x], a[result]);
        else if (comp(a[y], a[z])) (a[result], a[z]) = (a[z], a[result]);
        else (a[result], a[y]) = (a[y], a[result]);
    }

    private static void FinalInsertionSort<T>(List<T> a, int first, int last, Func<T, T, bool> comp)
    {
        if (last - first > 16)
        {
            InsertionSort(a, first, first + 16, comp);
            for (int i = first + 16; i < last; i++)
                UnguardedLinearInsert(a, i, comp);
        }
        else
            InsertionSort(a, first, last, comp);
    }

    private static void InsertionSort<T>(List<T> a, int first, int last, Func<T, T, bool> comp)
    {
        for (int i = first + 1; i < last; i++)
        {
            if (comp(a[i], a[first]))
            {
                T v = a[i];
                for (int j = i; j > first; j--)
                    a[j] = a[j - 1];
                a[first] = v;
            }
            else
                UnguardedLinearInsert(a, i, comp);
        }
    }

    private static void UnguardedLinearInsert<T>(List<T> a, int last, Func<T, T, bool> comp)
    {
        T v = a[last];
        int next = last - 1;
        while (comp(v, a[next]))
        {
            a[last] = a[next];
            last = next;
            next--;
        }

        a[last] = v;
    }

    private static void HeapSort<T>(List<T> a, int first, int last, Func<T, T, bool> comp)
    {
        int n = last - first;
        if (n >= 2)
        {
            int parent = (n - 2) / 2;
            while (true)
            {
                AdjustHeap(a, first, parent, n, a[first + parent], comp);
                if (parent == 0) break;
                parent--;
            }
        }

        while (last - first > 1)
        {
            last--;
            T v = a[last];
            a[last] = a[first];
            AdjustHeap(a, first, 0, last - first, v, comp);
        }
    }

    private static void AdjustHeap<T>(List<T> a, int first, int hole, int n, T value, Func<T, T, bool> comp)
    {
        int top = hole, second = hole;
        while (second < (n - 1) / 2)
        {
            second = 2 * (second + 1);
            if (comp(a[first + second], a[first + second - 1])) second--;
            a[first + hole] = a[first + second];
            hole = second;
        }

        if ((n & 1) == 0 && second == (n - 2) / 2)
        {
            second = 2 * (second + 1);
            a[first + hole] = a[first + second - 1];
            hole = second - 1;
        }

        int parent = (hole - 1) / 2;
        while (hole > top && comp(a[first + parent], value))
        {
            a[first + hole] = a[first + parent];
            hole = parent;
            parent = (hole - 1) / 2;
        }

        a[first + hole] = value;
    }

    /// <summary>The edit-similarity of <c>ContigGraph::GetSimilarity</c>: 1 − Levenshtein / max length; 0 when a ≥ 1024 or b &gt; 1024 (<c>kMaxCheckSimilarity</c>).</summary>
    internal static double IdbaSimilarity(string a, string b)
    {
        if (a.Length >= 1024 || b.Length > 1024)
            return 0;
        var prev = Enumerable.Range(0, b.Length + 1).ToArray();
        for (int i = 1; i <= a.Length; i++)
        {
            var cur = new int[b.Length + 1];
            cur[0] = i;
            for (int j = 1; j <= b.Length; j++)
                cur[j] = Math.Min(Math.Min(prev[j] + 1, cur[j - 1] + 1), prev[j - 1] + (a[i - 1] != b[j - 1] ? 1 : 0));
            prev = cur;
        }

        return 1.0 - 1.0 * prev[b.Length] / Math.Max(a.Length, b.Length);
    }

    private static int BitCount(int x) => System.Numerics.BitOperations.PopCount((uint)x);

    /// <summary>
    /// IDBA-UD <c>ContigGraph</c> (<c>graph/contig_graph.cpp</c>, <c>contig_graph_branch_group.cpp</c>, opened as text): the compact de Bruijn graph whose vertices are
    /// unitigs overlapping by k − 1 bases, with the stages of <c>idba_ud.cpp</c> <c>Assemble</c> and of <c>LocalAssembler::IterativeAssemble</c>. Single-threaded in vertex order.
    /// </summary>
    internal sealed class IdbaContigGraph
    {
        public int K;
        public List<IdbaCgVertex> Vertices = new();
        private Dictionary<string, int> _beginMap = new(StringComparer.Ordinal);
        private readonly Dictionary<string, int> _inKmerCountTable = new(StringComparer.Ordinal);

        public IdbaContigGraph(int k) => K = k;

        public IdbaContigGraph(int k, IReadOnlyList<string> contigs, IReadOnlyList<IdbaCgInfo> infos) : this(k) => Initialize(contigs, infos);

        public void Initialize(IReadOnlyList<string> contigs, IReadOnlyList<IdbaCgInfo> infos)
        {
            Vertices = new List<IdbaCgVertex>(contigs.Count);
            for (int i = 0; i < contigs.Count; i++)
                Vertices.Add(new IdbaCgVertex { Contig = contigs[i], Info = infos[i].Clone(), Id = i });
            RefreshEdges();
        }

        private static string Canonical(string kmer)
        {
            string rc = ReverseComplement(kmer);
            return StringComparer.Ordinal.Compare(kmer, rc) <= 0 ? kmer : rc;
        }

        private void BuildBeginMap()
        {
            _beginMap = new Dictionary<string, int>(StringComparer.Ordinal);
            for (int i = 0; i < Vertices.Count; i++)
                foreach (bool rev in new[] { false, true })
                    _beginMap[Canonical(new IdbaCgAdaptor(Vertices[i], rev).Begin(K))] = i;
        }

        private IdbaCgAdaptor? FindByBegin(string kmer)
        {
            if (_beginMap.TryGetValue(Canonical(kmer), out int i))
            {
                var v = Vertices[i];
                if (new IdbaCgAdaptor(v, false).Begin(K) == kmer)
                    return new IdbaCgAdaptor(v, false);
                if (new IdbaCgAdaptor(v, true).Begin(K) == kmer)
                    return new IdbaCgAdaptor(v, true);
            }

            return null;
        }

        private IdbaCgAdaptor Neighbor(IdbaCgAdaptor a, int x) =>
            FindByBegin(string.Concat(a.End(K).AsSpan(1), DnaBases[x].ToString())) ?? throw new InvalidOperationException("Dangling contig-graph edge.");

        private List<IdbaCgAdaptor> Neighbors(IdbaCgAdaptor a)
        {
            var r = new List<IdbaCgAdaptor>();
            for (int x = 0; x < 4; x++)
                if (((a.Out >> x) & 1) != 0)
                    r.Add(Neighbor(a, x));
            return r;
        }

        private bool IsPalindromicKmerContig(IdbaCgVertex v) => v.Contig.Length == K && v.Contig == ReverseComplement(v.Contig);

        public void RefreshEdges()
        {
            BuildBeginMap();
            foreach (var v in Vertices)
            {
                foreach (bool rev in new[] { false, true })
                {
                    var a = new IdbaCgAdaptor(v, rev);
                    for (int x = 0; x < 4; x++)
                        if (((a.Out >> x) & 1) != 0 && FindByBegin(string.Concat(a.End(K).AsSpan(1), DnaBases[x].ToString())) == null)
                            a.Out &= ~(1 << x);
                }

                if (IsPalindromicKmerContig(v))
                {
                    v.Info.In = v.Info.Out; // the reference writes `out_edges() | out_edges()`
                    v.Info.Out = v.Info.In;
                }
            }
        }

        public void RefreshVertices()
        {
            Vertices = Vertices.Where(v => !v.Dead).ToList();
            for (int i = 0; i < Vertices.Count; i++)
                Vertices[i].Id = i;
        }

        public void Refresh()
        {
            RefreshVertices();
            RefreshEdges();
        }

        public void ClearStatus()
        {
            foreach (var v in Vertices)
            {
                v.Dead = false;
                v.Lock = -1;
            }
        }

        private static bool TryLock(IdbaCgVertex v, int id)
        {
            if (v.Lock >= 0)
                return false;
            v.Lock = id;
            return true;
        }

        private static bool LockPreempt(IdbaCgVertex v, int id)
        {
            if (v.Lock >= id)
                return false;
            v.Lock = id;
            return true;
        }

        private IdbaCgAdaptor? GetNext(IdbaCgAdaptor cur)
        {
            if (BitCount(cur.Out) != 1)
                return null;
            var next = Neighbor(cur, System.Numerics.BitOperations.Log2((uint)cur.Out));
            bool pal = next.Size == K && next.Contig == ReverseComplement(next.Contig);
            return BitCount(next.In) == 1 && !pal ? next : null;
        }

        /// <summary><c>ContigGraph::Assemble</c>: the palindromic single k-mer contigs first, then the maximal simple paths (started at the lowest unlocked vertex, extended forward then backward).</summary>
        public (List<string> Contigs, List<IdbaCgInfo> Infos) Assemble()
        {
            var contigs = new List<string>();
            var infos = new List<IdbaCgInfo>();
            foreach (var v in Vertices)
                if (IsPalindromicKmerContig(v))
                {
                    v.Lock = 1 << 12;
                    contigs.Add(v.Contig);
                    infos.Add(new IdbaCgInfo { KmerSize = 0, KmerCount = v.Info.KmerCount, In = v.Info.In, Out = v.Info.Out });
                }

            foreach (var v in Vertices)
            {
                if (!TryLock(v, 0))
                    continue;
                var path = new IdbaCgPath();
                path.Append(new IdbaCgAdaptor(v, false), 0);
                bool failed = false;
                for (int strand = 0; strand < 2 && !failed; strand++)
                {
                    while (GetNext(path.Back) is { } next)
                    {
                        if (path.Front.V.Id == next.V.Id || path.Back.V.Id == next.V.Id)
                            break;
                        if (!LockPreempt(next.V, 0))
                        {
                            failed = true;
                            break;
                        }

                        path.Append(next, -K + 1);
                    }

                    if (!failed)
                        path.ReverseComplementPath();
                }

                if (failed)
                    continue;
                var (c, info) = path.Assemble();
                contigs.Add(c);
                infos.Add(info);
            }

            ClearStatus();
            return (contigs, infos);
        }

        public void MergeSimplePaths()
        {
            var (c, i) = Assemble();
            Initialize(c, i);
        }

        /// <summary><c>Trim(min_length)</c>: a tip (no in or no out edge, at most one edge in all) shorter than min_length + k − 1 is removed.</summary>
        public void Trim(int minLength)
        {
            foreach (var v in Vertices)
            {
                if (IsPalindromicKmerContig(v))
                    continue;
                if ((v.Info.In == 0 || v.Info.Out == 0) && v.Contig.Length < minLength + K - 1 && BitCount(v.Info.In) + BitCount(v.Info.Out) <= 1)
                    v.Dead = true;
            }

            Refresh();
            MergeSimplePaths();
        }

        /// <summary><c>RemoveDeadEnd(min_length)</c>: <c>Trim</c> at lengths 2, 4, 8, … up to min_length, then once more at min_length.</summary>
        public void RemoveDeadEnd(int minLength)
        {
            int l = 1;
            while (true)
            {
                l = Math.Min(2 * l, minLength);
                Trim(l);
                if (l == minLength)
                    break;
            }

            Trim(minLength);
        }

        public bool RemoveLowCoverage(double minCover, int minLength)
        {
            bool changed = false;
            foreach (var v in Vertices)
            {
                int i = BitCount(v.Info.In), o = BitCount(v.Info.Out);
                if (v.Contig.Length < minLength + K - 1 && ((i <= 1 && o <= 1) || i == 0 || o == 0) && v.Coverage < minCover)
                {
                    changed = true;
                    v.Dead = true;
                }
            }

            Refresh();
            MergeSimplePaths();
            return changed;
        }

        public double IterateCoverage(int minLength, double minCover, double maxCover, double factor = 1.1)
        {
            minCover = Math.Min(minCover, maxCover);
            while (true)
            {
                RemoveLowCoverage(minCover, minLength);
                minCover *= factor;
                if (minCover >= maxCover)
                    break;
            }

            return minCover;
        }

        public bool RemoveLocalLowCoverage(double minCover, int minLength, double ratio)
        {
            const int region = 1000;
            bool changed = false;
            foreach (var v in Vertices)
            {
                int i = BitCount(v.Info.In), o = BitCount(v.Info.Out);
                if (v.Contig.Length < minLength + K - 1 && ((i <= 1 && o <= 1) || i == 0 || o == 0))
                {
                    if (changed && v.Coverage > minCover)
                        continue;
                    double mean = LocalCoverage(new IdbaCgAdaptor(v, false), region);
                    double threshold = minCover;
                    if (minCover < mean * ratio)
                        changed = true;
                    else
                        threshold = mean * ratio;
                    if (v.Coverage < threshold)
                    {
                        changed = true;
                        v.Dead = true;
                    }
                }
            }

            Refresh();
            MergeSimplePaths();
            return changed;
        }

        public double IterateLocalCoverage(int minLength, double ratio, double minCover, double maxCover, double factor = 1.1)
        {
            minCover = Math.Min(minCover, maxCover);
            while (true)
            {
                bool changed = RemoveLocalLowCoverage(minCover, minLength, ratio);
                if (!changed)
                    break;
                if (minCover >= maxCover)
                    break;
                minCover *= factor;
            }

            return minCover;
        }

        private double LocalCoverage(IdbaCgAdaptor a, int region)
        {
            long count = 0;
            int kmers = 0;
            LocalCoverageSingle(a, region, ref count, ref kmers);
            LocalCoverageSingle(a.Reversed(), region, ref count, ref kmers);
            return kmers == 0 ? 0 : (double)count / kmers;
        }

        private void LocalCoverageSingle(IdbaCgAdaptor cur, int region, ref long totalCount, ref int totalKmer)
        {
            var visited = new Dictionary<int, int> { [cur.V.Id] = 0 };
            var qu = new List<IdbaCgAdaptor> { cur };
            int index = 0, numAdded = 0, numCount = 0, numKmer = 0;
            while (index < qu.Count)
            {
                cur = qu[index++];
                if (numAdded >= 4 * region)
                    break;
                if (visited.Count > 32)
                    break;
                if (visited[cur.V.Id] >= region)
                    continue;
                int dist = visited[cur.V.Id];
                for (int x = 0; x < 4; x++)
                {
                    if (((cur.Out >> x) & 1) == 0)
                        continue;
                    var next = Neighbor(cur, x);
                    if (visited.ContainsKey(next.V.Id))
                        continue;
                    int nk = next.V.NumKmer;
                    visited[next.V.Id] = dist + nk;
                    qu.Add(next);
                    if (nk + dist > region)
                    {
                        if (nk < region)
                            numCount += (int)(next.V.Info.KmerCount * (region - dist) / nk);
                        else
                        {
                            string begin = next.Begin(K);
                            if (!_inKmerCountTable.TryGetValue(begin, out int inCount))
                            {
                                inCount = next.Counts.Take(region).Sum();
                                _inKmerCountTable[begin] = inCount;
                            }

                            numCount += (int)((long)inCount * (region - dist) / region);
                        }

                        numKmer += region - dist;
                        numAdded += region - dist;
                    }
                    else
                    {
                        numCount += (int)next.V.Info.KmerCount;
                        numKmer += nk;
                        numAdded += nk;
                    }
                }
            }

            totalCount += numCount;
            totalKmer += numKmer;
        }

        /// <summary><c>RemoveBubble</c>: candidates are the (vertex, strand) pairs whose branch group converges forward and backward; each is re-searched and merged in turn.</summary>
        public int RemoveBubble()
        {
            var candidates = new List<IdbaCgAdaptor>();
            foreach (var v in Vertices)
                foreach (bool rev in new[] { false, true })
                {
                    var cur = new IdbaCgAdaptor(v, rev);
                    if (BitCount(cur.Out) > 1 && cur.Size > K && BubbleAt(cur) != null)
                        candidates.Add(cur);
                }

            int bubble = 0;
            foreach (var cur in candidates)
            {
                if (BitCount(cur.Out) <= 1)
                    continue;
                var g = BubbleAt(cur);
                if (g != null)
                {
                    g.Merge();
                    bubble++;
                }
            }

            Refresh();
            MergeSimplePaths();
            return bubble;
        }

        private IdbaBranchGroup? BubbleAt(IdbaCgAdaptor cur)
        {
            var g = new IdbaBranchGroup(this, cur, 4, K + 2);
            if (!g.Search())
                return null;
            var begin = g.End!.Value.Reversed();
            var end = g.Begin.Reversed();
            var r = new IdbaBranchGroup(this, begin, 4, K + 2);
            return r.Search() && r.End == end ? g : null;
        }

        /// <summary><c>MergeSimilarPath</c>: of the sibling contigs after a branch point with the same edges, end (k − 1)-mers and &gt; 0.98 similarity, the lower-coverage ones are removed.</summary>
        public void MergeSimilarPath()
        {
            foreach (var v in Vertices)
                foreach (bool rev in new[] { false, true })
                {
                    var cur = new IdbaCgAdaptor(v, rev);
                    if (cur.V.Dead || BitCount(cur.Out) <= 1)
                        continue;
                    var nb = Neighbors(cur);
                    IdbaStdSort(nb, (x, y) => x.V.Coverage > y.V.Coverage);
                    for (int j = 0; j < nb.Count; j++)
                    {
                        if (nb[j].V.Dead)
                            continue;
                        for (int t = j + 1; t < nb.Count; t++)
                            if (!nb[t].V.Dead && nb[j].In == nb[t].In && nb[j].Out == nb[t].Out
                                && nb[j].Begin(K - 1) == nb[t].Begin(K - 1) && nb[j].End(K - 1) == nb[t].End(K - 1)
                                && IdbaSimilarity(nb[j].Contig, nb[t].Contig) > 0.98)
                                nb[t].V.Dead = true;
                    }
                }

            Refresh();
            MergeSimplePaths();
        }

        public void SortVertices()
        {
            IdbaStdSort(Vertices, (x, y) => x.Contig.Length > y.Contig.Length);
            Refresh();
        }

        /// <summary>Branch-group neighbour of the reference's <c>GetNeighbor</c> (shared with <see cref="IdbaBranchGroup"/>).</summary>
        internal IdbaCgAdaptor NeighborOf(IdbaCgAdaptor a, int x) => Neighbor(a, x);

        public (List<string> Contigs, List<IdbaCgInfo> Infos) GetContigs() =>
            (Vertices.Select(v => v.Contig).ToList(), Vertices.Select(v => v.Info.Clone()).ToList());
    }

    /// <summary><c>ContigGraphBranchGroup</c>: the (at most four) paths leaving a branch point; they must re-converge on one vertex with all paths of internal size max_length.</summary>
    internal sealed class IdbaBranchGroup
    {
        private readonly IdbaContigGraph _g;
        private readonly int _maxBranches;
        private readonly int _maxLength;
        private List<IdbaCgPath> _branches = new();
        public IdbaCgAdaptor Begin { get; }
        public IdbaCgAdaptor? End { get; private set; }

        public IdbaBranchGroup(IdbaContigGraph g, IdbaCgAdaptor begin, int maxBranches, int maxLength)
        {
            _g = g;
            Begin = begin;
            _maxBranches = maxBranches;
            _maxLength = maxLength == 0 ? 2 * g.K + 2 : maxLength;
        }

        public bool Search()
        {
            int k = _g.K;
            var first = new IdbaCgPath();
            first.Append(Begin, 0);
            _branches = new List<IdbaCgPath> { first };
            int outs = BitCount(Begin.Out);
            if (outs <= 1 || outs > _maxBranches || Begin.Size == k)
                return false;
            bool converge = false;
            for (int step = 1; step < _maxLength; step++)
            {
                int num = _branches.Count;
                bool extend = false;
                for (int i = 0; i < num; i++)
                {
                    if (_branches[i].InternalSize(k) >= _maxLength)
                        continue;
                    var cur = _branches[i].Back;
                    if (BitCount(cur.Out) == 0)
                        return false;
                    bool isFirst = true;
                    var path = _branches[i].Copy();
                    for (int x = 0; x < 4; x++)
                    {
                        if (((cur.Out >> x) & 1) == 0)
                            continue;
                        var next = _g.NeighborOf(cur, x);
                        if (next.V.Dead)
                            return false;
                        if (isFirst)
                        {
                            _branches[i].Append(next, -k + 1);
                            isFirst = false;
                        }
                        else
                        {
                            if (_branches.Count == _maxBranches)
                                return false;
                            path.Append(next, -k + 1);
                            _branches.Add(path.Copy());
                            path.Pop();
                        }

                        extend = true;
                    }
                }

                End = _branches[0].Back;
                if (End.Value.Size > k)
                {
                    converge = true;
                    foreach (var b in _branches)
                        if (b.Back != End.Value || b.InternalSize(k) != _maxLength)
                        {
                            converge = false;
                            break;
                        }

                    if (converge)
                        break;
                }

                if (!extend)
                    break;
            }

            return converge && Begin != End;
        }

        /// <summary><c>Merge</c>: the branch with the largest k-mer count (first on ties) is kept, the interior of every other branch is removed, and the kept path's edges are re-added.</summary>
        public void Merge()
        {
            int k = _g.K;
            int best = 0;
            for (int i = 1; i < _branches.Count; i++)
                if (_branches[i].KmerCount > _branches[best].KmerCount)
                    best = i;
            foreach (var p in _branches)
            {
                var f = p.Vertices[0];
                f.Out = 0;
                var l = p.Vertices[^1];
                l.In = 0;
                for (int j = 1; j + 1 < p.Vertices.Count; j++)
                {
                    var m = p.Vertices[j];
                    m.In = 0;
                    m.Out = 0;
                    m.V.Dead = true;
                }
            }

            var kept = _branches[best];
            for (int j = 1; j + 1 < kept.Vertices.Count; j++)
                kept.Vertices[j].V.Dead = false;
            for (int j = 0; j + 1 < kept.Vertices.Count; j++)
            {
                var from = kept.Vertices[j];
                var to = kept.Vertices[j + 1];
                from.Out |= 1 << BaseIndex(to.Contig[k - 1]);
                var from2 = to.Reversed();
                var to2 = from.Reversed();
                from2.Out |= 1 << BaseIndex(to2.Contig[k - 1]);
            }
        }
    }

    #endregion
}
