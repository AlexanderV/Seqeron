#pragma warning disable S1905, S2234, S3398 // the explicit (float) casts mark the 32-bit float arithmetic of the reference; ls/le/gr/ge keep the order of math/xmath.h

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The <c>de</c> / <c>ade</c> / <c>amb_de</c> parameters of the SPAdes <c>DistanceEstimation</c> stage (<c>distance_estimation.info</c>, <c>config.info</c> <c>max_repeat_length</c>, <c>pe_params.info</c> <c>cluster_info</c>;
/// ablab/spades v3.15.5). The defaults are the isolate-mode defaults.
/// </summary>
public sealed record SpadesDistanceEstimationOptions
{
    /// <summary>The <c>de</c> block of the config files of <paramref name="mode"/>: no <c>mda_mode.info</c> / <c>isolate_mode.info</c> value of this block differs from the defaults (<c>raw_filter_threshold 0</c> of <c>--sc</c> is <see cref="SpadesPairInfoOptions.RawFilterThreshold"/>).</summary>
    public static SpadesDistanceEstimationOptions ForMode(SpadesAssemblyMode mode)
        => new()
        {
            ScaffoldingIndex = mode != SpadesAssemblyMode.Rna,        // rna_mode.info scaffolder.cluster_info false
            // distance_estimation.cpp: the PairInfoImprover of a metagenomic pipeline gets max size_t instead of config.max_repeat_length, so nothing is removed as contradictional
            MaxRepeatLength = mode is SpadesAssemblyMode.Meta or SpadesAssemblyMode.RnaViral or SpadesAssemblyMode.MetaPlasmid or SpadesAssemblyMode.MetaViral ? int.MaxValue : 8000,
        };

    /// <summary><c>de.clustered_filter_threshold</c> (2.0): clustered points of a lighter weight are removed (<c>PairInfoWeightChecker</c>).</summary>
    public double ClusteredFilterThreshold { get; init; } = 2.0;

    /// <summary><c>de.linkage_distance_coeff</c> (0.0): estimated distances closer than <c>size_t(coeff · deviation)</c> are merged into one cluster.</summary>
    public double LinkageDistanceCoefficient { get; init; }

    /// <summary><c>de.max_distance_coeff</c> (2.0): <c>size_t(coeff · deviation)</c> bounds the distance between a raw point and a path length.</summary>
    public double MaxDistanceCoefficient { get; init; } = 2.0;

    /// <summary><c>config.info max_repeat_length</c> (8000): edges at least that long take part in the removal of contradictional paired info (<c>PairInfoImprover</c>).
    /// <see cref="int.MaxValue"/> in <see cref="ForMode"/> of <see cref="SpadesAssemblyMode.Meta"/>: <c>distance_estimation.cpp</c> switches the removal off for metagenomic pipelines.</summary>
    public int MaxRepeatLength { get; init; } = 8000;

    /// <summary><c>pe_params.info scaffolder_options.cluster_info</c> (true): also fill the scaffolding index (<c>SmoothingDistanceEstimator</c>).</summary>
    public bool ScaffoldingIndex { get; init; } = true;

    /// <summary>Run the <c>PairInfoImprover</c> (<c>ImprovePairedInfo</c>: twice <c>RemoveContradictional</c> + <c>FillMissing</c>, <c>distance_estimation.cpp estimate_distance</c>); false = skip it.</summary>
    public bool ImprovePairedInfo { get; init; } = true;

    /// <summary><c>amb_de.enabled</c> (false in every shipped configuration): the <c>AmbiguousPairInfoChecker</c>. A point between two sides of simple bulges (haplotypes: both edges and both
    /// alternatives not above 1.5 · <see cref="AmbiguousHaplomeThreshold"/>, at most one clustered distance for the three other combinations) is kept when the direct weights
    /// (e1,e2) + (e1',e2') exceed the crossed ones (e1,e2') + (e1',e2), whatever its own weight; every other point goes through the weight filter. Applies to the clustered and the scaffolding index.</summary>
    public bool AmbiguousPairInfoFilter { get; init; }

    /// <summary><c>amb_de.haplom_threshold</c> (500): an edge belongs to one haplotype when its coverage is below 1.5 times this.</summary>
    public double AmbiguousHaplomeThreshold { get; init; } = 500;

    /// <summary><c>amb_de.relative_length_threshold</c> (0.8): the smallest length ratio of the two sides of a simple bulge.
    /// (<c>amb_de.relative_seq_threshold</c> is read by the reference but not used: its sequence comparison is commented out.)</summary>
    public double AmbiguousRelativeLengthThreshold { get; init; } = 0.8;

    /// <summary><c>ade.threshold</c> (80): maximal distance between two points of a cluster of the scaffolding estimator.</summary>
    public int SmoothingThreshold { get; init; } = 80;

    /// <summary><c>ade.delta_coeff</c> (0.4): data length · coefficient = maximal distance between a possible distance and the real peak.</summary>
    public double SmoothingDeltaCoefficient { get; init; } = 0.4;

    /// <summary><c>ade.percentage</c> (0.01): fraction of the data used for the baseline subtraction.</summary>
    public double SmoothingPercentage { get; init; } = 0.01;

    /// <summary><c>ade.cutoff</c> (3): number of the lowest Fourier frequencies kept.</summary>
    public int SmoothingCutoff { get; init; } = 3;

    /// <summary><c>ade.min_peak_points</c> (3): a cluster must have more points than this to be considered.</summary>
    public int SmoothingMinPeakPoints { get; init; } = 3;
}

/// <summary>A point of a clustered paired-info histogram (<c>omnigraph::de::Point</c>): the distance between the starts of <see cref="First"/> and <see cref="Second"/>, weight and variance (32-bit floats in SPAdes).</summary>
public sealed record SpadesClusteredPoint(int First, int Second, double Distance, double Weight, double Variance);

/// <summary>Result of the <c>DistanceEstimation</c> stage for one paired-end library.</summary>
/// <param name="Library">Index into the libraries that were passed.</param>
/// <param name="Clustered">The clustered index after filtering, <c>RefinePairedInfo</c> and the <c>PairInfoImprover</c> (both orientations of every pair, as the SPAdes index stores them; includes the initial <c>(e, e, 0, 0)</c> points).</param>
/// <param name="Scaffolding">The scaffolding index (<c>SmoothingDistanceEstimator</c>); empty when <see cref="SpadesDistanceEstimationOptions.ScaffoldingIndex"/> is false.</param>
/// <param name="ClusteredIndexSizeBeforeFilter">"Start filtering; library index size" of the clustered index (both orientations counted).</param>
/// <param name="ClusteredIndexSizeAfterFilter">"Done filtering; library index size" of the clustered index.</param>
/// <param name="ScaffoldingIndexSizeBeforeFilter">The same two counters of the scaffolding index.</param>
/// <param name="ScaffoldingIndexSizeAfterFilter">See <paramref name="ScaffoldingIndexSizeBeforeFilter"/>.</param>
/// <param name="ImproverStats">The two "Paired info stats: missing = M; contradictional = C" lines of the <c>PairInfoImprover</c>.</param>
/// <param name="ClusteredIndexSize">Size of the clustered index after the improver ("Creating extender; library index size").</param>
public sealed record SpadesLibraryDistances(
    int Library, IReadOnlyList<SpadesClusteredPoint> Clustered, IReadOnlyList<SpadesClusteredPoint> Scaffolding,
    int ClusteredIndexSizeBeforeFilter, int ClusteredIndexSizeAfterFilter, int ScaffoldingIndexSizeBeforeFilter, int ScaffoldingIndexSizeAfterFilter,
    IReadOnlyList<(int Missing, int Contradictional)> ImproverStats, int ClusteredIndexSize);

/// <summary>Result of <see cref="SequenceAssembler.EstimateSpadesDistances"/>.</summary>
/// <param name="PairInfo">The <c>PairInfoCount</c> result the stage ran on.</param>
/// <param name="Libraries">One entry per usable library (<see cref="SpadesLibraryPairInfo.Usable"/>), in input order.</param>
public sealed record SpadesDistanceEstimationResult(SpadesPairInfoResult PairInfo, IReadOnlyList<SpadesLibraryDistances> Libraries);

public static partial class SequenceAssembler
{
    /// <summary>
    /// The <c>DistanceEstimation</c> stage of SPAdes (<c>projects/spades/distance_estimation.cpp</c>, tag v3.15.5) on the result of <see cref="AssembleDeBruijnSpadesPairInfo"/>: for every usable library the raw paired
    /// index is clustered by <c>DistanceEstimator</c> (the lengths of the graph paths between the edges of a pair, <c>GraphDistanceFinder</c> over <c>PathProcessor</c>, give the distances the raw points are attached
    /// to), filtered by <c>PairInfoWeightChecker</c>, <c>RefinePairedInfo</c> resolves intersecting clusters, <c>PairInfoImprover</c> removes contradictional points of long edges and adds the points implied by the split paths
    /// (<c>SplitPathConstructor</c>), and the scaffolding index is filled for the edge pairs without a connecting path (<c>SmoothingDistanceEstimator</c>: <c>DataDivider</c>, <c>WeightDEWrapper</c>, <c>PeakFinder</c> with FFT smoothing).
    /// Points and weights are 32-bit floats compared with the 4-ULP <c>math::eq</c> of SPAdes.
    /// <para>Edge and vertex ids are those of the reference (<see cref="SpadesEdgeIdOrder.KmerIndex"/>, vertices made by the simplification included), <c>FillMissing</c> runs over the sixteen vertex chunks of one
    /// thread (<c>-t 1</c>) and <c>amb_de</c> is available as an option (off in every shipped configuration). Incoming edges are listed as <c>GraphCore::IncomingEdges</c> lists them (ascending conjugate edge id), which decides the
    /// order of the <c>PathProcessor</c> paths of equal distance and coverage.</para>
    /// </summary>
    /// <param name="pairInfo">Result of <see cref="AssembleDeBruijnSpadesPairInfo"/>.</param>
    /// <param name="options">Stage options; <c>null</c> = SPAdes defaults of the mode of <paramref name="pairInfo"/> (<see cref="SpadesPairInfoResult.Mode"/>, <see cref="SpadesDistanceEstimationOptions.ForMode"/>).</param>
    /// <exception cref="ArgumentNullException"><paramref name="pairInfo"/> is null.</exception>
    /// <remarks>The <c>VERIFY</c>s of the path bounds are <c>assert</c>s that SPAdes release builds compile out: a library whose insert size does not exceed k + 2 + deviation is estimated with the
    /// wrapped-around <c>size_t</c> bounds of the reference (no error).</remarks>
    public static SpadesDistanceEstimationResult EstimateSpadesDistances(SpadesPairInfoResult pairInfo, SpadesDistanceEstimationOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(pairInfo);
        options ??= SpadesDistanceEstimationOptions.ForMode(pairInfo.Mode);
        ArgumentOutOfRangeException.ThrowIfNegative(options.ClusteredFilterThreshold);
        ArgumentOutOfRangeException.ThrowIfNegative(options.AmbiguousHaplomeThreshold);
        ArgumentOutOfRangeException.ThrowIfNegative(options.AmbiguousRelativeLengthThreshold);
        ArgumentOutOfRangeException.ThrowIfNegative(options.LinkageDistanceCoefficient);
        ArgumentOutOfRangeException.ThrowIfNegative(options.MaxDistanceCoefficient);
        ArgumentOutOfRangeException.ThrowIfNegative(options.MaxRepeatLength);
        var results = new List<SpadesLibraryDistances>();
        if (pairInfo.Edges.Count == 0) return new SpadesDistanceEstimationResult(pairInfo, results);
        var graph = new SpadesDeGraph(pairInfo.Edges);
        foreach (var lib in pairInfo.Libraries)
        {
            if (!lib.Usable || lib.Estimate == null || lib.Type != SpadesLibraryType.PairedEnd) continue;       // DistanceEstimation::run: type() == PairedEnd only
            results.Add(SpadesDistanceEstimation.Run(graph, lib, options, pairInfo.VertexPositions));
        }

        return new SpadesDistanceEstimationResult(pairInfo, results);
    }

    /// <summary><see cref="AssembleDeBruijnSpadesPairInfo"/> followed by <see cref="EstimateSpadesDistances"/>.</summary>
    public static SpadesDistanceEstimationResult AssembleDeBruijnSpadesDistances(
        IReadOnlyList<string> reads, IReadOnlyList<int>? kSizes, IReadOnlyList<SpadesPairedLibrary> libraries,
        double? coverageBound = null, double? meanCoverage = null, bool careful = false,
        SpadesSimplificationOptions? options = null, SpadesPairInfoOptions? pairOptions = null, SpadesDistanceEstimationOptions? distanceOptions = null,
        SpadesAssemblyMode mode = SpadesAssemblyMode.Default, SpadesCoverageCutoff? coverageCutoff = null, IReadOnlyList<SpadesContigLibrary>? contigLibraries = null)
        => EstimateSpadesDistances(AssembleDeBruijnSpadesPairInfo(reads, kSizes, libraries, coverageBound, meanCoverage, careful, options, pairOptions, mode, coverageCutoff, contigLibraries), distanceOptions ?? SpadesDistanceEstimationOptions.ForMode(mode));

    #region math::eq / ls / le / gr / ge (common/math/xmath.h)

    /// <summary>The 4-ULP comparisons of <c>math/xmath.h</c> (sign-and-magnitude distance of the bit patterns); integers are compared by the same rule on their bits.</summary>
    internal static class XMath
    {
        private static uint Biased(uint sam) => (sam & 0x80000000u) != 0 ? ~sam + 1 : 0x80000000u | sam;
        private static ulong Biased(ulong sam) => (sam & 0x8000000000000000UL) != 0 ? ~sam + 1 : 0x8000000000000000UL | sam;

        public static bool Eq(float a, float b)
        {
            if (float.IsNaN(a) || float.IsNaN(b)) return false;
            uint x = Biased(BitConverter.SingleToUInt32Bits(a)), y = Biased(BitConverter.SingleToUInt32Bits(b));
            return (x >= y ? x - y : y - x) <= 4;
        }

        public static bool Eq(double a, double b)
        {
            if (double.IsNaN(a) || double.IsNaN(b)) return false;
            ulong x = Biased(BitConverter.DoubleToUInt64Bits(a)), y = Biased(BitConverter.DoubleToUInt64Bits(b));
            return (x >= y ? x - y : y - x) <= 4;
        }

        public static bool Eq(long a, long b)
        {
            ulong x = Biased(unchecked((ulong)a)), y = Biased(unchecked((ulong)b));
            return (x >= y ? x - y : y - x) <= 4;
        }

        public static bool Ls(float a, float b) => !Eq(a, b) && a < b;
        public static bool Gr(float a, float b) => Ls(b, a);
        public static bool Le(float a, float b) => !Ls(b, a);
        public static bool Ge(float a, float b) => !Ls(a, b);
        public static bool Ls(double a, double b) => !Eq(a, b) && a < b;
        public static bool Gr(double a, double b) => Ls(b, a);
        public static bool Le(double a, double b) => !Ls(b, a);
        public static bool Ge(double a, double b) => !Ls(a, b);
        public static bool Ls(long a, long b) => !Eq(a, b) && a < b;
        public static bool Ge(long a, long b) => !Ls(a, b);

        /// <summary><c>math::round_to_zero&lt;float&gt;</c> (float arithmetic: <c>(int) floor(floor(|t| + 0.5) + eps)</c> with <c>eps = 1e-5f</c>).</summary>
        public static int RoundToZero(float t)
        {
            float r = MathF.Floor((float)((float)(MathF.Abs(t) + 0.5f) + 1e-5f));
            int res = (int)r;
            return Ls(t, 0f) ? -res : res;
        }

        /// <summary><c>math::round&lt;double&gt;</c>: <c>floor(floor-eps(t + 0.5))</c> with <c>eps = 1e-10</c>.</summary>
        public static double Round(double t) => Math.Floor(t + 0.5 + 1e-10);
    }

    #endregion

    /// <summary>The graph of the stage (edges with both strands, vertices identified by their k-mer).</summary>
    internal sealed class SpadesDeGraph
    {
        public readonly int K;
        public readonly List<int> EdgeIds = new();
        private readonly Dictionary<int, SpadesGraphEdge> _edge = new();
        private readonly Dictionary<int, string> _start = new(), _end = new();
        private readonly Dictionary<string, List<int>> _out = new(StringComparer.Ordinal), _in = new(StringComparer.Ordinal);
        private readonly Dictionary<string, int> _vertexId = new(StringComparer.Ordinal);

        public SpadesDeGraph(IReadOnlyList<SpadesGraphEdge> edges)
        {
            K = edges[0].Sequence.Length - edges[0].Length;
            foreach (var e in edges.OrderBy(x => x.Id))
            {
                EdgeIds.Add(e.Id);
                _edge[e.Id] = e;
                string s = e.StartVertex ?? e.Sequence[..K], t = e.EndVertex ?? e.Sequence[^K..];
                _start[e.Id] = s;
                _end[e.Id] = t;
                if (!_out.TryGetValue(s, out var o)) _out[s] = o = new List<int>();
                o.Add(e.Id);
                if (!_in.TryGetValue(t, out var i)) _in[t] = i = new List<int>();
                i.Add(e.Id);
            }

            // GraphCore::IncomingEdges: the (id-sorted) outgoing edges of the conjugate vertex mapped through conjugate(), i.e. ascending conjugate id (F3120)
            foreach (var i in _in.Values) i.Sort((a, b) => Conj(a).CompareTo(Conj(b)));

            int n = 0;
            foreach (string v in _out.Keys.Concat(_in.Keys).Distinct(StringComparer.Ordinal).OrderBy(x => x, StringComparer.Ordinal))
                _vertexId[v] = n++;
        }

        public int Length(int e) => _edge[e].Length;
        public string Sequence(int e) => _edge[e].Sequence;
        public double FlankingCoverage(int e) => _edge[e].FlankingCoverage ?? _edge[e].Coverage;
        public int Conj(int e) => _edge[e].Conjugate;
        public double Coverage(int e) => _edge[e].Coverage;
        public string Start(int e) => _start[e];
        public string End(int e) => _end[e];
        public int VertexNumber(string v) => _vertexId[v];
        public IReadOnlyList<int> Outgoing(string v) => _out.TryGetValue(v, out var l) ? l : (IReadOnlyList<int>)Array.Empty<int>();
        public IReadOnlyList<int> Incoming(string v) => _in.TryGetValue(v, out var l) ? l : (IReadOnlyList<int>)Array.Empty<int>();
    }

    /// <summary>A paired-info point (<c>omnigraph::de::Point</c>): float distance, weight, variance.</summary>
    internal readonly record struct DePoint(float D, float W, float V);

    /// <summary><c>omnigraph::de::Histogram</c>: a flat set of points ordered (and deduplicated) by the ULP-aware distance.</summary>
    internal sealed class DeHistogram
    {
        public readonly List<DePoint> Points = new();

        public int LowerBound(float d)
        {
            int i = 0;
            while (i < Points.Count && XMath.Ls(Points[i].D, d)) i++;
            return i;
        }

        private int Find(float d)
        {
            int i = LowerBound(d);
            return i < Points.Count && !XMath.Ls(d, Points[i].D) ? i : -1;
        }

        public bool Insert(DePoint p)
        {
            if (Find(p.D) >= 0) return false;
            Points.Insert(LowerBound(p.D), p);
            return true;
        }

        /// <summary><c>PointT::operator+</c>: the merged cluster covers both.</summary>
        public static DePoint Plus(DePoint a, DePoint b)
        {
            float left = Math.Min((float)(a.D - a.V), (float)(b.D - b.V));
            float right = Math.Max((float)(a.D + a.V), (float)(b.D + b.V));
            return new DePoint((float)((float)(left + right) * 0.5f), (float)(a.W + b.W), (float)((float)(right - left) * 0.5f));
        }

        /// <summary><c>merge_point</c>: 1 when a point was inserted, 0 when it was merged into an equal one.</summary>
        public int MergePoint(DePoint p)
        {
            int i = Find(p.D);
            if (i < 0)
            {
                Points.Insert(LowerBound(p.D), p);
                return 1;
            }

            Points[i] = Plus(Points[i], p);
            return 0;
        }

        public int Merge(IReadOnlyList<DePoint> other)
        {
            if (Points.Count == 0)
            {
                foreach (var p in other) Insert(p);
                return Points.Count;
            }

            int old = Points.Count;
            foreach (var p in other) MergePoint(p);
            return Points.Count - old;
        }

        public int Erase(float d)
        {
            int i = Find(d);
            if (i < 0) return 0;
            Points.RemoveAt(i);
            return 1;
        }
    }

    /// <summary><c>PairedIndex</c> / <c>PairedBuffer</c> (<c>paired_info.hpp</c>, <c>paired_info_buffer.hpp</c>): points are stored in gap form (<c>d − length(e1)</c>), the conjugate pair shares the histogram.</summary>
    internal sealed class DeIndex
    {
        private readonly SpadesDeGraph _g;
        public readonly SortedDictionary<int, SortedDictionary<int, DeHistogram>> Store = new();
        public int Size;

        public DeIndex(SpadesDeGraph g) { _g = g; }

        private (int, int) ConjPair((int, int) ep) => (_g.Conj(ep.Item2), _g.Conj(ep.Item1));
        private static int Cmp((int, int) a, (int, int) b) => a.Item1 != b.Item1 ? a.Item1.CompareTo(b.Item1) : a.Item2.CompareTo(b.Item2);
        private ((int, int) Min, (int, int) Max) MinMax((int, int) ep) { var c = ConjPair(ep); return Cmp(ep, c) < 0 ? (ep, c) : (c, ep); }
        public bool IsCanonical(int e1, int e2) => Cmp((e1, e2), ConjPair((e1, e2))) <= 0;
        private bool SelfConj(int e1, int e2) => e1 == _g.Conj(e2);

        private DeHistogram? Hist(int e1, int e2) => Store.TryGetValue(e1, out var m) && m.TryGetValue(e2, out var h) ? h : null;

        private (bool Created, int Added) InsertOne((int, int) ep, DePoint p)
        {
            bool created = Hist(ep.Item1, ep.Item2) == null;
            if (created) Put(ep, new DeHistogram());
            return (created, Hist(ep.Item1, ep.Item2)!.MergePoint(p));
        }

        private (bool Created, int Added) InsertHist((int, int) ep, IReadOnlyList<DePoint> pts)
        {
            bool created = Hist(ep.Item1, ep.Item2) == null;
            if (created) Put(ep, new DeHistogram());
            return (created, Hist(ep.Item1, ep.Item2)!.Merge(pts));
        }

        private void Put((int, int) ep, DeHistogram h)
        {
            if (!Store.TryGetValue(ep.Item1, out var m)) Store[ep.Item1] = m = new SortedDictionary<int, DeHistogram>();
            m[ep.Item2] = h;
        }

        /// <summary><c>PairedIndex::Init</c> (<c>GraphPack::InitRRIndices</c>): the point <c>(e, e, 0, 0)</c> of every edge.</summary>
        public void Init()
        {
            foreach (int e in _g.EdgeIds) Add(e, e, new DePoint(0f, 0f, 0f));
        }

        public void Add(int e1, int e2, DePoint p)
        {
            float gap = (float)(p.D - (float)_g.Length(e1));
            InsertWithConj(e1, e2, new DePoint(gap, p.W, p.V));
        }

        private void InsertWithConj(int e1, int e2, DePoint p)
        {
            var (minep, maxep) = MinMax((e1, e2));
            bool sc = SelfConj(e1, e2);
            var (created, added) = InsertOne(minep, p);
            Size += sc ? added : 2 * added;
            if (created && !sc) Put(maxep, Hist(minep.Item1, minep.Item2)!);
            else if (sc) InsertOne(minep, p);
        }

        /// <summary><c>PairedIndex::Merge(buffer)</c>: only the canonical pair of every entry is merged (the conjugate view is created with it).</summary>
        public void MergeFrom(DeIndex buffer)
        {
            foreach (var (e1, m) in buffer.Store.ToList())
            {
                foreach (var (e2, h) in m.ToList())
                {
                    if (Cmp((e1, e2), ConjPair((e1, e2))) > 0) continue;
                    var (minep, maxep) = MinMax((e1, e2));
                    bool sc = SelfConj(e1, e2);
                    var (created, added) = InsertHist(minep, h.Points);
                    Size += sc ? added : 2 * added;
                    if (created && !sc) Put(maxep, Hist(minep.Item1, minep.Item2)!);
                    else if (sc) InsertHist(minep, h.Points);
                }
            }
        }

        /// <summary><c>Get(e1, e2)</c>: the points expanded for the orientation (e1, e2).</summary>
        public List<DePoint> Get(int e1, int e2)
        {
            var h = Hist(e1, e2);
            var res = new List<DePoint>();
            if (h == null) return res;
            float off = _g.Length(e1);
            foreach (var p in h.Points) res.Add(new DePoint((float)(p.D + off), p.W, p.V));
            return res;
        }

        /// <summary><c>Get(e1)</c>: every second edge (ascending) with its expanded histogram.</summary>
        public List<(int E2, List<DePoint> Hist)> GetEdge(int e1)
        {
            var res = new List<(int, List<DePoint>)>();
            if (Store.TryGetValue(e1, out var m))
                foreach (int e2 in m.Keys) res.Add((e2, Get(e1, e2)));
            return res;
        }

        public List<(int E2, List<DePoint> Hist)> GetHalf(int e1) => GetEdge(e1).Where(x => IsCanonical(e1, x.E2)).ToList();

        public List<(int, int)> Pairs() => Store.SelectMany(a => a.Value.Keys.Select(b => (a.Key, b))).ToList();
        public List<(int, int)> HalfPairs() => Pairs().Where(p => IsCanonical(p.Item1, p.Item2)).ToList();
        public bool Contains(int e) => Store.ContainsKey(e) || Store.ContainsKey(_g.Conj(e));

        /// <summary><c>Remove(e1, e2, point)</c>: the point and its conjugate; returns the number of removed entries.</summary>
        public int Remove(int e1, int e2, DePoint p)
        {
            float gap = (float)(p.D - (float)_g.Length(e1));
            var (minep, maxep) = MinMax((e1, e2));
            var h = Hist(minep.Item1, minep.Item2);
            int res = h?.Erase(gap) ?? 0;
            int removed = SelfConj(e1, e2) ? res : 2 * res;
            Size -= removed;
            foreach (var ep in new[] { maxep, minep })
            {
                var hh = Hist(ep.Item1, ep.Item2);
                if (hh != null && hh.Points.Count == 0)
                {
                    Store[ep.Item1].Remove(ep.Item2);
                    if (Store[ep.Item1].Count == 0) Store.Remove(ep.Item1);
                }
            }

            return removed;
        }

        public List<SpadesClusteredPoint> Dump()
        {
            var rows = new List<SpadesClusteredPoint>();
            foreach (var (a, b) in Pairs())
                foreach (var p in Get(a, b)) rows.Add(new SpadesClusteredPoint(a, b, p.D, p.W, p.V));
            return rows;
        }
    }

    /// <summary>The stage proper (see <see cref="EstimateSpadesDistances"/>).</summary>
    internal static class SpadesDistanceEstimation
    {
        private const int MaxCallCount = 3000, MaxDijkstraVertices = 3000, VertexUsageEnableThreshold = 500, MaxVertexUsage = 5;

        // ------------------------------------------------------------------ bounded Dijkstra + PathProcessor
        internal sealed class Dijkstra
        {
            /// <summary><c>Dijkstra::VertexLimitExceeded</c>: more than <c>max_vertex_number</c> vertices were reached.</summary>
            public bool VertexLimitExceeded;
            private readonly SpadesDeGraph _g;
            private readonly long _bound;
            private readonly int _maxVertices;
            public readonly Dictionary<string, long> Dist = new(StringComparer.Ordinal);

            public Dijkstra(SpadesDeGraph g, long bound, int maxVertices) { _g = g; _bound = bound; _maxVertices = maxVertices; }

            public void Run(string start)
            {
                var queue = new PriorityQueue<string, (long, int)>();
                queue.Enqueue(start, (0, _g.VertexNumber(start)));
                int count = 0;
                var done = new HashSet<string>(StringComparer.Ordinal);
                while (queue.TryDequeue(out string? v, out var pr))
                {
                    long d = pr.Item1;
                    if (!done.Add(v)) continue;
                    Dist[v] = d;
                    count++;
                    if (count > _maxVertices) { VertexLimitExceeded = true; continue; }
                    if (!(count < _maxVertices && d <= _bound)) continue;
                    foreach (int e in _g.Outgoing(v))
                    {
                        string w = _g.End(e);
                        if (Dist.ContainsKey(w)) continue;
                        long nd = d + _g.Length(e);
                        if (nd <= _bound) queue.Enqueue(w, (nd, _g.VertexNumber(w)));
                    }
                }
            }
        }

        /// <summary><c>PathProcessor(g, start, length_bound).Process(end, min_len, max_len, callback)</c>; the callback receives the path in forward order.</summary>
        internal static int ProcessPaths(SpadesDeGraph g, Dijkstra dj, string start, string end, long minLen, long maxLen, Action<List<int>> callback)
        {
            int errorCode = dj.VertexLimitExceeded ? 2 : 0;
            if (!dj.Dist.TryGetValue(end, out long endDist) || endDist > maxLen) return errorCode;
            var rev = new List<int>();
            var counts = new Dictionary<string, int>(StringComparer.Ordinal) { [end] = 1 };
            long currLen = 0;
            int calls = 0;
            bool usageTriggered = false;

            bool Go(string v)
            {
                if (++calls >= MaxCallCount) return true;
                if (v == start && currLen >= minLen)
                {
                    var fwd = new List<int>(rev);
                    fwd.Reverse();
                    callback(fwd);
                }

                var incoming = g.Incoming(v).Where(e => dj.Dist.ContainsKey(g.Start(e))).ToList();
                LibstdcxxSort.Sort(incoming, (a, b) =>
                {
                    long da = dj.Dist[g.Start(a)], db = dj.Dist[g.Start(b)];
                    return da != db ? da < db : g.Coverage(a) > g.Coverage(b);
                });
                foreach (int e in incoming)
                {
                    string sv = g.Start(e);
                    if (dj.Dist[sv] + g.Length(e) + currLen > maxLen) continue;
                    if (calls >= VertexUsageEnableThreshold && counts.GetValueOrDefault(sv) >= MaxVertexUsage) { usageTriggered = true; continue; }
                    currLen += g.Length(e);
                    rev.Add(e);
                    counts[sv] = counts.GetValueOrDefault(sv) + 1;
                    bool trigger = Go(sv);
                    counts[sv]--;
                    rev.RemoveAt(rev.Count - 1);
                    currLen -= g.Length(e);
                    if (trigger) return true;
                }

                return false;
            }

            bool called = Go(end);
            return errorCode | (called || usageTriggered ? 1 : 0);
        }

        /// <summary>
        /// A negative value of the reference that ends up in a <c>size_t</c> wraps to 2^64 − n: longer than any path of the graph. Held as a value this large that adding path lengths to it cannot
        /// overflow.
        /// </summary>
        private const long WrappedSizeT = long.MaxValue / 2;

        private static long AsSizeT(long value) => value < 0 ? WrappedSizeT : value;

        /// <summary><c>PairInfoPathLengthUpperBound</c>: <c>(size_t) floor(insert_size + delta − k − 2)</c>. Its <c>VERIFY(answer &gt; 0)</c> is compiled out of release builds, so a library whose insert
        /// size is below k + 2 − delta gets an unlimited bound (and one at exactly k + 2 − delta the bound 0).</summary>
        private static long UpperBound(int k, long insertSize, double delta)
            => AsSizeT((long)Math.Floor(0.0 + insertSize + delta - k - 2.0));

        private static long LowerBound(int k, int l1, int l2, int gap, double delta)
        {
            double ans = 0.0 + gap + k + 2.0 - l1 - l2 - delta;
            return XMath.Gr(ans, 0.0) ? (long)Math.Floor(ans) : 0;
        }

        /// <summary><c>GraphDistanceFinder</c>.</summary>
        private sealed class DistanceFinder
        {
            private readonly SpadesDeGraph _g;
            private readonly long _insertSize;
            private readonly int _gap;
            private readonly double _delta;

            public DistanceFinder(SpadesDeGraph g, long insertSize, long readLength, long delta)
            {
                _g = g;
                _insertSize = insertSize;
                _gap = unchecked((int)(insertSize - 2 * readLength));
                _delta = delta;
            }

            public SortedDictionary<int, List<long>> Fill(int e1, IEnumerable<int> seconds)
            {
                var res = new SortedDictionary<int, List<long>>();
                long ub = UpperBound(_g.K, _insertSize, _delta);
                var dj = new Dijkstra(_g, ub, MaxDijkstraVertices);
                dj.Run(_g.End(e1));
                foreach (int e2 in seconds.Distinct().OrderBy(x => x))
                {
                    long lb = LowerBound(_g.K, _g.Length(e1), _g.Length(e2), _gap, _delta);
                    var lens = new SortedSet<long>();
                    ProcessPaths(_g, dj, _g.End(e1), _g.Start(e2), lb, ub, p => lens.Add(p.Sum(x => (long)_g.Length(x))));
                    var list = lens.Select(x => x + _g.Length(e1)).ToList();
                    if (e1 == e2) list.Add(0);
                    list.Sort();
                    res[e2] = list;
                }

                return res;
            }
        }

        // ------------------------------------------------------------------ DistanceEstimator
        private static List<(int D, double W)> EstimateEdgePair(SpadesDeGraph g, int e1, int e2, List<DePoint> hist, List<long> rawForward, long maxDistance)
        {
            int firstLen = g.Length(e1), secondLen = g.Length(e2);
            int minD = XMath.RoundToZero(hist[0].D), maxD = XMath.RoundToZero(hist[^1].D);
            var forward = new List<float>();
            foreach (long raw in rawForward)
            {
                int length = (int)raw;
                if (minD - (int)maxDistance <= length && length <= maxD + (int)maxDistance) forward.Add(length);
            }

            var result = new List<(int, double)>();
            if (forward.Count == 0) return result;
            int cur = 0;
            var weights = new float[forward.Count];
            void AddW(int i, double w) => weights[i] = (float)(weights[i] + (float)w);
            float maxDist = maxDistance;
            foreach (var pt in hist)
            {
                float pd = pt.D;
                if (XMath.Ls((float)((float)(2f * pd) + (float)secondLen), (float)firstLen)) continue;
                while (cur + 1 < forward.Count && forward[cur + 1] < pd) cur++;
                if (cur + 1 < forward.Count && XMath.Ls((float)(forward[cur + 1] - pd), (float)(pd - forward[cur])))
                {
                    cur++;
                    if (XMath.Le(MathF.Abs((float)(forward[cur] - pd)), maxDist)) AddW(cur, pt.W);
                }
                else if (cur + 1 < forward.Count && XMath.Eq((float)(forward[cur + 1] - pd), (float)(pd - forward[cur])))
                {
                    if (XMath.Le(MathF.Abs((float)(forward[cur] - pd)), maxDist)) AddW(cur, (double)pt.W * 0.5);
                    cur++;
                    if (XMath.Le(MathF.Abs((float)(forward[cur] - pd)), maxDist)) AddW(cur, (double)pt.W * 0.5);
                }
                else if (XMath.Le(MathF.Abs((float)(forward[cur] - pd)), maxDist)) AddW(cur, pt.W);
            }

            for (int i = 0; i < forward.Count; i++)
                if (XMath.Ge(weights[i], 0f)) result.Add(((int)forward[i], weights[i]));
            return result;
        }

        private static List<DePoint> ClusterResult(List<(int D, double W)> estimated, long linkage)
        {
            var hist = new DeHistogram();
            int i = 0;
            while (i < estimated.Count)
            {
                int left = i;
                float weight = (float)estimated[i].W;
                while (i + 1 < estimated.Count && estimated[i + 1].D - estimated[i].D <= (int)linkage)
                {
                    i++;
                    weight = (float)(weight + (float)estimated[i].W);
                }

                float center = (float)((estimated[left].D + estimated[i].D) * 0.5);
                float variance = (float)((estimated[i].D - estimated[left].D) * 0.5);
                hist.Insert(new DePoint(center, weight, variance));
                i++;
            }

            return hist.Points;
        }

        /// <summary><c>DistanceEstimator::Estimate</c> with the virtual <c>ProcessEdge</c> (clustered or scaffolding).</summary>
        private static void Estimate(SpadesDeGraph g, DeIndex raw, DeIndex result, Action<int, DeIndex> processEdge)
        {
            var buffer = new DeIndex(g);
            foreach (int e in g.EdgeIds) processEdge(e, buffer);
            result.MergeFrom(buffer);
        }

        private static void AddToResult(DeIndex buffer, int e1, int e2, List<DePoint> clustered)
        {
            // PairedInfoBuffer = RawPointTraits: AddMany slices the variance off
            foreach (var p in clustered) buffer.Add(e1, e2, new DePoint(p.D, p.W, 0f));
        }

        // ------------------------------------------------------------------ filter, refine
        /// <summary><c>PairInfoFilter::Filter</c> with <c>PairInfoWeightChecker</c>, or with the <c>AmbiguousPairInfoChecker</c> around it (<c>amb_de.enabled</c>), which reads the index while it shrinks:
        /// the pairs are visited in the order of the (btree) index.</summary>
        private static (int Before, int After) Filter(DeIndex index, double threshold, SpadesDeGraph g, SpadesDistanceEstimationOptions o)
        {
            int before = index.Size;
            foreach (var (a, b) in index.Pairs())
            {
                bool? bulge = o.AmbiguousPairInfoFilter ? AmbiguousCheck(g, index, o, a, b) : null;
                var bad = index.Get(a, b).Where(p => !(bulge ?? XMath.Ge((double)p.W, threshold))).ToList();
                foreach (var p in bad) index.Remove(a, b, p);
            }

            return (before, index.Size);
        }

        // AmbiguousPairInfoChecker::Check: null = not a pair of bulge sides (the standard checker decides); the answer does not depend on the distance of the point
        private static bool? AmbiguousCheck(SpadesDeGraph g, DeIndex index, SpadesDistanceEstimationOptions o, int e1, int e2)
        {
            foreach (var (a, b) in new[] { (e1, e2), (g.Conj(e2), g.Conj(e1)) })       // the pair, then its backward view
            {
                if (g.Conj(a) == b || !OneHaplome(a) || !OneHaplome(b)) continue;
                if (OtherSide(a) is not { } a2 || OtherSide(b) is not { } b2 || !OneHaplome(a2) || !OneHaplome(b2)) continue;
                if (index.Get(a, b2).Count > 1 || index.Get(a2, b).Count > 1 || index.Get(a2, b2).Count > 1) continue;
                float direct = Weight(a, b) + Weight(a2, b2), crossed = Weight(a, b2) + Weight(a2, b);
                return direct > crossed;
            }

            return null;

            bool OneHaplome(int e) => g.Coverage(e) < 1.5 * o.AmbiguousHaplomeThreshold;
            float Weight(int x, int y) => index.Get(x, y) is { Count: 1 } h ? h[0].W : 0f;

            // GetOtherSideOfSimpleBulge: the first other edge between the same vertices (edge id order) of a similar length
            int? OtherSide(int edge)
            {
                foreach (int other in g.Outgoing(g.Start(edge)))
                    if (other != edge && g.End(other) == g.End(edge)
                        && (double)Math.Min(g.Length(edge), g.Length(other)) / Math.Max(g.Length(edge), g.Length(other)) >= o.AmbiguousRelativeLengthThreshold)
                        return other;
                return null;
            }
        }

        private static void Refine(DeIndex index)
        {
            foreach (var (a, b) in index.Pairs())
            {
                var infos = index.Get(a, b);
                if (infos.Count == 0) continue;
                var prev = infos[0];
                for (int i = 1; i < infos.Count; i++)
                {
                    var it = infos[i];
                    if (!XMath.Le(MathF.Abs((float)(it.D - prev.D)), (float)(it.V + prev.V))) continue;
                    float total = prev.W;
                    for (int j = i; j < infos.Count; j++)
                    {
                        var inner = infos[j];
                        total = (float)(total + inner.W);
                        if (XMath.Eq((float)(inner.D + prev.D), 0f))
                        {
                            float var = (float)(inner.D + inner.V);
                            for (int q = 0; q < j; q++) index.Remove(a, b, infos[q]);
                            index.Remove(a, b, inner);
                            index.Add(a, b, new DePoint(0f, total, var));
                            break;
                        }
                    }

                    break;
                }
            }
        }

        // ------------------------------------------------------------------ PairInfoImprover
        private static bool ClustersIntersect(DePoint p1, DePoint p2)
            => XMath.Le(p1.D, (float)((float)(p2.D + p1.V) + p2.V)) && XMath.Le(p2.D, (float)((float)(p1.D + p2.V) + p1.V));

        private static bool TryAdd(DeIndex index, int e1, int e2, DePoint p)
        {
            foreach (var q in index.Get(e1, e2))
                if (ClustersIntersect(q, p)) return false;
            index.Add(e1, e2, p);
            return true;
        }

        private static int CountPaths(SpadesDeGraph g, int e1, int e2, long minD, long maxD)
        {
            var dj = new Dijkstra(g, maxD, MaxDijkstraVertices);
            dj.Run(g.End(e1));
            int count = 0;
            ProcessPaths(g, dj, g.End(e1), g.Start(e2), AsSizeT(minD), maxD, _ => count++);        // min_len is a size_t: floor(negative) wraps, no path is long enough
            return count;
        }

        private static bool IsConsistent(SpadesDeGraph g, int e1, int e2, DePoint p1, DePoint p2)
        {
            if (XMath.Le(p1.D, 0f) || XMath.Le(p2.D, 0f) || XMath.Gr(p1.D, p2.D)) return true;
            double piDist = (float)(p2.D - p1.D);
            int firstLength = g.Length(e1);
            double var = (float)(p1.V + p2.V);
            if (XMath.Le(piDist, firstLength + var) && XMath.Le((double)firstLength, piDist + var))
            {
                if (g.End(e1) == g.Start(e2)) return true;
                return CountPaths(g, e1, e2, 0, (long)Math.Ceiling(piDist - firstLength + var)) > 0;
            }

            if (XMath.Gr(p2.D, (float)(p1.D + (float)firstLength)))
                return CountPaths(g, e1, e2, (long)Math.Floor(piDist - firstLength - var), (long)Math.Ceiling(piDist - firstLength + var)) > 0;
            return false;
        }

        private static int RemoveContradictional(SpadesDeGraph g, DeIndex index, int maxRepeatLength)
        {
            var toRemove = new DeIndex(g);
            foreach (int e in g.EdgeIds)
            {
                if (g.Length(e) < maxRepeatLength || !index.Contains(e)) continue;
                var all = index.GetEdge(e);
                foreach (var (e1, h1) in all)
                    foreach (var (e2, h2) in all)
                    {
                        if (e1 == e2) continue;
                        foreach (var p1 in h1)
                            foreach (var p2 in h2)
                            {
                                if (IsConsistent(g, e1, e2, p1, p2)) continue;
                                if (XMath.Ls(p1.W, p2.W)) toRemove.Add(e, e1, p1);
                                else toRemove.Add(e, e2, p2);
                            }
                    }
            }

            int cnt = 0;
            foreach (var (a, b) in toRemove.HalfPairs())
                foreach (var p in toRemove.Get(a, b)) cnt += index.Remove(a, b, p);
            return cnt;
        }

        /// <summary><c>GetCommonPathsEnd</c>. Its <c>VERIFY</c>s (<c>min_dist</c>, <c>max_dist</c> ≥ length(e1)) are compiled out of release builds: <c>min_dist</c> is used nowhere else, and
        /// <c>max_dist − length(e1)</c> wraps around as a <c>size_t</c>.</summary>
        private static List<int> CommonPathEnd(SpadesDeGraph g, int e1, int e2, long maxDist, Dijkstra dj)
        {
            var res = new List<int>();
            long dist = AsSizeT(maxDist - g.Length(e1));
            string cv = g.Start(e2);
            if (!dj.Dist.TryGetValue(cv, out long cur) || cur > dist) return res;
            long suffix = 0;
            while (cur > 0)
            {
                bool found = false;
                int prev = 0;
                foreach (int e in g.Incoming(cv))
                {
                    if (dj.Dist.TryGetValue(g.Start(e), out long sd) && suffix + g.Length(e) + sd <= dist)
                    {
                        if (found)
                        {
                            res.Reverse();
                            return res;
                        }

                        found = true;
                        prev = e;
                    }
                }

                if (!found) return res;
                suffix += g.Length(prev);
                cur -= g.Length(prev);
                cv = g.Start(prev);
                res.Add(prev);
            }

            res.Reverse();
            return res;
        }

        private static int FillMissing(SpadesDeGraph g, DeIndex index, double isMean, double isVar, List<List<int>> chunks)
        {
            // one buffer per chunk; the buffers are then added to the index in chunk order, so the first chunk that implies a point decides its weight
            var buffers = chunks.Select(chunk => ImpliedPoints(g, index, isMean, isVar, chunk)).ToList();
            int cnt = 0;
            foreach (var toAdd in buffers)
                foreach (var (a, b) in toAdd.HalfPairs())
                    foreach (var p in toAdd.Get(a, b))
                        if (TryAdd(index, a, b, p)) cnt++;
            return cnt;
        }

        /// <summary><c>PairInfoImprover::FillMissing</c> splits <c>ConstEdgeIterator</c> (vertices by id, their outgoing edges by id) into <c>16 · threads</c> vertex chunks of equal size, the rest in the first
        /// one (<c>IterationHelper::Chunks</c>; one thread here). Without reference vertex ids: one chunk, edges by id.</summary>
        private static List<List<int>> FillMissingChunks(SpadesDeGraph g, IReadOnlyDictionary<string, int>? vertexIds)
        {
            if (vertexIds == null) return new List<List<int>> { g.EdgeIds };
            var vertices = vertexIds.OrderBy(x => x.Value).Select(x => x.Key).ToList();
            const int chunkCount = 16;
            int size = vertices.Count / chunkCount, extra = vertices.Count - chunkCount * size;
            var chunks = new List<List<int>>();
            var current = new List<int>();
            for (int i = 0; i < vertices.Count; i++)
            {
                current.AddRange(g.Outgoing(vertices[i]));
                if (size > 0 && i >= extra && (i - extra + 1) % size == 0)
                {
                    chunks.Add(current);
                    current = new List<int>();
                }
            }

            if (size == 0) chunks.Add(current);
            return chunks;
        }

        private static DeIndex ImpliedPoints(SpadesDeGraph g, DeIndex index, double isMean, double isVar, List<int> edges)
        {
            var toAdd = new DeIndex(g);
            foreach (int cur in edges)
            {
                var infos = new List<(int E2, DePoint P)>();
                foreach (var (e2, h) in index.GetEdge(cur))
                    foreach (var p in h) infos.Add((e2, p));
                if (infos.Count == 0) continue;
                infos.Sort((a, b) => a.P.D != b.P.D ? b.P.D.CompareTo(a.P.D) : a.E2.CompareTo(b.E2));
                var used = new bool[infos.Count];
                long ub = UpperBound(g.K, (long)isMean, isVar);
                var dj = new Dijkstra(g, ub, MaxDijkstraVertices);
                dj.Run(g.End(cur));
                for (int i = infos.Count; i > 0; i--)
                {
                    var (second, p) = infos[i - 1];
                    double d = p.D;
                    if (XMath.Le(d, 0.0) || used[i - 1]) continue;
                    var common = CommonPathEnd(g, cur, second, (long)(d + p.V), dj);
                    var sub = new List<(int, DePoint)>();
                    if (common.Count > 0)
                    {
                        long total = common.Sum(x => (long)g.Length(x));
                        foreach (int x in common)
                        {
                            var cp = new DePoint((float)(d - (double)total), p.W, p.V);
                            sub.Add((x, cp));
                            total -= g.Length(x);
                            for (int ind = 0; ind + 1 < i; ind++)
                                if (infos[ind].E2 == x && XMath.Eq(infos[ind].P.D, cp.D)) used[ind] = true;
                        }
                    }

                    sub.Add((second, p));
                    foreach (var (b, pt) in sub) TryAdd(toAdd, cur, b, pt);
                }
            }

            return toAdd;
        }

        // ------------------------------------------------------------------ scaffolding index
        private sealed class WeightWrapper
        {
            private readonly int _insertSize, _leftX;
            private readonly List<double> _hist = new();

            public WeightWrapper(IReadOnlyDictionary<int, long> hist, double insertSize)
            {
                _insertSize = (int)insertSize;
                var keys = hist.Keys.OrderBy(x => x).ToList();
                double total = hist.Values.Sum();
                _leftX = keys[0];
                int prev = keys[0];
                long prevVal = hist[prev];
                _hist.Add(prevVal / total);
                for (int ki = 1; ki < keys.Count; ki++)
                {
                    int x = keys[ki];
                    long y = hist[x];
                    double tan = ((double)y - (double)prevVal) / (x - prev);
                    for (int i = prev + 1; i <= x; i++) _hist.Add(((double)prevVal + tan * (i - prev)) / total);
                    prev = x;
                    prevVal = y;
                }
            }

            public double Weight(int x)
            {
                int xx = _insertSize - _leftX + x - 1;
                if (!(xx >= 0 && xx < _hist.Count)) return 0.0;
                return 1000.0 * _hist[xx];
            }
        }

        private static void Fft(double[] re, double[] im, bool invert)
        {
            int n = re.Length, lg = 0;
            while ((1 << lg) < n) lg++;
            int Rev(int num)
            {
                int r = 0;
                for (int i = 0; i < lg; i++)
                    if ((num & (1 << i)) != 0) r |= 1 << (lg - 1 - i);
                return r;
            }

            for (int i = 0; i < n; i++)
            {
                int r = Rev(i);
                if (i < r)
                {
                    (re[i], re[r]) = (re[r], re[i]);
                    (im[i], im[r]) = (im[r], im[i]);
                }
            }

            for (int len = 2; len < 1 + n; len <<= 1)
            {
                double ang = 2 * Math.PI / len * (invert ? -1 : 1);
                double wlr = Math.Cos(ang), wli = Math.Sin(ang);
                for (int i = 0; i < n; i += len)
                {
                    double wr = 1.0, wi = 0.0;
                    for (int j = 0; j < (len >> 1); j++)
                    {
                        double ur = re[i + j], ui = im[i + j];
                        double xr = re[i + j + (len >> 1)], xi = im[i + j + (len >> 1)];
                        double vr = xr * wr - xi * wi, vi = xr * wi + xi * wr;
                        re[i + j] = ur + vr;
                        im[i + j] = ui + vi;
                        re[i + j + (len >> 1)] = ur - vr;
                        im[i + j + (len >> 1)] = ui - vi;
                        double nr = wr * wlr - wi * wli, ni = wr * wli + wi * wlr;
                        wr = nr;
                        wi = ni;
                    }
                }
            }

            if (invert)
                for (int i = 0; i < n; i++)
                {
                    re[i] /= n;
                    im[i] /= n;
                }
        }

        /// <summary><c>PeakFinder</c> (<c>peak_finder.hpp</c>): linear extension of the cluster, FFT low-pass smoothing, peak listing.</summary>
        private sealed class PeakFinder
        {
            private readonly double[] _y;
            private readonly int _delta, _xl, _xr, _n;
            private readonly double _percentage;
            private double[] _re, _im;

            public PeakFinder(int[] x, double[] y, int delta, double percentage)
            {
                _y = y;
                _delta = delta;
                _percentage = percentage;
                _xl = x[0];
                _xr = x[^1] + 1;
                _n = _xr - _xl;
                _re = new double[_n];
                _im = new double[_n];
                int ind = 0, size = x.Length;
                for (int i = 0; i < _n; i++)
                {
                    if (ind == size - 1) _re[i] = _xr;
                    else _re[i] = (((double)(i + _xl - x[ind])) * y[ind + 1] + y[ind] * (double)(x[ind + 1] - i - _xl)) / (double)(1 * (x[ind + 1] - x[ind]));
                    if (ind < size - 1 && i == x[ind + 1] - _xl) ind++;
                }
            }

            public void Smooth(int cutoff)
            {
                if (_n == 1)
                {
                    _re[0] = _y[0];
                    _im[0] = 0;
                    return;
                }

                int np = (int)((double)_n * _percentage);
                if (np == 0) np++;
                double mb = 0, me = 0;
                for (int i = 0; i < np; i++)
                {
                    mb += _re[i];
                    me += _re[_n - i - 1];
                }

                mb /= 1.0 * np;
                me /= 1.0 * np;
                double x1 = np / 2.0, x2 = _n - np / 2.0, y1 = mb, y2 = me;
                double Base(int i) => y1 + (y2 - y1) * ((double)i - x1) / (x2 - x1);
                for (int i = 0; i < _n; i++) _re[i] -= Base(i);
                int padded = 1;
                while (padded < _n) padded <<= 1;
                Array.Resize(ref _re, padded);
                Array.Resize(ref _im, padded);
                Fft(_re, _im, false);
                int ncrit = cutoff;
                for (int i = 0; i < _n && i < ncrit; i++)
                {
                    double f = 1.0 - ((double)i * (double)i * 1.0) / (double)((long)ncrit * ncrit);
                    _re[i] *= f;
                    _im[i] *= f;
                }

                for (int i = ncrit; i < _re.Length; i++)
                {
                    _re[i] = 0;
                    _im[i] = 0;
                }

                Fft(_re, _im, true);
                for (int i = 0; i < _n; i++) _re[i] += Base(i);
            }

            private double R(int d) => _re[d - _xl];

            private bool IsPeak(int peak)
            {
                int im = peak;
                for (int j = _xl; j < _xr; j++)
                    if (XMath.Ls(R(im), R(j))) im = j;
                return Math.Abs(im - peak) <= _delta;
            }

            public List<(int D, double W)> ListPeaks()
            {
                var was = new bool[_n];
                var peaks = new SortedDictionary<int, double>();
                int iteration = 0;
                for (int l = 0; l < _n; l++)
                {
                    if (was[l]) continue;
                    was[l] = true;
                    int index = l + _xl;
                    while (index < _xr - 1 && index > _xl && iteration < 5)
                    {
                        double rd = R(index + 1) - R(index), ld = R(index) - R(index - 1);
                        if (XMath.Gr(rd, 0.0) && XMath.Gr(rd, -ld))
                        {
                            index++;
                            if ((iteration & 1) == 0) ++iteration;
                        }
                        else if (XMath.Le(ld, 0.0))
                        {
                            index--;
                            if ((iteration & 1) == 1) ++iteration;
                        }
                        else break;
                    }

                    if (index < 0) continue;
                    if (IsPeak(index))
                    {
                        double w = 0.0;
                        int lb = _xl > index - 20 ? _xl : index - 20, rb = _xr < index + 1 + 20 ? _xr : index + 1 + 20;
                        for (int i = lb; i < rb; i++) w += _re[i - _xl];
                        peaks.TryAdd(index, 100.0 * w);
                    }
                }

                return peaks.Select(kv => (kv.Key, kv.Value)).ToList();
            }
        }

        private static void MergeInto(List<DePoint> what, DeHistogram where, int shift)
        {
            if (what.Count == 0) return;
            var shifted = what.Select(p => new DePoint((float)(p.D + (float)shift), p.W, p.V)).ToList();
            if (where.Points.Count == 0
                || XMath.Ls(where.Points[^1].D, (float)(what[0].D + (float)shift))
                || XMath.Gr(where.Points[0].D, (float)(what[^1].D + (float)shift)))
            {
                foreach (var p in shifted) where.Insert(p);
                return;
            }

            foreach (var p in shifted)
            {
                int i = where.LowerBound(p.D);
                if (i < where.Points.Count && XMath.Eq(p.D, where.Points[i].D))
                {
                    var q = new DePoint(p.D, (float)(p.W + where.Points[i].W), p.V);
                    where.Erase(q.D);
                    where.Insert(q);
                }
                else where.Points.Insert(i, p);
            }
        }

        private static void ExtendRight(SpadesDeGraph g, DeIndex raw, int first, int current, DeHistogram data, int shift, int maxShift)
        {
            if (current == first) return;
            string end = g.End(current);
            if (g.Incoming(end).Count > 1) return;
            foreach (int next in g.Outgoing(end))
            {
                var h = raw.Get(first, next);
                if (-shift < maxShift) ExtendRight(g, raw, first, next, data, shift - g.Length(current), maxShift);
                MergeInto(h, data, shift - g.Length(current));
            }
        }

        private static List<(int D, double W)> FindEdgePairDistances(SpadesDeGraph g, int e1, int e2, DeHistogram rawHist, SpadesDistanceEstimationOptions o, WeightWrapper wrap)
        {
            long firstLen = g.Length(e1), secondLen = g.Length(e2);
            var data = new List<DePoint>();
            foreach (var p in rawHist.Points)
            {
                int rd = XMath.RoundToZero(p.D);
                if (XMath.Ge(2L * rd + secondLen, firstLen) && (long)rd + 1000L >= firstLen) data.Add(p);
            }

            var result = new List<(int D, double W)>();
            double pictureWeight = 0.0;
            foreach (var p in data) pictureWeight += p.W;
            if (XMath.Ls(pictureWeight, 3.0)) return result;

            var infos = new List<(int X, float W)>();
            var clusters = new List<(int B, int E)>();
            int begin = 0;
            for (int i = 0; i < data.Count; i++)
            {
                bool isNew = i == data.Count - 1 || XMath.Gr(MathF.Abs((float)(data[i + 1].D - data[i].D)), (float)o.SmoothingThreshold);
                if (!isNew) continue;
                int lo = XMath.RoundToZero(data[begin].D), hi = XMath.RoundToZero(data[i].D);
                int nb = infos.Count;
                for (int j = lo; j <= hi; j++)
                {
                    double val = 0.0;
                    for (int k = begin; k <= i; k++) val += (double)data[k].W * wrap.Weight(j - XMath.RoundToZero(data[k].D));
                    infos.Add((j, (float)val));
                }

                clusters.Add((nb, infos.Count));
                begin = i + 1;
            }

            foreach (var (b, e) in clusters)
            {
                int dataLength = infos[e - 1].X - infos[b].X + 1;
                if (e - b <= o.SmoothingMinPeakPoints) continue;
                int delta = (int)XMath.Round((double)dataLength * o.SmoothingDeltaCoefficient);
                var xs = new int[e - b];
                var ys = new double[e - b];
                for (int i = b; i < e; i++)
                {
                    xs[i - b] = infos[i].X;
                    ys[i - b] = infos[i].W;
                }

                var pf = new PeakFinder(xs, ys, delta, o.SmoothingPercentage);
                pf.Smooth(o.SmoothingCutoff);
                var peaks = pf.ListPeaks();
                if (peaks.Count == 0) continue;
                int im = 0;
                for (int i = 0; i < peaks.Count; i++)
                    if (XMath.Ls(peaks[im].W, peaks[i].W)) im = i;
                result.Add(peaks[im]);
            }

            if (result.Count == 0) return result;
            int imax = 0;
            for (int i = 0; i < result.Count; i++)
                if (XMath.Ls(result[imax].W, result[i].W)) imax = i;
            return result.Where(r => r.W > .5 * result[imax].W).ToList();
        }

        // ------------------------------------------------------------------ the stage for one library
        public static SpadesLibraryDistances Run(SpadesDeGraph g, SpadesLibraryPairInfo lib, SpadesDistanceEstimationOptions o, IReadOnlyDictionary<string, int>? vertexIds = null)
        {
            var est = lib.Estimate!;
            var raw = new DeIndex(g);
            foreach (var p in lib.RawIndex)
            {
                if (!raw.Store.TryGetValue(p.First, out var m)) raw.Store[p.First] = m = new SortedDictionary<int, DeHistogram>();
                if (!m.TryGetValue(p.Second, out var h)) m[p.Second] = h = new DeHistogram();
                h.Insert(new DePoint((float)(p.Distance - (float)g.Length(p.First)), (float)p.Weight, 0f));
            }

            double dev = est.Deviation;
            long delta = (long)dev;
            long linkage = (long)(o.LinkageDistanceCoefficient * dev);
            var finder = new DistanceFinder(g, (long)XMath.Round(est.Mean), lib.ReadLength, delta);
            long maxDistance = (long)(o.MaxDistanceCoefficient * dev);

            var clustered = new DeIndex(g);
            clustered.Init();
            Estimate(g, raw, clustered, (e1, buffer) =>
            {
                var halves = raw.GetHalf(e1);
                var forwards = finder.Fill(e1, halves.Select(x => x.E2));
                foreach (var (e2, hist) in halves)
                {
                    var estimated = EstimateEdgePair(g, e1, e2, hist, forwards[e2], maxDistance);
                    AddToResult(buffer, e1, e2, ClusterResult(estimated, linkage));
                }
            });
            var (cb, ca) = Filter(clustered, o.ClusteredFilterThreshold, g, o);
            Refine(clustered);
            var stats = new List<(int, int)>();
            if (o.ImprovePairedInfo)
            {
                var chunks = FillMissingChunks(g, vertexIds);
                for (int round = 0; round < 2; round++)
                {
                    int extra = RemoveContradictional(g, clustered, o.MaxRepeatLength);
                    int missing = FillMissing(g, clustered, est.Mean, dev, chunks);
                    stats.Add((missing, extra));
                }
            }

            var scaffolding = new List<SpadesClusteredPoint>();
            int sb = 0, sa = 0;
            if (o.ScaffoldingIndex && est.Distribution.Count > 0)
            {
                var scaf = new DeIndex(g);
                scaf.Init();
                var wrap = new WeightWrapper(est.Distribution, est.Mean);
                Estimate(g, raw, scaf, (e1, buffer) =>
                {
                    var halves = raw.GetHalf(e1);
                    var forwards = finder.Fill(e1, halves.Select(x => x.E2));
                    foreach (var (e2, hist) in halves)
                    {
                        var data = new DeHistogram();
                        foreach (var p in hist) data.Insert(p);
                        ExtendRight(g, raw, e1, e2, data, 0, 1000);
                        var estimated = forwards[e2].Count == 0 ? FindEdgePairDistances(g, e1, e2, data, o, wrap) : new List<(int, double)>();
                        AddToResult(buffer, e1, e2, ClusterResult(estimated, linkage));
                    }
                });
                (sb, sa) = Filter(scaf, 0.0, g, o);
                scaffolding = scaf.Dump();
            }

            return new SpadesLibraryDistances(lib.Library, clustered.Dump(), scaffolding, cb, ca, sb, sa, stats, clustered.Size);
        }
    }
}
