using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Annotation;

// EPIGEN-CHROM-001 — MACS3 `callpeak` from read intervals (Zhang et al. 2008, Genome Biol 9:R137; MACS3 3.1.0
// PeakDetect / CallPeakUnit / PileupV2 / PeakModel): duplicate filtering, the paired-peak fragment-size model or a fixed
// extension, fragment pileup, local lambda, Poisson p-scores, Benjamini–Hochberg q-scores over the genome and narrow peaks.
// Single precision is used wherever MACS3 stores float32, so that ties and cut-off boundaries agree.
public static partial class EpigeneticsAnalyzer
{
    #region Types

    /// <summary>One aligned read (single-end) or fragment (paired-end): a BED interval.</summary>
    /// <param name="Chromosome">Sequence name.</param>
    /// <param name="Start">0-based start.</param>
    /// <param name="End">0-based exclusive end.</param>
    /// <param name="ReverseStrand">Single-end only: <c>true</c> for a <c>-</c> strand read, whose 5' end is <see cref="End"/>.</param>
    public readonly record struct ReadInterval(string Chromosome, int Start, int End, bool ReverseStrand = false);

    /// <summary>Options of <see cref="CallPeaks"/>; the defaults are those of <c>macs3 callpeak</c> 3.1.0.</summary>
    public sealed record PeakCallingOptions
    {
        /// <summary>Effective genome size (<c>-g</c>; default MACS <c>hs</c>).</summary>
        public double EffectiveGenomeSize { get; init; } = 2_913_022_398;

        /// <summary>Intervals are whole fragments (<c>-f BEDPE</c>): no strand, no model, no shift.</summary>
        public bool PairedEnd { get; init; }

        /// <summary>Skip the paired-peak model and extend reads to <see cref="ExtensionSize"/> (<c>--nomodel</c>).</summary>
        public bool NoModel { get; init; }

        /// <summary>Fragment size used with <see cref="NoModel"/> or as the <see cref="FixBimodal"/> fall-back (<c>--extsize</c>).</summary>
        public int ExtensionSize { get; init; } = 200;

        /// <summary>Shift of the 5' ends before extension, positive toward 3' (<c>--shift</c>; treatment only).</summary>
        public int Shift { get; init; }

        /// <summary>Fall back to <see cref="ExtensionSize"/> when the model cannot be built or d ≤ 2 × tag size (<c>--fix-bimodal</c>).</summary>
        public bool FixBimodal { get; init; }

        /// <summary>Lower fold enrichment of the model-building regions (<c>-m</c>, first value).</summary>
        public int ModelFoldLower { get; init; } = 5;

        /// <summary>Upper fold enrichment of the model-building regions (<c>-m</c>, second value).</summary>
        public int ModelFoldUpper { get; init; } = 50;

        /// <summary>Band width of the model (<c>--bw</c>).</summary>
        public int BandWidth { get; init; } = 300;

        /// <summary>Smallest fragment size the model may predict, exclusive (<c>--d-min</c>).</summary>
        public int MinModelFragmentSize { get; init; } = 20;

        /// <summary>q-value cut-off (<c>-q</c>); ignored when <see cref="PValueCutoff"/> is set.</summary>
        public double QValueCutoff { get; init; } = 0.05;

        /// <summary>p-value cut-off (<c>-p</c>).</summary>
        public double? PValueCutoff { get; init; }

        /// <summary>Tags kept per position and strand (pairs per identical fragment) (<c>--keep-dup</c>, default 1); <c>null</c> = all.</summary>
        public int? KeepDuplicates { get; init; } = 1;

        /// <summary><c>--keep-dup auto</c>: the limit is the binomial quantile at 1 − 1e-5; overrides <see cref="KeepDuplicates"/>.</summary>
        public bool AutoKeepDuplicates { get; init; }

        /// <summary>Tag size (<c>-s</c>); <c>null</c> = mean length of the first 10 treatment intervals. Paired-end input always uses the mean fragment length (MACS).</summary>
        public int? TagSize { get; init; }

        /// <summary>Minimum peak length (<c>--min-length</c>); <c>null</c> = fragment size.</summary>
        public int? MinLength { get; init; }

        /// <summary>Maximum gap between significant segments (<c>--max-gap</c>); <c>null</c> = tag size.</summary>
        public int? MaxGap { get; init; }

        /// <summary>Small local-lambda window (<c>--slocal</c>); 0 = skip.</summary>
        public int SmallLocal { get; init; } = 1000;

        /// <summary>Large local-lambda window (<c>--llocal</c>); 0 = skip.</summary>
        public int LargeLocal { get; init; } = 10000;

        /// <summary>Use the background lambda only (<c>--nolambda</c>).</summary>
        public bool NoLambda { get; init; }

        /// <summary>Scale the smaller sample up to the larger one (<c>--scale-to large</c>; default scales to the smaller).</summary>
        public bool ScaleToLarge { get; init; }

        /// <summary>Minimum fold enrichment at the summit (<c>--fe-cutoff</c>).</summary>
        public double FoldEnrichmentCutoff { get; init; } = 1.0;

        /// <summary>Also return the pileup, lambda and score track (<c>-B</c> plus <c>bdgcmp -m ppois qpois</c>).</summary>
        public bool IncludeTrack { get; init; }

        /// <summary>
        /// Signal per million reads (<c>--SPMR</c>): the treatment pileup and control lambda of the <see cref="IncludeTrack"/> track are divided by the
        /// depth, in millions of reads (fragments), of the library the two tracks were scaled to — the control when the treatment was scaled down to
        /// it, else the treatment (MACS3 <c>CallerFromAlignments.__write_bedGraph_for_a_chromosome</c>). Only the track values change: the p-/q-scores,
        /// the peaks and every statistic keep the raw pileup, as in MACS3. No effect without <see cref="IncludeTrack"/>.
        /// </summary>
        public bool Spmr { get; init; }

        /// <summary>
        /// Custom treatment-to-control scaling ratio (<c>--ratio</c>): replaces the library-size ratio (treatment sum / control sum of the pileup
        /// lengths) that scales the control lambda to the treatment, or the treatment to the control; which of the two is scaled and the background
        /// lambda still follow the library sizes (<c>--scale-to</c>). <c>null</c> or exactly 1 = the library-size ratio (MACS3 treats 1.0 as "not set").
        /// No effect without a control. Note: <c>macs3 callpeak --help</c> (3.1.0) lists <c>--ratio</c> as "obsolete ... won't have any effect", but
        /// <c>PeakDetect.__call_peaks_w_control</c> applies it and the 3.1.0 output changes with it; this follows the code and the output.
        /// </summary>
        public double? ScalingRatio { get; init; }

        /// <summary>Split every peak at its sub-peak summits (<c>--call-summits</c>); the smoothing length is the minimum peak length.</summary>
        public bool CallSummits { get; init; }

        /// <summary>
        /// Call broad regions (<c>--broad</c>): strong regions (the <see cref="QValueCutoff"/> / <see cref="PValueCutoff"/>) linked through weak
        /// regions (<see cref="BroadCutoff"/>) across gaps up to four times <see cref="MaxGap"/>. Not combinable with <see cref="CallSummits"/>.
        /// </summary>
        public bool Broad { get; init; }

        /// <summary>Cut-off of the weak regions (<c>--broad-cutoff</c>): a q-value, or a p-value when <see cref="PValueCutoff"/> is set.</summary>
        public double BroadCutoff { get; init; } = 0.1;

        /// <summary>Also return the cut-off analysis table (<c>--cutoff-analysis</c>).</summary>
        public bool CutoffAnalysis { get; init; }

        /// <summary>Balance the libraries by random sampling instead of scaling (<c>--down-sample</c>); needs a control.</summary>
        public bool DownSample { get; init; }

        /// <summary>
        /// The summation order of the cross-correlation of the fragment-size model. MACS3 calls <c>numpy.correlate</c>, which sums each lag with the CPU-specific
        /// <c>ddot</c> kernel of the OpenBLAS inside NumPy; the last digits of the correlation (visible in <c>_model.r</c>) therefore depend on the host CPU
        /// (<c>OPENBLAS_CORETYPE=Haswell</c> versus <c>SkylakeX</c> changes 598 of 1200 values in the same run). The default reproduces AVX-512 hosts.
        /// </summary>
        public NumpyDotKernel ModelDotKernel { get; init; } = NumpyDotKernel.Avx512;

        /// <summary>Seed of <see cref="DownSample"/> (<c>--seed</c>, ≥ 0); <c>null</c> draws a random one (MACS3: not reproducible).</summary>
        public int? Seed { get; init; }
    }

    /// <summary>The OpenBLAS <c>ddot</c> kernel whose summation order <see cref="PeakCallingOptions.ModelDotKernel"/> reproduces.</summary>
    public enum NumpyDotKernel
    {
        /// <summary>OpenBLAS SKYLAKEX / COOPERLAKE / SAPPHIRERAPIDS: 32 elements per step in four 8-lane accumulators folded to 4 lanes, then 16 per step in four 4-lane accumulators, FMA, scalar FMA tail.</summary>
        Avx512,

        /// <summary>OpenBLAS HASWELL / ZEN: 16 elements per step in four 4-lane FMA accumulators, scalar (non-fused) tail.</summary>
        Avx2,
    }

    /// <summary>A narrow peak (MACS3 narrowPeak record); scores are single precision as in MACS3.</summary>
    /// <param name="Chromosome">Sequence name.</param>
    /// <param name="Start">0-based start.</param>
    /// <param name="End">0-based exclusive end.</param>
    /// <param name="Summit">Absolute summit position.</param>
    /// <param name="Pileup">Treatment pileup at the summit.</param>
    /// <param name="FoldEnrichment">(pileup + 1) / (lambda + 1) at the summit.</param>
    /// <param name="PValueScore">−log10 Poisson p-value at the summit.</param>
    /// <param name="QValueScore">−log10 q-value at the summit.</param>
    public readonly record struct CalledPeak(
        string Chromosome, int Start, int End, int Summit, float Pileup, float FoldEnrichment, float PValueScore, float QValueScore)
    {
        /// <summary>The narrowPeak number (1-based over the whole result): the summits of one region (equal end) share it.</summary>
        public int PeakNumber { get; init; }

        /// <summary>Letters of a summit of a multi-summit region (<c>a</c>, <c>b</c>, …, <c>aa</c>); empty for a region with one summit.</summary>
        public string SubpeakLetters { get => field ?? ""; init; }

        /// <summary>The narrowPeak name suffix of MACS3: <c>"{PeakNumber}{SubpeakLetters}"</c>, e.g. <c>4a</c>.</summary>
        public string PeakId => PeakNumber.ToString(System.Globalization.CultureInfo.InvariantCulture) + SubpeakLetters;
    }

    /// <summary>A broad region (MACS3 broadPeak / gappedPeak record); scores are the length-weighted means over the region.</summary>
    /// <param name="Chromosome">Sequence name.</param>
    /// <param name="Start">0-based start (of the weak region).</param>
    /// <param name="End">0-based exclusive end.</param>
    /// <param name="Pileup">Mean treatment pileup.</param>
    /// <param name="FoldEnrichment">Mean (pileup + 1) / (lambda + 1).</param>
    /// <param name="PValueScore">Mean −log10 p-value.</param>
    /// <param name="QValueScore">Mean −log10 q-value (also the region score).</param>
    /// <param name="ThickStart">Start of the strong part (the first strong region, or <see cref="Start"/> when none or flush).</param>
    /// <param name="ThickEnd">End of the strong part.</param>
    /// <param name="BlockSizes">gappedPeak block sizes: the strong regions plus 1-bp blocks that anchor the weak region.</param>
    /// <param name="BlockStarts">gappedPeak block starts relative to <see cref="Start"/>.</param>
    public sealed record BroadPeak(
        string Chromosome, int Start, int End, float Pileup, float FoldEnrichment, float PValueScore, float QValueScore,
        int ThickStart, int ThickEnd, IReadOnlyList<int> BlockSizes, IReadOnlyList<int> BlockStarts)
    {
        /// <summary>The broadPeak number (1-based over the whole result).</summary>
        public int PeakNumber { get; init; }

        /// <summary>The narrowPeak/broadPeak score column for the q-value score: <c>int(10 × q-score)</c>.</summary>
        public int Score => (int)(10.0 * QValueScore);
    }

    /// <summary>One row of the cut-off analysis (<c>--cutoff-analysis</c>): peaks that a −log10 p cut-off would call.</summary>
    /// <param name="PValueScore">The −log10 p-value cut-off (0.3 … 9.9 in steps of 0.3).</param>
    /// <param name="QValueScore">The q-score of that p-score.</param>
    /// <param name="PeakCount">Number of regions (≥ minimum length, gaps ≤ the maximum gap) over all chromosomes.</param>
    /// <param name="TotalLength">Their total length in bp.</param>
    /// <param name="AverageLength">Mean region length.</param>
    public readonly record struct CutoffAnalysisRow(
        double PValueScore, float QValueScore, long PeakCount, long TotalLength, double AverageLength);

    /// <summary>
    /// One segment of the treatment / control-lambda track with its scores. With <see cref="PeakCallingOptions.Spmr"/> the treatment and lambda values are
    /// signal per million reads; the p-/q-scores are always those of the raw pileup.
    /// </summary>
    public readonly record struct PeakTrackSegment(
        string Chromosome, int Start, int End, float Treatment, float Lambda, float PValueScore, float QValueScore);

    /// <summary>Result of <see cref="CallPeaks"/>.</summary>
    /// <param name="Peaks">Peaks, ordered by chromosome (ordinal) and start.</param>
    /// <param name="FragmentSize">The fragment size d used (mean fragment length for paired-end input).</param>
    /// <param name="TagSize">Tag size.</param>
    /// <param name="TreatmentTotal">Treatment reads (fragments) after duplicate filtering.</param>
    /// <param name="ControlTotal">Control reads after duplicate filtering; 0 without control.</param>
    /// <param name="AlternativeFragmentSizes">Cross-correlation maxima of the model (empty without a model).</param>
    /// <param name="Track">The score track when <see cref="PeakCallingOptions.IncludeTrack"/> is set, else empty.</param>
    public sealed partial record PeakCallingResult(
        IReadOnlyList<CalledPeak> Peaks,
        double FragmentSize,
        int TagSize,
        long TreatmentTotal,
        long ControlTotal,
        IReadOnlyList<int> AlternativeFragmentSizes,
        IReadOnlyList<PeakTrackSegment> Track)
    {
        /// <summary>Broad regions of <see cref="PeakCallingOptions.Broad"/> mode (then <see cref="Peaks"/> is empty), ordered as MACS3 writes them.</summary>
        public IReadOnlyList<BroadPeak> BroadPeaks { get; init; } = Array.Empty<BroadPeak>();

        /// <summary>The cut-off analysis table when <see cref="PeakCallingOptions.CutoffAnalysis"/> is set; only cut-offs that call a region are listed.</summary>
        public IReadOnlyList<CutoffAnalysisRow> CutoffAnalysis { get; init; } = Array.Empty<CutoffAnalysisRow>();

        /// <summary>Treatment reads (fragments) that entered the scoring (after <see cref="PeakCallingOptions.DownSample"/>); equals <see cref="TreatmentTotal"/> otherwise.</summary>
        public long UsedTreatmentTotal { get; init; }

        /// <summary>Control reads (fragments) that entered the scoring.</summary>
        public long UsedControlTotal { get; init; }

        /// <summary>The options the peaks were called with (the files of <see cref="OutputFiles"/> depend on the cut-off type, the broad / summit mode and the library settings).</summary>
        public PeakCallingOptions Options { get; init; } = new();

        /// <summary>Whether a control library was given.</summary>
        public bool HasControl { get; init; }

        /// <summary>Treatment reads (fragments) before the duplicate filter (the <c># total tags in treatment</c> line of <c>_peaks.xls</c>).</summary>
        public long TreatmentTotalBeforeFiltering { get; init; }

        /// <summary>Control reads (fragments) before the duplicate filter.</summary>
        public long ControlTotalBeforeFiltering { get; init; }

        /// <summary>The maximum identical reads per position kept in the treatment (the <c>--keep-dup</c> value, or the binomial limit of <c>auto</c>); <c>null</c> for <c>--keep-dup all</c>.</summary>
        public long? MaxDuplicatesTreatment { get; init; }

        /// <summary>The maximum identical reads per position kept in the control; <c>null</c> for <c>--keep-dup all</c>.</summary>
        public long? MaxDuplicatesControl { get; init; }

        /// <summary>The paired-peak fragment-size model (the data of <c>_model.r</c>); <c>null</c> without a model (<c>--nomodel</c>, paired-end input, or <c>--fix-bimodal</c> after a failed model).</summary>
        public PeakModelProfile? Model { get; init; }
    }

    /// <summary>
    /// The paired-peak model of <c>macs3 callpeak</c> (<c>PeakModel</c>): the tag pile-up around the paired peak centres on each strand and the
    /// smoothed cross-correlation between them (the data <c>model2r_script</c> writes into <c>&lt;name&gt;_model.r</c>).
    /// </summary>
    /// <param name="PlusLine">Forward-strand tag counts around the paired-peak centres (<c>plus_line</c>, 2 × 2 × bandwidth + 11 positions).</param>
    /// <param name="MinusLine">Reverse-strand tag counts (<c>minus_line</c>).</param>
    /// <param name="Lags">The lags of the cross-correlation (<c>xcorr</c>: <c>numpy.linspace(-bw*2, bw*2, 4*bw)</c>-style grid of 2 × peak size points).</param>
    /// <param name="CrossCorrelation">The smoothed cross-correlation (<c>ycorr</c>), one value per lag.</param>
    /// <param name="AlternativeFragmentSizes">The lags of the local maxima above the minimum fragment size, ascending (<c>alternative_d</c>).</param>
    public sealed record PeakModelProfile(
        IReadOnlyList<int> PlusLine,
        IReadOnlyList<int> MinusLine,
        IReadOnlyList<double> Lags,
        IReadOnlyList<double> CrossCorrelation,
        IReadOnlyList<int> AlternativeFragmentSizes);

    // Per chromosome: single-end = sorted 5' ends per strand; paired-end = sorted fragments (Plus = starts, Minus = ends, paired by index).
    private sealed record TagSet(int[] Plus, int[] Minus);

    #endregion

    #region callpeak

    /// <summary>
    /// Calls narrow peaks from read intervals as <c>macs3 callpeak</c> does: duplicate filtering; the fragment size from the
    /// paired-peak model (or <c>--nomodel --extsize</c>, or the fragments themselves for paired-end input); treatment fragment pileup;
    /// local lambda = max(background, d, <c>slocal</c>, <c>llocal</c> windows of the control, or the <c>llocal</c> window of the
    /// treatment without a control), scaled between the two libraries; −log10 Poisson upper-tail p-values; genome-wide
    /// Benjamini–Hochberg q-values weighted by length; peaks where the score exceeds the cut-off (gaps ≤ tag size, length ≥ d),
    /// summit at the maximum pileup.
    /// </summary>
    /// <param name="treatment">Treatment reads, in file order (the tag size is read from the first 10).</param>
    /// <param name="control">Control reads, or <c>null</c>. With a control only chromosomes present in both are processed (MACS).</param>
    /// <param name="options">Options; <c>null</c> = MACS defaults.</param>
    /// <remarks>
    /// Matches <c>macs3 callpeak</c> 3.1.0 with BED / BEDPE input, including <c>--call-summits</c> (sub-peak summits by Savitzky–Golay
    /// smoothing), <c>--broad</c> (strong regions linked through weak ones), <c>--cutoff-analysis</c> and <c>--down-sample --seed</c>
    /// (<see cref="PeakCallingOptions"/>). Alignment text is parsed by the <c>Parse*</c> methods (BED, BEDPE, SAM, ELAND, ELANDMULTI, ELANDEXPORT, BOWTIE,
    /// <see cref="ParseSamFragments(IEnumerable{string})"/> = the BAMPE rule on SAM text). <c>--ratio</c> (<see cref="PeakCallingOptions.ScalingRatio"/>) and <c>--SPMR</c> (<see cref="PeakCallingOptions.Spmr"/>)
    /// are covered. Not covered: the FRAG format; binary BAM/BAMPE is parsed by the BAM reader of the IO library.
    /// </remarks>
    /// <exception cref="ArgumentNullException"><paramref name="treatment"/> is null.</exception>
    /// <exception cref="ArgumentException">No treatment or control reads, an invalid interval, or windows inconsistent with d.</exception>
    /// <exception cref="InvalidOperationException">The model needs at least 100 paired peaks and fewer were found.</exception>
    public static PeakCallingResult CallPeaks(
        IEnumerable<ReadInterval> treatment,
        IEnumerable<ReadInterval>? control = null,
        PeakCallingOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(treatment);
        options ??= new PeakCallingOptions();
        ValidatePeakOptions(options);

        var treatmentList = treatment.ToList();
        var treat = BuildTags(treatmentList, options.PairedEnd, nameof(treatment));
        var ctrl = control is null ? null : BuildTags(control.ToList(), options.PairedEnd, nameof(control));

        // Fragment size of the paired-end parser: float32 mean over all treatment fragments, before duplicate filtering.
        float meanFragment = options.PairedEnd
            ? (float)treatmentList.Sum(r => (long)r.End - r.Start) / treatmentList.Count
            : 0f;
        int tagSize = options.PairedEnd
            ? (int)meanFragment
            : options.TagSize ?? (int)(treatmentList.Take(10).Sum(r => (long)r.End - r.Start) / (double)Math.Min(10, treatmentList.Count));

        long treatTotalBefore = TagTotal(treat, options.PairedEnd);
        long controlTotalBefore = ctrl is null ? 0 : TagTotal(ctrl, options.PairedEnd);
        long? maxDuplicatesTreatment = FilterDuplicates(treat, options);
        long? maxDuplicatesControl = ctrl is null ? null : FilterDuplicates(ctrl, options);

        long treatTotal = TagTotal(treat, options.PairedEnd);
        long controlTotal = ctrl is null ? 0 : TagTotal(ctrl, options.PairedEnd);

        double d;
        IReadOnlyList<int> alternatives = Array.Empty<int>();
        PeakModelProfile? model = null;
        if (options.PairedEnd)
            d = meanFragment;
        else if (options.NoModel)
            d = options.ExtensionSize;
        else
            d = ModelFragmentSize(treat, treatTotal, tagSize, options, out alternatives, out model);

        // --down-sample: the larger library is sampled down after the model is built; MACS then scales to the treatment (tocontrol = False).
        bool sampled = options.DownSample && ctrl is not null;
        if (sampled)
            DownSampleLibraries(treat, ctrl!, treatTotal, controlTotal, options);
        long usedTreatTotal = TagTotal(treat, options.PairedEnd);
        long usedControlTotal = ctrl is null ? 0 : TagTotal(ctrl, options.PairedEnd);

        var (treatScale, lambdaBg, controlWindows) = LambdaWindows(treat, ctrl, usedTreatTotal, usedControlTotal, d, options, sampled);

        var chromosomes = treat.Keys
            .Where(c => ctrl is null || ctrl.ContainsKey(c))
            .OrderBy(c => c, StringComparer.Ordinal)
            .ToList();

        var tracks = new List<(string Chromosome, int[] Ends, float[] Treat, float[] Lambda)>(chromosomes.Count);
        foreach (var chromosome in chromosomes)
        {
            var t = treat[chromosome];
            var (treatPos, treatValue) = options.PairedEnd
                ? PileupSorted(t.Plus.Order().ToArray(), t.Minus.Order().ToArray(), treatScale, 0f)
                : TreatmentPileup(t, (int)d, options.Shift, treatScale);

            (List<int> Pos, List<float> Value)? lambda = null;
            foreach (var (width, scale) in controlWindows)
            {
                var window = WindowPileup((ctrl ?? treat)[chromosome], width, scale, lambdaBg, options.PairedEnd);
                lambda = lambda is { } previous ? MaxOfTracks(previous, window) : window;
            }
            var (lambdaPos, lambdaValue) = lambda ?? (new List<int> { treatPos[^1] }, new List<float> { lambdaBg });

            var paired = PairTracks(treatPos, treatValue, lambdaPos, lambdaValue);
            tracks.Add((chromosome, paired.Ends, paired.Treat, paired.Lambda));
        }

        // p-score of every segment; genome-wide length histogram of the p-scores for the q-values.
        var pCache = new Dictionary<(int Observed, float Lambda), float>();
        var pScores = new List<float[]>(tracks.Count);
        var lengths = new Dictionary<float, long>();
        foreach (var track in tracks)
        {
            var scores = new float[track.Ends.Length];
            int previous = 0;
            for (int i = 0; i < scores.Length; i++)
            {
                var key = ((int)track.Treat[i], track.Lambda[i]);
                if (!pCache.TryGetValue(key, out var p))
                {
                    p = (float)(-1.0 * StatisticsHelper.Log10PoissonUpperTailMacs3(key.Item1, key.Item2));
                    pCache[key] = p;
                }
                scores[i] = p;
                lengths.TryGetValue(p, out long length);
                lengths[p] = length + track.Ends[i] - previous;
                previous = track.Ends[i];
            }
            pScores.Add(scores);
        }
        // __pre_computes (--cutoff-analysis) enters its cut-offs into the length table (with length 0) before the q-values are ranked.
        if (options.CutoffAnalysis)
        {
            foreach (float cutoffScore in CutoffAnalysisScores)
                lengths.TryAdd(cutoffScore, 0);
        }
        var qTable = QScoreTableOf(lengths);

        bool useP = options.PValueCutoff is not null;
        float cutoff = (float)-(Math.Log(options.PValueCutoff ?? options.QValueCutoff) / Math.Log(10));
        int minLength = options.MinLength ?? (int)d;
        int maxGap = options.MaxGap is > 0 ? options.MaxGap.Value : tagSize;

        var segments = new List<PeakTrackSegment>();
        if (options.IncludeTrack)
        {
            // --SPMR: the depth (millions) of the library both tracks were scaled to; a float32 divisor as in MACS3 (treat_scaling_factor == 1 in float32).
            float depth = 1f;
            if (options.Spmr)
                depth = (float)((treatScale == 1f ? usedTreatTotal : usedControlTotal) / 1e6);
            for (int c = 0; c < tracks.Count; c++)
            {
                var (chromosome, ends, treatValues, lambdaValues) = tracks[c];
                for (int i = 0; i < ends.Length; i++)
                {
                    int segmentStart = i == 0 ? 0 : ends[i - 1];
                    float treatValue = options.Spmr ? treatValues[i] / depth : treatValues[i];
                    float lambdaValue = options.Spmr ? lambdaValues[i] / depth : lambdaValues[i];
                    segments.Add(new PeakTrackSegment(chromosome, segmentStart, ends[i], treatValue, lambdaValue, pScores[c][i], qTable[pScores[c][i]]));
                }
            }
        }

        IReadOnlyList<CutoffAnalysisRow> analysis = Array.Empty<CutoffAnalysisRow>();
        if (options.CutoffAnalysis)
            analysis = AnalyseCutoffs(tracks.Select(t => t.Ends).ToList(), pScores, qTable, options.Broad ? maxGap * 4 : maxGap, minLength);

        var peaks = new List<CalledPeak>();
        var broadPeaks = new List<BroadPeak>();
        if (options.Broad)
        {
            float weakCutoff = (float)-(Math.Log(options.BroadCutoff) / Math.Log(10));
            broadPeaks = CallBroadRegions(tracks, pScores, qTable, useP, cutoff, weakCutoff, minLength, maxGap, options.FoldEnrichmentCutoff);
        }
        else
        {
            for (int c = 0; c < tracks.Count; c++)
            {
                var (chromosome, ends, treatValues, lambdaValues) = tracks[c];
                var p = pScores[c];
                var above = new List<int>();
                for (int i = 0; i < ends.Length; i++)
                {
                    if ((useP ? p[i] : qTable[p[i]]) > cutoff)
                        above.Add(i);
                }

                int group = 0;
                for (int k = 1; k <= above.Count; k++)
                {
                    if (k < above.Count && ends[above[k] - 1] - ends[above[k - 1]] <= maxGap)
                        continue;

                    var content = new List<RegionSegment>(k - group);
                    for (int g = group; g < k; g++)
                    {
                        int ti = above[g];
                        content.Add(new RegionSegment(ti > 0 ? ends[ti - 1] : 0, ends[ti], treatValues[ti], lambdaValues[ti], ti));
                    }
                    CloseNarrowRegion(peaks, chromosome, content, p, qTable, minLength, options.CallSummits);
                    group = k;
                }
            }

            float feCutoff = (float)options.FoldEnrichmentCutoff;
            peaks = NumberNarrowPeaks(peaks.Where(x => x.FoldEnrichment >= feCutoff));
        }

        return new PeakCallingResult(peaks, d, tagSize, treatTotal, controlTotal, alternatives, segments)
        {
            BroadPeaks = broadPeaks,
            CutoffAnalysis = analysis,
            UsedTreatmentTotal = usedTreatTotal,
            UsedControlTotal = usedControlTotal,
            Options = options,
            HasControl = ctrl is not null,
            TreatmentTotalBeforeFiltering = treatTotalBefore,
            ControlTotalBeforeFiltering = controlTotalBefore,
            MaxDuplicatesTreatment = maxDuplicatesTreatment,
            MaxDuplicatesControl = maxDuplicatesControl,
            Model = model,
        };
    }

    private static void ValidatePeakOptions(PeakCallingOptions o)
    {
        if (!(o.EffectiveGenomeSize > 0 && double.IsFinite(o.EffectiveGenomeSize)))
            throw new ArgumentOutOfRangeException(nameof(o), "EffectiveGenomeSize must be positive and finite.");
        if (!(o.QValueCutoff > 0 && double.IsFinite(o.QValueCutoff)) || o.PValueCutoff is { } p && !(p > 0 && double.IsFinite(p)))
            throw new ArgumentOutOfRangeException(nameof(o), "The p/q-value cut-off must be positive and finite.");
        if (!double.IsFinite(o.FoldEnrichmentCutoff))
            throw new ArgumentOutOfRangeException(nameof(o), "FoldEnrichmentCutoff must be finite.");
        ArgumentOutOfRangeException.ThrowIfLessThan(o.ExtensionSize, 1);
        ArgumentOutOfRangeException.ThrowIfNegative(o.SmallLocal);
        ArgumentOutOfRangeException.ThrowIfNegative(o.LargeLocal);
        ArgumentOutOfRangeException.ThrowIfLessThan(o.BandWidth, 6);
        ArgumentOutOfRangeException.ThrowIfNegative(o.MinModelFragmentSize);
        ArgumentOutOfRangeException.ThrowIfNegative(o.ModelFoldLower);
        ArgumentOutOfRangeException.ThrowIfLessThan(o.ModelFoldUpper, o.ModelFoldLower);
        if (o.KeepDuplicates is < 1 || o.TagSize is < 1 || o.MinLength is < 0 || o.MaxGap is < 0)
            throw new ArgumentOutOfRangeException(nameof(o), "KeepDuplicates and TagSize must be >= 1; MinLength and MaxGap >= 0.");
        if (o.PairedEnd && o.Shift != 0)
            throw new ArgumentException("A shift cannot be applied to paired-end fragments.", nameof(o));
        if (o.Broad && o.CallSummits)
            throw new ArgumentException("Broad cannot be combined with CallSummits (macs3: --broad can't be combined with --call-summits).", nameof(o));
        if (!(o.BroadCutoff > 0 && double.IsFinite(o.BroadCutoff)))
            throw new ArgumentOutOfRangeException(nameof(o), "BroadCutoff must be positive and finite.");
        if (o.Seed is < 0)
            throw new ArgumentOutOfRangeException(nameof(o), "Seed must be >= 0 (or null).");
        if (o.ScalingRatio is { } ratio && !(ratio > 0 && double.IsFinite(ratio)))
            throw new ArgumentOutOfRangeException(nameof(o), "ScalingRatio must be a positive finite number (or null).");
    }

    private static Dictionary<string, TagSet> BuildTags(List<ReadInterval> reads, bool pairedEnd, string parameterName, bool validate = true)
    {
        if (reads.Count == 0)
            throw new ArgumentException("No reads.", parameterName);

        var lists = new Dictionary<string, (List<(int Start, int End)> Pairs, List<int> Plus, List<int> Minus)>(StringComparer.Ordinal);
        foreach (var r in reads)
        {
            if (validate && (string.IsNullOrEmpty(r.Chromosome) || r.Start < 0 || r.End <= r.Start))
                throw new ArgumentException($"Invalid interval {r.Chromosome}:{r.Start}-{r.End}.", parameterName);
            if (!lists.TryGetValue(r.Chromosome, out var l))
                lists[r.Chromosome] = l = (new(), new(), new());
            if (pairedEnd)
                l.Pairs.Add((r.Start, r.End));
            else if (r.ReverseStrand)
                l.Minus.Add(r.End);
            else
                l.Plus.Add(r.Start);
        }

        return lists.ToDictionary(
            kv => kv.Key,
            kv =>
            {
                if (pairedEnd)
                {
                    var sorted = kv.Value.Pairs.Order().ToList();
                    return new TagSet(sorted.Select(p => p.Start).ToArray(), sorted.Select(p => p.End).ToArray());
                }
                return new TagSet(kv.Value.Plus.Order().ToArray(), kv.Value.Minus.Order().ToArray());
            },
            StringComparer.Ordinal);
    }

    private static long TagTotal(Dictionary<string, TagSet> tags, bool pairedEnd) =>
        tags.Values.Sum(t => (long)t.Plus.Length + (pairedEnd ? 0 : t.Minus.Length));

    // Returns the maximum identical tags per position that was applied (null: --keep-dup all).
    private static long? FilterDuplicates(Dictionary<string, TagSet> tags, PeakCallingOptions options)
    {
        long maximum;
        if (options.AutoKeepDuplicates)
            maximum = MaxDuplicateTags(options.EffectiveGenomeSize, TagTotal(tags, options.PairedEnd));
        else if (options.KeepDuplicates is { } keep)
            maximum = keep;
        else
            return null;

        LimitDuplicates(tags, options.PairedEnd, maximum);
        return maximum;
    }

    // FWTrack.filter_dup / PETrackI.filter_dup: at most `maximum` tags (fragments) per strand and 5' position (per left/right pair).
    private static void LimitDuplicates(Dictionary<string, TagSet> tags, bool pairedEnd, long maximum)
    {
        foreach (var chromosome in tags.Keys.ToList())
        {
            var t = tags[chromosome];
            if (pairedEnd)
            {
                var kept = KeepRuns(t.Plus.Zip(t.Minus).ToArray(), maximum, firstOfEveryRun: true);
                tags[chromosome] = new TagSet(kept.Select(p => p.First).ToArray(), kept.Select(p => p.Second).ToArray());
            }
            else
            {
                tags[chromosome] = new TagSet(KeepRuns(t.Plus, maximum, false), KeepRuns(t.Minus, maximum, false));
            }
        }
    }

    // At most `maximum` copies of every run of equal (sorted) values. Fragments (PETrackI.filter_dup / filter_dup_lr) always keep the first of every run;
    // single-end tags (FWTrack.filter_dup_i4) keep only the first element of the array unconditionally, so with maximum 0 one tag survives per strand array
    // (the two differ only for `filterdup --keep-dup 0`).
    private static T[] KeepRuns<T>(T[] sorted, long maximum, bool firstOfEveryRun)
    {
        var kept = new List<T>(sorted.Length);
        long run = 0;
        for (int i = 0; i < sorted.Length; i++)
        {
            run = i > 0 && EqualityComparer<T>.Default.Equals(sorted[i], sorted[i - 1]) ? run + 1 : 1;
            if (i == 0 || (firstOfEveryRun && run == 1) || run <= maximum)
                kept.Add(sorted[i]);
        }
        return kept.ToArray();
    }

    // cal_max_dup_tags: the smallest x with P(X <= x) > 1 - p (p = 1e-5 in callpeak, --pvalue in filterdup), X ~ Binomial(n, 1 / genome size).
    private static long MaxDuplicateTags(double genomeSize, long tags, double pValue = 1e-5)
    {
        long x = 0;
        while (x < tags && StatisticsHelper.BinomialUpperTail(x + 1, tags, 1.0 / genomeSize) >= pValue)
            x++;
        return x;
    }

    private static (float TreatScale, float LambdaBackground, List<(double Width, float Scale)> Windows) LambdaWindows(
        Dictionary<string, TagSet> treat,
        Dictionary<string, TagSet>? ctrl,
        long treatTotal,
        long controlTotal,
        double d,
        PeakCallingOptions o,
        bool scaleToTreatment)
    {
        var windows = new List<(double, float)>();
        double fragmentLength = o.PairedEnd ? treat.Values.Sum(t => t.Plus.Zip(t.Minus).Sum(p => (long)p.Second - p.First)) : 0;

        if (ctrl is null)
        {
            double background = o.PairedEnd ? fragmentLength / o.EffectiveGenomeSize : d * treatTotal / o.EffectiveGenomeSize;
            if (!o.NoLambda)
            {
                if (o.LargeLocal == 0)
                    throw new ArgumentException("Without a control the local lambda needs LargeLocal > 0 (or NoLambda).", nameof(o));
                double scale = o.PairedEnd ? fragmentLength / ((double)o.LargeLocal * treatTotal * 2) : d / o.LargeLocal;
                windows.Add((o.LargeLocal, (float)scale));
            }
            return (1f, (float)background, windows);
        }

        // Paired-end: both ends of a control fragment are counted, and MACS compares lengths with the float32 mean fragment length.
        long controlReads = o.PairedEnd ? controlTotal * 2 : controlTotal;
        double treatSum = o.PairedEnd ? fragmentLength : treatTotal * d;
        // MACS keeps the control sum in an integer (`control_sum: cython.long`): the paired-end product is truncated.
        double controlSum = o.PairedEnd ? Math.Floor(controlReads * (double)(float)(fragmentLength / treatTotal)) : controlTotal * d;
        // --ratio replaces the library-size ratio (PeakDetect: `if self.opt.ratio != 1.0: self.ratio_treat2control = self.opt.ratio`).
        double ratio = o.ScalingRatio is { } custom && custom != 1.0 ? custom : treatSum / controlSum;
        bool toControl = !scaleToTreatment && (o.ScaleToLarge ? treatTotal <= controlReads : treatTotal > controlReads);

        float lambdaBg = (float)((toControl ? controlSum : treatSum) / o.EffectiveGenomeSize);
        float treatScale = toControl ? (float)(1 / ratio) : 1f;

        if (o.SmallLocal != 0 && d > o.SmallLocal)
            throw new ArgumentException($"SmallLocal ({o.SmallLocal}) cannot be smaller than d ({d}).", nameof(o));
        if (o.LargeLocal != 0 && (d > o.LargeLocal || o.SmallLocal > o.LargeLocal))
            throw new ArgumentException($"LargeLocal ({o.LargeLocal}) cannot be smaller than d or SmallLocal.", nameof(o));
        if (o.NoLambda)
            return (treatScale, lambdaBg, windows);

        double factor = toControl ? 1.0 : ratio;
        windows.Add((d, (float)factor));
        if (o.SmallLocal != 0)
            windows.Add((o.SmallLocal, (float)(d / o.SmallLocal * factor)));
        if (o.LargeLocal != 0 && o.LargeLocal > o.SmallLocal)
            windows.Add((o.LargeLocal, (float)(d / o.LargeLocal * factor)));
        return (treatScale, lambdaBg, windows);
    }

    private static int ClipCoordinate(long position) => (int)Math.Clamp(position, 0L, int.MaxValue);

    // Single-end treatment: every 5' end is shifted and extended toward 3' to d bp.
    private static (List<int> Pos, List<float> Value) TreatmentPileup(TagSet t, int d, int shift, float scale)
    {
        var starts = new int[t.Plus.Length + t.Minus.Length];
        var ends = new int[starts.Length];
        int i = 0;
        foreach (int p in t.Plus)
        {
            starts[i] = ClipCoordinate((long)p + shift);
            ends[i++] = ClipCoordinate((long)p + shift + d);
        }
        foreach (int p in t.Minus)
        {
            starts[i] = ClipCoordinate((long)p - shift - d);
            ends[i++] = ClipCoordinate((long)p - shift);
        }
        Array.Sort(starts);
        Array.Sort(ends);
        return PileupSorted(starts, ends, scale, 0f);
    }

    // Control (or background) window: reads centred in a window of the given width; paired-end uses both fragment ends.
    private static (List<int> Pos, List<float> Value) WindowPileup(TagSet t, double width, float scale, float baseline, bool pairedEnd)
    {
        long w = (long)width;
        long left = w / 2;
        long right = pairedEnd ? left : w - left;
        var starts = new int[t.Plus.Length + t.Minus.Length];
        var ends = new int[starts.Length];
        int i = 0;
        foreach (int p in t.Plus)
        {
            starts[i] = ClipCoordinate(p - left);
            ends[i++] = ClipCoordinate(p + right);
        }
        foreach (int p in t.Minus)
        {
            starts[i] = ClipCoordinate(p - (pairedEnd ? left : right));
            ends[i++] = ClipCoordinate(p + (pairedEnd ? right : left));
        }
        Array.Sort(starts);
        Array.Sort(ends);
        return PileupSorted(starts, ends, scale, baseline);
    }

    // PileupV2 _pileup_sorted_unit_as_list: (end of segment, value) from sorted starts and ends.
    private static (List<int> Pos, List<float> Value) PileupSorted(int[] starts, int[] ends, float scale, float baseline)
    {
        var pos = new List<int>(starts.Length + ends.Length + 1);
        var value = new List<float>(starts.Length + ends.Length + 1);
        int pileup = 0, previous = Math.Min(starts[0], ends[0]), s = 0, e = 0;
        if (previous != 0)
        {
            pos.Add(previous);
            value.Add(Math.Max(0f, baseline));
        }

        void Emit(int p)
        {
            if (p == previous)
                return;
            pos.Add(p);
            value.Add(Math.Max(pileup * scale, baseline));
            previous = p;
        }

        while (s < starts.Length && e < ends.Length)
        {
            if (starts[s] < ends[e])
            {
                Emit(starts[s++]);
                pileup++;
            }
            else if (starts[s] > ends[e])
            {
                Emit(ends[e++]);
                pileup--;
            }
            else
            {
                s++;
                e++;
            }
        }
        while (e < ends.Length)
        {
            Emit(ends[e++]);
            pileup--;
        }
        return (pos, value);
    }

    private static (List<int> Pos, List<float> Value) MaxOfTracks((List<int> Pos, List<float> Value) a, (List<int> Pos, List<float> Value) b)
    {
        var (ends, first, second) = PairTracks(a.Pos, a.Value, b.Pos, b.Value);
        var value = new List<float>(ends.Length);
        for (int i = 0; i < ends.Length; i++)
            value.Add(Math.Max(first[i], second[i]));
        return (ends.ToList(), value);
    }

    // Union of the breakpoints of two tracks, up to the end of the shorter one (MACS __chrom_pair_treat_ctrl / over_two_pv_array).
    private static (int[] Ends, float[] Treat, float[] Lambda) PairTracks(List<int> aPos, List<float> aValue, List<int> bPos, List<float> bValue)
    {
        var ends = new List<int>(aPos.Count + bPos.Count);
        var first = new List<float>(aPos.Count + bPos.Count);
        var second = new List<float>(aPos.Count + bPos.Count);
        int i = 0, j = 0;
        while (i < aPos.Count && j < bPos.Count)
        {
            int p = Math.Min(aPos[i], bPos[j]);
            ends.Add(p);
            first.Add(aValue[i]);
            second.Add(bValue[j]);
            if (aPos[i] == p)
                i++;
            if (bPos[j] == p)
                j++;
        }
        return (ends.ToArray(), first.ToArray(), second.ToArray());
    }

    // __cal_pvalue_qvalue_table: q = p + log10(rank) - log10(N) over the length-weighted p-scores, monotone, floored at 0; float32.
    // singlePrecisionRank: ScoreTrackII.make_pq_table (bdgcmp) holds the rank in a float32, CallerFromAlignments in a long.
    private static Dictionary<float, float> QScoreTableOf(Dictionary<float, long> lengths, bool singlePrecisionRank = false)
    {
        var table = new Dictionary<float, float>(lengths.Count);
        var scores = lengths.Keys.OrderByDescending(p => p).ToArray();
        long total = lengths.Values.Sum();
        float f = (float)-Math.Log10(total);
        float previous = 2147483647f;
        long rank = 1;
        float rankSingle = 1f;
        int i = 0;
        for (; i < scores.Length - 1; i++)
        {
            float v = scores[i];
            float q = (float)(v + (Math.Log10(singlePrecisionRank ? rankSingle : rank) + f));
            if (q > previous)
                q = previous;
            if (q <= 0)
                break;
            table[v] = q;
            previous = q;
            rank += lengths[v];
            rankSingle += (float)lengths[v];
        }
        // MACS sets the remaining scores — always including the lowest — to 0.
        for (; i < scores.Length; i++)
            table[scores[i]] = 0f;
        return table;
    }

    #endregion

    #region Fragment-size model (PeakModel)

    // PeakModel.build: pair plus/minus strand enriched regions, pile the tags of both strands around the pair centres and take
    // the cross-correlation maximum.
    private static double ModelFragmentSize(
        Dictionary<string, TagSet> treat, long total, int tagSize, PeakCallingOptions o, out IReadOnlyList<int> alternatives, out PeakModelProfile? model)
    {
        model = null;
        int peakSize = 2 * o.BandWidth;
        float minTags = (float)Math.Round((double)total * o.ModelFoldLower * peakSize / o.EffectiveGenomeSize / 2, MidpointRounding.ToEven);
        float maxTags = (float)Math.Round((double)total * o.ModelFoldUpper * peakSize / o.EffectiveGenomeSize / 2, MidpointRounding.ToEven);
        const int Expansion = 10;
        int window = 1 + 2 * peakSize + Expansion;

        var plusDelta = new int[window];
        var minusDelta = new int[window];
        long pairs = 0;
        foreach (var chromosome in treat.Keys.Order(StringComparer.Ordinal))
        {
            var t = treat[chromosome];
            var plus = ModelPeaks(t.Plus, peakSize / 2, minTags, maxTags);
            var minus = ModelPeaks(t.Minus, peakSize / 2, minTags, maxTags);
            if (plus.Count == 0 || minus.Count == 0)
                continue;
            var centres = PairCentres(plus, minus, peakSize);
            pairs += centres.Count;
            AddTagsAroundCentres(centres, t.Plus, plusDelta, peakSize + Expansion / 2, Expansion / 2);
            AddTagsAroundCentres(centres, t.Minus, minusDelta, peakSize + Expansion / 2, Expansion / 2);
        }

        if (pairs < 100)
        {
            alternatives = Array.Empty<int>();
            return o.FixBimodal
                ? o.ExtensionSize
                : throw new InvalidOperationException(
                    $"The fragment-size model needs at least 100 paired peaks, found {pairs}; widen the fold range or use NoModel with ExtensionSize.");
        }

        var plusCounts = Cumulative(plusDelta);
        var minusCounts = Cumulative(minusDelta);
        var plusLine = Normalise(plusCounts);
        var minusLine = Normalise(minusCounts);

        // numpy.correlate(minus, plus, "full")[window - peakSize : window + peakSize]: lags 1 - peakSize … peakSize.
        var correlation = new double[2 * peakSize];
        for (int index = 0; index < correlation.Length; index++)
        {
            int lag = index + 1 - peakSize;
            int first = Math.Max(0, -lag);
            int count = Math.Min(window, window - lag) - first;
            correlation[index] = BlasDot(minusLine, first + lag, plusLine, first, count, o.ModelDotKernel);
        }

        var smooth = MovingAverage(correlation, 11);
        double step = 2.0 * peakSize / (correlation.Length - 1);
        var maxima = new List<(double Lag, double Height)>();
        for (int i = 1; i < smooth.Length - 1; i++)
        {
            double lag = -peakSize + i * step;
            if (smooth[i] > smooth[i - 1] && smooth[i] > smooth[i + 1] && lag > o.MinModelFragmentSize)
                maxima.Add((lag, smooth[i]));
        }
        if (maxima.Count == 0)
        {
            alternatives = Array.Empty<int>();
            return o.FixBimodal
                ? o.ExtensionSize
                : throw new InvalidOperationException("The fragment-size model has no cross-correlation maximum above MinModelFragmentSize.");
        }

        alternatives = maxima.Select(x => (int)x.Lag).Order().ToList();
        var lags = new double[smooth.Length];
        for (int i = 0; i < lags.Length; i++)
            lags[i] = -peakSize + i * step;
        lags[^1] = peakSize;
        model = new PeakModelProfile(plusCounts, minusCounts, lags, smooth, alternatives);
        int d = (int)maxima.MaxBy(x => x.Height).Lag;
        return o.FixBimodal && d <= 2 * tagSize ? o.ExtensionSize : d;
    }

    // naive_call_peaks on the tags extended by ±half: regions above minTags (gap ≤ 50, length ≥ 200) whose summit is below maxTags.
    private static List<(int Summit, float Height)> ModelPeaks(int[] tags, int half, float minTags, float maxTags)
    {
        var result = new List<(int, float)>();
        if (tags.Length < 2)
            return result;

        var starts = tags.Select(p => ClipCoordinate((long)p - half)).ToArray();
        var ends = tags.Select(p => ClipCoordinate((long)p + half)).ToArray();
        var (pos, value) = PileupSorted(starts, ends, 1f, 0f);

        var mids = new List<int>();
        int firstStart = 0, lastEnd = 0, previous = 0;
        float maximum = 0;
        bool open = false;

        void Add(int start, int end, float v)
        {
            int mid = (int)((start + (double)end) / 2.0);
            if (maximum == 0 || maximum < v)
            {
                mids.Clear();
                mids.Add(mid);
                maximum = v;
            }
            else if (maximum == v)
            {
                mids.Add(mid);
            }
            lastEnd = end;
        }

        void Close()
        {
            if ((long)lastEnd - firstStart >= 200 && maximum < maxTags)
                result.Add((mids[(mids.Count + 1) / 2 - 1], maximum));
        }

        for (int i = 0; i < pos.Count; i++)
        {
            int p = pos[i];
            if (value[i] > minTags)
            {
                if (open && (long)previous - lastEnd <= 50)
                {
                    Add(previous, p, value[i]);
                }
                else
                {
                    if (open)
                        Close();
                    open = true;
                    firstStart = previous;
                    maximum = 0;
                    mids.Clear();
                    Add(previous, p, value[i]);
                }
            }
            previous = p;
        }
        if (open)
            Close();
        return result;
    }

    // __find_pair_center: plus peaks paired with overlapping minus peaks of comparable height (ratio in (0.5, 2)) downstream.
    private static List<int> PairCentres(List<(int Summit, float Height)> plus, List<(int Summit, float Height)> minus, int peakSize)
    {
        var centres = new List<int>();
        int ip = 0, im = 0, previousMinus = 0;
        bool overlapping = false;
        while (ip < plus.Count && im < minus.Count)
        {
            var (pp, pn) = plus[ip];
            var (mp, mn) = minus[im];
            if ((long)pp - peakSize > mp)
            {
                im++;
            }
            else if ((long)pp + peakSize < mp)
            {
                ip++;
                im = previousMinus;
                overlapping = false;
            }
            else
            {
                if (!overlapping)
                {
                    overlapping = true;
                    previousMinus = im;
                }
                double ratio = (double)pn / mn;
                if (ratio < 2 && ratio > 0.5 && pp < mp)
                    centres.Add((int)(((long)pp + mp) / 2));
                im++;
            }
        }
        return centres;
    }

    // model_add_line: difference array of the tags (± half expansion) relative to each centre.
    private static void AddTagsAroundCentres(List<int> centres, int[] tags, int[] delta, int halfWindow, int halfExpansion)
    {
        int i1 = 0, i2 = 0, previous = 0;
        bool overlapping = false;
        while (i1 < centres.Count && i2 < tags.Length)
        {
            long p1 = centres[i1];
            long p2 = tags[i2];
            if (p1 - halfWindow > p2)
            {
                i2++;
            }
            else if (p1 + halfWindow < p2)
            {
                i1++;
                i2 = previous;
                overlapping = false;
            }
            else
            {
                if (!overlapping)
                {
                    overlapping = true;
                    previous = i2;
                }
                delta[(int)Math.Max(p2 - halfExpansion - p1 + halfWindow, 0)]++;
                delta[(int)Math.Min(p2 + halfExpansion - p1 + halfWindow, delta.Length - 1)]--;
                i2++;
            }
        }
    }

    // PeakModel.__count: the running sum of the start / end difference array = the tag counts per position (int32 in MACS3).
    private static int[] Cumulative(int[] delta)
    {
        var line = new int[delta.Length];
        int running = 0;
        for (int i = 0; i < delta.Length; i++)
            line[i] = running += delta[i];
        return line;
    }

    // Counts centred and divided by (population standard deviation × length).
    private static double[] Normalise(int[] counts)
    {
        var line = new double[counts.Length];
        for (int i = 0; i < counts.Length; i++)
            line[i] = counts[i];
        // numpy: mean = sum / n (exact for integer counts); std = sqrt(pairwise sum of (x - mean)^2 / n)
        double mean = NumpyPairwiseSum(line, 0, line.Length) / line.Length;
        var squares = new double[line.Length];
        for (int i = 0; i < squares.Length; i++)
            squares[i] = (line[i] - mean) * (line[i] - mean);
        double sd = Math.Sqrt(NumpyPairwiseSum(squares, 0, squares.Length) / squares.Length);
        for (int i = 0; i < line.Length; i++)
            line[i] = (line[i] - mean) / (sd * line.Length);
        return line;
    }

    // numpy's pairwise summation of a contiguous float64 array (DOUBLE_pairwise_sum): blocks of 8 accumulators up to 128 elements, halves above.
    private static double NumpyPairwiseSum(double[] a, int offset, int n)
    {
        if (n < 8)
        {
            double sum = 0;
            for (int i = 0; i < n; i++)
                sum += a[offset + i];
            return sum;
        }
        if (n <= 128)
        {
            double r0 = a[offset], r1 = a[offset + 1], r2 = a[offset + 2], r3 = a[offset + 3];
            double r4 = a[offset + 4], r5 = a[offset + 5], r6 = a[offset + 6], r7 = a[offset + 7];
            int i = 8;
            for (; i < n - (n % 8); i += 8)
            {
                r0 += a[offset + i];
                r1 += a[offset + i + 1];
                r2 += a[offset + i + 2];
                r3 += a[offset + i + 3];
                r4 += a[offset + i + 4];
                r5 += a[offset + i + 5];
                r6 += a[offset + i + 6];
                r7 += a[offset + i + 7];
            }
            double res = ((r0 + r1) + (r2 + r3)) + ((r4 + r5) + (r6 + r7));
            for (; i < n; i++)
                res += a[offset + i];
            return res;
        }
        int half = n / 2;
        half -= half % 8;
        return NumpyPairwiseSum(a, offset, half) + NumpyPairwiseSum(a, offset + half, n - half);
    }

    // cblas_ddot of OpenBLAS 0.3.x (kernel/x86_64/ddot.c): the first n & -16 elements through the architecture kernel, the rest sequentially.
    private static double BlasDot(double[] x, int xo, double[] y, int yo, int n, NumpyDotKernel kernel)
    {
        int n1 = n & -16;
        bool avx512 = kernel == NumpyDotKernel.Avx512;
        double dot = 0.0;
        if (n1 > 0)
            dot = avx512 ? DotKernelAvx512(x, xo, y, yo, n1) : DotKernelAvx2(x, xo, y, yo, n1);
        for (int i = n1; i < n; i++)
            dot = avx512 ? Math.FusedMultiplyAdd(y[yo + i], x[xo + i], dot) : dot + y[yo + i] * x[xo + i];
        return dot;
    }

    // ddot_microk_skylakex-2.c with AVX512CD: n32 = n & ~31 elements in four zmm accumulators (8 lanes, FMA), folded to ymm (low + high), then 16 per step in four ymm.
    private static double DotKernelAvx512(double[] x, int xo, double[] y, int yo, int n)
    {
        var acc = new double[4, 4];
        int i = 0;
        int n32 = n & ~31;
        if (n32 > 0)
        {
            var z = new double[4, 8];
            for (; i < n32; i += 32)
            {
                for (int t = 0; t < 4; t++)
                    for (int l = 0; l < 8; l++)
                        z[t, l] = Math.FusedMultiplyAdd(x[xo + i + 8 * t + l], y[yo + i + 8 * t + l], z[t, l]);
            }
            for (int t = 0; t < 4; t++)
                for (int l = 0; l < 4; l++)
                    acc[t, l] = z[t, l] + z[t, l + 4];
        }
        for (; i < n; i += 16)
        {
            for (int t = 0; t < 4; t++)
                for (int l = 0; l < 4; l++)
                    acc[t, l] = Math.FusedMultiplyAdd(x[xo + i + 4 * t + l], y[yo + i + 4 * t + l], acc[t, l]);
        }
        var lane = new double[4];
        for (int l = 0; l < 4; l++)
            lane[l] = ((acc[0, l] + acc[1, l]) + acc[2, l]) + acc[3, l];
        return (lane[0] + lane[2]) + (lane[1] + lane[3]);
    }

    // ddot_microk_haswell-2.c: 16 elements per step in four ymm FMA accumulators; high 128 bits added to the low ones, accumulators added 0+1, 2+3, then together; horizontal add.
    private static double DotKernelAvx2(double[] x, int xo, double[] y, int yo, int n)
    {
        var acc = new double[4, 4];
        for (int i = 0; i < n; i += 16)
        {
            for (int t = 0; t < 4; t++)
                for (int l = 0; l < 4; l++)
                    acc[t, l] = Math.FusedMultiplyAdd(x[xo + i + 4 * t + l], y[yo + i + 4 * t + l], acc[t, l]);
        }
        var half = new double[4, 2];
        for (int t = 0; t < 4; t++)
        {
            half[t, 0] = acc[t, 0] + acc[t, 2];
            half[t, 1] = acc[t, 1] + acc[t, 3];
        }
        double s0 = (half[0, 0] + half[1, 0]) + (half[2, 0] + half[3, 0]);
        double s1 = (half[0, 1] + half[1, 1]) + (half[2, 1] + half[3, 1]);
        return s0 + s1;
    }

    // PeakModel.smooth(window="flat"): moving average over the signal mirrored at both ends (fixed divisor `width`). Distinct from
    // DisorderPredictor.SmoothIupred (edge-truncated centred mean, divisor = residues inside): different edge rules, and neither
    // exists in StatisticsHelper / SequenceStatistics (R5-A9.3).
    private static double[] MovingAverage(double[] x, int width)
    {
        var padded = new List<double>(x.Length + 2 * width);
        for (int i = width - 1; i > 0; i--)
            padded.Add(x[i]);
        padded.AddRange(x);
        for (int i = x.Length - 1; i > x.Length - width; i--)
            padded.Add(x[i]);

        var result = new double[x.Length];
        for (int i = 0; i < result.Length; i++)
        {
            double sum = 0;
            for (int k = 0; k < width; k++)
                sum += padded[i + width / 2 + k] * (1.0 / width);
            result[i] = sum;
        }
        return result;
    }

    #endregion
}
