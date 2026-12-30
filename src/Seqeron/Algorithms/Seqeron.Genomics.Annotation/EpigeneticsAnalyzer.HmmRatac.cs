using System.Globalization;
using System.Text;
using System.Text.Json;

namespace Seqeron.Genomics.Annotation;

// EPIGEN-CHROM-001 (audit R2-A3.6) — `macs3 hmmratac` (HMMRATAC, Tarbell & Liu 2019, Nucleic Acids Res 47:e91) as MACS3 3.1.0 runs it:
//   Commands/hmmratac_cmd.py (the pipeline), Signal/HMMR_EM.py (fragment-length EM), Signal/HMMR_Signal_Processing.py (weights, the four
//   digested signals, bins), Signal/HMMR_HMM.py (hmmlearn GaussianHMM / PoissonHMM, model JSON), Signal/BedGraph.py, Signal/Region.py.
// The HMM itself is hmmlearn (Infrastructure: GaussianHmm / PoissonHmm / KMeansClustering) driven by the same RandomState stream.
public static partial class EpigeneticsAnalyzer
{
    /// <summary>The emission model of the HMMRATAC hidden Markov model (<c>--hmm-type</c>).</summary>
    public enum HmmRatacEmission
    {
        /// <summary>Multivariate Gaussian emissions with full covariance (hmmlearn <c>GaussianHMM</c>); the default.</summary>
        Gaussian,

        /// <summary>Independent Poisson emissions (hmmlearn <c>PoissonHMM</c>) on the integer part of the signals.</summary>
        Poisson,
    }

    /// <summary>A genomic interval (0-based, half-open) of a BED-like file.</summary>
    public readonly record struct GenomicInterval(string Chromosome, int Start, int End);

    /// <summary>Options of <see cref="CallHmmRatac"/>, named as the <c>macs3 hmmratac</c> options with their defaults.</summary>
    public sealed record HmmRatacOptions
    {
        /// <summary><c>--means</c>: initial fragment-length means of short, mono-, di- and tri-nucleosomal fragments.</summary>
        public IReadOnlyList<double> FragmentMeans { get; init; } = [50, 200, 400, 600];

        /// <summary><c>--stddevs</c>: initial standard deviations of the four fragment-length distributions.</summary>
        public IReadOnlyList<double> FragmentStandardDeviations { get; init; } = [20, 20, 20, 20];

        /// <summary><c>--no-fragem</c>: use <see cref="FragmentMeans"/> and <see cref="FragmentStandardDeviations"/> as given instead of EM estimates.</summary>
        public bool SkipFragmentEm { get; init; }

        /// <summary><c>--min-frag-p</c>: fragments whose length is less likely than this under all four distributions are dropped from the signals.</summary>
        public double MinFragmentProbability { get; init; } = 0.001;

        /// <summary><c>--jump</c>: factor amplifying the EM update of the mean and variance.</summary>
        public double EmJump { get; init; } = 0.5;

        /// <summary><c>--binsize</c>: bin width of the HMM observations (taken from <see cref="Model"/> when one is given).</summary>
        public int BinSize { get; init; } = 10;

        /// <summary><c>-l</c>: lower fold-change cut-off of the training regions.</summary>
        public double LowerCutoff { get; init; } = 10;

        /// <summary><c>-u</c>: upper fold-change cut-off of the training regions.</summary>
        public double UpperCutoff { get; init; } = 20;

        /// <summary><c>--maxTrain</c>: at most this many training regions (a seeded random pick).</summary>
        public int MaxTrainingRegions { get; init; } = 1000;

        /// <summary><c>--training-flanking</c>: training and candidate regions are widened by this much and merged; it is also the gap that joins peaks.</summary>
        public int TrainingFlanking { get; init; } = 1000;

        /// <summary><c>-t</c>: training regions to use as they are (no flanking, no random pick) instead of the fold-change selection.</summary>
        public IReadOnlyList<GenomicInterval>? TrainingRegions { get; init; }

        /// <summary><c>--model</c>: a trained model (JSON of a previous run); training is skipped.</summary>
        public HmmRatacModel? Model { get; init; }

        /// <summary><c>--hmm-type</c>.</summary>
        public HmmRatacEmission Emission { get; init; } = HmmRatacEmission.Gaussian;

        /// <summary><c>-c</c>: fold-change cut-off for pre-scanning candidate regions (must exceed 1).</summary>
        public double PrescanCutoff { get; init; } = 1.2;

        /// <summary><c>--minlen</c>: minimum span of a nucleosome-open-nucleosome pattern to report an accessible region.</summary>
        public int OpenRegionMinLength { get; init; } = 100;

        /// <summary><c>--pileup-short</c>: find training and candidate regions on the short-fragment signal only.</summary>
        public bool PileupShort { get; init; }

        /// <summary><c>--randomSeed</c>: seed of the fragment sampling of the EM and of the random pick of the training regions.</summary>
        public int RandomSeed { get; init; } = 10151;

        /// <summary><c>--decoding-steps</c>: candidate regions decoded together (affects only the order of the output).</summary>
        public int DecodingSteps { get; init; } = 5000;

        /// <summary><c>-e</c>: blacklisted regions; fragments overlapping them are removed.</summary>
        public IReadOnlyList<GenomicInterval>? Blacklist { get; init; }

        /// <summary><c>--remove-dup</c>: keep one fragment per identical (left, right) pair.</summary>
        public bool RemoveDuplicates { get; init; }

        /// <summary><c>--cutoff-analysis-max</c>.</summary>
        public double CutoffAnalysisMax { get; init; } = 100;

        /// <summary><c>--cutoff-analysis-steps</c>.</summary>
        public int CutoffAnalysisSteps { get; init; } = 100;

        /// <summary><c>--barcodes</c> (FRAG input only): keep the fragments of these barcodes.</summary>
        public IReadOnlySet<string>? Barcodes { get; init; }

        /// <summary><c>--max-count</c> (FRAG input only): cap on the count column of a fragment line; 0 = no cap.</summary>
        public int MaxCount { get; init; }

        /// <summary>Also return the four digested signals (<c>--save-digested</c>).</summary>
        public bool IncludeDigestedSignals { get; init; }
    }

    /// <summary>A trained HMMRATAC model: the hmmlearn parameters and the state roles, as MACS3 writes them to <c>NAME_model.json</c>.</summary>
    public sealed record HmmRatacModel
    {
        /// <summary><c>startprob</c>.</summary>
        public required IReadOnlyList<double> StartProbability { get; init; }

        /// <summary><c>transmat</c>.</summary>
        public required IReadOnlyList<IReadOnlyList<double>> TransitionMatrix { get; init; }

        /// <summary><c>means</c> (Gaussian), state × signal.</summary>
        public IReadOnlyList<IReadOnlyList<double>>? Means { get; init; }

        /// <summary><c>covars</c> (Gaussian): state × signal × signal for <c>full</c>, state × signal for <c>diag</c>.</summary>
        public IReadOnlyList<IReadOnlyList<IReadOnlyList<double>>>? FullCovariances { get; init; }

        /// <summary><c>covars</c> of a <c>diag</c> model, state × signal.</summary>
        public IReadOnlyList<IReadOnlyList<double>>? DiagonalCovariances { get; init; }

        /// <summary><c>lambdas</c> (Poisson), state × signal.</summary>
        public IReadOnlyList<IReadOnlyList<double>>? Lambdas { get; init; }

        /// <summary><c>covariance_type</c>.</summary>
        public string CovarianceType { get; init; } = "full";

        /// <summary><c>n_features</c>.</summary>
        public int Features { get; init; } = 4;

        /// <summary><c>i_open_region</c>.</summary>
        public required int OpenState { get; init; }

        /// <summary><c>i_nucleosomal_region</c>.</summary>
        public required int NucleosomalState { get; init; }

        /// <summary><c>i_background_region</c>.</summary>
        public required int BackgroundState { get; init; }

        /// <summary><c>hmm_binsize</c>.</summary>
        public required int BinSize { get; init; }

        /// <summary><c>hmm_type</c>.</summary>
        public HmmRatacEmission Emission { get; init; } = HmmRatacEmission.Gaussian;

        /// <summary>The JSON MACS3 3.1.0 writes (<c>hmm_model_save</c>).</summary>
        public string ToJson()
        {
            var o = new Dictionary<string, object?>();
            o["startprob"] = StartProbability;
            o["transmat"] = TransitionMatrix;
            if (Emission == HmmRatacEmission.Gaussian)
            {
                o["means"] = Means;
                o["covars"] = CovarianceType == "diag" ? DiagonalCovariances : FullCovariances;
                o["covariance_type"] = CovarianceType;
            }
            else
            {
                o["lambdas"] = Lambdas;
            }

            o["n_features"] = Features;
            o["i_open_region"] = OpenState;
            o["i_background_region"] = BackgroundState;
            o["i_nucleosomal_region"] = NucleosomalState;
            o["hmm_binsize"] = BinSize;
            o["hmm_type"] = Emission == HmmRatacEmission.Gaussian ? "gaussian" : "poisson";
            return JsonSerializer.Serialize(o);
        }

        /// <summary>Reads a model JSON of MACS3 (<c>hmm_model_init</c>; a file without <c>hmm_type</c> is a Gaussian one).</summary>
        /// <exception cref="FormatException">A required field is missing or the type is unknown.</exception>
        public static HmmRatacModel FromJson(string json)
        {
            ArgumentNullException.ThrowIfNull(json);
            using JsonDocument document = JsonDocument.Parse(json);
            JsonElement root = document.RootElement;
            string type = root.TryGetProperty("hmm_type", out JsonElement t) ? t.GetString() ?? "gaussian" : "gaussian";
            HmmRatacEmission emission = type switch
            {
                "gaussian" => HmmRatacEmission.Gaussian,
                "poisson" => HmmRatacEmission.Poisson,
                _ => throw new FormatException($"Unknown hmm_type '{type}'."),
            };

            static double[] Vector(JsonElement e) => e.EnumerateArray().Select(x => x.GetDouble()).ToArray();
            static double[][] Matrix(JsonElement e) => e.EnumerateArray().Select(Vector).ToArray();
            JsonElement Required(string name) => root.TryGetProperty(name, out JsonElement e) ? e : throw new FormatException($"The model has no '{name}'.");
            string covarianceType = "full";
            if (emission == HmmRatacEmission.Gaussian && root.TryGetProperty("covariance_type", out JsonElement c))
            {
                covarianceType = c.GetString() ?? "full";
            }

            double[][]? means = null;
            double[][][]? full = null;
            double[][]? diag = null;
            double[][]? lambdas = null;
            if (emission == HmmRatacEmission.Gaussian)
            {
                means = Matrix(Required("means"));
                if (covarianceType == "full")
                {
                    full = Required("covars").EnumerateArray().Select(Matrix).ToArray();
                }
                else if (covarianceType == "diag")
                {
                    diag = Matrix(Required("covars"));
                }
                else
                {
                    throw new FormatException($"Unknown covariance type {covarianceType}");
                }
            }
            else
            {
                lambdas = Matrix(Required("lambdas"));
            }

            return new HmmRatacModel
            {
                StartProbability = Vector(Required("startprob")),
                TransitionMatrix = Matrix(Required("transmat")),
                Means = means,
                FullCovariances = full,
                DiagonalCovariances = diag,
                Lambdas = lambdas,
                CovarianceType = covarianceType,
                Features = Required("n_features").GetInt32(),
                OpenState = Required("i_open_region").GetInt32(),
                NucleosomalState = Required("i_nucleosomal_region").GetInt32(),
                BackgroundState = Required("i_background_region").GetInt32(),
                BinSize = Required("hmm_binsize").GetInt32(),
                Emission = emission,
            };
        }
    }

    /// <summary>A run of bins of one state (<c>open</c>, <c>nuc</c> or <c>bg</c>) on a chromosome.</summary>
    public readonly record struct HmmRatacState(string Chromosome, int Start, int End, string State);

    /// <summary>An accessible region of <c>NAME_accessible_regions.narrowPeak</c>: the open state refined on the fold-change signal.</summary>
    public readonly record struct HmmRatacAccessibleRegion(string Chromosome, int Start, int End, int Summit, float Score);

    /// <summary>Result of <see cref="CallHmmRatac"/>.</summary>
    public sealed record HmmRatacResult
    {
        /// <summary>Fragment-length means of short, mono-, di- and tri-nucleosomal fragments used for the four signals (after EM, rounded to one decimal).</summary>
        public required IReadOnlyList<double> FragmentMeans { get; init; }

        /// <summary>Fragment-length standard deviations of the four signals.</summary>
        public required IReadOnlyList<double> FragmentStandardDeviations { get; init; }

        /// <summary>The model used for decoding (trained here, or the one given).</summary>
        public required HmmRatacModel Model { get; init; }

        /// <summary>Whether Baum–Welch stopped by the tolerance or the iteration limit (<c>null</c> when a model was given).</summary>
        public bool? ModelConverged { get; init; }

        /// <summary>The training regions (empty when a model was given).</summary>
        public required IReadOnlyList<GenomicInterval> TrainingRegions { get; init; }

        /// <summary>The state path over the decoded bins (gaps between candidate regions are background): <c>NAME_states.bed</c> plus the background runs.</summary>
        public required IReadOnlyList<HmmRatacState> States { get; init; }

        /// <summary>The accessible regions, narrowPeak order.</summary>
        public required IReadOnlyList<HmmRatacAccessibleRegion> AccessibleRegions { get; init; }

        /// <summary>Posterior probability of the open state (<c>NAME_open.bdg</c>), six decimals as MACS3 writes them.</summary>
        public required IReadOnlyList<BedGraphRecord> OpenLikelihood { get; init; }

        /// <summary>Posterior probability of the nucleosomal state (<c>NAME_nuc.bdg</c>).</summary>
        public required IReadOnlyList<BedGraphRecord> NucleosomalLikelihood { get; init; }

        /// <summary>Posterior probability of the background state (<c>NAME_bg.bdg</c>).</summary>
        public required IReadOnlyList<BedGraphRecord> BackgroundLikelihood { get; init; }

        /// <summary>The report of the cutoff analysis (<c>NAME_cutoff_analysis.tsv</c>).</summary>
        public required string CutoffAnalysis { get; init; }

        /// <summary>The short, mono-, di- and tri-nucleosomal signals when <see cref="HmmRatacOptions.IncludeDigestedSignals"/> is set.</summary>
        public IReadOnlyList<IReadOnlyList<BedGraphRecord>>? DigestedSignals { get; init; }

        /// <summary>Fragments read, after duplicate removal and blacklist filtering.</summary>
        public long FragmentCount { get; init; }

        /// <summary>The model's state log-likelihood after each training iteration.</summary>
        public IReadOnlyList<double> TrainingLogLikelihood { get; init; } = Array.Empty<double>();

        /// <summary>The accessible regions as MACS3 writes the narrowPeak file.</summary>
        public string ToNarrowPeak() => FormatHmmRatacNarrowPeak(AccessibleRegions);
    }

    /// <summary>
    /// Runs <c>macs3 hmmratac</c> on paired-end ATAC-seq fragments (BEDPE-style intervals): fragment-length EM (mono-, di-, tri-nucleosomal
    /// means and standard deviations), four digested fragment-size signals, fold-change pre-scan of candidate regions, HMM training on the
    /// regions with a fold change between <c>-l</c> and <c>-u</c>, posterior state probabilities on the candidate regions and the
    /// nucleosome-open-nucleosome pattern as the accessible regions.
    /// </summary>
    /// <param name="fragments">The fragments, one interval each (<see cref="ParseBedpeFragments(string)"/>).</param>
    /// <param name="options">Options; <c>null</c> = MACS3 defaults.</param>
    /// <remarks>
    /// Equals MACS3 3.1.0 including its conventions: single precision where MACS3 stores floats, probabilities rounded to six decimals
    /// before the state labels are taken, candidate regions decoded in reverse chromosome order within a chunk of
    /// <see cref="HmmRatacOptions.DecodingSteps"/> regions, the last accessible region of the file not reported, the blacklist walk that never tests the
    /// last fragment of a chromosome, and (with <see cref="HmmRatacOptions.PileupShort"/>) the short signal being divided by the mean pileup
    /// in place before it feeds the HMM. The trained model and the Baum–Welch/k-means start follow hmmlearn 0.3.3 and scikit-learn 1.10.0 draw by
    /// draw from <c>RandomState(MT19937(SeedSequence(seed)))</c>; EM reads the sampled fragment lengths chromosome by chromosome in name order
    /// (Python iterates a hash-ordered set), which can change the last float32 bit of the EM means only. Not covered: the binary BAM input (<c>-f BAMPE</c>, the IO-BAM reader).
    /// </remarks>
    /// <exception cref="ArgumentException">An invalid option, no fragments, or no training region.</exception>
    /// <exception cref="InvalidOperationException">No candidate region could be decoded.</exception>
    public static HmmRatacResult CallHmmRatac(IEnumerable<ReadInterval> fragments, HmmRatacOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(fragments);
        options ??= new HmmRatacOptions();
        ValidateHmmRatacOptions(options);
        return RunHmmRatac(BuildFragmentTrack(fragments), options);
    }

    // Steps 1 (filters) to 6 of hmmratac_cmd.py on a finalized fragment track.
    private static HmmRatacResult RunHmmRatac(FragmentTrack track, HmmRatacOptions options)
    {
        if (track.Total == 0)
        {
            throw new ArgumentException("No fragments.", nameof(track));
        }

        FilterTrack(track, options);
        if (track.Total == 0)
        {
            throw new ArgumentException("No fragments are left after filtering.", nameof(track));
        }

        // 2. fragment-length EM, and the weights of every fragment length in the four signals
        (double[] means, double[] stddevs, SignalTrack[] signals) = FragmentSignals(track, options);
        List<IReadOnlyList<BedGraphRecord>>? digested = options.IncludeDigestedSignals ? signals.Select(s => (IReadOnlyList<BedGraphRecord>)TrackRecords(s)).ToList() : null;

        int minLength = (int)track.AverageTemplateLength;
        SignalTrack foldChange = options.PileupShort ? signals[0] : PileupFragments(track);
        (_, _, float meanSignal) = Summarize(foldChange);
        DivideTrack(foldChange, meanSignal);
        string cutoffReport = string.Empty;

        // 3. training regions
        List<GenomicInterval> trainingRegions = [];
        SortedDictionary<string, List<(int Start, int End)>>? training = null;
        if (options.Model is null)
        {
            if (options.TrainingRegions is { } given)
            {
                training = RegionsOf(given.Select(g => (g.Chromosome, g.Start, g.End)));
            }
            else
            {
                List<PeakEntry> peaks = CallSignalPeaks(foldChange, (float)options.LowerCutoff, minLength, options.TrainingFlanking);
                cutoffReport = SignalCutoffAnalysis(foldChange, options.TrainingFlanking, minLength, 100, 0f, (float)options.CutoffAnalysisMax);
                float lower = (float)options.LowerCutoff;
                float upper = (float)options.UpperCutoff;
                peaks = upper > 0 && upper > lower
                    ? peaks.Where(p => p.Score >= lower && p.Score < upper).ToList()
                    : peaks.Where(p => p.Score >= lower).ToList();
                if (peaks.Count > options.MaxTrainingRegions)
                {
                    var random = new PythonRandom(options.RandomSeed);
                    PeakEntry[] all = peaks.ToArray();
                    random.Shuffle(all);
                    peaks = all.Take(options.MaxTrainingRegions).ToList();
                }
                else if (peaks.Count == 0)
                {
                    throw new ArgumentException("No training regions found. Please adjust the lower or upper cutoff.", nameof(options));
                }

                training = RegionsOf(peaks.Select(p => (p.Chromosome, p.Start, p.End)));
                ExpandRegions(training, options.TrainingFlanking);
                MergeRegions(training);
            }

            trainingRegions = training.SelectMany(kv => kv.Value.Select(r => new GenomicInterval(kv.Key, r.Start, r.End))).ToList();
        }

        // 4. the model
        HmmRatacModel model;
        bool? converged = null;
        IReadOnlyList<double> history = Array.Empty<double>();
        int binSize = options.BinSize;
        if (options.Model is { } supplied)
        {
            model = supplied;
            binSize = supplied.BinSize;
        }
        else
        {
            (_, double[][] trainingData, List<int> trainingLengths) = ExtractBinSignals(signals, training!, binSize, options.Emission);
            var random = NumPyRandom.RandomState(new NumPySeedSequence(options.RandomSeed));
            if (options.Emission == HmmRatacEmission.Gaussian)
            {
                GaussianHmm fitted = GaussianHmm.Fit(trainingData, trainingLengths, random);
                converged = fitted.Converged;
                history = fitted.LogLikelihoodHistory;
                double[] sums = fitted.Means.Select(row => row.Sum()).ToArray();
                (int open, int nuc, int bg) = StateRoles(sums);
                model = new HmmRatacModel
                {
                    StartProbability = fitted.StartProbability,
                    TransitionMatrix = fitted.TransitionMatrix,
                    Means = fitted.Means,
                    FullCovariances = fitted.Covariances,
                    Features = fitted.Features,
                    OpenState = open,
                    NucleosomalState = nuc,
                    BackgroundState = bg,
                    BinSize = binSize,
                };
            }
            else
            {
                PoissonHmm fitted = PoissonHmm.Fit(trainingData, trainingLengths, random);
                converged = fitted.Converged;
                history = fitted.LogLikelihoodHistory;
                double[] sums = fitted.Lambdas.Select(row => row.Sum()).ToArray();
                (int open, int nuc, int bg) = StateRoles(sums);
                model = new HmmRatacModel
                {
                    StartProbability = fitted.StartProbability,
                    TransitionMatrix = fitted.TransitionMatrix,
                    Lambdas = fitted.Lambdas,
                    Features = fitted.Features,
                    OpenState = open,
                    NucleosomalState = nuc,
                    BackgroundState = bg,
                    BinSize = binSize,
                    Emission = HmmRatacEmission.Poisson,
                };
            }
        }

        // 5. decode the candidate regions
        BaumWelchHmm decoder = ToDecoder(model);
        List<PeakEntry> candidates = CallSignalPeaks(foldChange, (float)options.PrescanCutoff, minLength, options.TrainingFlanking);
        SortedDictionary<string, List<(int Start, int End)>> candidateRegions = RegionsOf(candidates.Select(p => (p.Chromosome, p.Start, p.End)));
        ExpandRegions(candidateRegions, options.TrainingFlanking);
        MergeRegions(candidateRegions);
        var posteriors = new List<(string Chromosome, int End, double Open, double Nucleosomal, double Background)>();
        while (CountRegions(candidateRegions) != 0)
        {
            SortedDictionary<string, List<(int Start, int End)>> chunk = PopRegions(candidateRegions, options.DecodingSteps);
            (List<(string Chromosome, int End)> bins, double[][] data, List<int> lengths) = ExtractBinSignals(signals, chunk, binSize, model.Emission);
            double[][] probabilities = decoder.PredictProba(data, lengths);
            for (int i = 0; i < bins.Count; i++)
            {
                // MACS3 passes the posteriors through a text file written with '%f'.
                double[] p = probabilities[i].Select(v => double.Parse(PythonFixed(v, 6), CultureInfo.InvariantCulture)).ToArray();
                posteriors.Add((bins[i].Chromosome, bins[i].End, p[model.OpenState], p[model.NucleosomalState], p[model.BackgroundState]));
            }
        }

        // 6. outputs
        List<HmmRatacState> path = StatesPath(posteriors, binSize);
        List<HmmRatacAccessibleRegion> accessible = AccessibleRegionsOf(path, options.OpenRegionMinLength, foldChange);
        return new HmmRatacResult
        {
            FragmentMeans = means,
            FragmentStandardDeviations = stddevs,
            Model = model,
            ModelConverged = converged,
            TrainingRegions = trainingRegions,
            States = path,
            AccessibleRegions = accessible,
            OpenLikelihood = LikelihoodTrack(posteriors, binSize, p => p.Open, 0f),
            NucleosomalLikelihood = LikelihoodTrack(posteriors, binSize, p => p.Nucleosomal, 0f),
            BackgroundLikelihood = LikelihoodTrack(posteriors, binSize, p => p.Background, 1f),
            CutoffAnalysis = cutoffReport,
            DigestedSignals = digested,
            FragmentCount = track.Total,
            TrainingLogLikelihood = history,
        };
    }

    /// <summary><see cref="CallHmmRatac(IEnumerable{ReadInterval}, HmmRatacOptions?)"/> for parsed BEDPE fragments.</summary>
    public static HmmRatacResult CallHmmRatac(ParsedReads fragments, HmmRatacOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(fragments);
        return CallHmmRatac(fragments.Reads, options);
    }

    /// <summary><see cref="HmmRatacCutoffAnalysis(IEnumerable{ReadInterval}, HmmRatacOptions?)"/> for parsed BEDPE fragments.</summary>
    public static string HmmRatacCutoffAnalysis(ParsedReads fragments, HmmRatacOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(fragments);
        return HmmRatacCutoffAnalysis(fragments.Reads, options);
    }

    /// <summary>The report of <c>macs3 hmmratac --cutoff-analysis-only</c>: peaks of the fold-change signal over a range of cut-offs.</summary>
    /// <param name="fragments">The fragments.</param>
    /// <param name="options">Uses <see cref="HmmRatacOptions.PileupShort"/>, the EM and weight options, <see cref="HmmRatacOptions.TrainingFlanking"/> and the cutoff-analysis range; <c>null</c> = defaults.</param>
    public static string HmmRatacCutoffAnalysis(IEnumerable<ReadInterval> fragments, HmmRatacOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(fragments);
        options ??= new HmmRatacOptions();
        ValidateHmmRatacOptions(options);
        return CutoffAnalysisOf(BuildFragmentTrack(fragments), options);
    }

    private static string CutoffAnalysisOf(FragmentTrack track, HmmRatacOptions options)
    {
        FilterTrack(track, options);
        SignalTrack foldChange;
        if (options.PileupShort)
        {
            (_, _, SignalTrack[] signals) = FragmentSignals(track, options);
            foldChange = signals[0];
        }
        else
        {
            foldChange = PileupFragments(track);
        }

        (_, _, float meanSignal) = Summarize(foldChange);
        DivideTrack(foldChange, meanSignal);
        return SignalCutoffAnalysis(foldChange, options.TrainingFlanking, (int)track.AverageTemplateLength, options.CutoffAnalysisSteps, 0f, (float)options.CutoffAnalysisMax);
    }

    /// <summary>The narrowPeak text MACS3 writes for the accessible regions: <c>chrom start end MACS_peak_N int(10·score) . 0 0 0 summit-start</c>.</summary>
    public static string FormatHmmRatacNarrowPeak(IEnumerable<HmmRatacAccessibleRegion> regions)
    {
        ArgumentNullException.ThrowIfNull(regions);
        var text = new StringBuilder();
        int number = 0;
        foreach (HmmRatacAccessibleRegion r in regions)
        {
            number++;
            long score = (long)(10.0 * r.Score);
            int offset = r.Summit == -1 ? -1 : r.Summit - r.Start;
            text.Append(CultureInfo.InvariantCulture, $"{r.Chromosome}\t{r.Start}\t{r.End}\tMACS_peak_{number}\t{score}\t.\t0\t0\t0\t{offset}\n");
        }

        return text.ToString();
    }

    // --remove-dup and the blacklist (-e)
    private static void FilterTrack(FragmentTrack track, HmmRatacOptions options)
    {
        if (options.RemoveDuplicates)
        {
            if (track.Counts is not null)
            {
                throw new ArgumentException("MACS3 has no duplicate filter for FRAG tracks (PETrackII.filter_dup does not exist); RemoveDuplicates applies to BEDPE fragments only.", nameof(options));
            }

            FilterDuplicateFragments(track, 1);
        }

        if (options.Blacklist is { Count: > 0 } blacklist)
        {
            ExcludeFragments(track, RegionsOf(blacklist.Select(b => (b.Chromosome, b.Start, b.End))));
        }
    }

    // Steps 2 of the pipeline: the fragment-length means and deviations (EM unless skipped; rounded to one decimal) and the four digested signals.
    private static (double[] Means, double[] StdDevs, SignalTrack[] Signals) FragmentSignals(FragmentTrack track, HmmRatacOptions options)
    {
        double[] means = options.FragmentMeans.ToArray();
        double[] stddevs = options.FragmentStandardDeviations.ToArray();
        if (!options.SkipFragmentEm)
        {
            (float[] emMeans, float[] emStdDevs) = EstimateFragmentLengths(track, means.Skip(1).Take(3).ToArray(), stddevs.Skip(1).Take(3).ToArray(), options.RandomSeed, options.EmJump);
            means = [means[0], .. emMeans.Select(m => (double)RoundSingle(m, 1))];
            stddevs = [stddevs[0], .. emStdDevs.Select(s => (double)RoundSingle(s, 1))];
        }

        Dictionary<int, float>[] weights = FragmentLengthWeights(CountFragmentLengths(track).Keys, means, stddevs, (float)options.MinFragmentProbability);
        return (means, stddevs, DigestSignals(track, weights));
    }

    private static void ValidateHmmRatacOptions(HmmRatacOptions o)
    {
        if (o.FragmentMeans.Count != 4 || o.FragmentStandardDeviations.Count != 4)
        {
            throw new ArgumentException("Four fragment means and four standard deviations are needed.", nameof(o));
        }

        if (o.FragmentMeans.Any(m => m < 0) || o.FragmentStandardDeviations.Any(s => s < 0))
        {
            throw new ArgumentException("The fragment means and standard deviations must not be negative.", nameof(o));
        }

        if (!(o.MinFragmentProbability > 0 && o.MinFragmentProbability < 1))
        {
            throw new ArgumentException("MinFragmentProbability must be larger than 0 and smaller than 1.", nameof(o));
        }

        if (o.BinSize <= 0)
        {
            throw new ArgumentException("The bin size must be larger than 0.", nameof(o));
        }

        if (!(o.LowerCutoff >= 0 && o.UpperCutoff >= 0 && o.LowerCutoff <= o.UpperCutoff && double.IsFinite(o.UpperCutoff)))
        {
            throw new ArgumentException("The cut-offs must not be negative and the lower must not exceed the upper.", nameof(o));
        }

        if (o.MaxTrainingRegions <= 0 || o.DecodingSteps <= 0 || o.CutoffAnalysisSteps <= 0)
        {
            throw new ArgumentException("MaxTrainingRegions, DecodingSteps and CutoffAnalysisSteps must be positive.", nameof(o));
        }

        if (!double.IsFinite(o.EmJump) || !double.IsFinite(o.CutoffAnalysisMax))
        {
            throw new ArgumentException("EmJump and CutoffAnalysisMax must be finite.", nameof(o));
        }

        if (!(o.PrescanCutoff > 1 && double.IsFinite(o.PrescanCutoff)))
        {
            throw new ArgumentException("The pre-scan cutoff must be larger than 1.", nameof(o));
        }

        if (o.OpenRegionMinLength < 0)
        {
            throw new ArgumentException("OpenRegionMinLength must not be negative.", nameof(o));
        }

        if (o.RandomSeed < 0)
        {
            throw new ArgumentException("The random seed must not be negative.", nameof(o));
        }
    }

    #region Fragment-length EM and weights

    // numpy float32 round(x, decimals): x * 10^d, round half to even, / 10^d, all in single precision.
    private static float RoundSingle(float value, int decimals)
    {
        float factor = MathF.Pow(10f, decimals);
        return MathF.Round(value * factor, MidpointRounding.ToEven) / factor;
    }

    // pnorm2 (MACS3 HMMR_EM): the normal density at x in single precision for the difference and its square, double for the rest, a float result.
    // Kept apart from StatisticsHelper.NormalPDF on purpose: the float32 difference/square and the float32 result are the MACS3 arithmetic, and the
    // fragment-length EM compares densities and ties at that precision (a double-precision density changes which component wins a tie).
    private static float NormalDensity(float x, float mean, float variance)
    {
        float difference = x - mean;
        float square = difference * difference;
        return (float)(1.0 / Math.Sqrt(6.283185307179586 * variance) * Math.Exp(-(double)square / (2.0 * variance)));
    }

    // HMMR_EM: a three-component Gaussian mixture on the lengths of a 10 % sample of the fragments, with MACS3's online update and
    // damped (jump) steps; ties between components skip the fragment.
    private static (float[] Means, float[] StdDevs) EstimateFragmentLengths(FragmentTrack track, double[] initialMeans, double[] initialStdDevs, int seed, double jump)
    {
        const int MaxIterations = 20;
        const float Epsilon = 0.05f;
        float jumpSingle = (float)jump;
        float[] fragMeans = initialMeans.Select(m => (float)m).ToArray();
        float[] fragStdDevs = initialStdDevs.Select(s => (float)s).ToArray();
        float[] fragVars = fragStdDevs.Select(s => s * s).ToArray();

        List<int> data = track.Counts is null ? SampleLengths(track, seed) : SampleFragLengths(track, seed);
        if (data.Count == 0)
        {
            throw new ArgumentException("No fragment lengths between 100 and 1000 in the EM sample.");
        }

        float cutoff1 = (float)(((initialMeans[1] - initialMeans[0]) / 2) + initialMeans[0]);
        float cutoff2 = (float)(((initialMeans[2] - initialMeans[1]) / 2) + initialMeans[1]);
        int sum3 = data.Count;
        int sum2 = data.Count(x => x < (double)cutoff2);
        int sum1 = data.Count(x => x < (double)cutoff1);
        double[] weights = [(double)sum1 / sum3, (double)(sum2 - sum1) / sum3, (double)(sum3 - sum2) / sum3];
        for (int iteration = 1; iteration <= MaxIterations; iteration++)
        {
            float[] oldMeans = (float[])fragMeans.Clone();
            float[] oldStdDevs = (float[])fragStdDevs.Clone();
            float[] oldWeights = weights.Select(w => (float)w).ToArray();
            EmIterate(data, fragMeans, fragVars, fragStdDevs, weights, jumpSingle);
            int converged = 0;
            for (int i = 0; i < 3; i++)
            {
                if (Math.Abs(oldMeans[i] - fragMeans[i]) < Epsilon
                    && Math.Abs((double)oldWeights[i] - weights[i]) < (double)Epsilon
                    && Math.Abs(oldStdDevs[i] - fragStdDevs[i]) < Epsilon)
                {
                    converged++;
                }
            }

            if (converged == 3)
            {
                break;
            }
        }

        return (fragMeans, fragStdDevs);
    }

    // PETrackI.sample_percent_copy(0.1, seed) + fraglengths: per chromosome in name order, shuffle with default_rng(seed), keep round(n * 0.1f, 5).
    private static List<int> SampleLengths(FragmentTrack track, int seed)
    {
        NumPyRandom rng = NumPyRandom.Create(RandomStream.NumPyPcg64, seed);
        var data = new List<int>();
        foreach (string chrom in track.SortedChromosomes)
        {
            (int[] left, int[] right) = track.Locations[chrom];
            var fragments = new (int L, int R)[left.Length];
            for (int i = 0; i < fragments.Length; i++)
            {
                fragments[i] = (left[i], right[i]);
            }

            rng.Shuffle(fragments);
            float product = fragments.Length * 0.1f;
            int keep = (int)Math.Round((double)product, 5, MidpointRounding.ToEven);
            var kept = fragments.Take(keep).ToList();
            kept.Sort();
            data.AddRange(kept.Select(f => f.R - f.L).Where(length => length is >= 100 and <= 1000));
        }

        return data;
    }

    // PETrackII.sample_percent_copy(0.1, seed) + fraglengths: the fragments are expanded by their counts, shuffled with
    // RandomState(MT19937(SeedSequence(seed))) (one stream over all chromosomes) and the first round(n * 0.1f) are kept.
    private static List<int> SampleFragLengths(FragmentTrack track, int seed)
    {
        NumPyRandom rng = NumPyRandom.RandomState(new NumPySeedSequence(seed));
        var data = new List<int>();
        foreach (string chrom in track.SortedChromosomes)
        {
            (int[] left, int[] right) = track.Locations[chrom];
            int[] counts = track.Counts![chrom];
            int[] expanded = Enumerable.Range(0, left.Length).SelectMany(i => Enumerable.Repeat(i, counts[i])).ToArray();
            int n = expanded.Length;
            int keep = (int)Math.Round((double)(n * 0.1f), MidpointRounding.ToEven);
            if (n == 0 || keep == 0)
            {
                continue;
            }

            rng.Shuffle(expanded);
            var picked = new SortedDictionary<int, int>();
            foreach (int index in expanded.Take(keep))
            {
                picked[index] = picked.GetValueOrDefault(index) + 1;
            }

            foreach ((int index, int times) in picked)
            {
                int length = right[index] - left[index];
                if (length is >= 100 and <= 1000)
                {
                    data.AddRange(Enumerable.Repeat(length, times));
                }
            }
        }

        return data;
    }

    private static void EmIterate(List<int> data, float[] fragMeans, float[] fragVars, float[] fragStdDevs, double[] weights, float jump)
    {
        var temp = new float[3];
        var counts = new long[3];
        var means = new float[3];
        var variances = new float[3];
        var s = new float[3];
        long total = 0;
        foreach (int x in data)
        {
            for (int j = 0; j < 3; j++)
            {
                temp[j] = (float)weights[j] * NormalDensity(x, fragMeans[j], fragVars[j]);
            }

            // return_greater: the single most likely component, none when several tie
            float max = temp.Max();
            int index = -1;
            int ties = 0;
            for (int j = 0; j < 3; j++)
            {
                if (temp[j] == max)
                {
                    ties++;
                    index = j;
                }
            }

            if (ties != 1)
            {
                continue;
            }

            // online_update
            counts[index]++;
            long c = counts[index];
            if (c == 1)
            {
                means[index] = x;
                s[index] = 0f;
            }
            else
            {
                float delta = x - means[index];
                means[index] += delta / c;
                s[index] += delta * (x - means[index]);
            }

            variances[index] = (float)((double)s[index] / counts[index]);
            total++;
        }

        for (int j = 0; j < 3; j++)
        {
            if (counts[j] == 0)
            {
                continue;
            }

            fragMeans[j] = fragMeans[j] + (jump * (means[j] - fragMeans[j]));
            fragVars[j] = fragVars[j] + (jump * (variances[j] - fragVars[j]));
            fragStdDevs[j] = (float)Math.Sqrt(fragVars[j]);
            weights[j] = (double)counts[j] / total;
        }
    }

    // generate_weight_mapping: the share of every fragment length in the short, mono-, di- and tri-nucleosomal signals.
    private static Dictionary<int, float>[] FragmentLengthWeights(IEnumerable<int> lengths, double[] means, double[] stddevs, float minimumProbability)
    {
        float[] m = means.Select(x => (float)x).ToArray();
        float[] v = stddevs.Select(x => (float)(x * x)).ToArray();
        var mapping = new Dictionary<int, float>[4];
        for (int i = 0; i < 4; i++)
        {
            mapping[i] = [];
        }

        foreach (int fl in lengths)
        {
            float ps = NormalDensity(fl, m[0], v[0]);
            float pm = NormalDensity(fl, m[1], v[1]);
            float pd = NormalDensity(fl, m[2], v[2]);
            float pt = NormalDensity(fl, m[3], v[3]);
            float sum = ps + pm + pd + pt;
            if (ps < minimumProbability && pm < minimumProbability && pd < minimumProbability && pt < minimumProbability)
            {
                for (int i = 0; i < 4; i++)
                {
                    mapping[i][fl] = 0f;
                }

                continue;
            }

            mapping[0][fl] = ps / sum;
            mapping[1][fl] = pm / sum;
            mapping[2][fl] = pd / sum;
            mapping[3][fl] = pt / sum;
        }

        return mapping;
    }

    // generate_digested_signals: one weighted pileup per signal and chromosome.
    private static SignalTrack[] DigestSignals(FragmentTrack track, Dictionary<int, float>[] weights)
    {
        var signals = new SignalTrack[4];
        for (int i = 0; i < 4; i++)
        {
            signals[i] = new SignalTrack();
            foreach (string chrom in track.SortedChromosomes)
            {
                (int[] left, int[] right) = track.Locations[chrom];
                if (track.Counts is { } counts)
                {
                    // pileup_bdg_hmmr explodes every fragment by its count
                    int[] reps = counts[chrom];
                    left = left.SelectMany((l, k) => Enumerable.Repeat(l, reps[k])).ToArray();
                    right = right.SelectMany((r, k) => Enumerable.Repeat(r, reps[k])).ToArray();
                }

                (int[] p, float[] v) = WeightedPileup(left, right, weights[i]);
                signals[i].Set(chrom, p, v);
            }
        }

        return signals;
    }

    private static List<BedGraphRecord> TrackRecords(SignalTrack track)
    {
        var records = new List<BedGraphRecord>();
        foreach (string chrom in track.SortedChromosomes)
        {
            (int[] p, float[] v) = track.Data[chrom];
            int previous = 0;
            for (int i = 0; i < p.Length; i++)
            {
                records.Add(new BedGraphRecord(chrom, previous, p[i], v[i]));
                previous = p[i];
            }
        }

        return records;
    }

    #endregion

    #region Bins, model and decoding

    // extract_signals_from_regions: one observation per bin of every region (the value of each signal at the bin's last base),
    // chromosomes in reverse name order as extract_value_hmmr walks them; returns the bin ends, the rows and the bins per region.
    private static (List<(string Chromosome, int End)> Bins, double[][] Data, List<int> Lengths) ExtractBinSignals(
        SignalTrack[] signals, SortedDictionary<string, List<(int Start, int End)>> regions, int binSize, HmmRatacEmission emission)
    {
        // _make_bdg_of_bins_from_regions
        var binTrack = new Dictionary<string, (List<int> P, List<float> V)>(ChromosomeOrder);
        int mark = 1;
        foreach (string chrom in regions.Keys)
        {
            int previousEnd = 0;
            foreach ((int rawStart, int rawEnd) in regions[chrom])
            {
                int start = rawStart / binSize * binSize;
                int end = rawEnd / binSize * binSize;
                for (int r = start; r < end; r += binSize)
                {
                    int binStart = r;
                    int binEnd = r + binSize;
                    if (binStart > previousEnd)
                    {
                        AddBin(binTrack, chrom, previousEnd, binStart, 0f);
                    }

                    AddBin(binTrack, chrom, binStart, binEnd, mark);
                    previousEnd = binEnd;
                }

                mark++;
            }
        }

        var positions = new List<(string Chromosome, int End)>();
        var values = new List<float>[4];
        var lengths = new List<int>[4];
        for (int s = 0; s < 4; s++)
        {
            var (pos, val, len) = ExtractValues(signals[s], binTrack);
            values[s] = val;
            lengths[s] = len;
            if (s == 0)
            {
                positions = pos;
            }
        }

        int n = values[0].Count;
        if (n == 0 || values.Any(v => v.Count != n))
        {
            throw new InvalidOperationException("The regions have no bins to extract from the signals.");
        }

        var data = new double[n][];
        var runLengths = new List<int>();
        int counter = 0;
        int previousRegion = lengths[0][0];
        for (int i = 0; i < n; i++)
        {
            data[i] = new double[4];
            for (int s = 0; s < 4; s++)
            {
                double clipped = Math.Max(0.0001, values[s][i]);
                data[i][s] = emission == HmmRatacEmission.Poisson ? (int)clipped : clipped;
            }

            int region = lengths[0][i];
            if (counter != 0 && region != previousRegion)
            {
                runLengths.Add(counter);
                counter = 0;
            }

            previousRegion = region;
            counter++;
        }

        runLengths.Add(counter);
        return (positions, data, runLengths);
    }

    // bedGraphTrackI.add_loc_wo_merge on a track whose baseline is -100
    private static void AddBin(Dictionary<string, (List<int> P, List<float> V)> track, string chrom, int start, int end, float value)
    {
        if (end <= 0)
        {
            return;
        }

        if (!track.TryGetValue(chrom, out (List<int> P, List<float> V) c))
        {
            c = ([], []);
            track[chrom] = c;
            if (start > 0)
            {
                c.P.Add(start);
                c.V.Add(-100f);
            }
        }

        c.P.Add(end);
        c.V.Add(Math.Max(value, -100f));
    }

    // bedGraphTrackI.extract_value_hmmr: for every bin end the signal value of the segment holding its last base; common chromosomes in reverse order.
    private static (List<(string Chromosome, int End)> Positions, List<float> Values, List<int> Lengths) ExtractValues(
        SignalTrack signal, Dictionary<string, (List<int> P, List<float> V)> bins)
    {
        var positions = new List<(string Chromosome, int End)>();
        var values = new List<float>();
        var lengths = new List<int>();
        foreach (string chrom in signal.Data.Keys.Where(bins.ContainsKey).Order(ChromosomeOrder).Reverse())
        {
            (int[] p1s, float[] v1s) = signal.Data[chrom];
            (List<int> p2s, List<float> v2s) = bins[chrom];
            int i1 = 0;
            int i2 = 0;
            if (p1s.Length == 0 || p2s.Count == 0)
            {
                continue;
            }

            int p1 = p1s[i1];
            float v1 = v1s[i1];
            int p2 = p2s[i2];
            float v2 = v2s[i2];
            bool done = false;
            while (!done)
            {
                if (p1 < p2)
                {
                    if (++i1 >= p1s.Length)
                    {
                        break;
                    }

                    p1 = p1s[i1];
                    v1 = v1s[i1];
                }
                else if (p2 < p1)
                {
                    if (v2 != 0)
                    {
                        positions.Add((chrom, p2));
                        values.Add(v1);
                        lengths.Add((int)v2);
                    }

                    if (++i2 >= p2s.Count)
                    {
                        break;
                    }

                    p2 = p2s[i2];
                    v2 = v2s[i2];
                }
                else
                {
                    if (v2 != 0)
                    {
                        positions.Add((chrom, p2));
                        values.Add(v1);
                        lengths.Add((int)v2);
                    }

                    if (++i1 >= p1s.Length)
                    {
                        break;
                    }

                    p1 = p1s[i1];
                    v1 = v1s[i1];
                    if (++i2 >= p2s.Count)
                    {
                        break;
                    }

                    p2 = p2s[i2];
                    v2 = v2s[i2];
                }
            }
        }

        return (positions, values, lengths);
    }

    // The open state has the largest summed emission, the background the smallest (first on ties), the nucleosomal the rest.
    private static (int Open, int Nucleosomal, int Background) StateRoles(double[] sums)
    {
        double max = sums.Max();
        double min = sums.Min();
        int open = Array.IndexOf(sums, max);
        int background = Array.IndexOf(sums, min);
        int nucleosomal = new[] { 0, 1, 2 }.Except([open, background]).First();
        return (open, nucleosomal, background);
    }

    private static BaumWelchHmm ToDecoder(HmmRatacModel model)
    {
        double[] start = model.StartProbability.ToArray();
        double[][] transitions = model.TransitionMatrix.Select(r => r.ToArray()).ToArray();
        if (model.Emission == HmmRatacEmission.Poisson)
        {
            return PoissonHmm.FromParameters(start, transitions, model.Lambdas!.Select(r => r.ToArray()).ToArray());
        }

        double[][] means = model.Means!.Select(r => r.ToArray()).ToArray();
        if (model.CovarianceType == "diag")
        {
            double[][][] diagonal = model.DiagonalCovariances!.Select(row =>
            {
                double[][] matrix = new double[row.Count][];
                for (int a = 0; a < row.Count; a++)
                {
                    matrix[a] = new double[row.Count];
                    matrix[a][a] = row[a];
                }

                return matrix;
            }).ToArray();
            return GaussianHmm.FromParameters(start, transitions, means, diagonal, diagonal: true);
        }

        return GaussianHmm.FromParameters(start, transitions, means, model.FullCovariances!.Select(m => m.Select(r => r.ToArray()).ToArray()).ToArray());
    }

    // generate_states_path: runs of equal labels over the bins; the label is the first maximum of (open, nuc, bg); gaps are background.
    private static List<HmmRatacState> StatesPath(List<(string Chromosome, int End, double Open, double Nucleosomal, double Background)> posteriors, int binSize)
    {
        var path = new List<HmmRatacState>();
        string? previousChromosome = null;
        int previousEnd = 0;
        string previousLabel = "";
        foreach ((string chrom, int end, double open, double nuc, double bg) in posteriors)
        {
            int start = end - binSize;
            string label = "open";
            double best = open;
            if (nuc > best)
            {
                best = nuc;
                label = "nuc";
            }

            if (bg > best)
            {
                label = "bg";
            }

            if (chrom != previousChromosome)
            {
                if (start > 0)
                {
                    path.Add(new HmmRatacState(chrom, 0, start, "bg"));
                }

                path.Add(new HmmRatacState(chrom, start, end, label));
                previousLabel = label;
                previousChromosome = chrom;
            }
            else
            {
                if (previousEnd < start)
                {
                    path.Add(new HmmRatacState(chrom, previousEnd, start, "bg"));
                    previousLabel = "bg";
                }

                if (label == previousLabel)
                {
                    HmmRatacState last = path[^1];
                    path[^1] = new HmmRatacState(last.Chromosome, last.Start, end, label);
                }
                else
                {
                    path.Add(new HmmRatacState(chrom, start, end, label));
                    previousLabel = label;
                }
            }

            previousEnd = end;
        }

        return path;
    }

    // save_accessible_regions: nuc-open-nuc runs spanning more than the minimum length; the open runs (without the last one, as MACS3
    // slices accessible_regions[:-1]) are refined on the fold-change signal into peaks.
    private static List<HmmRatacAccessibleRegion> AccessibleRegionsOf(List<HmmRatacState> path, int minLength, SignalTrack foldChange)
    {
        var regions = new List<HmmRatacState>();
        for (int i = 0; i < path.Count - 2; i++)
        {
            if (path[i].State == "nuc" && path[i + 1].State == "open" && path[i + 2].State == "nuc"
                && path[i].End == path[i + 1].Start && path[i + 1].End == path[i + 2].Start
                && path[i + 2].End - path[i].Start > minLength)
            {
                for (int j = i; j < i + 3; j++)
                {
                    if (regions.Count == 0 || path[j].End != regions[^1].End)
                    {
                        regions.Add(path[j]);
                    }
                }
            }
        }

        List<HmmRatacState> open = regions.Where(r => r.State != "nuc").ToList();
        var openPeaks = open.Take(Math.Max(open.Count - 1, 0)).Select(r => new PeakEntry(r.Chromosome, r.Start, r.End, 0, 0f)).ToList();
        return RefineSignalPeaks(foldChange, openPeaks).Select(p => new HmmRatacAccessibleRegion(p.Chromosome, p.Start, p.End, p.Summit, p.Score)).ToList();
    }

    // save_proba_to_bedGraph: the probabilities of one state as a bedGraph (gaps between decoded bins get the background value); a bedGraphTrackI
    // merges equal neighbours and stores single precision.
    private static List<BedGraphRecord> LikelihoodTrack(List<(string Chromosome, int End, double Open, double Nucleosomal, double Background)> posteriors, int binSize, Func<(string Chromosome, int End, double Open, double Nucleosomal, double Background), double> select, float gapValue)
    {
        var data = new Dictionary<string, (List<int> P, List<float> V)>(ChromosomeOrder);
        string? previousChromosome = null;
        int previousEnd = 0;
        foreach (var row in posteriors)
        {
            int start = row.End - binSize;
            float value = (float)select(row);
            if (row.Chromosome != previousChromosome)
            {
                if (start > 0)
                {
                    AddLocation(data, row.Chromosome, 0, start, gapValue);
                }

                previousChromosome = row.Chromosome;
            }
            else if (previousEnd < start)
            {
                AddLocation(data, row.Chromosome, previousEnd, start, gapValue);
            }

            AddLocation(data, row.Chromosome, start, row.End, value);
            previousEnd = row.End;
        }

        var records = new List<BedGraphRecord>();
        foreach (string chrom in data.Keys.Order(ChromosomeOrder))
        {
            (List<int> p, List<float> v) = data[chrom];
            int previous = 0;
            for (int i = 0; i < p.Count; i++)
            {
                records.Add(new BedGraphRecord(chrom, previous, p[i], v[i]));
                previous = p[i];
            }
        }

        return records;
    }

    // bedGraphTrackI.add_loc (baseline 0): extend the last segment when the value repeats, otherwise append.
    private static void AddLocation(Dictionary<string, (List<int> P, List<float> V)> data, string chrom, int start, int end, float value)
    {
        if (end <= 0)
        {
            return;
        }

        start = Math.Max(start, 0);
        if (!data.TryGetValue(chrom, out (List<int> P, List<float> V) c))
        {
            c = ([], []);
            data[chrom] = c;
            if (start != 0)
            {
                c.P.Add(start);
                c.V.Add(0f);
            }

            c.P.Add(end);
            c.V.Add(value);
        }
        else if (c.V[^1] == value)
        {
            c.P[^1] = end;
        }
        else
        {
            c.P.Add(end);
            c.V.Add(value);
        }
    }

    #endregion
}
