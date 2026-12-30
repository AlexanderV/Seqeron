using Seqeron.Genomics.Infrastructure;
using System.Globalization;

namespace Seqeron.Genomics.Annotation;

/// <summary>
/// ChromHMM (Ernst &amp; Kellis 2012) chromatin-state inference: the published multivariate HMM over binary marks with the
/// Roadmap Epigenomics 15-state / 18-state models embedded, posterior decoding / segmentation and the ChromHMM
/// Poisson-background binarization (EPIGEN-CHROM-001).
/// </summary>
public static partial class EpigeneticsAnalyzer
{
    #region ChromHMM model

    /// <summary>Which prior over states is combined with the emission likelihood when a single locus is classified without context.</summary>
    public enum ChromHmmPrior
    {
        /// <summary>The stationary distribution of the model's transition matrix (genome-wide state occupancy implied by the model).</summary>
        Stationary,

        /// <summary>The model's <c>probinit</c> vector (the state distribution of the first bin of a chromosome).</summary>
        Initial,

        /// <summary>Equal prior for every state (pure emission likelihood).</summary>
        Uniform
    }

    /// <summary>
    /// A ChromHMM model (<c>LearnModel</c> output): initial, transition and per-mark Bernoulli emission probabilities of a
    /// multivariate HMM over binary (present/absent) chromatin marks (Ernst &amp; Kellis 2012, Nat Methods 9:215-216).
    /// </summary>
    /// <remarks>
    /// The two Roadmap Epigenomics joint models learned on 127 epigenomes (Roadmap Epigenomics Consortium 2015, Nature 518:317) are
    /// embedded verbatim: <see cref="Roadmap15CoreMarks"/> (H3K4me3, H3K4me1, H3K36me3, H3K27me3, H3K9me3) and
    /// <see cref="Roadmap18CoreK27ac"/> (adds H3K27ac). Observations are 0 (absent), 1 (present) or
    /// <see cref="MissingObservation"/> (2, the ChromHMM missing-data code, which contributes probability 1).
    /// </remarks>
    public sealed partial class ChromHmmModel
    {
        /// <summary>The ChromHMM code for a missing observation.</summary>
        public const int MissingObservation = 2;

        private readonly double[] _initial;
        private readonly double[,] _transition;
        private readonly double[,] _emissionPresent;
        private readonly double[,] _emissionAbsent;
        private readonly string[] _markNames;
        private readonly string[] _stateNames;
        private double[]? _stationary;

        private ChromHmmModel(double[] initial, double[,] transition, double[,] present, double[,] absent,
            string[] marks, string[] states)
        {
            _initial = initial;
            _transition = transition;
            _emissionPresent = present;
            _emissionAbsent = absent;
            _markNames = marks;
            _stateNames = states;
        }

        /// <summary>Number of hidden states.</summary>
        public int StateCount => _initial.Length;

        /// <summary>Mark names in the model's emission-column order.</summary>
        public IReadOnlyList<string> MarkNames => _markNames;

        /// <summary>State names (Roadmap mnemonics for the embedded models, <c>E1..En</c> for a parsed model without names).</summary>
        public IReadOnlyList<string> StateNames => _stateNames;

        /// <summary>The <c>probinit</c> vector.</summary>
        public double GetInitialProbability(int state) => _initial[state];

        /// <summary>Transition probability from state <paramref name="from"/> to <paramref name="to"/> (0-based).</summary>
        public double GetTransitionProbability(int from, int to) => _transition[from, to];

        /// <summary>P(mark present | state) (0-based indices; mark in <see cref="MarkNames"/> order).</summary>
        public double GetEmissionProbability(int state, int mark) => _emissionPresent[state, mark];

        private static readonly Lazy<ChromHmmModel> Roadmap15 = new(() => LoadEmbedded(
            "Seqeron.Genomics.Annotation.Data.roadmap_chromhmm_15_coreMarks_model.txt",
            ["TssA", "TssAFlnk", "TxFlnk", "Tx", "TxWk", "EnhG", "Enh", "ZNF/Rpts", "Het", "TssBiv", "BivFlnk", "EnhBiv",
             "ReprPC", "ReprPCWk", "Quies"]));

        private static readonly Lazy<ChromHmmModel> Roadmap18 = new(() => LoadEmbedded(
            "Seqeron.Genomics.Annotation.Data.roadmap_chromhmm_18_core_K27ac_model.txt",
            ["TssA", "TssFlnk", "TssFlnkU", "TssFlnkD", "Tx", "TxWk", "EnhG1", "EnhG2", "EnhA1", "EnhA2", "EnhWk", "ZNF/Rpts",
             "Het", "TssBiv", "EnhBiv", "ReprPC", "ReprPCWk", "Quies"]));

        /// <summary>Roadmap Epigenomics 15-state core-marks model (labelmap_15_coreMarks.tab mnemonics).</summary>
        public static ChromHmmModel Roadmap15CoreMarks => Roadmap15.Value;

        /// <summary>Roadmap Epigenomics 18-state core + H3K27ac model (labelmap_18_core_K27ac.tab mnemonics).</summary>
        public static ChromHmmModel Roadmap18CoreK27ac => Roadmap18.Value;

        private static ChromHmmModel LoadEmbedded(string resource, string[] stateNames)
        {
            using Stream stream = typeof(ChromHmmModel).Assembly.GetManifestResourceStream(resource)
                ?? throw new InvalidOperationException($"Embedded ChromHMM model resource '{resource}' not found.");
            using var reader = new StreamReader(stream);
            return Parse(reader, stateNames);
        }

        /// <summary>
        /// Parses a ChromHMM model file: a header <c>numstates nummarks E loglik iterations</c> followed by
        /// <c>probinit s p</c>, <c>transitionprobs s1 s2 p</c> and <c>emissionprobs s markIndex markName value p</c> records
        /// (states 1-based, marks 0-based, value 0/1).
        /// </summary>
        /// <param name="reader">The model file.</param>
        /// <param name="stateNames">Optional state names (one per state); default <c>E1..En</c>.</param>
        /// <exception cref="FormatException">The file is not a complete, consistent ChromHMM model.</exception>
        public static ChromHmmModel Parse(TextReader reader, IReadOnlyList<string>? stateNames = null)
        {
            ArgumentNullException.ThrowIfNull(reader);
            string? header = reader.ReadLine();
            string[] h = header?.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries) ?? [];
            if (h.Length < 2 || !int.TryParse(h[0], NumberStyles.None, CultureInfo.InvariantCulture, out int n)
                || !int.TryParse(h[1], NumberStyles.None, CultureInfo.InvariantCulture, out int m) || n < 1 || m < 1)
                throw new FormatException("Not a ChromHMM model file: the header must start with 'numstates nummarks'.");
            if (stateNames != null && stateNames.Count != n)
                throw new ArgumentException("One state name per state is required.", nameof(stateNames));

            var initial = new double[n];
            var trans = new double[n, n];
            var present = new double[n, m];
            var absent = new double[n, m];
            var marks = new string?[m];
            var seenInit = new bool[n];
            var seenTrans = new bool[n, n];
            var seenPresent = new bool[n, m];
            var seenAbsent = new bool[n, m];

            string? line;
            while ((line = reader.ReadLine()) != null)
            {
                string[] t = line.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
                if (t.Length == 0)
                    continue;
                switch (t[0])
                {
                    case "probinit" when t.Length == 3:
                        {
                            int s = State(t[1], n);
                            initial[s] = Prob(t[2]);
                            seenInit[s] = true;
                            break;
                        }
                    case "transitionprobs" when t.Length == 4:
                        {
                            int a = State(t[1], n), b = State(t[2], n);
                            trans[a, b] = Prob(t[3]);
                            seenTrans[a, b] = true;
                            break;
                        }
                    case "emissionprobs" when t.Length == 6:
                        {
                            int s = State(t[1], n);
                            if (!int.TryParse(t[2], NumberStyles.None, CultureInfo.InvariantCulture, out int k) || k >= m)
                                throw new FormatException($"Invalid mark index '{t[2]}'.");
                            marks[k] = t[3];
                            double p = Prob(t[5]);
                            if (t[4] == "1") { present[s, k] = p; seenPresent[s, k] = true; }
                            else if (t[4] == "0") { absent[s, k] = p; seenAbsent[s, k] = true; }
                            else throw new FormatException($"Invalid emission value '{t[4]}'.");
                            break;
                        }
                    default:
                        throw new FormatException($"Unrecognised ChromHMM model record '{line}'.");
                }
            }

            for (int i = 0; i < n; i++)
            {
                if (!seenInit[i])
                    throw new FormatException($"Missing probinit for state {i + 1}.");
                for (int j = 0; j < n; j++)
                    if (!seenTrans[i, j])
                        throw new FormatException($"Missing transition {i + 1}->{j + 1}.");
                for (int k = 0; k < m; k++)
                    if (!seenPresent[i, k] || !seenAbsent[i, k])
                        throw new FormatException($"Missing emission of state {i + 1}, mark {k}.");
            }

            for (int k = 0; k < m; k++)
                if (marks[k] == null)
                    throw new FormatException($"Missing name of mark {k}.");

            var names = new string[n];
            for (int i = 0; i < n; i++)
                names[i] = stateNames != null ? stateNames[i] : "E" + (i + 1).ToString(CultureInfo.InvariantCulture);
            return new ChromHmmModel(initial, trans, present, absent, marks!, names);

            static int State(string token, int n)
            {
                if (!int.TryParse(token, NumberStyles.None, CultureInfo.InvariantCulture, out int s) || s < 1 || s > n)
                    throw new FormatException($"Invalid state index '{token}'.");
                return s - 1;
            }

            static double Prob(string token)
            {
                if (!double.TryParse(token, NumberStyles.Float, CultureInfo.InvariantCulture, out double p) || p < 0 || p > 1)
                    throw new FormatException($"Invalid probability '{token}'.");
                return p;
            }
        }

        /// <summary>
        /// Stationary distribution π = πT of the transition matrix (power iteration from the uniform distribution to
        /// max |Δπ| &lt; 1e-15): the state occupancy implied by the model, used as the context-free prior of a single locus.
        /// </summary>
        public IReadOnlyList<double> StationaryDistribution()
        {
            if (_stationary != null)
                return _stationary;
            int n = StateCount;
            var pi = new double[n];
            Array.Fill(pi, 1.0 / n);
            var next = new double[n];
            for (int iter = 0; iter < 1_000_000; iter++)
            {
                Array.Clear(next);
                for (int i = 0; i < n; i++)
                    for (int j = 0; j < n; j++)
                        next[j] += pi[i] * _transition[i, j];
                double sum = next.Sum();
                double delta = 0;
                for (int j = 0; j < n; j++)
                {
                    next[j] /= sum;
                    delta = Math.Max(delta, Math.Abs(next[j] - pi[j]));
                }
                (pi, next) = (next, pi);
                if (delta < 1e-15)
                    break;
            }

            return _stationary = pi;
        }

        private double LogEmission(int state, IReadOnlyList<int> obs)
        {
            double lp = 0;
            for (int k = 0; k < _markNames.Length; k++)
            {
                int o = obs[k];
                if (o == 1) lp += Math.Log(_emissionPresent[state, k]);
                else if (o == 0) lp += Math.Log(_emissionAbsent[state, k]);
                else if (o != MissingObservation)
                    throw new ArgumentOutOfRangeException(nameof(obs), o, "An observation must be 0, 1 or 2 (missing).");
            }

            return lp;
        }

        private void CheckBins(IReadOnlyList<IReadOnlyList<int>> bins)
        {
            ArgumentNullException.ThrowIfNull(bins);
            foreach (var b in bins)
            {
                if (b == null || b.Count != _markNames.Length)
                    throw new ArgumentException($"Every bin must hold exactly {_markNames.Length} mark observations ({string.Join(",", _markNames)}).", nameof(bins));
            }
        }

        /// <summary>
        /// The most probable state of one locus without genomic context: the arg max (lowest index on ties) of
        /// <see cref="LocusPosterior"/> and its posterior probability.
        /// </summary>
        /// <param name="observation">One 0/1/2 observation per mark, in <see cref="MarkNames"/> order.</param>
        /// <param name="prior">The context-free state prior (default: <see cref="ChromHmmPrior.Stationary"/>).</param>
        public (int StateIndex, double Posterior) DecodeLocus(
            IReadOnlyList<int> observation, ChromHmmPrior prior = ChromHmmPrior.Stationary)
        {
            double[] post = LocusPosterior(observation, prior);
            int best = 0;
            for (int s = 1; s < post.Length; s++)
                if (post[s] > post[best]) best = s;
            return (best, post[best]);
        }

        /// <summary>
        /// Posterior probability of every state at one locus without genomic context: P(s | x) ∝ prior(s) · Π_k P(x_k | s)
        /// (the length-1 case of the ChromHMM forward-backward posterior with the chosen prior).
        /// </summary>
        /// <param name="observation">One 0/1/2 observation per mark, in <see cref="MarkNames"/> order.</param>
        /// <param name="prior">The context-free state prior (default: <see cref="ChromHmmPrior.Stationary"/>).</param>
        public double[] LocusPosterior(IReadOnlyList<int> observation, ChromHmmPrior prior = ChromHmmPrior.Stationary)
        {
            ArgumentNullException.ThrowIfNull(observation);
            if (observation.Count != _markNames.Length)
                throw new ArgumentException($"Exactly {_markNames.Length} mark observations are required.", nameof(observation));
            int n = StateCount;
            var log = new double[n];
            IReadOnlyList<double>? st = prior == ChromHmmPrior.Stationary ? StationaryDistribution() : null;
            for (int s = 0; s < n; s++)
            {
                double pr = prior switch
                {
                    ChromHmmPrior.Stationary => st![s],
                    ChromHmmPrior.Initial => _initial[s],
                    ChromHmmPrior.Uniform => 1.0 / n,
                    _ => throw new ArgumentOutOfRangeException(nameof(prior))
                };
                log[s] = (pr > 0 ? Math.Log(pr) : double.NegativeInfinity) + LogEmission(s, observation);
            }

            double max = log.Max();
            double sum = 0;
            var post = new double[n];
            for (int s = 0; s < n; s++)
            {
                post[s] = Math.Exp(log[s] - max);
                sum += post[s];
            }

            for (int s = 0; s < n; s++)
                post[s] /= sum;
            return post;
        }

        /// <summary>
        /// Posterior state probabilities P(state_t = s | all bins) by the scaled forward-backward algorithm with the jar's default
        /// numerics (ChromHMM <c>MakeSegmentation -printposterior</c> without <c>-many</c>/<c>-scalebeta</c>; see
        /// <see cref="Posterior(IReadOnlyList{IReadOnlyList{int}}, bool, bool)"/> for the switches).
        /// </summary>
        /// <param name="bins">One row per bin; each row one 0/1/2 observation per mark in <see cref="MarkNames"/> order.</param>
        /// <returns><c>result[t][s]</c>; each row sums to 1.</returns>
        public double[][] Posterior(IReadOnlyList<IReadOnlyList<int>> bins)
            => Posterior(bins, scaleEmissions: false, scaleBeta: false);

        /// <summary>
        /// The posterior state probabilities of ChromHMM's <c>MakeSegmentation</c> / <c>EvalSubset</c> engine with its numerical
        /// switches: <c>-many</c> (<paramref name="scaleEmissions"/>) rescales the emission products mark by mark and the backward
        /// emission terms by their maximum (ChromHMM manual: "slower, but more numerically stable", relevant with several hundred
        /// marks); <c>-scalebeta</c> (<paramref name="scaleBeta"/>) normalises the backward variables by their sum and floors alpha and beta at 1e-300
        /// (prevents numerical overflow in specialised settings). Without either the emission products are used directly
        /// (floored at 1e-300 when no state reaches it) — the jar's default path, which can underflow with very many marks.
        /// </summary>
        /// <param name="bins">One row per bin; each row one 0/1/2 observation per mark in <see cref="MarkNames"/> order.</param>
        /// <param name="scaleEmissions">The jar's <c>-many</c>.</param>
        /// <param name="scaleBeta">The jar's <c>-scalebeta</c>.</param>
        /// <returns><c>result[t][s]</c>; each row sums to 1 (up to the jar's own degenerate rows when all products vanish).</returns>
        public double[][] Posterior(IReadOnlyList<IReadOnlyList<int>> bins, bool scaleEmissions, bool scaleBeta)
            => Posterior(bins, scaleEmissions, scaleBeta, null);

        /// <summary>
        /// <see cref="Posterior(IReadOnlyList{IReadOnlyList{int}}, bool, bool)"/> with an optional table of the emission rows of
        /// mark combinations already seen (ChromHMM stores one row per distinct combination of the whole data set; with
        /// <c>-lowmem</c> only the combinations of the current sequence are kept). The row of a combination is a pure function of
        /// the combination, so sharing the table does not change any result.
        /// </summary>
        internal double[][] Posterior(
            IReadOnlyList<IReadOnlyList<int>> bins, bool scaleEmissions, bool scaleBeta, Dictionary<string, (double[] Row, double Log)>? rows)
        {
            CheckBins(bins);
            int n = StateCount, len = bins.Count;
            var post = new double[len][];
            if (len == 0)
                return post;
            rows ??= [];
            var order = new int[len];
            var index = new Dictionary<string, int>(StringComparer.Ordinal);
            var emit = new List<double[]>();
            var emitLog = new List<double>();
            for (int t = 0; t < len; t++)
            {
                string key = Combination(bins[t]);
                if (!index.TryGetValue(key, out int slot))
                {
                    if (!rows.TryGetValue(key, out var entry))
                    {
                        double[] row = new double[n];
                        entry = (row, EpigeneticsAnalyzer.EmissionRow(bins[t].ToArray(), Emission, scaleEmissions, row));
                        rows[key] = entry;
                    }

                    slot = emit.Count;
                    index[key] = slot;
                    emit.Add(entry.Row);
                    emitLog.Add(entry.Log);
                }

                order[t] = slot;
            }

            EpigeneticsAnalyzer.ScaledForwardBackward(_initial, _transition, order, emit.ToArray(), emitLog.ToArray(),
                new double[len, n], new double[len], scaleBeta, scaleEmissions, (t, gamma) => post[t] = (double[])gamma.Clone(), xiSum: null);
            return post;
        }

        private double[,,]? _emissionTable;

        /// <summary>P(value | state, mark) as <c>[state, mark, 0 = absent / 1 = present]</c>.</summary>
        private double[,,] Emission
        {
            get
            {
                if (_emissionTable != null) return _emissionTable;
                var table = new double[StateCount, _markNames.Length, 2];
                for (int s = 0; s < StateCount; s++)
                    for (int m = 0; m < _markNames.Length; m++)
                    {
                        table[s, m, 0] = _emissionAbsent[s, m];
                        table[s, m, 1] = _emissionPresent[s, m];
                    }

                return _emissionTable = table;
            }
        }

        private static string Combination(IReadOnlyList<int> obs)
        {
            var chars = new char[obs.Count];
            for (int k = 0; k < chars.Length; k++)
            {
                int o = obs[k];
                if (o is < 0 or > MissingObservation)
                    throw new ArgumentOutOfRangeException(nameof(obs), o, "An observation must be 0, 1 or 2 (missing).");
                chars[k] = (char)('0' + o);
            }

            return new string(chars);
        }

        /// <summary>
        /// ChromHMM's chromatin-state assignment: every bin takes the state with the maximal posterior probability
        /// (<see cref="Posterior"/>), exactly as <c>MakeSegmentation</c> writes <c>*_statebyline.txt</c>/<c>*_segments.bed</c>
        /// (Ernst &amp; Kellis 2012; ties go to the lowest state index).
        /// </summary>
        /// <param name="bins">One row per bin; each row one 0/1/2 observation per mark in <see cref="MarkNames"/> order.</param>
        /// <returns>The 0-based state of every bin.</returns>
        public int[] DecodeStates(IReadOnlyList<IReadOnlyList<int>> bins)
            => DecodeStates(bins, scaleEmissions: false, scaleBeta: false);

        /// <summary>
        /// <see cref="DecodeStates(IReadOnlyList{IReadOnlyList{int}})"/> with the jar's numerical switches of
        /// <c>MakeSegmentation</c>: <c>-many</c> (<paramref name="scaleEmissions"/>) and <c>-scalebeta</c> (<paramref name="scaleBeta"/>),
        /// see <see cref="Posterior(IReadOnlyList{IReadOnlyList{int}}, bool, bool)"/>. Without both the jar's default path is used,
        /// which differs from <c>-many</c> only when the emission products underflow (hundreds of marks).
        /// </summary>
        public int[] DecodeStates(IReadOnlyList<IReadOnlyList<int>> bins, bool scaleEmissions, bool scaleBeta)
        {
            double[][] post = Posterior(bins, scaleEmissions, scaleBeta);
            var states = new int[post.Length];
            for (int t = 0; t < post.Length; t++)
            {
                int best = 0;
                for (int s = 1; s < post[t].Length; s++)
                    if (post[t][s] > post[t][best]) best = s;
                states[t] = best;
            }

            return states;
        }
    }

    /// <summary>A run of consecutive bins assigned to one chromatin state (ChromHMM <c>*_segments.bed</c> row).</summary>
    /// <param name="Start">0-based start (bp).</param>
    /// <param name="End">Exclusive end (bp).</param>
    /// <param name="StateIndex">0-based state index in the model.</param>
    /// <param name="StateName">State name (model mnemonic).</param>
    public readonly record struct ChromatinSegment(int Start, int End, int StateIndex, string StateName);

    /// <summary>
    /// Segments a chromosome into chromatin states as ChromHMM's <c>MakeSegmentation</c> does: each bin takes its
    /// maximum-posterior state (<see cref="ChromHmmModel.DecodeStates"/>), consecutive equal states merged into segments.
    /// </summary>
    /// <param name="model">The ChromHMM model (e.g. <see cref="ChromHmmModel.Roadmap18CoreK27ac"/>).</param>
    /// <param name="bins">Binarized marks per bin (0/1/2) in <see cref="ChromHmmModel.MarkNames"/> order.</param>
    /// <param name="binSize">Bin size in bp (ChromHMM default 200).</param>
    public static IReadOnlyList<ChromatinSegment> SegmentChromatinStates(
        ChromHmmModel model, IReadOnlyList<IReadOnlyList<int>> bins, int binSize = 200)
        => SegmentChromatinStates(model, bins, binSize, scaleEmissions: false, scaleBeta: false);

    /// <summary>
    /// <see cref="SegmentChromatinStates(ChromHmmModel, IReadOnlyList{IReadOnlyList{int}}, int)"/> with the jar's numerical
    /// switches of <c>MakeSegmentation</c> (<c>-many</c>, <c>-scalebeta</c>; see
    /// <see cref="ChromHmmModel.DecodeStates(IReadOnlyList{IReadOnlyList{int}}, bool, bool)"/>).
    /// </summary>
    /// <param name="model">The ChromHMM model.</param>
    /// <param name="bins">Binarized marks per bin (0/1/2) in <see cref="ChromHmmModel.MarkNames"/> order.</param>
    /// <param name="binSize">Bin size in bp (ChromHMM default 200).</param>
    /// <param name="scaleEmissions">The jar's <c>-many</c>.</param>
    /// <param name="scaleBeta">The jar's <c>-scalebeta</c>.</param>
    public static IReadOnlyList<ChromatinSegment> SegmentChromatinStates(
        ChromHmmModel model, IReadOnlyList<IReadOnlyList<int>> bins, int binSize, bool scaleEmissions, bool scaleBeta)
    {
        ArgumentNullException.ThrowIfNull(model);
        ArgumentOutOfRangeException.ThrowIfLessThan(binSize, 1);
        int[] path = model.DecodeStates(bins, scaleEmissions, scaleBeta);
        var segments = new List<ChromatinSegment>();
        int start = 0;
        for (int i = 1; i <= path.Length; i++)
        {
            if (i < path.Length && path[i] == path[start])
                continue;
            segments.Add(new ChromatinSegment(start * binSize, i * binSize, path[start], model.StateNames[path[start]]));
            start = i;
        }

        return segments;
    }

    #endregion

    #region Roadmap single-locus state

    /// <summary>
    /// The Roadmap Epigenomics 18-state call for one locus.
    /// </summary>
    /// <param name="StateIndex">0-based state in <see cref="ChromHmmModel.Roadmap18CoreK27ac"/>.</param>
    /// <param name="Mnemonic">Roadmap mnemonic (TssA, TssFlnk, ..., Quies).</param>
    /// <param name="Posterior">Posterior probability of that state at the locus.</param>
    /// <param name="State">The Roadmap state collapsed to the nine-class <see cref="ChromatinState"/> summary.</param>
    public readonly record struct RoadmapStateCall(int StateIndex, string Mnemonic, double Posterior, ChromatinState State);

    /// <summary>
    /// Collapses a Roadmap 18-state mnemonic to <see cref="ChromatinState"/>: TssA/TssFlnk/TssFlnkU/TssFlnkD → ActivePromoter;
    /// Tx/TxWk → Transcribed; EnhG1/EnhG2/EnhA1/EnhA2 → ActiveEnhancer; EnhWk → WeakEnhancer; ZNF/Rpts → ZnfRepeats;
    /// Het → Heterochromatin; TssBiv → BivalentPromoter; EnhBiv → BivalentEnhancer; ReprPC/ReprPCWk → Repressed;
    /// Quies → LowSignal.
    /// </summary>
    /// <remarks>
    /// <b>An API-level summary, not a result of the model</b> (audit R3-A7.3): the Roadmap release publishes per state only the
    /// number, mnemonic, description and colour (<c>labelmap_/colormap_18_core_K27ac.tab</c>; the colour families, e.g. one
    /// OrangeRed for TssFlnk/TssFlnkU/TssFlnkD and one Orange for EnhA1/EnhA2, are the only grouping it carries) and no
    /// nine-class grouping, so the table cannot be derived from the release files. Use <see cref="RoadmapStateCall.Mnemonic"/>
    /// when the published 18 states are needed.
    /// </remarks>
    /// <exception cref="ArgumentException">The mnemonic is not an 18-state mnemonic.</exception>
    public static ChromatinState CollapseRoadmap18Mnemonic(string mnemonic)
    {
        ArgumentNullException.ThrowIfNull(mnemonic);
        return mnemonic switch
        {
            "TssA" or "TssFlnk" or "TssFlnkU" or "TssFlnkD" => ChromatinState.ActivePromoter,
            "Tx" or "TxWk" => ChromatinState.Transcribed,
            "EnhG1" or "EnhG2" or "EnhA1" or "EnhA2" => ChromatinState.ActiveEnhancer,
            "EnhWk" => ChromatinState.WeakEnhancer,
            "ZNF/Rpts" => ChromatinState.ZnfRepeats,
            "Het" => ChromatinState.Heterochromatin,
            "TssBiv" => ChromatinState.BivalentPromoter,
            "EnhBiv" => ChromatinState.BivalentEnhancer,
            "ReprPC" or "ReprPCWk" => ChromatinState.Repressed,
            "Quies" => ChromatinState.LowSignal,
            _ => throw new ArgumentException($"'{mnemonic}' is not a Roadmap 18-state mnemonic.", nameof(mnemonic))
        };
    }

    /// <summary>
    /// Collapses a Roadmap 15-state mnemonic (<see cref="ChromHmmModel.Roadmap15CoreMarks"/>) to <see cref="ChromatinState"/>:
    /// TssA/TssAFlnk → ActivePromoter; TxFlnk/Tx/TxWk → Transcribed; EnhG/Enh → WeakEnhancer (the 15-state model has no H3K27ac,
    /// so an enhancer cannot be called active); ZNF/Rpts → ZnfRepeats; Het → Heterochromatin; TssBiv/BivFlnk → BivalentPromoter;
    /// EnhBiv → BivalentEnhancer; ReprPC/ReprPCWk → Repressed; Quies → LowSignal.
    /// </summary>
    /// <remarks>
    /// <b>An API-level summary, not a result of the model</b> (audit R3-A7.3): <c>labelmap_15_coreMarks.tab</c> publishes only the
    /// mnemonic, description and colour of each state, no grouping into these nine classes (BivFlnk, "flanking bivalent TSS/Enh", is
    /// assigned to BivalentPromoter by this library; EnhG "genic enhancers" and Enh "enhancers" both to WeakEnhancer because the model has
    /// no H3K27ac). Use <see cref="RoadmapStateCall.Mnemonic"/> when the published 15 states are needed.
    /// </remarks>
    /// <exception cref="ArgumentException">The mnemonic is not a Roadmap 15-state mnemonic.</exception>
    public static ChromatinState CollapseRoadmap15Mnemonic(string mnemonic)
    {
        ArgumentNullException.ThrowIfNull(mnemonic);
        return mnemonic switch
        {
            "TssA" or "TssAFlnk" => ChromatinState.ActivePromoter,
            "TxFlnk" or "Tx" or "TxWk" => ChromatinState.Transcribed,
            "EnhG" or "Enh" => ChromatinState.WeakEnhancer,
            "ZNF/Rpts" => ChromatinState.ZnfRepeats,
            "Het" => ChromatinState.Heterochromatin,
            "TssBiv" or "BivFlnk" => ChromatinState.BivalentPromoter,
            "EnhBiv" => ChromatinState.BivalentEnhancer,
            "ReprPC" or "ReprPCWk" => ChromatinState.Repressed,
            "Quies" => ChromatinState.LowSignal,
            _ => throw new ArgumentException($"'{mnemonic}' is not a Roadmap 15-state mnemonic.", nameof(mnemonic))
        };
    }

    /// <summary>
    /// Predicts the Roadmap Epigenomics 18-state chromatin state at one locus from six histone-mark signals by Bayesian
    /// decoding with the <b>published ChromHMM model</b> (<see cref="ChromHmmModel.Roadmap18CoreK27ac"/>): marks are binarized
    /// at <paramref name="presenceThreshold"/>, then the state maximizing prior(s)·Π P(mark | s) is returned with its posterior.
    /// </summary>
    /// <remarks>
    /// This is the context-free (length-1) case of ChromHMM decoding and the default of <see cref="PredictChromatinState"/>;
    /// ChromHMM proper decodes whole chromosomes with the transition matrix (<see cref="SegmentChromatinStates"/>).
    /// </remarks>
    public static RoadmapStateCall PredictRoadmapChromatinState(
        double h3k4me3, double h3k4me1, double h3k27ac, double h3k36me3, double h3k27me3, double h3k9me3,
        double presenceThreshold, ChromHmmPrior prior = ChromHmmPrior.Stationary)
        => PredictRoadmapLocus(ChromHmmModel.Roadmap18CoreK27ac, CollapseRoadmap18Mnemonic,
            h3k4me3, h3k4me1, h3k27ac, h3k36me3, h3k27me3, h3k9me3, presenceThreshold, prior);

    /// <summary>
    /// The single-locus decoder of <see cref="PredictRoadmapChromatinState"/> for the Roadmap <b>15-state core-marks</b> model
    /// (<see cref="ChromHmmModel.Roadmap15CoreMarks"/>: H3K4me3, H3K4me1, H3K36me3, H3K27me3, H3K9me3; no H3K27ac).
    /// <see cref="RoadmapStateCall.StateIndex"/> and <see cref="RoadmapStateCall.Mnemonic"/> refer to the 15-state model;
    /// <see cref="RoadmapStateCall.State"/> is <see cref="CollapseRoadmap15Mnemonic"/>.
    /// </summary>
    public static RoadmapStateCall PredictRoadmap15ChromatinState(
        double h3k4me3, double h3k4me1, double h3k36me3, double h3k27me3, double h3k9me3,
        double presenceThreshold, ChromHmmPrior prior = ChromHmmPrior.Stationary)
        => PredictRoadmapLocus(ChromHmmModel.Roadmap15CoreMarks, CollapseRoadmap15Mnemonic,
            h3k4me3, h3k4me1, double.NaN, h3k36me3, h3k27me3, h3k9me3, presenceThreshold, prior);

    private static RoadmapStateCall PredictRoadmapLocus(
        ChromHmmModel model, Func<string, ChromatinState> collapse,
        double h3k4me3, double h3k4me1, double h3k27ac, double h3k36me3, double h3k27me3, double h3k9me3,
        double presenceThreshold, ChromHmmPrior prior)
    {
        ArgumentGuard.ThrowIfNotFinite(presenceThreshold);
        var signal = new Dictionary<string, double>(StringComparer.Ordinal)
        {
            ["H3K4me3"] = h3k4me3, ["H3K4me1"] = h3k4me1, ["H3K27ac"] = h3k27ac,
            ["H3K36me3"] = h3k36me3, ["H3K27me3"] = h3k27me3, ["H3K9me3"] = h3k9me3
        };
        var obs = new int[model.MarkNames.Count];
        for (int k = 0; k < obs.Length; k++)
            obs[k] = signal[model.MarkNames[k]] >= presenceThreshold ? 1 : 0;
        var (best, posterior) = model.DecodeLocus(obs, prior);
        string name = model.StateNames[best];
        return new RoadmapStateCall(best, name, posterior, collapse(name));
    }

    #endregion

    #region ChromHMM binarization

    /// <summary>
    /// Binarizes per-bin read counts of one mark with ChromHMM's Poisson-background model (<c>BinarizeSignal</c> /
    /// <c>BinarizeBed</c>; Ernst &amp; Kellis 2012, ChromHMM manual): a bin is present (1) when its count reaches the largest
    /// integer t whose upper tail P(X ≥ t) is still ≥ <paramref name="poissonThreshold"/>, X ~ Poisson(λ), λ the global mean
    /// count per bin (or, with a control, that mean scaled by the local control enrichment).
    /// </summary>
    /// <param name="counts">Read count per bin; <c>-1</c> marks a missing bin (output 2, excluded from the global mean).</param>
    /// <param name="control">Optional control counts per bin (same length): λ_i = mean(counts) · s_i / mean(s), with
    /// s_i = Σ_{k=i−w..i+w} (control_k + pseudocount) / (2w+1) (bins beyond the chromosome ends contribute 0; reproduces
    /// ChromHMM.jar v1.28 exactly) and mean(s) the average of s_i over all bins.</param>
    /// <param name="poissonThreshold">Tail probability of the Poisson threshold (ChromHMM <c>-p</c>, default 0.0001).</param>
    /// <param name="strictThreshold">ChromHMM <c>-strictthresh</c>: require the tail probability P(X ≥ count) to be strictly
    /// below <paramref name="poissonThreshold"/> (one count higher).</param>
    /// <param name="pseudocountControl">ChromHMM <c>-u</c> (default 1): integer added to every control bin.</param>
    /// <param name="flankWidthControl">ChromHMM <c>-w</c> (default 5): half-width of the control smoothing window.</param>
    /// <param name="foldThreshold">ChromHMM <c>-f</c> (default 0 = off): additionally require count ≥ fold · λ.</param>
    /// <param name="signalThreshold">ChromHMM <c>-g</c> (default 0 = off): additionally require count ≥ this value.</param>
    /// <returns>0/1 per bin, 2 for a missing bin.</returns>
    public static int[] BinarizeReadCounts(
        IReadOnlyList<int> counts,
        IReadOnlyList<int>? control = null,
        double poissonThreshold = 0.0001,
        bool strictThreshold = false,
        int pseudocountControl = 1,
        int flankWidthControl = 5,
        double foldThreshold = 0,
        double signalThreshold = 0)
    {
        ArgumentNullException.ThrowIfNull(counts);
        if (!(poissonThreshold > 0 && poissonThreshold < 1))
            throw new ArgumentOutOfRangeException(nameof(poissonThreshold), poissonThreshold, "The Poisson tail probability must lie in (0, 1).");
        ArgumentOutOfRangeException.ThrowIfLessThan(pseudocountControl, 0);
        ArgumentOutOfRangeException.ThrowIfLessThan(flankWidthControl, 0);
        if (!(foldThreshold >= 0 && double.IsFinite(foldThreshold)) || !(signalThreshold >= 0 && double.IsFinite(signalThreshold)))
            throw new ArgumentOutOfRangeException(nameof(foldThreshold), "Fold and signal thresholds must be non-negative.");
        if (control != null && control.Count != counts.Count)
            throw new ArgumentException("The control track must have one count per bin.", nameof(control));

        int n = counts.Count;
        var result = new int[n];
        double sum = 0;
        int present = 0;
        for (int i = 0; i < n; i++)
        {
            if (counts[i] < -1)
                throw new ArgumentOutOfRangeException(nameof(counts), counts[i], "A count must be >= 0, or -1 for a missing bin.");
            if (counts[i] >= 0) { sum += counts[i]; present++; }
        }

        double mean = present > 0 ? sum / present : 0;
        double[]? localEnrichment = null;
        if (control != null)
        {
            var c = new double[n];
            for (int i = 0; i < n; i++)
            {
                if (control[i] < 0)
                    throw new ArgumentOutOfRangeException(nameof(control), control[i], "A control count must be >= 0.");
                c[i] = control[i] + pseudocountControl;
            }

            var prefix = new double[n + 1];
            for (int i = 0; i < n; i++) prefix[i + 1] = prefix[i] + c[i];
            var smooth = new double[n];
            double smoothTotal = 0;
            for (int i = 0; i < n; i++)
            {
                int lo = Math.Max(0, i - flankWidthControl), hi = Math.Min(n - 1, i + flankWidthControl);
                smooth[i] = (prefix[hi + 1] - prefix[lo]) / (2 * flankWidthControl + 1);   // fixed denominator: bins beyond the ends count 0
                smoothTotal += smooth[i];
            }

            double globalMean = smoothTotal / n;
            localEnrichment = new double[n];
            for (int i = 0; i < n; i++)
                localEnrichment[i] = globalMean > 0 ? smooth[i] / globalMean : 1;
        }

        for (int i = 0; i < n; i++)
        {
            if (counts[i] < 0) { result[i] = ChromHmmModel.MissingObservation; continue; }
            double lambda = localEnrichment == null ? mean : mean * localEnrichment[i];
            // ChromHMM never calls a bin with no reads present, however small the Poisson mean (all-zero mark, tiny lambda).
            int threshold = Math.Max(1, PoissonPresenceCount(lambda, poissonThreshold, strictThreshold));
            bool call = counts[i] >= threshold;
            if (call && foldThreshold > 0)
                call = counts[i] >= foldThreshold * lambda;
            if (call && signalThreshold > 0)
                call = counts[i] >= signalThreshold;
            result[i] = call ? 1 : 0;
        }

        return result;
    }

    /// <summary>Smallest count called present: the largest t with P(X ≥ t) ≥ p (+1 when strict), X ~ Poisson(λ).</summary>
    private static int PoissonPresenceCount(double lambda, double p, bool strict)
    {
        // P(X >= t) = P(t, lambda) (regularised lower incomplete gamma) for t >= 1; P(X >= 0) = 1 >= p always.
        int t = 0;
        int step = 1;
        while (UpperTail(t + step, lambda) >= p)
        {
            t += step;
            step *= 2;
        }

        while (step > 1)
        {
            step /= 2;
            if (UpperTail(t + step, lambda) >= p)
                t += step;
        }

        return strict ? t + 1 : t;

        static double UpperTail(int k, double lambda) => lambda <= 0 ? 0 : StatisticsHelper.RegularizedGammaP(k, lambda);
    }

    #endregion
}
