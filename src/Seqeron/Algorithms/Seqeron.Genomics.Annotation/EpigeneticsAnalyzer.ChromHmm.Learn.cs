using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Annotation;

/// <summary>
/// ChromHMM <c>LearnModel</c> (Ernst &amp; Kellis 2012, Nat Methods 9:215-216): Baum-Welch training of the multivariate-Bernoulli
/// HMM with the ChromHMM v1.28 initialisations, incremental and standard EM, transition elimination and state ordering
/// (EPIGEN-CHROM-001). Behaviour and defaults follow the reference implementation and are checked numerically against
/// <c>ChromHMM.jar</c> v1.28.
/// </summary>
public static partial class EpigeneticsAnalyzer
{
    #region ChromHMM LearnModel

    /// <summary>ChromHMM <c>LearnModel -init</c>: how the parameters are initialised.</summary>
    public enum ChromHmmInitialization
    {
        /// <summary>The deterministic information-gain state splitting of Ernst &amp; Kellis (ChromHMM default).</summary>
        Information,

        /// <summary>Uniform random parameters from <c>java.util.Random(seed)</c>, row-normalised.</summary>
        Random,

        /// <summary>A given model, smoothed towards uniform (ChromHMM <c>-init load -m model</c>).</summary>
        Load
    }

    /// <summary>How the states of a model are ordered (ChromHMM <c>-stateordering</c> / <c>-holdroworder</c>).</summary>
    public enum ChromHmmStateOrdering
    {
        /// <summary>Greedy nearest-neighbour ordering on the distance sqrt(1 - r) of the emission vectors (ChromHMM default).</summary>
        Emission,

        /// <summary>Greedy nearest-neighbour ordering on the distance 2 - (a_ij + a_ji).</summary>
        Transition,

        /// <summary>The training order (ChromHMM <c>-holdroworder</c>).</summary>
        Fixed
    }

    /// <summary>Options of <see cref="LearnChromHmmModel"/>; the defaults are those of ChromHMM v1.28 <c>LearnModel</c>.</summary>
    public sealed record ChromHmmLearnOptions
    {
        /// <summary><c>-init</c>.</summary>
        public ChromHmmInitialization Initialization { get; init; } = ChromHmmInitialization.Information;

        /// <summary><c>-s</c>: seed of the chromosome-order shuffle (and of the random initialisation / sampling).</summary>
        public int Seed { get; init; } = 999;

        /// <summary><c>-r</c>: maximum number of passes over the data (at least 1).</summary>
        public int MaxIterations { get; init; } = 200;

        /// <summary><c>-d</c>: stop when the log-likelihood gain of a pass is below this; negative disables the test.</summary>
        public double ConvergenceDifference { get; init; } = 0.001;

        /// <summary><c>-h</c>: smoothing of the information initialisation.</summary>
        public double InformationSmoothing { get; init; } = 0.02;

        /// <summary>The model to start from when <see cref="Initialization"/> is <see cref="ChromHmmInitialization.Load"/> (<c>-m</c>).</summary>
        public ChromHmmModel? InitialModel { get; init; }

        /// <summary><c>-e</c>: emission smoothing of a loaded model.</summary>
        public double LoadSmoothEmission { get; init; } = 0.02;

        /// <summary><c>-t</c>: transition smoothing of a loaded model.</summary>
        public double LoadSmoothTransition { get; init; } = 0.5;

        /// <summary>
        /// <c>-p</c>: standard Baum-Welch (one M-step per pass). ChromHMM's default is the incremental EM (an M-step after every
        /// sequence from the second pass on), which is also the default here.
        /// </summary>
        public bool StandardEm { get; init; }

        /// <summary><c>-n</c>: number of sequences sampled for the information initialisation and for each standard-EM pass (0 = all).</summary>
        public int SequencesPerIteration { get; init; }

        /// <summary><c>-z</c>: a transition (i ≠ j) falling below 10^-z is eliminated.</summary>
        public int ZeroTransitionPower { get; init; } = 8;

        /// <summary><c>-pseudo</c>: add one pseudocount to the initial, transition and emission counts.</summary>
        public bool Pseudocounts { get; init; }

        /// <summary><c>-nopseudolast</c> (with <see cref="Pseudocounts"/>): no pseudocount for the initial probabilities and the last mark.</summary>
        public bool NoPseudocountForLastMark { get; init; }

        /// <summary><c>-many</c>: rescale the emission products mark by mark (needed with very many marks).</summary>
        public bool ScaleEmissions { get; init; }

        /// <summary><c>-scalebeta</c>: normalise the backward variables and floor alpha/beta at 1e-300.</summary>
        public bool ScaleBeta { get; init; }

        /// <summary><c>-stateordering</c> / <c>-holdroworder</c>: order of the states of the learned model.</summary>
        public ChromHmmStateOrdering StateOrdering { get; init; } = ChromHmmStateOrdering.Emission;
    }

    /// <summary>The result of <see cref="LearnChromHmmModel"/>.</summary>
    /// <param name="Model">The learned model, states in the requested order, marks in input order, states named E1..En.</param>
    /// <param name="LogLikelihood">The estimated log-likelihood of the last pass (ChromHMM's model-file header value).</param>
    /// <param name="Iterations">Number of passes performed.</param>
    /// <param name="LogLikelihoodTrace">The estimated log-likelihood of every pass.</param>
    /// <param name="MarkDisplayOrder">ChromHMM's correlation ordering of the mark columns (the order of <c>emissions_N.txt</c>).</param>
    public sealed record ChromHmmLearnResult(
        ChromHmmModel Model,
        double LogLikelihood,
        int Iterations,
        IReadOnlyList<double> LogLikelihoodTrace,
        IReadOnlyList<int> MarkDisplayOrder);

    private const double ChromHmmEpsilon = 1e-300;

    /// <summary>
    /// Learns a ChromHMM model from binarized marks (ChromHMM <c>LearnModel</c>, Ernst &amp; Kellis 2012).
    /// </summary>
    /// <remarks>
    /// Each sequence is one binary file of ChromHMM (one chromosome of one cell type). ChromHMM sorts those files by name and then
    /// visits them in a seeded random order; pass the sequences in ordinal file-name order to reproduce the jar exactly.
    /// </remarks>
    /// <param name="sequences">Per sequence, per bin, one 0/1/2 (missing) observation per mark.</param>
    /// <param name="markNames">Mark names, in column order.</param>
    /// <param name="numStates">Number of chromatin states (with <see cref="ChromHmmInitialization.Load"/>, that of the loaded model).</param>
    /// <param name="options">Training options; default: ChromHMM v1.28 defaults.</param>
    /// <exception cref="ArgumentException">Empty input, a sequence without bins, or inconsistent marks/observations.</exception>
    /// <exception cref="InvalidOperationException">
    /// The information initialisation cannot support <paramref name="numStates"/> states on these data, or training degenerated
    /// (a state with no expected transitions; ChromHMM would write NaN — use <see cref="ChromHmmLearnOptions.Pseudocounts"/>).
    /// </exception>
    public static ChromHmmLearnResult LearnChromHmmModel(
        IReadOnlyList<IReadOnlyList<IReadOnlyList<int>>> sequences,
        IReadOnlyList<string> markNames,
        int numStates,
        ChromHmmLearnOptions? options = null)
    {
        options ??= new ChromHmmLearnOptions();
        ArgumentNullException.ThrowIfNull(sequences);
        ArgumentNullException.ThrowIfNull(markNames);
        ArgumentOutOfRangeException.ThrowIfLessThan(numStates, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(options.MaxIterations, 1);
        ArgumentOutOfRangeException.ThrowIfNegative(options.SequencesPerIteration);
        ArgumentOutOfRangeException.ThrowIfNegative(options.ZeroTransitionPower);
        ArgumentGuard.ThrowIfNotFinite(options.ConvergenceDifference);
        ThrowIfNotFraction(options.InformationSmoothing, nameof(options.InformationSmoothing));
        ThrowIfNotFraction(options.LoadSmoothEmission, nameof(options.LoadSmoothEmission));
        ThrowIfNotFraction(options.LoadSmoothTransition, nameof(options.LoadSmoothTransition));
        if (sequences.Count == 0)
            throw new ArgumentException("At least one sequence is required.", nameof(sequences));
        if (markNames.Count == 0 || markNames.Any(string.IsNullOrWhiteSpace) || markNames.Any(x => x.Any(char.IsWhiteSpace)))
            throw new ArgumentException("At least one mark name is required; names must not contain white space.", nameof(markNames));

        var random = new JavaRandom(options.Seed);
        var data = ChromHmmTrainingData.Load(sequences, markNames.Count, random);
        ChromHmmParameters p = options.Initialization switch
        {
            ChromHmmInitialization.Information => InformationInitialize(data, numStates, options, random),
            ChromHmmInitialization.Random => RandomInitialize(numStates, markNames.Count, random),
            ChromHmmInitialization.Load => LoadInitialize(numStates, markNames, options),
            _ => throw new ArgumentOutOfRangeException(nameof(options), options.Initialization, "Unknown initialisation.")
        };

        var trace = TrainChromHmm(data, p, options, random);

        if (p.Initial.Any(double.IsNaN) || p.Transition.Cast<double>().Any(double.IsNaN) || p.Emission.Cast<double>().Any(double.IsNaN)
            || !double.IsFinite(trace[^1]))
            throw new InvalidOperationException(
                "Training degenerated to undefined probabilities (a state without expected observations or transitions, or " +
                "numerical underflow). Use fewer states, Pseudocounts, ScaleEmissions or ScaleBeta.");

        var names = new string[numStates];
        for (int s = 0; s < numStates; s++) names[s] = "E" + (s + 1).ToString(CultureInfo.InvariantCulture);
        var present = new double[numStates, markNames.Count];
        var absent = new double[numStates, markNames.Count];
        for (int s = 0; s < numStates; s++)
            for (int m = 0; m < markNames.Count; m++)
            {
                absent[s, m] = p.Emission[s, m, 0];
                present[s, m] = p.Emission[s, m, 1];
            }

        ChromHmmModel unordered = ChromHmmModel.FromMatrices(p.Initial, p.Transition, present, absent, markNames.ToArray(), names);
        ChromHmmModel model = unordered.ReorderStates(unordered.ComputeStateOrder(options.StateOrdering));
        return new ChromHmmLearnResult(model, trace[^1], trace.Count, trace, model.ComputeMarkOrder());

        static void ThrowIfNotFraction(double v, string name)
        {
            if (!(v >= 0 && v <= 1))
                throw new ArgumentOutOfRangeException(name, v, "A smoothing constant must lie in [0, 1].");
        }
    }

    /// <summary><c>java.util.Random</c> (the 48-bit LCG of the Java specification), for seed parity with ChromHMM.</summary>
    private sealed class JavaRandom
    {
        private const long Multiplier = 0x5DEECE66DL;
        private const long Mask = (1L << 48) - 1;
        private long _seed;

        public JavaRandom(long seed) => _seed = (seed ^ Multiplier) & Mask;

        private int Next(int bits)
        {
            _seed = unchecked(_seed * Multiplier + 0xBL) & Mask;
            return unchecked((int)(_seed >> (48 - bits)));
        }

        public double NextDouble() => (((long)Next(26) << 27) + Next(27)) * (1.0 / (1L << 53));

        public int NextInt(int bound)
        {
            int r = Next(31), m = bound - 1;
            if ((bound & m) == 0)
                return (int)((bound * (long)r) >> 31);
            int u = r;
            r = u % bound;
            while (unchecked(u - r + m) < 0)
            {
                u = Next(31);
                r = u % bound;
            }

            return r;
        }
    }

    /// <summary>The sequences as indices into the distinct mark combinations (0/1/2 vectors), in ChromHMM's visiting order.</summary>
    private sealed class ChromHmmTrainingData
    {
        public required int[][] Sequences { get; init; }
        public required int[][] Combinations { get; init; }
        public required int[][] CombinationsOfSequence { get; init; }
        public int MarkCount { get; init; }

        public static ChromHmmTrainingData Load(
            IReadOnlyList<IReadOnlyList<IReadOnlyList<int>>> sequences, int marks, JavaRandom random)
        {
            var keys = new double[sequences.Count];
            for (int i = 0; i < keys.Length; i++) keys[i] = random.NextDouble();
            int[] order = Enumerable.Range(0, keys.Length).OrderBy(i => keys[i]).ToArray();

            var index = new Dictionary<string, int>(StringComparer.Ordinal);
            var combinations = new List<int[]>();
            var result = new int[order.Length][];
            var used = new int[order.Length][];
            var key = new char[marks];
            for (int n = 0; n < order.Length; n++)
            {
                IReadOnlyList<IReadOnlyList<int>> seq = sequences[order[n]];
                if (seq == null || seq.Count == 0)
                    throw new ArgumentException("Every sequence needs at least one bin.", nameof(sequences));
                result[n] = new int[seq.Count];
                var here = new SortedSet<int>();
                for (int t = 0; t < seq.Count; t++)
                {
                    IReadOnlyList<int> bin = seq[t];
                    if (bin == null || bin.Count != marks)
                        throw new ArgumentException($"Every bin must hold exactly {marks} mark observations.", nameof(sequences));
                    for (int m = 0; m < marks; m++)
                    {
                        if (bin[m] is < 0 or > 2)
                            throw new ArgumentOutOfRangeException(nameof(sequences), bin[m], "An observation must be 0, 1 or 2 (missing).");
                        key[m] = (char)('0' + bin[m]);
                    }

                    var k = new string(key);
                    if (!index.TryGetValue(k, out int c))
                    {
                        index[k] = c = combinations.Count;
                        combinations.Add(bin.ToArray());
                    }

                    result[n][t] = c;
                    here.Add(c);
                }

                used[n] = [.. here];
            }

            return new ChromHmmTrainingData
            {
                Sequences = result, Combinations = [.. combinations], CombinationsOfSequence = used, MarkCount = marks
            };
        }
    }

    private sealed class ChromHmmParameters(int states, int marks)
    {
        public double[] Initial { get; } = new double[states];
        public double[,] Transition { get; } = new double[states, states];
        public double[,,] Emission { get; } = new double[states, marks, 2];
        public bool[,] Eliminated { get; } = new bool[states, states];
    }

    /// <summary>Reservoir sample of ChromHMM <c>-n</c>: which sequences (in visiting order) take part.</summary>
    private static bool[] SampleSequences(int count, int wanted, JavaRandom random)
    {
        var include = new bool[count];
        if (wanted < 1)
        {
            Array.Fill(include, true);
            return include;
        }

        int k = Math.Min(wanted, count);
        var samples = new int[k];
        for (int i = 0; i < k; i++) samples[i] = i;
        for (int i = k; i < count; i++)
        {
            if (random.NextDouble() < k / ((double)i + 1))
                samples[random.NextInt(k)] = i;
        }

        foreach (int i in samples) include[i] = true;
        return include;
    }

    private static ChromHmmParameters InformationInitialize(
        ChromHmmTrainingData data, int states, ChromHmmLearnOptions options, JavaRandom random)
    {
        int marks = data.MarkCount;
        var p = new ChromHmmParameters(states, marks);
        bool[] include = SampleSequences(data.Sequences.Length, options.SequencesPerIteration, random);

        // Observations are "mark present in bin t and in bin t+1".
        var index = new Dictionary<string, int>(StringComparer.Ordinal);
        var flags = new List<bool[]>();
        var pairs = new int[data.Sequences.Length][];
        var key = new char[marks];
        for (int n = 0; n < data.Sequences.Length; n++)
        {
            if (!include[n]) continue;
            int[] seq = data.Sequences[n];
            pairs[n] = new int[seq.Length - 1];
            for (int t = 0; t + 1 < seq.Length; t++)
            {
                int[] a = data.Combinations[seq[t]], b = data.Combinations[seq[t + 1]];
                for (int m = 0; m < marks; m++) key[m] = a[m] == 1 && b[m] == 1 ? '1' : '0';
                var k = new string(key);
                if (!index.TryGetValue(k, out int e))
                {
                    index[k] = e = flags.Count;
                    flags.Add(key.Select(c => c == '1').ToArray());
                }

                pairs[n][t] = e;
            }
        }

        var tally = new long[flags.Count];
        long total = 0;
        for (int n = 0; n < pairs.Length; n++)
        {
            if (pairs[n] == null) continue;
            foreach (int e in pairs[n]) tally[e]++;
            total += pairs[n].Length;
        }

        if (total == 0)
            throw new InvalidOperationException("The information initialisation needs at least one sequence of two bins.");

        double smooth = options.InformationSmoothing;
        for (int m = 0; m < marks; m++)
        {
            p.Emission[0, m, 1] = smooth / 2;
            p.Emission[0, m, 0] = 1 - p.Emission[0, m, 1];
        }

        var size = new long[states];
        size[0] = total;
        var assigned = new int[flags.Count];
        var parent = new int[states];
        for (int split = 1; split < states; split++)
        {
            var moving = new long[split, marks];
            for (int e = 0; e < flags.Count; e++)
                for (int m = 0; m < marks; m++)
                    if (flags[e][m]) moving[assigned[e], m] += tally[e];

            double best = 0;
            int bestNode = -1, bestMark = -1;
            for (int node = 0; node < split; node++)
            {
                double full = size[node] / (double)total;
                double fullTerm = full > 0 ? full * Math.Log(full) : 0;
                for (int m = 0; m < marks; m++)
                {
                    double p1 = (size[node] - moving[node, m]) / (double)total;
                    double p2 = moving[node, m] / (double)total;
                    double gain = fullTerm;
                    if (p1 > 0) gain -= p1 * Math.Log(p1);
                    if (p2 > 0) gain -= p2 * Math.Log(p2);
                    if (gain > best) (best, bestNode, bestMark) = (gain, node, m);
                }
            }

            if (bestNode == -1)
                throw new InvalidOperationException(
                    $"On these data the information initialisation can only support {split} states. " +
                    "Check the binarization, or use the Random or Load initialisation.");

            size[split] = moving[bestNode, bestMark];
            size[bestNode] -= size[split];
            parent[split] = bestNode;
            for (int e = 0; e < flags.Count; e++)
                if (assigned[e] == bestNode && flags[e][bestMark]) assigned[e] = split;
        }

        var positive = new long[states, marks];
        for (int e = 0; e < flags.Count; e++)
            for (int m = 0; m < marks; m++)
            {
                if (!flags[e][m]) continue;
                int s = assigned[e];
                do
                {
                    positive[s, m] += tally[e];
                    s = parent[s];
                }
                while (s != 0);
            }

        var subtree = new long[states];
        for (int node = 1; node < states; node++)
        {
            int s = node;
            do
            {
                subtree[s] += size[node];
                s = parent[s];
            }
            while (s != 0);
        }

        for (int s = 1; s < states; s++)
            for (int m = 0; m < marks; m++)
            {
                p.Emission[s, m, 1] = smooth / 2 + (1 - smooth) * (positive[s, m] / (double)subtree[s]);
                p.Emission[s, m, 0] = 1 - p.Emission[s, m, 1];
            }

        var starts = new long[states];
        long valid = 0;
        var transitions = new long[states, states];
        for (int n = 0; n < pairs.Length; n++)
        {
            if (pairs[n] == null || pairs[n].Length == 0) continue;
            int previous = assigned[pairs[n][0]];
            starts[previous]++;
            valid++;
            for (int t = 1; t < pairs[n].Length; t++)
            {
                int next = assigned[pairs[n][t]];
                transitions[previous, next]++;
                previous = next;
            }
        }

        for (int s = 0; s < states; s++)
            p.Initial[s] = smooth / states + (1 - smooth) * starts[s] / valid;
        for (int i = 0; i < states; i++)
        {
            double from = 0;
            for (int j = 0; j < states; j++) from += transitions[i, j];
            for (int j = 0; j < states; j++)
                p.Transition[i, j] = smooth / states + (1 - smooth) * (transitions[i, j] / from);
        }

        return p;
    }

    private static ChromHmmParameters RandomInitialize(int states, int marks, JavaRandom random)
    {
        var p = new ChromHmmParameters(states, marks);
        double sum = 0;
        for (int s = 0; s < states; s++)
        {
            p.Initial[s] = random.NextDouble();
            sum += p.Initial[s];
        }

        for (int s = 0; s < states; s++) p.Initial[s] /= sum;

        for (int i = 0; i < states; i++)
        {
            sum = 0;
            for (int j = 0; j < states; j++)
            {
                p.Transition[i, j] = random.NextDouble();
                sum += p.Transition[i, j];
            }

            for (int j = 0; j < states; j++) p.Transition[i, j] /= sum;
        }

        for (int s = 0; s < states; s++)
            for (int m = 0; m < marks; m++)
            {
                double a = random.NextDouble(), b = random.NextDouble();
                p.Emission[s, m, 0] = a / (a + b);
                p.Emission[s, m, 1] = b / (a + b);
            }

        return p;
    }

    private static ChromHmmParameters LoadInitialize(int states, IReadOnlyList<string> markNames, ChromHmmLearnOptions options)
    {
        ChromHmmModel model = options.InitialModel
            ?? throw new ArgumentException("The Load initialisation needs ChromHmmLearnOptions.InitialModel.", nameof(options));
        if (model.StateCount != states)
            throw new ArgumentException($"The initial model has {model.StateCount} states, not {states}.", nameof(options));
        if (!model.MarkNames.SequenceEqual(markNames, StringComparer.Ordinal))
            throw new ArgumentException("The marks of the initial model differ (name or order) from the data.", nameof(options));

        var p = new ChromHmmParameters(states, markNames.Count);
        double e = options.LoadSmoothEmission, t = options.LoadSmoothTransition;
        for (int i = 0; i < states; i++)
        {
            p.Initial[i] = model.GetInitialProbability(i);
            for (int j = 0; j < states; j++)
            {
                p.Transition[i, j] = t / states + (1 - t) * model.GetTransitionProbability(i, j);
                p.Eliminated[i, j] = p.Transition[i, j] == 0;
            }

            for (int m = 0; m < markNames.Count; m++)
            {
                p.Emission[i, m, 0] = e / 2 + (1 - e) * model.GetAbsentEmissionProbability(i, m);
                p.Emission[i, m, 1] = e / 2 + (1 - e) * model.GetEmissionProbability(i, m);
            }
        }

        return p;
    }

    /// <summary>The expected counts of one sequence.</summary>
    private sealed class ChromHmmStatistics(int states, int marks)
    {
        public readonly double[] Initial = new double[states];
        public readonly double[,] Transition = new double[states, states];
        public readonly double[,,] Emission = new double[states, marks, 2];
    }

    private static List<double> TrainChromHmm(
        ChromHmmTrainingData data, ChromHmmParameters p, ChromHmmLearnOptions options, JavaRandom random)
    {
        int states = p.Initial.Length, marks = data.MarkCount, count = data.Sequences.Length;
        bool standard = options.StandardEm;
        int used = standard && options.SequencesPerIteration > 0 ? Math.Min(options.SequencesPerIteration, count) : count;
        var statistics = new ChromHmmStatistics[used];
        for (int i = 0; i < used; i++) statistics[i] = new ChromHmmStatistics(states, marks);

        int longest = data.Sequences.Max(s => s.Length);
        var alpha = new double[longest, states];
        var scale = new double[longest];
        var emit = new double[data.Combinations.Length][];
        var emitLog = new double[data.Combinations.Length];
        for (int c = 0; c < emit.Length; c++) emit[c] = new double[states];
        var combinationGamma = new double[data.Combinations.Length, states];
        double cutoff = Math.Pow(10, -options.ZeroTransitionPower);

        var trace = new List<double>();
        double previous = double.NegativeInfinity;
        bool converged;
        int iteration = 0;
        do
        {
            iteration++;
            double logLikelihood = 0;
            bool[]? include = standard ? SampleSequences(count, options.SequencesPerIteration, random) : null;
            int slot = 0;
            for (int n = 0; n < count; n++)
            {
                if (include != null && !include[n]) continue;
                logLikelihood += ExpectationStep(data, n, p, options, statistics[slot++],
                    alpha, scale, emit, emitLog, combinationGamma);

                // Incremental EM: after the first pass an M-step follows every sequence.
                if (!standard && (iteration > 1 || n == count - 1))
                    MaximizationStep(p, statistics, options, cutoff);
            }

            if (standard)
                MaximizationStep(p, statistics, options, cutoff);

            trace.Add(logLikelihood);
            double gain = logLikelihood - previous;
            previous = logLikelihood;
            converged = iteration >= options.MaxIterations
                || (gain < options.ConvergenceDifference && options.ConvergenceDifference >= 0);
        }
        while (!converged);

        return trace;
    }

    /// <summary>
    /// The emission row of one mark combination as ChromHMM computes it (<c>LearnModel</c>, <c>MakeSegmentation</c>,
    /// <c>EvalSubset</c>): P(combination | state) as the product over the non-missing marks, floored at 1e-300 for every state when
    /// no state reaches it; with <c>-many</c> (<paramref name="scaleEmissions"/>) the row is rescaled to maximum 1 after every
    /// mark and the log of the removed factors is returned (the row is reset to 1 when it underflows to 0).
    /// </summary>
    /// <param name="obs">0/1/2 per mark.</param>
    /// <param name="emission">P(value | state, mark): <c>[state, mark, 0 = absent / 1 = present]</c>.</param>
    /// <param name="scaleEmissions">The jar's <c>-many</c> procedure.</param>
    /// <param name="e">Receives the row (one entry per state).</param>
    /// <returns>The accumulated log scale (0 without <c>-many</c>).</returns>
    private static double EmissionRow(ReadOnlySpan<int> obs, double[,,] emission, bool scaleEmissions, double[] e)
    {
        int states = e.Length, marks = obs.Length;
        if (scaleEmissions)
        {
            Array.Fill(e, 1.0);
            double log = 0;
            for (int m = 0; m < marks; m++)
            {
                double max = 0;
                for (int s = 0; s < states; s++)
                {
                    if (obs[m] != ChromHmmModel.MissingObservation) e[s] *= emission[s, m, obs[m]];
                    if (e[s] > max) max = e[s];
                }

                if (max <= 0)
                {
                    Array.Fill(e, 1.0);
                    log += Math.Log(ChromHmmEpsilon);
                }
                else
                {
                    for (int s = 0; s < states; s++) e[s] /= max;
                    log += Math.Log(max);
                }
            }

            return log;
        }

        bool allZero = true;
        for (int s = 0; s < states; s++)
        {
            double product = 1;
            for (int m = 0; m < marks; m++)
                if (obs[m] != ChromHmmModel.MissingObservation) product *= emission[s, m, obs[m]];
            e[s] = product;
            if (product >= ChromHmmEpsilon) allZero = false;
        }

        if (allZero) Array.Fill(e, ChromHmmEpsilon);
        return 0;
    }

    /// <summary>Scaled forward-backward of one sequence as ChromHMM computes it; returns the sequence log-likelihood.</summary>
    private static double ExpectationStep(
        ChromHmmTrainingData data, int sequence, ChromHmmParameters p, ChromHmmLearnOptions options, ChromHmmStatistics stats,
        double[,] alpha, double[] scale, double[][] emit, double[] emitLog, double[,] combinationGamma)
    {
        int states = p.Initial.Length, marks = data.MarkCount;
        int[] seq = data.Sequences[sequence];
        int[] combinations = data.CombinationsOfSequence[sequence];
        bool scaleBeta = options.ScaleBeta, scaleEmissions = options.ScaleEmissions;

        foreach (int c in combinations)
        {
            emitLog[c] = EmissionRow(data.Combinations[c], p.Emission, scaleEmissions, emit[c]);
            for (int s = 0; s < states; s++) combinationGamma[c, s] = 0;
        }

        Array.Clear(stats.Transition);
        var gamma0 = new double[states];
        double logLikelihood = ScaledForwardBackward(
            p.Initial, p.Transition, seq, emit, emitLog, alpha, scale, scaleBeta, scaleEmissions,
            (t, g) =>
            {
                for (int s = 0; s < states; s++) combinationGamma[seq[t], s] += g[s];
                if (t == 0) g.CopyTo(gamma0, 0);
            },
            stats.Transition);

        gamma0.CopyTo(stats.Initial, 0);
        Array.Clear(stats.Emission);
        foreach (int c in combinations)
        {
            int[] obs = data.Combinations[c];
            for (int s = 0; s < states; s++)
                for (int m = 0; m < marks; m++)
                    if (obs[m] != ChromHmmModel.MissingObservation)
                        stats.Emission[s, m, obs[m]] += combinationGamma[c, s];
        }

        return logLikelihood;
    }

    /// <summary>
    /// The scaled forward-backward recursion shared by <see cref="ExpectationStep"/> (ChromHMM <c>LearnModel</c>, with the jar's
    /// <c>-scalebeta</c> clamps) and <see cref="ChromHmmModel.Posterior(IReadOnlyList{IReadOnlyList{int}}, bool, bool)"/>
    /// (<c>MakeSegmentation</c> / <c>EvalSubset</c> with their <c>-many</c>/<c>-scalebeta</c> switches): per-position forward scaling, backward pass, and the posterior state probabilities γ_t(s) = α_t(s) β_t(s) / Σ
    /// handed to <paramref name="onGamma"/> for t = L−1 … 0. Returns the sequence log-likelihood. When
    /// <paramref name="xiSum"/> is given the normalised pair posteriors ξ_t(i, j) are added to it.
    /// </summary>
    /// <param name="emit">Emission row of every observation id; <c>seq[t]</c> selects the row of position t.</param>
    private static double ScaledForwardBackward(
        double[] initial, double[,] transition, int[] seq, double[][] emit, double[] emitLog,
        double[,] alpha, double[] scale, bool scaleBeta, bool scaleEmissions,
        Action<int, double[]> onGamma, double[,]? xiSum)
    {
        // Forward.
        int states = initial.Length;
        int length = seq.Length;
        double logLikelihood = 0;
        for (int t = 0; t < length; t++)
        {
            double[] e = emit[seq[t]];
            double total = 0;
            for (int s = 0; s < states; s++)
            {
                double a;
                if (t == 0)
                {
                    a = initial[s];
                }
                else
                {
                    a = 0;
                    for (int i = 0; i < states; i++) a += transition[i, s] * alpha[t - 1, i];
                }

                alpha[t, s] = a * e[s];
                total += alpha[t, s];
            }

            if (scaleBeta && total == 0)
            {
                for (int s = 0; s < states; s++)
                    if (alpha[t, s] < ChromHmmEpsilon && e[s] > 0)
                    {
                        alpha[t, s] = ChromHmmEpsilon;
                        total += ChromHmmEpsilon;
                    }
            }

            scale[t] = total;
            for (int s = 0; s < states; s++)
            {
                alpha[t, s] /= total;
                if (scaleBeta && alpha[t, s] < ChromHmmEpsilon && e[s] > 0) alpha[t, s] = ChromHmmEpsilon;
            }

            logLikelihood += Math.Log(total);
            if (scaleEmissions) logLikelihood += emitLog[seq[t]];
        }

        // Backward, accumulating gamma per mark combination and xi per state pair.
        var beta = new double[states];
        var next = new double[states];
        var term = new double[states];
        var gamma = new double[states];
        var xi = new double[states, states];
        Array.Fill(beta, scaleBeta ? 1.0 / states : 1.0 / scale[length - 1]);
        AccumulateGamma(length - 1);

        for (int t = length - 2; t >= 0; t--)
        {
            double[] e = emit[seq[t + 1]];
            double max = 0;
            for (int s = 0; s < states; s++)
            {
                term[s] = beta[s] * e[s];
                if (term[s] > max) max = term[s];
            }

            if (scaleEmissions)
                for (int s = 0; s < states; s++) term[s] /= max;

            double total = 0;
            for (int i = 0; i < states; i++)
            {
                double b = 0;
                for (int j = 0; j < states; j++) b += transition[i, j] * term[j];
                if (!scaleBeta)
                {
                    b /= scale[t];
                    if (b > double.MaxValue) b = double.MaxValue;
                }

                next[i] = b;
                total += b;
            }

            if (scaleBeta)
                for (int i = 0; i < states; i++)
                    next[i] = Math.Max(next[i] / total, ChromHmmEpsilon);

            (beta, next) = (next, beta);
            AccumulateGamma(t);

            double sum = 0;
            for (int i = 0; i < states; i++)
                for (int j = 0; j < states; j++)
                {
                    xi[i, j] = transition[i, j] * alpha[t, i] * term[j];
                    sum += xi[i, j];
                }

            if (xiSum != null && sum > 0)
                for (int i = 0; i < states; i++)
                    for (int j = 0; j < states; j++)
                        xiSum[i, j] += xi[i, j] / sum;
        }

        return logLikelihood;

        void AccumulateGamma(int t)
        {
            double denominator = 0;
            for (int s = 0; s < states; s++)
            {
                gamma[s] = alpha[t, s] * beta[s];
                denominator += gamma[s];
            }

            if (denominator > 0)
                for (int s = 0; s < states; s++) gamma[s] /= denominator;
            onGamma(t, gamma);
        }
    }

    private static void MaximizationStep(
        ChromHmmParameters p, ChromHmmStatistics[] statistics, ChromHmmLearnOptions options, double cutoff)
    {
        int states = p.Initial.Length, marks = p.Emission.GetLength(1);
        double pseudo = options.Pseudocounts ? 1 : 0;

        double sum = 0;
        for (int s = 0; s < states; s++)
        {
            double v = 0;
            foreach (ChromHmmStatistics st in statistics) v += st.Initial[s];
            if (!options.NoPseudocountForLastMark) v += pseudo;
            p.Initial[s] = v;
            sum += v;
        }

        for (int s = 0; s < states; s++) p.Initial[s] /= sum;

        bool eliminated = false;
        for (int i = 0; i < states; i++)
        {
            sum = 0;
            for (int j = 0; j < states; j++)
            {
                if (p.Eliminated[i, j]) continue;
                double v = 0;
                foreach (ChromHmmStatistics st in statistics) v += st.Transition[i, j];
                v += pseudo;
                p.Transition[i, j] = v;
                sum += v;
            }

            for (int j = 0; j < states; j++)
            {
                if (p.Eliminated[i, j]) continue;
                p.Transition[i, j] /= sum;
                if (p.Transition[i, j] < cutoff && i != j)
                {
                    p.Eliminated[i, j] = eliminated = true;
                    p.Transition[i, j] = 0;
                }
            }
        }

        if (eliminated)
        {
            for (int i = 0; i < states; i++)
            {
                double remaining = 0;
                for (int j = 0; j < states; j++)
                    if (!p.Eliminated[i, j]) remaining += p.Transition[i, j];
                for (int j = 0; j < states; j++) p.Transition[i, j] /= remaining;
            }
        }

        for (int s = 0; s < states; s++)
            for (int m = 0; m < marks; m++)
            {
                double denominator = 0;
                for (int v = 0; v < 2; v++)
                {
                    double count = 0;
                    foreach (ChromHmmStatistics st in statistics) count += st.Emission[s, m, v];
                    if (options.Pseudocounts && (!options.NoPseudocountForLastMark || m < marks - 1)) count++;
                    p.Emission[s, m, v] = count;
                    denominator += count;
                }

                if (denominator > 0)
                    for (int v = 0; v < 2; v++) p.Emission[s, m, v] /= denominator;
            }
    }

    #endregion

    public sealed partial class ChromHmmModel
    {
        /// <summary>P(mark absent | state), as stored in the model file (0-based indices).</summary>
        public double GetAbsentEmissionProbability(int state, int mark) => _emissionAbsent[state, mark];

        internal static ChromHmmModel FromMatrices(double[] initial, double[,] transition, double[,] present, double[,] absent,
            string[] marks, string[] states) => new(initial, transition, present, absent, marks, states);

        /// <summary>
        /// The state ordering ChromHMM applies after learning or in <c>Reorder</c>: a greedy nearest-neighbour path, tried from
        /// every start state, keeping the path of smallest total distance.
        /// </summary>
        /// <returns><c>result[newPosition] = oldState</c> (0-based), for <see cref="ReorderStates"/>.</returns>
        public int[] ComputeStateOrder(ChromHmmStateOrdering ordering = ChromHmmStateOrdering.Emission)
        {
            int n = StateCount;
            return ordering switch
            {
                ChromHmmStateOrdering.Fixed => Enumerable.Range(0, n).ToArray(),
                ChromHmmStateOrdering.Transition => GreedyOrder(n, (a, b) => 2 - (_transition[a, b] + _transition[b, a])),
                ChromHmmStateOrdering.Emission => CorrelationOrder(EmissionRows()),
                _ => throw new ArgumentOutOfRangeException(nameof(ordering))
            };
        }

        /// <summary>ChromHMM's ordering of the mark columns (greedy path on sqrt(1 - r) between the per-state emission vectors).</summary>
        /// <returns><c>result[position] = markIndex</c>.</returns>
        public int[] ComputeMarkOrder()
        {
            var columns = new double[_markNames.Length][];
            for (int m = 0; m < columns.Length; m++)
            {
                columns[m] = new double[StateCount];
                for (int s = 0; s < StateCount; s++) columns[m][s] = _emissionPresent[s, m];
            }

            return CorrelationOrder(columns);
        }

        private double[][] EmissionRows()
        {
            var rows = new double[StateCount][];
            for (int s = 0; s < rows.Length; s++)
            {
                rows[s] = new double[_markNames.Length];
                for (int m = 0; m < _markNames.Length; m++) rows[s][m] = _emissionPresent[s, m];
            }

            return rows;
        }

        /// <summary>
        /// A new model with the states (and optionally the mark columns) permuted (ChromHMM <c>Reorder</c>). State names are the
        /// positional <c>E1..En</c> when they were so before, otherwise they move with their states.
        /// </summary>
        /// <param name="stateOrder"><c>stateOrder[newPosition] = oldState</c>, a permutation of 0..StateCount-1.</param>
        /// <param name="markOrder">Optional <c>markOrder[newColumn] = oldColumn</c> (ChromHMM <c>-f</c> with <c>-reordercolsmodelfile</c>).</param>
        public ChromHmmModel ReorderStates(IReadOnlyList<int> stateOrder, IReadOnlyList<int>? markOrder = null)
        {
            int n = StateCount, marks = _markNames.Length;
            CheckPermutation(stateOrder, n, nameof(stateOrder));
            markOrder ??= Enumerable.Range(0, marks).ToArray();
            CheckPermutation(markOrder, marks, nameof(markOrder));
            bool positional = _stateNames.Select((s, i) => s == "E" + (i + 1).ToString(CultureInfo.InvariantCulture)).All(x => x);

            var initial = new double[n];
            var transition = new double[n, n];
            var present = new double[n, marks];
            var absent = new double[n, marks];
            var names = new string[n];
            for (int i = 0; i < n; i++)
            {
                int old = stateOrder[i];
                initial[i] = _initial[old];
                names[i] = positional ? _stateNames[i] : _stateNames[old];
                for (int j = 0; j < n; j++) transition[i, j] = _transition[old, stateOrder[j]];
                for (int m = 0; m < marks; m++)
                {
                    present[i, m] = _emissionPresent[old, markOrder[m]];
                    absent[i, m] = _emissionAbsent[old, markOrder[m]];
                }
            }

            return FromMatrices(initial, transition, present, absent, markOrder.Select(m => _markNames[m]).ToArray(), names);
        }

        /// <summary>Writes the ChromHMM model-file format read by <see cref="Parse"/> (and by ChromHMM.jar).</summary>
        /// <param name="writer">Destination.</param>
        /// <param name="orderingCode">ChromHMM ordering letter of the header: E (emission), T (transition), F (fixed), U (user).</param>
        /// <param name="logLikelihood">Header log-likelihood.</param>
        /// <param name="iterations">Header iteration count.</param>
        public void Write(TextWriter writer, char orderingCode = 'U', double logLikelihood = 0, int iterations = 0)
        {
            ArgumentNullException.ThrowIfNull(writer);
            if (orderingCode is not ('E' or 'T' or 'F' or 'U'))
                throw new ArgumentOutOfRangeException(nameof(orderingCode), orderingCode, "ChromHMM accepts E, T, F or U.");
            var sb = new StringBuilder();
            var inv = CultureInfo.InvariantCulture;
            sb.Append(inv, $"{StateCount}\t{_markNames.Length}\t{orderingCode}\t{logLikelihood:R}\t{iterations}\n");
            for (int i = 0; i < StateCount; i++) sb.Append(inv, $"probinit\t{i + 1}\t{_initial[i]:R}\n");
            for (int i = 0; i < StateCount; i++)
                for (int j = 0; j < StateCount; j++)
                    sb.Append(inv, $"transitionprobs\t{i + 1}\t{j + 1}\t{_transition[i, j]:R}\n");
            for (int i = 0; i < StateCount; i++)
                for (int m = 0; m < _markNames.Length; m++)
                {
                    sb.Append(inv, $"emissionprobs\t{i + 1}\t{m}\t{_markNames[m]}\t0\t{_emissionAbsent[i, m]:R}\n");
                    sb.Append(inv, $"emissionprobs\t{i + 1}\t{m}\t{_markNames[m]}\t1\t{_emissionPresent[i, m]:R}\n");
                }

            writer.Write(sb.ToString());
        }

        private static void CheckPermutation(IReadOnlyList<int> order, int n, string name)
        {
            if (order == null)
                throw new ArgumentNullException(name);
            if (order.Count != n || order.Distinct().Count() != n || order.Any(x => x < 0 || x >= n))
                throw new ArgumentException($"Must be a permutation of 0..{n - 1}.", name);
        }

        private static int[] CorrelationOrder(double[][] rows)
        {
            var distance = new double[rows.Length, rows.Length];
            for (int i = 0; i < rows.Length; i++)
                for (int j = 0; j < rows.Length; j++)
                    distance[i, j] = Math.Sqrt(1 - ChromHmmCorrelation(rows[i], rows[j]));
            return GreedyOrder(rows.Length, (a, b) => distance[a, b]);
        }

        private static int[] GreedyOrder(int n, Func<int, int, double> distance)
        {
            var best = Enumerable.Range(0, n).ToArray();
            double bestTotal = double.MaxValue;
            var path = new int[n];
            var assigned = new bool[n];
            for (int start = 0; start < n; start++)
            {
                Array.Clear(assigned);
                path[0] = start;
                assigned[start] = true;
                double total = 0;
                for (int pos = 1; pos < n; pos++)
                {
                    double min = double.MaxValue;
                    int next = Array.IndexOf(assigned, false);
                    for (int row = 0; row < n; row++)
                    {
                        if (assigned[row]) continue;
                        double d = distance(row, path[pos - 1]);
                        if (d < min) (min, next) = (d, row);
                    }

                    total += min;
                    path[pos] = next;
                    assigned[next] = true;
                }

                if (total < bestTotal)
                {
                    bestTotal = total;
                    path.CopyTo(best, 0);
                }
            }

            return best;
        }
    }

    /// <summary>
    /// Pearson correlation in ChromHMM's one-pass form, 0 for a constant vector. Not <see cref="StatisticsHelper.PearsonCorrelation"/>:
    /// a state path and its reverse have the same total distance, so ChromHMM's ordering (hence the state numbering) is decided
    /// by the rounding of exactly this formula.
    /// </summary>
    private static double ChromHmmCorrelation(double[] x, double[] y)
    {
        double sx = 0, sy = 0, sxx = 0, syy = 0, sxy = 0;
        for (int i = 0; i < x.Length; i++)
        {
            sx += x[i];
            sy += y[i];
            sxx += x[i] * x[i];
            syy += y[i] * y[i];
            sxy += x[i] * y[i];
        }

        double varX = sxx - sx * sx / x.Length, varY = syy - sy * sy / x.Length;
        double product = varX * varY;
        return product <= 0 ? 0 : (sxy - sx * sy / x.Length) / Math.Sqrt(product);
    }
}
