namespace Seqeron.Genomics.Infrastructure;

/// <summary>
/// The hmmlearn <c>BaseHMM</c> machinery (hmmlearn 0.3.3, <c>implementation="log"</c>): Baum–Welch training with the
/// <c>ConvergenceMonitor</c> stopping rule, the log-space forward and backward passes and the posterior state probabilities
/// (<c>predict_proba</c>). The emission model is supplied by the subclass (<see cref="GaussianHmm"/>, <see cref="PoissonHmm"/>).
/// Start probabilities and transition rows are drawn from <c>RandomState.dirichlet(1/n)</c> before the emissions are initialised, as hmmlearn does.
/// </summary>
public abstract class BaumWelchHmm
{
    private protected BaumWelchHmm(int components)
    {
        Components = components;
        StartProbability = new double[components];
        TransitionMatrix = new double[components][];
        for (int i = 0; i < components; i++)
        {
            TransitionMatrix[i] = new double[components];
        }
    }

    /// <summary>Number of hidden states.</summary>
    public int Components { get; }

    /// <summary>Initial state distribution (<c>startprob_</c>).</summary>
    public double[] StartProbability { get; protected set; }

    /// <summary>Row-stochastic transition matrix (<c>transmat_</c>).</summary>
    public double[][] TransitionMatrix { get; protected set; }

    /// <summary>Number of features of the emissions.</summary>
    public int Features { get; protected set; }

    /// <summary>Whether training stopped by the tolerance or by reaching the iteration limit (<c>monitor_.converged</c>).</summary>
    public bool Converged { get; private set; }

    /// <summary>Log-likelihood of the data before each M step (<c>monitor_.history</c>).</summary>
    public IReadOnlyList<double> LogLikelihoodHistory { get; private set; } = Array.Empty<double>();

    /// <summary>Log of the emission density of every row of one sequence under every state, shape (T, components).</summary>
    private protected abstract double[][] LogEmission(double[][] sequence);

    private protected abstract void ResetEmissionStatistics();

    private protected abstract void AccumulateEmissionStatistics(double[][] sequence, double[][] posteriors);

    private protected abstract void UpdateEmissions();

    private protected abstract void InitializeEmissions(double[][] x, NumPyRandom random);

    private protected void InitializeAndFit(double[][] x, IReadOnlyList<int> lengths, NumPyRandom random, int maxIterations, double tolerance)
    {
        ArgumentNullException.ThrowIfNull(x);
        ArgumentNullException.ThrowIfNull(lengths);
        ArgumentNullException.ThrowIfNull(random);
        if (lengths.Sum() != x.Length)
        {
            throw new ArgumentException("The sequence lengths must sum to the number of samples.", nameof(lengths));
        }

        Features = x[0].Length;
        double[] alpha = Enumerable.Repeat(1.0 / Components, Components).ToArray();
        StartProbability = random.Dirichlet(alpha);
        for (int i = 0; i < Components; i++)
        {
            TransitionMatrix[i] = random.Dirichlet(alpha);
        }

        InitializeEmissions(x, random);
        var history = new List<double>();
        Converged = false;
        for (int iteration = 0; iteration < maxIterations; iteration++)
        {
            double logLikelihood = EStepAndMStep(x, lengths);
            history.Add(logLikelihood);

            // ConvergenceMonitor.converged: iteration limit reached, or the gain below the tolerance.
            if (history.Count == maxIterations || (history.Count >= 2 && history[^1] - history[^2] < tolerance))
            {
                Converged = true;
                break;
            }
        }

        LogLikelihoodHistory = history;
    }

    private double EStepAndMStep(double[][] x, IReadOnlyList<int> lengths)
    {
        int n = Components;
        var start = new double[n];
        var transitions = new double[n][];
        for (int i = 0; i < n; i++)
        {
            transitions[i] = new double[n];
        }

        ResetEmissionStatistics();
        double total = 0.0;
        double[] logStart = LogOf(StartProbability);
        double[][] logTransitions = TransitionMatrix.Select(LogOf).ToArray();
        int offset = 0;
        foreach (int length in lengths)
        {
            double[][] sequence = x.AsSpan(offset, length).ToArray();
            offset += length;
            double[][] frame = LogEmission(sequence);
            (double logProbability, double[][] forward) = ForwardLog(logStart, logTransitions, frame);
            double[][] backward = BackwardLog(logTransitions, frame);
            double[][] posteriors = PosteriorsLog(forward, backward);
            total += logProbability;
            for (int i = 0; i < n; i++)
            {
                start[i] += posteriors[0][i];
            }

            if (length > 1)
            {
                AccumulateTransitions(forward, logTransitions, backward, frame, logProbability, transitions);
            }

            AccumulateEmissionStatistics(sequence, posteriors);
        }

        // BaseHMM._do_mstep with the default Dirichlet priors of 1: zeros stay zero, then every row is normalised.
        double[] previousStart = StartProbability;
        var newStart = new double[n];
        for (int i = 0; i < n; i++)
        {
            newStart[i] = previousStart[i] == 0.0 ? 0.0 : Math.Max(start[i], 0.0);
        }

        Normalize(newStart);
        StartProbability = newStart;
        var newTransitions = new double[n][];
        for (int i = 0; i < n; i++)
        {
            newTransitions[i] = new double[n];
            for (int j = 0; j < n; j++)
            {
                newTransitions[i][j] = TransitionMatrix[i][j] == 0.0 ? 0.0 : Math.Max(transitions[i][j], 0.0);
            }

            double sum = newTransitions[i].Sum();
            if (sum == 0.0)
            {
                sum = 1.0;
            }

            for (int j = 0; j < n; j++)
            {
                newTransitions[i][j] /= sum;
            }
        }

        TransitionMatrix = newTransitions;
        UpdateEmissions();
        return total;
    }

    /// <summary><c>predict_proba(X, lengths)</c>: the posterior probability of every state at every row, sequence by sequence.</summary>
    public double[][] PredictProba(double[][] x, IReadOnlyList<int> lengths)
    {
        ArgumentNullException.ThrowIfNull(x);
        ArgumentNullException.ThrowIfNull(lengths);
        if (lengths.Sum() != x.Length)
        {
            throw new ArgumentException("The sequence lengths must sum to the number of samples.", nameof(lengths));
        }

        double[] logStart = LogOf(StartProbability);
        double[][] logTransitions = TransitionMatrix.Select(LogOf).ToArray();
        var result = new List<double[]>(x.Length);
        int offset = 0;
        foreach (int length in lengths)
        {
            double[][] sequence = x.AsSpan(offset, length).ToArray();
            offset += length;
            double[][] frame = LogEmission(sequence);
            (_, double[][] forward) = ForwardLog(logStart, logTransitions, frame);
            double[][] backward = BackwardLog(logTransitions, frame);
            result.AddRange(PosteriorsLog(forward, backward));
        }

        return result.ToArray();
    }

    private static double[] LogOf(double[] probabilities) => probabilities.Select(p => p == 0.0 ? double.NegativeInfinity : Math.Log(p)).ToArray();

    private static void Normalize(double[] values)
    {
        double sum = values.Sum();
        for (int i = 0; i < values.Length; i++)
        {
            values[i] /= sum;
        }
    }

    // hmmlearn _hmmc logsumexp: the maximum is factored out; an infinite maximum is returned as is.
    private static double LogSumExp(ReadOnlySpan<double> values)
    {
        double max = double.NegativeInfinity;
        foreach (double value in values)
        {
            if (value > max)
            {
                max = value;
            }
        }

        if (double.IsInfinity(max))
        {
            return max;
        }

        double sum = 0.0;
        foreach (double value in values)
        {
            sum += Math.Exp(value - max);
        }

        return Math.Log(sum) + max;
    }

    private static (double LogProbability, double[][] Forward) ForwardLog(double[] logStart, double[][] logTransitions, double[][] frame)
    {
        int length = frame.Length;
        int n = logStart.Length;
        var forward = new double[length][];
        forward[0] = new double[n];
        for (int i = 0; i < n; i++)
        {
            forward[0][i] = logStart[i] + frame[0][i];
        }

        var work = new double[n];
        for (int t = 1; t < length; t++)
        {
            forward[t] = new double[n];
            for (int j = 0; j < n; j++)
            {
                for (int i = 0; i < n; i++)
                {
                    work[i] = forward[t - 1][i] + logTransitions[i][j];
                }

                forward[t][j] = LogSumExp(work) + frame[t][j];
            }
        }

        return (LogSumExp(forward[length - 1]), forward);
    }

    private static double[][] BackwardLog(double[][] logTransitions, double[][] frame)
    {
        int length = frame.Length;
        int n = logTransitions.Length;
        var backward = new double[length][];
        backward[length - 1] = new double[n];
        var work = new double[n];
        for (int t = length - 2; t >= 0; t--)
        {
            backward[t] = new double[n];
            for (int i = 0; i < n; i++)
            {
                for (int j = 0; j < n; j++)
                {
                    work[j] = logTransitions[i][j] + frame[t + 1][j] + backward[t + 1][j];
                }

                backward[t][i] = LogSumExp(work);
            }
        }

        return backward;
    }

    // _compute_posteriors_log: forward + backward, renormalised per row in log space, then exponentiated.
    private static double[][] PosteriorsLog(double[][] forward, double[][] backward)
    {
        var posteriors = new double[forward.Length][];
        for (int t = 0; t < forward.Length; t++)
        {
            int n = forward[t].Length;
            var gamma = new double[n];
            for (int i = 0; i < n; i++)
            {
                gamma[i] = forward[t][i] + backward[t][i];
            }

            double normalizer = LogSumExp(gamma);
            posteriors[t] = new double[n];
            for (int i = 0; i < n; i++)
            {
                posteriors[t][i] = Math.Exp(gamma[i] - normalizer);
            }
        }

        return posteriors;
    }

    // compute_log_xi_sum, exponentiated: the expected number of i -> j transitions of one sequence.
    private static void AccumulateTransitions(double[][] forward, double[][] logTransitions, double[][] backward, double[][] frame, double logProbability, double[][] transitions)
    {
        int length = forward.Length;
        int n = logTransitions.Length;
        var work = new double[length - 1];
        for (int i = 0; i < n; i++)
        {
            for (int j = 0; j < n; j++)
            {
                for (int t = 0; t < length - 1; t++)
                {
                    work[t] = forward[t][i] + logTransitions[i][j] + frame[t + 1][j] + backward[t + 1][j] - logProbability;
                }

                transitions[i][j] += Math.Exp(LogSumExp(work));
            }
        }
    }
}
