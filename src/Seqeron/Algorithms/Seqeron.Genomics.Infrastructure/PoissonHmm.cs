namespace Seqeron.Genomics.Infrastructure;

/// <summary>
/// hmmlearn <c>PoissonHMM(n_components, random_state, n_iter=10, tol=1e-2)</c> (hmmlearn 0.3.3, <c>hmm.py</c>, <c>_emissions.py</c>):
/// independent Poisson emissions per feature, trained by Baum–Welch from a method-of-moments start
/// (<c>lambdas_ = RandomState.gamma(mean(X)² / var(X), var(X) / mean(X), (n_components, n_features))</c> over all entries of X).
/// The M step is hmmlearn's <c>(alphas + n · ȳ) / (betas + n)</c> with <c>n = Σ post</c> over all states and zero priors, i.e. <c>ȳ = Σ γ·x / Σ γ</c>
/// up to rounding. Example: MACS3 <c>hmmratac --hmm-type poisson</c>.
/// </summary>
public sealed class PoissonHmm : BaumWelchHmm
{
    private double[][]? _obs;
    private double[]? _post;

    private PoissonHmm(int components) : base(components)
    {
        Lambdas = new double[components][];
    }

    /// <summary>State rates (<c>lambdas_</c>), shape (components, features).</summary>
    public double[][] Lambdas { get; private set; }

    /// <summary><c>PoissonHMM(...).fit(X, lengths)</c>.</summary>
    public static PoissonHmm Fit(double[][] x, IReadOnlyList<int> lengths, NumPyRandom random, int components = 3, int maxIterations = 10, double tolerance = 1e-2)
    {
        var model = new PoissonHmm(components);
        model.InitializeAndFit(x, lengths, random, maxIterations, tolerance);
        return model;
    }

    /// <summary>A model from known parameters (hmmlearn <c>hmm_model_init</c>).</summary>
    public static PoissonHmm FromParameters(double[] startProbability, double[][] transitions, double[][] lambdas)
    {
        return new PoissonHmm(startProbability.Length)
        {
            StartProbability = startProbability.ToArray(),
            TransitionMatrix = transitions.Select(row => row.ToArray()).ToArray(),
            Features = lambdas[0].Length,
            Lambdas = lambdas.Select(row => row.ToArray()).ToArray(),
        };
    }

    private protected override void InitializeEmissions(double[][] x, NumPyRandom random)
    {
        double[] flat = x.SelectMany(row => row).ToArray();
        double mean = NumPyReductions.Mean(flat);
        double[] squares = flat.Select(v => (v - mean) * (v - mean)).ToArray();
        double variance = NumPyReductions.Sum(squares) / flat.Length;
        for (int c = 0; c < Components; c++)
        {
            Lambdas[c] = new double[Features];
            for (int f = 0; f < Features; f++)
            {
                Lambdas[c][f] = random.Gamma(mean * mean / variance, variance / mean);
            }
        }
    }

    // scipy.stats.poisson.logpmf: xlogy(k, mu) - gammaln(k + 1) - mu, summed over the features.
    private protected override double[][] LogEmission(double[][] sequence)
    {
        var result = new double[sequence.Length][];
        for (int t = 0; t < sequence.Length; t++)
        {
            result[t] = new double[Components];
            for (int c = 0; c < Components; c++)
            {
                double sum = 0.0;
                for (int f = 0; f < Features; f++)
                {
                    double k = sequence[t][f];
                    double mu = Lambdas[c][f];
                    double xlogy = k == 0.0 ? 0.0 : k * Math.Log(mu);
                    sum += xlogy - StatisticsHelper.LogGamma(k + 1.0) - mu;
                }

                result[t][c] = sum;
            }
        }

        return result;
    }

    private protected override void ResetEmissionStatistics()
    {
        _post = new double[Components];
        _obs = new double[Components][];
        for (int c = 0; c < Components; c++)
        {
            _obs[c] = new double[Features];
        }
    }

    private protected override void AccumulateEmissionStatistics(double[][] sequence, double[][] posteriors)
    {
        for (int t = 0; t < sequence.Length; t++)
        {
            for (int c = 0; c < Components; c++)
            {
                double w = posteriors[t][c];
                _post![c] += w;
                for (int f = 0; f < Features; f++)
                {
                    _obs![c][f] += w * sequence[t][f];
                }
            }
        }
    }

    private protected override void UpdateEmissions()
    {
        double[] post = _post!;
        double[][] obs = _obs!;
        double n = post.Sum();
        var lambdas = new double[Components][];
        for (int c = 0; c < Components; c++)
        {
            lambdas[c] = new double[Features];
            for (int f = 0; f < Features; f++)
            {
                double yBar = obs[c][f] / post[c];
                lambdas[c][f] = (0.0 + (n * yBar)) / (0.0 + n);
            }
        }

        Lambdas = lambdas;
    }
}
