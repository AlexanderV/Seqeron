namespace Seqeron.Genomics.Infrastructure;

/// <summary>
/// hmmlearn <c>GaussianHMM(n_components, covariance_type, random_state, n_iter=10, tol=1e-2, min_covar=1e-3)</c> (hmmlearn 0.3.3,
/// <c>hmm.py</c>, <c>_emissions.py</c>, <c>stats.py</c>): multivariate Gaussian emissions with full (or diagonal) covariance trained by
/// Baum–Welch from a k-means start (<c>KMeans(n_clusters, n_init=10)</c> sharing the same <c>RandomState</c> stream) and
/// <c>np.cov(X.T) + min_covar · I</c> covariances. The M step keeps the hmmlearn priors (<c>covars_prior = 1e-2</c> added to every
/// entry of every covariance matrix, <c>covars_weight = 1</c>). Example: MACS3 <c>hmmratac</c> trains this model on the four digested
/// fragment-size signals.
/// </summary>
public sealed class GaussianHmm : BaumWelchHmm
{
    private const double CovariancePrior = 1e-2; // covars_prior
    private readonly bool _diagonal;
    private double[][]? _obs;
    private double[]? _post;
    private double[][][]? _obsOuter;

    private GaussianHmm(int components, bool diagonal, double minCovariance) : base(components)
    {
        _diagonal = diagonal;
        MinCovariance = minCovariance;
        Means = new double[components][];
        Covariances = new double[components][][];
    }

    /// <summary>Smallest covariance added to the diagonal of the initial covariance (<c>min_covar</c>).</summary>
    public double MinCovariance { get; }

    /// <summary>State means (<c>means_</c>), shape (components, features).</summary>
    public double[][] Means { get; private set; }

    /// <summary>State covariances (<c>covars_</c>), shape (components, features, features); for the diagonal type the off-diagonal entries are zero.</summary>
    public double[][][] Covariances { get; private set; }

    /// <summary>Whether the covariance type is <c>diag</c> (otherwise <c>full</c>).</summary>
    public bool IsDiagonal => _diagonal;

    /// <summary>
    /// <c>GaussianHMM(...).fit(X, lengths)</c> with <c>covariance_type='full'</c>.
    /// </summary>
    /// <param name="x">Samples (rows), consecutive sequences.</param>
    /// <param name="lengths">Lengths of the sequences, summing to the number of samples.</param>
    /// <param name="random">The legacy <c>RandomState</c> of the model (<c>RandomState(MT19937(SeedSequence(seed)))</c> in MACS3).</param>
    /// <param name="components">Number of hidden states.</param>
    /// <param name="maxIterations"><c>n_iter</c>.</param>
    /// <param name="tolerance"><c>tol</c>.</param>
    /// <param name="minCovariance"><c>min_covar</c>.</param>
    public static GaussianHmm Fit(double[][] x, IReadOnlyList<int> lengths, NumPyRandom random, int components = 3, int maxIterations = 10, double tolerance = 1e-2, double minCovariance = 1e-3)
    {
        var model = new GaussianHmm(components, diagonal: false, minCovariance);
        model.InitializeAndFit(x, lengths, random, maxIterations, tolerance);
        return model;
    }

    /// <summary>A model from known parameters (hmmlearn <c>hmm_model_init</c>): covariances are (components, features, features), or (components, features) variances when <paramref name="diagonal"/>.</summary>
    public static GaussianHmm FromParameters(double[] startProbability, double[][] transitions, double[][] means, double[][][] covariances, bool diagonal = false)
    {
        int components = startProbability.Length;
        var model = new GaussianHmm(components, diagonal, 1e-3)
        {
            StartProbability = startProbability.ToArray(),
            TransitionMatrix = transitions.Select(row => row.ToArray()).ToArray(),
            Features = means[0].Length,
            Means = means.Select(row => row.ToArray()).ToArray(),
            Covariances = covariances.Select(m => m.Select(row => row.ToArray()).ToArray()).ToArray(),
        };
        return model;
    }

    private protected override void InitializeEmissions(double[][] x, NumPyRandom random)
    {
        KMeansResult clusters = KMeansClustering.Fit(x, Components, random, starts: 10);
        Means = clusters.Centers;
        double[][] covariance = SampleCovariance(x);
        for (int i = 0; i < Features; i++)
        {
            covariance[i][i] += MinCovariance;
        }

        for (int c = 0; c < Components; c++)
        {
            Covariances[c] = covariance.Select(row => row.ToArray()).ToArray();
        }
    }

    // np.cov(X.T): the unbiased covariance of the columns.
    private static double[][] SampleCovariance(double[][] x)
    {
        int n = x.Length;
        int d = x[0].Length;
        var mean = new double[d];
        foreach (double[] row in x)
        {
            for (int k = 0; k < d; k++)
            {
                mean[k] += row[k];
            }
        }

        for (int k = 0; k < d; k++)
        {
            mean[k] /= n;
        }

        var cov = new double[d][];
        for (int a = 0; a < d; a++)
        {
            cov[a] = new double[d];
        }

        foreach (double[] row in x)
        {
            for (int a = 0; a < d; a++)
            {
                for (int b = 0; b < d; b++)
                {
                    cov[a][b] += (row[a] - mean[a]) * (row[b] - mean[b]);
                }
            }
        }

        for (int a = 0; a < d; a++)
        {
            for (int b = 0; b < d; b++)
            {
                cov[a][b] /= n - 1;
            }
        }

        return cov;
    }

    private protected override double[][] LogEmission(double[][] sequence) => _diagonal ? LogDensityDiagonal(sequence) : LogDensityFull(sequence);

    // stats._log_multivariate_normal_density_diag
    private double[][] LogDensityDiagonal(double[][] sequence)
    {
        int d = Features;
        var result = new double[sequence.Length][];
        for (int t = 0; t < sequence.Length; t++)
        {
            result[t] = new double[Components];
            for (int c = 0; c < Components; c++)
            {
                double logDet = 0.0;
                double quad = 0.0;
                for (int k = 0; k < d; k++)
                {
                    double variance = Math.Max(Covariances[c][k][k], 2.2250738585072014e-308); // np.finfo(float).tiny
                    logDet += Math.Log(variance);
                    double diff = sequence[t][k] - Means[c][k];
                    quad += diff * diff / variance;
                }

                result[t][c] = -0.5 * ((d * Math.Log(2 * Math.PI)) + logDet + quad);
            }
        }

        return result;
    }

    // stats._log_multivariate_normal_density_full: Cholesky of each covariance (with min_covar · I as the retry), triangular solve.
    private double[][] LogDensityFull(double[][] sequence)
    {
        int d = Features;
        var result = new double[sequence.Length][];
        for (int t = 0; t < sequence.Length; t++)
        {
            result[t] = new double[Components];
        }

        for (int c = 0; c < Components; c++)
        {
            double[][]? l = Cholesky(Covariances[c]);
            if (l is null)
            {
                double[][] regularised = Covariances[c].Select(row => row.ToArray()).ToArray();
                for (int k = 0; k < d; k++)
                {
                    regularised[k][k] += 1e-7;
                }

                l = Cholesky(regularised) ?? throw new ArgumentException("'covars' must be symmetric, positive-definite");
            }

            double logDet = 0.0;
            for (int k = 0; k < d; k++)
            {
                logDet += Math.Log(l[k][k]);
            }

            logDet *= 2.0;
            var y = new double[d];
            for (int t = 0; t < sequence.Length; t++)
            {
                double quad = 0.0;
                for (int i = 0; i < d; i++)
                {
                    double s = sequence[t][i] - Means[c][i];
                    for (int j = 0; j < i; j++)
                    {
                        s -= l[i][j] * y[j];
                    }

                    y[i] = s / l[i][i];
                    quad += y[i] * y[i];
                }

                result[t][c] = -0.5 * ((d * Math.Log(2 * Math.PI)) + quad + logDet);
            }
        }

        return result;
    }

    private static double[][]? Cholesky(double[][] a)
    {
        int d = a.Length;
        var l = new double[d][];
        for (int i = 0; i < d; i++)
        {
            l[i] = new double[d];
        }

        for (int i = 0; i < d; i++)
        {
            for (int j = 0; j <= i; j++)
            {
                double sum = a[i][j];
                for (int k = 0; k < j; k++)
                {
                    sum -= l[i][k] * l[j][k];
                }

                if (i == j)
                {
                    if (!(sum > 0.0))
                    {
                        return null;
                    }

                    l[i][i] = Math.Sqrt(sum);
                }
                else
                {
                    l[i][j] = sum / l[j][j];
                }
            }
        }

        return l;
    }

    private protected override void ResetEmissionStatistics()
    {
        int n = Components;
        int d = Features;
        _post = new double[n];
        _obs = new double[n][];
        _obsOuter = new double[n][][];
        for (int c = 0; c < n; c++)
        {
            _obs[c] = new double[d];
            _obsOuter[c] = new double[d][];
            for (int a = 0; a < d; a++)
            {
                _obsOuter[c][a] = new double[d];
            }
        }
    }

    private protected override void AccumulateEmissionStatistics(double[][] sequence, double[][] posteriors)
    {
        int d = Features;
        for (int t = 0; t < sequence.Length; t++)
        {
            double[] row = sequence[t];
            for (int c = 0; c < Components; c++)
            {
                double w = posteriors[t][c];
                _post![c] += w;
                for (int a = 0; a < d; a++)
                {
                    _obs![c][a] += w * row[a];
                    for (int b = 0; b < d; b++)
                    {
                        _obsOuter![c][a][b] += w * row[a] * row[b];
                    }
                }
            }
        }
    }

    // GaussianHMM._do_mstep with means_prior = 0, means_weight = 0, covars_prior = 1e-2, covars_weight = 1.
    private protected override void UpdateEmissions()
    {
        int n = Components;
        int d = Features;
        var means = new double[n][];
        for (int c = 0; c < n; c++)
        {
            means[c] = new double[d];
            for (int a = 0; a < d; a++)
            {
                means[c][a] = ((0.0 * 0.0) + _obs![c][a]) / (0.0 + _post![c]);
            }
        }

        Means = means;
        double covarianceWeight = Math.Max(1.0 - d, 0.0);
        for (int c = 0; c < n; c++)
        {
            var covariance = new double[d][];
            for (int a = 0; a < d; a++)
            {
                covariance[a] = new double[d];
                for (int b = 0; b < d; b++)
                {
                    double obsMean = _obs![c][a] * means[c][b];
                    double obsMeanTransposed = _obs[c][b] * means[c][a];
                    double sum = 0.0 + _obsOuter![c][a][b] - obsMean - obsMeanTransposed + (means[c][a] * means[c][b] * _post![c]);
                    covariance[a][b] = (CovariancePrior + sum) / (covarianceWeight + _post[c]);
                }
            }

            Covariances[c] = covariance;
        }
    }
}
