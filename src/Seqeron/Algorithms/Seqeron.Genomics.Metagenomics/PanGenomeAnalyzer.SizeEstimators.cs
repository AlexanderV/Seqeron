using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Metagenomics;

/// <summary>
/// Pan- and core-genome size estimators that complement Heaps' law: the exponential decay fits of
/// Tettelin et al. (2005) and the Chao and binomial-mixture estimators of the R package micropan
/// (Snipen &amp; Liland), implemented from the published methods and the programs' behaviour.
/// </summary>
public static partial class PanGenomeAnalyzer
{
    #region Tettelin 2005 exponential decay fits

    /// <summary>
    /// Least-squares fit of <c>F(n) = κ·exp(−n/τ) + A</c> to the mean number of genes at n genomes
    /// (Tettelin et al., 2005, PNAS 102:13950).
    /// </summary>
    /// <param name="Amplitude">κ.</param>
    /// <param name="DecayConstant">τ, in genomes.</param>
    /// <param name="Asymptote">A: the core-genome size Ω, or the new genes per added genome tg(θ).</param>
    /// <param name="AmplitudeStandardError">Asymptotic standard error of κ (NaN without residual degrees of freedom).</param>
    /// <param name="DecayConstantStandardError">Asymptotic standard error of τ.</param>
    /// <param name="AsymptoteStandardError">Asymptotic standard error of A.</param>
    /// <param name="RSquared">1 − SS_residual / SS_total of the fitted means (NaN for a constant curve).</param>
    /// <param name="Converged">
    /// <c>false</c> when the data have no finite least-squares exponential (fewer than three points, or
    /// the residual only decreases as τ → 0 or τ → ∞); the parameters are then NaN. A constant curve
    /// converges with κ = 0, A = that constant and τ = NaN.
    /// </param>
    /// <param name="FirstGenomeCount">n of the first element of <paramref name="MeanCurve"/>.</param>
    /// <param name="MeanCurve">The fitted data: the mean count at n = FirstGenomeCount..G.</param>
    public readonly record struct ExponentialDecayFit(
        double Amplitude,
        double DecayConstant,
        double Asymptote,
        double AmplitudeStandardError,
        double DecayConstantStandardError,
        double AsymptoteStandardError,
        double RSquared,
        bool Converged,
        int FirstGenomeCount,
        IReadOnlyList<double> MeanCurve)
    {
        /// <summary>F(n) = κ·exp(−n/τ) + A.</summary>
        public double Predict(int genomes) =>
            Amplitude == 0 ? Asymptote : (Amplitude * Math.Exp(-genomes / DecayConstant)) + Asymptote;
    }

    /// <summary>Core-genome and new-gene fits of <see cref="FitExponentialDecay(IEnumerable{GenePresenceRow})"/>.</summary>
    /// <param name="CoreGenes">F_c(n) = κc·exp(−n/τc) + Ω over n = 1..G.</param>
    /// <param name="NewGenes">F_s(n) = κs·exp(−n/τs) + tg(θ) over n = 2..G.</param>
    public readonly record struct ExponentialDecayModel(ExponentialDecayFit CoreGenes, ExponentialDecayFit NewGenes);

    // Three parameters need at least three points.
    private const int ExponentialParameterCount = 3;

    // Search range of the decay constant τ (genomes), far outside any identifiable value.
    private const double MinDecayConstant = 0.05;
    private const double MaxDecayConstant = 1e4;
    private const int DecayGridSteps = 400;

    /// <summary>
    /// Tettelin et al. (2005) extrapolation of the core genome and of the new (strain-specific)
    /// genes. Sampling: strains are added "in all possible combinations" — for the n-th genome every
    /// choice of that genome and of the n−1 genomes before it, n·C(G,n) measurements. A core
    /// measurement is the number of gene clusters present in all n genomes; a new-gene measurement
    /// is the number of clusters of the n-th genome absent from the other n−1. Their means are
    /// computed exactly (no sampling): core(n) = Σ_k h_k·C(k,n)/C(G,n), h_k = clusters present in
    /// k genomes; new(n) as in <see cref="FitHeapsLaw(IEnumerable{GenePresenceRow}, int)"/>.
    /// F(n) = κ·exp(−n/τ) + A is then fitted to those means by unweighted least squares, core
    /// over n = 1..G and new genes over n = 2..G (the ranges and objective that reproduce the
    /// parameters of the paper's Figs. 2 and 3).
    /// </summary>
    /// <remarks>
    /// Genes are the gene clusters of <paramref name="matrix"/>; the paper's own FASTA3 conservation
    /// criterion is not applied here. The core fit needs G ≥ 3, the new-gene fit G ≥ 4.
    /// </remarks>
    /// <param name="matrix">Gene presence/absence rows, one per genome.</param>
    public static ExponentialDecayModel FitExponentialDecay(IEnumerable<GenePresenceRow> matrix)
    {
        var rows = matrix?.ToList() ?? new List<GenePresenceRow>();
        var presence = BinaryPresence(rows);
        int genomeCount = presence.Length;
        bool empty = genomeCount == 0 || presence[0].Length == 0;

        var core = empty ? Array.Empty<double>() : ExpectedCoreGeneCurve(presence);
        var added = empty || genomeCount < HeapsFirstFittedIndex
            ? Array.Empty<double>()
            : ExpectedNewGeneCurve(presence);

        return new ExponentialDecayModel(
            FitExponential(core, 1),
            FitExponential(added, HeapsFirstFittedIndex));
    }

    /// <summary>
    /// Clusters <paramref name="genomes"/> with <see cref="ClusterGenes(IReadOnlyDictionary{string, IReadOnlyList{ValueTuple{string, string}}}, double)"/>
    /// and applies <see cref="FitExponentialDecay(IEnumerable{GenePresenceRow})"/>.
    /// </summary>
    public static ExponentialDecayModel FitExponentialDecay(
        IReadOnlyDictionary<string, IReadOnlyList<(string GeneId, string Sequence)>> genomes,
        double identityThreshold = DefaultIdentityThreshold)
        => FitExponentialDecay(PresenceAbsenceOfClusters(genomes, identityThreshold));

    private static IEnumerable<GenePresenceRow> PresenceAbsenceOfClusters(
        IReadOnlyDictionary<string, IReadOnlyList<(string GeneId, string Sequence)>> genomes,
        double identityThreshold)
    {
        ArgumentGuard.ThrowIfNotFraction(identityThreshold);
        if (genomes == null || genomes.Count == 0)
            return Array.Empty<GenePresenceRow>();

        return CreatePresenceAbsenceMatrix(genomes, ClusterGenes(genomes, identityThreshold).ToList());
    }

    /// <summary>Mean number of clusters shared by n genomes over all C(G,n) subsets, n = 1..G.</summary>
    private static double[] ExpectedCoreGeneCurve(bool[][] presence)
    {
        int genomeCount = presence.Length;
        var clustersByOccupancy = ClustersByOccupancy(presence);
        var expected = new double[genomeCount];
        for (int k = 1; k <= genomeCount; k++)
        {
            double allPresent = 1; // C(k,n) / C(G,n)
            for (int n = 1; n <= k; n++)
            {
                allPresent *= (double)(k - n + 1) / (genomeCount - n + 1);
                expected[n - 1] += clustersByOccupancy[k] * allPresent;
            }
        }

        return expected;
    }

    /// <summary>
    /// Variable projection: for a fixed τ the model is linear in (κ, A), so only τ is searched
    /// (log grid, then <see cref="StatisticsHelper.MinimizeBrentR"/> around the best grid point).
    /// </summary>
    private static ExponentialDecayFit FitExponential(double[] y, int firstN)
    {
        var failed = new ExponentialDecayFit(
            double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN,
            Converged: false, firstN, y);
        int m = y.Length;
        if (m < ExponentialParameterCount)
            return failed;

        double mean = y.Average();
        double total = y.Sum(v => (v - mean) * (v - mean));
        double scale = Math.Max(1, y.Max(Math.Abs));
        if (total <= m * 1e-24 * scale * scale)
        {
            // Constant curve: κ = 0, τ undetermined.
            return failed with
            {
                Amplitude = 0,
                Asymptote = mean,
                AmplitudeStandardError = 0,
                AsymptoteStandardError = 0,
                Converged = true,
            };
        }

        // κ is referred to the first n while fitting, so that small τ do not underflow.
        (double Amplitude, double Asymptote, double Sse) Linear(double tau)
        {
            var x = new double[m];
            for (int i = 0; i < m; i++) x[i] = Math.Exp(-i / tau);
            double xMean = x.Average();
            double sxx = 0, sxy = 0;
            for (int i = 0; i < m; i++)
            {
                sxx += (x[i] - xMean) * (x[i] - xMean);
                sxy += (x[i] - xMean) * (y[i] - mean);
            }

            double k = sxy / sxx;
            double a = mean - (k * xMean);
            double sse = 0;
            for (int i = 0; i < m; i++)
            {
                double r = y[i] - (k * x[i]) - a;
                sse += r * r;
            }

            return (k, a, sse);
        }

        double step = Math.Log(MaxDecayConstant / MinDecayConstant) / DecayGridSteps;
        double LogTau(int i) => Math.Log(MinDecayConstant) + (i * step);
        int best = 0;
        double bestSse = double.PositiveInfinity;
        for (int i = 0; i <= DecayGridSteps; i++)
        {
            double sse = Linear(Math.Exp(LogTau(i))).Sse;
            if (sse < bestSse)
            {
                bestSse = sse;
                best = i;
            }
        }

        if (best == 0 || best == DecayGridSteps)
            return failed; // no interior minimum

        double tau = Math.Exp(StatisticsHelper.MinimizeBrentR(
            t => Linear(Math.Exp(t)).Sse, LogTau(best - 1), LogTau(best + 1), 1e-10));
        var (scaled, asymptote, residual) = Linear(tau);
        double amplitude = scaled * Math.Exp(firstN / tau);

        // Asymptotic covariance s²·(JᵀJ)⁻¹ at the solution (as scipy curve_fit / R nls).
        double seAmplitude = double.NaN, seTau = double.NaN, seAsymptote = double.NaN;
        if (m > ExponentialParameterCount)
        {
            var jtj = new double[ExponentialParameterCount, ExponentialParameterCount];
            for (int i = 0; i < m; i++)
            {
                double n = firstN + i;
                double e = Math.Exp(-n / tau);
                double[] gradient = { e, amplitude * e * n / (tau * tau), 1 };
                for (int r = 0; r < ExponentialParameterCount; r++)
                    for (int c = 0; c < ExponentialParameterCount; c++)
                        jtj[r, c] += gradient[r] * gradient[c];
            }

            double variance = residual / (m - ExponentialParameterCount);
            double StandardError(int index)
            {
                var unit = new double[ExponentialParameterCount];
                unit[index] = 1;
                double diagonal = StatisticsHelper.SolveLinearSystem((double[,])jtj.Clone(), unit)[index];
                return Math.Sqrt(variance * diagonal);
            }

            seAmplitude = StandardError(0);
            seTau = StandardError(1);
            seAsymptote = StandardError(2);
        }

        return new ExponentialDecayFit(
            amplitude, tau, asymptote, seAmplitude, seTau, seAsymptote,
            1 - (residual / total), Converged: true, firstN, y);
    }

    #endregion

    #region Chao estimator (micropan chao)

    /// <summary>
    /// Chao (1987) lower bound of the pan-genome size as micropan <c>chao()</c> computes it:
    /// <c>round(S + y₁²/(2·y₂))</c>, with S the observed gene clusters and y_k the clusters found in
    /// exactly k genomes. The unrounded value is the classic Chao1 estimator of
    /// <see cref="MetagenomicsAnalyzer"/>, applied to the cluster occupancies.
    /// </summary>
    /// <param name="matrix">Gene presence/absence rows, one per genome.</param>
    /// <exception cref="InvalidOperationException">No cluster is found in exactly two genomes (micropan stops).</exception>
    public static int EstimatePanGenomeSizeChao(IEnumerable<GenePresenceRow> matrix)
    {
        var occupancies = ClusterOccupancies(matrix?.ToList() ?? new List<GenePresenceRow>())
            .Select(k => (double)k)
            .ToList();
        if (!occupancies.Contains(2))
            throw new InvalidOperationException(
                "Cannot compute the Chao estimate: no gene cluster is observed in exactly 2 genomes.");

        return (int)Math.Round(MetagenomicsAnalyzer.CalculateChao1(occupancies, occupancies.Count));
    }

    // Occupancy (number of genomes) of every cluster present in at least one genome.
    private static IEnumerable<int> ClusterOccupancies(IReadOnlyList<GenePresenceRow> rows)
    {
        var presence = BinaryPresence(rows);
        if (presence.Length == 0)
            return Array.Empty<int>();

        return Enumerable.Range(0, presence[0].Length)
            .Select(c => presence.Count(row => row[c]))
            .Where(k => k > 0);
    }

    #endregion

    #region Binomial mixture model (micropan binomixEstimate)

    /// <summary>One component of a binomial mixture: a detection probability and its share of the clusters.</summary>
    public readonly record struct BinomialMixtureComponent(double DetectionProbability, double MixingProportion);

    /// <summary>A fitted K-component binomial mixture (one row of micropan's <c>BIC.tbl</c>).</summary>
    /// <param name="ComponentCount">K.</param>
    /// <param name="CoreSize">Estimated number of core gene clusters.</param>
    /// <param name="PanSize">Estimated pan-genome size (observed clusters plus the estimated unseen ones).</param>
    /// <param name="Bic">micropan's BIC, <c>2·(−log L) + ln(n)·(2K − 1)</c>, n = observed clusters.</param>
    /// <param name="Components">The components in increasing order of detection probability.</param>
    public readonly record struct BinomialMixtureModel(
        int ComponentCount,
        int CoreSize,
        int PanSize,
        double Bic,
        IReadOnlyList<BinomialMixtureComponent> Components);

    /// <summary>The fitted models of <see cref="EstimateBinomialMixture(IEnumerable{GenePresenceRow}, IReadOnlyList{int}?, double)"/>.</summary>
    /// <param name="Models">One model per requested K, in the requested order.</param>
    /// <param name="Best">The model with the smallest BIC (the first of equals).</param>
    public readonly record struct BinomialMixtureResult(
        IReadOnlyList<BinomialMixtureModel> Models,
        BinomialMixtureModel Best);

    private static readonly int[] DefaultMixtureComponentCounts = { 3, 4, 5 };

    // constrOptim control of micropan binomixEstimate.
    private const int MixtureMaxEvaluations = 300;
    private const double MixtureRelativeTolerance = 1e-6;

    /// <summary>
    /// Binomial mixture model estimates of pan- and core-genome size (Hogg et al. 2007; Snipen et
    /// al. 2009), as micropan <c>binomixEstimate()</c> computes them. A cluster of component j is
    /// found in g of G genomes with probability C(G,g)·p_j^g·(1−p_j)^(G−g); one component is the core
    /// with p = <paramref name="coreDetectionProbability"/>. Mixing proportions and the other K−1
    /// probabilities maximise the zero-truncated likelihood under 0 ≤ parameters ≤ 1 and
    /// Σ mixing ≤ 1 (<see cref="StatisticsHelper.MinimizeConstrainedNelderMeadR"/>, micropan's start
    /// values and control: maxit 300, reltol 1e-6). The unseen clusters are n·θ₀/(1−θ₀), and the
    /// core size is the pan size times the share of components with p ≥ the core probability.
    /// </summary>
    /// <remarks>
    /// The optimiser is a local search, so as in micropan the fit is not guaranteed to be the global
    /// maximum. micropan warns to widen K when the smallest value is at the largest K; compare
    /// <see cref="BinomialMixtureResult.Best"/> with the last model.
    /// </remarks>
    /// <param name="matrix">Gene presence/absence rows, one per genome (at least one cluster).</param>
    /// <param name="componentCounts">Values of K to fit, each ≥ 2 (micropan <c>K.range</c>, default 3, 4, 5).</param>
    /// <param name="coreDetectionProbability">Detection probability of core genes (micropan <c>core.detect.prob</c>), in (0, 1].</param>
    /// <exception cref="ArgumentException">The matrix holds no cluster, or no K is given.</exception>
    /// <exception cref="ArgumentOutOfRangeException">K &lt; 2 or the core probability is outside (0, 1].</exception>
    public static BinomialMixtureResult EstimateBinomialMixture(
        IEnumerable<GenePresenceRow> matrix,
        IReadOnlyList<int>? componentCounts = null,
        double coreDetectionProbability = 1.0)
    {
        var counts = componentCounts ?? DefaultMixtureComponentCounts;
        if (counts.Count == 0)
            throw new ArgumentException("At least one component count is required.", nameof(componentCounts));
        if (counts.Any(k => k < 2))
            throw new ArgumentOutOfRangeException(nameof(componentCounts), "A mixture needs at least 2 components.");
        if (!(coreDetectionProbability > 0 && coreDetectionProbability <= 1))
            throw new ArgumentOutOfRangeException(nameof(coreDetectionProbability));

        var rows = matrix?.ToList() ?? new List<GenePresenceRow>();
        var observed = new int[rows.Count + 1]; // observed[g] = clusters found in g genomes
        foreach (int occupancy in ClusterOccupancies(rows))
            observed[occupancy]++;
        if (observed.Sum() == 0)
            throw new ArgumentException("The presence/absence matrix holds no gene cluster.", nameof(matrix));

        var models = counts.Select(k => FitBinomialMixture(observed, k, coreDetectionProbability)).ToList();
        return new BinomialMixtureResult(models, models.MinBy(model => model.Bic));
    }

    /// <summary>
    /// Clusters <paramref name="genomes"/> and applies
    /// <see cref="EstimateBinomialMixture(IEnumerable{GenePresenceRow}, IReadOnlyList{int}?, double)"/>.
    /// </summary>
    public static BinomialMixtureResult EstimateBinomialMixture(
        IReadOnlyDictionary<string, IReadOnlyList<(string GeneId, string Sequence)>> genomes,
        double identityThreshold = DefaultIdentityThreshold,
        IReadOnlyList<int>? componentCounts = null,
        double coreDetectionProbability = 1.0)
        => EstimateBinomialMixture(
            PresenceAbsenceOfClusters(genomes, identityThreshold), componentCounts, coreDetectionProbability);

    private static BinomialMixtureModel FitBinomialMixture(int[] observed, int k, double coreProbability)
    {
        int genomeCount = observed.Length - 1;
        int clusters = observed.Sum();
        int free = k - 1;

        // Parameters: the K−1 non-core mixing proportions, then their detection probabilities.
        var start = new double[2 * free];
        for (int i = 0; i < free; i++)
        {
            start[i] = 1.0 / k;
            start[free + i] = (i + 1.0) / (free + 1);
        }

        // Σ mixing ≥ 0, −Σ mixing ≥ −1, parameters ≥ 0, −parameters ≥ −1.
        var ui = new double[2 + (4 * free), 2 * free];
        var ci = new double[2 + (4 * free)];
        ci[1] = -1;
        for (int j = 0; j < free; j++)
        {
            ui[0, j] = 1;
            ui[1, j] = -1;
        }

        for (int j = 0; j < 2 * free; j++)
        {
            ui[2 + j, j] = 1;
            ui[2 + (2 * free) + j, j] = -1;
            ci[2 + (2 * free) + j] = -1;
        }

        var fit = StatisticsHelper.MinimizeConstrainedNelderMeadR(
            p => NegativeTruncatedLogLikelihood(p, observed, coreProbability),
            start, ui, ci, MixtureMaxEvaluations, MixtureRelativeTolerance);

        var (mixing, detection) = MixtureParameters(fit.Parameters, coreProbability);
        var components = Enumerable.Range(0, k)
            .Select(i => new BinomialMixtureComponent(detection[i], mixing[i]))
            .OrderBy(c => c.DetectionProbability)
            .ToList();

        double unseen = MixtureProbability(
            components.Select(c => c.MixingProportion).ToArray(),
            components.Select(c => c.DetectionProbability).ToArray(),
            genomeCount, 0);
        int pan = clusters + (int)Math.Round(clusters * unseen / (1 - unseen));
        double coreShare = StatisticsHelper.ExtendedPrecisionSum(components
            .Where(c => c.DetectionProbability >= coreProbability)
            .Select(c => c.MixingProportion)
            .ToArray());

        return new BinomialMixtureModel(
            k,
            CoreSize: (int)Math.Round(pan * coreShare),
            PanSize: pan,
            Bic: (2 * fit.Value) + (Math.Log(clusters) * (free + k)),
            components);
    }

    private static (double[] Mixing, double[] Detection) MixtureParameters(double[] p, double coreProbability)
    {
        int free = p.Length / 2;
        var mixing = new double[free + 1];
        var detection = new double[free + 1];
        mixing[0] = 1 - StatisticsHelper.ExtendedPrecisionSum(p.AsSpan(0, free));
        detection[0] = coreProbability;
        Array.Copy(p, 0, mixing, 1, free);
        Array.Copy(p, free, detection, 1, free);
        return (mixing, detection);
    }

    // θ_g = C(G,g) · Σ_j π_j p_j^g (1−p_j)^(G−g).
    private static double MixtureProbability(double[] mixing, double[] detection, int genomeCount, int g)
    {
        var terms = new double[mixing.Length];
        for (int j = 0; j < mixing.Length; j++)
            terms[j] = mixing[j] * Math.Pow(detection[j], g) * Math.Pow(1 - detection[j], genomeCount - g);
        return BinomialCoefficient(genomeCount, g) * StatisticsHelper.ExtendedPrecisionSum(terms);
    }

    // Exact (integer-rounded) C(n,k) in double, as R choose().
    private static double BinomialCoefficient(int n, int k)
    {
        k = Math.Min(k, n - k);
        double result = 1;
        for (int i = 1; i <= k; i++)
            result *= (double)(n - k + i) / i;
        return Math.Round(result);
    }

    private static double NegativeTruncatedLogLikelihood(double[] p, int[] observed, double coreProbability)
    {
        var (mixing, detection) = MixtureParameters(p, coreProbability);
        int genomeCount = observed.Length - 1;
        double logLikelihood = -observed.Sum() * Math.Log(1 - MixtureProbability(mixing, detection, genomeCount, 0));
        for (int g = 1; g <= genomeCount; g++)
            logLikelihood += observed[g] * Math.Log(MixtureProbability(mixing, detection, genomeCount, g));
        return -logLikelihood;
    }

    #endregion
}
