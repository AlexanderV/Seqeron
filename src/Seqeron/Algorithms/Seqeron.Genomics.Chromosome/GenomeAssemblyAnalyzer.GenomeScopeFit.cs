namespace Seqeron.Genomics.Chromosome;

// GenomeScope 2.0 k-mer spectrum model fit (A11-4 of the B10 audit). Port of the GenomeScope 2.0 driver
// (Ranallo-Benavidez, Jaron & Schatz 2020, Nat Commun 11:1432; github.com/tbenavi1/genomescope2.0 commit 8f25e3a2:
// genomescope.R main loop, R/estimate_genome_peak.R, R/nls_peak.R, R/eval_model.R, R/score_model.R, R/report_results.R,
// R/model_functions.R predictP_0). The mixture coefficients come from GenomeAssemblyAnalyzer.GenomeScopeModels.cs
// (machine-transcribed from model_functions.R). Differences to the reference are listed on FitGenomeScopeModel.
public static partial class GenomeAssemblyAnalyzer
{
    /// <summary>Optimization rounds of GenomeScope (<c>NUM_ROUNDS</c>).</summary>
    public const int GenomeScopeRounds = 4;

    /// <summary>Histogram bins trimmed between rounds (<c>START_SHIFT</c>).</summary>
    public const int GenomeScopeStartShift = 5;

    /// <summary>Window of the first bins searched for the error/heterozygous valley (<c>TYPICAL_ERROR</c>).</summary>
    public const int GenomeScopeTypicalError = 15;

    private const double GenomeScopeScoreClose = 0.20;
    private static readonly int[] GenomeScopeRateCounts = { 0, 1, 2, 4, 6, 10 };
    private static readonly int[] GenomeScopeRateCountsTopology = { 0, 1, 2, 3, 4, 5 };

    /// <summary><c>nls_peak.R</c> <c>p_to_num_r</c>: number of heterozygosity rates of ploidy p (topology 0: 0, 1, 2, 4, 6, 10; topologies ≥ 1: 0..5).</summary>
    private static int GenomeScopeRateCount(int p, int topology)
        => topology == 0 ? GenomeScopeRateCounts[p - 1] : GenomeScopeRateCountsTopology[p - 1];

    /// <summary>Result of the GenomeScope 2.0 model fit of a k-mer histogram.</summary>
    /// <param name="Ploidy">Ploidy p of the fitted model.</param>
    /// <param name="K">k-mer length.</param>
    /// <param name="Repetitiveness">Model parameter d (fraction of k-mers that are duplicated copies; GenomeScope <c>amd</c>).</param>
    /// <param name="Heterozygosities">Nucleotide heterozygosity rates r1..rn of the model topology (GenomeScope <c>ahets</c>; for ploidy 4 topology 0: aaab, aabb, aabc, abcd — the class names of <c>report_results.R</c> per topology); empty for p = 1.</param>
    /// <param name="Heterozygosity">Sum of the heterozygosity rates (GenomeScope <c>ahet</c>).</param>
    /// <param name="KmerCoverage">Average k-mer coverage of one haplotype (<c>akcov</c>).</param>
    /// <param name="KmerCoverageStdErr">Asymptotic standard error of <see cref="KmerCoverage"/>.</param>
    /// <param name="Bias">Negative-binomial over-dispersion (<c>adups</c>, called "bias" in the model).</param>
    /// <param name="ModelLength">Fitted amplitude <c>length</c> (<c>amlen</c>).</param>
    /// <param name="GenomeSize">Haploid genome length (<c>atotal_len</c> = (total k-mers − error k-mers)/(p·kcov)).</param>
    /// <param name="RepeatLength">Repeat length (<c>arepeat_len</c>).</param>
    /// <param name="UniqueLength">Unique length (<c>aunique_len</c>).</param>
    /// <param name="ErrorRate">Per-base sequencing error rate 1 − (1 − E/T)^(1/k).</param>
    /// <param name="ErrorKmers">Error k-mers E (k-mers unexplained by the model below the first peak).</param>
    /// <param name="TotalKmers">Total k-mers T = Σ x·y.</param>
    /// <param name="Deviance">Residual sum of squares of the fit.</param>
    /// <param name="Round">Optimization round (0-based) that produced the model.</param>
    /// <param name="Topology">Model topology of the fit (the chosen one when <c>topology = -1</c> was requested).</param>
    public sealed record GenomeScopeEstimate(
        int Ploidy, int K, double Repetitiveness, IReadOnlyList<double> Heterozygosities, double Heterozygosity,
        double KmerCoverage, double KmerCoverageStdErr, double Bias, double ModelLength, double GenomeSize,
        double RepeatLength, double UniqueLength, double ErrorRate, double ErrorKmers, double TotalKmers,
        double Deviance, int Round, int Topology = 0);

    /// <summary>Largest histogram coverage accepted by the fit (jellyfish / KMC histograms end at 10 000 - 1 000 000).</summary>
    private const int MaxGenomeScopeCoverage = 10_000_000;

    /// <summary>
    /// Fits the GenomeScope 2.0 negative-binomial mixture to a k-mer count histogram and reports genome size,
    /// heterozygosity, repeat fraction (RepeatLength/GenomeSize) and sequencing-error rate. Returns null when no model
    /// converges (GenomeScope's "Failed to converge").
    /// </summary>
    /// <remarks>
    /// <para><b>Model</b> (<c>model_functions.R</c>, topology <paramref name="topology"/>, default 0): the histogram of a ploidy-p genome is
    /// y(x) = length · Σ_j α_j(r, d, k) · NB(x; size = j·kmercov/bias, mean = j·kmercov), with α_j the combinatorial
    /// probabilities of a k-mer occurring j times (unique and duplicated copies d, heterozygosity classes r1..rn:
    /// 1, 2, 4, 6, 10 rates for p = 1..6 with the topology-0 genotype classes; the topologies 1..2 (p = 4), 1..5 (p = 5) and 1..16 (p = 6)
    /// are the restricted genotype-class models of GenomeScope's <c>-t</c> option with 3, 4, 5 rates, e.g. p = 4 topology 1 = AAAA → AAAB → AABC → ABCD). The fit target is
    /// x<sup>t</sup>·y (<c>transform_exp</c> t, default 1), bounds d ∈ [0,1], r ∈ [1e-5,1], kmercov, bias, length ≥ 0, the six start
    /// vectors of <c>nls_peak</c> (r = 0.001·1, 0.001·(1..n), 0.001·(n..1), 0.01·…), d₀ = 0.1, bias₀ = 0.5; the
    /// peak-multiple initial coverages x_max/i (i = 1..p), <c>eval_model</c> / <c>score_model</c> model choice,
    /// four rounds with the first 5 bins trimmed more each round, and the report formulas (error k-mers up to the first
    /// peak, genome size = (T − E)/(p·kcov), repeat and unique length).</para>
    /// <para><b>Numerical differences to the reference</b> (R's <c>minpack.lm::nlsLM</c> = MINPACK <c>lmdif</c> with
    /// projection onto the bounds): the optimiser here is a deterministic bounded Levenberg–Marquardt
    /// (Marquardt-scaled damping, active-set bound handling, central-difference Jacobian) minimising the same sum of
    /// squares; it is not a port of MINPACK's trust-region <c>lmpar</c>, so iteration paths and stopping tolerances
    /// differ and results agree with a bounded trust-region least squares (scipy) to the optimiser tolerance, not bit for
    /// bit. Standard errors (only used for the lower 2-σ coverage that sets the error cut-off) are σ²(JᵀJ)⁻¹ at the
    /// solution as <c>summary.nls</c>; a non-finite SE is treated as 0. Supported: ploidy 1–6 with every topology of
    /// <c>model_functions.R</c> (<c>-t 0</c>, the default, up to 1/1/1/2/5/16 for p = 1..6, and <c>-t -1</c> = fit all topologies of the ploidy and
    /// keep the better by <c>eval_model</c>); the testing/plot output is not ported; <c>transform_exp</c> ≠ 1 is supported (<paramref name="transformExp"/>).
    /// A histogram row at coverage 0 is ignored.</para>
    /// </remarks>
    /// <param name="histogram">k-mer count histogram: (coverage, number of distinct k-mers); ascending coverage from 1.</param>
    /// <param name="k">k-mer length (≥ 1).</param>
    /// <param name="ploidy">Ploidy 1..6 (default 2).</param>
    /// <param name="maxKmerCoverage">k-mers with higher coverage are ignored by the model; −1 = no limit (GenomeScope <c>-m</c>).</param>
    /// <param name="initialKmerCoverage">Start value of the k-mer coverage; −1 = detect (GenomeScope <c>-l</c>).</param>
    /// <param name="dropOverflowBin">GenomeScope drops the last histogram row (the overflow bin of <c>jellyfish histo</c>); default true.</param>
    /// <param name="topology">GenomeScope <c>-t</c>: 0 (default), 1..max of the ploidy (see remarks), or -1 to try all topologies 1..max.</param>
    /// <param name="optimizer"><see cref="GenomeScopeOptimizer.Minpack"/> (default since R10-WP2; port of what GenomeScope runs: <c>nlsLM</c> = MINPACK <c>lmdif</c> with clamped bounds, <c>factor = 0.1</c>, <c>maxiter = 200</c>, forward-difference Jacobian; standard errors from R's <c>numericDeriv</c> gradient) or <see cref="GenomeScopeOptimizer.BoundedLevenbergMarquardt"/> (the former default: active-set bounds, central differences; same objective, results agree to the optimiser tolerance).</param>
    /// <param name="transformExp">GenomeScope <c>--transform_exp</c> (default 1): the model is fitted to the transformed histogram x<sup>t</sup>·y
    /// (<c>y_transform ~ x**transform_exp*length*predict</c> in <c>nls_peak.R</c>); the valley search (<c>genomescope.R</c>), the start coverage
    /// (<c>estimate_genome_peak.R</c>), the error k-mers (<c>x**(-t)*(y_transform - pred)</c>) and the model score (<c>score_model.R</c>,
    /// residuals of the transformed histogram) follow, while k-mer totals and the unique k-mers stay in the original scale.</param>
    /// <exception cref="ArgumentNullException"><paramref name="histogram"/> is null.</exception>
    /// <exception cref="ArgumentException">Histogram too short (fewer than 20 usable bins), unordered, negative frequencies, or no k-mers.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Invalid <paramref name="k"/>, <paramref name="ploidy"/>, <paramref name="topology"/> or options.</exception>
    public static GenomeScopeEstimate? FitGenomeScopeModel(
        IEnumerable<(int Coverage, long Frequency)> histogram,
        int k,
        int ploidy = 2,
        int maxKmerCoverage = -1,
        double initialKmerCoverage = -1,
        bool dropOverflowBin = true,
        int topology = 0,
        GenomeScopeOptimizer optimizer = GenomeScopeOptimizer.Minpack,
        int transformExp = 1)
    {
        ArgumentNullException.ThrowIfNull(histogram);
        if (transformExp < -10 || transformExp > 10)
            throw new ArgumentOutOfRangeException(nameof(transformExp), transformExp, "transform_exp must be an integer in [-10, 10].");
        if (k < 1)
            throw new ArgumentOutOfRangeException(nameof(k), k, "k must be at least 1.");
        if (ploidy < 1 || ploidy > 6)
            throw new ArgumentOutOfRangeException(nameof(ploidy), ploidy, "Ploidy must be between 1 and 6.");
        if (topology < -1 || topology > GenomeScopeMaxTopology[ploidy - 1])
            throw new ArgumentOutOfRangeException(nameof(topology), topology,
                $"Topology must be -1 (try all) or 0..{GenomeScopeMaxTopology[ploidy - 1]} for ploidy {ploidy} (GenomeScope p_to_num_topologies).");
        if (maxKmerCoverage < -1 || maxKmerCoverage == 0)
            throw new ArgumentOutOfRangeException(nameof(maxKmerCoverage), maxKmerCoverage, "Use -1 (no limit) or a positive coverage.");
        if (!(initialKmerCoverage == -1 || initialKmerCoverage > 0))
            throw new ArgumentOutOfRangeException(nameof(initialKmerCoverage), initialKmerCoverage, "Use -1 (detect) or a positive coverage.");

        var xs = new List<double>();
        var ys = new List<double>();
        int previous = 0;
        foreach (var (coverage, frequency) in histogram)
        {
            if (coverage < 0)
                throw new ArgumentException("Histogram coverages must be non-negative.", nameof(histogram));
            if (frequency < 0)
                throw new ArgumentException("Histogram frequencies must be non-negative.", nameof(histogram));
            if (coverage == 0)
                continue;
            if (coverage <= previous)
                throw new ArgumentException("Histogram coverages must be strictly ascending.", nameof(histogram));
            if (coverage > MaxGenomeScopeCoverage) // every gap row is materialised
                throw new ArgumentException($"Histogram coverages must be at most {MaxGenomeScopeCoverage}.", nameof(histogram));
            while (previous + 1 < coverage)
            {
                previous++;
                xs.Add(previous);
                ys.Add(0);
            }
            previous = coverage;
            xs.Add(coverage);
            ys.Add(frequency);
        }
        int profileLength = xs.Count - (dropOverflowBin ? 1 : 0);
        if (profileLength < 20)
            throw new ArgumentException("The histogram needs at least 20 bins (after dropping the overflow bin).", nameof(histogram));
        double[] x = xs.ToArray(), y = ys.ToArray();
        if (!(Enumerable.Range(0, profileLength).Sum(i => x[i] * y[i]) > 0))
            throw new ArgumentException("The histogram contains no k-mers.", nameof(histogram));

        // genomescope.R: valley between errors and the first peak.
        int window = Math.Min(GenomeScopeTypicalError, profileLength);
        double minTrans = double.MaxValue;
        int start = 1; // 1-based row index, last minimum
        for (int i = 0; i < window; i++)
        {
            double t = GenomeScopePow(x[i], transformExp) * y[i];
            if (t <= minTrans)
            {
                minTrans = t;
                start = i + 1;
            }
        }
        int maxIndex = profileLength;
        if (maxKmerCoverage != -1)
        {
            maxIndex = 0;
            for (int i = 0; i < profileLength; i++)
                if (x[i] <= maxKmerCoverage) maxIndex++;
        }

        GsModel? best = null;
        int bestRound = 0;
        for (int round = 0; round < GenomeScopeRounds; round++, start += GenomeScopeStartShift)
        {
            if (maxIndex - start + 1 < 8 + GenomeScopeRateCount(ploidy, topology == 0 ? 0 : 1))
                break;
            double[] xo = x[..maxIndex], yo = y[..maxIndex];
            double[] xf = x[(start - 1)..maxIndex], yf = y[(start - 1)..maxIndex];
            GsModel? model = EstimateGenomeScopePeak(xo, yo, xf, yf, k, ploidy, topology, initialKmerCoverage, optimizer, transformExp);
            if (model is null)
                continue;
            if (best is null)
            {
                best = model;
                bestRound = round;
                continue;
            }
            double pdiff = Math.Abs(model.Deviance - best.Deviance) / Math.Max(model.Deviance, best.Deviance);
            if (pdiff < GenomeScopeScoreClose)
            {
                double hetModel = model.Het, hetBest = best.Het;
                // a clearly higher heterozygosity with a similar score is rejected (the previous model is kept)
                bool replace = hetBest + 0.01 >= hetModel && (hetModel + 0.01 < hetBest || model.Deviance < best.Deviance);
                if (replace) { best = model; bestRound = round; }
            }
            else if (model.Deviance < best.Deviance)
            {
                best = model;
                bestRound = round;
            }
        }
        if (best is null)
            return null;
        return GenomeScopeReport(best, x[..maxIndex], y[..maxIndex], k, bestRound, transformExp);
    }

    private sealed class GsModel
    {
        public int P;
        public int Top;
        public int Nr;
        public double[] Par = Array.Empty<double>();   // d, r1..rn, kmercov, bias, length
        public double[] Se = Array.Empty<double>();
        public double Deviance;
        public double Het => Nr == 0 ? 0 : Par.Skip(1).Take(Nr).Sum();
        public double Kmercov => Par[1 + Nr];
    }

    private static GsModel? EstimateGenomeScopePeak(double[] xo, double[] yo, double[] x, double[] y, int k, int p, int topology, double userKmercov, GenomeScopeOptimizer optimizer, int te)
    {
        double numKmers = 0;
        for (int i = 0; i < x.Length; i++) numKmers += x[i] * y[i];
        int peakChoices = userKmercov < 0 ? p : 1;
        double est1;
        if (userKmercov < 0)
        {
            double mx = double.MinValue;
            est1 = x[0];
            for (int i = 0; i < x.Length; i++)
            {
                double yt = GenomeScopePow(x[i], te) * y[i];
                if (yt > mx) { mx = yt; est1 = x[i]; }
            }
        }
        else
            est1 = userKmercov;

        GsModel? m00 = null, m0 = null;
        for (int i = 1; i <= peakChoices; i++)
        {
            double est2 = est1 / i;
            // estimate_genome_peak.R: topology -1 tries topologies 1..p_to_num_topologies[p] and keeps the better model (eval_model)
            m0 = null;
            foreach (int top in topology == -1 ? Enumerable.Range(1, GenomeScopeMaxTopology[p - 1]) : new[] { topology })
                m0 = EvalGenomeScopeModel(xo, yo, k, m0, FitGenomeScopeOnce(p, top, x, y, k, est2, numKmers / est2, optimizer, te), te);
            if (i < peakChoices)
                m00 = EvalGenomeScopeModel(xo, yo, k, m00, m0, te);
        }
        return EvalGenomeScopeModel(xo, yo, k, m00, m0, te);
    }

    /// <summary>
    /// The mixture coefficients α<sub>1..n</sub> of the GenomeScope 2.0 model (<c>model_functions.R</c> <c>predict{p}_{t}</c>, or <c>_unique</c> for the
    /// single-copy part): the probability weights of a k-mer occurring j times (one per multiplicity j = 1..n; n = 2, 4, 6, 8, 10, 12 … as the model tables define).
    /// They satisfy Σ<sub>j</sub> j·α<sub>j</sub> = p·(1 + d) for the full model and p·(1 − d) for the unique part. Returns null when the model is 0
    /// (rates sum above 1 or d &gt; 1).
    /// </summary>
    /// <param name="ploidy">1..6.</param>
    /// <param name="topology">0..max of the ploidy (ploidy 1-3: 1; 4: 2; 5: 5; 6: 16).</param>
    /// <param name="rates">Heterozygosity rates r1..rn (n = 0, 1, 2, 4, 6, 10 for topology 0 and p − 1 for topologies ≥ 1).</param>
    /// <param name="k">k-mer length.</param>
    /// <param name="repetitiveness">d in [0, 1].</param>
    /// <param name="uniquePart">The <c>_unique</c> variant.</param>
    public static IReadOnlyList<double>? GenomeScopeMixtureCoefficients(int ploidy, int topology, IReadOnlyList<double> rates, int k, double repetitiveness, bool uniquePart = false)
    {
        ArgumentNullException.ThrowIfNull(rates);
        if (ploidy < 1 || ploidy > 6)
            throw new ArgumentOutOfRangeException(nameof(ploidy), ploidy, "Ploidy must be between 1 and 6.");
        if (topology < 0 || topology > GenomeScopeMaxTopology[ploidy - 1])
            throw new ArgumentOutOfRangeException(nameof(topology), topology, $"Topology must be 0..{GenomeScopeMaxTopology[ploidy - 1]} for ploidy {ploidy}.");
        if (k < 1)
            throw new ArgumentOutOfRangeException(nameof(k), k, "k must be at least 1.");
        int nr = GenomeScopeRateCount(ploidy, topology);
        if (rates.Count != nr)
            throw new ArgumentException($"Ploidy {ploidy} topology {topology} takes {nr} rates (got {rates.Count}).", nameof(rates));
        return GenomeScopeAlphas(ploidy, topology, rates.ToArray(), k, repetitiveness, uniquePart);
    }

    /// <summary>R/eval_model.R: choose between two fitted models.</summary>
    private static GsModel? EvalGenomeScopeModel(double[] xo, double[] yo, int k, GsModel? m0, GsModel? m1, int te)
    {
        if (m0 is null)
            return m1;
        if (m1 is null)
            return m0;
        double s0 = ScoreGenomeScope(xo, yo, k, m0, te), s1 = ScoreGenomeScope(xo, yo, k, m1, te);
        double pdiff = Math.Abs(s0 - s1) / Math.Max(s0, s1);
        if (pdiff < GenomeScopeScoreClose)
        {
            if (m1.Het + 0.01 < m0.Het) return m1;
            if (m0.Het + 0.01 < m1.Het) return m0;
        }
        return s0 < s1 ? m0 : m1;
    }

    private static int GenomeScopeErrorIndex(double[] x, double cutoff)
    {
        int ind = 0;
        for (int i = 0; i < x.Length; i++)
            if (x[i] <= cutoff) ind = i + 1;
        return ind == 0 ? 1 : ind;
    }

    private static double GenomeScopeKcovLower(GsModel m)
    {
        double se = m.Se[1 + m.Nr];
        return Math.Max(0, m.Kmercov - 2 * (double.IsFinite(se) ? se : 0));
    }

    /// <summary>R/score_model.R <c>all[[1]]</c>: residual sum of squares after the first error-free bin.</summary>
    private static double ScoreGenomeScope(double[] xo, double[] yo, int k, GsModel m, int te)
    {
        double[] pred = GenomeScopeCurve(m.P, m.Top, m.Par, k, xo, unique: false, te);
        double kcovFloor = Math.Max(1, Math.Floor(GenomeScopeKcovLower(m)));
        int ind = GenomeScopeErrorIndex(xo, kcovFloor);
        int firstZero = -1;
        for (int i = 0; i < ind; i++)
            if ((GenomeScopePow(xo[i], te) * yo[i] - pred[i]) / GenomeScopePow(xo[i], te) < 1.0) { firstZero = i + 1; break; }
        if (firstZero == -1) firstZero = ind;
        double rss = 0;
        for (int i = firstZero - 1; i < xo.Length; i++)
        {
            double r = GenomeScopePow(xo[i], te) * yo[i] - pred[i];
            rss += r * r;
        }
        return rss;
    }

    private static GenomeScopeEstimate GenomeScopeReport(GsModel m, double[] x, double[] y, int k, int round, int te)
    {
        int p = m.P, nr = m.Nr;
        double d = m.Par[0], kc = m.Kmercov, bias = m.Par[2 + nr], length = m.Par[3 + nr];
        double[] r = m.Par[1..(1 + nr)];
        double[] pred = GenomeScopeCurve(p, m.Top, m.Par, k, x, unique: false, te);
        int cutoffIndex = GenomeScopeErrorIndex(x, Math.Max(1, Math.Floor(GenomeScopeKcovLower(m))));
        var errorKmers = new double[cutoffIndex];
        for (int i = 0; i < cutoffIndex; i++)
            errorKmers[i] = (GenomeScopePow(x[i], te) * y[i] - pred[i]) / GenomeScopePow(x[i], te); // x**(-t)*(y_transform - pred)
        int firstZero = -1;
        for (int i = 0; i < cutoffIndex; i++)
        {
            if (firstZero == -1)
            {
                if (errorKmers[i] < 1.0) firstZero = i + 1;
            }
            else
                errorKmers[i] = 0;
        }
        double totalError = 0;
        for (int i = 0; i < cutoffIndex; i++)
            totalError += Math.Max(errorKmers[i], 1e-10) * x[i];
        double total = 0;
        for (int i = 0; i < x.Length; i++) total += x[i] * y[i];
        double errorRate = 1 - Math.Pow(1 - totalError / total, 1.0 / k);
        double genomeSize = (total - totalError) / (p * kc);

        double[] uniqueCurve = GenomeScopeCurve(p, m.Top, m.Par, k, x, unique: true, te);
        double uniqueKmers = 0;
        for (int i = 0; i < x.Length; i++) uniqueKmers += x[i] * (uniqueCurve[i] / GenomeScopePow(x[i], te)); // curve is x^t·length·mixture
        double repeatKmers = Math.Max(0, total - uniqueKmers - totalError);
        double repeatLength = repeatKmers / (p * kc);
        double uniqueLength = repeatKmers == 0 ? genomeSize : uniqueKmers / (p * kc);
        return new GenomeScopeEstimate(p, k, d, r, m.Het, kc, double.IsFinite(m.Se[1 + nr]) ? m.Se[1 + nr] : 0.0, bias,
            length, genomeSize, repeatLength, uniqueLength, errorRate, totalError, total, m.Deviance, round, m.Top);
    }

    private static double GenomeScopePow(double x, int te) => te == 1 ? x : Math.Pow(x, te);

    /// <summary>x^t · length · mixture(x) (the fitted curve of the x^t·y transformed histogram), unique part optionally.</summary>
    internal static double[] GenomeScopeCurve(int p, int top, double[] par, int k, double[] x, bool unique, int te = 1)
    {
        int nr = GenomeScopeRateCount(p, top);
        double d = par[0], kc = par[1 + nr], bias = par[2 + nr], length = par[3 + nr];
        var result = new double[x.Length];
        double[]? alphas = GenomeScopeAlphas(p, top, par.AsSpan(1, nr), k, d, unique);
        if (alphas is null)
            return result;
        // model_functions.R: Σ_j α_j · dnbinom(x, size = kmercov·j/bias, mu = kmercov·j), left to right, then (x^t · length) · mixture (nls_peak.R formula).
        // dnbinom with the mean parametrisation is R's dnbinom_mu (StatisticsHelper.NegativeBinomialMuPmf): nlsLM's clamping can put bias exactly on its
        // lower bound 0 (nls_peak.R bias_min = 0, kmercov_min = 0), where size = Inf and R returns the Poisson(mu) limit (a NaN there, as the
        // lnΓ-difference NB(size, prob) formula gave, made the optimiser lose R's trajectory), and the forward-difference step at bias = 0 evaluates
        // size ≈ 1e9 where only the nmath saddle-point form is accurate enough to give R's Jacobian column (F813).
        for (int j = 1; j <= alphas.Length; j++)
        {
            double a = alphas[j - 1];
            double mu = kc * j;
            double size = mu / bias;
            for (int i = 0; i < x.Length; i++)
                result[i] += a * StatisticsHelper.NegativeBinomialMuPmf(x[i], size, mu);
        }
        for (int i = 0; i < x.Length; i++)
            result[i] *= GenomeScopePow(x[i], te) * length;
        return result;
    }

    /// <summary>R/nls_peak.R: six start vectors, bounded least squares of x·y ~ x·length·mixture.</summary>
    private static GsModel? FitGenomeScopeOnce(int p, int top, double[] xAll, double[] yAll, int k, double kmercov0, double length0, GenomeScopeOptimizer optimizer, int te)
    {
        int nr = GenomeScopeRateCount(p, top);
        int n = Math.Min(2000, xAll.Length);
        double[] x = xAll[..n];
        var target = new double[n];
        for (int i = 0; i < n; i++) target[i] = GenomeScopePow(x[i], te) * yAll[i];

        int np = 4 + nr;
        var lo = new double[np];
        var hi = new double[np];
        hi[0] = 1;
        for (int i = 1; i <= nr; i++) { lo[i] = 1e-5; hi[i] = 1; }
        for (int i = 1 + nr; i < np; i++) { lo[i] = 0; hi[i] = double.PositiveInfinity; }

        var starts = new List<double[]>
        {
            Enumerable.Repeat(0.001, nr).ToArray(),
            Enumerable.Range(1, nr).Select(i => 0.001 * i).ToArray(),
            Enumerable.Range(0, nr).Select(i => 0.001 * (nr - i)).ToArray(),
            Enumerable.Repeat(0.01, nr).ToArray(),
            Enumerable.Range(1, nr).Select(i => 0.01 * i).ToArray(),
            Enumerable.Range(0, nr).Select(i => 0.01 * (nr - i)).ToArray(),
        };

        GsModel? best = null;
        foreach (var rs in starts)
        {
            var q0 = new double[np];
            q0[0] = 0.10;
            Array.Copy(rs, 0, q0, 1, nr);
            q0[1 + nr] = kmercov0;
            q0[2 + nr] = 0.5;
            q0[3 + nr] = length0 / p;
            if (q0.Any(v => !double.IsFinite(v)))
                continue;

            double[]? Residual(double[] q)
            {
                double[] c = GenomeScopeCurve(p, top, q, k, x, unique: false, te);
                var res = new double[n];
                for (int i = 0; i < n; i++)
                {
                    res[i] = c[i] - target[i];
                    if (!double.IsFinite(res[i])) return null;
                }
                return res;
            }

            if (optimizer == GenomeScopeOptimizer.Minpack)
            {
                var mp = FitGenomeScopeMinpack(p, top, x, target, k, q0, lo, hi, nr, te);
                if (mp is not null && (best is null || mp.Deviance < best.Deviance))
                    best = mp;
                continue;
            }

            var fit = LevenbergMarquardt(Residual, q0, lo, hi, out double cost, out double[,]? jac);
            if (fit is null || jac is null)
                continue;
            double deviance = 2 * cost;
            if (best is not null && !(deviance < best.Deviance))
                continue;
            best = new GsModel
            {
                P = p, Top = top, Nr = nr, Par = fit, Deviance = deviance,
                Se = GenomeScopeStdErr(jac, deviance, n, np),
            };
        }
        return best;
    }

    /// <summary>
    /// nls_peak.R with <c>nlsLM</c> literally: residual = x·y − x·length·mixture (lhs − rhs), MINPACK lmdif with the clamped-bounds driver
    /// (<see cref="MinpackLeastSquares"/>), control <c>factor = 0.1</c>, <c>maxiter = 200</c> (genomescope.R MAX_ITERATIONS), defaults otherwise;
    /// then <c>summary.nls</c> on an nlsModel built at the solution: deviance = Σ(lhs − rhs)², gradient by <c>numericDeriv</c>
    /// (forward difference, δ = √ε·|x<sub>j</sub>|, no clamping). A singular gradient makes <c>nlsModel</c> stop (try-error) → the start is skipped.
    /// </summary>
    internal static (double[] Par, double Deviance)? FitGenomeScopeMinpackStart(int p, int top, double[] x, double[] target, int k, double[] q0, double[] lo, double[] hi, int nr, int te)
    {
        var m = FitGenomeScopeMinpack(p, top, x, target, k, q0, lo, hi, nr, te);
        return m is null ? null : (m.Par, m.Deviance);
    }

    private static GsModel? FitGenomeScopeMinpack(int p, int top, double[] x, double[] target, int k, double[] q0, double[] lo, double[] hi, int nr, int te)
    {
        int n = x.Length, np = q0.Length;
        double[] Residual(double[] q)
        {
            double[] c = GenomeScopeCurve(p, top, q, k, x, unique: false, te);
            var res = new double[n];
            for (int i = 0; i < n; i++) res[i] = target[i] - c[i];
            return res;
        }

        try
        {
            var fit = MinpackLeastSquares(Residual, q0, lo, hi, new MinpackControl(Factor: 0.1, MaxIter: 200));
            double[] par = fit.X;
            double[] r0 = Residual(par);
            double rss = r0.Sum(v => v * v);
            if (!double.IsFinite(rss) || par.Any(v => !double.IsFinite(v)))
                return null;
            const double eps = 1.4901161193847656e-8; // √DBL_EPSILON, numericDeriv
            var jac = new double[n, np];
            for (int j = 0; j < np; j++)
            {
                double xx = Math.Abs(par[j]), delta = xx == 0 ? eps : xx * eps;
                var pj = WithValue(par, j, par[j] + delta);
                var rj = Residual(pj);
                for (int i = 0; i < n; i++)
                    jac[i, j] = -(rj[i] - r0[i]) / delta; // gradient of the model = −d(residual)
            }

            foreach (double v in jac)
                if (!double.IsFinite(v)) return null;
            var se = GenomeScopeStdErr(jac, rss, n, np);
            if (se.Any(v => !double.IsFinite(v)))
                return null;
            return new GsModel { P = p, Top = top, Nr = nr, Par = par, Deviance = rss, Se = se };
        }
        catch (Exception ex) when (ex is ArgumentException or ArithmeticException or InvalidOperationException)
        {
            return null; // R: try(..., silent = TRUE)
        }
    }

    private static double[] GenomeScopeStdErr(double[,] jac, double rss, int m, int n)
    {
        var se = new double[n];
        var a = new double[n, n];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
            {
                double s = 0;
                for (int r = 0; r < m; r++) s += jac[r, i] * jac[r, j];
                a[i, j] = s;
            }
        var inv = InvertMatrix(a, n);
        for (int i = 0; i < n; i++)
            se[i] = inv is null || m <= n ? double.NaN : Math.Sqrt(inv[i, i] * rss / (m - n));
        return se;
    }

    private static double[,]? InvertMatrix(double[,] a, int n)
    {
        var aug = new double[n, 2 * n];
        for (int i = 0; i < n; i++)
        {
            for (int j = 0; j < n; j++) aug[i, j] = a[i, j];
            aug[i, n + i] = 1;
        }
        for (int c = 0; c < n; c++)
        {
            int piv = c;
            for (int r = c + 1; r < n; r++)
                if (Math.Abs(aug[r, c]) > Math.Abs(aug[piv, c])) piv = r;
            if (Math.Abs(aug[piv, c]) < 1e-300) return null;
            if (piv != c)
                for (int j = 0; j < 2 * n; j++)
                    SwapEntries(aug, c, piv, j);
            double d = aug[c, c];
            for (int j = 0; j < 2 * n; j++) aug[c, j] /= d;
            for (int r = 0; r < n; r++)
            {
                if (r == c) continue;
                double f = aug[r, c];
                if (f == 0) continue;
                for (int j = 0; j < 2 * n; j++) aug[r, j] -= f * aug[c, j];
            }
        }
        var inv = new double[n, n];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) inv[i, j] = aug[i, n + j];
        return inv;
    }

    private static double[,]? NumericJacobian(Func<double[], double[]?> residual, double[] q, double[] lo, double[] hi, int m)
    {
        int n = q.Length;
        var jac = new double[m, n];
        for (int j = 0; j < n; j++)
        {
            double h = 1e-6 * Math.Max(Math.Abs(q[j]), 1e-3);
            double up = Math.Min(q[j] + h, hi[j]);
            double down = Math.Max(q[j] - h, lo[j]);
            if (up == down) return null;
            var fu = residual(WithValue(q, j, up));
            var fd = residual(WithValue(q, j, down));
            if (fu is null || fd is null) return null;
            for (int i = 0; i < m; i++)
                jac[i, j] = (fu[i] - fd[i]) / (up - down);
        }
        return jac;
    }

    /// <summary>
    /// Bounded Levenberg–Marquardt (Marquardt diagonal scaling, active-set bounds, central-difference Jacobian).
    /// Returns the parameters at the minimum, ½·RSS and the Jacobian there; null if the start is infeasible.
    /// </summary>
    private static double[]? LevenbergMarquardt(Func<double[], double[]?> residual, double[] q0, double[] lo, double[] hi,
        out double cost, out double[,]? jacobian)
    {
        const int MaxIterations = 200; // minpack.lm nlsLM maxiter (MAX_ITERATIONS)
        int n = q0.Length;
        var q = new double[n];
        for (int i = 0; i < n; i++)
            q[i] = Math.Min(Math.Max(q0[i], lo[i] + 1e-12), hi[i]);
        cost = double.PositiveInfinity;
        jacobian = null;
        var r = residual(q);
        if (r is null)
            return null;
        int m = r.Length;
        cost = 0.5 * r.Sum(v => v * v);
        double lambda = 1e-3;
        int tiny = 0;
        double[,]? jac = null;
        for (int iter = 0; iter < MaxIterations; iter++)
        {
            jac = NumericJacobian(residual, q, lo, hi, m);
            if (jac is null)
                break;
            var g = new double[n];
            var a = new double[n, n];
            for (int i = 0; i < n; i++)
            {
                double s = 0;
                for (int row = 0; row < m; row++) s += jac[row, i] * r[row];
                g[i] = s;
                for (int j = i; j < n; j++)
                {
                    double t = 0;
                    for (int row = 0; row < m; row++) t += jac[row, i] * jac[row, j];
                    a[i, j] = t;
                    a[j, i] = t;
                }
            }
            var free = new List<int>();
            for (int i = 0; i < n; i++)
            {
                bool blocked = (q[i] <= lo[i] && g[i] > 0) || (q[i] >= hi[i] && g[i] < 0);
                if (!blocked) free.Add(i);
            }
            if (free.Count == 0)
                break;

            bool accepted = false;
            double[]? qNew = null, rNew = null;
            double costNew = cost;
            for (int attempt = 0; attempt < 40 && !accepted; attempt++)
            {
                int f = free.Count;
                var sys = new double[f, f];
                var rhs = new double[f];
                for (int i = 0; i < f; i++)
                {
                    rhs[i] = -g[free[i]];
                    for (int j = 0; j < f; j++) sys[i, j] = a[free[i], free[j]];
                    sys[i, i] += lambda * Math.Max(a[free[i], free[i]], 1e-12);
                }
                var delta = SolveLinear(sys, rhs, f);
                if (delta is null) { lambda *= 10; continue; }
                var cand = (double[])q.Clone();
                for (int i = 0; i < f; i++)
                    cand[free[i]] = Math.Min(Math.Max(q[free[i]] + delta[i], lo[free[i]]), hi[free[i]]);
                var rc = residual(cand);
                if (rc is null) { lambda *= 10; continue; }
                double cc = 0.5 * rc.Sum(v => v * v);
                if (cc < cost)
                {
                    accepted = true;
                    qNew = cand; rNew = rc; costNew = cc;
                }
                else
                    lambda *= 10;
            }
            if (!accepted)
                break;
            double rel = (cost - costNew) / cost;
            q = qNew!;
            r = rNew!;
            cost = costNew;
            lambda = Math.Max(lambda * 0.1, 1e-14);
            tiny = rel < 1e-12 ? tiny + 1 : 0;
            if (tiny >= 2 || cost == 0)
                break;
        }
        jacobian = NumericJacobian(residual, q, lo, hi, m);
        return jacobian is null ? null : q;
    }

    private static double[] WithValue(double[] q, int index, double value)
    {
        var copy = (double[])q.Clone();
        copy[index] = value;
        return copy;
    }

    private static (double, double) SwapPair(double a, double b) => (b, a);

    private static void SwapEntries(double[,] m, int r1, int r2, int col)
    {
        double t = m[r1, col];
        m[r1, col] = m[r2, col];
        m[r2, col] = t;
    }

    private static double[]? SolveLinear(double[,] a, double[] b, int n)
    {
        var m = (double[,])a.Clone();
        var x = (double[])b.Clone();
        for (int c = 0; c < n; c++)
        {
            int piv = c;
            for (int r = c + 1; r < n; r++)
                if (Math.Abs(m[r, c]) > Math.Abs(m[piv, c])) piv = r;
            if (!(Math.Abs(m[piv, c]) > 1e-300)) return null;
            if (piv != c)
            {
                for (int j = 0; j < n; j++)
                    SwapEntries(m, c, piv, j);
                (x[c], x[piv]) = SwapPair(x[c], x[piv]);
            }
            for (int r = c + 1; r < n; r++)
            {
                double f = m[r, c] / m[c, c];
                if (f == 0) continue;
                for (int j = c; j < n; j++) m[r, j] -= f * m[c, j];
                x[r] -= f * x[c];
            }
        }
        for (int i = n - 1; i >= 0; i--)
        {
            double s = x[i];
            for (int j = i + 1; j < n; j++) s -= m[i, j] * x[j];
            x[i] = s / m[i, i];
            if (!double.IsFinite(x[i])) return null;
        }
        return x;
    }
}
