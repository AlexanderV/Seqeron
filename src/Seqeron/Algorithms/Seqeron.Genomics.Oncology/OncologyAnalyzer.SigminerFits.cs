using System.Numerics;

namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region sigminer sig_fit: likelihood fits, auto_reduce, rel_threshold (ONCO-SIG-003)

    /// <summary>Cosine similarity from which sigminer <c>auto_reduce</c> leaves a fit alone.</summary>
    private const double AutoReduceSufficientSimilarity = 0.95;

    /// <summary>Gain of cosine similarity a reduction step of sigminer <c>auto_reduce</c> must bring to go on.</summary>
    private const double AutoReduceMinimumGain = 0.01;

    /// <summary>Floor of the channel probabilities in the multinomial log-likelihood (sigminer <c>P3_P_MIN</c>).</summary>
    private const double MinimumChannelProbability = 1e-12;

    /// <summary>Rounds after which the stepwise search stops (sigminer <c>P3_MAX_ROUNDS</c>).</summary>
    private const int StepwiseMaxRounds = 64;

    /// <summary>Largest set of present signatures whose subsets are all tried (sigminer <c>P3_MAX_V</c>).</summary>
    private const int ExhaustiveSubsetLimit = 12;

    /// <summary>
    /// Options of sigminer <c>sig_fit</c> / <c>sig_fit_bootstrap</c> (v2.4.1) beyond the fitting method, with its defaults.
    /// </summary>
    /// <param name="RelativeThreshold">
    /// <c>rel_threshold</c>, in [0, 1]: an exposure of at most this share of the total is set to 0. The others are not
    /// rescaled, so the exposures then add up to less than the mutation count.
    /// </param>
    /// <param name="AutoReduce">
    /// <c>auto_reduce</c>, for the least-squares fits only (sigminer refuses it for the likelihood fits). When the cosine
    /// similarity of fit and catalog is below 0.95, signatures with a relative exposure below 0.001 are left out and the
    /// others are fitted again; while that gains at least 0.01 of similarity, the next step is 0.011, 0.021, …, 0.501.
    /// Without some signatures a least-squares fit hardly ever gains that much, so in practice this drops exposures below
    /// 0.1 %. The result is always the last step, which is the one that did not gain enough, so the similarity can be
    /// slightly lower than without this option.
    /// </param>
    /// <param name="LikelihoodToAdd">
    /// <c>ll_add</c> of <see cref="BootstrapRefit.LikelihoodStepwise"/>: gain of log-likelihood from which a signature
    /// is added again. The defaults 8 are sigminer's own calibration, not published constants. A value below
    /// <paramref name="LikelihoodToKeep"/> can make the search go round in circles; it stops after 64 rounds.
    /// </param>
    /// <param name="LikelihoodToKeep">
    /// <c>ll_keep</c> of <see cref="BootstrapRefit.LikelihoodStepwise"/>: a signature whose removal costs less
    /// log-likelihood than this is dropped.
    /// </param>
    /// <param name="Significance">
    /// <c>alpha</c> of <see cref="BootstrapRefit.LikelihoodRatioMinimalSet"/>, in [0, 1].
    /// </param>
    public sealed record SigminerFitOptions(
        double RelativeThreshold = 0.0,
        bool AutoReduce = false,
        double LikelihoodToAdd = 8.0,
        double LikelihoodToKeep = 8.0,
        double Significance = 0.01)
    {
        internal static SigminerFitOptions Default { get; } = new();

        internal void Validate(BootstrapRefit refit)
        {
            RequireShare(RelativeThreshold, nameof(RelativeThreshold));
            RequireShare(Significance, nameof(Significance));
            if (double.IsNaN(LikelihoodToAdd) || double.IsNaN(LikelihoodToKeep))
            {
                throw new ArgumentOutOfRangeException(nameof(LikelihoodToAdd), "The likelihood thresholds must be numbers.");
            }

            if (AutoReduce
                && refit is BootstrapRefit.LikelihoodStepwise or BootstrapRefit.LikelihoodRatioMinimalSet)
            {
                throw new ArgumentException("The likelihood fits choose the signatures themselves; there is no automatic reduction.");
            }
        }

        private static void RequireShare(double value, string name)
        {
            if (!(value >= 0.0 && value <= 1.0))
            {
                throw new ArgumentOutOfRangeException(name, value, "The value must be in [0, 1].");
            }
        }
    }

    /// <summary>
    /// Fits one catalog to the signatures as sigminer <c>sig_fit(type = "absolute")</c> does, without its rounding to six
    /// decimals. <see cref="BootstrapExposureReplicates(IReadOnlyList{double}, IReadOnlyList{IReadOnlyList{double}}, int, int, BootstrapResampling, RandomStream, SignatureSelection, BootstrapRefit, SigminerFitOptions)"/>
    /// applies the same fit to every resample.
    /// </summary>
    /// <param name="catalog">Observed non-negative, finite per-channel counts.</param>
    /// <param name="signatures">Reference signatures as equal-length channel vectors that add up to 1.</param>
    /// <param name="refit">Fitting method; sigminer's default is "QP".</param>
    /// <param name="fitOptions">Further options; null uses sigminer's defaults.</param>
    /// <returns>One exposure per signature, 0 for those left out; all 0 for an all-zero catalog.</returns>
    /// <remarks>
    /// Differences: sigminer solves the sum-constrained fit with quadprog, which stops when the signatures are linearly
    /// dependent; "likelihood" and "lrt" then count that set as infinitely unlikely. Here such a set has the likelihood of
    /// its best fit. In "likelihood", signatures without weight are left out in the order of the input; in sigminer
    /// rounding errors decide which goes first, and the final set can depend on it.
    /// <para>As in sigminer, "lrt" keeps neither of two signatures that can replace each other: each is tested against a
    /// set that contains the other one.</para>
    /// </remarks>
    /// <exception cref="ArgumentNullException">An argument (or a signature vector) is null.</exception>
    /// <exception cref="ArgumentException">
    /// No signatures, ragged or non-finite signatures, catalog length ≠ channel count, a negative or non-finite count, or
    /// <see cref="SigminerFitOptions.AutoReduce"/> with a likelihood fit.
    /// </exception>
    /// <exception cref="ArgumentOutOfRangeException">An unrecognised enum value or a fit option out of range.</exception>
    public static IReadOnlyList<double> RefitExposures(
        IReadOnlyList<double> catalog,
        IReadOnlyList<IReadOnlyList<double>> signatures,
        BootstrapRefit refit = BootstrapRefit.SumConstrainedLeastSquares,
        SigminerFitOptions? fitOptions = null)
    {
        ArgumentNullException.ThrowIfNull(catalog);
        double[] observed = [.. catalog];
        RequireRefitInput(observed, signatures, refit, fitOptions);
        RequireCounts(observed);
        return Refit(observed, signatures, null, refit, fitOptions);
    }

    /// <summary>
    /// <c>auto_reduce</c> of <c>decompose_NNLS</c> and <c>decompose_QP</c> (R/sig_fit.R). The exposure thresholds apply to
    /// the fit of all signatures in every step. The two similarity limits are parameters for the tests only: with those of
    /// sigminer the search ends with its first step in every case tried.
    /// </summary>
    internal static IReadOnlyList<double> ReducedWeights(
        double[] catalog,
        IReadOnlyList<IReadOnlyList<double>> signatures,
        BootstrapRefit refit,
        double sufficientSimilarity = AutoReduceSufficientSimilarity,
        double minimumGain = AutoReduceMinimumGain)
    {
        IReadOnlyList<double> full = LeastSquaresWeights(catalog, signatures, refit);
        double similarity = CosineSimilarity(ReconstructCatalog(signatures, full), catalog);
        IReadOnlyList<double> reduced = full;
        double total = full.Sum();
        bool searching = similarity < sufficientSimilarity;
        for (int step = 0; searching && step <= 50; step++)
        {
            double threshold = 0.001 + (step * 0.01);
            int[] kept = Enumerable.Range(0, full.Count).Where(j => full[j] / total >= threshold).ToArray();
            if (kept.Length == 0)
            {
                break; // nothing left to fit: sigminer stops with an error of the solver
            }

            reduced = Expand(
                LeastSquaresWeights(catalog, kept.Select(j => signatures[j]).ToArray(), refit), kept, full.Count);
            double updated = CosineSimilarity(ReconstructCatalog(signatures, reduced), catalog);
            searching = updated >= similarity + minimumGain;
            similarity = updated;
        }

        return reduced;
    }

    // run_stepwise (R/sig_fit_refit.R): bidirectional stepwise selection over the multinomial likelihood.
    private static double[] StepwiseLikelihoodWeights(
        double[] catalog, IReadOnlyList<IReadOnlyList<double>> signatures, SigminerFitOptions options)
    {
        var model = new MultinomialModel(catalog, signatures);
        List<int> kept = [.. Enumerable.Range(0, signatures.Count)];
        bool changed = true;
        for (int round = 0; changed && round < StepwiseMaxRounds; round++)
        {
            changed = DropUnneeded(model, kept, options.LikelihoodToKeep);
            changed |= AddBest(model, kept, signatures.Count, options.LikelihoodToAdd);
        }

        return model.Weights(kept);
    }

    // Backward sweep: the cheapest member goes while it costs less than the threshold. A member without weight costs
    // exactly nothing, and the first of several goes first; sigminer compares their costs of ±1e-13 left by rounding.
    private static bool DropUnneeded(MultinomialModel model, List<int> kept, double threshold)
    {
        bool changed = false;
        while (kept.Count > 0)
        {
            double current = model.LogLikelihood(kept);
            double[] weights = model.Weights(kept);
            (int member, double cost) = kept
                .Select(j => (j, weights[j] == 0.0 ? 0.0 : current - model.LogLikelihood(kept.Where(i => i != j))))
                .MinBy(candidate => candidate.Item2);
            if (cost >= threshold)
            {
                break;
            }

            kept.Remove(member);
            changed = true;
        }

        return changed;
    }

    // Forward sweep: the best outsider, if it gains enough.
    private static bool AddBest(MultinomialModel model, List<int> kept, int signatureCount, double threshold)
    {
        int[] outsiders = Enumerable.Range(0, signatureCount).Except(kept).ToArray();
        if (outsiders.Length == 0)
        {
            return false;
        }

        double current = model.LogLikelihood(kept);
        (int outsider, double gain) = outsiders
            .Select(j => (j, model.LogLikelihood(kept.Append(j)) - current))
            .MaxBy(candidate => candidate.Item2);
        if (gain < threshold)
        {
            return false;
        }

        kept.Add(outsider);
        return true;
    }

    // find_minimal_set (R/sig_fit_refit.R): presence tests against all other signatures, then the smallest subset of the
    // present ones that is as good as the full set and has no member to spare.
    private static double[] MinimalLikelihoodRatioWeights(
        double[] catalog, IReadOnlyList<IReadOnlyList<double>> signatures, SigminerFitOptions options)
    {
        var model = new MultinomialModel(catalog, signatures);
        double alpha = options.Significance;
        int[] all = [.. Enumerable.Range(0, signatures.Count)];
        double full = model.LogLikelihood(all);
        int[] present = all
            .Where(j => LikelihoodRatioPValue(full, model.LogLikelihood(all.Where(i => i != j)), 1) < alpha)
            .ToArray();
        IEnumerable<int[]> candidates = present.Length <= ExhaustiveSubsetLimit
            ? Enumerable.Range(0, 1 << present.Length)
                .Select(mask => present.Where((_, bit) => ((mask >> bit) & 1) != 0).ToArray())
            : GrowingSubsets(model, present);
        int[] selected = candidates
            .OrderBy(subset => subset.Length) // stable: ties in the order of the signatures
            .FirstOrDefault(
                subset => LikelihoodRatioPValue(full, model.LogLikelihood(subset), all.Length - subset.Length) >= alpha
                    && subset.All(j => LikelihoodRatioPValue(
                        model.LogLikelihood(subset), model.LogLikelihood(subset.Where(i => i != j)), 1) < alpha),
                present);
        return model.Weights(selected);
    }

    private static List<int[]> GrowingSubsets(MultinomialModel model, int[] present)
    {
        List<int[]> subsets = [[]];
        foreach (int j in present)
        {
            int[] current = subsets[^1];
            int[] extended = [.. current, j];
            subsets.Add(model.LogLikelihood(extended) > model.LogLikelihood(current) ? extended : current);
        }

        return subsets;
    }

    // −2·(ln L(small) − ln L(big)) against χ² with one degree of freedom per signature.
    private static double LikelihoodRatioPValue(double big, double small, int degreesOfFreedom)
    {
        double statistic = 2.0 * (big - small);
        return statistic <= 0.0 || degreesOfFreedom <= 0
            ? 1.0
            : StatisticsHelper.RegularizedGammaQ(0.5 * degreesOfFreedom, 0.5 * statistic);
    }

    private static double[] Expand(IReadOnlyList<double> values, IReadOnlyList<int> positions, int length)
    {
        var expanded = new double[length];
        for (int i = 0; i < positions.Count; i++)
        {
            expanded[positions[i]] = values[i];
        }

        return expanded;
    }

    /// <summary>
    /// The multinomial log-likelihood Σ dₖ·ln pₖ of a catalog under the sum-constrained least-squares fit of a set of
    /// signatures (sigminer <c>.p3_fit_one</c>); the empty set predicts equal channels.
    /// </summary>
    private sealed class MultinomialModel(double[] catalog, IReadOnlyList<IReadOnlyList<double>> signatures)
    {
        private readonly double _burden = catalog.Sum();
        private readonly Dictionary<BigInteger, double> _logLikelihoods = [];

        public double LogLikelihood(IEnumerable<int> set)
        {
            int[] members = [.. set.Order()];
            BigInteger key = members.Aggregate(BigInteger.Zero, (bits, j) => bits | (BigInteger.One << j));
            if (!_logLikelihoods.TryGetValue(key, out double value))
            {
                IReadOnlyList<double> profile = members.Length == 0
                    ? EqualProbabilities(catalog.Length)
                    : ReconstructCatalog(signatures, Weights(members));
                double mass = profile.Sum();
                value = catalog.Zip(profile, (d, p) => d * Math.Log(Math.Max(p / mass, MinimumChannelProbability))).Sum();
                _logLikelihoods[key] = value;
            }

            return value;
        }

        public double[] Weights(IReadOnlyList<int> set) => set.Count == 0
            ? new double[signatures.Count]
            : Expand(
                SumConstrainedWeights(catalog, _burden, set.Select(j => signatures[j]).ToArray()), set, signatures.Count);
    }

    #endregion
}
