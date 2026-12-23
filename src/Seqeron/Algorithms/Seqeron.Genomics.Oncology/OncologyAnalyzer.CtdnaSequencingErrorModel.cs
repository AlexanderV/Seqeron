using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region ctDNA panel test with sequencing errors (ONCO-CTDNA-001)

    /// <summary>
    /// Blood sample and assay parameters of the ctDNA sequencing-error model. The defaults are those of the published
    /// reference program (reiterlab/ctdna 0.1.2 <c>settings.py</c>; Avanzini et al. 2020, <i>Sci. Adv.</i> 6(50):eabc4308).
    /// </summary>
    public sealed record CtDnaAssayModel
    {
        /// <summary>Volume of the blood sample in litres. Default 0.015 (15 mL, Cohen et al. 2018).</summary>
        public double SampleLiters { get; init; } = 0.015;

        /// <summary>Circulating blood volume in litres. Default 5.</summary>
        public double BloodLiters { get; init; } = 5.0;

        /// <summary>Plasma fraction of the blood. Default 0.55.</summary>
        public double PlasmaFraction { get; init; } = 0.55;

        /// <summary>DNA mass of one diploid cell in ng. Default 0.0066 (Heitzer et al. 2019).</summary>
        public double DiploidGenomeNanograms { get; init; } = 0.0066;

        /// <summary>Sequencing error rate per base pair. Default 1e-5.</summary>
        public double SequencingErrorRate { get; init; } = 1.0e-5;

        /// <summary>Fraction of the sampled molecules that is sequenced. Default 0.5 (Chabon et al. 2020).</summary>
        public double SequencingEfficiency { get; init; } = 0.5;

        /// <summary>Gamma shape of the plasma DNA concentration (ng/mL). Default 1.86 (fit to Cohen et al. 2018).</summary>
        public double PlasmaDnaGammaShape { get; init; } = 1.86;

        /// <summary>Gamma scale of the plasma DNA concentration (ng/mL). Default 3.38 (fit to Cohen et al. 2018).</summary>
        public double PlasmaDnaGammaScale { get; init; } = 3.38;

        /// <summary>
        /// Fixed number of normal genome equivalents (one per cell) per mL of plasma, used instead of the gamma
        /// distribution when set. Default <c>null</c>.
        /// </summary>
        public double? NormalGenomeEquivalentsPerMilliliter { get; init; }

        /// <summary>Fraction of the molecules in the bloodstream that is sampled and sequenced.</summary>
        public double SampledFraction => SampleLiters / BloodLiters * SequencingEfficiency;

        internal double PlasmaMilliliters => BloodLiters * PlasmaFraction * 1000;

        internal void Validate()
        {
            ThrowIfNotFinitePositive(SampleLiters, nameof(SampleLiters));
            ThrowIfNotFinitePositive(BloodLiters, nameof(BloodLiters));
            ThrowIfNotFinitePositive(DiploidGenomeNanograms, nameof(DiploidGenomeNanograms));
            ThrowIfNotFinitePositive(PlasmaDnaGammaShape, nameof(PlasmaDnaGammaShape));
            ThrowIfNotFinitePositive(PlasmaDnaGammaScale, nameof(PlasmaDnaGammaScale));
            ThrowIfNotUnitFraction(PlasmaFraction, nameof(PlasmaFraction));
            ThrowIfNotUnitFraction(SequencingErrorRate, nameof(SequencingErrorRate));
            ThrowIfNotUnitFraction(SequencingEfficiency, nameof(SequencingEfficiency));
            ThrowIfNotUnitFraction(SampledFraction, nameof(SampledFraction));
            ThrowIfNotFiniteNonNegative(
                NormalGenomeEquivalentsPerMilliliter ?? 0.0, nameof(NormalGenomeEquivalentsPerMilliliter));
        }

        /// <summary>
        /// Normal genome equivalents per plasma mL at the percentiles 1/r, 2/r, … (r − 1)/r of the plasma DNA
        /// concentration, or the single fixed value.
        /// </summary>
        internal double[] NormalGenomeEquivalentsGrid(int resolution)
        {
            if (NormalGenomeEquivalentsPerMilliliter is { } fixedAmount)
            {
                return [fixedAmount];
            }

            return [.. PercentileGrid(resolution).Select(percentile =>
                StatisticsHelper.GammaQuantile(percentile, PlasmaDnaGammaShape, PlasmaDnaGammaScale) / DiploidGenomeNanograms)];
        }
    }

    /// <summary>
    /// Growth and shedding parameters that turn a tumour size into circulating genome equivalents. The defaults are the
    /// early-stage lung cancer values of Avanzini et al. (2020) (reiterlab/ctdna <c>settings.py</c>).
    /// </summary>
    public sealed record CtDnaSheddingModel
    {
        /// <summary>Cancer cell birth rate b per day. Default 0.14.</summary>
        public double BirthRate { get; init; } = 0.14;

        /// <summary>Cancer cell death rate d per day. Default 0.136.</summary>
        public double DeathRate { get; init; } = 0.136;

        /// <summary>Genome equivalents shed per cell death q_d. Default 1.4e-4.</summary>
        public double SheddingProbabilityPerDeath { get; init; } = 1.4e-4;

        /// <summary>Genome equivalents shed per cell division q_b. Default 0: shedding by dying cells only.</summary>
        public double SheddingProbabilityPerDivision { get; init; }

        /// <summary>Genome equivalents shed by necrosis per cell and day q_n. Default 0.</summary>
        public double NecrosisSheddingRate { get; init; }

        /// <summary>Half-life of cell-free DNA in minutes. Default 30 (Wan et al. 2017).</summary>
        public double HalfLifeMinutes { get; init; } = 30.0;
    }

    /// <summary>
    /// Benign lesions that shed mutant cfDNA and can cause false positives (<c>compute_pval_th</c> of reiterlab/ctdna).
    /// All lesions have the same size; each carries its own mutations on the panel.
    /// </summary>
    /// <param name="LesionCount">Number of lesions (≥ 1).</param>
    /// <param name="CellsPerLesion">Cells per lesion (≥ 0).</param>
    /// <param name="MutationsPerLesion">Mutations of one lesion that the panel covers (≥ 1).</param>
    /// <param name="DeathRate">Cell death rate per day (≥ 0). The lesion does not grow.</param>
    /// <param name="SheddingProbabilityPerDeath">Genome equivalents shed per cell death, in [0, 1].</param>
    public sealed record CtDnaBenignLesions(
        int LesionCount, double CellsPerLesion, int MutationsPerLesion, double DeathRate, double SheddingProbabilityPerDeath)
    {
        /// <summary>Half-life of cell-free DNA in minutes. Default 30.</summary>
        public double HalfLifeMinutes { get; init; } = 30.0;
    }

    /// <summary>
    /// Rule that calls one panel position mutated: either a maximum sequencing-error p-value or a minimum number of
    /// mutant fragments.
    /// </summary>
    public sealed record CtDnaMutationCallRule
    {
        private readonly double _maximumPValue;
        private readonly long _minimumFragments;

        private CtDnaMutationCallRule(double maximumPValue, long minimumFragments)
        {
            _maximumPValue = maximumPValue;
            _minimumFragments = minimumFragments;
        }

        /// <summary>Calls a position whose p-value (<see cref="CalculateCtDnaMutationPValue"/>) is at most the threshold.</summary>
        /// <param name="threshold">Threshold in (0, 1].</param>
        /// <exception cref="ArgumentOutOfRangeException">threshold ∉ (0, 1].</exception>
        public static CtDnaMutationCallRule FromPValue(double threshold)
        {
            if (!(threshold > 0.0 && threshold <= 1.0))
            {
                throw new ArgumentOutOfRangeException(nameof(threshold), threshold, "The p-value threshold must be in (0, 1].");
            }

            return new CtDnaMutationCallRule(threshold, 0);
        }

        /// <summary>Calls a position with at least the given number of mutant fragments.</summary>
        /// <param name="minimumFragments">Number of fragments (≥ 1).</param>
        /// <exception cref="ArgumentOutOfRangeException">minimumFragments &lt; 1.</exception>
        public static CtDnaMutationCallRule FromMutantFragments(long minimumFragments)
        {
            ArgumentOutOfRangeException.ThrowIfLessThan(minimumFragments, 1);
            return new CtDnaMutationCallRule(0.0, minimumFragments);
        }

        /// <summary>Mutant fragments needed for a call among n circulating genomes with background probability p.</summary>
        internal long RequiredFragments(long genomes, double backgroundProbability) =>
            _minimumFragments > 0
                ? _minimumFragments
                : StatisticsHelper.BinomialUpperTailCriticalValue(_maximumPValue, genomes, backgroundProbability);
    }

    /// <summary>Result of <see cref="CalculateCtDnaPanelDetection"/>.</summary>
    /// <param name="Probability">Probability that the panel test is positive.</param>
    /// <param name="RequiredMutantFragments">Mutant fragments a position needs to be called.</param>
    public readonly record struct CtDnaPanelDetection(double Probability, long RequiredMutantFragments);

    /// <summary>
    /// p-value of the null hypothesis that the mutant fragments at a position are sequencing errors:
    /// P(X ≥ k), X ~ Binomial(coverage, error frequency) (<c>calculate_bm_pvalues</c> of reiterlab/ctdna; Avanzini et al. 2020).
    /// </summary>
    /// <param name="mutantFragments">Observed mutant fragments k (≥ 0).</param>
    /// <param name="coverage">Fragments covering the position (≥ k).</param>
    /// <param name="errorFrequency">Frequency of mutant fragments expected from errors, in [0, 1].</param>
    /// <returns>The one-sided p-value (1 for k = 0).</returns>
    /// <exception cref="ArgumentOutOfRangeException">an argument is outside its range.</exception>
    public static double CalculateCtDnaMutationPValue(long mutantFragments, long coverage, double errorFrequency)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(mutantFragments);
        ArgumentOutOfRangeException.ThrowIfLessThan(coverage, mutantFragments);
        ThrowIfNotUnitFraction(errorFrequency, nameof(errorFrequency));
        return StatisticsHelper.BinomialUpperTail(mutantFragments, coverage, errorFrequency);
    }

    /// <summary>
    /// Probability that a sequencing panel detects a tumour when both true mutant fragments and sequencing errors can
    /// produce calls (<c>calculate_detection_probability</c> of reiterlab/ctdna; Avanzini et al. 2020). With T tumour and
    /// N normal genome equivalents (cells) in the bloodstream there are n = 2(N + T) genomes and the tumour allele fraction is
    /// v = T/n. A position mutated in the tumour yields a sequenced mutant fragment per genome with probability
    /// f·[(1 − v)·e + v·(1 − e)], any other position with f·e (f sampled fraction, e error rate). A position is called
    /// when its binomial fragment count reaches the rule's requirement, and the test is positive when at least
    /// <paramref name="requiredMutations"/> positions are called.
    /// </summary>
    /// <remarks>
    /// Differs from the reference program where its p-value branch is wrong: for thresholds below its internal
    /// fragment cap (around 1e-13) its <c>argmin</c> falls back to one required fragment, e.g. probability 1 at a
    /// threshold of 1e-20. Here the true critical value is used.
    /// </remarks>
    /// <param name="panelSize">Number of sequenced positions (≥ 1).</param>
    /// <param name="coveredTumorMutations">Clonal tumour mutations covered by the panel (0 … panelSize).</param>
    /// <param name="tumorGenomeEquivalents">Mutant tumour genome equivalents T in the bloodstream (≥ 0).</param>
    /// <param name="normalGenomeEquivalents">Normal genome equivalents N in the bloodstream (≥ 0).</param>
    /// <param name="sampledFraction">Fraction f of the circulating genomes that is sequenced, in [0, 1].</param>
    /// <param name="sequencingErrorRate">Error rate e per base pair, in [0, 1].</param>
    /// <param name="callRule">Rule that calls a single position.</param>
    /// <param name="requiredMutations">Called positions needed for a positive test (≥ 1). Default 1.</param>
    /// <returns>Detection probability and the number of mutant fragments a call requires.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="callRule"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">an argument is outside its range.</exception>
    public static CtDnaPanelDetection CalculateCtDnaPanelDetection(
        int panelSize,
        int coveredTumorMutations,
        long tumorGenomeEquivalents,
        long normalGenomeEquivalents,
        double sampledFraction,
        double sequencingErrorRate,
        CtDnaMutationCallRule callRule,
        int requiredMutations = 1)
    {
        ArgumentNullException.ThrowIfNull(callRule);
        ValidatePanel(panelSize, coveredTumorMutations, requiredMutations);
        ValidateGenomeEquivalents(tumorGenomeEquivalents, nameof(tumorGenomeEquivalents));
        ValidateGenomeEquivalents(normalGenomeEquivalents, nameof(normalGenomeEquivalents));
        ThrowIfNotUnitFraction(sampledFraction, nameof(sampledFraction));
        ThrowIfNotUnitFraction(sequencingErrorRate, nameof(sequencingErrorRate));

        long genomes = 2 * (normalGenomeEquivalents + tumorGenomeEquivalents);
        double tumorVaf = genomes == 0 ? 0.0 : (double)tumorGenomeEquivalents / genomes;
        double background = sampledFraction * sequencingErrorRate;
        double mutated = MutantFragmentProbability(sampledFraction, tumorVaf, sequencingErrorRate);

        long fragments = callRule.RequiredFragments(genomes, background);
        double probability = ProbabilityOfCalledPositions(
            requiredMutations,
            coveredTumorMutations, StatisticsHelper.BinomialUpperTail(fragments, genomes, mutated),
            panelSize - coveredTumorMutations, StatisticsHelper.BinomialUpperTail(fragments, genomes, background));
        return new CtDnaPanelDetection(probability, fragments);
    }

    /// <summary>
    /// Specificity of the panel test in people without a tumour, averaged over the percentiles of the plasma DNA
    /// concentration (<c>calculate_specificity</c> of reiterlab/ctdna; Avanzini et al. 2020).
    /// </summary>
    /// <param name="panelSize">Number of sequenced positions (≥ 1).</param>
    /// <param name="callRule">Rule that calls a single position.</param>
    /// <param name="requiredMutations">Called positions needed for a positive test (≥ 1). Default 1.</param>
    /// <param name="assay">Sample and assay parameters; <c>null</c> uses the published defaults.</param>
    /// <param name="resolution">The concentration is evaluated at the percentiles i/resolution (≥ 2). Default 100.</param>
    /// <returns>Specificity in [0, 1].</returns>
    /// <exception cref="ArgumentNullException"><paramref name="callRule"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">an argument is outside its range.</exception>
    public static double CalculateCtDnaSpecificity(
        int panelSize,
        CtDnaMutationCallRule callRule,
        int requiredMutations = 1,
        CtDnaAssayModel? assay = null,
        int resolution = 100) =>
        1.0 - MeanPositiveProbability(panelSize, 0, [0L], callRule, requiredMutations, assay, resolution);

    /// <summary>
    /// Sensitivity of the panel test for a tumour of the given size, averaged over the percentiles of the
    /// Poisson-distributed circulating tumour genome equivalents (mean <see cref="ExpectedCirculatingTumorGenomes"/>) and of
    /// the plasma DNA concentration (<c>calculate_sensitivity</c> of reiterlab/ctdna; Avanzini et al. 2020).
    /// </summary>
    /// <param name="tumorCells">Tumour size in cells (≥ 0; about 1e9 per cm³).</param>
    /// <param name="panelSize">Number of sequenced positions (≥ 1).</param>
    /// <param name="coveredTumorMutations">Clonal tumour mutations covered by the panel (0 … panelSize).</param>
    /// <param name="callRule">Rule that calls a single position.</param>
    /// <param name="requiredMutations">Called positions needed for a positive test (≥ 1). Default 1.</param>
    /// <param name="shedding">Growth and shedding parameters; <c>null</c> uses the published lung cancer defaults.</param>
    /// <param name="assay">Sample and assay parameters; <c>null</c> uses the published defaults.</param>
    /// <param name="resolution">Both distributions are evaluated at the percentiles i/resolution (≥ 2). Default 100.</param>
    /// <returns>Sensitivity in [0, 1].</returns>
    /// <exception cref="ArgumentNullException"><paramref name="callRule"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">an argument is outside its range.</exception>
    public static double CalculateCtDnaSensitivity(
        double tumorCells,
        int panelSize,
        int coveredTumorMutations,
        CtDnaMutationCallRule callRule,
        int requiredMutations = 1,
        CtDnaSheddingModel? shedding = null,
        CtDnaAssayModel? assay = null,
        int resolution = 100)
    {
        double mean = ExpectedCirculatingTumorGenomes(tumorCells, shedding);
        long[] tumorGenomes = [.. PercentileGrid(resolution).Select(p => StatisticsHelper.PoissonQuantile(p, mean))];
        return MeanPositiveProbability(
            panelSize, coveredTumorMutations, tumorGenomes, callRule, requiredMutations, assay, resolution);
    }

    /// <summary>
    /// Sensitivity of the panel test for a fixed number of circulating tumour genome equivalents, averaged over the
    /// percentiles of the plasma DNA concentration (<c>calculate_sensitivity(hge_tumors=…)</c> of reiterlab/ctdna).
    /// </summary>
    /// <param name="tumorGenomeEquivalents">Mutant tumour genome equivalents in the bloodstream (≥ 0).</param>
    /// <param name="panelSize">Number of sequenced positions (≥ 1).</param>
    /// <param name="coveredTumorMutations">Clonal tumour mutations covered by the panel (0 … panelSize).</param>
    /// <param name="callRule">Rule that calls a single position.</param>
    /// <param name="requiredMutations">Called positions needed for a positive test (≥ 1). Default 1.</param>
    /// <param name="assay">Sample and assay parameters; <c>null</c> uses the published defaults.</param>
    /// <param name="resolution">The concentration is evaluated at the percentiles i/resolution (≥ 2). Default 100.</param>
    /// <returns>Sensitivity in [0, 1].</returns>
    /// <exception cref="ArgumentNullException"><paramref name="callRule"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">an argument is outside its range.</exception>
    public static double CalculateCtDnaSensitivityForGenomeEquivalents(
        long tumorGenomeEquivalents,
        int panelSize,
        int coveredTumorMutations,
        CtDnaMutationCallRule callRule,
        int requiredMutations = 1,
        CtDnaAssayModel? assay = null,
        int resolution = 100) =>
        MeanPositiveProbability(
            panelSize, coveredTumorMutations, [tumorGenomeEquivalents], callRule, requiredMutations, assay, resolution);

    /// <summary>
    /// Mean number of tumour genome equivalents in the bloodstream for a tumour of M cells:
    /// M·λ / (ε + b − d), with shedding rate λ = d·q_d + q_n + b·q_b (apoptosis, necrosis, division) and cfDNA elimination
    /// rate ε = ln 2 / half-life in days (Avanzini et al. 2020, Eq. 1 and its generalisation). Holds for M ≫ 1 and λ ≪ 1.
    /// </summary>
    /// <param name="tumorCells">Tumour size M in cells (finite, ≥ 0).</param>
    /// <param name="shedding">Growth and shedding parameters; <c>null</c> uses the published lung cancer defaults.</param>
    /// <returns>The Poisson mean of the circulating tumour genome equivalents.</returns>
    /// <exception cref="ArgumentOutOfRangeException">
    /// an argument is outside its range, or the net rate ε + b − d is not positive.
    /// </exception>
    public static double ExpectedCirculatingTumorGenomes(double tumorCells, CtDnaSheddingModel? shedding = null)
    {
        shedding ??= new CtDnaSheddingModel();
        ThrowIfNotFiniteNonNegative(tumorCells, nameof(tumorCells));
        ThrowIfNotFiniteNonNegative(shedding.BirthRate, nameof(shedding.BirthRate));
        ThrowIfNotFiniteNonNegative(shedding.DeathRate, nameof(shedding.DeathRate));
        ThrowIfNotUnitFraction(shedding.SheddingProbabilityPerDeath, nameof(shedding.SheddingProbabilityPerDeath));
        ThrowIfNotUnitFraction(shedding.SheddingProbabilityPerDivision, nameof(shedding.SheddingProbabilityPerDivision));
        ThrowIfNotFiniteNonNegative(shedding.NecrosisSheddingRate, nameof(shedding.NecrosisSheddingRate));
        ThrowIfNotFinitePositive(shedding.HalfLifeMinutes, nameof(shedding.HalfLifeMinutes));

        double eliminationRate = Math.Log(2) / (shedding.HalfLifeMinutes / MinutesPerDay);
        double netRate = shedding.BirthRate - shedding.DeathRate + eliminationRate;
        if (netRate <= 0.0)
        {
            throw new ArgumentOutOfRangeException(
                nameof(shedding), netRate, "The elimination rate plus the net growth rate must be positive.");
        }

        double sheddingRate = (shedding.SheddingProbabilityPerDeath * shedding.DeathRate) + shedding.NecrosisSheddingRate
            + (shedding.SheddingProbabilityPerDivision * shedding.BirthRate);
        return tumorCells * sheddingRate / netRate;
    }

    /// <summary>
    /// Computes the p-value threshold for calling a panel position (<see cref="CtDnaMutationCallRule.FromPValue"/>) that
    /// keeps the false-positive rate of the panel test at or below the requested rate, averaged over the percentiles of
    /// the plasma DNA concentration (<c>compute_pval_th</c> of reiterlab/ctdna; Avanzini et al. 2020). False positives come
    /// from sequencing errors and, optionally, from mutations shed by benign lesions.
    /// </summary>
    /// <remarks>
    /// The attainable p-values are P(X ≥ k) for every fragment count k and concentration; the result is the largest one
    /// whose false-positive rate does not exceed the limit (the largest p-value of all if none exceeds it). The reference
    /// program caps k by the sequencing error rate alone. With strongly shedding benign lesions that cap is too low, and it
    /// then returns its largest p-value, which can make every test positive; here k is extended until the result is exact.
    /// </remarks>
    /// <param name="falsePositiveRate">Allowed false-positive rate, in (0, 1): per year if a sampling interval is given, otherwise per test.</param>
    /// <param name="panelSize">Number of sequenced positions (≥ 1).</param>
    /// <param name="requiredMutations">Called positions needed for a positive test (≥ 1). Default 1.</param>
    /// <param name="assay">Sample and assay parameters; <c>null</c> uses the published defaults.</param>
    /// <param name="samplingIntervalDays">Days between repeated tests; the annual rate is divided by 365/interval. <c>null</c> = a single test.</param>
    /// <param name="benignLesions">Benign lesions, or <c>null</c> for none.</param>
    /// <param name="resolution">The concentration is evaluated at the percentiles i/resolution (≥ 2). Default 1000.</param>
    /// <returns>The p-value threshold in (0, 1].</returns>
    /// <exception cref="ArgumentOutOfRangeException">an argument is outside its range.</exception>
    /// <exception cref="InvalidOperationException">No representable p-value threshold keeps the false-positive rate within the limit.</exception>
    public static double CalculateCtDnaPValueThreshold(
        double falsePositiveRate,
        int panelSize,
        int requiredMutations = 1,
        CtDnaAssayModel? assay = null,
        double? samplingIntervalDays = null,
        CtDnaBenignLesions? benignLesions = null,
        int resolution = 1000)
    {
        if (!(falsePositiveRate > 0.0 && falsePositiveRate < 1.0))
        {
            throw new ArgumentOutOfRangeException(
                nameof(falsePositiveRate), falsePositiveRate, "The false-positive rate must be in (0, 1).");
        }

        double ratePerTest = falsePositiveRate;
        if (samplingIntervalDays is { } interval)
        {
            ThrowIfNotFinitePositive(interval, nameof(samplingIntervalDays));
            ratePerTest = falsePositiveRate / (DaysPerYear / interval);
        }

        assay ??= new CtDnaAssayModel();
        assay.Validate();
        int benignMutations = ValidateBenignLesions(benignLesions);
        ValidatePanel(panelSize, benignMutations, requiredMutations);

        double background = assay.SampledFraction * assay.SequencingErrorRate;
        (long Genomes, double BenignProbability)[] backgrounds = [.. assay.NormalGenomeEquivalentsGrid(resolution)
            .Select(perMilliliter => BackgroundAt(perMilliliter, assay, benignLesions))];

        double FalsePositiveRateAt(double threshold)
        {
            double sum = 0.0;
            foreach ((long genomes, double benignProbability) in backgrounds)
            {
                long fragments = StatisticsHelper.BinomialUpperTailCriticalValue(threshold, genomes, background);
                sum += ProbabilityOfCalledPositions(
                    requiredMutations,
                    benignMutations, StatisticsHelper.BinomialUpperTail(fragments, genomes, benignProbability),
                    panelSize - benignMutations, StatisticsHelper.BinomialUpperTail(fragments, genomes, background));
            }

            return sum / backgrounds.Length;
        }

        // Without molecules or errors every mutant fragment has p = 0, so every threshold calls it.
        if (backgrounds.All(b => StatisticsHelper.BinomialUpperTail(1, b.Genomes, background) == 0.0))
        {
            return FalsePositiveRateAt(1.0) <= ratePerTest ? 1.0 : throw UnreachableFalsePositiveRate();
        }

        long maxFragments = InitialMaxFragments;
        while (true)
        {
            double[] candidates = [.. backgrounds
                .SelectMany(b => AttainablePValues(b.Genomes, background, maxFragments))
                .Distinct().Order()];

            // FalsePositiveRateAt is non-decreasing: find how many candidates respect the limit.
            int low = 0, high = candidates.Length;
            while (low < high)
            {
                int middle = low + (high - low) / 2;
                if (FalsePositiveRateAt(candidates[middle]) <= ratePerTest) low = middle + 1;
                else high = middle;
            }

            // Counts above maxFragments have p-values below this bound, so a result at or above it is final.
            double omittedBound = backgrounds.Max(b => StatisticsHelper.BinomialUpperTail(maxFragments + 1, b.Genomes, background));
            if (low > 0 && candidates[low - 1] >= omittedBound)
            {
                return candidates[low - 1];
            }

            if (omittedBound == 0.0)
            {
                throw UnreachableFalsePositiveRate();
            }

            maxFragments *= 2;
        }
    }

    private static InvalidOperationException UnreachableFalsePositiveRate() => new(
        "No p-value threshold keeps the false-positive rate within the requested limit; "
        + "require more mutations or a fragment count instead.");

    private const double DaysPerYear = 365.0;

    private const long InitialMaxFragments = 16;

    private static IEnumerable<double> AttainablePValues(long genomes, double background, long maxFragments)
    {
        for (long fragments = 1; fragments <= maxFragments; fragments++)
        {
            double pValue = StatisticsHelper.BinomialUpperTail(fragments, genomes, background);
            if (pValue <= 0.0)
            {
                yield break;
            }

            yield return pValue;
        }
    }

    /// <summary>
    /// Genomes in the bloodstream (normal plus benign) and the mutant-fragment probability at a benign-lesion position.
    /// </summary>
    private static (long Genomes, double BenignProbability) BackgroundAt(
        double normalPerMilliliter, CtDnaAssayModel assay, CtDnaBenignLesions? lesions)
    {
        // The reference rounds here after doubling, but before doubling in its specificity and sensitivity.
        long normal = RoundGenomeCount(2.0 * normalPerMilliliter * assay.PlasmaMilliliters);
        if (lesions is null)
        {
            return (normal, 0.0);
        }

        double shedPerLesion = ExpectedCirculatingTumorGenomes(lesions.CellsPerLesion, new CtDnaSheddingModel
        {
            BirthRate = lesions.DeathRate, // no net growth
            DeathRate = lesions.DeathRate,
            SheddingProbabilityPerDeath = lesions.SheddingProbabilityPerDeath,
            HalfLifeMinutes = lesions.HalfLifeMinutes,
        });
        long genomes = normal + 2L * lesions.LesionCount * RoundGenomeCount(shedPerLesion);
        double vaf = genomes == 0 ? 0.0 : shedPerLesion / genomes;
        return (genomes, MutantFragmentProbability(assay.SampledFraction, Math.Min(1.0, vaf), assay.SequencingErrorRate));
    }

    /// <summary>Checks the lesion description and returns the number of panel positions mutated in benign lesions.</summary>
    private static int ValidateBenignLesions(CtDnaBenignLesions? lesions)
    {
        if (lesions is null)
        {
            return 0;
        }

        ArgumentOutOfRangeException.ThrowIfLessThan(lesions.LesionCount, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(lesions.MutationsPerLesion, 1);
        long positions = (long)lesions.LesionCount * lesions.MutationsPerLesion;
        ArgumentOutOfRangeException.ThrowIfGreaterThan(positions, int.MaxValue);
        return (int)positions;
    }

    /// <summary>
    /// Positive predictive value TPR·π / (FPR·(1 − π) + TPR·π) of a test (<c>calculate_ppv</c> of reiterlab/ctdna).
    /// </summary>
    /// <param name="falsePositiveRate">FPR = 1 − specificity, in [0, 1].</param>
    /// <param name="sensitivity">TPR, in [0, 1].</param>
    /// <param name="prevalence">Prevalence or incidence π, in [0, 1].</param>
    /// <returns>The PPV, or NaN when no positive test can occur.</returns>
    /// <exception cref="ArgumentOutOfRangeException">an argument is outside [0, 1].</exception>
    public static double CalculatePositivePredictiveValue(double falsePositiveRate, double sensitivity, double prevalence)
    {
        ThrowIfNotUnitFraction(falsePositiveRate, nameof(falsePositiveRate));
        ThrowIfNotUnitFraction(sensitivity, nameof(sensitivity));
        ThrowIfNotUnitFraction(prevalence, nameof(prevalence));
        double truePositives = sensitivity * prevalence;
        return truePositives / (falsePositiveRate * (1.0 - prevalence) + truePositives);
    }

    /// <summary>
    /// Negative predictive value SP·(1 − π) / (SP·(1 − π) + (1 − TPR)·π) of a test (<c>calculate_npv</c> of reiterlab/ctdna).
    /// </summary>
    /// <param name="specificity">SP, in [0, 1].</param>
    /// <param name="sensitivity">TPR, in [0, 1].</param>
    /// <param name="prevalence">Prevalence or incidence π, in [0, 1].</param>
    /// <returns>The NPV, or NaN when no negative test can occur.</returns>
    /// <exception cref="ArgumentOutOfRangeException">an argument is outside [0, 1].</exception>
    public static double CalculateNegativePredictiveValue(double specificity, double sensitivity, double prevalence)
    {
        ThrowIfNotUnitFraction(specificity, nameof(specificity));
        ThrowIfNotUnitFraction(sensitivity, nameof(sensitivity));
        ThrowIfNotUnitFraction(prevalence, nameof(prevalence));
        double trueNegatives = specificity * (1.0 - prevalence);
        return trueNegatives / (trueNegatives + (1.0 - sensitivity) * prevalence);
    }

    private const double MinutesPerDay = 60.0 * 24.0;

    /// <summary>Largest accepted genome-equivalent count; keeps 2(N + T) exactly representable as a double.</summary>
    private const long MaxGenomeEquivalents = 1L << 50;

    /// <summary>Mean probability of a positive test over all pairs of tumour amount and normal cfDNA amount.</summary>
    private static double MeanPositiveProbability(
        int panelSize,
        int coveredTumorMutations,
        IReadOnlyList<long> tumorGenomeEquivalents,
        CtDnaMutationCallRule callRule,
        int requiredMutations,
        CtDnaAssayModel? assay,
        int resolution)
    {
        assay ??= new CtDnaAssayModel();
        assay.Validate();

        double[] normalGrid = assay.NormalGenomeEquivalentsGrid(resolution);
        double sum = 0.0;
        foreach (double normalPerMilliliter in normalGrid)
        {
            long normal = RoundGenomeCount(normalPerMilliliter * assay.PlasmaMilliliters);
            foreach (long tumor in tumorGenomeEquivalents)
            {
                sum += CalculateCtDnaPanelDetection(
                    panelSize, coveredTumorMutations, tumor, normal, assay.SampledFraction,
                    assay.SequencingErrorRate, callRule, requiredMutations).Probability;
            }
        }

        return sum / (normalGrid.Length * tumorGenomeEquivalents.Count);
    }

    /// <summary>
    /// P(at least r positions are called) for two independent groups of positions, by the number i &lt; r of calls in the
    /// first group: Σ P(X₁ = i)·P(X₂ ≥ r − i) + P(X₁ ≥ r).
    /// </summary>
    private static double ProbabilityOfCalledPositions(
        int required, long firstPositions, double firstCallProbability, long otherPositions, double otherCallProbability)
    {
        double probability = StatisticsHelper.BinomialUpperTail(required, firstPositions, firstCallProbability);
        for (int called = 0; called < required && called <= firstPositions; called++)
        {
            probability += Math.Exp(StatisticsHelper.BinomialLogDensity(called, firstPositions, firstCallProbability))
                * StatisticsHelper.BinomialUpperTail(required - called, otherPositions, otherCallProbability);
        }

        return Math.Min(1.0, probability);
    }

    /// <summary>Probability that a circulating genome gives a sequenced mutant fragment: f·[(1 − v)·e + v·(1 − e)].</summary>
    private static double MutantFragmentProbability(double sampledFraction, double vaf, double errorRate) =>
        sampledFraction * ((1.0 - vaf) * errorRate + vaf * (1.0 - errorRate));

    /// <summary>The percentiles 1/r, 2/r, … (r − 1)/r as numpy <c>linspace(1/r, 1 − 1/r, r − 1)</c>.</summary>
    private static double[] PercentileGrid(int resolution)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(resolution, 2);
        double first = 1.0 / resolution, last = 1.0 - first;
        int count = resolution - 1;
        double step = count > 1 ? (last - first) / (count - 1) : 0.0;
        return [.. Enumerable.Range(0, count).Select(i => i == count - 1 && count > 1 ? last : first + i * step)];
    }

    /// <summary>Rounds half to even (numpy <c>rint</c>) and checks the range.</summary>
    private static long RoundGenomeCount(double genomes)
    {
        double rounded = Math.Round(genomes, MidpointRounding.ToEven);
        if (!(rounded >= 0.0 && rounded <= MaxGenomeEquivalents))
        {
            throw new ArgumentOutOfRangeException(nameof(genomes), genomes, "The number of circulating genomes is out of range.");
        }

        return (long)rounded;
    }

    private static void ValidatePanel(int panelSize, int coveredMutations, int requiredMutations)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(panelSize, 1);
        ArgumentOutOfRangeException.ThrowIfNegative(coveredMutations);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(coveredMutations, panelSize);
        ArgumentOutOfRangeException.ThrowIfLessThan(requiredMutations, 1);
    }

    private static void ValidateGenomeEquivalents(long value, string name)
    {
        if (value < 0 || value > MaxGenomeEquivalents)
        {
            throw new ArgumentOutOfRangeException(name, value, "Genome equivalents must be in [0, 2^50].");
        }
    }

    private static void ThrowIfNotUnitFraction(double value, string name)
    {
        if (!(value >= 0.0 && value <= 1.0))
        {
            throw new ArgumentOutOfRangeException(name, value, "The value must be in [0, 1].");
        }
    }

    private static void ThrowIfNotFinitePositive(double value, string name)
    {
        if (!double.IsFinite(value) || value <= 0.0)
        {
            throw new ArgumentOutOfRangeException(name, value, "The value must be finite and positive.");
        }
    }

    private static void ThrowIfNotFiniteNonNegative(double value, string name)
    {
        if (!double.IsFinite(value) || value < 0.0)
        {
            throw new ArgumentOutOfRangeException(name, value, "The value must be finite and non-negative.");
        }
    }

    #endregion
}
