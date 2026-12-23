using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Population;

/// <summary>
/// Provides algorithms for population genetics analysis.
/// </summary>
public static class PopulationGeneticsAnalyzer
{
    #region Records and Types

    /// <summary>
    /// Represents a genetic variant with allele frequencies.
    /// </summary>
    public readonly record struct Variant(
        string Id,
        string Chromosome,
        int Position,
        string ReferenceAllele,
        string AlternateAllele,
        double AlleleFrequency,
        int SampleCount);

    /// <summary>
    /// Represents population diversity statistics.
    /// </summary>
    public readonly record struct DiversityStatistics(
        double NucleotideDiversity,
        double WattersonTheta,
        double TajimasD,
        int SegregratingSites,
        int SampleSize,
        double HeterozygosityObserved,
        double HeterozygosityExpected,
        double HeterozygosityExpectedUnbiased,
        int AnalyzedSites);

    /// <summary>
    /// Tajima's D with its standard-normal and beta-distribution P-values.
    /// </summary>
    public readonly record struct TajimaTestResult(
        double D,
        double PValueNormal,
        double PValueBeta);

    /// <summary>
    /// Represents F-statistics for population structure.
    /// </summary>
    public readonly record struct FStatistics(
        double Fst,
        double Fis,
        double Fit,
        string Population1,
        string Population2);

    /// <summary>
    /// Represents Hardy-Weinberg equilibrium test result.
    /// </summary>
    public readonly record struct HardyWeinbergResult(
        string VariantId,
        int ObservedAA,
        int ObservedAa,
        int Observedaa,
        double ExpectedAA,
        double ExpectedAa,
        double Expectedaa,
        double ChiSquare,
        double PValue,
        bool InEquilibrium);

    /// <summary>
    /// How <see cref="TestHardyWeinberg"/> computes its p-value.
    /// </summary>
    public enum HardyWeinbergMethod
    {
        /// <summary>Pearson χ² goodness-of-fit, 1 degree of freedom (asymptotic).</summary>
        ChiSquare = 0,

        /// <summary>Exact test conditional on allele counts (Wigginton, Cutler &amp; Abecasis 2005).</summary>
        Exact = 1,

        /// <summary>Exact test with the mid-p adjustment (Graffelman &amp; Moreno 2013).</summary>
        ExactMidP = 2,
    }

    /// <summary>
    /// Represents linkage disequilibrium between two variants.
    /// </summary>
    public readonly record struct LinkageDisequilibrium(
        string Variant1,
        string Variant2,
        double DPrime,
        double RSquared,
        double Distance);

    /// <summary>
    /// Represents a haplotype block.
    /// </summary>
    public readonly record struct HaplotypeBlock(
        int Start,
        int End,
        IReadOnlyList<string> Variants,
        IReadOnlyList<(string Haplotype, double Frequency)> Haplotypes);

    /// <summary>
    /// Represents selection scan result.
    /// </summary>
    public readonly record struct SelectionSignal(
        string Region,
        int Start,
        int End,
        double Score,
        string TestType,
        double PValue,
        string Interpretation);

    /// <summary>
    /// Holds the unstandardized integrated haplotype score for a focal SNP together with
    /// its component integrated EHH areas and the derived allele frequency used for
    /// frequency-binned standardization (Voight et al. 2006).
    /// </summary>
    /// <param name="UnstandardizedIHS">ln(iHH_A / iHH_D) per Voight et al. (2006).</param>
    /// <param name="IhhAncestral">Integrated EHH (area under EHH curve) for the ancestral allele.</param>
    /// <param name="IhhDerived">Integrated EHH (area under EHH curve) for the derived allele.</param>
    /// <param name="DerivedAlleleFrequency">Frequency of the derived (core) allele in the sample.</param>
    public readonly record struct IhsResult(
        double UnstandardizedIHS,
        double IhhAncestral,
        double IhhDerived,
        double DerivedAlleleFrequency);

    /// <summary>
    /// Summarizes a genome-wide selection scan window: the fraction of SNPs whose
    /// absolute standardized iHS exceeds the extreme threshold (|iHS| &gt; 2) per
    /// Voight et al. (2006).
    /// </summary>
    public readonly record struct SelectionScanWindow(
        int WindowIndex,
        int SnpCount,
        int ExtremeCount,
        double ProportionExtreme);

    /// <summary>
    /// Represents ancestry proportion.
    /// </summary>
    public readonly record struct AncestryProportion(
        string IndividualId,
        IReadOnlyDictionary<string, double> Proportions);

    #endregion

    #region Allele Frequency Calculations

    // PLINK 1.9 plink_common.h SMALL_EPSILON (2^-44). enforce_minor_allele_thresholds()
    // (plink_filter.c) widens the --maf / --max-maf bounds by this relative amount, so that
    // e.g. allele frequency 0.9 (1 - 0.9 = 0.09999999999999998) passes --maf 0.1 like 0.1 does.
    private const double MafThresholdRelativeTolerance = 1.0 / (1L << 44);

    /// <summary>
    /// Definition of the minor allele frequency at a locus with more than two alleles.
    /// All definitions coincide at a biallelic locus.
    /// </summary>
    public enum MinorAlleleDefinition
    {
        /// <summary>Frequency of the second most common allele (dbSNP / textbook MAF).</summary>
        SecondMostCommon,

        /// <summary>1 minus the major allele frequency (PLINK 2 <c>--maf</c> default, "nonmajor").</summary>
        NonMajor
    }

    /// <summary>
    /// Calculates the two allele frequencies of a biallelic diploid locus from genotype counts:
    /// p = (2·AA + Aa) / 2N, q = (2·aa + Aa) / 2N.
    /// </summary>
    /// <returns>
    /// (p, q) for the alleles the caller labelled major and minor (they are not re-ordered).
    /// With no genotyped individual both frequencies are undefined (<see cref="double.NaN"/>),
    /// as in scikit-allel <c>to_frequencies</c> and PLINK <c>--freq</c> ("NA").
    /// </returns>
    /// <exception cref="ArgumentOutOfRangeException">
    /// Thrown when any genotype count is negative.
    /// </exception>
    public static (double MajorFreq, double MinorFreq) CalculateAlleleFrequencies(
        int homozygousMajor,
        int heterozygous,
        int homozygousMinor)
    {
        if (homozygousMajor < 0)
            throw new ArgumentOutOfRangeException(nameof(homozygousMajor), homozygousMajor, "Genotype count cannot be negative.");
        if (heterozygous < 0)
            throw new ArgumentOutOfRangeException(nameof(heterozygous), heterozygous, "Genotype count cannot be negative.");
        if (homozygousMinor < 0)
            throw new ArgumentOutOfRangeException(nameof(homozygousMinor), homozygousMinor, "Genotype count cannot be negative.");

        long totalAlleles = 2L * ((long)homozygousMajor + heterozygous + homozygousMinor);

        if (totalAlleles == 0)
            return (double.NaN, double.NaN);

        long majorAlleles = 2L * homozygousMajor + heterozygous;
        long minorAlleles = 2L * homozygousMinor + heterozygous;

        return ((double)majorAlleles / totalAlleles, (double)minorAlleles / totalAlleles);
    }

    /// <summary>
    /// Calculates the frequency of every allele at a (multi-allelic, any-ploidy) locus from
    /// per-individual genotype calls, as scikit-allel <c>count_alleles().to_frequencies()</c>.
    /// </summary>
    /// <param name="genotypeCalls">
    /// One call per individual: the allele indices it carries (0 = reference, 1.. = alternates,
    /// as in VCF <c>GT</c>). A negative index is a missing allele and is excluded from the
    /// allele number.
    /// </param>
    /// <returns>
    /// Element <c>i</c> is the frequency of allele index <c>i</c>, up to the highest observed
    /// index. Empty when no allele was called.
    /// </returns>
    public static IReadOnlyList<double> CalculateAlleleFrequencies(
        IEnumerable<IReadOnlyList<int>> genotypeCalls)
    {
        ArgumentNullException.ThrowIfNull(genotypeCalls);

        var counts = new SortedDictionary<int, long>();
        long alleleNumber = 0;

        foreach (var call in genotypeCalls)
        {
            if (call is null)
                throw new ArgumentException("A genotype call cannot be null.", nameof(genotypeCalls));
            foreach (int allele in call)
            {
                if (allele < 0)
                    continue;
                counts[allele] = counts.GetValueOrDefault(allele) + 1;
                alleleNumber++;
            }
        }

        if (alleleNumber == 0)
            return Array.Empty<double>();

        var frequencies = new double[checked(counts.Keys.Last() + 1)];
        foreach (var (allele, count) in counts)
            frequencies[allele] = (double)count / alleleNumber;

        return frequencies;
    }

    /// <summary>
    /// Calculates the minor allele frequency (MAF) of a biallelic diploid locus from genotype
    /// dosages (alternate-allele copies).
    /// </summary>
    /// <param name="genotypes">
    /// 0 = homozygous reference, 1 = heterozygous, 2 = homozygous alternate. A negative value
    /// is a missing call and is excluded from the allele number (scikit-allel / PLINK).
    /// </param>
    /// <returns>
    /// MAF in [0, 0.5]; <see cref="double.NaN"/> when there is no called genotype.
    /// </returns>
    /// <exception cref="ArgumentOutOfRangeException">A dosage greater than 2.</exception>
    public static double CalculateMAF(IEnumerable<int> genotypes)
    {
        ArgumentNullException.ThrowIfNull(genotypes);

        long totalAlleles = 0;
        long altAlleles = 0;

        foreach (int genotype in genotypes)
        {
            if (genotype < 0)
                continue;
            if (genotype > 2)
                throw new ArgumentOutOfRangeException(nameof(genotypes), genotype,
                    "A diploid biallelic genotype is 0, 1 or 2 (negative = missing).");
            totalAlleles += 2;
            altAlleles += genotype;
        }

        if (totalAlleles == 0)
            return double.NaN;

        // Fold on the integer counts: 1 - f in floating point is not the exact complement.
        return (double)Math.Min(altAlleles, totalAlleles - altAlleles) / totalAlleles;
    }

    /// <summary>
    /// Calculates the minor allele frequency of a multi-allelic locus from per-individual
    /// genotype calls (see <see cref="CalculateAlleleFrequencies(IEnumerable{IReadOnlyList{int}})"/>).
    /// </summary>
    /// <returns>
    /// The MAF under <paramref name="definition"/>; 0 for a monomorphic locus;
    /// <see cref="double.NaN"/> when no allele was called.
    /// </returns>
    public static double CalculateMultiallelicMAF(
        IEnumerable<IReadOnlyList<int>> genotypeCalls,
        MinorAlleleDefinition definition = MinorAlleleDefinition.SecondMostCommon)
    {
        var frequencies = CalculateAlleleFrequencies(genotypeCalls);

        if (frequencies.Count == 0)
            return double.NaN;

        var descending = frequencies.OrderByDescending(f => f).ToList();

        return definition switch
        {
            MinorAlleleDefinition.SecondMostCommon => descending.Count > 1 ? descending[1] : 0,
            // Summed from the non-major frequencies rather than 1 - major.
            MinorAlleleDefinition.NonMajor => descending.Skip(1).Sum(),
            _ => throw new ArgumentOutOfRangeException(nameof(definition), definition, null)
        };
    }

    /// <summary>
    /// Keeps the variants whose minor allele frequency min(f, 1 − f) lies in the inclusive
    /// interval [<paramref name="minMAF"/>, <paramref name="maxMAF"/>] (PLINK
    /// <c>--maf</c> / <c>--max-maf</c>, including its relative tolerance of 2^-44 at the bounds).
    /// A variant with unknown (<see cref="double.NaN"/>) frequency is not kept.
    /// </summary>
    /// <exception cref="ArgumentException">A NaN bound, or minMAF &gt; maxMAF.</exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// Thrown during enumeration for an allele frequency outside [0, 1].
    /// </exception>
    public static IEnumerable<Variant> FilterByMAF(
        IEnumerable<Variant> variants,
        double minMAF = 0.01,
        double maxMAF = 0.5)
    {
        ArgumentNullException.ThrowIfNull(variants);
        if (double.IsNaN(minMAF))
            throw new ArgumentException("MAF bound cannot be NaN.", nameof(minMAF));
        if (double.IsNaN(maxMAF))
            throw new ArgumentException("MAF bound cannot be NaN.", nameof(maxMAF));
        if (minMAF > maxMAF)
            throw new ArgumentException("minMAF cannot exceed maxMAF.", nameof(minMAF));

        return Filter(
            variants,
            minMAF * (1 - MafThresholdRelativeTolerance),
            maxMAF * (1 + MafThresholdRelativeTolerance));

        static IEnumerable<Variant> Filter(IEnumerable<Variant> variants, double min, double max)
        {
            foreach (var variant in variants)
            {
                double frequency = variant.AlleleFrequency;
                if (frequency < 0 || frequency > 1)
                    throw new ArgumentOutOfRangeException(nameof(variants), frequency,
                        $"Allele frequency of variant '{variant.Id}' is outside [0, 1].");

                double maf = Math.Min(frequency, 1 - frequency);

                if (maf >= min && maf <= max)
                    yield return variant;
            }
        }
    }

    #endregion

    #region Diversity Statistics

    // Missing data: all estimators use complete deletion (ape dist.dna pairwise.deletion = FALSE,
    // the pegas nuc.div default): an alignment column is analysed only when every sequence has a
    // determined state there. Tajima (1989) assumes the same n at every site, so S, k-hat, a1 and
    // the variance constants all refer to the same columns and the same sample size.

    /// <summary>
    /// Calculates nucleotide diversity π (Nei &amp; Li 1979): the average number of pairwise
    /// differences per analysed site.
    /// </summary>
    /// <param name="sequences">
    /// Aligned sequences of equal length. A, C, G, T (U is read as T; case-insensitive) and the
    /// digits 0–9 (coded alleles) are determined states. Any other character (gap, N, IUPAC
    /// ambiguity code, '?') is missing data and removes the whole column (complete deletion).
    /// </param>
    /// <returns>
    /// π per analysed site; <see cref="double.NaN"/> when there are fewer than two sequences or
    /// no column is free of missing data.
    /// </returns>
    /// <exception cref="ArgumentException">A null sequence or unequal lengths.</exception>
    public static double CalculateNucleotideDiversity(
        IEnumerable<IReadOnlyList<char>> sequences)
    {
        var sites = SummarizeSites(sequences);
        return sites.SampleSize < 2 || sites.AnalyzedSites == 0
            ? double.NaN
            : sites.PairwiseDifferences / sites.AnalyzedSites;
    }

    /// <summary>
    /// Calculates Watterson's (1975) estimator per site, θ = S / (a₁ · L) with
    /// a₁ = Σ_{i=1}^{n−1} 1/i.
    /// </summary>
    /// <param name="segregatingSites">S — number of polymorphic sites.</param>
    /// <param name="sampleSize">n — number of sequences.</param>
    /// <param name="sequenceLength">L — number of analysed sites (pass 1 for the per-locus θ).</param>
    /// <returns>θ per site; <see cref="double.NaN"/> (undefined) when n &lt; 2 or L = 0.</returns>
    /// <exception cref="ArgumentOutOfRangeException">A negative argument.</exception>
    public static double CalculateWattersonTheta(int segregatingSites, int sampleSize, int sequenceLength)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(segregatingSites);
        ArgumentOutOfRangeException.ThrowIfNegative(sampleSize);
        ArgumentOutOfRangeException.ThrowIfNegative(sequenceLength);

        if (sampleSize < 2 || sequenceLength == 0)
            return double.NaN;

        return segregatingSites / (HarmonicNumbers(sampleSize).A1 * sequenceLength);
    }

    /// <summary>
    /// Calculates Tajima's D (Tajima 1989, eq. 38):
    ///   D = (k̂ − S/a₁) / √(e₁·S + e₂·S·(S−1)).
    /// </summary>
    /// <param name="averagePairwiseDifferences">
    /// k̂ — average number of nucleotide differences per pair of sequences over all analysed
    /// sites (NOT per site): π × L.
    /// </param>
    /// <param name="segregatingSites">S — number of polymorphic positions.</param>
    /// <param name="sampleSize">n — number of sequences in the sample.</param>
    /// <returns>
    /// D; <see cref="double.NaN"/> where it is undefined: no segregating site, or n &lt; 4
    /// (for n = 2, 3 the variance constants e₁ and e₂ are identically zero; pegas
    /// <c>tajima.test</c> returns NaN in both cases).
    /// </returns>
    /// <exception cref="ArgumentOutOfRangeException">A negative argument.</exception>
    public static double CalculateTajimasD(
        double averagePairwiseDifferences,
        int segregatingSites,
        int sampleSize)
    {
        if (averagePairwiseDifferences < 0)
            throw new ArgumentOutOfRangeException(nameof(averagePairwiseDifferences),
                averagePairwiseDifferences, "The average number of differences cannot be negative.");
        ArgumentOutOfRangeException.ThrowIfNegative(segregatingSites);
        ArgumentOutOfRangeException.ThrowIfNegative(sampleSize);

        if (segregatingSites == 0 || sampleSize < 4)
            return double.NaN;

        var (a1, e1, e2) = TajimaConstants(sampleSize);
        double s = segregatingSites;

        return (averagePairwiseDifferences - s / a1) / Math.Sqrt(e1 * s + e2 * s * (s - 1));
    }

    /// <summary>
    /// Tajima's D with the two P-values of Tajima (1989) as computed by pegas
    /// <c>tajima.test</c>: the standard-normal one and the one from the beta distribution
    /// fitted on [D_min, D_max] (two-sided).
    /// </summary>
    /// <returns>All three values are <see cref="double.NaN"/> where D is undefined.</returns>
    public static TajimaTestResult TestTajimasD(
        double averagePairwiseDifferences,
        int segregatingSites,
        int sampleSize)
    {
        double d = CalculateTajimasD(averagePairwiseDifferences, segregatingSites, sampleSize);

        if (double.IsNaN(d))
            return new TajimaTestResult(double.NaN, double.NaN, double.NaN);

        var (a1, _, e2) = TajimaConstants(sampleSize);
        double n = sampleSize;
        double dMin = (2 / n - 1 / a1) / Math.Sqrt(e2);
        double dMax = ((n + 1) / (2 * n) - 1 / a1) / Math.Sqrt(e2);
        double product = 1 + dMin * dMax;
        double range = dMax - dMin;
        double shapeA = -product * dMax / range;
        double shapeB = product * dMin / range;

        // R pbeta is 0 below 0 and 1 above 1.
        double x = Math.Clamp((d - dMin) / range, 0, 1);
        double lower = StatisticsHelper.RegularizedIncompleteBeta(x, shapeB, shapeA);
        double pBeta = lower < 0.5
            ? 2 * lower
            : 2 * StatisticsHelper.RegularizedIncompleteBeta(Math.Clamp((dMax - d) / range, 0, 1), shapeA, shapeB);

        return new TajimaTestResult(d, StatisticsHelper.Erfc(Math.Abs(d) / Math.Sqrt(2)), pBeta);
    }

    /// <summary>
    /// Calculates the observed heterozygosity of one locus: the fraction of genotyped
    /// individuals carrying at least two different alleles (scikit-allel
    /// <c>heterozygosity_observed</c>, pegas <c>H(observed = TRUE)</c>). It needs genotypes of
    /// individuals; it cannot be derived from haploid sequences.
    /// </summary>
    /// <param name="genotypeCalls">
    /// One call per individual: the allele indices it carries. A call that is empty or has a
    /// negative (missing) allele is excluded.
    /// </param>
    /// <returns>Heterozygote fraction; <see cref="double.NaN"/> when no individual is genotyped.</returns>
    public static double CalculateObservedHeterozygosity(IEnumerable<IReadOnlyList<int>> genotypeCalls)
    {
        ArgumentNullException.ThrowIfNull(genotypeCalls);

        long called = 0, heterozygous = 0;

        foreach (var call in genotypeCalls)
        {
            if (call is null)
                throw new ArgumentException("A genotype call cannot be null.", nameof(genotypeCalls));
            if (call.Count == 0 || call.Any(allele => allele < 0))
                continue;
            called++;
            if (call.Any(allele => allele != call[0]))
                heterozygous++;
        }

        return called == 0 ? double.NaN : (double)heterozygous / called;
    }

    /// <summary>
    /// Calculates π, θ_W, Tajima's D, S and gene diversity from one alignment (complete
    /// deletion, see <see cref="CalculateNucleotideDiversity"/>).
    /// </summary>
    /// <remarks>
    /// <see cref="DiversityStatistics.HeterozygosityObserved"/> is always NaN: observed
    /// heterozygosity is undefined for haploid sequences (use
    /// <see cref="CalculateObservedHeterozygosity"/> on genotypes).
    /// <see cref="DiversityStatistics.HeterozygosityExpected"/> is the per-site mean of
    /// 1 − Σpᵢ²; <see cref="DiversityStatistics.HeterozygosityExpectedUnbiased"/> is Nei's
    /// n/(n−1) · (1 − Σpᵢ²) (pegas <c>H</c>), which for aligned sequences equals π.
    /// Statistics that are undefined for the input are <see cref="double.NaN"/>.
    /// </remarks>
    /// <exception cref="ArgumentException">A null sequence or unequal lengths.</exception>
    public static DiversityStatistics CalculateDiversityStatistics(
        IEnumerable<IReadOnlyList<char>> sequences)
    {
        var sites = SummarizeSites(sequences);
        int n = sites.SampleSize;
        int length = sites.AnalyzedSites;

        if (n < 2 || length == 0)
        {
            return new DiversityStatistics(double.NaN, double.NaN, double.NaN, 0, n,
                double.NaN, double.NaN, double.NaN, length);
        }

        double pi = sites.PairwiseDifferences / length;

        return new DiversityStatistics(
            NucleotideDiversity: pi,
            WattersonTheta: CalculateWattersonTheta(sites.SegregatingSites, n, length),
            TajimasD: CalculateTajimasD(sites.PairwiseDifferences, sites.SegregatingSites, n),
            SegregratingSites: sites.SegregatingSites,
            SampleSize: n,
            HeterozygosityObserved: double.NaN,
            HeterozygosityExpected: sites.GeneDiversitySum / length,
            HeterozygosityExpectedUnbiased: pi,
            AnalyzedSites: length);
    }

    private readonly record struct SiteSummary(
        int SampleSize,
        int AnalyzedSites,
        int SegregatingSites,
        double PairwiseDifferences,
        double GeneDiversitySum);

    /// <summary>
    /// Per-column allele counts over the complete-deletion sites: S, k̂ = Σ_sites
    /// (differing pairs / all pairs) — equal to the mean over sequence pairs — and
    /// Σ_sites (1 − Σpᵢ²).
    /// </summary>
    private static SiteSummary SummarizeSites(IEnumerable<IReadOnlyList<char>> sequences)
    {
        ArgumentNullException.ThrowIfNull(sequences);
        var seqList = sequences.ToList();
        int n = seqList.Count;

        if (seqList.Any(sequence => sequence is null))
            throw new ArgumentException("A sequence cannot be null.", nameof(sequences));
        if (n > 0 && seqList.Any(sequence => sequence.Count != seqList[0].Count))
            throw new ArgumentException("Aligned sequences must have equal length.", nameof(sequences));

        int length = n == 0 ? 0 : seqList[0].Count;
        int analyzed = 0, segregating = 0;
        double differences = 0, geneDiversity = 0;
        double pairs = n * (n - 1.0) / 2;
        var counts = new int[128];
        var observed = new List<char>(16);

        for (int position = 0; position < length; position++)
        {
            bool complete = true;
            for (int i = 0; i < n && complete; i++)
            {
                char state = DeterminedState(seqList[i][position]);
                if (state == '\0')
                    complete = false;
                else if (counts[state]++ == 0)
                    observed.Add(state);
            }

            if (complete)
            {
                analyzed++;
                if (observed.Count > 1)
                {
                    segregating++;
                    double samePairs = 0, sumSquares = 0;
                    foreach (char state in observed)
                    {
                        double count = counts[state];
                        samePairs += count * (count - 1) / 2;
                        sumSquares += count / n * (count / n);
                    }

                    differences += (pairs - samePairs) / pairs;
                    geneDiversity += 1 - sumSquares;
                }
            }

            foreach (char state in observed)
                counts[state] = 0;
            observed.Clear();
        }

        return new SiteSummary(n, analyzed, segregating, differences, geneDiversity);
    }

    /// <summary>Canonical state of an alignment character, or '\0' for missing data.</summary>
    private static char DeterminedState(char c) => c switch
    {
        'A' or 'a' => 'A',
        'C' or 'c' => 'C',
        'G' or 'g' => 'G',
        'T' or 't' or 'U' or 'u' => 'T',
        >= '0' and <= '9' => c,
        _ => '\0'
    };

    private static (double A1, double A2) HarmonicNumbers(int sampleSize)
    {
        double a1 = 0, a2 = 0;
        for (int i = 1; i < sampleSize; i++)
        {
            a1 += 1.0 / i;
            a2 += 1.0 / ((double)i * i);
        }

        return (a1, a2);
    }

    // Tajima (1989) eqs. 31-37. Floating-point n: n² and 9n(n−1) overflow Int32.
    private static (double A1, double E1, double E2) TajimaConstants(int sampleSize)
    {
        var (a1, a2) = HarmonicNumbers(sampleSize);
        double n = sampleSize;
        double b1 = (n + 1) / (3 * (n - 1));
        double b2 = 2 * (n * n + n + 3) / (9 * n * (n - 1));
        double c1 = b1 - 1 / a1;
        double c2 = b2 - (n + 2) / (a1 * n) + a2 / (a1 * a1);

        return (a1, c1 / a1, c2 / (a1 * a1 + a2));
    }

    #endregion

    #region Hardy-Weinberg Equilibrium

    /// <summary>
    /// Tests Hardy-Weinberg equilibrium for a biallelic variant from its three genotype counts.
    /// <para>
    /// <see cref="HardyWeinbergResult.ChiSquare"/> is always Pearson's goodness-of-fit statistic
    /// Σ(O−E)²/E with E = (p²n, 2pqn, q²n) (classes with E = 0 are skipped; no continuity correction).
    /// <see cref="HardyWeinbergResult.PValue"/> depends on <paramref name="method"/>: the χ² upper tail
    /// with 1 degree of freedom, or the exact test conditional on the allele counts
    /// (Wigginton, Cutler &amp; Abecasis 2005, Am J Hum Genet 76:887), optionally with the mid-p
    /// adjustment (Graffelman &amp; Moreno 2013), as in PLINK 1.9 <c>--hardy [midp]</c>. The exact test is
    /// preferable when expected counts are small.
    /// </para>
    /// <para>
    /// With no genotypes the result is χ² = 0 and PValue = 1 (0.5 for mid-p), PLINK's convention for
    /// a variant without observations.
    /// </para>
    /// </summary>
    /// <param name="variantId">Identifier echoed in the result.</param>
    /// <param name="observedAA">Number of AA homozygotes (non-negative).</param>
    /// <param name="observedAa">Number of heterozygotes (non-negative).</param>
    /// <param name="observedaa">Number of aa homozygotes (non-negative).</param>
    /// <param name="significanceLevel">α in [0, 1]; <c>InEquilibrium</c> is <c>PValue ≥ α</c>.</param>
    /// <param name="method">How the p-value is computed; the default is the χ² approximation.</param>
    /// <exception cref="ArgumentOutOfRangeException">
    /// A count is negative, <paramref name="significanceLevel"/> is NaN or outside [0, 1], or
    /// <paramref name="method"/> is not defined.
    /// </exception>
    public static HardyWeinbergResult TestHardyWeinberg(
        string variantId,
        int observedAA,
        int observedAa,
        int observedaa,
        double significanceLevel = 0.05,
        HardyWeinbergMethod method = HardyWeinbergMethod.ChiSquare)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(observedAA);
        ArgumentOutOfRangeException.ThrowIfNegative(observedAa);
        ArgumentOutOfRangeException.ThrowIfNegative(observedaa);
        if (!(significanceLevel >= 0 && significanceLevel <= 1))
            throw new ArgumentOutOfRangeException(nameof(significanceLevel), significanceLevel, "Must be in [0, 1].");
        if (!Enum.IsDefined(method))
            throw new ArgumentOutOfRangeException(nameof(method), method, "Unknown Hardy-Weinberg test method.");

        long n = (long)observedAA + observedAa + observedaa;

        double expectedAA = 0, expectedAa = 0, expectedaa = 0, chiSquare = 0;

        if (n > 0)
        {
            // Allele frequencies from the allele counts (q is counted, not 1 − p, to keep rare-allele precision).
            double p = (2.0 * observedAA + observedAa) / (2.0 * n);
            double q = (2.0 * observedaa + observedAa) / (2.0 * n);

            expectedAA = p * p * n;
            expectedAa = 2 * p * q * n;
            expectedaa = q * q * n;

            chiSquare = PearsonTerm(observedAA, expectedAA)
                        + PearsonTerm(observedAa, expectedAa)
                        + PearsonTerm(observedaa, expectedaa);
        }

        double pValue = method switch
        {
            // χ²(1) upper tail = Q(1/2, x/2), computed directly so that small p-values do not cancel to 0.
            HardyWeinbergMethod.ChiSquare => StatisticsHelper.RegularizedGammaQ(0.5, chiSquare / 2.0),
            _ => HardyWeinbergExactPValue(
                observedAA, observedAa, observedaa, midP: method == HardyWeinbergMethod.ExactMidP),
        };

        return new HardyWeinbergResult(
            VariantId: variantId,
            ObservedAA: observedAA,
            ObservedAa: observedAa,
            Observedaa: observedaa,
            ExpectedAA: expectedAA,
            ExpectedAa: expectedAa,
            Expectedaa: expectedaa,
            ChiSquare: chiSquare,
            PValue: pValue,
            InEquilibrium: pValue >= significanceLevel);
    }

    private static double PearsonTerm(int observed, double expected)
    {
        if (!(expected > 0))
            return 0;

        double difference = observed - expected;
        return difference * difference / expected;
    }

    /// <summary>
    /// Exact Hardy-Weinberg p-value (Wigginton et al. 2005): the total probability, under HWE and
    /// conditional on the minor-allele count, of all heterozygote counts that are no more probable than
    /// the observed one. Mid-p subtracts half of the probability of the configurations tied with the
    /// observed one (PLINK 1.9 convention). Probabilities are kept relative to the mode through
    /// P(h+2)/P(h) = 4·n_rr·n_cc / ((h+2)(h+1)), so no factorials are evaluated.
    /// </summary>
    private static double HardyWeinbergExactPValue(int observedAA, int observedAa, int observedaa, bool midP)
    {
        long n = (long)observedAA + observedAa + observedaa;
        if (n == 0)
            return midP ? 0.5 : 1.0;

        long rare = 2L * Math.Min(observedAA, observedaa) + observedAa;
        long common = 2 * n - rare;

        // Heterozygote count near the mode, with the parity of the rare-allele count.
        long mode = (long)((double)rare * common / (2 * n));
        if (((mode ^ rare) & 1) != 0)
            mode++;

        // Large starting weight: the tail stays representable far below the mode.
        const double modeWeight = 1e280;
        const double tieTolerance = 1e-9;

        double Up(double weight, long hets)
        {
            double rareHomozygotes = (rare - hets) / 2.0;
            double commonHomozygotes = (common - hets) / 2.0;
            return weight * (4.0 * rareHomozygotes * commonHomozygotes / ((hets + 2.0) * (hets + 1.0)));
        }

        double Down(double weight, long hets)
        {
            double rareHomozygotes = (rare - hets) / 2.0 + 1;
            double commonHomozygotes = (common - hets) / 2.0 + 1;
            return weight * (hets * (hets - 1.0) / (4.0 * rareHomozygotes * commonHomozygotes));
        }

        double observedWeight = modeWeight;
        for (long h = mode; h < observedAa && observedWeight > 0; h += 2)
            observedWeight = Up(observedWeight, h);
        for (long h = mode; h > observedAa && observedWeight > 0; h -= 2)
            observedWeight = Down(observedWeight, h);

        double threshold = observedWeight * (1 + tieTolerance);
        double tiedFloor = observedWeight * (1 - tieTolerance);
        double total = 0, tail = 0, tied = 0;

        void Add(double weight)
        {
            total += weight;
            if (weight <= threshold)
            {
                tail += weight;
                if (weight >= tiedFloor)
                    tied += weight;
            }
        }

        // The distribution is unimodal: walk away from the mode until the weights underflow.
        double current = modeWeight;
        Add(current);
        for (long h = mode; h + 2 <= rare && current > 0; h += 2)
        {
            current = Up(current, h);
            Add(current);
        }

        current = modeWeight;
        for (long h = mode; h - 2 >= 0 && current > 0; h -= 2)
        {
            current = Down(current, h);
            Add(current);
        }

        double numerator = midP ? tail - 0.5 * tied : tail;
        return Math.Min(1.0, numerator / total);
    }

    #endregion

    #region Population Structure (F-statistics)

    /// <summary>Two-population F<sub>ST</sub> computed from allele frequencies and sample sizes.</summary>
    public enum FstEstimator
    {
        /// <summary>
        /// Wright's variance ratio F<sub>ST</sub> = σ²<sub>S</sub> / (p̄(1−p̄)), with sample-size weights,
        /// evaluated on the supplied frequencies as if they were the population frequencies
        /// (plug-in value; no correction for sampling).
        /// </summary>
        Wright,

        /// <summary>
        /// Hudson et al. (1992) estimator in the form of Bhatia et al. (2013), eq. 10, which corrects for
        /// finite sample size (scikit-allel <c>hudson_fst</c>). Can be slightly negative.
        /// </summary>
        Hudson
    }

    /// <summary>Estimator used by <see cref="CalculateFStatistics"/>.</summary>
    public enum FStatisticsEstimator
    {
        /// <summary>
        /// Wright's heterozygosity ratios F<sub>IS</sub> = 1 − H<sub>I</sub>/H<sub>S</sub>,
        /// F<sub>IT</sub> = 1 − H<sub>I</sub>/H<sub>T</sub>, F<sub>ST</sub> = 1 − H<sub>S</sub>/H<sub>T</sub>
        /// with sample-size weights (plug-in values; no correction for sampling).
        /// </summary>
        Wright,

        /// <summary>
        /// Weir &amp; Cockerham (1984) ANOVA estimators f (F<sub>IS</sub>), F (F<sub>IT</sub>) and θ (F<sub>ST</sub>).
        /// </summary>
        WeirCockerham
    }

    /// <summary>
    /// Calculates F<sub>ST</sub> between two populations. Loci are matched by position and combined as a
    /// ratio of sums (numerators and denominators are summed over loci before dividing).
    /// </summary>
    /// <param name="population1">Per-locus frequency of one allele and number of diploid individuals sampled.</param>
    /// <param name="population2">Same loci, in the same order, for the second population.</param>
    /// <param name="estimator">
    /// <see cref="FstEstimator.Wright"/> (default) or <see cref="FstEstimator.Hudson"/>; Hudson uses 2n sampled
    /// alleles per population. The Weir &amp; Cockerham estimator also needs observed heterozygosity and is
    /// therefore provided by <see cref="CalculateFStatistics"/>.
    /// </param>
    /// <returns>
    /// The estimate, or <see cref="double.NaN"/> when it is undefined: no locus with data in both populations,
    /// or every such locus is fixed for the same allele. A locus with sample size 0 in either population is skipped.
    /// </returns>
    /// <exception cref="ArgumentException">Different non-zero locus counts.</exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// Negative sample size, frequency outside [0, 1] (or NaN) with a positive sample size, or unknown estimator.
    /// </exception>
    public static double CalculateFst(
        IEnumerable<(double AlleleFreq, int SampleSize)> population1,
        IEnumerable<(double AlleleFreq, int SampleSize)> population2,
        FstEstimator estimator = FstEstimator.Wright)
    {
        if (estimator is not (FstEstimator.Wright or FstEstimator.Hudson))
            throw new ArgumentOutOfRangeException(nameof(estimator), estimator, "Unknown Fst estimator.");

        var pop1 = population1.ToList();
        var pop2 = population2.ToList();

        if (pop1.Count == 0 || pop2.Count == 0)
            return double.NaN;

        if (pop1.Count != pop2.Count)
            throw new ArgumentException(
                $"The two populations' per-locus allele frequency counts must match; " +
                $"got {pop1.Count} and {pop2.Count}.",
                nameof(population2));

        double numerator = 0;
        double denominator = 0;

        for (int i = 0; i < pop1.Count; i++)
        {
            double p1 = pop1[i].AlleleFreq;
            double p2 = pop2[i].AlleleFreq;
            double n1 = pop1[i].SampleSize;
            double n2 = pop2[i].SampleSize;
            ValidateAlleleSample(p1, pop1[i].SampleSize, nameof(population1));
            ValidateAlleleSample(p2, pop2[i].SampleSize, nameof(population2));

            if (n1 == 0 || n2 == 0)
                continue;

            if (estimator == FstEstimator.Hudson)
            {
                // Bhatia et al. (2013) eq. 10; 2n = number of sampled alleles.
                numerator += (p1 - p2) * (p1 - p2)
                    - p1 * (1 - p1) / (2 * n1 - 1)
                    - p2 * (1 - p2) / (2 * n2 - 1);
                denominator += p1 * (1 - p2) + p2 * (1 - p1);
            }
            else
            {
                double pBar = (n1 * p1 + n2 * p2) / (n1 + n2);
                numerator += ((p1 - pBar) * (p1 - pBar) * n1 +
                              (p2 - pBar) * (p2 - pBar) * n2) / (n1 + n2);
                denominator += pBar * (1 - pBar);
            }
        }

        return RatioOrNaN(numerator, denominator);
    }

    /// <summary>
    /// Calculates the pairwise F<sub>ST</sub> matrix for multiple populations (see <see cref="CalculateFst"/>).
    /// The diagonal is 0 by convention; an off-diagonal cell is NaN when F<sub>ST</sub> is undefined for that pair.
    /// </summary>
    public static double[,] CalculatePairwiseFst(
        IEnumerable<(string PopulationId, IReadOnlyList<(double AlleleFreq, int SampleSize)> Variants)> populations,
        FstEstimator estimator = FstEstimator.Wright)
    {
        var popList = populations.ToList();
        int n = popList.Count;
        var fstMatrix = new double[n, n];

        for (int i = 0; i < n; i++)
        {
            for (int j = i + 1; j < n; j++)
            {
                double fst = CalculateFst(popList[i].Variants, popList[j].Variants, estimator);
                fstMatrix[i, j] = fst;
                fstMatrix[j, i] = fst;
            }
        }

        return fstMatrix;
    }

    /// <summary>
    /// Calculates F-statistics (F<sub>IS</sub>, F<sub>IT</sub>, F<sub>ST</sub>) for two populations at
    /// biallelic loci. Loci are combined as ratios of sums.
    /// </summary>
    /// <param name="pop1Name">Label of the first population.</param>
    /// <param name="pop2Name">Label of the second population.</param>
    /// <param name="variantData">
    /// Per locus: observed heterozygote count and number of diploid individuals for each population, and the
    /// frequency of the same allele in each. The counts must be consistent with the frequency
    /// (heterozygotes ≤ 2n·min(p, 1−p), with a rounding allowance of 0.5 + 0.001n).
    /// </param>
    /// <param name="estimator">
    /// <see cref="FStatisticsEstimator.Wright"/> (default) or <see cref="FStatisticsEstimator.WeirCockerham"/>.
    /// </param>
    /// <returns>
    /// Each statistic is <see cref="double.NaN"/> when its denominator is zero (no data, or no variation at that
    /// level). A locus with sample size 0 in either population is skipped; the Weir &amp; Cockerham estimator
    /// also skips a locus with mean sample size ≤ 1.
    /// </returns>
    /// <exception cref="ArgumentOutOfRangeException">
    /// Negative counts, heterozygotes inconsistent with the sample size or allele frequency, frequency outside
    /// [0, 1] (or NaN) with a positive sample size, or unknown estimator.
    /// </exception>
    public static FStatistics CalculateFStatistics(
        string pop1Name,
        string pop2Name,
        IEnumerable<(int HetObs1, int N1, int HetObs2, int N2, double AlleleFreq1, double AlleleFreq2)> variantData,
        FStatisticsEstimator estimator = FStatisticsEstimator.Wright)
    {
        if (estimator is not (FStatisticsEstimator.Wright or FStatisticsEstimator.WeirCockerham))
            throw new ArgumentOutOfRangeException(nameof(estimator), estimator, "Unknown F-statistics estimator.");

        // Wright: sums of H_I·N, H_S·N, H_T·N. Weir & Cockerham: sums of the components a, b, c.
        double sumHi = 0, sumHs = 0, sumHt = 0;
        double sumA = 0, sumB = 0, sumC = 0;

        foreach (var (hetObs1, n1, hetObs2, n2, p1, p2) in variantData)
        {
            ValidateGenotypeSample(hetObs1, n1, p1, nameof(variantData));
            ValidateGenotypeSample(hetObs2, n2, p2, nameof(variantData));

            if (n1 == 0 || n2 == 0)
                continue;

            double total = (double)n1 + n2;
            double pBar = (n1 * p1 + n2 * p2) / total;

            if (estimator == FStatisticsEstimator.Wright)
            {
                sumHi += (double)hetObs1 + hetObs2;
                sumHs += 2 * p1 * (1 - p1) * n1 + 2 * p2 * (1 - p2) * n2;
                sumHt += 2 * pBar * (1 - pBar) * total;
                continue;
            }

            // Weir & Cockerham (1984) eqs. 2-4 with r = 2 populations.
            const int r = 2;
            double nBar = total / r;
            if (nBar <= 1)
                continue;

            double nC = (total - ((double)n1 * n1 + (double)n2 * n2) / total) / (r - 1);
            double s2 = (n1 * (p1 - pBar) * (p1 - pBar) + n2 * (p2 - pBar) * (p2 - pBar)) / ((r - 1) * nBar);
            double hBar = ((double)hetObs1 + hetObs2) / total;
            double core = pBar * (1 - pBar) - (r - 1.0) / r * s2;

            sumA += nBar / nC * (s2 - (core - hBar / 4) / (nBar - 1));
            sumB += nBar / (nBar - 1) * (core - (2 * nBar - 1) / (4 * nBar) * hBar);
            sumC += hBar / 2;
        }

        double fis, fit, fst;
        if (estimator == FStatisticsEstimator.Wright)
        {
            // The common factor 1/ΣN of H_I, H_S and H_T cancels in each ratio.
            fis = 1 - RatioOrNaN(sumHi, sumHs);
            fit = 1 - RatioOrNaN(sumHi, sumHt);
            fst = 1 - RatioOrNaN(sumHs, sumHt);
        }
        else
        {
            fis = 1 - RatioOrNaN(sumC, sumB + sumC);
            fit = 1 - RatioOrNaN(sumC, sumA + sumB + sumC);
            fst = RatioOrNaN(sumA, sumA + sumB + sumC);
        }

        return new FStatistics(
            Fst: fst,
            Fis: fis,
            Fit: fit,
            Population1: pop1Name,
            Population2: pop2Name);
    }

    private static double RatioOrNaN(double numerator, double denominator) =>
        denominator != 0 ? numerator / denominator : double.NaN;

    private static void ValidateAlleleSample(double alleleFreq, int sampleSize, string paramName)
    {
        if (sampleSize < 0)
            throw new ArgumentOutOfRangeException(paramName, sampleSize, "Sample size cannot be negative.");
        if (sampleSize > 0 && !(alleleFreq >= 0 && alleleFreq <= 1))
            throw new ArgumentOutOfRangeException(paramName, alleleFreq, "Allele frequency must be in [0, 1].");
    }

    private static void ValidateGenotypeSample(int hetObs, int sampleSize, double alleleFreq, string paramName)
    {
        ValidateAlleleSample(alleleFreq, sampleSize, paramName);
        if (hetObs < 0 || hetObs > sampleSize)
            throw new ArgumentOutOfRangeException(paramName, hetObs,
                "Observed heterozygote count must be between 0 and the sample size.");
        if (sampleSize > 0 &&
            hetObs > 2.0 * sampleSize * Math.Min(alleleFreq, 1 - alleleFreq) + 0.5 + 0.001 * sampleSize)
            throw new ArgumentOutOfRangeException(paramName, hetObs,
                "Observed heterozygote count exceeds the number of allele copies implied by the frequency.");
    }

    #endregion

    #region Linkage Disequilibrium

    /// <summary>
    /// Calculates linkage disequilibrium between two variants.
    /// 
    /// r² is computed as the squared Pearson correlation of genotype values (0, 1, 2).
    /// From Wikipedia (LD for diploid frequencies): the diploid correlation R_AB
    /// equals the haplotype-level r_AB (Hill &amp; Robertson 1968, Wright 1933).
    /// 
    /// D' uses D estimated from the diploid genotype covariance: D = Cov(X₁,X₂)/2,
    /// then normalized per Lewontin (1964): D' = D / D_max, clamped to [0, 1].
    /// </summary>
    public static LinkageDisequilibrium CalculateLD(
        string variant1Id,
        string variant2Id,
        IEnumerable<(int Geno1, int Geno2)> genotypes,
        int distance)
    {
        var genoList = genotypes.ToList();

        if (genoList.Count == 0)
        {
            return new LinkageDisequilibrium(variant1Id, variant2Id, 0, 0, distance);
        }

        int n = genoList.Count;

        // Calculate allele frequencies (genotype 0=AA, 1=AB, 2=BB)
        // Allele frequency p = frequency of B allele
        double p1 = genoList.Sum(g => g.Geno1) / (2.0 * n);
        double p2 = genoList.Sum(g => g.Geno2) / (2.0 * n);
        double q1 = 1 - p1;
        double q2 = 1 - p2;

        // r² from genotypes: squared Pearson correlation of genotype values (0, 1, 2).
        // From Wikipedia (LD for diploid frequencies): the diploid correlation R_AB
        // equals the haplotype correlation r_AB, so r² = Cor(X₁,X₂)².
        double mean1 = genoList.Average(g => (double)g.Geno1);
        double mean2 = genoList.Average(g => (double)g.Geno2);
        double cov = genoList.Sum(g => (g.Geno1 - mean1) * (g.Geno2 - mean2)) / n;
        double var1 = genoList.Sum(g => Math.Pow(g.Geno1 - mean1, 2)) / n;
        double var2 = genoList.Sum(g => Math.Pow(g.Geno2 - mean2, 2)) / n;

        double rSquared = (var1 > 0 && var2 > 0) ? (cov * cov) / (var1 * var2) : 0;
        rSquared = Math.Clamp(rSquared, 0.0, 1.0);  // squared correlation ∈ [0,1]; clamp FP rounding noise (mirrors the D' clamp below)

        // D estimated from diploid genotype covariance.
        // From Wikipedia (LD for diploid frequencies): Cov_diploid(X₁,X₂) = 2D
        // with 0/1/2 encoding, therefore D = Cov(X₁,X₂) / 2.
        double d = cov / 2;

        double dMax = d >= 0
            ? Math.Min(p1 * q2, q1 * p2)
            : Math.Min(p1 * p2, q1 * q2);

        double dPrime = dMax > 1e-10 ? Math.Abs(d) / dMax : 0;
        dPrime = Math.Min(dPrime, 1.0);  // Ensure D' ≤ 1

        return new LinkageDisequilibrium(
            Variant1: variant1Id,
            Variant2: variant2Id,
            DPrime: dPrime,
            RSquared: rSquared,
            Distance: distance);
    }

    /// <summary>
    /// Identifies haplotype blocks using adjacent-pair r² threshold.
    /// Simplified Gabriel et al. (2002) method: consecutive variants with r² ≥ threshold form a block.
    /// </summary>
    public static IEnumerable<HaplotypeBlock> FindHaplotypeBlocks(
        IEnumerable<(string VariantId, int Position, IReadOnlyList<int> Genotypes)> variants,
        double ldThreshold = 0.7)
    {
        var variantList = variants.OrderBy(v => v.Position).ToList();

        if (variantList.Count < 2)
            yield break;

        int blockStart = variantList[0].Position;
        var blockVariants = new List<string> { variantList[0].VariantId };

        for (int i = 1; i < variantList.Count; i++)
        {
            var prev = variantList[i - 1];
            var curr = variantList[i];

            // Calculate LD
            var genoPairs = prev.Genotypes
                .Zip(curr.Genotypes, (g1, g2) => (g1, g2))
                .ToList();

            var ld = CalculateLD(
                prev.VariantId,
                curr.VariantId,
                genoPairs,
                curr.Position - prev.Position);

            if (ld.RSquared >= ldThreshold)
            {
                blockVariants.Add(curr.VariantId);
            }
            else
            {
                // End current block
                if (blockVariants.Count >= 2)
                {
                    yield return new HaplotypeBlock(
                        Start: blockStart,
                        End: prev.Position,
                        Variants: blockVariants.ToList(),
                        Haplotypes: new List<(string, double)>());
                }

                // Start new block
                blockStart = curr.Position;
                blockVariants = new List<string> { curr.VariantId };
            }
        }

        // Final block
        if (blockVariants.Count >= 2)
        {
            yield return new HaplotypeBlock(
                Start: blockStart,
                End: variantList[^1].Position,
                Variants: blockVariants.ToList(),
                Haplotypes: new List<(string, double)>());
        }
    }

    #endregion

    #region Selection Tests

    /// <summary>
    /// Calculates integrated haplotype score (iHS).
    /// </summary>
    public static double CalculateIHS(
        IReadOnlyList<double> ehh0,
        IReadOnlyList<double> ehh1,
        IReadOnlyList<int> positions)
    {
        if (ehh0.Count != ehh1.Count || ehh0.Count != positions.Count || ehh0.Count < 2)
            return 0;

        // Integrate EHH for ancestral (0) and derived (1) alleles
        double ihh0 = 0, ihh1 = 0;

        for (int i = 1; i < positions.Count; i++)
        {
            double dist = positions[i] - positions[i - 1];
            ihh0 += (ehh0[i - 1] + ehh0[i]) / 2 * dist;
            ihh1 += (ehh1[i - 1] + ehh1[i]) / 2 * dist;
        }

        if (ihh0 <= 0 || ihh1 <= 0)
            return 0;

        return Math.Log(ihh1 / ihh0);
    }

    /// <summary>
    /// Scans for selection signals using multiple tests.
    /// </summary>
    public static IEnumerable<SelectionSignal> ScanForSelection(
        IEnumerable<(string Region, int Start, int End, double TajimaD, double Fst, double IHS)> regions,
        double tajimaDThreshold = -2.0,
        double fstThreshold = 0.25,
        double ihsThreshold = 2.0)
    {
        foreach (var (region, start, end, tajD, fst, ihs) in regions)
        {
            // Positive selection signals
            if (tajD < tajimaDThreshold)
            {
                yield return new SelectionSignal(
                    Region: region,
                    Start: start,
                    End: end,
                    Score: tajD,
                    TestType: "TajimasD",
                    PValue: EstimateSelectionPValue(tajD, "TajimasD"),
                    Interpretation: "Possible positive/purifying selection (excess rare variants)");
            }

            if (fst > fstThreshold)
            {
                yield return new SelectionSignal(
                    Region: region,
                    Start: start,
                    End: end,
                    Score: fst,
                    TestType: "Fst",
                    PValue: EstimateSelectionPValue(fst, "Fst"),
                    Interpretation: "Possible local adaptation (high differentiation)");
            }

            if (Math.Abs(ihs) > ihsThreshold)
            {
                yield return new SelectionSignal(
                    Region: region,
                    Start: start,
                    End: end,
                    Score: ihs,
                    TestType: "iHS",
                    PValue: EstimateSelectionPValue(ihs, "iHS"),
                    Interpretation: ihs > 0
                        ? "Positive selection on derived allele"
                        : "Positive selection on ancestral allele");
            }
        }
    }

    private static double EstimateSelectionPValue(double score, string testType)
    {
        // Simplified p-value estimation using normal approximation
        double z = testType switch
        {
            "TajimasD" => Math.Abs(score),
            "Fst" => score * 10, // Scale Fst
            "iHS" => Math.Abs(score),
            _ => Math.Abs(score)
        };

        // 2·(1 − Φ(z)) = erfc(z/√2), without cancellation in the tail.
        return StatisticsHelper.Erfc(z / Math.Sqrt(2));
    }

    // ----- Canonical iHS pipeline (Voight et al. 2006; Sabeti et al. 2002; Szpiech & Hernandez 2014) -----

    // EHH integration is truncated where EHH first drops below this cutoff, per Voight et al.
    // (2006) Materials and Methods ("nearest points ... where the EHH drops below 0.05") and the
    // rehh default parameter limehh = 0.05 (Gautier et al. 2017).
    private const double EhhIntegrationCutoff = 0.05;

    // A standardized iHS is "extreme" when its magnitude exceeds 2; genome-wide selection is
    // quantified by the proportion of SNPs with |iHS| > 2 (Voight et al. 2006, Materials and
    // Methods: "quantified by the proportion of SNPs with |iHS| > 2").
    private const double ExtremeIhsThreshold = 2.0;

    /// <summary>
    /// Computes Extended Haplotype Homozygosity (EHH) for the chromosomes carrying a given core
    /// allele, extended over a marker window. EHH is the probability that two randomly chosen
    /// core-carrying chromosomes are identical over the window:
    /// EHH = Σ_h C(n_h, 2) / C(n_c, 2), where n_h is the count of each distinct extended haplotype
    /// and n_c the number of core-carrying chromosomes (Sabeti et al. 2002; Szpiech &amp; Hernandez
    /// 2014, Eq. 3).
    /// </summary>
    /// <param name="extendedHaplotypes">
    /// The extended haplotype string (alleles over the window) for each core-carrying chromosome.
    /// </param>
    /// <returns>
    /// EHH in [0, 1]. Returns 1 for a single chromosome (a sample of one is trivially homozygous);
    /// returns 0 for an empty sample.
    /// </returns>
    /// <exception cref="ArgumentNullException">Thrown when <paramref name="extendedHaplotypes"/> is null.</exception>
    public static double CalculateEhh(IReadOnlyList<string> extendedHaplotypes)
    {
        ArgumentNullException.ThrowIfNull(extendedHaplotypes);

        int nc = extendedHaplotypes.Count;
        if (nc == 0)
            return 0;
        if (nc == 1)
            return 1;

        var counts = new Dictionary<string, int>(StringComparer.Ordinal);
        foreach (string hap in extendedHaplotypes)
            counts[hap] = counts.TryGetValue(hap, out int c) ? c + 1 : 1;

        double numerator = 0;
        foreach (int nh in counts.Values)
            numerator += Choose2(nh);

        return numerator / Choose2(nc);
    }

    /// <summary>
    /// Computes the unstandardized integrated haplotype score (iHS) at a focal SNP from phased
    /// haplotypes. EHH is tracked outward in both directions for the ancestral (0) and derived (1)
    /// core alleles, the EHH curves are integrated by the trapezoidal rule against marker positions
    /// (truncating where EHH first drops below 0.05), and the score is
    /// unstandardized iHS = ln(iHH_A / iHH_D) (Voight et al. 2006).
    /// </summary>
    /// <param name="haplotypes">
    /// Phased haplotypes; each string holds one allele per marker ('0' = ancestral, '1' = derived).
    /// All strings must have the same length, equal to <paramref name="positions"/>.Count.
    /// </param>
    /// <param name="positions">Chromosomal (or genetic) positions of the markers, strictly increasing.</param>
    /// <param name="coreIndex">Index of the focal SNP within each haplotype.</param>
    /// <returns>
    /// The iHS result. <see cref="IhsResult.UnstandardizedIHS"/> follows the Voight et al. (2006)
    /// sign convention ln(iHH_A / iHH_D): negative values indicate unusually long haplotypes on the
    /// derived allele (candidate positive selection on the derived allele).
    /// </returns>
    /// <exception cref="ArgumentNullException">Thrown when an argument is null.</exception>
    /// <exception cref="ArgumentException">Thrown when haplotype lengths are inconsistent or the core is monomorphic.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Thrown when <paramref name="coreIndex"/> is out of range.</exception>
    public static IhsResult CalculateIHS(
        IReadOnlyList<string> haplotypes,
        IReadOnlyList<int> positions,
        int coreIndex)
    {
        ArgumentNullException.ThrowIfNull(haplotypes);
        ArgumentNullException.ThrowIfNull(positions);
        if (haplotypes.Count == 0)
            throw new ArgumentException("At least one haplotype is required.", nameof(haplotypes));
        if (coreIndex < 0 || coreIndex >= positions.Count)
            throw new ArgumentOutOfRangeException(nameof(coreIndex));

        int markerCount = positions.Count;
        foreach (string hap in haplotypes)
        {
            if (hap is null)
                throw new ArgumentException("Haplotype strings cannot be null.", nameof(haplotypes));
            if (hap.Length != markerCount)
                throw new ArgumentException("Each haplotype must have one allele per position.", nameof(haplotypes));
        }

        var ancestral = new List<int>();
        var derived = new List<int>();
        for (int h = 0; h < haplotypes.Count; h++)
        {
            char allele = haplotypes[h][coreIndex];
            if (allele == '0')
                ancestral.Add(h);
            else if (allele == '1')
                derived.Add(h);
            else
                throw new ArgumentException("Core alleles must be '0' (ancestral) or '1' (derived).", nameof(haplotypes));
        }

        if (ancestral.Count == 0 || derived.Count == 0)
            throw new ArgumentException("The focal SNP must be polymorphic (both ancestral and derived alleles present).", nameof(haplotypes));

        double ihhAncestral = IntegrateEhh(haplotypes, positions, coreIndex, ancestral);
        double ihhDerived = IntegrateEhh(haplotypes, positions, coreIndex, derived);

        double derivedFreq = (double)derived.Count / (ancestral.Count + derived.Count);
        double unstandardized = (ihhAncestral <= 0 || ihhDerived <= 0)
            ? 0
            : Math.Log(ihhAncestral / ihhDerived);

        return new IhsResult(unstandardized, ihhAncestral, ihhDerived, derivedFreq);
    }

    /// <summary>
    /// Standardizes unstandardized iHS scores within derived-allele-frequency bins so the result is
    /// approximately standard normal and comparable across allele frequencies:
    /// iHS = (x − E_p[x]) / SD_p[x], where the expectation and standard deviation are taken over the
    /// empirical distribution of SNPs whose derived allele frequency p falls in the same bin
    /// (Voight et al. 2006).
    /// </summary>
    /// <param name="scores">Unstandardized iHS values with their derived allele frequencies.</param>
    /// <param name="binCount">Number of equal-width frequency bins over (0, 1). Default 20 (bin width 0.05).</param>
    /// <returns>Standardized iHS values aligned with the input order.</returns>
    /// <exception cref="ArgumentNullException">Thrown when <paramref name="scores"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Thrown when <paramref name="binCount"/> &lt; 1.</exception>
    public static IReadOnlyList<double> StandardizeIHS(
        IReadOnlyList<(double Unstandardized, double DerivedAlleleFrequency)> scores,
        int binCount = 20)
    {
        ArgumentNullException.ThrowIfNull(scores);
        if (binCount < 1)
            throw new ArgumentOutOfRangeException(nameof(binCount), binCount, "Bin count must be at least 1.");

        // Group SNP indices by frequency bin.
        var bins = new Dictionary<int, List<int>>();
        for (int i = 0; i < scores.Count; i++)
        {
            double p = scores[i].DerivedAlleleFrequency;
            int bin = (int)(p * binCount);
            if (bin >= binCount)
                bin = binCount - 1; // include p == 1.0 in the top bin
            if (bin < 0)
                bin = 0;
            if (!bins.TryGetValue(bin, out var list))
                bins[bin] = list = new List<int>();
            list.Add(i);
        }

        var result = new double[scores.Count];
        foreach (var indices in bins.Values)
        {
            double mean = 0;
            foreach (int idx in indices)
                mean += scores[idx].Unstandardized;
            mean /= indices.Count;

            double variance = 0;
            foreach (int idx in indices)
            {
                double d = scores[idx].Unstandardized - mean;
                variance += d * d;
            }
            // Sample standard deviation of the empirical bin distribution.
            double sd = indices.Count > 1 ? Math.Sqrt(variance / (indices.Count - 1)) : 0;

            foreach (int idx in indices)
                result[idx] = sd > 0 ? (scores[idx].Unstandardized - mean) / sd : 0;
        }

        return result;
    }

    /// <summary>
    /// Performs a genome-wide selection scan over fixed windows of consecutive SNPs, quantifying
    /// each window by the proportion of SNPs with |iHS| &gt; 2 (Voight et al. 2006, Materials and
    /// Methods). SNPs are assumed to be supplied in genomic order.
    /// </summary>
    /// <param name="standardizedScores">Standardized iHS value for each SNP, in genomic order.</param>
    /// <param name="windowSize">Number of consecutive SNPs per window (Voight et al. used 50).</param>
    /// <returns>One <see cref="SelectionScanWindow"/> per non-overlapping window.</returns>
    /// <exception cref="ArgumentNullException">Thrown when <paramref name="standardizedScores"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Thrown when <paramref name="windowSize"/> &lt; 1.</exception>
    public static IEnumerable<SelectionScanWindow> ScanForSelection(
        IReadOnlyList<double> standardizedScores,
        int windowSize = 50)
    {
        ArgumentNullException.ThrowIfNull(standardizedScores);
        if (windowSize < 1)
            throw new ArgumentOutOfRangeException(nameof(windowSize), windowSize, "Window size must be at least 1.");
        return ScanForSelectionCore(standardizedScores, windowSize);
    }

    private static IEnumerable<SelectionScanWindow> ScanForSelectionCore(IReadOnlyList<double> standardizedScores, int windowSize)
    {
        int windowIndex = 0;
        for (int start = 0; start < standardizedScores.Count; start += windowSize)
        {
            int end = Math.Min(start + windowSize, standardizedScores.Count);
            int snpCount = end - start;
            int extreme = 0;
            for (int i = start; i < end; i++)
            {
                if (Math.Abs(standardizedScores[i]) > ExtremeIhsThreshold)
                    extreme++;
            }

            yield return new SelectionScanWindow(
                WindowIndex: windowIndex++,
                SnpCount: snpCount,
                ExtremeCount: extreme,
                ProportionExtreme: (double)extreme / snpCount);
        }
    }

    /// <summary>
    /// Integrates the EHH decay curve for one core-allele subset outward in both directions from the
    /// focal SNP using the trapezoidal rule, summing the areas to the left and right and truncating
    /// each direction where EHH first drops below the 0.05 cutoff (Voight et al. 2006; Szpiech &amp;
    /// Hernandez 2014, Eq. 4/7).
    /// </summary>
    private static double IntegrateEhh(
        IReadOnlyList<string> haplotypes,
        IReadOnlyList<int> positions,
        int coreIndex,
        IReadOnlyList<int> coreChromosomes)
    {
        double area = 0;
        area += IntegrateDirection(haplotypes, positions, coreIndex, coreChromosomes, step: +1);
        area += IntegrateDirection(haplotypes, positions, coreIndex, coreChromosomes, step: -1);
        return area;
    }

    private static double IntegrateDirection(
        IReadOnlyList<string> haplotypes,
        IReadOnlyList<int> positions,
        int coreIndex,
        IReadOnlyList<int> coreChromosomes,
        int step)
    {
        // At the core itself every core-carrying chromosome is identical, so EHH = 1.
        double previousEhh = 1;
        int previousPos = positions[coreIndex];
        double area = 0;

        for (int marker = coreIndex + step; marker >= 0 && marker < positions.Count; marker += step)
        {
            int lo = Math.Min(coreIndex, marker);
            int hi = Math.Max(coreIndex, marker);
            var window = new List<string>(coreChromosomes.Count);
            foreach (int chrom in coreChromosomes)
                window.Add(haplotypes[chrom].Substring(lo, hi - lo + 1));

            double ehh = CalculateEhh(window);
            int pos = positions[marker];

            // Add the trapezoid up to this marker, then stop once EHH has decayed below the cutoff.
            area += (previousEhh + ehh) / 2 * Math.Abs(pos - previousPos);

            if (ehh < EhhIntegrationCutoff)
                break;

            previousEhh = ehh;
            previousPos = pos;
        }

        return area;
    }

    /// <summary>
    /// Number of unordered pairs C(n, 2) = n(n − 1) / 2.
    /// </summary>
    private static double Choose2(int n) => n * (n - 1) / 2.0;

    #endregion

    #region Ancestry Analysis

    // ADMIXTURE default stopping criterion ε for the convergence rule (Equation 5):
    // declare convergence once the log-likelihood gain falls below ε.
    // Alexander, Novembre & Lange (2009), Genome Research 19(9):1655–1664, Eq. 5
    // ("we choose ε = 10⁻⁴ as the default stopping criterion in ADMIXTURE").
    private const double AncestryLogLikelihoodTolerance = 1e-4;

    /// <summary>
    /// Estimates individual ancestry (admixture) proportions by maximum likelihood given
    /// <b>fixed</b> reference-population allele frequencies, i.e. the supervised / projection
    /// mode of ADMIXTURE. For each individual the ancestry vector q (one fraction per reference
    /// population) is found with the FRAPPE expectation-maximization update on the binomial
    /// admixture log-likelihood of Alexander, Novembre &amp; Lange (2009).
    /// </summary>
    /// <param name="individuals">
    /// Individuals to estimate. <c>Genotypes[j]</c> is the observed number of copies of allele 1
    /// at SNP <c>j</c> (0, 1, or 2); any other value is treated as missing and that SNP is skipped
    /// for the individual. The genotype length must equal the reference-panel SNP count.
    /// </param>
    /// <param name="referencePops">
    /// Reference populations with fixed allele-1 frequencies (one per SNP, in [0,1]); all panels
    /// must cover the same SNP set in the same order.
    /// </param>
    /// <param name="maxIterations">Maximum EM iterations per individual (default 100).</param>
    /// <returns>
    /// One <see cref="AncestryProportion"/> per valid individual, whose <c>Proportions</c> are
    /// keyed by reference-population id and sum to 1.
    /// </returns>
    /// <remarks>
    /// Model (Alexander et al. 2009): q_ik is the fraction of individual i's genome from
    /// population k; f_kj is the allele-1 frequency in population k at SNP j. With F fixed, the
    /// EM update (their Equation 4) is
    /// q_ik^{n+1} = (1/2J) Σ_j [ g_ij·a_ijk + (2−g_ij)·b_ijk ], where
    /// a_ijk = q_ik f_kj / Σ_m q_im f_mj and b_ijk = q_ik (1−f_kj) / Σ_m q_im (1−f_mj).
    /// Iteration stops early once the log-likelihood gain (Equation 2) falls below
    /// <see cref="AncestryLogLikelihoodTolerance"/> (their Equation 5).
    /// </remarks>
    public static IEnumerable<AncestryProportion> EstimateAncestry(
        IEnumerable<(string IndividualId, IReadOnlyList<int> Genotypes)> individuals,
        IEnumerable<(string PopulationId, IReadOnlyList<double> AlleleFrequencies)> referencePops,
        int maxIterations = 100)
    {
        var indList = individuals.ToList();
        var refList = referencePops.ToList();

        if (indList.Count == 0 || refList.Count == 0)
            yield break;

        int k = refList.Count;
        int m = refList[0].AlleleFrequencies.Count;

        foreach (var (indId, genotypes) in indList)
        {
            if (genotypes.Count != m)
                continue;

            double[] proportions = EstimateIndividualAncestry(genotypes, refList, k, m, maxIterations);

            var propDict = new Dictionary<string, double>(k);
            for (int pop = 0; pop < k; pop++)
                propDict[refList[pop].PopulationId] = proportions[pop];

            yield return new AncestryProportion(indId, propDict);
        }
    }

    /// <summary>
    /// Runs the FRAPPE EM (Alexander et al. 2009, Eq. 4) for one individual with the reference
    /// allele frequencies held fixed, returning ancestry fractions that sum to 1.
    /// </summary>
    private static double[] EstimateIndividualAncestry(
        IReadOnlyList<int> genotypes,
        List<(string PopulationId, IReadOnlyList<double> AlleleFrequencies)> refList,
        int k,
        int m,
        int maxIterations)
    {
        // Initialize q uniformly over the K reference populations.
        var q = new double[k];
        for (int pop = 0; pop < k; pop++)
            q[pop] = 1.0 / k;

        double previousLogLik = AncestryLogLikelihood(genotypes, refList, q, k, m);

        for (int iter = 0; iter < maxIterations; iter++)
        {
            var next = new double[k];

            // EM update q_ik^{n+1} = (1/2J) Σ_j [ g_ij a_ijk + (2-g_ij) b_ijk ]  (Eq. 4),
            // where J counts only the informative (non-missing) SNPs for this individual.
            int informativeSnps = 0;
            for (int snp = 0; snp < m; snp++)
            {
                int g = genotypes[snp];
                if (g < 0 || g > 2)
                    continue; // missing genotype contributes no likelihood term (Eq. 2)
                informativeSnps++;

                // Admixed allele-1 / allele-2 frequencies for this individual: Σ_m q_im f_mj.
                double mixAllele1 = 0;
                double mixAllele2 = 0;
                for (int pop = 0; pop < k; pop++)
                {
                    double f = refList[pop].AlleleFrequencies[snp];
                    mixAllele1 += q[pop] * f;
                    mixAllele2 += q[pop] * (1 - f);
                }

                for (int pop = 0; pop < k; pop++)
                {
                    double f = refList[pop].AlleleFrequencies[snp];
                    double a = mixAllele1 > 0 ? q[pop] * f / mixAllele1 : 0;
                    double b = mixAllele2 > 0 ? q[pop] * (1 - f) / mixAllele2 : 0;
                    next[pop] += g * a + (2 - g) * b;
                }
            }

            if (informativeSnps == 0)
                break; // nothing informative: keep the uniform prior

            // Divide by 2J (J = informative SNP count). The EM preserves Σ_k q_ik = 1 exactly.
            double normalizer = 2.0 * informativeSnps;
            for (int pop = 0; pop < k; pop++)
                q[pop] = next[pop] / normalizer;

            double logLik = AncestryLogLikelihood(genotypes, refList, q, k, m);
            if (logLik - previousLogLik < AncestryLogLikelihoodTolerance)
                break; // converged per Eq. 5
            previousLogLik = logLik;
        }

        return q;
    }

    /// <summary>
    /// Binomial admixture log-likelihood for one individual given fixed allele frequencies
    /// (Alexander et al. 2009, Equation 2), summed over informative SNPs.
    /// </summary>
    private static double AncestryLogLikelihood(
        IReadOnlyList<int> genotypes,
        List<(string PopulationId, IReadOnlyList<double> AlleleFrequencies)> refList,
        double[] q,
        int k,
        int m)
    {
        double logLik = 0;
        for (int snp = 0; snp < m; snp++)
        {
            int g = genotypes[snp];
            if (g < 0 || g > 2)
                continue;

            double mixAllele1 = 0;
            double mixAllele2 = 0;
            for (int pop = 0; pop < k; pop++)
            {
                double f = refList[pop].AlleleFrequencies[snp];
                mixAllele1 += q[pop] * f;
                mixAllele2 += q[pop] * (1 - f);
            }

            if (g > 0 && mixAllele1 > 0)
                logLik += g * Math.Log(mixAllele1);
            if (g < 2 && mixAllele2 > 0)
                logLik += (2 - g) * Math.Log(mixAllele2);
        }
        return logLik;
    }

    #endregion

    #region Inbreeding

    // Default minimum number of homozygous SNPs a run must contain to be retained.
    // PLINK 1.9 --homozyg-snp default is 100 consecutive SNPs (Chang et al. 2015,
    // PLINK 1.9 "Runs of homozygosity" documentation, --homozyg-snp).
    private const int DefaultRohMinSnps = 100;

    // Default minimum physical length (in base pairs) for a retained run.
    // PLINK 1.9 --homozyg-kb default is 1000 kb = 1,000,000 bp (Chang et al. 2015).
    private const int DefaultRohMinLengthBp = 1_000_000;

    // Default maximum number of heterozygous (opposite) genotypes tolerated inside a
    // single run before it is broken. The consecutive-runs method of Marras et al.
    // (2015) allows a small number of opposite genotypes (maxOppRun) to account for
    // genotyping error; PLINK's scanning window likewise permits one heterozygous call
    // per window (--homozyg-window-het default 1).
    private const int DefaultRohMaxHeterozygotes = 1;

    // Default maximum physical gap (in base pairs) between two consecutive SNPs that may
    // still belong to the same run. PLINK 1.9 --homozyg-gap default is 1000 kb =
    // 1,000,000 bp (Chang et al. 2015): SNPs farther apart than this break the run.
    private const int DefaultRohMaxGapBp = 1_000_000;

    /// <summary>
    /// Calculates the genomic inbreeding coefficient F_ROH from runs of homozygosity:
    /// F_ROH = (Σ L_ROH) / L_AUTO, the total length of an individual's runs of homozygosity
    /// (above a chosen minimum length) divided by the length of the autosomal genome covered
    /// by SNPs (McQuillan et al. 2008, Eq. for F_roh = ΣL_roh / L_auto).
    /// </summary>
    /// <param name="rohSegments">
    /// Half-open ROH intervals <c>[Start, End)</c>; each contributes length <c>End − Start</c>.
    /// </param>
    /// <param name="genomeLength">
    /// L_AUTO — the SNP-covered autosomal genome length in the same units as the segments
    /// (base pairs). Must be positive.
    /// </param>
    /// <returns>
    /// F_ROH in [0, 1] when segments lie within the genome. Returns 0 when
    /// <paramref name="genomeLength"/> is non-positive (no defined denominator).
    /// </returns>
    public static double CalculateInbreedingFromROH(
        IEnumerable<(int Start, int End)> rohSegments,
        int genomeLength)
    {
        ArgumentNullException.ThrowIfNull(rohSegments);

        if (genomeLength <= 0)
            return 0;

        long totalROH = rohSegments.Sum(r => (long)(r.End - r.Start));
        return (double)totalROH / genomeLength;
    }

    /// <summary>
    /// Identifies runs of homozygosity (ROH) with the window-free consecutive-runs method
    /// of Marras et al. (2015): the genome is scanned SNP by SNP in ascending position
    /// order; a candidate run is extended while it contains at most
    /// <paramref name="maxHeterozygotes"/> opposite (heterozygous) genotypes and no gap
    /// between consecutive SNPs exceeds <paramref name="maxGap"/>. A run that violates either
    /// limit is closed (ending at the last SNP that still satisfied them), and a new run
    /// starts at the breaking SNP. A closed run is reported only when it contains at least
    /// <paramref name="minSnps"/> homozygous SNPs and spans at least <paramref name="minLength"/>
    /// base pairs (PLINK 1.9 --homozyg-snp / --homozyg-kb thresholds; Chang et al. 2015).
    /// </summary>
    /// <param name="genotypes">
    /// Per-SNP <c>(Position, Genotype)</c> pairs, where genotype 0 = homozygous reference and
    /// 2 = homozygous alternate (both homozygous) and 1 = heterozygous (opposite). Positions
    /// need not be pre-sorted; they are ordered ascending internally.
    /// </param>
    /// <param name="minSnps">Minimum number of SNPs in a retained run (default 100; PLINK --homozyg-snp).</param>
    /// <param name="minLength">Minimum physical length in bp of a retained run (default 1,000,000; PLINK --homozyg-kb 1000).</param>
    /// <param name="maxHeterozygotes">Maximum opposite (heterozygous) genotypes tolerated within a run (default 1).</param>
    /// <param name="maxGap">Maximum bp gap between consecutive SNPs in one run (default 1,000,000; PLINK --homozyg-gap 1000).</param>
    /// <returns>
    /// The retained runs as <c>(Start, End, SnpCount)</c>, where Start/End are the positions of
    /// the first and last SNP of the run (inclusive) and SnpCount is the number of SNPs in it,
    /// emitted in ascending Start order.
    /// </returns>
    /// <exception cref="ArgumentNullException">Thrown when <paramref name="genotypes"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// Thrown when <paramref name="minSnps"/> &lt; 1, or any of <paramref name="minLength"/>,
    /// <paramref name="maxHeterozygotes"/>, <paramref name="maxGap"/> is negative.
    /// </exception>
    public static IEnumerable<(int Start, int End, int SnpCount)> FindROH(
        IEnumerable<(int Position, int Genotype)> genotypes,
        int minSnps = DefaultRohMinSnps,
        int minLength = DefaultRohMinLengthBp,
        int maxHeterozygotes = DefaultRohMaxHeterozygotes,
        int maxGap = DefaultRohMaxGapBp)
    {
        ArgumentNullException.ThrowIfNull(genotypes);
        if (minSnps < 1)
            throw new ArgumentOutOfRangeException(nameof(minSnps), minSnps, "Minimum SNP count must be at least 1.");
        if (minLength < 0)
            throw new ArgumentOutOfRangeException(nameof(minLength), minLength, "Minimum length cannot be negative.");
        if (maxHeterozygotes < 0)
            throw new ArgumentOutOfRangeException(nameof(maxHeterozygotes), maxHeterozygotes, "Maximum heterozygotes cannot be negative.");
        if (maxGap < 0)
            throw new ArgumentOutOfRangeException(nameof(maxGap), maxGap, "Maximum gap cannot be negative.");

        return FindROHIterator(genotypes, minSnps, minLength, maxHeterozygotes, maxGap);
    }

    private static IEnumerable<(int Start, int End, int SnpCount)> FindROHIterator(
        IEnumerable<(int Position, int Genotype)> genotypes,
        int minSnps,
        int minLength,
        int maxHeterozygotes,
        int maxGap)
    {
        var genoList = genotypes.OrderBy(g => g.Position).ToList();
        if (genoList.Count == 0)
            yield break;

        // State of the currently growing run. The run is reported on the closed interval
        // [runStartIndex .. lastHomIndex]: a run must begin and end on a homozygous SNP, so
        // trailing tolerated heterozygotes are not part of the emitted run. snpCountAtLastHom
        // is the SNP count of that emitted interval (interior tolerated heterozygotes included).
        int runStartIndex = 0;     // first SNP of the current run (homozygous)
        int snpCount = 0;          // SNPs scanned into the current run so far
        int hetCount = 0;          // opposite genotypes inside the current run so far
        int lastHomIndex = 0;      // index of the most recent homozygous SNP in the run
        int snpCountAtLastHom = 0; // snpCount as of lastHomIndex (the emitted interval size)

        bool QualifiesForEmit(out (int, int, int) run)
        {
            int start = genoList[runStartIndex].Position;
            int end = genoList[lastHomIndex].Position;
            run = (start, end, snpCountAtLastHom);
            return snpCountAtLastHom >= minSnps && end - start >= minLength;
        }

        for (int i = 0; i < genoList.Count; i++)
        {
            var (pos, geno) = genoList[i];
            bool isHet = geno == 1;

            // A gap larger than maxGap breaks the run before this SNP is considered.
            bool gapBreak = snpCount > 0 && pos - genoList[i - 1].Position > maxGap;
            // Adding this SNP would push opposite-genotype count past the tolerance.
            bool hetBreak = isHet && hetCount + 1 > maxHeterozygotes;

            if (snpCount > 0 && (gapBreak || hetBreak))
            {
                if (QualifiesForEmit(out var run))
                    yield return run;

                // Restart a fresh run at the breaking SNP. A heterozygous breaker cannot seed a
                // homozygous run, so begin counting from the next homozygous SNP instead.
                runStartIndex = i;
                snpCount = isHet ? 0 : 1;
                hetCount = 0;
                lastHomIndex = i;
                snpCountAtLastHom = isHet ? 0 : 1;
                continue;
            }

            if (snpCount == 0)
            {
                if (isHet)
                    continue; // skip leading heterozygous SNPs until a run can start
                runStartIndex = i;
            }

            snpCount++;
            if (isHet)
            {
                hetCount++;
            }
            else
            {
                lastHomIndex = i;
                snpCountAtLastHom = snpCount;
            }
        }

        if (snpCount > 0 && QualifiesForEmit(out var finalRun))
            yield return finalRun;
    }

    #endregion
}
