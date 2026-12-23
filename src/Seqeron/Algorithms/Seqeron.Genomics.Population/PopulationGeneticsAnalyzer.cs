using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Population;

/// <summary>
/// Provides algorithms for population genetics analysis.
/// </summary>
public static partial class PopulationGeneticsAnalyzer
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
        int AnalyzedSites)
    {
        /// <summary>How missing data was treated.</summary>
        public MissingDataHandling MissingData { get; init; }

        /// <summary>
        /// Σ over analysed sites of the mean number of differences per pair (k̂, the π term of
        /// Tajima's D; pixy <c>raw_pi</c>).
        /// </summary>
        public double SumOfPairwiseDifferences { get; init; }

        /// <summary>Σ over analysed sites of (number of observed alleles − 1): the minimum number of mutations.</summary>
        public long MutationCount { get; init; }

        /// <summary>Number of pairwise allele comparisons that differ, over all analysed sites.</summary>
        public long DifferingComparisons { get; init; }

        /// <summary>Number of pairwise comparisons between determined alleles, over all analysed sites.</summary>
        public long TotalComparisons { get; init; }

        /// <summary>
        /// Available case only: comparisons lost to missing data, n(n−1)/2 · (all alignment columns) −
        /// <see cref="TotalComparisons"/> (pixy <c>total_missing</c>). Zero under complete deletion,
        /// which drops whole columns instead.
        /// </summary>
        public long MissingComparisons { get; init; }
    }

    /// <summary>
    /// Treatment of missing data (gap, N, IUPAC ambiguity code, '?') in the diversity statistics.
    /// </summary>
    public enum MissingDataHandling
    {
        /// <summary>A column is analysed only when every sequence has a determined state there.</summary>
        CompleteDeletion = 0,

        /// <summary>
        /// Every column is analysed with the sequences that have a determined state there
        /// (available case): pixy π (Korunes &amp; Samuk 2021), Watterson's θ and Tajima's D of
        /// Bailey, Stevison &amp; Samuk (2025).
        /// </summary>
        AvailableCase = 1,
    }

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
    /// Result of the Hardy-Weinberg test of a biallelic X-chromosomal marker
    /// (<see cref="TestHardyWeinbergXLinked"/>).
    /// </summary>
    /// <param name="VariantId">Identifier echoed from the input.</param>
    /// <param name="MaleA">Hemizygous males carrying allele A.</param>
    /// <param name="MaleB">Hemizygous males carrying allele B.</param>
    /// <param name="FemaleAA">Female AA homozygotes.</param>
    /// <param name="FemaleAB">Female heterozygotes.</param>
    /// <param name="FemaleBB">Female BB homozygotes.</param>
    /// <param name="ExpectedMaleA">n_m · p_A.</param>
    /// <param name="ExpectedMaleB">n_m · p_B.</param>
    /// <param name="ExpectedFemaleAA">n_f · p_A².</param>
    /// <param name="ExpectedFemaleAB">n_f · 2 p_A p_B.</param>
    /// <param name="ExpectedFemaleBB">n_f · p_B².</param>
    /// <param name="MaleAlleleFrequency">Frequency of A among males; NaN without males.</param>
    /// <param name="FemaleAlleleFrequency">Frequency of A among females; NaN without females.</param>
    /// <param name="ChiSquare">Pearson statistic over the five classes (no continuity correction).</param>
    /// <param name="PValue">P-value of the requested method.</param>
    /// <param name="InEquilibrium"><c>PValue ≥ α</c>.</param>
    public readonly record struct XLinkedHardyWeinbergResult(
        string VariantId,
        int MaleA,
        int MaleB,
        int FemaleAA,
        int FemaleAB,
        int FemaleBB,
        double ExpectedMaleA,
        double ExpectedMaleB,
        double ExpectedFemaleAA,
        double ExpectedFemaleAB,
        double ExpectedFemaleBB,
        double MaleAlleleFrequency,
        double FemaleAlleleFrequency,
        double ChiSquare,
        double PValue,
        bool InEquilibrium);

    /// <summary>How <see cref="TestHardyWeinbergMultiallelic"/> evaluates the permutation distribution.</summary>
    public enum MultiallelicHweMethod
    {
        /// <summary>Full enumeration of the genotype tables with the observed allele counts (Louis &amp; Dempster 1987).</summary>
        Exact = 0,

        /// <summary>Monte Carlo sampling of allele permutations (Guo &amp; Thompson 1992).</summary>
        MonteCarlo = 1,
    }

    /// <summary>
    /// Result of <see cref="TestHardyWeinbergMultiallelic"/>.
    /// </summary>
    /// <param name="VariantId">Identifier echoed from the input.</param>
    /// <param name="AlleleCounts">Allele counts (males once, females twice), in the input allele order.</param>
    /// <param name="Females">Number of diploid genotypes (all individuals for an autosomal marker).</param>
    /// <param name="Males">Number of hemizygous individuals (0 for an autosomal marker).</param>
    /// <param name="SampleProbability">Probability of the observed table given the allele counts.</param>
    /// <param name="PValue">Total probability of the tables no more probable than the observed one.</param>
    /// <param name="MidPValue"><paramref name="PValue"/> minus half of <paramref name="SampleProbability"/>.</param>
    /// <param name="ChiSquare">Pearson statistic over all genotype (and hemizygote) classes.</param>
    /// <param name="DegreesOfFreedom">k(k−1)/2 for k observed alleles; k(k+1)/2 − 1 with males and females.</param>
    /// <param name="ChiSquarePValue">χ² upper tail (asymptotic); 1 when there are no degrees of freedom.</param>
    /// <param name="Method">How the P-values were computed.</param>
    /// <param name="Evaluations">Tables enumerated (exact) or permutations drawn (Monte Carlo).</param>
    /// <param name="StandardError">Monte Carlo standard error of <paramref name="PValue"/>; 0 for the exact test.</param>
    /// <param name="InEquilibrium"><c>PValue ≥ α</c>.</param>
    public readonly record struct MultiallelicHardyWeinbergResult(
        string VariantId,
        IReadOnlyList<long> AlleleCounts,
        long Females,
        long Males,
        double SampleProbability,
        double PValue,
        double MidPValue,
        double ChiSquare,
        int DegreesOfFreedom,
        double ChiSquarePValue,
        MultiallelicHweMethod Method,
        long Evaluations,
        double StandardError,
        bool InEquilibrium);

    /// <summary>
    /// Linkage disequilibrium between two biallelic variants, from unphased genotypes.
    /// Every statistic is <see cref="double.NaN"/> when either variant has no variation among the
    /// individuals genotyped at both.
    /// </summary>
    /// <param name="Variant1">Identifier of the first variant.</param>
    /// <param name="Variant2">Identifier of the second variant.</param>
    /// <param name="DPrime">|D′| (Lewontin 1964), from the maximum-likelihood haplotype frequencies.</param>
    /// <param name="RSquared">Squared correlation of the allele counts 0/1/2 (no phasing; PLINK <c>--r2</c>,
    /// Rogers &amp; Huff 2009).</param>
    /// <param name="Distance">Distance supplied by the caller.</param>
    /// <param name="D">Signed D = P(both counted alleles on one haplotype) − p₁p₂, maximum likelihood.</param>
    /// <param name="HaplotypeRSquared">D² / (p₁q₁p₂q₂) from the same haplotype frequencies (PLINK <c>--ld</c>).</param>
    public readonly record struct LinkageDisequilibrium(
        string Variant1,
        string Variant2,
        double DPrime,
        double RSquared,
        double Distance,
        double D,
        double HaplotypeRSquared);

    /// <summary>
    /// Represents a haplotype block.
    /// </summary>
    /// <param name="Start">Position of the first variant of the block.</param>
    /// <param name="End">Position of the last variant of the block.</param>
    /// <param name="Variants">Identifiers of the block's variants (those passing the MAF filter).</param>
    /// <param name="Haplotypes">EM haplotype frequencies; one character per entry of <paramref name="Variants"/>,
    /// the number of counted alleles that haplotype carries there ('0' or '1').</param>
    public readonly record struct HaplotypeBlock(
        int Start,
        int End,
        IReadOnlyList<string> Variants,
        IReadOnlyList<(string Haplotype, double Frequency)> Haplotypes);

    /// <summary>
    /// Parameters of <see cref="FindHaplotypeBlocks"/>. The defaults are those of Gabriel et al. (2002)
    /// as implemented by Haploview and PLINK 1.9 <c>--blocks</c>.
    /// </summary>
    public sealed record HaplotypeBlockOptions
    {
        /// <summary>Variants with a smaller minor allele frequency are ignored.</summary>
        public double MinMaf { get; init; } = 0.05;

        /// <summary>Lower D′ confidence bound required for "strong LD".</summary>
        public double StrongLowCi { get; init; } = 0.70;

        /// <summary>Upper D′ confidence bound required for "strong LD".</summary>
        public double StrongHighCi { get; init; } = 0.98;

        /// <summary>A pair with an upper D′ confidence bound below this is evidence of recombination.</summary>
        public double RecombinationHighCi { get; init; } = 0.90;

        /// <summary>The strong-LD share of informative pairs must be strictly greater than this.</summary>
        public double InformativeFraction { get; init; } = 0.95;

        /// <summary>Maximum distance in base pairs between the outermost variants of a block.</summary>
        public int MaxSpan { get; init; } = 200_000;

        /// <summary>Limit 2-variant blocks to 20 kb and 3-variant blocks to 30 kb.</summary>
        public bool LimitSmallBlockSpan { get; init; } = true;

        /// <summary>Haplotypes of a block with a smaller estimated frequency are not reported.</summary>
        public double MinHaplotypeFrequency { get; init; } = 0.01;

        /// <summary>
        /// Per individual (genotype order): whether it is a founder (no parent in the data set). Like PLINK
        /// <c>--blocks</c> and Haploview, only founders are used — for the MAF filter, the D′ bounds and the
        /// haplotype frequencies. Null = every individual is a founder.
        /// </summary>
        public IReadOnlyList<bool>? Founders { get; init; }

        /// <summary>
        /// The variants are on the non-pseudoautosomal part of chromosome X: a male is hemizygous, so a
        /// homozygous call counts as one haplotype (and one allele) and a heterozygous call is treated as missing
        /// (PLINK and Haploview). Requires <see cref="Males"/>.
        /// </summary>
        public bool ChromosomeX { get; init; }

        /// <summary>Per individual (genotype order): true for males. Used only when <see cref="ChromosomeX"/>.</summary>
        public IReadOnlyList<bool>? Males { get; init; }
    }

    /// <summary>
    /// Represents selection scan result. <paramref name="PValue"/> is NaN when no sourced P-value exists for the test.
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
    /// <param name="UnstandardizedIHS">ln(iHH_A / iHH_D) per Voight et al. (2006); NaN when undefined.</param>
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

    // Missing data. The default is complete deletion (ape dist.dna pairwise.deletion = FALSE,
    // the pegas nuc.div default): an alignment column is analysed only when every sequence has a
    // determined state there. Tajima (1989) assumes the same n at every site, so S, k-hat, a1 and
    // the variance constants all refer to the same columns and the same sample size.
    // MissingDataHandling.AvailableCase keeps every column with the alleles observed there (pixy).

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
        IEnumerable<IReadOnlyList<char>> sequences) =>
        CalculateNucleotideDiversity(sequences, MissingDataHandling.CompleteDeletion);

    /// <summary>
    /// Nucleotide diversity π with the chosen treatment of missing data.
    /// </summary>
    /// <param name="sequences">As in <see cref="CalculateNucleotideDiversity(IEnumerable{IReadOnlyList{char}})"/>.</param>
    /// <param name="missingData">
    /// <see cref="MissingDataHandling.CompleteDeletion"/> (mean per complete column) or
    /// <see cref="MissingDataHandling.AvailableCase"/>: Σ_sites differing pairs / Σ_sites compared
    /// pairs, where a site's pairs are formed among its determined alleles (pixy,
    /// Korunes &amp; Samuk 2021, Mol Ecol Resour 21:1359). The latter is a ratio of sums, not the
    /// mean of the per-site ratios.
    /// </param>
    /// <returns>π per site; <see cref="double.NaN"/> when there is no pair to compare.</returns>
    /// <exception cref="ArgumentException">A null sequence or unequal lengths.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An undefined <paramref name="missingData"/> value.</exception>
    public static double CalculateNucleotideDiversity(
        IEnumerable<IReadOnlyList<char>> sequences,
        MissingDataHandling missingData)
    {
        var sites = SummarizeSites(sequences, missingData);
        if (sites.SampleSize < 2 || sites.TotalComparisons == 0)
            return double.NaN;

        return missingData == MissingDataHandling.AvailableCase
            ? (double)sites.DifferingComparisons / sites.TotalComparisons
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
    /// deletion, see <see cref="CalculateNucleotideDiversity(IEnumerable{IReadOnlyList{char}})"/>).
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
        IEnumerable<IReadOnlyList<char>> sequences) =>
        CalculateDiversityStatistics(sequences, MissingDataHandling.CompleteDeletion);

    /// <summary>
    /// π, θ_W, Tajima's D, S and gene diversity with the chosen treatment of missing data.
    /// </summary>
    /// <remarks>
    /// <para>
    /// <see cref="MissingDataHandling.CompleteDeletion"/> is
    /// <see cref="CalculateDiversityStatistics(IEnumerable{IReadOnlyList{char}})"/>.
    /// </para>
    /// <para>
    /// <see cref="MissingDataHandling.AvailableCase"/> analyses every column with at least one
    /// determined allele (<see cref="DiversityStatistics.AnalyzedSites"/> = L); with nᵢ determined
    /// and kᵢ distinct alleles at site i (pixy 2.2 <c>calc.py</c>):
    /// </para>
    /// <list type="bullet">
    /// <item>π = Σ differing pairs / Σ compared pairs (Korunes &amp; Samuk 2021).</item>
    /// <item>θ_W = [Σ (kᵢ − 1)/a₁(nᵢ)] / L (Bailey, Stevison &amp; Samuk 2025). kᵢ − 1 is the minimum
    /// number of mutations (Tajima 1996), equal to 1 at a biallelic site.</item>
    /// <item>D = (k̂ − Σ (kᵢ − 1)/a₁(nᵢ)) / √(e₁·s + e₂·s·(s−1)), with k̂ = Σ per-site mean pairwise
    /// differences, s = Σ (kᵢ − 1) and e₁, e₂ at n̄ = round(Σnᵢ / L) (Bailey et al. 2025). NaN when
    /// s = 0 or n̄ &lt; 4 (e₁ = e₂ = 0 for n = 2, 3).</item>
    /// <item>Gene diversity (1 − Σp², and its n/(n−1) form) is averaged over the sites with at least
    /// two determined alleles.</item>
    /// </list>
    /// <para>No P-value is given: the null distributions of Tajima (1989) assume one n for all sites.</para>
    /// </remarks>
    /// <exception cref="ArgumentException">A null sequence or unequal lengths.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An undefined <paramref name="missingData"/> value.</exception>
    public static DiversityStatistics CalculateDiversityStatistics(
        IEnumerable<IReadOnlyList<char>> sequences,
        MissingDataHandling missingData)
    {
        var sites = SummarizeSites(sequences, missingData);
        int n = sites.SampleSize;
        int length = sites.AnalyzedSites;
        bool availableCase = missingData == MissingDataHandling.AvailableCase;

        if (n < 2 || sites.TotalComparisons == 0)
        {
            return new DiversityStatistics(double.NaN, double.NaN, double.NaN, 0, n,
                double.NaN, double.NaN, double.NaN, length) { MissingData = missingData };
        }

        double pi, theta, tajimasD, expected, expectedUnbiased;

        if (availableCase)
        {
            pi = (double)sites.DifferingComparisons / sites.TotalComparisons;
            theta = sites.WattersonSum / length;
            tajimasD = AvailableCaseTajimasD(sites);
            expected = sites.GeneDiversitySum / sites.PairSites;
            expectedUnbiased = sites.PairwiseDifferences / sites.PairSites;
        }
        else
        {
            pi = sites.PairwiseDifferences / length;
            theta = CalculateWattersonTheta(sites.SegregatingSites, n, length);
            tajimasD = CalculateTajimasD(sites.PairwiseDifferences, sites.SegregatingSites, n);
            expected = sites.GeneDiversitySum / length;
            expectedUnbiased = pi;
        }

        long possiblePerSite = (long)n * (n - 1) / 2;

        return new DiversityStatistics(
            NucleotideDiversity: pi,
            WattersonTheta: theta,
            TajimasD: tajimasD,
            SegregratingSites: sites.SegregatingSites,
            SampleSize: n,
            HeterozygosityObserved: double.NaN,
            HeterozygosityExpected: expected,
            HeterozygosityExpectedUnbiased: expectedUnbiased,
            AnalyzedSites: length)
        {
            MissingData = missingData,
            SumOfPairwiseDifferences = sites.PairwiseDifferences,
            MutationCount = sites.MutationCount,
            DifferingComparisons = sites.DifferingComparisons,
            TotalComparisons = sites.TotalComparisons,
            MissingComparisons = availableCase ? possiblePerSite * sites.Columns - sites.TotalComparisons : 0,
        };
    }

    // Bailey, Stevison & Samuk (2025); pixy calc_tajima_d / calc_tajima_d_stdev.
    private static double AvailableCaseTajimasD(in SiteSummary sites)
    {
        long mutations = sites.MutationCount;
        int meanSampleSize = (int)Math.Round((double)sites.ObservedAlleles / sites.AnalyzedSites);

        if (mutations == 0 || meanSampleSize < 4)
            return double.NaN;

        var (_, e1, e2) = TajimaConstants(meanSampleSize);
        double s = mutations;

        return (sites.PairwiseDifferences - sites.WattersonSum) / Math.Sqrt(e1 * s + e2 * s * (s - 1));
    }

    private readonly record struct SiteSummary(
        int SampleSize,
        int AnalyzedSites,
        int SegregatingSites,
        double PairwiseDifferences,
        double GeneDiversitySum,
        int PairSites,
        long ObservedAlleles,
        long MutationCount,
        long DifferingComparisons,
        long TotalComparisons,
        double WattersonSum,
        int Columns);

    /// <summary>
    /// Per-column allele counts over the analysed sites (complete columns, or every column with a
    /// determined allele): S, k̂ = Σ_sites (differing pairs / compared pairs) — under complete
    /// deletion equal to the mean over sequence pairs — Σ_sites (1 − Σpᵢ²), the comparison totals
    /// and Σ (k − 1)/a₁(nᵢ).
    /// </summary>
    private static SiteSummary SummarizeSites(
        IEnumerable<IReadOnlyList<char>> sequences,
        MissingDataHandling missingData)
    {
        ArgumentNullException.ThrowIfNull(sequences);
        if (!Enum.IsDefined(missingData))
            throw new ArgumentOutOfRangeException(nameof(missingData), missingData, "Unknown missing-data handling.");

        var seqList = sequences.ToList();
        int n = seqList.Count;

        if (seqList.Any(sequence => sequence is null))
            throw new ArgumentException("A sequence cannot be null.", nameof(sequences));
        if (n > 0 && seqList.Any(sequence => sequence.Count != seqList[0].Count))
            throw new ArgumentException("Aligned sequences must have equal length.", nameof(sequences));

        bool availableCase = missingData == MissingDataHandling.AvailableCase;
        int length = n == 0 ? 0 : seqList[0].Count;
        int analyzed = 0, segregating = 0, pairSites = 0;
        long observedAlleles = 0, mutations = 0, differing = 0, compared = 0;
        double differences = 0, geneDiversity = 0, wattersonSum = 0;
        var harmonic = availableCase ? new double[n + 1] : [];
        for (int i = 2; i < harmonic.Length; i++)
            harmonic[i] = harmonic[i - 1] + 1.0 / (i - 1);
        var counts = new int[128];
        var observed = new List<char>(16);

        for (int position = 0; position < length; position++)
        {
            int determined = 0;
            bool complete = true;
            for (int i = 0; i < n && (complete || availableCase); i++)
            {
                char state = DeterminedState(seqList[i][position]);
                if (state == '\0')
                {
                    complete = false;
                    continue;
                }

                determined++;
                if (counts[state]++ == 0)
                    observed.Add(state);
            }

            if (availableCase ? determined > 0 : complete)
            {
                analyzed++;
                observedAlleles += determined;
                long sitePairs = (long)determined * (determined - 1) / 2;
                compared += sitePairs;
                if (sitePairs > 0)
                    pairSites++;

                if (observed.Count > 1)
                {
                    segregating++;
                    mutations += observed.Count - 1;
                    if (availableCase)
                        wattersonSum += (observed.Count - 1) / harmonic[determined];

                    long samePairs = 0;
                    double sumSquares = 0;
                    foreach (char state in observed)
                    {
                        long count = counts[state];
                        samePairs += count * (count - 1) / 2;
                        sumSquares += (double)count / determined * ((double)count / determined);
                    }

                    differing += sitePairs - samePairs;
                    differences += (double)(sitePairs - samePairs) / sitePairs;
                    geneDiversity += 1 - sumSquares;
                }
            }

            foreach (char state in observed)
                counts[state] = 0;
            observed.Clear();
        }

        return new SiteSummary(n, analyzed, segregating, differences, geneDiversity, pairSites,
            observedAlleles, mutations, differing, compared, wattersonSum, length);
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

    /// <summary>
    /// Tests Hardy-Weinberg equilibrium for a biallelic X-chromosomal marker using both sexes
    /// (Graffelman &amp; Weir 2016, Heredity 116:558): males are hemizygous (counted A or B), females
    /// carry AA, AB or BB. The null hypothesis is Hardy-Weinberg proportions in females AND equal
    /// allele frequencies in the two sexes, so a sex difference in allele frequency also rejects it.
    /// <para>
    /// The exact test conditions on the total allele count n_A and on the numbers of males n_m and
    /// females n_f:
    /// P(m_A, f_AB) = n_A! n_B! n_m! n_f! 2^f_AB / (m_A! m_B! f_AA! f_AB! f_BB! (n_m + 2 n_f)!);
    /// the p-value is the total probability of all (m_A, f_AB) no more probable than the observed one
    /// (R <c>HardyWeinberg::HWExact(x.linked = TRUE)</c>). The mid-p variant subtracts half of the
    /// probability of the observed sample. <see cref="HardyWeinbergMethod.ChiSquare"/> refers
    /// <see cref="XLinkedHardyWeinbergResult.ChiSquare"/> to χ² with 2 degrees of freedom (1 when
    /// there are no males, the autosomal test).
    /// </para>
    /// <para>With no observations the exact p-value is 1 (mid-p 0.5) and χ² = 0.</para>
    /// </summary>
    /// <param name="variantId">Identifier echoed in the result.</param>
    /// <param name="maleA">Number of males carrying allele A (non-negative).</param>
    /// <param name="maleB">Number of males carrying allele B (non-negative).</param>
    /// <param name="femaleAA">Number of AA females (non-negative).</param>
    /// <param name="femaleAB">Number of heterozygous females (non-negative).</param>
    /// <param name="femaleBB">Number of BB females (non-negative).</param>
    /// <param name="significanceLevel">α in [0, 1].</param>
    /// <param name="method">How the p-value is computed; the default is the exact test.</param>
    /// <exception cref="ArgumentOutOfRangeException">
    /// A count is negative, <paramref name="significanceLevel"/> is NaN or outside [0, 1], or
    /// <paramref name="method"/> is not defined.
    /// </exception>
    public static XLinkedHardyWeinbergResult TestHardyWeinbergXLinked(
        string variantId,
        int maleA,
        int maleB,
        int femaleAA,
        int femaleAB,
        int femaleBB,
        double significanceLevel = 0.05,
        HardyWeinbergMethod method = HardyWeinbergMethod.Exact)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(maleA);
        ArgumentOutOfRangeException.ThrowIfNegative(maleB);
        ArgumentOutOfRangeException.ThrowIfNegative(femaleAA);
        ArgumentOutOfRangeException.ThrowIfNegative(femaleAB);
        ArgumentOutOfRangeException.ThrowIfNegative(femaleBB);
        if (!(significanceLevel >= 0 && significanceLevel <= 1))
            throw new ArgumentOutOfRangeException(nameof(significanceLevel), significanceLevel, "Must be in [0, 1].");
        if (!Enum.IsDefined(method))
            throw new ArgumentOutOfRangeException(nameof(method), method, "Unknown Hardy-Weinberg test method.");

        long males = (long)maleA + maleB;
        long females = (long)femaleAA + femaleAB + femaleBB;
        long alleles = males + 2 * females;
        long femaleACount = 2L * femaleAA + femaleAB;
        long aCount = maleA + femaleACount;

        double pA = alleles > 0 ? (double)aCount / alleles : 0;
        double pB = alleles > 0 ? (double)(alleles - aCount) / alleles : 0;

        double expectedMaleA = males * pA;
        double expectedMaleB = males * pB;
        double expectedAA = females * pA * pA;
        double expectedAB = females * 2 * pA * pB;
        double expectedBB = females * pB * pB;

        double chiSquare = PearsonTerm(maleA, expectedMaleA)
                           + PearsonTerm(maleB, expectedMaleB)
                           + PearsonTerm(femaleAA, expectedAA)
                           + PearsonTerm(femaleAB, expectedAB)
                           + PearsonTerm(femaleBB, expectedBB);

        double pValue = method switch
        {
            HardyWeinbergMethod.ChiSquare => StatisticsHelper.RegularizedGammaQ(males > 0 ? 1.0 : 0.5, chiSquare / 2.0),
            _ => XLinkedExactPValue(maleA, males, females, aCount, femaleAB,
                midP: method == HardyWeinbergMethod.ExactMidP),
        };

        return new XLinkedHardyWeinbergResult(
            variantId, maleA, maleB, femaleAA, femaleAB, femaleBB,
            expectedMaleA, expectedMaleB, expectedAA, expectedAB, expectedBB,
            males > 0 ? (double)maleA / males : double.NaN,
            females > 0 ? (double)femaleACount / (2 * females) : double.NaN,
            chiSquare,
            pValue,
            pValue >= significanceLevel);
    }

    /// <summary>
    /// Exact X-chromosome HWE p-value (Graffelman &amp; Weir 2016). The joint distribution of
    /// (male A count m, female heterozygotes h) is walked with exact neighbour ratios from its mode,
    /// column by column: h changes by 2 inside a column and by ±1 between columns (the parity of h is
    /// that of the female A count n_A − m). A direction is abandoned once its weights are below
    /// 1e-18 of the observed one, so large samples do not require the whole support.
    /// </summary>
    private static double XLinkedExactPValue(
        long observedM, long males, long females, long aCount, long observedHets, bool midP)
    {
        long alleles = males + 2 * females;
        if (alleles == 0)
            return midP ? 0.5 : 1.0;

        long minM = Math.Max(0, aCount - 2 * females);
        long maxM = Math.Min(males, aCount);
        // Mode of the hypergeometric distribution of the male A count.
        long modeM = Math.Clamp((long)Math.Floor((males + 1.0) * (aCount + 1.0) / (alleles + 2.0)), minM, maxM);

        const double modeWeight = 1e280;
        const double tieTolerance = 1e-9;

        // Female A count and the admissible heterozygote range of a column.
        long FemaleA(long m) => aCount - m;
        long MaxHets(long m) => Math.Min(FemaleA(m), 2 * females - FemaleA(m));
        long ModeHets(long m)
        {
            long a = FemaleA(m);
            long h = females > 0 ? (long)((double)a * (2 * females - a) / (2 * females)) : 0;
            if (((h ^ a) & 1) != 0)
                h++;
            return h > MaxHets(m) ? h - 2 : h;
        }

        // Weight of (m, h+2) and (m, h-2) from the weight of (m, h).
        double Up(double w, long m, long h)
        {
            long a = FemaleA(m);
            double homA = (a - h) / 2.0, homB = females - (a + h) / 2.0;
            return w * (4.0 * homA * homB / ((h + 2.0) * (h + 1.0)));
        }

        double Down(double w, long m, long h)
        {
            long a = FemaleA(m);
            double homA = (a - h) / 2.0 + 1, homB = females - (a + h) / 2.0 + 1;
            return w * (h * (h - 1.0) / (4.0 * homA * homB));
        }

        // Moves the anchor (h, w) of column m to the neighbouring column m ± 1, near that column's mode.
        (long H, double W) Step(long m, long h, double w, int direction)
        {
            long next = m + direction;
            long a = FemaleA(m);
            double homA = (a - h) / 2.0, homB = females - (a + h) / 2.0;
            long target = ModeHets(next);
            long nextHets = target > h ? h + 1 : h - 1;
            if (nextHets < 0 || nextHets > MaxHets(next))
                nextHets = nextHets == h + 1 ? h - 1 : h + 1;

            // Male part: P(m±1)/P(m) without the female factorials.
            double ratio = direction > 0
                ? (double)(males - m) / (m + 1)
                : (double)m / (males - m + 1);

            // Female part: 2^(h'-h) · fAA! h! fBB! / (fAA'! h'! fBB'!), one female A allele fewer (more).
            if (direction > 0)
                ratio *= nextHets < h ? h / (2.0 * (homB + 1)) : 2.0 * homA / (h + 1.0);
            else
                ratio *= nextHets < h ? h / (2.0 * (homA + 1)) : 2.0 * homB / (h + 1.0);

            double weight = w * ratio;
            while (nextHets + 2 <= target)
            {
                weight = Up(weight, next, nextHets);
                nextHets += 2;
            }

            while (nextHets - 2 >= target)
            {
                weight = Down(weight, next, nextHets);
                nextHets -= 2;
            }

            return (nextHets, weight);
        }

        long modeHets = ModeHets(modeM);

        // Weight of the observed sample.
        long columnHets = modeHets;
        double observedWeight = modeWeight;
        for (long m = modeM; m != observedM && observedWeight > 0;)
        {
            int direction = observedM > m ? 1 : -1;
            (columnHets, observedWeight) = Step(m, columnHets, observedWeight, direction);
            m += direction;
        }

        for (long h = columnHets; h < observedHets && observedWeight > 0; h += 2)
            observedWeight = Up(observedWeight, observedM, h);
        for (long h = columnHets; h > observedHets && observedWeight > 0; h -= 2)
            observedWeight = Down(observedWeight, observedM, h);

        // Below the range of double relative to the mode.
        if (!(observedWeight > 0))
            return 0;

        double threshold = observedWeight * (1 + tieTolerance);
        double cutoff = observedWeight * 1e-18;
        double total = 0, tail = 0;

        void Add(double weight)
        {
            total += weight;
            if (weight <= threshold)
                tail += weight;
        }

        void AddColumn(long m, long anchorHets, double anchorWeight)
        {
            Add(anchorWeight);
            double w = anchorWeight;
            for (long h = anchorHets; h + 2 <= MaxHets(m) && w > cutoff; h += 2)
            {
                w = Up(w, m, h);
                Add(w);
            }

            w = anchorWeight;
            for (long h = anchorHets; h - 2 >= 0 && w > cutoff; h -= 2)
            {
                w = Down(w, m, h);
                Add(w);
            }
        }

        AddColumn(modeM, modeHets, modeWeight);

        foreach (int direction in new[] { 1, -1 })
        {
            long end = direction > 0 ? maxM : minM;
            long hets = modeHets;
            double weight = modeWeight;
            for (long m = modeM; m != end && weight > cutoff * 1e-3; m += direction)
            {
                (hets, weight) = Step(m, hets, weight, direction);
                AddColumn(m + direction, hets, weight);
            }
        }

        double numerator = midP ? tail - 0.5 * observedWeight : tail;
        return Math.Min(1.0, numerator / total);
    }


    /// <summary>Largest number of individuals <see cref="TestHardyWeinbergMultiallelic"/> accepts.</summary>
    private const int MaxMultiallelicIndividuals = 5_000_000;

    /// <summary>Largest <c>maxTables</c> <see cref="TestHardyWeinbergMultiallelic"/> accepts.</summary>
    public const long MaxMultiallelicExactTables = 200_000_000;

    /// <summary>
    /// Work budget of the exact multi-allelic test: the number of allele-pair steps of the enumeration.
    /// It bounds the run time when there are so many alleles that one table alone takes millions of steps.
    /// </summary>
    public const long MaxMultiallelicExactSteps = 2_000_000_000;

    /// <summary>
    /// Work budget of the Monte Carlo multi-allelic test: <c>permutations</c> × (number of alleles drawn
    /// per permutation, 2 × females + males, plus the number of distinct alleles observed).
    /// </summary>
    public const long MaxMultiallelicMonteCarloWork = 1_000_000_000;

    /// <summary>
    /// Exact Hardy-Weinberg test for a marker with any number of alleles.
    /// <para>
    /// Conditional on the allele counts n_a of N diploid genotypes, a genotype table {n_ij} has
    /// probability N! ∏ n_a! 2^H / (∏ n_ij! (2N)!), H the number of heterozygotes (Levene 1949;
    /// Louis &amp; Dempster 1987, Biometrics 43:805). The p-value is the total probability of the tables
    /// no more probable than the observed one. <see cref="MultiallelicHweMethod.Exact"/> enumerates
    /// every table; their number grows quickly with N and the number of alleles, and the test refuses
    /// to go beyond <paramref name="maxTables"/>. <see cref="MultiallelicHweMethod.MonteCarlo"/>
    /// estimates the same p-value from <paramref name="permutations"/> random pairings of the alleles
    /// (Guo &amp; Thompson 1992, Biometrics 48:361), as R <c>HardyWeinberg::HWPerm.mult</c>.
    /// </para>
    /// <para>
    /// Run time is bounded: <paramref name="maxTables"/> ≤ <see cref="MaxMultiallelicExactTables"/>, the
    /// enumeration takes at most <see cref="MaxMultiallelicExactSteps"/> steps, and a Monte Carlo run needs
    /// <paramref name="permutations"/> × (2N + k) ≤ <see cref="MaxMultiallelicMonteCarloWork"/> (N diploids,
    /// k observed alleles; a male counts as one allele): with the default 100,000 permutations about
    /// N ≤ 4,999 autosomal individuals. Larger samples need fewer permutations.
    /// </para>
    /// <para>
    /// With <paramref name="maleAlleleCounts"/> the marker is X-chromosomal: males are hemizygous and
    /// the null hypothesis is HW proportions in females with equal allele frequencies in both sexes
    /// (Graffelman &amp; Weir 2016; R <c>HWTriExact</c> for three alleles). The density is then
    /// n_m! n_f! ∏ n_a! 2^H / (∏ m_a! ∏ f_ij! (n_m + 2 n_f)!).
    /// </para>
    /// </summary>
    /// <param name="variantId">Identifier echoed in the result.</param>
    /// <param name="genotypeCounts">
    /// Lower-triangular genotype counts: row i holds the counts of genotypes {j, i} for j = 0..i, so
    /// row i has i + 1 entries; for alleles A, B, C: [[AA], [AB, BB], [AC, BC, CC]].
    /// </param>
    /// <param name="maleAlleleCounts">
    /// X-chromosomal markers only: the number of males carrying each allele (one entry per row of
    /// <paramref name="genotypeCounts"/>, which then holds the female genotypes). Null for autosomes.
    /// </param>
    /// <param name="significanceLevel">α in [0, 1].</param>
    /// <param name="method">Exact enumeration (default) or Monte Carlo.</param>
    /// <param name="permutations">Monte Carlo replicates (positive; see the work budget above).</param>
    /// <param name="seed">Seed of the Monte Carlo generator; equal inputs give equal results.</param>
    /// <param name="maxTables">
    /// Largest number of tables the exact test may enumerate (1 to <see cref="MaxMultiallelicExactTables"/>).
    /// </param>
    /// <returns>
    /// The test result. With no observation, or a single observed allele, there is one possible table:
    /// p = 1. A Monte Carlo p-value is the fraction of replicates, and can be 0.
    /// </returns>
    /// <exception cref="ArgumentException">A table that is not lower-triangular, or male counts of another length.</exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// A negative count, more than 5,000,000 individuals, or an invalid option (including
    /// <paramref name="maxTables"/> above <see cref="MaxMultiallelicExactTables"/>).
    /// </exception>
    /// <exception cref="ArgumentException">A Monte Carlo run above <see cref="MaxMultiallelicMonteCarloWork"/>.</exception>
    /// <exception cref="InvalidOperationException">
    /// The exact test would exceed <paramref name="maxTables"/> or <see cref="MaxMultiallelicExactSteps"/>.
    /// </exception>
    public static MultiallelicHardyWeinbergResult TestHardyWeinbergMultiallelic(
        string variantId,
        IReadOnlyList<IReadOnlyList<int>> genotypeCounts,
        IReadOnlyList<int>? maleAlleleCounts = null,
        double significanceLevel = 0.05,
        MultiallelicHweMethod method = MultiallelicHweMethod.Exact,
        int permutations = 100_000,
        int seed = 1,
        long maxTables = 20_000_000)
    {
        ArgumentNullException.ThrowIfNull(genotypeCounts);
        if (!(significanceLevel >= 0 && significanceLevel <= 1))
            throw new ArgumentOutOfRangeException(nameof(significanceLevel), significanceLevel, "Must be in [0, 1].");
        if (!Enum.IsDefined(method))
            throw new ArgumentOutOfRangeException(nameof(method), method, "Unknown multi-allelic HWE method.");
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(permutations);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(maxTables);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(maxTables, MaxMultiallelicExactTables);

        int k = genotypeCounts.Count;
        for (int i = 0; i < k; i++)
        {
            if (genotypeCounts[i] is null || genotypeCounts[i].Count != i + 1)
                throw new ArgumentException("Row i of the lower-triangular genotype table must have i + 1 counts.",
                    nameof(genotypeCounts));
            if (genotypeCounts[i].Any(count => count < 0))
                throw new ArgumentOutOfRangeException(nameof(genotypeCounts), "Genotype counts cannot be negative.");
        }

        if (maleAlleleCounts is not null)
        {
            if (maleAlleleCounts.Count != k)
                throw new ArgumentException("Male allele counts need one entry per allele.", nameof(maleAlleleCounts));
            if (maleAlleleCounts.Any(count => count < 0))
                throw new ArgumentOutOfRangeException(nameof(maleAlleleCounts), "Allele counts cannot be negative.");
        }

        var alleleCounts = new long[k];
        long females = 0, males = 0;
        for (int i = 0; i < k; i++)
        {
            for (int j = 0; j <= i; j++)
            {
                long count = genotypeCounts[i][j];
                females += count;
                alleleCounts[i] += count;
                alleleCounts[j] += count;
            }

            if (maleAlleleCounts is not null)
            {
                males += maleAlleleCounts[i];
                alleleCounts[i] += maleAlleleCounts[i];
            }
        }

        if (females + males > MaxMultiallelicIndividuals)
            throw new ArgumentOutOfRangeException(nameof(genotypeCounts), females + males,
                $"At most {MaxMultiallelicIndividuals} individuals are supported.");

        long totalAlleles = males + 2 * females;
        if (method == MultiallelicHweMethod.MonteCarlo)
        {
            long perPermutation = totalAlleles + alleleCounts.Count(count => count > 0);
            if (permutations * perPermutation > MaxMultiallelicMonteCarloWork)
                throw new ArgumentException(
                    $"Monte Carlo work is limited to {MaxMultiallelicMonteCarloWork} allele draws: {permutations} permutations " +
                    $"of this sample need {permutations * perPermutation}; use at most " +
                    $"{MaxMultiallelicMonteCarloWork / perPermutation} permutations.", nameof(permutations));
        }

        // Compensated (Kahan) summation: the table is used for differences between nearby tables.
        var logFactorial = new double[totalAlleles + 1];
        double sum = 0, compensation = 0;
        for (int i = 2; i < logFactorial.Length; i++)
        {
            double addend = Math.Log(i) - compensation;
            double next = sum + addend;
            compensation = next - sum - addend;
            sum = next;
            logFactorial[i] = sum;
        }

        // ln of the factor common to all tables: n_m! n_f! ∏ n_a! / n_t!.
        double logConstant = logFactorial[males] + logFactorial[females] - logFactorial[totalAlleles];
        foreach (long count in alleleCounts)
            logConstant += logFactorial[count];

        double observedTerm = 0;
        for (int i = 0; i < k; i++)
        {
            for (int j = 0; j <= i; j++)
                observedTerm += (i != j ? genotypeCounts[i][j] * Math.Log(2) : 0) - logFactorial[genotypeCounts[i][j]];
            if (maleAlleleCounts is not null)
                observedTerm -= logFactorial[maleAlleleCounts[i]];
        }

        var (chiSquare, degreesOfFreedom) = MultiallelicChiSquare(genotypeCounts, maleAlleleCounts, alleleCounts, females, males);
        double chiSquarePValue = degreesOfFreedom > 0
            ? StatisticsHelper.RegularizedGammaQ(degreesOfFreedom / 2.0, chiSquare / 2.0)
            : 1.0;

        // Only observed alleles take part in the tables.
        var counts = alleleCounts.Where(count => count > 0).Select(count => (int)count).Order().ToArray();
        double sampleProbability = Math.Exp(logConstant + observedTerm);

        double pValue, standardError = 0;
        long evaluations;

        if (method == MultiallelicHweMethod.Exact)
        {
            (pValue, evaluations) = EnumerateHardyWeinbergTables(
                counts, (int)males, logFactorial, logConstant, observedTerm, maxTables);
        }
        else
        {
            pValue = SampleHardyWeinbergTables(counts, (int)males, logFactorial, observedTerm, permutations, seed);
            evaluations = permutations;
            standardError = Math.Sqrt(pValue * (1 - pValue) / permutations);
        }

        return new MultiallelicHardyWeinbergResult(
            variantId, alleleCounts, females, males, sampleProbability, pValue,
            Math.Max(0, pValue - 0.5 * sampleProbability),
            chiSquare, degreesOfFreedom, chiSquarePValue, method, evaluations, standardError,
            pValue >= significanceLevel);
    }

    private static (double ChiSquare, int DegreesOfFreedom) MultiallelicChiSquare(
        IReadOnlyList<IReadOnlyList<int>> genotypeCounts,
        IReadOnlyList<int>? maleAlleleCounts,
        long[] alleleCounts,
        long females,
        long males)
    {
        long total = males + 2 * females;
        int observedAlleles = alleleCounts.Count(count => count > 0);
        if (observedAlleles < 2)
            return (0, 0);

        double chiSquare = 0;
        for (int i = 0; i < genotypeCounts.Count; i++)
        {
            double pi = (double)alleleCounts[i] / total;
            for (int j = 0; j <= i; j++)
            {
                double pj = (double)alleleCounts[j] / total;
                chiSquare += PearsonTerm(genotypeCounts[i][j], females * (i == j ? pi * pi : 2 * pi * pj));
            }

            if (maleAlleleCounts is not null)
                chiSquare += PearsonTerm(maleAlleleCounts[i], males * pi);
        }

        int k = observedAlleles;
        // Classes − 1 (−1 more with two fixed sex totals) − (k − 1) allele frequencies.
        int degreesOfFreedom = k * (k - 1) / 2;
        if (males > 0)
            degreesOfFreedom = females == 0 ? 0 : k * (k + 1) / 2 - 1;
        return (chiSquare, degreesOfFreedom);
    }

    // Relative tolerance on probabilities (as a difference of logarithms) under which two tables tie.
    private const double TableTieTolerance = 1e-7;

    /// <summary>
    /// Sums the probabilities of all male allele vectors and female genotype tables with the given
    /// allele counts that are no more probable than the observed table.
    /// </summary>
    private static (double PValue, long Tables) EnumerateHardyWeinbergTables(
        int[] alleleCounts, int males, double[] logFactorial, double logConstant, double observedTerm, long maxTables)
    {
        int k = alleleCounts.Length;
        var remaining = (int[])alleleCounts.Clone();
        double log2 = Math.Log(2);
        double total = 0, tail = 0;
        long tables = 0;

        // Terms are taken relative to the observed table, so a tail far below 1 keeps its precision.
        void Leaf(double term)
        {
            if (++tables > maxTables)
                throw new InvalidOperationException(
                    $"The exact test needs more than {maxTables} genotype tables; raise maxTables or use the Monte Carlo method.");

            double relative = term - observedTerm;
            double weight = Math.Exp(logConstant + term);
            total += weight;
            if (relative <= TableTieTolerance)
                tail += weight;
        }

        if (k == 0)
            return (1.0, 1);

        // Depth-first enumeration on an explicit stack: the depth grows as k²/2, too deep for recursion.
        // Stages: the allele vector of the hemizygous males (empty for autosomes), then for each allele i
        // its homozygote count followed by its heterozygote counts with the alleles j > i.
        var stack = new EnumerationChoice[64];
        int depth = 0;
        var stage = EnumerationStage.Males;
        int i = 0, j = 0;
        int left = males, available = alleleCounts.Sum();
        double term = 0;
        long steps = 0;

        while (true)
        {
            // Visit the current node: open a choice (value from Low to High) or reach a leaf.
            if (++steps > MaxMultiallelicExactSteps)
                throw new InvalidOperationException(
                    $"The exact test needs more than {MaxMultiallelicExactSteps} enumeration steps for {k} alleles; " +
                    "use the Monte Carlo method.");

            int low = 1, high = 0; // empty range: backtrack
            if (stage == EnumerationStage.Males)
            {
                if (i < k)
                {
                    available -= alleleCounts[i];
                    low = Math.Max(0, left - available);
                    high = Math.Min(left, alleleCounts[i]);
                }
                else if (left == 0)
                {
                    stage = EnumerationStage.Homozygotes;
                    i = 0;
                    continue;
                }
            }
            else if (stage == EnumerationStage.Homozygotes)
            {
                if (i == k - 1)
                {
                    if (remaining[i] % 2 == 0)
                        Leaf(term - logFactorial[remaining[i] / 2]);
                }
                else
                {
                    // Heterozygotes of allele i can absorb at most the later alleles.
                    int later = 0;
                    for (int a = i + 1; a < k; a++)
                        later += remaining[a];
                    steps += k - i;

                    left = remaining[i];
                    available = later;
                    low = Math.Max(0, (left - later + 1) / 2);
                    high = left / 2;
                }
            }
            else
            {
                if (left == 0)
                {
                    stage = EnumerationStage.Homozygotes;
                    i++;
                    continue;
                }

                available -= remaining[j];
                low = Math.Max(0, left - available);
                high = Math.Min(left, remaining[j]);
            }

            if (low <= high)
            {
                if (depth == stack.Length)
                    Array.Resize(ref stack, depth * 2);
                ref var opened = ref stack[depth++];
                opened.Stage = stage;
                opened.I = i;
                opened.J = j;
                opened.Left = left;
                opened.Available = available;
                opened.Term = term;
                opened.Value = low;
                opened.High = high;
            }
            else
            {
                // Backtrack to the deepest choice that has another value, undoing the values tried.
                while (true)
                {
                    if (depth == 0)
                        return (Math.Min(1.0, tail / total), tables);

                    ref var tried = ref stack[depth - 1];
                    if (tried.Stage == EnumerationStage.Males)
                        remaining[tried.I] = alleleCounts[tried.I];
                    else if (tried.Stage == EnumerationStage.Heterozygotes)
                        remaining[tried.J] += tried.Value;

                    if (tried.Value < tried.High)
                    {
                        tried.Value++;
                        break;
                    }

                    depth--;
                }
            }

            // Apply the value of the deepest choice and move to the child node.
            ref readonly var choice = ref stack[depth - 1];
            int value = choice.Value;
            stage = choice.Stage;
            i = choice.I;
            j = choice.J;
            left = choice.Left;
            available = choice.Available;
            switch (stage)
            {
                case EnumerationStage.Males:
                    remaining[i] = alleleCounts[i] - value;
                    term = choice.Term - logFactorial[value];
                    left -= value;
                    i++;
                    break;
                case EnumerationStage.Homozygotes:
                    stage = EnumerationStage.Heterozygotes;
                    term = choice.Term - logFactorial[value];
                    left -= 2 * value;
                    j = i + 1;
                    break;
                default:
                    remaining[j] -= value;
                    term = choice.Term + value * log2 - logFactorial[value];
                    left -= value;
                    j++;
                    break;
            }
        }
    }

    private enum EnumerationStage : byte
    {
        Males,
        Homozygotes,
        Heterozygotes
    }

    /// <summary>One open choice of the table enumeration: the node and the value being tried.</summary>
    private struct EnumerationChoice
    {
        public double Term;
        public int I, J, Left, Available, Value, High;
        public EnumerationStage Stage;
    }

    /// <summary>
    /// Monte Carlo estimate (Guo &amp; Thompson 1992): shuffle all alleles, give the first n_m to the
    /// males, pair the rest, and count the tables no more probable than the observed one.
    /// </summary>
    private static double SampleHardyWeinbergTables(
        int[] alleleCounts, int males, double[] logFactorial, double observedTerm, int permutations, int seed)
    {
        int k = alleleCounts.Length;
        if (k == 0)
            return 1.0;

        var alleles = new int[alleleCounts.Sum()];
        for (int a = 0, next = 0; a < k; a++)
        {
            for (int c = 0; c < alleleCounts[a]; c++)
                alleles[next++] = a;
        }

        var random = new Random(seed);
        var maleCounts = new int[k];
        // Genotype counts of one replicate, indexed by the unordered allele pair; a dictionary when the
        // triangular table would be large.
        var dense = k <= 2048 ? new int[k * (k + 1) / 2] : null;
        var sparse = dense is null ? new Dictionary<long, int>() : null;
        double log2 = Math.Log(2);
        long extreme = 0;

        for (int replicate = 0; replicate < permutations; replicate++)
        {
            for (int i = alleles.Length - 1; i > 0; i--)
            {
                int j = random.Next(i + 1);
                (alleles[i], alleles[j]) = (alleles[j], alleles[i]);
            }

            Array.Clear(maleCounts);
            sparse?.Clear();
            for (int i = 0; i < males; i++)
                maleCounts[alleles[i]]++;

            double term = 0;
            for (int i = males; i < alleles.Length; i += 2)
            {
                int low = Math.Min(alleles[i], alleles[i + 1]);
                int high = Math.Max(alleles[i], alleles[i + 1]);
                int seen;
                if (dense is not null)
                {
                    seen = dense[high * (high + 1) / 2 + low]++;
                }
                else
                {
                    long key = (long)high * k + low;
                    sparse!.TryGetValue(key, out seen);
                    sparse[key] = seen + 1;
                }

                // ln 1/n! built up one genotype at a time.
                term += (low != high ? log2 : 0) - Math.Log(seen + 1);
            }

            foreach (int m in maleCounts)
                term -= logFactorial[m];

            if (dense is not null)
            {
                // Reset only the pairs drawn: cost per replicate stays proportional to the sample.
                for (int i = males; i < alleles.Length; i += 2)
                {
                    int high = Math.Max(alleles[i], alleles[i + 1]);
                    dense[high * (high + 1) / 2 + Math.Min(alleles[i], alleles[i + 1])] = 0;
                }
            }

            if (term - observedTerm <= TableTieTolerance)
                extreme++;
        }

        return (double)extreme / permutations;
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
    /// frequency of the same allele in each. The counts must be consistent with the frequency: since
    /// p = c/(2n) with c = 2·n(homozygotes) + heterozygotes, there must be an integer allele count c with
    /// |c/(2n) − p| ≤ 0.0005 (frequencies may be rounded to three or more decimals) such that
    /// heterozygotes ≤ min(c, 2n − c) and c − heterozygotes is even. p = 0 and p = 1 therefore admit no
    /// heterozygote within the frequency's own definition and are taken as exact (monomorphic).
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

    // ----- Weir & Cockerham (1984): any number of populations, multi-allelic loci, genotype input -----

    /// <summary>
    /// Variance components of one allele at one locus (Weir &amp; Cockerham 1984, eqs. 2–4): <c>A</c> between
    /// populations (a), <c>B</c> between individuals within populations (b), <c>C</c> between gametes within
    /// individuals (c).
    /// </summary>
    public readonly record struct WeirCockerhamAlleleComponents(int Allele, double A, double B, double C);

    /// <summary>
    /// Weir &amp; Cockerham estimates for one locus (all of its alleles together). When the locus could not be
    /// analysed (<see cref="Analysed"/> false) every value is <see cref="double.NaN"/>.
    /// </summary>
    public sealed record WeirCockerhamLocus(
        int LocusIndex,
        bool Analysed,
        int PopulationsWithData,
        int IndividualsGenotyped,
        double MeanSampleSize,
        double A,
        double B,
        double C,
        double Fst,
        double Fit,
        double Fis,
        IReadOnlyList<WeirCockerhamAlleleComponents> Alleles);

    /// <summary>
    /// Weir &amp; Cockerham estimates over all loci: θ (<see cref="Fst"/>), F (<see cref="Fit"/>), f (<see cref="Fis"/>)
    /// as ratios of the components summed over every allele of every analysed locus (hierfstat <c>wc</c>:
    /// <c>FST</c>, <c>FIS</c>; scikit-allel: Σa/Σ(a+b+c)).
    /// </summary>
    public sealed record WeirCockerhamResult(
        double Fst,
        double Fit,
        double Fis,
        double A,
        double B,
        double C,
        int LociAnalysed,
        IReadOnlyList<WeirCockerhamLocus> Loci);

    /// <summary>
    /// Weir &amp; Cockerham (1984) estimators of θ (F<sub>ST</sub>), F (F<sub>IT</sub>) and f (F<sub>IS</sub>)
    /// from diploid genotypes of any number of populations (r ≥ 2) at loci with any number of alleles.
    /// Components a, b, c are computed for every allele (eqs. 2–4, generalised to r populations with unequal sample
    /// sizes through n̄ and n<sub>c</sub>), summed over the alleles of a locus and over loci, and combined as
    /// θ = Σa / Σ(a+b+c), F = 1 − Σc / Σ(a+b+c), f = 1 − Σc / Σ(b+c) (hierfstat <c>wc</c>; scikit-allel
    /// <c>weir_cockerham_fst</c>).
    /// </summary>
    /// <param name="loci">locus → population → individual → genotype (allele 1, allele 2); an allele &lt; 0 is
    /// missing and the whole individual is left out of that locus (hierfstat treats an individual with one missing
    /// allele as ungenotyped). Population order does not matter; a population without a genotyped individual at a
    /// locus is not counted in r for that locus.</param>
    /// <returns>
    /// The estimates. A locus is skipped (reported with <see cref="WeirCockerhamLocus.Analysed"/> false) when fewer
    /// than two populations have data or the mean sample size n̄ ≤ 1 (b is undefined). Each statistic is
    /// <see cref="double.NaN"/> when its denominator is zero (e.g. no polymorphism).
    /// </returns>
    /// <exception cref="ArgumentNullException">An argument or nested list is null.</exception>
    public static WeirCockerhamResult CalculateWeirCockerham(
        IReadOnlyList<IReadOnlyList<IReadOnlyList<(int Allele1, int Allele2)>>> loci)
    {
        ArgumentNullException.ThrowIfNull(loci);
        return CombineWeirCockerham(loci.Count, l => TallyLocus(loci[l], nameof(loci)), haploid: false);
    }

    /// <summary>
    /// Weir &amp; Cockerham (1984) θ (F<sub>ST</sub>) for haploid data of any number of populations and alleles
    /// (hierfstat <c>wc(diploid=FALSE)</c>; Weir 1996). Only the among-population (a) and within-population (b)
    /// components exist: per allele, with n<sub>i</sub> individuals and frequency p<sub>i</sub>,
    /// b = MSW = Σ n<sub>i</sub>p<sub>i</sub>(1−p<sub>i</sub>)/(N−r), MSA = Σ n<sub>i</sub>(p<sub>i</sub>−p̄)²/(r−1),
    /// a = (MSA − MSW)/n<sub>c</sub>, θ = Σa/Σ(a+b).
    /// </summary>
    /// <param name="loci">locus → population → individual → allele; an allele &lt; 0 is missing.</param>
    /// <returns>As <see cref="CalculateWeirCockerham"/>, with C, F<sub>IT</sub> and F<sub>IS</sub> =
    /// <see cref="double.NaN"/> (undefined for haploids).</returns>
    /// <exception cref="ArgumentNullException">An argument or nested list is null.</exception>
    public static WeirCockerhamResult CalculateWeirCockerhamHaploid(
        IReadOnlyList<IReadOnlyList<IReadOnlyList<int>>> loci)
    {
        ArgumentNullException.ThrowIfNull(loci);
        return CombineWeirCockerham(loci.Count, l => TallyHaploidLocus(loci[l], nameof(loci)), haploid: true);
    }

    // Ratios of the components summed over every analysed locus.
    private static WeirCockerhamResult CombineWeirCockerham(
        int lociCount, Func<int, List<PopulationTally>> tally, bool haploid)
    {
        var perLocus = new List<WeirCockerhamLocus>(lociCount);
        double sumA = 0, sumB = 0, sumC = 0;
        int analysed = 0;

        for (int l = 0; l < lociCount; l++)
        {
            var result = WeirCockerhamForLocus(l, tally(l), haploid);
            perLocus.Add(result);
            if (result.Analysed)
            {
                analysed++;
                sumA += result.A;
                sumB += result.B;
                sumC += result.C;
            }
        }

        if (haploid)
            sumC = 0;   // no within-individual component

        var overall = new WeirCockerhamResult(
            Fst: analysed > 0 ? RatioOrNaN(sumA, sumA + sumB + sumC) : double.NaN,
            Fit: analysed > 0 ? 1 - RatioOrNaN(sumC, sumA + sumB + sumC) : double.NaN,
            Fis: analysed > 0 ? 1 - RatioOrNaN(sumC, sumB + sumC) : double.NaN,
            A: sumA, B: sumB, C: sumC,
            LociAnalysed: analysed,
            Loci: perLocus);
        return haploid ? overall with { C = double.NaN, Fit = double.NaN, Fis = double.NaN } : overall;
    }

    /// <summary>Genotyped individuals of one population at one locus: allele counts and heterozygote counts.</summary>
    private sealed class PopulationTally
    {
        public int Individuals;
        public int Heterozygotes;
        public readonly Dictionary<int, int> AlleleCounts = new();
        /// <summary>Heterozygous individuals carrying each allele.</summary>
        public readonly Dictionary<int, int> HeterozygotesWith = new();
    }

    /// <summary>Tallies the populations of a locus; populations without a genotyped individual are dropped.</summary>
    private static List<PopulationTally> TallyLocus(
        IReadOnlyList<IReadOnlyList<(int Allele1, int Allele2)>> populations, string paramName)
    {
        if (populations is null)
            throw new ArgumentNullException(paramName, "A locus cannot be null.");

        var tallies = new List<PopulationTally>(populations.Count);
        foreach (var population in populations)
        {
            if (population is null)
                throw new ArgumentNullException(paramName, "A population cannot be null.");

            var tally = new PopulationTally();
            foreach (var (a1, a2) in population)
            {
                if (a1 < 0 || a2 < 0)
                    continue;

                tally.Individuals++;
                tally.AlleleCounts[a1] = tally.AlleleCounts.GetValueOrDefault(a1) + 1;
                tally.AlleleCounts[a2] = tally.AlleleCounts.GetValueOrDefault(a2) + 1;
                if (a1 != a2)
                {
                    tally.Heterozygotes++;
                    tally.HeterozygotesWith[a1] = tally.HeterozygotesWith.GetValueOrDefault(a1) + 1;
                    tally.HeterozygotesWith[a2] = tally.HeterozygotesWith.GetValueOrDefault(a2) + 1;
                }
            }

            if (tally.Individuals > 0)
                tallies.Add(tally);
        }

        return tallies;
    }

    /// <summary>Haploid tallies: one allele copy per individual, no heterozygotes.</summary>
    private static List<PopulationTally> TallyHaploidLocus(
        IReadOnlyList<IReadOnlyList<int>> populations, string paramName)
    {
        if (populations is null)
            throw new ArgumentNullException(paramName, "A locus cannot be null.");

        var tallies = new List<PopulationTally>(populations.Count);
        foreach (var population in populations)
        {
            if (population is null)
                throw new ArgumentNullException(paramName, "A population cannot be null.");

            var tally = new PopulationTally();
            foreach (int allele in population)
            {
                if (allele < 0)
                    continue;
                tally.Individuals++;
                tally.AlleleCounts[allele] = tally.AlleleCounts.GetValueOrDefault(allele) + 1;
            }

            if (tally.Individuals > 0)
                tallies.Add(tally);
        }

        return tallies;
    }

    private static WeirCockerhamLocus WeirCockerhamForLocus(int locusIndex, List<PopulationTally> pops, bool haploid)
    {
        int r = pops.Count;
        long total = 0;
        double sumSquares = 0;
        foreach (var pop in pops)
        {
            total += pop.Individuals;
            sumSquares += (double)pop.Individuals * pop.Individuals;
        }

        double nBar = r > 0 ? (double)total / r : 0;
        if (r < 2 || nBar <= 1)
            return new WeirCockerhamLocus(locusIndex, false, r, (int)Math.Min(total, int.MaxValue), nBar,
                double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, Array.Empty<WeirCockerhamAlleleComponents>());

        double nC = (total - sumSquares / total) / (r - 1);
        var alleles = pops.SelectMany(p => p.AlleleCounts.Keys).Distinct().OrderBy(a => a).ToList();

        var components = new List<WeirCockerhamAlleleComponents>(alleles.Count);
        double locusA = 0, locusB = 0, locusC = 0;
        foreach (int allele in alleles)
        {
            double pBar = 0, hets = 0;
            var freq = new double[r];
            for (int i = 0; i < r; i++)
            {
                freq[i] = (double)pops[i].AlleleCounts.GetValueOrDefault(allele) / ((haploid ? 1.0 : 2.0) * pops[i].Individuals);
                pBar += pops[i].Individuals * freq[i];
                hets += pops[i].HeterozygotesWith.GetValueOrDefault(allele);
            }

            pBar /= total;
            double s2 = 0;
            for (int i = 0; i < r; i++)
                s2 += pops[i].Individuals * (freq[i] - pBar) * (freq[i] - pBar);
            s2 /= (r - 1) * nBar;

            if (haploid)
            {
                // Two-level ANOVA of the allele indicator: MSA = s² n̄ and MSW over N − r.
                double within = 0;
                for (int i = 0; i < r; i++)
                    within += pops[i].Individuals * freq[i] * (1 - freq[i]);
                double msw = within / (total - r);
                double among = (s2 * nBar - msw) / nC;
                components.Add(new WeirCockerhamAlleleComponents(allele, among, msw, double.NaN));
                locusA += among;
                locusB += msw;
                continue;
            }

            double hBar = hets / total;
            double core = pBar * (1 - pBar) - (r - 1.0) / r * s2;
            double a = nBar / nC * (s2 - (core - hBar / 4) / (nBar - 1));
            double b = nBar / (nBar - 1) * (core - (2 * nBar - 1) / (4 * nBar) * hBar);
            double c = hBar / 2;

            components.Add(new WeirCockerhamAlleleComponents(allele, a, b, c));
            locusA += a;
            locusB += b;
            locusC += c;
        }

        double denominator = locusA + locusB + locusC;
        return new WeirCockerhamLocus(
            locusIndex, true, r, (int)total, nBar, locusA, locusB, haploid ? double.NaN : locusC,
            Fst: RatioOrNaN(locusA, denominator),
            Fit: haploid ? double.NaN : 1 - RatioOrNaN(locusC, denominator),
            Fis: haploid ? double.NaN : 1 - RatioOrNaN(locusC, locusB + locusC),
            Alleles: components);
    }

    // ----- Nei & Chesser (1983) gene diversities and G_ST -----

    /// <summary>Estimator of the within- and total-population gene diversities H<sub>S</sub>, H<sub>T</sub>.</summary>
    public enum GeneDiversityEstimator
    {
        /// <summary>
        /// Nei &amp; Chesser (1983): H̃<sub>S</sub> = ñ/(ñ−1)·[1 − Σx̄² − H<sub>o</sub>/(2ñ)] with the observed
        /// heterozygosity H<sub>o</sub>, ñ the harmonic mean of the sample sizes (hierfstat <c>basic.stats</c>).
        /// </summary>
        NeiChesser1983,

        /// <summary>
        /// Gene-diversity form without the observed-heterozygosity term, with 2ñ sampled gametes:
        /// H̃<sub>S</sub> = 2ñ/(2ñ−1)·H<sub>S</sub>(plug-in), H̃<sub>T</sub> = H<sub>T</sub>(plug-in) + H̃<sub>S</sub>/(2ñ·s)
        /// (R package mmod <c>Gst_Nei</c>, <c>Gst_Hedrick</c>, <c>D_Jost</c>; Nei 1973).
        /// </summary>
        AlleleSampling,
    }

    /// <summary>Gene diversities and differentiation statistics of one locus or, in <see cref="NeiGstResult"/>, overall.</summary>
    /// <param name="Ho">Observed heterozygosity (mean over populations); NaN for <see cref="GeneDiversityEstimator.AlleleSampling"/>.</param>
    /// <param name="Hs">Within-population gene diversity.</param>
    /// <param name="Ht">Total gene diversity.</param>
    /// <param name="Dst">H<sub>T</sub> − H<sub>S</sub>.</param>
    /// <param name="Dstp">Dst·s/(s−1) for s populations (hierfstat <c>Dstp</c>).</param>
    /// <param name="Htp">H<sub>S</sub> + D′<sub>ST</sub>.</param>
    /// <param name="Gst">Nei's G<sub>ST</sub> = D<sub>ST</sub>/H<sub>T</sub>.</param>
    /// <param name="GstPrime">D′<sub>ST</sub>/H′<sub>T</sub> (hierfstat <c>Fstp</c>).</param>
    /// <param name="GstHedrick">Hedrick's (2005) standardized G′<sub>ST</sub> = s·D<sub>ST</sub>/((s·H<sub>T</sub> − H<sub>S</sub>)(1 − H<sub>S</sub>)) (mmod <c>Gst_Hedrick</c>).</param>
    /// <param name="DJost">Jost's (2008) D = D′<sub>ST</sub>/(1 − H<sub>S</sub>) (hierfstat <c>Dest</c>; mmod <c>D_Jost</c>).</param>
    /// <param name="Fis">1 − H<sub>o</sub>/H<sub>S</sub>; NaN for <see cref="GeneDiversityEstimator.AlleleSampling"/>.</param>
    public readonly record struct GeneDiversityStatistics(
        double Ho, double Hs, double Ht, double Dst, double Dstp, double Htp,
        double Gst, double GstPrime, double GstHedrick, double DJost, double Fis);

    /// <summary>Result of <see cref="CalculateNeiGst"/>.</summary>
    /// <param name="Overall">Statistics from the locus means of H<sub>o</sub>, H<sub>S</sub>, H<sub>T</sub>, D<sub>ST</sub>, H′<sub>T</sub>, D′<sub>ST</sub>.</param>
    /// <param name="Loci">Per-locus statistics (all NaN for a locus that could not be analysed).</param>
    public sealed record NeiGstResult(
        GeneDiversityEstimator Estimator,
        int Populations,
        int LociAnalysed,
        GeneDiversityStatistics Overall,
        IReadOnlyList<GeneDiversityStatistics> Loci);

    /// <summary>
    /// Nei &amp; Chesser (1983) gene diversities and Nei's G<sub>ST</sub> = (H<sub>T</sub> − H<sub>S</sub>)/H<sub>T</sub>
    /// for any number of populations and alleles, with the standardized G′<sub>ST</sub> and Jost's D derived from the
    /// same H<sub>S</sub>, H<sub>T</sub>. Overall values use the means over loci of the components (hierfstat
    /// <c>basic.stats</c>; mmod).
    /// </summary>
    /// <param name="loci">locus → population → individual → genotype; negative allele = missing (individual left
    /// out at that locus). Populations without genotyped individuals at a locus are left out of it.</param>
    /// <param name="estimator">See <see cref="GeneDiversityEstimator"/>.</param>
    /// <remarks>
    /// A locus needs at least two populations with data and a harmonic mean sample size above 1; otherwise its
    /// statistics are NaN. A statistic that is infinite or NaN at a locus is left out of that statistic's mean over loci
    /// (hierfstat <c>is.na&lt;-</c>/<c>na.rm</c>). Diploid genotypes; for haploid data see <see cref="CalculateNeiGstHaploid"/>.
    /// </remarks>
    /// <exception cref="ArgumentNullException"><paramref name="loci"/> or a nested list is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Unknown estimator.</exception>
    public static NeiGstResult CalculateNeiGst(
        IReadOnlyList<IReadOnlyList<IReadOnlyList<(int Allele1, int Allele2)>>> loci,
        GeneDiversityEstimator estimator = GeneDiversityEstimator.NeiChesser1983)
    {
        ArgumentNullException.ThrowIfNull(loci);
        if (estimator is not (GeneDiversityEstimator.NeiChesser1983 or GeneDiversityEstimator.AlleleSampling))
            throw new ArgumentOutOfRangeException(nameof(estimator), estimator, "Unknown gene diversity estimator.");

        int populationCount = 0;
        var perLocus = new List<(double Ho, double Hs, double Ht, int Pops)>(loci.Count);
        foreach (var locus in loci)
        {
            if (locus is not null)
                populationCount = Math.Max(populationCount, locus.Count);
            var tallies = TallyLocus(locus!, nameof(loci));
            perLocus.Add(GeneDiversitiesForLocus(tallies, estimator, haploid: false));
        }

        return CombineGeneDiversities(perLocus, populationCount, estimator);
    }

    /// <summary>
    /// Gene diversities and Nei's G<sub>ST</sub> of haploid data (hierfstat <c>basic.stats(diploid=FALSE)</c>):
    /// H̃<sub>S</sub> = ñ/(ñ−1)·(1 − mean Σx²), H̃<sub>T</sub> = 1 − Σx̄² + H̃<sub>S</sub>/(ñ·s), ñ the harmonic
    /// mean number of sampled individuals (= allele copies). There is no observed heterozygosity, so H<sub>o</sub>
    /// and F<sub>IS</sub> are <see cref="double.NaN"/>; the other statistics are derived as in
    /// <see cref="CalculateNeiGst"/>.
    /// </summary>
    /// <param name="loci">locus → population → individual → allele; an allele &lt; 0 is missing.</param>
    /// <exception cref="ArgumentNullException"><paramref name="loci"/> or a nested list is null.</exception>
    public static NeiGstResult CalculateNeiGstHaploid(
        IReadOnlyList<IReadOnlyList<IReadOnlyList<int>>> loci)
    {
        ArgumentNullException.ThrowIfNull(loci);

        int populationCount = 0;
        var perLocus = new List<(double Ho, double Hs, double Ht, int Pops)>(loci.Count);
        foreach (var locus in loci)
        {
            if (locus is not null)
                populationCount = Math.Max(populationCount, locus.Count);
            var tallies = TallyHaploidLocus(locus!, nameof(loci));
            perLocus.Add(GeneDiversitiesForLocus(tallies, GeneDiversityEstimator.NeiChesser1983, haploid: true));
        }

        return CombineGeneDiversities(perLocus, populationCount, GeneDiversityEstimator.NeiChesser1983);
    }

    private static NeiGstResult CombineGeneDiversities(
        List<(double Ho, double Hs, double Ht, int Pops)> perLocus, int populationCount, GeneDiversityEstimator estimator)
    {
        var locusStats = perLocus.Select(x => ToGeneDiversityStatistics(x.Ho, x.Hs, x.Ht, x.Pops, estimator)).ToList();
        int analysed = perLocus.Count(x => double.IsFinite(x.Hs) && double.IsFinite(x.Ht));

        // Overall: mean over loci of each component, then the ratios (hierfstat basic.stats; mmod).
        double MeanOf(Func<GeneDiversityStatistics, double> select)
        {
            var finite = locusStats.Select(select).Where(double.IsFinite).ToList();
            return finite.Count > 0 ? finite.Average() : double.NaN;
        }

        double ho = MeanOf(s => s.Ho), hs = MeanOf(s => s.Hs), ht = MeanOf(s => s.Ht);
        double dst = MeanOf(s => s.Dst), htp = MeanOf(s => s.Htp), dstp = MeanOf(s => s.Dstp);
        double s2 = populationCount;

        GeneDiversityStatistics overall;
        if (estimator == GeneDiversityEstimator.NeiChesser1983)
        {
            overall = new GeneDiversityStatistics(ho, hs, ht, dst, dstp, htp,
                Gst: dst / ht, GstPrime: dstp / htp,
                GstHedrick: s2 * (ht - hs) / ((s2 * ht - hs) * (1 - hs)),
                DJost: dstp / (1 - hs), Fis: 1 - ho / hs);
        }
        else
        {
            overall = new GeneDiversityStatistics(double.NaN, hs, ht, ht - hs,
                Dstp: s2 / (s2 - 1) * (ht - hs), Htp: hs + s2 / (s2 - 1) * (ht - hs),
                Gst: (ht - hs) / ht,
                GstPrime: (s2 / (s2 - 1) * (ht - hs)) / (hs + s2 / (s2 - 1) * (ht - hs)),
                GstHedrick: s2 * (ht - hs) / ((s2 * ht - hs) * (1 - hs)),
                DJost: (ht - hs) / (1 - hs) * (s2 / (s2 - 1)), Fis: double.NaN);
        }

        return new NeiGstResult(estimator, populationCount, analysed, overall, locusStats);
    }

    private static (double Ho, double Hs, double Ht, int Pops) GeneDiversitiesForLocus(
        List<PopulationTally> pops, GeneDiversityEstimator estimator, bool haploid)
    {
        int s = pops.Count;
        if (s < 2)
            return (double.NaN, double.NaN, double.NaN, s);

        double inverseSum = 0, meanHo = 0, meanSumSquares = 0;
        var meanFreq = new Dictionary<int, double>();
        foreach (var pop in pops)
        {
            inverseSum += 1.0 / pop.Individuals;
            meanHo += (double)pop.Heterozygotes / pop.Individuals;
            double sumSquares = 0;
            foreach (var (allele, count) in pop.AlleleCounts)
            {
                double f = count / ((haploid ? 1.0 : 2.0) * pop.Individuals);
                sumSquares += f * f;
                meanFreq[allele] = meanFreq.GetValueOrDefault(allele) + f;
            }

            meanSumSquares += sumSquares;
        }

        double harmonicN = s / inverseSum;
        meanHo /= s;
        meanSumSquares /= s;
        double meanFreqSquares = meanFreq.Values.Sum(v => (v / s) * (v / s));

        double hs, ht;
        if (haploid)
        {
            hs = harmonicN / (harmonicN - 1) * (1 - meanSumSquares);
            ht = 1 - meanFreqSquares + hs / (harmonicN * s);
            meanHo = double.NaN;
        }
        else if (estimator == GeneDiversityEstimator.NeiChesser1983)
        {
            hs = harmonicN / (harmonicN - 1) * (1 - meanSumSquares - meanHo / (2 * harmonicN));
            ht = 1 - meanFreqSquares + hs / (harmonicN * s) - meanHo / (2 * harmonicN * s);
        }
        else
        {
            hs = 2 * harmonicN / (2 * harmonicN - 1) * (1 - meanSumSquares);
            ht = (1 - meanFreqSquares) + hs / (2 * harmonicN * s);
            meanHo = double.NaN;
        }

        return (meanHo, hs, ht, s);
    }

    private static GeneDiversityStatistics ToGeneDiversityStatistics(
        double ho, double hs, double ht, int s, GeneDiversityEstimator estimator)
    {
        if (!double.IsFinite(hs) || !double.IsFinite(ht))
            return new GeneDiversityStatistics(ho, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN,
                double.NaN, double.NaN, double.NaN, double.NaN, double.NaN);

        double dst = ht - hs;
        double dstp = (double)s / (s - 1) * dst;
        double htp = hs + dstp;
        return new GeneDiversityStatistics(
            ho, hs, ht, dst, dstp, htp,
            Gst: NaNIfInfinite(dst / ht),
            GstPrime: NaNIfInfinite(dstp / htp),
            GstHedrick: NaNIfInfinite(s * dst / ((s * ht - hs) * (1 - hs))),
            DJost: NaNIfInfinite(dstp / (1 - hs)),
            Fis: estimator == GeneDiversityEstimator.NeiChesser1983 ? NaNIfInfinite(1 - ho / hs) : double.NaN);
    }

    private static double NaNIfInfinite(double value) => double.IsInfinity(value) ? double.NaN : value;

    private static double RatioOrNaN(double numerator, double denominator) =>
        denominator != 0 ? numerator / denominator : double.NaN;

    private static void ValidateAlleleSample(double alleleFreq, int sampleSize, string paramName)
    {
        if (sampleSize < 0)
            throw new ArgumentOutOfRangeException(paramName, sampleSize, "Sample size cannot be negative.");
        if (sampleSize > 0 && !(alleleFreq >= 0 && alleleFreq <= 1))
            throw new ArgumentOutOfRangeException(paramName, alleleFreq, "Allele frequency must be in [0, 1].");
    }

    /// <summary>Largest accepted |c/(2n) − p|: half a unit of the third decimal place.</summary>
    private const double FrequencyRoundingTolerance = 0.0005;

    private static void ValidateGenotypeSample(int hetObs, int sampleSize, double alleleFreq, string paramName)
    {
        ValidateAlleleSample(alleleFreq, sampleSize, paramName);
        if (hetObs < 0 || hetObs > sampleSize)
            throw new ArgumentOutOfRangeException(paramName, hetObs,
                "Observed heterozygote count must be between 0 and the sample size.");
        if (sampleSize > 0 && !HasGenotypeCounts(hetObs, sampleSize, alleleFreq))
            throw new ArgumentOutOfRangeException(paramName, hetObs,
                "Observed heterozygote count is impossible for the allele frequency and sample size: no allele " +
                "count c with |c/(2n) - p| <= 0.0005 has hetObs <= min(c, 2n - c) and c - hetObs even " +
                "(p = 0 or 1 allows no heterozygote).");
    }

    /// <summary>
    /// Whether non-negative genotype counts exist for n diploids with <paramref name="hetObs"/> heterozygotes
    /// and allele frequency <paramref name="alleleFreq"/>: n(AA) = (c − H)/2 and n(aa) = (2n − c − H)/2.
    /// </summary>
    private static bool HasGenotypeCounts(int hetObs, int sampleSize, double alleleFreq)
    {
        long copies = 2L * sampleSize;
        // p = 0 / 1 means the sample is monomorphic (a rounded value could not be told apart from it).
        if (alleleFreq == 0 || alleleFreq == 1)
            return hetObs == 0;

        // The 1e-6 absorbs floating-point error of copies·(p ± tolerance).
        long low = (long)Math.Ceiling(copies * (alleleFreq - FrequencyRoundingTolerance) - 1e-6);
        long high = (long)Math.Floor(copies * (alleleFreq + FrequencyRoundingTolerance) + 1e-6);
        long first = Math.Max(low, hetObs);
        if (((first - hetObs) & 1) != 0)
            first++;
        return first <= Math.Min(high, copies - hetObs);
    }

    #endregion

    #region Linkage Disequilibrium

    /// <summary>
    /// Pairwise linkage disequilibrium from unphased diploid genotypes of unrelated individuals.
    /// D, D′ and <c>HaplotypeRSquared</c> use the maximum-likelihood two-locus haplotype frequencies:
    /// only the phase of double heterozygotes is unknown, and the likelihood equation is a cubic in their
    /// coupling-phase share (Hill 1974; Gaunt, Rodríguez &amp; Day 2007). <c>RSquared</c> is the squared
    /// correlation of the allele counts, which needs no phasing.
    /// </summary>
    /// <param name="variant1Id">Identifier of the first variant.</param>
    /// <param name="variant2Id">Identifier of the second variant.</param>
    /// <param name="genotypes">Allele counts (0, 1, 2) per individual at the two variants; a negative value
    /// is a missing call and removes the individual from this pair.</param>
    /// <param name="distance">Distance between the variants, copied to the result.</param>
    /// <returns>The statistics; <see cref="double.NaN"/> where a variant is monomorphic or no individual
    /// is genotyped at both.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="genotypes"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A genotype greater than 2.</exception>
    public static LinkageDisequilibrium CalculateLD(
        string variant1Id,
        string variant2Id,
        IEnumerable<(int Geno1, int Geno2)> genotypes,
        int distance)
    {
        ArgumentNullException.ThrowIfNull(genotypes);

        var table = new int[9];
        foreach (var (g1, g2) in genotypes)
        {
            ValidateDosage(g1, nameof(genotypes));
            ValidateDosage(g2, nameof(genotypes));
            if (g1 >= 0 && g2 >= 0)
                table[3 * g1 + g2]++;
        }

        if (!TryEstimateTwoLocus(table, out var haplotypes))
        {
            return new LinkageDisequilibrium(variant1Id, variant2Id,
                double.NaN, double.NaN, distance, double.NaN, double.NaN);
        }

        // Pearson correlation of the allele counts over the same individuals.
        long n = 0, sum1 = 0, sum2 = 0, sum11 = 0, sum22 = 0, sum12 = 0;
        for (int g1 = 0; g1 < 3; g1++)
        {
            for (int g2 = 0; g2 < 3; g2++)
            {
                long c = table[3 * g1 + g2];
                n += c;
                sum1 += c * g1;
                sum2 += c * g2;
                sum11 += c * g1 * g1;
                sum22 += c * g2 * g2;
                sum12 += c * g1 * g2;
            }
        }

        double covariance = (double)n * sum12 - (double)sum1 * sum2;
        double variance1 = (double)n * sum11 - (double)sum1 * sum1;
        double variance2 = (double)n * sum22 - (double)sum2 * sum2;
        double rSquared = Math.Min(1.0, covariance * covariance / (variance1 * variance2));

        double p1 = haplotypes.Frequency1, p2 = haplotypes.Frequency2;
        double d = haplotypes.Frequency11 - p1 * p2;
        double dMax = d >= 0
            ? Math.Min(p1 * (1 - p2), (1 - p1) * p2)
            : Math.Min(p1 * p2, (1 - p1) * (1 - p2));

        return new LinkageDisequilibrium(
            Variant1: variant1Id,
            Variant2: variant2Id,
            DPrime: Math.Min(1.0, Math.Abs(d) / dMax),
            RSquared: rSquared,
            Distance: distance,
            D: d,
            HaplotypeRSquared: Math.Min(1.0, d * d / (p1 * (1 - p1) * p2 * (1 - p2))));
    }

    private static void ValidateDosage(int genotype, string paramName)
    {
        if (genotype > 2)
            throw new ArgumentOutOfRangeException(paramName, genotype,
                "A diploid biallelic genotype is 0, 1 or 2 (negative = missing).");
    }

    /// <summary>
    /// Maximum-likelihood two-locus haplotype frequencies and the haplotype counts they come from.
    /// Index 1 = the counted allele, 2 = the other one, first digit = first locus.
    /// </summary>
    private readonly record struct TwoLocusEstimate(
        double Known11, double Known12, double Known21, double Known22, double DoubleHeterozygotes,
        double Frequency11, double Frequency1, double Frequency2);

    /// <summary>
    /// Estimates the haplotype frequencies from a 3×3 genotype table (row = first locus allele count).
    /// Returns false when either locus is monomorphic or the table is empty.
    /// </summary>
    private static bool TryEstimateTwoLocus(int[] table, out TwoLocusEstimate estimate, int[]? hemizygotes = null)
    {
        // Haplotypes whose phase is certain (every genotype except the double heterozygote). A hemizygote
        // (homozygous code, included in the table) carries one haplotype, not two.
        double k11 = 2.0 * table[8] + table[7] + table[5] - (hemizygotes?[8] ?? 0);
        double k12 = 2.0 * table[6] + table[7] + table[3] - (hemizygotes?[6] ?? 0);
        double k21 = 2.0 * table[2] + table[5] + table[1] - (hemizygotes?[2] ?? 0);
        double k22 = 2.0 * table[0] + table[3] + table[1] - (hemizygotes?[0] ?? 0);
        double h = table[4];
        double total = k11 + k12 + k21 + k22 + 2 * h;
        double count1 = k11 + k12 + h;
        double count2 = k11 + k21 + h;

        estimate = default;
        if (total <= 0 || count1 <= 0 || count1 >= total || count2 <= 0 || count2 >= total)
            return false;

        // The solution of the likelihood cubic follows PLINK 1.9 em_phase_hethet (plink_ld.c) step by step, in frequency units, so
        // that its choices at degenerate data (repeated or boundary roots, ties, D = 0 to rounding) are reproduced: the stationary
        // points are the real roots of a cubic in the coupling-phase share x of the double heterozygotes, 0 <= x <= h/(2N); roots
        // outside [-eps, x_max + eps] are dropped and the remaining ones clamped into [0, x_max]; the one of largest likelihood wins
        // (the first of equal likelihoods); with no root left the two boundary points compete.
        double reciprocal = 1.0 / total;
        double freq11 = k11 * reciprocal, freq12 = k12 * reciprocal, freq21 = k21 * reciprocal, freq22 = k22 * reciprocal;
        double half = h * reciprocal;
        double product1122 = freq11 * freq22, product1221 = freq12 * freq21;
        double freq1x = freq11 + freq12 + half, freqx1 = freq11 + freq21 + half;

        double best = 0;
        if (h > 0)
        {
            double[] solutions = new double[3];
            int start = 0, end = 1;
            if (product1122 != 0.0 || product1221 != 0.0)
            {
                end = PlinkCubicRealRoots(
                    0.5 * (freq11 + freq22 - freq12 - freq21 - 3 * half),
                    0.5 * (product1122 + product1221 + half * (freq12 + freq21 - freq11 - freq22 + half)),
                    -0.5 * half * product1122, solutions);
                while (end > 0 && solutions[end - 1] > half + PlinkSmallishEpsilon)
                    end--;
                while (start < end && solutions[start] < -PlinkSmallishEpsilon)
                    start++;
                if (start == end)
                {
                    // The lost root is a double root at a boundary point: compare both.
                    start = 0;
                    end = 2;
                    solutions[0] = 0;
                    solutions[1] = half;
                }
                else
                {
                    if (solutions[start] < 0)
                        solutions[start] = 0;
                    if (solutions[end - 1] > half)
                        solutions[end - 1] = half;
                }
            }
            else
            {
                solutions[0] = 0;
                double nonzeroSame = freq11 + freq22, nonzeroCross = freq12 + freq21;
                if (nonzeroSame + PlinkSmallishEpsilon < half + nonzeroCross && nonzeroCross + PlinkSmallishEpsilon < half + nonzeroSame)
                {
                    end = 3;
                    solutions[1] = (half + nonzeroCross - nonzeroSame) * 0.5;
                    solutions[2] = half;
                }
                else
                {
                    end = 2;
                    solutions[1] = half;
                }
            }

            double PlinkLogLikelihood(double increment)
            {
                double c11 = freq11 + increment, c22 = freq22 + increment;
                double c12 = freq12 + half - increment, c21 = freq21 + half - increment;
                double lnlike = h * Math.Log(c11 * c22 + c12 * c21);
                if (k11 != 0.0) lnlike += k11 * Math.Log(c11);
                if (k12 != 0.0) lnlike += k12 * Math.Log(c12);
                if (k21 != 0.0) lnlike += k21 * Math.Log(c21);
                if (k22 != 0.0) lnlike += k22 * Math.Log(c22);
                return lnlike;
            }

            best = solutions[start];
            if (end > start + 1)
            {
                double bestLikelihood = PlinkLogLikelihood(best);
                for (int i = start + 1; i < end; i++)
                {
                    double likelihood = PlinkLogLikelihood(solutions[i]);
                    if (likelihood > bestLikelihood)
                    {
                        bestLikelihood = likelihood;
                        best = solutions[i];
                    }
                }
            }
        }

        estimate = new TwoLocusEstimate(k11, k12, k21, k22, h, freq11 + best, freq1x, freqx1);
        return true;
    }

    // PLINK 1.9 constants (plink_common.h): EPSILON = 2^-30, SMALLISH_EPSILON = 2^-35.
    private const double PlinkEpsilon = 9.31322574615478515625e-10;
    private const double PlinkSmallishEpsilon = 2.910383045673370361328125e-11;

    /// <summary>
    /// Real roots of x³ + a·x² + b·x + c in ascending order, multiple roots counted once, by the trigonometric / Cardano
    /// formulas and tolerances of PLINK 1.9 <c>cubic_real_roots</c> (plink_common.c). Returns the number of roots (1-3).
    /// </summary>
    private static int PlinkCubicRealRoots(double a, double b, double c, double[] solutions)
    {
        double a2 = a * a;
        double qq = (a2 - 3 * b) * (1.0 / 9.0);
        double rr = (2 * a2 * a - 9 * a * b + 27 * c) * (1.0 / 54.0);
        double r2 = rr * rr;
        double q3 = qq * qq * qq;
        double aDiv3 = a * (1.0 / 3.0);
        if (r2 < q3)
        {
            // three real roots
            double sq = Math.Sqrt(qq);
            double angle = Math.Acos(rr / (qq * sq)) * (1.0 / 3.0);
            sq *= -2;
            solutions[0] = sq * Math.Cos(angle) - aDiv3;
            solutions[1] = sq * Math.Cos(angle + 2.0 * Math.PI / 3.0) - aDiv3;
            solutions[2] = sq * Math.Cos(angle - 2.0 * Math.PI / 3.0) - aDiv3;
            Array.Sort(solutions, 0, 3);
            if (solutions[1] - solutions[0] < PlinkEpsilon)
            {
                solutions[1] = solutions[2];
                return solutions[1] - solutions[0] < PlinkEpsilon ? 1 : 2;
            }

            return solutions[2] - solutions[1] < PlinkEpsilon ? 2 : 3;
        }

        double cardano = -Math.Pow(Math.Abs(rr) + Math.Sqrt(r2 - q3), 1.0 / 3.0);
        if (cardano == 0.0)
        {
            solutions[0] = -aDiv3;
            return 1;
        }

        if (rr < 0.0)
            cardano = -cardano;
        double other = qq / cardano;
        solutions[0] = cardano + other - aDiv3;
        if (Math.Abs(cardano - other) >= PlinkEpsilon * 8)
            return 1;
        if (cardano >= 0.0)
        {
            solutions[1] = solutions[0];
            solutions[0] = -cardano - aDiv3;
        }
        else
        {
            solutions[1] = -cardano - aDiv3;
        }

        return 2;
    }

    /// <summary>
    /// Confidence bounds of |D′| as percentages (0–100): the one-sided 95% bounds of the likelihood of
    /// D′ evaluated on a 0.01 grid with the allele frequencies fixed (Wall &amp; Pritchard 2003; the method of
    /// Haploview and PLINK <c>--blocks</c>). Null when the pair is uninformative (a monomorphic locus).
    /// </summary>
    private static (int Low, int High)? DPrimeConfidenceBounds(int[] table, int[]? hemizygotes = null)
    {
        if (!TryEstimateTwoLocus(table, out var e, hemizygotes))
            return null;

        double k11 = e.Known11, k12 = e.Known12, k21 = e.Known21, k22 = e.Known22;
        double freq1x = e.Frequency1, freqx1 = e.Frequency2;
        double freq2x = 1.0 - freq1x, freqx2 = 1.0 - freqx1;

        // PLINK 1.9 haploview_blocks_classify: the sign of D = f11 - f1x·fx1 as computed there (rounding noise included, so a
        // D of exactly 0 is oriented as PLINK orients it) decides whether the second locus is recoded so the D′ grid runs over positive D.
        double expected11 = freqx1 * freq1x;
        if (e.Frequency11 - expected11 < 0.0)
        {
            (k11, k12) = (k12, k11);
            (k21, k22) = (k22, k21);
            expected11 = freqx2 * freq1x;
            (freqx1, freqx2) = (freqx2, freqx1);
        }

        double dMax = Math.Min(freqx1 * freq2x, freqx2 * freq1x);
        var likelihood = new double[101];
        for (int i = 0; i <= 100; i++)
        {
            double f11 = i * (0.01 * dMax) + expected11;
            double f12 = freq1x - f11;
            double f21 = freqx1 - f11;
            double f22 = freq2x - f21;
            if (i == 100)
            {
                // At D′ = 1 one frequency is zero; Haploview and PLINK floor it at 1e-10.
                f11 = Math.Max(f11, 1e-10);
                f12 = Math.Max(f12, 1e-10);
                f21 = Math.Max(f21, 1e-10);
                f22 = Math.Max(f22, 1e-10);
            }

            likelihood[i] = k11 * Math.Log(f11) + k12 * Math.Log(f12) + k21 * Math.Log(f21) + k22 * Math.Log(f22)
                            + e.DoubleHeterozygotes * Math.Log(f11 * f22 + f12 * f21);
        }

        double peak = likelihood.Max();
        double sum = 0;
        for (int i = 0; i <= 100; i++)
        {
            likelihood[i] = Math.Exp(likelihood[i] - peak);
            sum += likelihood[i];
        }

        double tail = 0.05 * sum;
        int low = 0;
        for (double cumulative = 0; low <= 100; low++)
        {
            cumulative += likelihood[low];
            if (cumulative > tail)
                break;
        }

        int high = 100;
        for (double cumulative = 0; high >= 0; high--)
        {
            cumulative += likelihood[high];
            if (cumulative > tail)
                break;
        }

        return (low - 1, Math.Min(high + 1, 100));
    }

    /// <summary>
    /// Haplotype blocks by the confidence-interval definition of Gabriel et al. (2002), as implemented in
    /// Haploview and PLINK 1.9 <c>--blocks</c>.
    /// <list type="bullet">
    /// <item>Variants below <c>MinMaf</c> are ignored.</item>
    /// <item>A pair is in strong LD when the bounds of |D′| satisfy low &gt; 0.70 and high ≥ 0.98, and shows
    /// recombination when high &lt; 0.90; other pairs are uninformative.</item>
    /// <item>Candidate blocks are the variant ranges whose outermost pair is in strong LD (low ≥ 0.70),
    /// taken longest first; a candidate that starts or ends inside an accepted block is skipped.</item>
    /// <item>A candidate is a block when strong / (strong + recombination) &gt; 0.95 over all its pairs and
    /// enough pairs are informative: 1 for 2 variants (low &gt; 0.80, span ≤ 20 kb), 3 for 3 (low &gt; 0.50,
    /// span ≤ 30 kb), 6 for 4 (low &gt; 0.50) or more.</item>
    /// </list>
    /// The variants must come from one chromosome, with one genotype per individual in the same order.
    /// Non-founders are ignored (<c>Founders</c>), and on chromosome X males are hemizygous (<c>ChromosomeX</c>,
    /// <c>Males</c>), as in PLINK 1.9 and Haploview. PLINK additionally drops samples with a missing phenotype
    /// unless <c>no-pheno-req</c> is given; there is no phenotype here.
    /// </summary>
    /// <param name="variants">Identifier, position and allele counts (0, 1, 2; negative = missing).</param>
    /// <param name="options">Thresholds; defaults when null.</param>
    /// <returns>Non-overlapping blocks ordered by position.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="variants"/> or a genotype list is null.</exception>
    /// <exception cref="ArgumentException">Genotype lists of different lengths, a sample-flag list of another
    /// length, or <c>ChromosomeX</c> without <c>Males</c>.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A genotype greater than 2 or an option out of range.</exception>
    public static IEnumerable<HaplotypeBlock> FindHaplotypeBlocks(
        IEnumerable<(string VariantId, int Position, IReadOnlyList<int> Genotypes)> variants,
        HaplotypeBlockOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(variants);
        options ??= new HaplotypeBlockOptions();
        ValidateBlockOptions(options);

        var all = variants.ToList();
        foreach (var variant in all)
        {
            ArgumentNullException.ThrowIfNull(variant.Genotypes);
            if (variant.Genotypes.Count != all[0].Genotypes.Count)
                throw new ArgumentException("All variants must have one genotype per individual.", nameof(variants));
            foreach (int genotype in variant.Genotypes)
                ValidateDosage(genotype, nameof(variants));
        }

        if (all.Count == 0)
            return [];

        // Founders only; on chromosome X a male heterozygote is not a possible genotype.
        int individuals = all[0].Genotypes.Count;
        if (options.Founders is { } founderFlags && founderFlags.Count != individuals)
            throw new ArgumentException("Founders needs one flag per individual.", nameof(options));
        if (options.ChromosomeX && options.Males?.Count != individuals)
            throw new ArgumentException("Chromosome X needs one Males flag per individual.", nameof(options));

        var founders = Enumerable.Range(0, individuals).Where(i => options.Founders?[i] ?? true).ToArray();
        bool[] hemizygous = founders.Select(i => options.ChromosomeX && options.Males![i]).ToArray();

        var kept = all
            .Select(v => (v.VariantId, v.Position, Genotypes: (IReadOnlyList<int>)founders
                .Select((i, column) => hemizygous[column] && v.Genotypes[i] == 1 ? -1 : v.Genotypes[i])
                .ToArray()))
            .Where(v => MinorAlleleFrequencyOfDosages(v.Genotypes, hemizygous) is var maf
                        && maf >= options.MinMaf * (1 - 1e-9))
            .OrderBy(v => v.Position)
            .ToList();

        return BuildHaplotypeBlocks(kept, hemizygous, options);
    }

    private static double MinorAlleleFrequencyOfDosages(IReadOnlyList<int> genotypes, bool[] hemizygous)
    {
        // A hemizygote contributes one allele (its homozygous code 0/2), everyone else the two of its dosage.
        double maf = Array.IndexOf(hemizygous, true) < 0
            ? CalculateMAF(genotypes)
            : CalculateMultiallelicMAF(genotypes.Select((g, i) => AllelesOfDosage(g, hemizygous[i])));

        // No called genotype: treat as monomorphic, so only a zero threshold keeps it.
        return double.IsNaN(maf) ? 0 : maf;
    }

    private static IReadOnlyList<int> AllelesOfDosage(int genotype, bool hemizygous)
    {
        if (genotype < 0)
            return [];
        if (hemizygous)
            return [genotype / 2];
        return [genotype >= 1 ? 1 : 0, genotype == 2 ? 1 : 0];
    }

    private static void ValidateBlockOptions(HaplotypeBlockOptions o)
    {
        static bool Fraction(double value) => value >= 0 && value <= 1;
        if (!(o.MinMaf >= 0 && o.MinMaf <= 0.5) || !Fraction(o.StrongLowCi) || !Fraction(o.StrongHighCi)
            || !Fraction(o.RecombinationHighCi) || !Fraction(o.InformativeFraction)
            || !Fraction(o.MinHaplotypeFrequency) || o.MaxSpan < 0)
        {
            throw new ArgumentOutOfRangeException(nameof(o), o,
                "MinMaf must be in [0, 0.5], the bounds and fractions in [0, 1] and MaxSpan non-negative.");
        }
    }

    private static List<HaplotypeBlock> BuildHaplotypeBlocks(
        List<(string VariantId, int Position, IReadOnlyList<int> Genotypes)> kept,
        bool[] hemizygous,
        HaplotypeBlockOptions options)
    {
        int m = kept.Count;
        bool anyHemizygous = Array.IndexOf(hemizygous, true) >= 0;

        // bounds[i][d − 1]: the pair (i, i + d), for every pair within MaxSpan.
        var bounds = new (int Low, int High)?[m][];
        for (int i = 0; i < m; i++)
        {
            int last = i;
            while (last + 1 < m && (long)kept[last + 1].Position - kept[i].Position <= options.MaxSpan)
                last++;

            bounds[i] = new (int, int)?[last - i];
            for (int j = i + 1; j <= last; j++)
                bounds[i][j - i - 1] = DPrimeConfidenceBounds(
                    GenotypeTable(kept[i].Genotypes, kept[j].Genotypes),
                    anyHemizygous ? GenotypeTable(kept[i].Genotypes, kept[j].Genotypes, hemizygous) : null);
        }

        bool Strong((int Low, int High)? b, double lowCut, bool inclusive) =>
            b is { } ci && ci.High / 100.0 >= options.StrongHighCi
            && (inclusive ? ci.Low / 100.0 >= lowCut : ci.Low / 100.0 > lowCut);
        bool Recombinant((int Low, int High)? b) => b is { } ci && ci.High / 100.0 < options.RecombinationHighCi;

        // Strong and recombinant pair counts inside every range [i, i + d].
        var strong = new int[m][];
        var recombinant = new int[m][];
        for (int i = m - 1; i >= 0; i--)
        {
            strong[i] = new int[bounds[i].Length + 1];
            recombinant[i] = new int[bounds[i].Length + 1];
            for (int d = 1; d <= bounds[i].Length; d++)
            {
                var pair = bounds[i][d - 1];
                strong[i][d] = strong[i][d - 1] + (Strong(pair, options.StrongLowCi, false) ? 1 : 0)
                               + strong[i + 1][d - 1] - (d >= 2 ? strong[i + 1][d - 2] : 0);
                recombinant[i][d] = recombinant[i][d - 1] + (Recombinant(pair) ? 1 : 0)
                                    + recombinant[i + 1][d - 1] - (d >= 2 ? recombinant[i + 1][d - 2] : 0);
            }
        }

        // Candidates: the outermost pair is in strong LD (Haploview includes the lower threshold itself).
        var candidates = new List<(long Span, int First, int Last)>();
        for (int i = 0; i < m; i++)
        {
            for (int d = 1; d <= bounds[i].Length; d++)
            {
                if (!Strong(bounds[i][d - 1], options.StrongLowCi, true))
                    continue;

                long span = (long)kept[i + d].Position - kept[i].Position;
                if (options.LimitSmallBlockSpan && ((d == 1 && span > 20_000) || (d == 2 && span > 30_000)))
                    continue;

                candidates.Add((span, i, i + d));
            }
        }

        // Longest first; equal spans in PLINK's order (later start first).
        candidates.Sort((a, b) => b.CompareTo(a));

        var used = new bool[m];
        var accepted = new List<(int First, int Last)>();
        foreach (var (_, first, last) in candidates)
        {
            if (used[first] || used[last])
                continue;

            int size = last - first + 1;
            int strongCount, informativeNeeded;
            if (size < 5)
            {
                // Small blocks have their own lower bounds (Gabriel et al. 2002).
                double lowCut = size == 2 ? 0.80 : 0.50;
                informativeNeeded = SmallBlockInformativeMinimum(size);
                strongCount = 0;
                for (int i = first; i < last; i++)
                {
                    for (int j = i + 1; j <= last; j++)
                    {
                        if (Strong(bounds[i][j - i - 1], lowCut, false))
                            strongCount++;
                    }
                }
            }
            else
            {
                informativeNeeded = 6;
                strongCount = strong[first][size - 1];
            }

            int informative = strongCount + recombinant[first][size - 1];
            if (informative < informativeNeeded
                || !((double)strongCount / informative > options.InformativeFraction))
            {
                continue;
            }

            accepted.Add((first, last));
            Array.Fill(used, true, first, size);
        }

        accepted.Sort();
        return accepted.Select(range =>
        {
            var members = kept.GetRange(range.First, range.Last - range.First + 1);
            return new HaplotypeBlock(
                Start: members[0].Position,
                End: members[^1].Position,
                Variants: members.Select(v => v.VariantId).ToList(),
                Haplotypes: EstimateHaplotypeFrequencies(
                    members.Select(v => v.Genotypes).ToList(), hemizygous, options.MinHaplotypeFrequency));
        }).ToList();
    }

    /// <summary>Informative pairs required of a 2-, 3- or 4-variant block.</summary>
    private static int SmallBlockInformativeMinimum(int size) => size switch
    {
        2 => 1,
        3 => 3,
        _ => 6,
    };

    private static int[] GenotypeTable(IReadOnlyList<int> first, IReadOnlyList<int> second, bool[]? only = null)
    {
        var table = new int[9];
        for (int k = 0; k < first.Count; k++)
        {
            if (first[k] >= 0 && second[k] >= 0 && (only is null || only[k]))
                table[3 * first[k] + second[k]]++;
        }

        return table;
    }

    /// <summary>
    /// Largest number of compatible haplotype pairs for which the EM runs over every haplotype at once.
    /// </summary>
    private const int ExactHaplotypePairLimit = 1 << 20;

    /// <summary>
    /// Multi-locus haplotype frequencies of unphased genotypes by the EM algorithm (Excoffier &amp; Slatkin
    /// 1995), started from equal frequencies of every haplotype compatible with the data. When the block
    /// has more than <see cref="ExactHaplotypePairLimit"/> compatible pairs, loci are added one at a time and
    /// vanishing haplotypes dropped (progressive insertion, as in haplo.stats). A missing call is compatible
    /// with any allele pair; an individual without any call in the block is left out. A hemizygous individual
    /// carries one haplotype.
    /// </summary>
    private static List<(string Haplotype, double Frequency)> EstimateHaplotypeFrequencies(
        IReadOnlyList<IReadOnlyList<int>> loci, bool[] hemizygous, double minFrequency)
    {
        const double PruneBelow = 1e-9;

        var individuals = Enumerable.Range(0, loci[0].Count)
            .Where(i => loci.Any(l => l[i] >= 0))
            .ToList();
        if (individuals.Count == 0)
            return [];

        // Identical genotype patterns share one E-step.
        List<(string Pattern, bool Haploid, int Count)> Patterns(int length) => individuals
            .GroupBy(i => (Pattern: string.Concat(Enumerable.Range(0, length)
                .Select(l => loci[l][i] < 0 ? '?' : (char)('0' + loci[l][i]))), Haploid: hemizygous[i]))
            .Select(g => (g.Key.Pattern, g.Key.Haploid, g.Count()))
            .ToList();

        var haplotypes = new List<string> { string.Empty };
        var frequencies = new double[] { 1.0 };
        var full = Patterns(loci.Count);

        // A heterozygote has two ordered pairs per locus, a missing call four.
        bool exact = full.Sum(g => Math.Pow(2,
                         g.Pattern.Count(c => c == '1') + (g.Haploid ? 1 : 2) * g.Pattern.Count(c => c == '?')))
                     <= ExactHaplotypePairLimit;
        if (exact)
        {
            haplotypes = [];
            var index = new Dictionary<string, int>(StringComparer.Ordinal);
            var groups = full
                .Select(g => (g.Count, Pairs: EnumeratePairs(g.Pattern, g.Haploid, haplotypes, index)))
                .ToList();
            frequencies = Enumerable.Repeat(1.0 / haplotypes.Count, haplotypes.Count).ToArray();
            RunHaplotypeEm(groups, frequencies);
        }
        else
        {
            for (int length = 1; length <= loci.Count; length++)
            {
                var extended = new List<string>(2 * haplotypes.Count);
                var f = new double[2 * haplotypes.Count];
                for (int h = 0; h < haplotypes.Count; h++)
                {
                    extended.Add(haplotypes[h] + "0");
                    extended.Add(haplotypes[h] + "1");
                    f[2 * h] = f[2 * h + 1] = frequencies[h] / 2;
                }

                var index = new Dictionary<string, int>(extended.Count, StringComparer.Ordinal);
                for (int h = 0; h < extended.Count; h++)
                    index[extended[h]] = h;

                var groups = Patterns(length)
                    .Select(g => (g.Count, Pairs: CompatiblePairs(g.Pattern, g.Haploid, extended, index)))
                    .ToList();
                RunHaplotypeEm(groups, f);

                var survivors = Enumerable.Range(0, f.Length).Where(h => f[h] > PruneBelow).ToList();
                haplotypes = survivors.Select(h => extended[h]).ToList();
                frequencies = survivors.Select(h => f[h]).ToArray();
            }
        }

        return haplotypes
            .Select((h, i) => (Haplotype: h, Frequency: frequencies[i]))
            .Where(h => h.Frequency >= minFrequency && h.Frequency > PruneBelow)
            .OrderByDescending(h => h.Frequency)
            .ThenBy(h => h.Haplotype, StringComparer.Ordinal)
            .ToList();
    }

    /// <summary>
    /// EM iterations on the haplotype frequencies <paramref name="f"/> (updated in place). A "pair" with a
    /// negative second index is the single haplotype of a hemizygous individual.
    /// </summary>
    private static void RunHaplotypeEm(List<(int Count, List<(int First, int Second)> Pairs)> groups, double[] f)
    {
        const double Tolerance = 1e-10;
        const int MaxIterations = 5000;

        var counts = new double[f.Length];
        for (int iteration = 0; iteration < MaxIterations; iteration++)
        {
            Array.Clear(counts);
            double chromosomes = 0;
            foreach (var (count, pairs) in groups)
            {
                double total = 0;
                foreach (var (a, b) in pairs)
                    total += b < 0 ? f[a] : f[a] * f[b];
                if (total <= 0)
                    continue;

                chromosomes += pairs[0].Second < 0 ? count : 2.0 * count;
                foreach (var (a, b) in pairs)
                {
                    double weight = count * (b < 0 ? f[a] : f[a] * f[b]) / total;
                    counts[a] += weight;
                    if (b >= 0)
                        counts[b] += weight;
                }
            }

            double change = 0;
            for (int h = 0; h < f.Length; h++)
            {
                double next = counts[h] / chromosomes;
                change = Math.Max(change, Math.Abs(next - f[h]));
                f[h] = next;
            }

            if (change < Tolerance)
                break;
        }
    }

    /// <summary>
    /// Every ordered haplotype pair that adds up to a genotype pattern, adding the haplotypes not yet in
    /// <paramref name="haplotypes"/>.
    /// </summary>
    private static List<(int First, int Second)> EnumeratePairs(
        string genotype, bool haploid, List<string> haplotypes, Dictionary<string, int> index)
    {
        var pairs = new List<(int, int)>();
        var first = new char[genotype.Length];
        var second = new char[genotype.Length];

        int Index()
        {
            var haplotype = new string(first);
            if (!index.TryGetValue(haplotype, out int i))
            {
                i = haplotypes.Count;
                index.Add(haplotype, i);
                haplotypes.Add(haplotype);
            }

            return i;
        }

        void Extend(int locus)
        {
            if (locus == genotype.Length)
            {
                int a = Index();
                if (haploid)
                {
                    pairs.Add((a, -1));
                    return;
                }

                (first, second) = (second, first);
                int b = Index();
                (first, second) = (second, first);
                pairs.Add((a, b));
                return;
            }

            for (int x = 0; x <= 1; x++)
            {
                for (int y = 0; y <= 1; y++)
                {
                    // A hemizygote's single haplotype is coded as the homozygous pair x = y.
                    if ((genotype[locus] != '?' && x + y != genotype[locus] - '0') || (haploid && x != y))
                        continue;

                    first[locus] = (char)('0' + x);
                    second[locus] = (char)('0' + y);
                    Extend(locus + 1);
                }
            }
        }

        Extend(0);
        return pairs;
    }

    /// <summary>
    /// Ordered haplotype pairs (indices into <paramref name="haplotypes"/>) that add up to a genotype
    /// pattern of '0', '1', '2' and '?' (missing).
    /// </summary>
    private static List<(int First, int Second)> CompatiblePairs(
        string genotype, bool haploid, List<string> haplotypes, Dictionary<string, int> index)
    {
        var pairs = new List<(int, int)>();
        bool complete = !genotype.Contains('?');
        var partner = new char[genotype.Length];
        for (int a = 0; a < haplotypes.Count; a++)
        {
            string first = haplotypes[a];
            if (haploid)
            {
                if (Enumerable.Range(0, genotype.Length)
                    .All(l => genotype[l] == '?' || genotype[l] - '0' == 2 * (first[l] - '0')))
                {
                    pairs.Add((a, -1));
                }

                continue;
            }

            if (complete)
            {
                bool possible = true;
                for (int l = 0; l < genotype.Length && possible; l++)
                {
                    int rest = (genotype[l] - '0') - (first[l] - '0');
                    possible = rest is 0 or 1;
                    partner[l] = (char)('0' + rest);
                }

                if (possible && index.TryGetValue(new string(partner), out int b))
                    pairs.Add((a, b));
                continue;
            }

            for (int b = 0; b < haplotypes.Count; b++)
            {
                string second = haplotypes[b];
                bool matches = true;
                for (int l = 0; l < genotype.Length && matches; l++)
                    matches = genotype[l] == '?' || (first[l] - '0') + (second[l] - '0') == genotype[l] - '0';
                if (matches)
                    pairs.Add((a, b));
            }
        }

        return pairs;
    }

    #endregion

    #region Selection Tests

    /// <summary>
    /// Integrated haplotype score from precomputed EHH curves: the trapezoidal areas under the ancestral
    /// (<paramref name="ehh0"/>) and derived (<paramref name="ehh1"/>) EHH curves over
    /// <paramref name="positions"/>, and <c>ln(iHH_D / iHH_A)</c>.
    /// </summary>
    /// <remarks>
    /// <b>Sign convention:</b> this overload follows selscan (Szpiech &amp; Hernandez 2014) and scikit-allel
    /// <c>ihs</c> (<c>log(ihh1/ihh0)</c>): positive = longer haplotype on the derived allele. The haplotype-based
    /// overload <see cref="CalculateIHS(IReadOnlyList{string}, IReadOnlyList{int}, int, IhsOptions?, IReadOnlyList{double}?)"/>
    /// follows Voight et al. (2006), <c>ln(iHH_A / iHH_D)</c>, the opposite sign. The caller supplies curves that
    /// are already truncated where EHH falls below the cutoff; nothing is truncated or filtered here.
    /// </remarks>
    /// <returns>
    /// <c>ln(iHH_D / iHH_A)</c>; <see cref="double.NaN"/> when an integrated area is not positive (the ratio is
    /// undefined; scikit-allel gives NaN/±∞, rehh NA).
    /// </returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">
    /// The three lists differ in length, hold fewer than two points, positions decrease, or an EHH value is
    /// not a finite number in [0, 1].
    /// </exception>
    public static double CalculateIHS(
        IReadOnlyList<double> ehh0,
        IReadOnlyList<double> ehh1,
        IReadOnlyList<int> positions)
    {
        ArgumentNullException.ThrowIfNull(ehh0);
        ArgumentNullException.ThrowIfNull(ehh1);
        ArgumentNullException.ThrowIfNull(positions);
        if (ehh0.Count != ehh1.Count || ehh0.Count != positions.Count)
            throw new ArgumentException("ehh0, ehh1 and positions must have the same length.");
        if (positions.Count < 2)
            throw new ArgumentException("At least two points are needed to integrate an EHH curve.", nameof(positions));

        for (int i = 0; i < positions.Count; i++)
        {
            if (!(ehh0[i] is >= 0 and <= 1) || !(ehh1[i] is >= 0 and <= 1))
                throw new ArgumentException("EHH values must be finite numbers in [0, 1].");
            if (i > 0 && positions[i] < positions[i - 1])
                throw new ArgumentException("Positions must not decrease.", nameof(positions));
        }

        double ihh0 = 0, ihh1 = 0;
        for (int i = 1; i < positions.Count; i++)
        {
            double dist = positions[i] - positions[i - 1];
            ihh0 += (ehh0[i - 1] + ehh0[i]) / 2 * dist;
            ihh1 += (ehh1[i - 1] + ehh1[i]) / 2 * dist;
        }

        return ihh0 > 0 && ihh1 > 0 ? Math.Log(ihh1 / ihh0) : double.NaN;
    }

    /// <summary>
    /// Flags regions whose precomputed statistics cross a threshold: Tajima's D below
    /// <paramref name="tajimaDThreshold"/>, Fst above <paramref name="fstThreshold"/> (Wright's 0.25 "very great
    /// differentiation"), |iHS| above <paramref name="ihsThreshold"/> (Voight et al. 2006).
    /// </summary>
    /// <remarks>
    /// <see cref="SelectionSignal.PValue"/>: for <c>iHS</c> the two-sided standard-normal tail 2·Φ(−|iHS|)
    /// (rehh <c>ihh2ihs</c> <c>LOGPVALUE</c>; meaningful only for frequency-standardized iHS, see
    /// <see cref="StandardizeIHS"/>); for <c>TajimasD</c> the normal approximation 2·Φ(−|D|) of pegas
    /// <c>tajima.test</c> (the beta-distribution P-value needs n and S: use <see cref="TestTajimasD"/>);
    /// for <c>Fst</c> <see cref="double.NaN"/> — a bare Fst value has no sourced null distribution.
    /// The <c>iHS</c> sign follows <see cref="CalculateIHS(IReadOnlyList{double}, IReadOnlyList{double}, IReadOnlyList{int})"/>
    /// (positive = derived allele; selscan / scikit-allel), the opposite of Voight's ln(iHH_A/iHH_D).
    /// </remarks>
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
                    PValue: TwoSidedNormalPValue(tajD),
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
                    PValue: double.NaN,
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
                    PValue: TwoSidedNormalPValue(ihs),
                    Interpretation: ihs > 0
                        ? "Positive selection on derived allele"
                        : "Positive selection on ancestral allele");
            }
        }
    }

    /// <summary>Two-sided normal-tail P-value 2·Φ(−|z|) = erfc(|z|/√2), without cancellation in the tail.</summary>
    private static double TwoSidedNormalPValue(double z) => StatisticsHelper.Erfc(Math.Abs(z) / Math.Sqrt(2));

    // ----- Canonical iHS pipeline (Voight et al. 2006; Sabeti et al. 2002; Szpiech & Hernandez 2014) -----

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
    /// 2014, Eq. 3). Equals scikit-allel <c>ehh_decay</c> and rehh <c>calc_ehh</c> on the same window.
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

        return EhhFromHaplotypeCounts(counts.Values, nc);
    }

    /// <summary>Characters read as a missing allele by default: '.' (VCF, rehh) and '?'.</summary>
    public const string DefaultMissingAlleles = ".?";

    /// <summary>How a missing allele inside a haplotype enters EHH and iHH.</summary>
    public enum MissingAlleleHandling
    {
        /// <summary>
        /// scikit-allel <c>ihs</c> / <c>ihh01_scan</c>: a pair of chromosomes keeps sharing its haplotype across a
        /// marker where either one is missing ("missing allele, assume sharing continues"); a pair breaks only at a
        /// marker where both alleles are known and differ. The denominator C(n,2) keeps all pairs of the core allele.
        /// </summary>
        AssumeShared = 0,

        /// <summary>
        /// rehh <c>calc_ehh</c> (Gautier &amp; Vitalis 2012; <c>update_hap</c>): a chromosome with a missing allele at a marker
        /// is removed from its haplotype group there and from every later EHH sum, so the denominator shrinks
        /// (a group of one chromosome is never removed, as in the source). EHH is undefined once fewer than two
        /// chromosomes remain; its value there is taken as 0 (rehh stops with EHH 0).
        /// </summary>
        ExcludeChromosome = 1,
    }

    /// <summary>
    /// EHH of the given extended haplotypes with missing alleles (characters of <paramref name="missingAlleles"/>)
    /// handled as in <paramref name="handling"/>. Without a missing character this equals
    /// <see cref="CalculateEhh(IReadOnlyList{string})"/>.
    /// </summary>
    /// <param name="extendedHaplotypes">One string per chromosome, all of the same length.</param>
    /// <param name="handling">See <see cref="MissingAlleleHandling"/>.</param>
    /// <param name="missingAlleles">Characters that denote a missing allele; default <see cref="DefaultMissingAlleles"/>.</param>
    /// <returns>
    /// EHH in [0, 1]; 1 for a single chromosome, 0 for none. <see cref="MissingAlleleHandling.ExcludeChromosome"/>
    /// returns <see cref="double.NaN"/> when fewer than two chromosomes remain although at least two were given.
    /// </returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">Haplotypes of unequal length, or null entry.</exception>
    public static double CalculateEhh(
        IReadOnlyList<string> extendedHaplotypes,
        MissingAlleleHandling handling,
        string missingAlleles = DefaultMissingAlleles)
    {
        ArgumentNullException.ThrowIfNull(extendedHaplotypes);
        ArgumentNullException.ThrowIfNull(missingAlleles);
        ValidateMissingHandling(handling);

        int n = extendedHaplotypes.Count;
        if (n == 0)
            return 0;
        int length = extendedHaplotypes[0]?.Length ?? throw new ArgumentException("Haplotype strings cannot be null.", nameof(extendedHaplotypes));
        foreach (string h in extendedHaplotypes)
            if (h is null || h.Length != length)
                throw new ArgumentException("All haplotypes must have the same length.", nameof(extendedHaplotypes));
        if (n == 1)
            return 1;

        var chromosomes = Enumerable.Range(0, n).ToList();
        var stepper = CreateEhhStepper(extendedHaplotypes, chromosomes, missingAlleles, handling, -1, length);
        double ehh = 1;
        for (int marker = 0; marker < length; marker++)
            ehh = stepper.Step(marker);
        return ehh;
    }

    /// <summary>
    /// EHH decay of the chromosomes carrying <paramref name="coreAllele"/> at <paramref name="coreIndex"/>, at every
    /// marker, without a cutoff: 1 at the core and, moving away in both directions, the EHH of the window between
    /// the core and that marker (Sabeti et al. 2002; scikit-allel <c>ehh_decay</c> per direction; rehh <c>calc_ehh</c>).
    /// Chromosomes whose core allele is missing or differs from <paramref name="coreAllele"/> are not used.
    /// </summary>
    /// <returns>
    /// One value per marker. <see cref="double.NaN"/> everywhere but the core when fewer than two chromosomes carry
    /// the allele, and beyond the marker where <see cref="MissingAlleleHandling.ExcludeChromosome"/> leaves fewer than two.
    /// </returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">Haplotypes of unequal length.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="coreIndex"/> outside the haplotypes.</exception>
    public static IReadOnlyList<double> CalculateEhhDecay(
        IReadOnlyList<string> haplotypes,
        int coreIndex,
        char coreAllele,
        MissingAlleleHandling handling = MissingAlleleHandling.AssumeShared,
        string missingAlleles = DefaultMissingAlleles)
    {
        ArgumentNullException.ThrowIfNull(haplotypes);
        ArgumentNullException.ThrowIfNull(missingAlleles);
        ValidateMissingHandling(handling);
        if (haplotypes.Count == 0)
            throw new ArgumentException("At least one haplotype is required.", nameof(haplotypes));
        int length = haplotypes[0]?.Length ?? throw new ArgumentException("Haplotype strings cannot be null.", nameof(haplotypes));
        foreach (string h in haplotypes)
            if (h is null || h.Length != length)
                throw new ArgumentException("All haplotypes must have the same length.", nameof(haplotypes));
        if (coreIndex < 0 || coreIndex >= length)
            throw new ArgumentOutOfRangeException(nameof(coreIndex));

        var carriers = new List<int>();
        for (int h = 0; h < haplotypes.Count; h++)
            if (haplotypes[h][coreIndex] == coreAllele && !missingAlleles.Contains(coreAllele))
                carriers.Add(h);

        var curve = new double[length];
        Array.Fill(curve, double.NaN);
        if (carriers.Count < 2)
            return curve;

        curve[coreIndex] = 1;
        foreach (int step in new[] { +1, -1 })
        {
            var stepper = CreateEhhStepper(haplotypes, carriers, missingAlleles, handling, coreIndex, length, step);
            for (int marker = coreIndex + step; marker >= 0 && marker < length; marker += step)
            {
                curve[marker] = stepper.Step(marker);
                if (double.IsNaN(curve[marker]))
                    break;
            }
        }

        return curve;
    }

    private static void ValidateMissingHandling(MissingAlleleHandling handling)
    {
        if (handling is not (MissingAlleleHandling.AssumeShared or MissingAlleleHandling.ExcludeChromosome))
            throw new ArgumentOutOfRangeException(nameof(handling), handling, "Unknown missing allele handling.");
    }

    /// <summary>Advances EHH one marker at a time away from the core; <see cref="Step"/> returns the EHH including that marker.</summary>
    private interface IEhhStepper
    {
        /// <summary>EHH over the window up to and including <paramref name="marker"/>; NaN when fewer than two chromosomes remain.</summary>
        double Step(int marker);
    }

    private static IEhhStepper CreateEhhStepper(
        IReadOnlyList<string> haplotypes, IReadOnlyList<int> chromosomes, string missingAlleles,
        MissingAlleleHandling handling, int coreIndex, int markerCount, int step = +1)
    {
        if (handling == MissingAlleleHandling.ExcludeChromosome)
            return new ClassEhhStepper(haplotypes, chromosomes, missingAlleles, removeMissing: true);

        // Without a missing allele in the window the partition into identical haplotypes is exact and O(n) per marker.
        bool anyMissing = false;
        foreach (int c in chromosomes)
        {
            string hap = haplotypes[c];
            for (int m = coreIndex + step; m >= 0 && m < markerCount && !anyMissing; m += step)
                anyMissing = missingAlleles.Contains(hap[m]);
            if (anyMissing)
                break;
        }

        return anyMissing
            ? new PairEhhStepper(haplotypes, chromosomes, missingAlleles)
            : new ClassEhhStepper(haplotypes, chromosomes, missingAlleles, removeMissing: false);
    }

    /// <summary>
    /// Haplotype classes refined marker by marker (two chromosomes share a class iff identical over the window).
    /// With <c>removeMissing</c>, chromosomes missing at a marker leave their class unless it holds only that
    /// chromosome (rehh <c>update_hap</c>).
    /// </summary>
    private sealed class ClassEhhStepper : IEhhStepper
    {
        private readonly IReadOnlyList<string> _haplotypes;
        private readonly IReadOnlyList<int> _chromosomes;
        private readonly string _missing;
        private readonly bool _removeMissing;
        private readonly int[] _classOf;
        private List<int> _sizes;
        private int _remaining;

        public ClassEhhStepper(IReadOnlyList<string> haplotypes, IReadOnlyList<int> chromosomes, string missing, bool removeMissing)
        {
            _haplotypes = haplotypes;
            _chromosomes = chromosomes;
            _missing = missing;
            _removeMissing = removeMissing;
            _classOf = new int[chromosomes.Count];
            _sizes = new List<int> { chromosomes.Count };
            _remaining = chromosomes.Count;
        }

        /// <summary>Sizes of the haplotype classes after the last step (one class holding everyone before the first).</summary>
        public IReadOnlyList<int> Sizes => _sizes;

        /// <summary>Class of the chromosome at <paramref name="index"/> (position in the chromosome list), -1 if removed.</summary>
        public int ClassOf(int index) => _classOf[index];

        public double Step(int marker)
        {
            var refined = new Dictionary<(int Class, char Allele), int>();
            var sizes = new List<int>();
            for (int c = 0; c < _classOf.Length; c++)
            {
                if (_classOf[c] < 0)
                    continue;

                char allele = _haplotypes[_chromosomes[c]][marker];
                int previousClass = _classOf[c];
                if (_removeMissing && _sizes[previousClass] > 1 && _missing.Contains(allele))
                {
                    _classOf[c] = -1;
                    _remaining--;
                    continue;
                }

                // A class of one chromosome is never refined or removed (rehh), whatever it shows here.
                var key = (previousClass, _removeMissing && _sizes[previousClass] == 1 ? '\0' : allele);
                if (!refined.TryGetValue(key, out int id))
                {
                    id = sizes.Count;
                    refined.Add(key, id);
                    sizes.Add(0);
                }

                _classOf[c] = id;
                sizes[id]++;
            }

            _sizes = sizes;
            return _remaining < 2 ? double.NaN : EhhFromHaplotypeCounts(sizes, _remaining);
        }
    }

    /// <summary>
    /// Pairwise sharing (scikit-allel <c>ihh01_scan</c>): a pair stays identical across a marker unless both
    /// alleles are known and differ; missing alleles never break a pair.
    /// </summary>
    private sealed class PairEhhStepper : IEhhStepper
    {
        private readonly IReadOnlyList<string> _haplotypes;
        private readonly IReadOnlyList<int> _chromosomes;
        private readonly string _missing;
        private readonly bool[] _identical;
        private int _identicalCount;

        public PairEhhStepper(IReadOnlyList<string> haplotypes, IReadOnlyList<int> chromosomes, string missing)
        {
            _haplotypes = haplotypes;
            _chromosomes = chromosomes;
            _missing = missing;
            int n = chromosomes.Count;
            _identical = new bool[n * (n - 1) / 2];
            Array.Fill(_identical, true);
            _identicalCount = _identical.Length;
        }

        public double Step(int marker)
        {
            int n = _chromosomes.Count, u = 0;
            for (int j = 0; j < n; j++)
            {
                char a1 = _haplotypes[_chromosomes[j]][marker];
                bool known1 = !_missing.Contains(a1);
                for (int k = j + 1; k < n; k++, u++)
                {
                    if (!_identical[u])
                        continue;
                    char a2 = _haplotypes[_chromosomes[k]][marker];
                    if (known1 && a1 != a2 && !_missing.Contains(a2))
                    {
                        _identical[u] = false;
                        _identicalCount--;
                    }
                }
            }

            return (double)_identicalCount / _identical.Length;
        }
    }

    /// <summary>EHH = Σ_h C(n_h, 2) / C(n_c, 2) from the counts of the distinct haplotypes (n_c ≥ 2).</summary>
    private static double EhhFromHaplotypeCounts(IEnumerable<int> haplotypeCounts, int chromosomeCount)
    {
        double numerator = 0;
        foreach (int nh in haplotypeCounts)
            numerator += Choose2(nh);

        return numerator / Choose2(chromosomeCount);
    }

    /// <summary>
    /// Parameters of the iHS computation. The defaults are those of Voight et al. (2006), selscan
    /// (Szpiech &amp; Hernandez 2014) and scikit-allel <c>ihs</c>, except that the minor-allele-frequency filter
    /// is strict (<c>MAF &gt; MinMaf</c>, "minor allele frequency &gt; 5%" in Voight and rehh; scikit-allel and
    /// selscan keep MAF = MinMaf).
    /// </summary>
    public sealed record IhsOptions
    {
        /// <summary>EHH cutoff: the integration of an allele stops at the first marker whose EHH is ≤ this value
        /// (selscan <c>--cutoff</c>, scikit-allel <c>min_ehh</c>, rehh <c>limehh</c>; Voight 0.05).</summary>
        public double MinEhh { get; init; } = 0.05;

        /// <summary>
        /// false (default; Voight, scikit-allel, rehh): when EHH has not decayed to <see cref="MinEhh"/> before the
        /// first or last marker the iHH, and with it the iHS, is NaN ("no iHS value was reported", Voight 2006).
        /// true: integrate up to the edge (scikit-allel <c>include_edges</c>, selscan <c>--trunc</c>).
        /// </summary>
        public bool IncludeEdges { get; init; }

        /// <summary>The iHS is NaN unless the focal SNP's minor allele frequency exceeds this value (Voight 0.05).</summary>
        public double MinMaf { get; init; } = 0.05;

        /// <summary>A gap between neighbouring markers wider than this (position units) has its length scaled by
        /// GapScale/gap (Voight: 20 kb; scikit-allel <c>gap_scale</c>, selscan <c>--gap-scale</c>). null = off.</summary>
        public double? GapScale { get; init; } = 20000;

        /// <summary>The iHS is NaN when the integration meets a gap wider than this (Voight: 200 kb; scikit-allel
        /// <c>max_gap</c>). null = off.</summary>
        public double? MaxGap { get; init; } = 200000;

        /// <summary>The integration stops once a marker at least this far (position units) from the core has been
        /// integrated, without requiring EHH to have decayed (selscan <c>--max-extend</c>, default 1,000,000 there;
        /// the iHH is kept, not NaN). null = no limit (Voight, scikit-allel).</summary>
        public double? MaxExtend { get; init; }

        /// <summary>
        /// Genome accessibility mask, element i for the base at 1-based position i + 1 (scikit-allel
        /// <c>is_accessible</c>; must be longer than the last marker position). When given, the distance between
        /// neighbouring markers is the integration step times (accessible bases from the left marker, inclusive,
        /// to the right marker, exclusive) / (physical gap), and <see cref="GapScale"/> is not applied (scikit-allel
        /// <c>compute_ihh_gaps</c>: accessibility replaces the gap rescaling); <see cref="MaxGap"/> still tests the
        /// physical gap. Defined for iHS and scikit-allel XP-EHH only: iHH12 and the selscan variants reject it.
        /// null = off (default).
        /// </summary>
        public IReadOnlyList<bool>? IsAccessible
        {
            get => _isAccessible;
            init => _isAccessible = AccessibilityMask.Snapshot(value);
        }

        private readonly IReadOnlyList<bool>? _isAccessible;

        /// <summary>How a missing allele in a haplotype enters EHH (default scikit-allel: sharing continues;
        /// rehh: the chromosome is removed). Without missing alleles the two agree.</summary>
        public MissingAlleleHandling MissingData { get; init; } = MissingAlleleHandling.AssumeShared;

        /// <summary>Characters that denote a missing allele (default <see cref="DefaultMissingAlleles"/>); must not
        /// contain '0' or '1'. Every other character is an allele symbol.</summary>
        public string MissingAlleles { get; init; } = DefaultMissingAlleles;
    }

    /// <summary>
    /// Computes the unstandardized integrated haplotype score (iHS) at a focal SNP from phased
    /// haplotypes. EHH is tracked outward in both directions for the ancestral (0) and derived (1)
    /// core alleles, the EHH curves are integrated by the trapezoidal rule against marker positions
    /// (stopping where EHH first reaches the cutoff, default 0.05), and the score is
    /// unstandardized iHS = ln(iHH_A / iHH_D) (Voight et al. 2006).
    /// </summary>
    /// <param name="haplotypes">
    /// Phased haplotypes; each string holds one allele per marker ('0' = ancestral, '1' = derived at the core).
    /// All strings must have the same length, equal to <paramref name="positions"/>.Count. The characters of
    /// <see cref="IhsOptions.MissingAlleles"/> ('.' and '?') are missing calls, treated as
    /// <see cref="IhsOptions.MissingData"/> says; any other character is an allele symbol at the other markers.
    /// A chromosome whose core allele is missing is left out of both core groups.
    /// </param>
    /// <param name="positions">Physical positions of the markers, strictly increasing.</param>
    /// <param name="coreIndex">Index of the focal SNP within each haplotype.</param>
    /// <param name="options">See <see cref="IhsOptions"/>; null = Voight defaults.</param>
    /// <param name="mapPositions">
    /// Optional genetic-map positions (same length, non-decreasing). iHH is integrated over these instead of
    /// <paramref name="positions"/>; gap rules still use the physical positions (scikit-allel <c>map_pos</c>).
    /// </param>
    /// <returns>
    /// The iHS result. <see cref="IhsResult.UnstandardizedIHS"/> follows the Voight et al. (2006)
    /// sign convention ln(iHH_A / iHH_D): negative values indicate unusually long haplotypes on the
    /// derived allele (candidate positive selection on the derived allele). iHS and the iHH of an allele are
    /// <see cref="double.NaN"/> when they are undefined: fewer than two chromosomes carry the allele (no pair),
    /// EHH does not decay before a chromosome end (unless <see cref="IhsOptions.IncludeEdges"/>), a gap exceeds
    /// <see cref="IhsOptions.MaxGap"/>, or an area is zero; iHS is NaN also when the MAF filter rejects the SNP.
    /// </returns>
    /// <exception cref="ArgumentNullException">Thrown when an argument is null.</exception>
    /// <exception cref="ArgumentException">Thrown when haplotype lengths are inconsistent, positions are not increasing, or the core is monomorphic.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Thrown when <paramref name="coreIndex"/> is out of range or an option is invalid.</exception>
    public static IhsResult CalculateIHS(
        IReadOnlyList<string> haplotypes,
        IReadOnlyList<int> positions,
        int coreIndex,
        IhsOptions? options = null,
        IReadOnlyList<double>? mapPositions = null)
    {
        ArgumentNullException.ThrowIfNull(haplotypes);
        ArgumentNullException.ThrowIfNull(positions);
        options ??= new IhsOptions();
        if (haplotypes.Count == 0)
            throw new ArgumentException("At least one haplotype is required.", nameof(haplotypes));
        if (coreIndex < 0 || coreIndex >= positions.Count)
            throw new ArgumentOutOfRangeException(nameof(coreIndex));
        if (!(options.MinEhh is >= 0 and < 1) || !(options.MinMaf is >= 0 and <= 0.5)
            || options.GapScale is <= 0 || options.MaxGap is <= 0 || options.MaxExtend is <= 0
            || (options.GapScale.HasValue && double.IsNaN(options.GapScale.Value))
            || (options.MaxGap.HasValue && double.IsNaN(options.MaxGap.Value))
            || (options.MaxExtend.HasValue && double.IsNaN(options.MaxExtend.Value)))
            throw new ArgumentOutOfRangeException(nameof(options), "MinEhh must be in [0, 1), MinMaf in [0, 0.5], gap and extension limits positive.");
        if (options.MissingAlleles is null || options.MissingAlleles.Contains('0') || options.MissingAlleles.Contains('1'))
            throw new ArgumentOutOfRangeException(nameof(options), "MissingAlleles must be a string without '0' and '1'.");
        ValidateMissingHandling(options.MissingData);

        int markerCount = positions.Count;
        for (int i = 1; i < markerCount; i++)
            if (positions[i] <= positions[i - 1])
                throw new ArgumentException("Positions must be strictly increasing.", nameof(positions));
        ValidateAccessibility(options.IsAccessible, positions, nameof(options));
        if (mapPositions is not null)
        {
            if (mapPositions.Count != markerCount)
                throw new ArgumentException("mapPositions must have one value per position.", nameof(mapPositions));
            for (int i = 0; i < markerCount; i++)
                if (double.IsNaN(mapPositions[i]) || double.IsInfinity(mapPositions[i]) || (i > 0 && mapPositions[i] < mapPositions[i - 1]))
                    throw new ArgumentException("mapPositions must be finite and non-decreasing.", nameof(mapPositions));
        }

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
            else if (!options.MissingAlleles.Contains(allele))
                throw new ArgumentException("Core alleles must be '0' (ancestral), '1' (derived) or missing.", nameof(haplotypes));
            // A chromosome with a missing core allele belongs to neither group (scikit-allel; rehh init_allele_hap).
        }

        if (ancestral.Count == 0 || derived.Count == 0)
            throw new ArgumentException("The focal SNP must be polymorphic (both ancestral and derived alleles present).", nameof(haplotypes));

        double derivedFreq = (double)derived.Count / (ancestral.Count + derived.Count);
        // Minor allele frequency from the counts (1 − p would add rounding: 1 − 0.9 < 0.1).
        double maf = (double)Math.Min(ancestral.Count, derived.Count) / (ancestral.Count + derived.Count);
        if (!(maf > options.MinMaf))
            return new IhsResult(double.NaN, double.NaN, double.NaN, derivedFreq);

        var map = mapPositions ?? new DoubleView(positions);
        double ihhAncestral = IntegrateEhh(haplotypes, positions, map, coreIndex, ancestral, options);
        double ihhDerived = IntegrateEhh(haplotypes, positions, map, coreIndex, derived, options);

        double unstandardized = ihhAncestral > 0 && ihhDerived > 0
            ? Math.Log(ihhAncestral / ihhDerived)
            : double.NaN;

        return new IhsResult(unstandardized, ihhAncestral, ihhDerived, derivedFreq);
    }

    /// <summary>
    /// Standardizes unstandardized iHS scores within derived-allele-frequency bins so the result is
    /// approximately standard normal and comparable across allele frequencies:
    /// iHS = (x − E_p[x]) / SD_p[x], where the expectation and standard deviation are taken over the
    /// empirical distribution of SNPs whose derived allele frequency p falls in the same bin
    /// (Voight et al. 2006). The SD is the sample SD (N − 1), as in rehh <c>ihh2ihs</c>.
    /// </summary>
    /// <param name="scores">Unstandardized iHS values with their derived allele frequencies.</param>
    /// <param name="binCount">Number of equal-width frequency bins over [0, 1]. Default 20 (bin width 0.05); the
    /// bin width is a free parameter in the sources (rehh 0.025, scikit-allel similar-sized allele-count bins).</param>
    /// <returns>
    /// Standardized iHS values aligned with the input order. NaN scores (undefined iHS) are excluded from the bin
    /// statistics and stay NaN; a score alone in its bin, or in a bin without spread, is NaN (the SD is undefined
    /// or zero: rehh gives NA, scikit-allel NaN).
    /// </returns>
    /// <exception cref="ArgumentNullException">Thrown when <paramref name="scores"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Thrown when <paramref name="binCount"/> &lt; 1 or a frequency is outside [0, 1].</exception>
    public static IReadOnlyList<double> StandardizeIHS(
        IReadOnlyList<(double Unstandardized, double DerivedAlleleFrequency)> scores,
        int binCount = 20)
    {
        ArgumentNullException.ThrowIfNull(scores);
        if (binCount < 1)
            throw new ArgumentOutOfRangeException(nameof(binCount), binCount, "Bin count must be at least 1.");

        // Group the SNPs with a defined score by frequency bin.
        var bins = new Dictionary<int, List<int>>();
        for (int i = 0; i < scores.Count; i++)
        {
            double p = scores[i].DerivedAlleleFrequency;
            if (!(p is >= 0 and <= 1) && !double.IsNaN(scores[i].Unstandardized))
                throw new ArgumentOutOfRangeException(nameof(scores), p, "Derived allele frequency must be in [0, 1].");
            if (double.IsNaN(scores[i].Unstandardized) || double.IsNaN(p))
                continue;
            int bin = Math.Min((int)(p * binCount), binCount - 1); // p == 1.0 belongs to the top bin
            if (!bins.TryGetValue(bin, out var list))
                bins[bin] = list = new List<int>();
            list.Add(i);
        }

        var result = new double[scores.Count];
        Array.Fill(result, double.NaN);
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
            if (!(sd > 0))
                continue;

            foreach (int idx in indices)
                result[idx] = (scores[idx].Unstandardized - mean) / sd;
        }

        return result;
    }

    /// <summary>
    /// Performs a genome-wide selection scan over fixed windows of consecutive SNPs, quantifying
    /// each window by the proportion of SNPs with |iHS| &gt; 2 (Voight et al. 2006, Materials and
    /// Methods). SNPs are assumed to be supplied in genomic order; SNPs without a score (NaN) are not SNPs
    /// "with iHS" and are skipped before the windows are cut.
    /// </summary>
    /// <param name="standardizedScores">Standardized iHS value for each SNP, in genomic order.</param>
    /// <param name="windowSize">Number of consecutive scored SNPs per window (Voight et al. used 50).</param>
    /// <param name="extremeThreshold">|iHS| above which a SNP counts as extreme (Voight: 2).</param>
    /// <returns>One <see cref="SelectionScanWindow"/> per non-overlapping window.</returns>
    /// <exception cref="ArgumentNullException">Thrown when <paramref name="standardizedScores"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Thrown when <paramref name="windowSize"/> &lt; 1 or the threshold is not a finite non-negative number.</exception>
    public static IEnumerable<SelectionScanWindow> ScanForSelection(
        IReadOnlyList<double> standardizedScores,
        int windowSize = 50,
        double extremeThreshold = ExtremeIhsThreshold)
    {
        ArgumentNullException.ThrowIfNull(standardizedScores);
        if (windowSize < 1)
            throw new ArgumentOutOfRangeException(nameof(windowSize), windowSize, "Window size must be at least 1.");
        if (!(extremeThreshold >= 0) || double.IsInfinity(extremeThreshold))
            throw new ArgumentOutOfRangeException(nameof(extremeThreshold), extremeThreshold, "Threshold must be a finite number >= 0.");
        return ScanForSelectionCore(standardizedScores, windowSize, extremeThreshold);
    }

    private static IEnumerable<SelectionScanWindow> ScanForSelectionCore(
        IReadOnlyList<double> standardizedScores, int windowSize, double extremeThreshold)
    {
        int windowIndex = 0, snpCount = 0, extreme = 0;
        foreach (double score in standardizedScores)
        {
            if (double.IsNaN(score))
                continue;

            snpCount++;
            if (Math.Abs(score) > extremeThreshold)
                extreme++;
            if (snpCount == windowSize)
            {
                yield return new SelectionScanWindow(windowIndex++, snpCount, extreme, (double)extreme / snpCount);
                snpCount = extreme = 0;
            }
        }

        if (snpCount > 0)
            yield return new SelectionScanWindow(windowIndex, snpCount, extreme, (double)extreme / snpCount);
    }

    /// <summary>
    /// Integrates the EHH decay curve of one core-allele subset outward in both directions from the
    /// focal SNP (trapezoidal rule) and sums the two areas (Voight et al. 2006; Szpiech &amp;
    /// Hernandez 2014, Eq. 4/7). NaN when either direction is undefined or fewer than two chromosomes carry the allele.
    /// </summary>
    private static double IntegrateEhh(
        IReadOnlyList<string> haplotypes,
        IReadOnlyList<int> positions,
        IReadOnlyList<double> map,
        int coreIndex,
        IReadOnlyList<int> coreChromosomes,
        IhsOptions options)
    {
        // A single chromosome has no pair, hence no EHH (scikit-allel: no pairs → NaN).
        if (coreChromosomes.Count < 2)
            return double.NaN;

        return IntegrateDirection(haplotypes, positions, map, coreIndex, coreChromosomes, +1, options)
             + IntegrateDirection(haplotypes, positions, map, coreIndex, coreChromosomes, -1, options);
    }

    private static double IntegrateDirection(
        IReadOnlyList<string> haplotypes,
        IReadOnlyList<int> positions,
        IReadOnlyList<double> map,
        int coreIndex,
        IReadOnlyList<int> coreChromosomes,
        int step,
        IhsOptions options)
    {
        var stepper = CreateEhhStepper(haplotypes, coreChromosomes, options.MissingAlleles, options.MissingData,
            coreIndex, positions.Count, step);

        // At the core itself every core-carrying chromosome is identical, so EHH = 1.
        return IntegrateWithStepper(stepper, 1, positions, map, coreIndex, step, options);
    }

    /// <summary>
    /// Trapezoid integration of the EHH curve produced by <paramref name="stepper"/> from the core outwards
    /// (stops at the first marker with EHH ≤ <see cref="IhsOptions.MinEhh"/>; gap rules of <paramref name="options"/>).
    /// <paramref name="startEhh"/> is the EHH at the core (1 for core-carrying chromosomes, the site homozygosity
    /// for the whole sample as in XP-EHH).
    /// </summary>
    private static double IntegrateWithStepper(
        IEhhStepper stepper,
        double startEhh,
        IReadOnlyList<int> positions,
        IReadOnlyList<double> map,
        int coreIndex,
        int step,
        IhsOptions options)
    {
        double previousEhh = startEhh;
        double area = 0;
        int previous = coreIndex;
        int[]? accessible = options.IsAccessible is null ? null : AccessiblePrefixSums(options.IsAccessible);

        for (int marker = coreIndex + step; marker >= 0 && marker < positions.Count; marker += step)
        {
            double gap = Math.Abs((double)positions[marker] - positions[previous]);
            if (options.MaxGap.HasValue && gap > options.MaxGap.Value)
                return double.NaN;
            double dx = Math.Abs(map[marker] - map[previous]);
            if (accessible != null)
            {
                // scikit-allel: the step is scaled by the accessible fraction of the gap instead of GapScale.
                int low = Math.Min(positions[previous], positions[marker]), high = Math.Max(positions[previous], positions[marker]);
                dx *= (double)(accessible[high - 1] - accessible[low - 1]) / gap;
            }
            else if (options.GapScale.HasValue && gap > options.GapScale.Value)
                dx *= options.GapScale.Value / gap;

            // Fewer than two chromosomes left (rehh exclusion): EHH 0, the curve has decayed.
            double ehh = stepper.Step(marker);
            if (double.IsNaN(ehh))
                ehh = 0;
            area += (previousEhh + ehh) / 2 * dx;

            // Stop at the first marker where EHH has fallen to the cutoff (that trapezoid is included).
            if (ehh <= options.MinEhh)
                return area;

            // selscan --max-extend: stop at the first integrated marker at least MaxExtend from the core.
            if (options.MaxExtend.HasValue && Math.Abs((double)positions[marker] - positions[coreIndex]) >= options.MaxExtend.Value)
                return area;

            previousEhh = ehh;
            previous = marker;
        }

        // EHH never decayed to the cutoff before the chromosome end.
        return options.IncludeEdges ? area : double.NaN;
    }

    private static int[] AccessiblePrefixSums(IReadOnlyList<bool> mask) => ((AccessibilityMask)mask).Prefix;

    /// <summary>
    /// Immutable copy of an accessibility mask taken when the options are built, with
    /// <c>Prefix[i]</c> = number of accessible bases among the first i (positions 1..i).
    /// </summary>
    private sealed class AccessibilityMask : IReadOnlyList<bool>
    {
        private readonly bool[] _mask;

        private AccessibilityMask(IReadOnlyList<bool> source)
        {
            _mask = source.ToArray();
            Prefix = new int[_mask.Length + 1];
            for (int i = 0; i < _mask.Length; i++)
                Prefix[i + 1] = Prefix[i] + (_mask[i] ? 1 : 0);
        }

        public static IReadOnlyList<bool>? Snapshot(IReadOnlyList<bool>? source) =>
            source is null or AccessibilityMask ? source : new AccessibilityMask(source);

        public int[] Prefix { get; }
        public bool this[int index] => _mask[index];
        public int Count => _mask.Length;
        public IEnumerator<bool> GetEnumerator() => ((IEnumerable<bool>)_mask).GetEnumerator();
        System.Collections.IEnumerator System.Collections.IEnumerable.GetEnumerator() => _mask.GetEnumerator();
    }

    /// <summary>Checks the accessibility mask against the marker positions (scikit-allel: 1-based, longer than the last position).</summary>
    private static void ValidateAccessibility(IReadOnlyList<bool>? isAccessible, IReadOnlyList<int> positions, string paramName)
    {
        if (isAccessible is null || positions.Count == 0)
            return;
        if (positions[0] < 1)
            throw new ArgumentException("Positions must be at least 1 when an accessibility mask is given (1-based).", paramName);
        if (isAccessible.Count <= positions[^1])
            throw new ArgumentException("The accessibility mask must be longer than the last marker position.", paramName);
    }

    /// <summary>Read-only view of integer positions as doubles (physical positions as the integration axis).</summary>
    private sealed class DoubleView(IReadOnlyList<int> source) : IReadOnlyList<double>
    {
        public double this[int index] => source[index];
        public int Count => source.Count;
        public IEnumerator<double> GetEnumerator() => source.Select(p => (double)p).GetEnumerator();
        System.Collections.IEnumerator System.Collections.IEnumerable.GetEnumerator() => GetEnumerator();
    }

    /// <summary>
    /// Number of unordered pairs C(n, 2) = n(n − 1) / 2.
    /// </summary>
    private static double Choose2(int n) => (double)n * (n - 1) / 2.0;

    #endregion

    #region Ancestry Analysis

    // ADMIXTURE default stopping criterion ε (Alexander, Novembre & Lange 2009, Genome Research
    // 19(9):1655-1664, Equation 5): converged once the log-likelihood gain falls below ε = 10⁻⁴.
    private const double AncestryLogLikelihoodTolerance = 1e-4;

    /// <summary>Optimizer used by <see cref="EstimateAncestry"/>.</summary>
    public enum AncestryAlgorithm
    {
        /// <summary>
        /// ADMIXTURE's default block relaxation (Alexander et al. 2009): each iteration maximizes the
        /// second-order Taylor expansion of the log-likelihood over the simplex (sequential quadratic
        /// programming, active-set solution). With fixed frequencies there is only the Q block.
        /// </summary>
        BlockRelaxation,

        /// <summary>
        /// The FRAPPE expectation-maximization update (Tang et al. 2005; Equation 4 of Alexander et al.
        /// 2009). Converges linearly: at the default tolerance and iteration budget it can stop far
        /// from the maximum-likelihood estimate.
        /// </summary>
        FrappeEm
    }

    /// <summary>
    /// Estimates individual ancestry (admixture) proportions by maximum likelihood given
    /// <b>fixed</b> reference-population allele frequencies, i.e. the supervised / projection
    /// mode of ADMIXTURE, on the binomial admixture log-likelihood of Alexander, Novembre &amp;
    /// Lange (2009), Equation 2.
    /// </summary>
    /// <param name="individuals">
    /// Individuals to estimate. <c>Genotypes[j]</c> is the number of copies of allele 1 at SNP
    /// <c>j</c> (0, 1, or 2); any other value is treated as missing and that SNP is skipped for the
    /// individual. Every list must have the panel SNP count.
    /// </param>
    /// <param name="referencePops">
    /// Reference populations with fixed allele-1 frequencies (one per SNP, finite, in [0,1]); all
    /// panels cover the same SNP set in the same order and have distinct ids.
    /// </param>
    /// <param name="maxIterations">Maximum iterations per individual (default 100, not negative).</param>
    /// <param name="algorithm">Optimizer (default: ADMIXTURE block relaxation).</param>
    /// <param name="tolerance">
    /// Iteration stops once the log-likelihood gain is below this value (Equation 5; ADMIXTURE
    /// default 10⁻⁴, its <c>-C</c> option).
    /// </param>
    /// <param name="lambda">
    /// Strength of the sparsity penalty of penalized estimation (ADMIXTURE <c>-l</c>; Alexander &amp; Lange 2011):
    /// the objective is L(q) − λ Σ_k ln(1 + q_k/ε) / ln(1 + 1/ε). 0 (default) = maximum likelihood.
    /// </param>
    /// <param name="epsilon">Penalty shape ε in (0, 1) (ADMIXTURE <c>-e</c>, default 0.1).</param>
    /// <param name="haploidy">
    /// Haploid genotypes (ADMIXTURE <c>--haploid</c>): each contributes one allele, half of the diploid term.
    /// Null (default) = all diploid.
    /// </param>
    /// <returns>
    /// One <see cref="AncestryProportion"/> per individual, in input order, whose
    /// <c>Proportions</c> are keyed by reference-population id and sum to 1. The result is the
    /// uniform starting point when <paramref name="maxIterations"/> is 0.
    /// </returns>
    /// <remarks>
    /// <para>
    /// q_k is the fraction of the genome from population k, f_kj the allele-1 frequency; the
    /// log-likelihood is Σ_j { g_j ln(Σ_k q_k f_kj) + (2−g_j) ln(Σ_k q_k (1−f_kj)) }. It is concave in
    /// q, so the maximum is global; it is unique only when the panels are linearly independent
    /// (identical panels keep the uniform start).
    /// </para>
    /// <para>
    /// With λ &gt; 0 the objective is no longer concave: five EM steps from the uniform point are followed by
    /// block relaxation on the penalized objective (the concave penalty is replaced at each step by its tangent),
    /// and the result is a local maximum. EM has no penalized form.
    /// </para>
    /// <para>
    /// A SNP whose observed allele has frequency 0 in every panel has zero likelihood for every q;
    /// it carries no information about q and is excluded like a missing genotype.
    /// </para>
    /// </remarks>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">
    /// Panels differ in length, contain a frequency outside [0,1] or repeat an id, a list is null, an individual's
    /// genotype count differs from the panel SNP count, or an individual
    /// has no informative genotype (ADMIXTURE rejects individuals with all genotypes missing), or the haploid
    /// specification is invalid, lacks the sexes or chromosomes it needs, or covers a heterozygous genotype.
    /// </exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// <paramref name="maxIterations"/> or <paramref name="tolerance"/> is negative or not a number,
    /// or <paramref name="algorithm"/> is undefined.
    /// </exception>
    public static IEnumerable<AncestryProportion> EstimateAncestry(
        IEnumerable<(string IndividualId, IReadOnlyList<int> Genotypes)> individuals,
        IEnumerable<(string PopulationId, IReadOnlyList<double> AlleleFrequencies)> referencePops,
        int maxIterations = 100,
        AncestryAlgorithm algorithm = AncestryAlgorithm.BlockRelaxation,
        double tolerance = AncestryLogLikelihoodTolerance,
        double lambda = 0,
        double epsilon = DefaultAncestryPenaltyEpsilon,
        AncestryHaploidy? haploidy = null)
    {
        ArgumentNullException.ThrowIfNull(individuals);
        ArgumentNullException.ThrowIfNull(referencePops);
        ArgumentOutOfRangeException.ThrowIfNegative(maxIterations);
        ValidateAncestryPenalty(lambda, epsilon, algorithm);
        if (!(tolerance >= 0))
            throw new ArgumentOutOfRangeException(nameof(tolerance), tolerance, "Tolerance must be non-negative.");
        if (!Enum.IsDefined(algorithm))
            throw new ArgumentOutOfRangeException(nameof(algorithm), algorithm, "Unknown ancestry algorithm.");

        var indList = individuals.ToList();
        var refList = referencePops.ToList();
        var results = new List<AncestryProportion>(indList.Count);

        if (indList.Count == 0 || refList.Count == 0)
            return results;

        ValidateAncestryPanels(refList);

        int k = refList.Count;
        int m = refList[0].AlleleFrequencies.Count;

        var haploid = haploidy is null ? null : new AncestryHaploidMask(haploidy, indList.Count, m);

        for (int individual = 0; individual < indList.Count; individual++)
        {
            var (indId, genotypes) = indList[individual];
            if (genotypes is null)
                throw new ArgumentException($"Individual '{indId}' has no genotype list.", nameof(individuals));
            if (genotypes.Count != m)
                throw new ArgumentException(
                    $"Individual '{indId}' has {genotypes.Count} genotypes; the reference panels have {m} SNPs.",
                    nameof(individuals));

            int[] informative = InformativeAncestrySnps(genotypes, refList);
            if (informative.Length == 0)
                throw new ArgumentException(
                    $"Individual '{indId}' has no informative genotype; its ancestry is undefined.",
                    nameof(individuals));

            double[]? weights = haploid?.Weights(individual, indId, genotypes);
            var q = new double[k];
            Array.Fill(q, 1.0 / k);
            if (lambda > 0 && maxIterations > 0)
            {
                // The uniform point is a symmetric point of the penalty; leave it as ADMIXTURE does.
                for (int step = 0; step < AncestryEmPrimingSteps; step++)
                    q = AncestryEmStep(genotypes, informative, refList, q, weights);
            }
            double previous = AncestryLogLikelihood(genotypes, informative, refList, q, weights)
                - AncestryPenalty(q, lambda, epsilon);

            for (int iteration = 0; iteration < maxIterations; iteration++)
            {
                double current;
                if (algorithm == AncestryAlgorithm.FrappeEm)
                {
                    q = AncestryEmStep(genotypes, informative, refList, q, weights);
                    current = AncestryLogLikelihood(genotypes, informative, refList, q, weights);
                }
                else
                {
                    (q, current) = AncestrySqpStep(
                        genotypes, informative, refList, q, previous, 0, lambda, epsilon, weights);
                }

                if (current - previous < tolerance)
                    break;
                previous = current;
            }

            var propDict = new Dictionary<string, double>(k);
            for (int pop = 0; pop < k; pop++)
                propDict[refList[pop].PopulationId] = q[pop];

            results.Add(new AncestryProportion(indId, propDict));
        }

        return results;
    }

    private static void ValidateAncestryPanels(
        List<(string PopulationId, IReadOnlyList<double> AlleleFrequencies)> referencePops)
    {
        var ids = new HashSet<string>(StringComparer.Ordinal);
        foreach (var (id, frequencies) in referencePops)
        {
            if (id is null || frequencies is null)
                throw new ArgumentException("A reference population needs an id and allele frequencies.", nameof(referencePops));
            if (!ids.Add(id))
                throw new ArgumentException($"Duplicate reference population id '{id}'.", nameof(referencePops));
            if (frequencies.Count != referencePops[0].AlleleFrequencies.Count)
                throw new ArgumentException("All reference panels must cover the same SNPs.", nameof(referencePops));
            foreach (double f in frequencies)
            {
                if (!(f >= 0 && f <= 1))
                    throw new ArgumentException($"Allele frequency {f} of '{id}' is outside [0,1].", nameof(referencePops));
            }
        }
    }

    // SNPs that contribute to the likelihood: genotype observed, and every observed allele present
    // in at least one panel (otherwise the term is -infinity for every q, i.e. independent of q).
    private static int[] InformativeAncestrySnps(
        IReadOnlyList<int> genotypes,
        List<(string PopulationId, IReadOnlyList<double> AlleleFrequencies)> refList)
    {
        var informative = new List<int>(genotypes.Count);
        for (int snp = 0; snp < genotypes.Count; snp++)
        {
            int g = genotypes[snp];
            if (g < 0 || g > 2)
                continue;
            bool allele1Possible = g == 0 || refList.Exists(r => r.AlleleFrequencies[snp] > 0);
            bool allele2Possible = g == 2 || refList.Exists(r => r.AlleleFrequencies[snp] < 1);
            if (allele1Possible && allele2Possible)
                informative.Add(snp);
        }
        return informative.ToArray();
    }

    // Admixed allele-1 and allele-2 frequencies Σ_k q_k f_kj and Σ_k q_k (1−f_kj).
    private static (double Allele1, double Allele2) MixAlleleFrequencies(
        List<(string PopulationId, IReadOnlyList<double> AlleleFrequencies)> refList,
        double[] q,
        int snp)
    {
        double allele1 = 0, allele2 = 0;
        for (int pop = 0; pop < q.Length; pop++)
        {
            double f = refList[pop].AlleleFrequencies[snp];
            allele1 += q[pop] * f;
            allele2 += q[pop] * (1 - f);
        }
        return (allele1, allele2);
    }

    // Equation 2 for one individual; -infinity when q gives an observed allele probability 0.
    // weights[j] (null = 1) is 1/2 for a haploid genotype.
    private static double AncestryLogLikelihood(
        IReadOnlyList<int> genotypes,
        int[] informative,
        List<(string PopulationId, IReadOnlyList<double> AlleleFrequencies)> refList,
        double[] q,
        double[]? weights = null)
    {
        double logLik = 0;
        foreach (int snp in informative)
        {
            int g = genotypes[snp];
            var (allele1, allele2) = MixAlleleFrequencies(refList, q, snp);
            double weight = weights?[snp] ?? 1;
            if (g > 0)
                logLik += weight * g * Math.Log(allele1);
            if (g < 2)
                logLik += weight * (2 - g) * Math.Log(allele2);
        }
        return logLik;
    }

    // Equation 4: q_k' = (1/2J) Σ_j [ g_j a_jk + (2−g_j) b_jk ], J = informative SNP count; with haploid
    // genotypes every term carries its weight w_j and 2J becomes 2 Σ_j w_j (the number of alleles).
    private static double[] AncestryEmStep(
        IReadOnlyList<int> genotypes,
        int[] informative,
        List<(string PopulationId, IReadOnlyList<double> AlleleFrequencies)> refList,
        double[] q,
        double[]? weights = null)
    {
        var next = new double[q.Length];
        double genotypeWeight = 0;
        foreach (int snp in informative)
        {
            double weight = weights?[snp] ?? 1;
            genotypeWeight += weight;
            int g = genotypes[snp];
            var (allele1, allele2) = MixAlleleFrequencies(refList, q, snp);
            for (int pop = 0; pop < q.Length; pop++)
            {
                double f = refList[pop].AlleleFrequencies[snp];
                if (g > 0)
                    next[pop] += weight * g * q[pop] * f / allele1;
                if (g < 2)
                    next[pop] += weight * (2 - g) * q[pop] * (1 - f) / allele2;
            }
        }

        for (int pop = 0; pop < q.Length; pop++)
            next[pop] /= 2.0 * genotypeWeight;
        return next;
    }

    // One block-relaxation update: maximize the local quadratic model of Equation 2 over the simplex,
    // then backtrack along that ascent direction until the objective does not decrease. With lambda > 0 the
    // concave penalty is majorized by its tangent at q (reweighted l1; Candes, Wakin & Boyd 2008, the paper's
    // reference for the penalty), and logLik / the returned value are the penalized objective.
    private static (double[] Q, double LogLikelihood) AncestrySqpStep(
        IReadOnlyList<int> genotypes,
        int[] informative,
        List<(string PopulationId, IReadOnlyList<double> AlleleFrequencies)> refList,
        double[] q,
        double logLik,
        double lowerBound = 0,
        double lambda = 0,
        double epsilon = DefaultAncestryPenaltyEpsilon,
        double[]? weights = null)
    {
        int k = q.Length;
        var gradient = new double[k];
        var information = new double[k, k]; // negative Hessian

        foreach (int snp in informative)
        {
            int g = genotypes[snp];
            var (allele1, allele2) = MixAlleleFrequencies(refList, q, snp);
            double weight = weights?[snp] ?? 1;
            for (int a = 0; a < k; a++)
            {
                double fa = refList[a].AlleleFrequencies[snp];
                if (g > 0)
                    gradient[a] += weight * g * fa / allele1;
                if (g < 2)
                    gradient[a] += weight * (2 - g) * (1 - fa) / allele2;
                for (int b = 0; b < k; b++)
                {
                    double fb = refList[b].AlleleFrequencies[snp];
                    if (g > 0)
                        information[a, b] += weight * g * fa * fb / (allele1 * allele1);
                    if (g < 2)
                        information[a, b] += weight * (2 - g) * (1 - fa) * (1 - fb) / (allele2 * allele2);
                }
            }
        }

        if (lambda > 0)
        {
            double weight = lambda / Math.Log(1 + 1 / epsilon);
            for (int a = 0; a < k; a++)
                gradient[a] -= weight / (epsilon + q[a]);
        }

        double[] target = MaximizeQuadraticOnSimplex(gradient, information, q, lowerBound);

        var trial = new double[k];
        for (double step = 1.0; step > 1e-12; step /= 2)
        {
            for (int pop = 0; pop < k; pop++)
                trial[pop] = step == 1.0 ? target[pop] : q[pop] + step * (target[pop] - q[pop]);
            double value = AncestryLogLikelihood(genotypes, informative, refList, trial, weights)
                - AncestryPenalty(trial, lambda, epsilon);
            if (value >= logLik)
                return (trial, value);
        }

        return (q, logLik);
    }

    // Primal active-set method for: maximize g·(x−q) − ½ (x−q)ᵀ M (x−q) with Σx = 1, x ≥ lowerBound,
    // M positive semi-definite, started at the feasible point q.
    private static double[] MaximizeQuadraticOnSimplex(
        double[] gradient, double[,] information, double[] q, double lowerBound = 0)
    {
        int k = q.Length;
        var x = (double[])q.Clone();
        var free = new bool[k];
        double trace = 0;
        for (int i = 0; i < k; i++)
        {
            free[i] = x[i] > lowerBound;
            trace += information[i, i];
        }

        // A small ridge on the model curvature makes every face problem strictly concave, also when
        // panels are collinear (flat likelihood directions). It only damps the step: the fixed point of
        // the outer iteration is where the true gradient satisfies the simplex optimality conditions.
        double ridge = 1e-9 * (trace / k + 1);
        double scale = 1;
        foreach (double v in gradient)
            scale = Math.Max(scale, Math.Abs(v));

        double Residual(int i) // derivative of the quadratic model with respect to x_i
        {
            double value = gradient[i] - ridge * (x[i] - q[i]);
            for (int j = 0; j < k; j++)
                value -= information[i, j] * (x[j] - q[j]);
            return value;
        }

        for (int iteration = 0; iteration < 10 * k + 20; iteration++)
        {
            var index = Enumerable.Range(0, k).Where(i => free[i]).ToArray();
            int n = index.Length;

            // KKT system [M_FF 1; 1ᵀ 0] [p; λ] = [r_F; 0].
            var system = new double[n + 1, n + 1];
            var rhs = new double[n + 1];
            for (int i = 0; i < n; i++)
            {
                for (int j = 0; j < n; j++)
                    system[i, j] = information[index[i], index[j]];
                system[i, i] += ridge;
                system[i, n] = 1;
                system[n, i] = 1;
                rhs[i] = Residual(index[i]);
            }

            // Only differences of the derivatives matter on the face (Σp = 0); centring them keeps
            // rounding noise out of flat directions (the multiplier is shifted back by the same amount).
            double mean = n > 0 ? rhs.Take(n).Average() : 0;
            for (int i = 0; i < n; i++)
                rhs[i] -= mean;
            double[] solution = StatisticsHelper.SolveLinearSystem(system, rhs);

            double alpha = 1;
            int blocking = -1;
            for (int i = 0; i < n; i++)
            {
                double p = solution[i];
                if (p < 0 && x[index[i]] - lowerBound < -p * alpha)
                {
                    alpha = (x[index[i]] - lowerBound) / -p;
                    blocking = index[i];
                }
            }

            for (int i = 0; i < n; i++)
                x[index[i]] = Math.Max(lowerBound, x[index[i]] + alpha * solution[i]);
            if (blocking >= 0)
            {
                x[blocking] = lowerBound;
                free[blocking] = false;
                continue;
            }

            // Full step: x is optimal on this face. Release the bound with the most positive multiplier.
            int release = -1;
            double violation = 1e-10 * scale;
            for (int i = 0; i < k; i++)
            {
                if (free[i])
                    continue;
                double multiplier = Residual(i) - (solution[n] + mean);
                if (multiplier > violation)
                {
                    violation = multiplier;
                    release = i;
                }
            }
            if (release < 0)
                break;
            free[release] = true;
        }

        double sum = 0;
        foreach (double v in x)
            sum += v;
        for (int i = 0; i < k; i++)
            x[i] /= sum;
        return x;
    }

    #endregion

    #region Inbreeding

    // PLINK 1.9 --homozyg defaults (https://www.cog-genomics.org/plink/1.9/ibd#homozyg).
    private const int DefaultRohMinSnps = 100;                    // --homozyg-snp 100
    private const int DefaultRohMinLengthBp = 1_000_000;          // --homozyg-kb 1000
    private const int DefaultRohMaxGapBp = 1_000_000;             // --homozyg-gap 1000
    private const int DefaultRohWindowSnps = 50;                  // --homozyg-window-snp 50
    private const int DefaultRohWindowMaxHeterozygotes = 1;       // --homozyg-window-het 1
    private const int DefaultRohWindowMaxMissing = 5;             // --homozyg-window-missing 5
    private const double DefaultRohWindowThreshold = 0.05;        // --homozyg-window-threshold 0.05
    private const int DefaultRohMaxBpPerSnp = 50_000;             // --homozyg-density 50

    /// <summary>
    /// Calculates the genomic inbreeding coefficient F_ROH = ΣL_ROH / L_AUTO: the total length of an
    /// individual's runs of homozygosity (above the minimum length chosen at detection) divided by the
    /// length of the autosomal genome covered by SNPs, excluding centromeres (McQuillan et al. 2008,
    /// Am J Hum Genet 83:359; there L_AUTO = 2,673,768 kb). The caller passes autosomal runs only.
    /// </summary>
    /// <param name="rohSegments">
    /// ROH intervals; each contributes <c>End − Start</c>. Passing the first and last SNP positions
    /// returned by <see cref="FindROH"/> gives the PLINK 1.07 length (<c>subtract-1-from-lengths</c>);
    /// pass <c>End + 1</c> for the PLINK 1.9 length. Segments of different chromosomes may be
    /// concatenated; segments of one chromosome must not overlap.
    /// </param>
    /// <param name="genomeLength">L_AUTO in the same units as the segments (base pairs).</param>
    /// <returns>F_ROH; <see cref="double.NaN"/> when <paramref name="genomeLength"/> is not positive.</returns>
    /// <exception cref="ArgumentNullException">Thrown when <paramref name="rohSegments"/> is null.</exception>
    /// <exception cref="ArgumentException">Thrown when a segment ends before it starts.</exception>
    public static double CalculateInbreedingFromROH(
        IEnumerable<(int Start, int End)> rohSegments,
        long genomeLength)
    {
        ArgumentNullException.ThrowIfNull(rohSegments);

        long totalRoh = 0;
        foreach (var (start, end) in rohSegments)
        {
            if (end < start)
                throw new ArgumentException($"ROH segment ends ({end}) before it starts ({start}).", nameof(rohSegments));
            totalRoh += (long)end - start;
        }

        return genomeLength > 0 ? (double)totalRoh / genomeLength : double.NaN;
    }

    /// <summary>
    /// Identifies runs of homozygosity (ROH) on one chromosome of one individual with the scanning-window
    /// algorithm of PLINK <c>--homozyg</c> (Purcell et al. 2007; PLINK 1.9), verified against PLINK 1.90b7.2:
    /// <list type="number">
    /// <item>A window of <paramref name="windowSnps"/> consecutive SNPs slides one SNP at a time; a window is
    /// a "hit" when it has at most <paramref name="windowMaxHeterozygotes"/> heterozygous and at most
    /// <paramref name="windowMaxMissing"/> missing calls. A chromosome with fewer SNPs than the window has no ROH.</item>
    /// <item>A SNP is eligible when the hit rate of the windows covering it is at least
    /// <paramref name="windowThreshold"/> (on chromosomes shorter than 2·window − 1 SNPs, PLINK's
    /// denominator for the trailing SNPs exceeds their true coverage; this is reproduced).</item>
    /// <item>Consecutive eligible SNPs form a segment; it is cut where neighbouring SNPs are more than
    /// <paramref name="maxGap"/> bp apart and, when <paramref name="maxHeterozygotes"/> is given
    /// (<c>--homozyg-het</c>), before each heterozygote that would exceed that number.</item>
    /// <item>A segment is reported when it has at least <paramref name="minSnps"/> SNPs, its length
    /// <c>End − Start + 1</c> is at least <paramref name="minLength"/> bp, and that length divided by the SNP
    /// count is at most <paramref name="maxBpPerSnp"/> (<c>--homozyg-density</c>).</item>
    /// </list>
    /// PLINK analyses autosomes only by default and its documentation advises LD/MAF filtering of the input.
    /// </summary>
    /// <param name="genotypes">
    /// Per-SNP <c>(Position, Genotype)</c>: 0 or 2 = homozygous, 1 = heterozygous, negative = missing.
    /// Positions of a single chromosome, in any order.
    /// </param>
    /// <param name="minSnps">Minimum SNPs in a run (<c>--homozyg-snp</c>, default 100).</param>
    /// <param name="minLength">Minimum run length in bp (<c>--homozyg-kb</c>, default 1,000,000).</param>
    /// <param name="maxHeterozygotes">Maximum heterozygotes in a final run (<c>--homozyg-het</c>); null (default) = unlimited.</param>
    /// <param name="maxGap">Maximum distance in bp between neighbouring SNPs of a run (<c>--homozyg-gap</c>, default 1,000,000).</param>
    /// <param name="windowSnps">Scanning window size in SNPs (<c>--homozyg-window-snp</c>, default 50).</param>
    /// <param name="windowMaxHeterozygotes">Heterozygotes allowed in a window hit (<c>--homozyg-window-het</c>, default 1).</param>
    /// <param name="windowMaxMissing">Missing calls allowed in a window hit (<c>--homozyg-window-missing</c>, default 5).</param>
    /// <param name="windowThreshold">Minimum window hit rate, in (0, 1] (<c>--homozyg-window-threshold</c>, default 0.05).</param>
    /// <param name="maxBpPerSnp">Maximum inverse density in bp per SNP (<c>--homozyg-density</c>, default 50,000).</param>
    /// <returns>Runs as <c>(Start, End, SnpCount)</c> (first and last SNP positions) in ascending order.</returns>
    /// <exception cref="ArgumentNullException">Thrown when <paramref name="genotypes"/> is null.</exception>
    /// <exception cref="ArgumentException">Thrown for a genotype code above 2.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Thrown for an out-of-range threshold.</exception>
    public static IEnumerable<(int Start, int End, int SnpCount)> FindROH(
        IEnumerable<(int Position, int Genotype)> genotypes,
        int minSnps = DefaultRohMinSnps,
        int minLength = DefaultRohMinLengthBp,
        int? maxHeterozygotes = null,
        int maxGap = DefaultRohMaxGapBp,
        int windowSnps = DefaultRohWindowSnps,
        int windowMaxHeterozygotes = DefaultRohWindowMaxHeterozygotes,
        int windowMaxMissing = DefaultRohWindowMaxMissing,
        double windowThreshold = DefaultRohWindowThreshold,
        int maxBpPerSnp = DefaultRohMaxBpPerSnp)
    {
        ArgumentNullException.ThrowIfNull(genotypes);
        ArgumentOutOfRangeException.ThrowIfLessThan(minSnps, 1);
        ArgumentOutOfRangeException.ThrowIfNegative(minLength);
        if (maxHeterozygotes is { } limit)
            ArgumentOutOfRangeException.ThrowIfNegative(limit);
        ArgumentOutOfRangeException.ThrowIfNegative(maxGap);
        ArgumentOutOfRangeException.ThrowIfLessThan(windowSnps, 1);
        ArgumentOutOfRangeException.ThrowIfNegative(windowMaxHeterozygotes);
        ArgumentOutOfRangeException.ThrowIfNegative(windowMaxMissing);
        if (!(windowThreshold > 0 && windowThreshold <= 1))
            throw new ArgumentOutOfRangeException(nameof(windowThreshold), windowThreshold, "Window threshold must be in (0, 1].");
        ArgumentOutOfRangeException.ThrowIfLessThan(maxBpPerSnp, 1);

        return Iterate();

        IEnumerable<(int Start, int End, int SnpCount)> Iterate()
        {
            var snps = SortRohGenotypes(genotypes);
            int n = snps.Length;
            if (n < windowSnps)
                yield break;

            // hitsBefore[w] = number of hit windows among windows 0..w-1 (window w starts at SNP w).
            int windows = n - windowSnps + 1;
            var hitsBefore = new int[windows + 1];
            int het = 0, missing = 0;
            for (int i = 0; i < n; i++)
            {
                Count(snps[i].Genotype, 1);
                int w = i - windowSnps + 1;
                if (w < 0)
                    continue;
                bool hit = het <= windowMaxHeterozygotes && missing <= windowMaxMissing;
                hitsBefore[w + 1] = hitsBefore[w] + (hit ? 1 : 0);
                Count(snps[w].Genotype, -1);
            }

            void Count(int genotype, int delta)
            {
                if (genotype == 1) het += delta;
                else if (genotype < 0) missing += delta;
            }

            bool Eligible(int i)
            {
                int hits = hitsBefore[Math.Min(i, windows - 1) + 1] - hitsBefore[Math.Max(0, i - windowSnps + 1)];
                int cover = Math.Min(i < windows ? i + 1 : n - i, windowSnps);
                return hits >= windowThreshold * cover * (1 - 1e-12);
            }

            bool Qualifies(int first, int last)
            {
                int count = last - first + 1;
                long length = (long)snps[last].Position - snps[first].Position + 1;
                return count >= minSnps && length >= minLength && length <= (long)maxBpPerSnp * count;
            }

            int start = -1, hets = 0;
            for (int i = 0; i <= n; i++)
            {
                bool eligible = i < n && Eligible(i);
                bool isHet = eligible && snps[i].Genotype == 1;
                if (start >= 0 && (!eligible
                    || (long)snps[i].Position - snps[i - 1].Position > maxGap
                    || (isHet && hets >= maxHeterozygotes)))
                {
                    if (Qualifies(start, i - 1))
                        yield return (snps[start].Position, snps[i - 1].Position, i - start);
                    start = -1;
                }
                if (!eligible || (start < 0 && isHet && maxHeterozygotes == 0))
                    continue;
                if (start < 0)
                {
                    start = i;
                    hets = 0;
                }
                if (isHet)
                    hets++;
            }
        }
    }

    /// <summary>
    /// Identifies runs of homozygosity on one chromosome with the window-free consecutive-runs method
    /// (Marras et al. 2015, Anim Genet 46:110), with the run rules of <c>consecutiveRUNS.run</c> of the
    /// detectRUNS R package (verified against it). A run starts at a homozygous SNP and takes following SNPs
    /// (heterozygous and missing calls included, also at its end) until the heterozygotes exceed
    /// <paramref name="maxHeterozygotes"/>, the missing calls exceed <paramref name="maxMissing"/> (the
    /// offending SNP belongs to no run) or the distance to the previous SNP reaches <paramref name="maxGap"/>.
    /// It is kept when it has at least <paramref name="minSnps"/> SNPs and <c>End − Start</c> is at least
    /// <paramref name="minLength"/>.
    /// </summary>
    /// <param name="genotypes">As in <see cref="FindROH"/>.</param>
    /// <param name="minSnps">Minimum SNPs in a run (default 100).</param>
    /// <param name="minLength">Minimum <c>End − Start</c> in bp (default 1,000,000).</param>
    /// <param name="maxHeterozygotes">Heterozygotes allowed per run (maxOppRun, default 0).</param>
    /// <param name="maxGap">A distance of at least this many bp between SNPs ends a run (default 1,000,000).</param>
    /// <param name="maxMissing">Missing calls allowed per run (maxMissRun, default 0).</param>
    /// <returns>Runs as <c>(Start, End, SnpCount)</c> (first and last SNP positions) in ascending order.</returns>
    public static IEnumerable<(int Start, int End, int SnpCount)> FindROHConsecutive(
        IEnumerable<(int Position, int Genotype)> genotypes,
        int minSnps = DefaultRohMinSnps,
        int minLength = DefaultRohMinLengthBp,
        int maxHeterozygotes = 0,
        int maxGap = DefaultRohMaxGapBp,
        int maxMissing = 0)
    {
        ArgumentNullException.ThrowIfNull(genotypes);
        ArgumentOutOfRangeException.ThrowIfLessThan(minSnps, 1);
        ArgumentOutOfRangeException.ThrowIfNegative(minLength);
        ArgumentOutOfRangeException.ThrowIfNegative(maxHeterozygotes);
        ArgumentOutOfRangeException.ThrowIfNegative(maxGap);
        ArgumentOutOfRangeException.ThrowIfNegative(maxMissing);

        return Iterate();

        IEnumerable<(int Start, int End, int SnpCount)> Iterate()
        {
            var snps = SortRohGenotypes(genotypes);
            int start = -1, het = 0, missing = 0;
            for (int i = 0; i <= snps.Length; i++)
            {
                int genotype = i < snps.Length ? snps[i].Genotype : 0;
                bool ends = i == snps.Length
                    || (start >= 0 && (long)snps[i].Position - snps[i - 1].Position >= maxGap);
                bool exceeds = false;
                if (!ends && start >= 0)
                {
                    if (genotype == 1) exceeds = ++het > maxHeterozygotes;
                    else if (genotype < 0) exceeds = ++missing > maxMissing;
                }

                if (start >= 0 && (ends || exceeds))
                {
                    int count = i - start;
                    if (count >= minSnps && (long)snps[i - 1].Position - snps[start].Position >= minLength)
                        yield return (snps[start].Position, snps[i - 1].Position, count);
                    start = -1;
                }

                if (!exceeds && start < 0 && i < snps.Length && (genotype == 0 || genotype == 2))
                {
                    start = i;
                    het = missing = 0;
                }
            }
        }
    }

    private static (int Position, int Genotype)[] SortRohGenotypes(IEnumerable<(int Position, int Genotype)> genotypes)
    {
        var snps = genotypes.OrderBy(g => g.Position).ToArray();
        foreach (var (position, genotype) in snps)
        {
            if (genotype > 2)
                throw new ArgumentException(
                    $"Genotype {genotype} at position {position}: a diploid biallelic genotype is 0, 1 or 2 (negative = missing).",
                    nameof(genotypes));
        }
        return snps;
    }

    #endregion
}
