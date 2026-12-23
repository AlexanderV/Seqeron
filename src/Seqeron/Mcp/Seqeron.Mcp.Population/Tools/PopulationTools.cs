using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Population;

namespace Seqeron.Mcp.Population.Tools;

/// <summary>
/// MCP tools for population genetics operations.
/// </summary>
[McpServerToolType]
public class PopulationTools
{
    // Utility holder for static MCP tools; never instantiated (S1118).
    private PopulationTools() { }

    #region PopulationGeneticsAnalyzer

    // JSON has no NaN / Infinity: an undefined (NaN) or overflowing statistic is returned as null.
    private static double? NullIfNotFinite(double value) => double.IsFinite(value) ? value : null;

    // -------- Allele Frequency --------

    [McpServerTool(Name = "allele_frequencies", Title = "Population — Allele Frequencies", ReadOnly = true)]
    [Description("Calculate major and minor allele frequencies from diploid genotype counts (homozygous-major, heterozygous, homozygous-minor). Both are null when all counts are zero.")]
    public static AlleleFrequenciesResult AlleleFrequencies(
        [Description("Count of homozygous-major genotypes (AA).")] int homozygousMajor,
        [Description("Count of heterozygous genotypes (Aa).")] int heterozygous,
        [Description("Count of homozygous-minor genotypes (aa).")] int homozygousMinor)
    {
        if (homozygousMajor < 0)
            throw new ArgumentException("Genotype count cannot be negative.", nameof(homozygousMajor));
        if (heterozygous < 0)
            throw new ArgumentException("Genotype count cannot be negative.", nameof(heterozygous));
        if (homozygousMinor < 0)
            throw new ArgumentException("Genotype count cannot be negative.", nameof(homozygousMinor));

        var (major, minor) = PopulationGeneticsAnalyzer.CalculateAlleleFrequencies(
            homozygousMajor, heterozygous, homozygousMinor);
        return new AlleleFrequenciesResult(NullIfNotFinite(major), NullIfNotFinite(minor));
    }

    [McpServerTool(Name = "minor_allele_frequency", Title = "Population — Minor Allele Frequency", ReadOnly = true)]
    [Description("Compute minor allele frequency (MAF) from a vector of diploid genotypes encoded as 0 (hom-ref), 1 (het), or 2 (hom-alt); a negative value is a missing call and is excluded. Null when no genotype is called.")]
    public static MinorAlleleFrequencyResult MinorAlleleFrequency(
        [Description("Genotype vector with values in {0,1,2}; negative = missing.")] int[] genotypes)
    {
        var maf = PopulationGeneticsAnalyzer.CalculateMAF(genotypes);
        return new MinorAlleleFrequencyResult(NullIfNotFinite(maf));
    }

    [McpServerTool(Name = "filter_variants_by_maf", Title = "Population — Filter Variants by MAF", ReadOnly = true)]
    [Description("Filter variants whose minor allele frequency lies within [minMAF, maxMAF].")]
    public static FilterVariantsByMafResult FilterVariantsByMaf(
        [Description("Variants to filter.")] VariantItem[] variants,
        [Description("Inclusive lower bound on MAF (default 0.01).")] double minMAF = 0.01,
        [Description("Inclusive upper bound on MAF (default 0.5).")] double maxMAF = 0.5)
    {
        var source = variants.Select(v => new PopulationGeneticsAnalyzer.Variant(
            v.Id, v.Chromosome, v.Position, v.ReferenceAllele, v.AlternateAllele,
            v.AlleleFrequency, v.SampleCount));

        var filtered = PopulationGeneticsAnalyzer
            .FilterByMAF(source, minMAF, maxMAF)
            .Select(v => new VariantItem(
                v.Id, v.Chromosome, v.Position, v.ReferenceAllele, v.AlternateAllele,
                v.AlleleFrequency, v.SampleCount))
            .ToList();

        return new FilterVariantsByMafResult(filtered);
    }

    [McpServerTool(Name = "multiallelic_allele_frequencies", Title = "Population — Multi-allelic Allele Frequencies", ReadOnly = true)]
    [Description("Frequency of every allele at one locus (any number of alleles, any ploidy) from per-individual genotype calls, as scikit-allel count_alleles().to_frequencies(). A call lists the allele indices an individual carries (0 = reference, 1.. = alternates, as VCF GT); a negative index is a missing allele and is excluded. Element i is the frequency of allele i, up to the highest observed index; empty when no allele is called.")]
    public static MultiallelicAlleleFrequenciesResult MultiallelicAlleleFrequencies(
        [Description("One genotype call per individual, e.g. [[0,1],[2,2],[-1,0]]; allele indices up to 100000, negative = missing.")] int[][] genotypeCalls)
    {
        CheckAlleleIndices(genotypeCalls);
        return new MultiallelicAlleleFrequenciesResult(
            PopulationGeneticsAnalyzer.CalculateAlleleFrequencies(genotypeCalls));
    }

    [McpServerTool(Name = "multiallelic_minor_allele_frequency", Title = "Population — Multi-allelic Minor Allele Frequency", ReadOnly = true)]
    [Description("Minor allele frequency of a multi-allelic locus from per-individual genotype calls (see multiallelic_allele_frequencies): the second most common allele (default) or all non-major alleles (PLINK 2 'nonmajor'). 0 for a monomorphic locus; null when no allele is called.")]
    public static MinorAlleleFrequencyResult MultiallelicMinorAlleleFrequency(
        [Description("One genotype call per individual; allele indices up to 100000, negative = missing.")] int[][] genotypeCalls,
        [Description("second_most_common (default) or non_major; case-insensitive.")] string? definition = "second_most_common")
    {
        var kind = NormalizeOption(definition) switch
        {
            "" or "secondmostcommon" => PopulationGeneticsAnalyzer.MinorAlleleDefinition.SecondMostCommon,
            "nonmajor" => PopulationGeneticsAnalyzer.MinorAlleleDefinition.NonMajor,
            _ => throw new ArgumentException($"Unknown definition '{definition}': expected second_most_common or non_major.", nameof(definition)),
        };
        CheckAlleleIndices(genotypeCalls);
        return new MinorAlleleFrequencyResult(
            NullIfNotFinite(PopulationGeneticsAnalyzer.CalculateMultiallelicMAF(genotypeCalls, kind)));
    }

    // Bounds the size of the frequency vector of one server call.
    private static void CheckAlleleIndices(int[][] genotypeCalls)
    {
        ArgumentNullException.ThrowIfNull(genotypeCalls);
        if (genotypeCalls.Any(call => call is not null && call.Any(allele => allele > 100_000)))
            throw new ArgumentException("Allele indices are limited to 100000.", nameof(genotypeCalls));
    }

    [McpServerTool(Name = "observed_heterozygosity", Title = "Population — Observed Heterozygosity", ReadOnly = true)]
    [Description("Observed heterozygosity of one locus: the fraction of genotyped individuals carrying at least two different alleles (scikit-allel heterozygosity_observed). A call that is empty or has a negative (missing) allele is excluded; null when no individual is genotyped.")]
    public static ObservedHeterozygosityResult ObservedHeterozygosity(
        [Description("One genotype call per individual: the allele indices it carries, e.g. [[0,1],[1,1]].")] int[][] genotypeCalls)
    {
        return new ObservedHeterozygosityResult(
            NullIfNotFinite(PopulationGeneticsAnalyzer.CalculateObservedHeterozygosity(genotypeCalls)));
    }

    // -------- Diversity Statistics --------

    [McpServerTool(Name = "nucleotide_diversity", Title = "Population — Nucleotide Diversity (π)", ReadOnly = true)]
    [Description("Compute nucleotide diversity π — average pairwise differences per analysed site of an aligned set of equal-length sequences. Only A/C/G/T (U = T, case-insensitive) and digit allele codes are data; a column with a gap, N or ambiguity code in any sequence is excluded (complete deletion). Null when fewer than 2 sequences or no complete column. missingData=available_case instead keeps every column: differing pairs / compared pairs summed over sites (pixy, Korunes & Samuk 2021).")]
    public static NucleotideDiversityResult NucleotideDiversity(
        [Description("Aligned sequences of equal length.")] string[] sequences,
        [Description("Missing data: complete_deletion (default) or available_case.")] string? missingData = "complete_deletion")
    {
        var seqs = sequences.Select(s => (IReadOnlyList<char>)s.ToCharArray()).ToList();
        var pi = PopulationGeneticsAnalyzer.CalculateNucleotideDiversity(seqs, ParseMissingData(missingData));
        return new NucleotideDiversityResult(NullIfNotFinite(pi));
    }

    [McpServerTool(Name = "wattersons_theta", Title = "Population — Watterson's θ", ReadOnly = true)]
    [Description("Compute Watterson's θ per site, S / (a₁·L), from segregating site count, sample size and analysed length. Null when n < 2 or L = 0.")]
    public static WattersonsThetaResult WattersonsTheta(
        [Description("Number of segregating (polymorphic) sites S.")] int segregatingSites,
        [Description("Sample size n (number of sequences).")] int sampleSize,
        [Description("Length of analysed sequence in nucleotides.")] int sequenceLength)
    {
        var theta = PopulationGeneticsAnalyzer.CalculateWattersonTheta(
            segregatingSites, sampleSize, sequenceLength);
        return new WattersonsThetaResult(NullIfNotFinite(theta));
    }

    [McpServerTool(Name = "tajimas_d", Title = "Population — Tajima's D", ReadOnly = true)]
    [Description("Compute Tajima's D (Tajima 1989) and its normal and beta-distribution P-values from average pairwise differences k̂, segregating sites S and sample size n. Null when S = 0 or n < 4 (variance is zero), or when a value exceeds the double range.")]
    public static TajimasDResult TajimasD(
        [Description("k̂ — average number of pairwise differences between sequences (NOT per-site).")] double averagePairwiseDifferences,
        [Description("Number of segregating sites S.")] int segregatingSites,
        [Description("Sample size n.")] int sampleSize)
    {
        var test = PopulationGeneticsAnalyzer.TestTajimasD(
            averagePairwiseDifferences, segregatingSites, sampleSize);
        return new TajimasDResult(NullIfNotFinite(test.D), NullIfNotFinite(test.PValueNormal), NullIfNotFinite(test.PValueBeta));
    }

    [McpServerTool(Name = "diversity_statistics", Title = "Population — Diversity Statistics", ReadOnly = true)]
    [Description("Compute π, Watterson's θ, Tajima's D, segregating sites and expected heterozygosity (biased and unbiased) from aligned sequences. Only A/C/G/T (U = T, case-insensitive) and digit allele codes are data; a column with a gap, N or ambiguity code in any sequence is excluded (complete deletion). Undefined statistics are null; observed heterozygosity is always null (haploid sequences). missingData=available_case instead keeps every column with its observed alleles: pi as pixy (Korunes & Samuk 2021), Watterson's theta and Tajima's D as Bailey, Stevison & Samuk (2025).")]
    public static DiversityStatisticsResult DiversityStatistics(
        [Description("Aligned sequences of equal length.")] string[] sequences,
        [Description("Missing data: complete_deletion (default) or available_case.")] string? missingData = "complete_deletion")
    {
        var handling = ParseMissingData(missingData);
        var seqs = sequences.Select(s => (IReadOnlyList<char>)s.ToCharArray()).ToList();
        var s = PopulationGeneticsAnalyzer.CalculateDiversityStatistics(seqs, handling);
        return new DiversityStatisticsResult(
            NucleotideDiversity: NullIfNotFinite(s.NucleotideDiversity),
            WattersonTheta: NullIfNotFinite(s.WattersonTheta),
            TajimasD: NullIfNotFinite(s.TajimasD),
            SegregatingSites: s.SegregratingSites,
            SampleSize: s.SampleSize,
            HeterozygosityObserved: NullIfNotFinite(s.HeterozygosityObserved),
            HeterozygosityExpected: NullIfNotFinite(s.HeterozygosityExpected),
            HeterozygosityExpectedUnbiased: NullIfNotFinite(s.HeterozygosityExpectedUnbiased),
            AnalyzedSites: s.AnalyzedSites,
            MissingData: handling == PopulationGeneticsAnalyzer.MissingDataHandling.AvailableCase
                ? "available_case" : "complete_deletion",
            SumOfPairwiseDifferences: s.SumOfPairwiseDifferences,
            MutationCount: s.MutationCount,
            DifferingComparisons: s.DifferingComparisons,
            TotalComparisons: s.TotalComparisons,
            MissingComparisons: s.MissingComparisons);
    }

    private static PopulationGeneticsAnalyzer.MissingDataHandling ParseMissingData(string? missingData) => NormalizeOption(missingData) switch
    {
        "" or "completedeletion" => PopulationGeneticsAnalyzer.MissingDataHandling.CompleteDeletion,
        "availablecase" => PopulationGeneticsAnalyzer.MissingDataHandling.AvailableCase,
        _ => throw new ArgumentException($"Unknown missingData '{missingData}': expected complete_deletion or available_case.", nameof(missingData)),
    };

    // -------- Hardy-Weinberg --------

    [McpServerTool(Name = "hardy_weinberg_test", Title = "Population — Hardy-Weinberg Test", ReadOnly = true)]
    [Description("Test Hardy-Weinberg equilibrium for a biallelic variant from observed AA/Aa/aa counts: chi-square goodness-of-fit (1 df, default) or the exact test of Wigginton et al. (2005), optionally mid-p, as PLINK --hardy.")]
    public static HardyWeinbergTestResult HardyWeinbergTest(
        [Description("Variant identifier.")] string variantId,
        [Description("Observed homozygous-major (AA) count.")] int observedHomozygousMajor,
        [Description("Observed heterozygous (Aa) count.")] int observedHeterozygous,
        [Description("Observed homozygous-minor (aa) count.")] int observedHomozygousMinor,
        [Description("Significance level α (default 0.05).")] double significanceLevel = 0.05,
        [Description("P-value method: chisquare (default), exact or midp. chiSquare is reported for every method.")] string method = "chisquare")
    {
        var hweMethod = ParseHardyWeinbergMethod(method, PopulationGeneticsAnalyzer.HardyWeinbergMethod.ChiSquare);

        var r = PopulationGeneticsAnalyzer.TestHardyWeinberg(
            variantId, observedHomozygousMajor, observedHeterozygous, observedHomozygousMinor,
            significanceLevel, hweMethod);
        return new HardyWeinbergTestResult(
            r.VariantId, r.ObservedAA, r.ObservedAa, r.Observedaa,
            r.ExpectedAA, r.ExpectedAa, r.Expectedaa,
            r.ChiSquare, r.PValue, r.InEquilibrium);
    }

    [McpServerTool(Name = "hardy_weinberg_x_test", Title = "Population — Hardy-Weinberg Test (X chromosome)", ReadOnly = true)]
    [Description("Test Hardy-Weinberg equilibrium of a biallelic X-chromosomal marker from male hemizygote counts (A, B) and female genotype counts (AA, AB, BB): exact test of Graffelman & Weir (2016) (default, or mid-p), or the chi-square test (2 df). The null hypothesis includes equal allele frequencies in males and females.")]
    public static HardyWeinbergXTestResult HardyWeinbergXTest(
        [Description("Variant identifier.")] string variantId,
        [Description("Number of males carrying allele A.")] int maleA,
        [Description("Number of males carrying allele B.")] int maleB,
        [Description("Number of AA females.")] int femaleAA,
        [Description("Number of heterozygous (AB) females.")] int femaleAB,
        [Description("Number of BB females.")] int femaleBB,
        [Description("Significance level α (default 0.05).")] double significanceLevel = 0.05,
        [Description("P-value method: exact (default), midp or chisquare.")] string method = "exact")
    {
        var r = PopulationGeneticsAnalyzer.TestHardyWeinbergXLinked(
            variantId, maleA, maleB, femaleAA, femaleAB, femaleBB, significanceLevel,
            ParseHardyWeinbergMethod(method, PopulationGeneticsAnalyzer.HardyWeinbergMethod.Exact));
        return new HardyWeinbergXTestResult(
            r.VariantId, r.MaleA, r.MaleB, r.FemaleAA, r.FemaleAB, r.FemaleBB,
            r.ExpectedMaleA, r.ExpectedMaleB, r.ExpectedFemaleAA, r.ExpectedFemaleAB, r.ExpectedFemaleBB,
            NullIfNotFinite(r.MaleAlleleFrequency), NullIfNotFinite(r.FemaleAlleleFrequency),
            r.ChiSquare, r.PValue, r.InEquilibrium);
    }

    [McpServerTool(Name = "hardy_weinberg_multiallelic_test", Title = "Population — Hardy-Weinberg Test (multi-allelic)", ReadOnly = true)]
    [Description("Exact Hardy-Weinberg test for a marker with any number of alleles, from lower-triangular genotype counts: full enumeration (Louis & Dempster 1987, default) or Monte Carlo permutation (Guo & Thompson 1992). With male allele counts the marker is X-chromosomal (Graffelman & Weir). Work is bounded: exact fails beyond maxTables tables or 2e9 enumeration steps; Monte Carlo needs permutations x (2N + alleles) <= 1e9 (default permutations: up to about 5000 individuals).")]
    public static HardyWeinbergMultiallelicTestResult HardyWeinbergMultiallelicTest(
        [Description("Variant identifier.")] string variantId,
        [Description("Lower-triangular genotype counts; row i holds genotypes {j, i}, j = 0..i: [[AA], [AB, BB], [AC, BC, CC]]. Female genotypes for an X marker.")] int[][] genotypeCounts,
        [Description("X-chromosomal markers only: males carrying each allele.")] int[]? maleAlleleCounts = null,
        [Description("Significance level α (default 0.05).")] double significanceLevel = 0.05,
        [Description("exact (default) or montecarlo.")] string? method = "exact",
        [Description("Monte Carlo replicates (default 100000, at most 10000000; permutations x (2N + alleles) at most 1000000000).")] int permutations = 100_000,
        [Description("Monte Carlo seed (default 1).")] int seed = 1,
        [Description("Largest number of tables the exact test may enumerate (default 20000000, at most 200000000).")] long maxTables = 20_000_000)
    {
        var hweMethod = NormalizeOption(method) switch
        {
            "" or "exact" => PopulationGeneticsAnalyzer.MultiallelicHweMethod.Exact,
            "montecarlo" => PopulationGeneticsAnalyzer.MultiallelicHweMethod.MonteCarlo,
            _ => throw new ArgumentException($"Unknown method '{method}': expected exact or montecarlo.", nameof(method)),
        };
        // Bounds on the work of one server call.
        if (permutations > 10_000_000)
            throw new ArgumentException("permutations is limited to 10000000.", nameof(permutations));
        if (maxTables > PopulationGeneticsAnalyzer.MaxMultiallelicExactTables)
            throw new ArgumentException(
                $"maxTables is limited to {PopulationGeneticsAnalyzer.MaxMultiallelicExactTables}.", nameof(maxTables));

        PopulationGeneticsAnalyzer.MultiallelicHardyWeinbergResult r;
        try
        {
            r = PopulationGeneticsAnalyzer.TestHardyWeinbergMultiallelic(
                variantId, genotypeCounts, maleAlleleCounts, significanceLevel, hweMethod, permutations, seed, maxTables);
        }
        catch (InvalidOperationException e)
        {
            // Reported as an input error so that the message reaches the client.
            throw new ArgumentException(e.Message, nameof(maxTables), e);
        }

        return new HardyWeinbergMultiallelicTestResult(
            r.VariantId, r.AlleleCounts, r.Females, r.Males, r.SampleProbability, r.PValue, r.MidPValue,
            r.ChiSquare, r.DegreesOfFreedom, r.ChiSquarePValue,
            r.Method == PopulationGeneticsAnalyzer.MultiallelicHweMethod.Exact ? "exact" : "montecarlo",
            r.Evaluations, r.StandardError, r.InEquilibrium);
    }

    private static PopulationGeneticsAnalyzer.HardyWeinbergMethod ParseHardyWeinbergMethod(
        string? method, PopulationGeneticsAnalyzer.HardyWeinbergMethod whenEmpty) =>
        (method ?? string.Empty).Trim().ToLowerInvariant() switch
        {
            "" => whenEmpty,
            "chisquare" => PopulationGeneticsAnalyzer.HardyWeinbergMethod.ChiSquare,
            "exact" => PopulationGeneticsAnalyzer.HardyWeinbergMethod.Exact,
            "midp" => PopulationGeneticsAnalyzer.HardyWeinbergMethod.ExactMidP,
            _ => throw new ArgumentException($"Unknown method '{method}': expected chisquare, exact or midp.", nameof(method)),
        };

    // -------- F-statistics --------

    [McpServerTool(Name = "fst", Title = "Population — Fst", ReadOnly = true)]
    [Description("Compute Fst between two populations from per-variant allele frequencies and numbers of diploid individuals: Wright's variance ratio (default, plug-in) or the sample-size-corrected Hudson estimator (Bhatia et al. 2013); ratio of sums over loci. null when undefined (no variation).")]
    public static FstResult Fst(
        [Description("Per-variant {alleleFreq, sampleSize} for population 1.")] AlleleItem[] population1,
        [Description("Per-variant {alleleFreq, sampleSize} for population 2.")] AlleleItem[] population2,
        [Description("Estimator: wright (default) or hudson; case-insensitive.")] string? estimator = "wright")
    {
        var p1 = population1.Select(a => (a.AlleleFreq, a.SampleSize));
        var p2 = population2.Select(a => (a.AlleleFreq, a.SampleSize));
        var fst = PopulationGeneticsAnalyzer.CalculateFst(p1, p2, ParseFstEstimator(estimator));
        return new FstResult(NullIfNotFinite(fst));
    }

    [McpServerTool(Name = "pairwise_fst", Title = "Population — Pairwise Fst Matrix", ReadOnly = true)]
    [Description("Compute pairwise Fst (wright or hudson, see the fst tool) for a set of populations; returns the population id list and the symmetric Fst matrix (diagonal 0; null when undefined).")]
    public static PairwiseFstResult PairwiseFst(
        [Description("Populations with their per-variant allele frequencies.")] PopulationItem[] populations,
        [Description("Estimator: wright (default) or hudson; case-insensitive.")] string? estimator = "wright")
    {
        var input = populations.Select(p =>
            (p.PopulationId,
             (IReadOnlyList<(double AlleleFreq, int SampleSize)>)p.Variants
                 .Select(v => (v.AlleleFreq, v.SampleSize))
                 .ToList()));

        var matrix = PopulationGeneticsAnalyzer.CalculatePairwiseFst(input, ParseFstEstimator(estimator));

        int n = populations.Length;
        var rows = new List<IReadOnlyList<double?>>(n);
        for (int i = 0; i < n; i++)
        {
            var row = new double?[n];
            for (int j = 0; j < n; j++)
                row[j] = NullIfNotFinite(matrix[i, j]);
            rows.Add(row);
        }

        var ids = populations.Select(p => p.PopulationId).ToList();
        return new PairwiseFstResult(ids, rows);
    }

    [McpServerTool(Name = "f_statistics", Title = "Population — F-statistics (Fis, Fit, Fst)", ReadOnly = true)]
    [Description("Compute F-statistics (Fis, Fit, Fst) between two populations from per-variant heterozygote counts, diploid sample sizes and allele frequencies: Wright's heterozygosity ratios (default, plug-in) or the Weir & Cockerham (1984) estimators. Heterozygote counts must be possible for the frequency (integer genotype counts with |c/2n - p| <= 0.0005; none at p = 0 or 1). null when undefined (no variation).")]
    public static FStatisticsResult FStatistics(
        [Description("Population 1 name.")] string pop1Name,
        [Description("Population 2 name.")] string pop2Name,
        [Description("Per-variant data: observed heterozygote counts and sample sizes for each population, plus allele frequencies.")] VariantDataItem[] variantData,
        [Description("Estimator: wright (default) or weir_cockerham; case-insensitive.")] string? estimator = "wright")
    {
        var fEstimator = NormalizeOption(estimator) switch
        {
            "" or "wright" => PopulationGeneticsAnalyzer.FStatisticsEstimator.Wright,
            "weircockerham" => PopulationGeneticsAnalyzer.FStatisticsEstimator.WeirCockerham,
            _ => throw new ArgumentException($"Unknown estimator '{estimator}': expected wright or weir_cockerham.", nameof(estimator)),
        };
        var data = variantData.Select(v =>
            (v.HetObs1, v.N1, v.HetObs2, v.N2, v.AlleleFreq1, v.AlleleFreq2));
        var r = PopulationGeneticsAnalyzer.CalculateFStatistics(pop1Name, pop2Name, data, fEstimator);
        return new FStatisticsResult(NullIfNotFinite(r.Fst), NullIfNotFinite(r.Fis), NullIfNotFinite(r.Fit), r.Population1, r.Population2);
    }

    [McpServerTool(Name = "weir_cockerham_fst", Title = "Population — Weir & Cockerham F-statistics (any number of populations, multi-allelic)", ReadOnly = true)]
    [Description("Weir & Cockerham (1984) estimators theta (Fst), F (Fit) and f (Fis) from diploid genotypes of two or more populations at loci with any number of alleles: variance components a, b, c per allele, summed over alleles and loci (hierfstat wc, scikit-allel weir_cockerham_fst). With haploid=true the genotypes are single alleles [allele] and only a, b and theta exist (hierfstat wc diploid=FALSE; c, Fit, Fis null). A genotype is [allele1, allele2]; a negative allele is missing and leaves the individual out of that locus. Loci with fewer than two populations or mean sample size <= 1 are skipped; null when undefined.")]
    public static WeirCockerhamFstResult WeirCockerhamFst(
        [Description("Loci; each has a population list with the genotypes of that population: [allele1, allele2], or [allele] when haploid (alleles are non-negative integers, negative = missing).")] GenotypeLocusItem[] loci,
        [Description("Haploid data: one allele per individual (default false).")] bool haploid = false)
    {
        var r = haploid
            ? PopulationGeneticsAnalyzer.CalculateWeirCockerhamHaploid(ToHaploidLocusGenotypes(loci))
            : PopulationGeneticsAnalyzer.CalculateWeirCockerham(ToLocusGenotypes(loci));
        var items = r.Loci.Select(l => new WeirCockerhamLocusItem(
            l.LocusIndex, loci[l.LocusIndex].LocusId, l.Analysed, l.PopulationsWithData, l.IndividualsGenotyped,
            NullIfNotFinite(l.MeanSampleSize), NullIfNotFinite(l.Fst), NullIfNotFinite(l.Fit), NullIfNotFinite(l.Fis),
            NullIfNotFinite(l.A), NullIfNotFinite(l.B), NullIfNotFinite(l.C),
            l.Alleles.Select(a => new WeirCockerhamAlleleItem(a.Allele, NullIfNotFinite(a.A), NullIfNotFinite(a.B), NullIfNotFinite(a.C))).ToList()))
            .ToList();
        return new WeirCockerhamFstResult(
            NullIfNotFinite(r.Fst), NullIfNotFinite(r.Fit), NullIfNotFinite(r.Fis),
            NullIfNotFinite(r.A), NullIfNotFinite(r.B), NullIfNotFinite(r.C), r.LociAnalysed, items);
    }

    [McpServerTool(Name = "nei_gst", Title = "Population — Nei & Chesser gene diversities and Gst", ReadOnly = true)]
    [Description("Gene diversities Ho, Hs, Ht, Dst and Nei's Gst = (Ht - Hs)/Ht for two or more populations and multi-allelic loci, with Hedrick's standardized G'st and Jost's D from the same Hs, Ht. estimator 'neichesser' (default): Nei & Chesser (1983) with observed heterozygosity (hierfstat basic.stats); 'allelesampling': 2n-gamete form without Ho (R package mmod Gst_Nei, Gst_Hedrick, D_Jost). With haploid=true the genotypes are single alleles [allele] and Ho, Fis are null (hierfstat basic.stats diploid=FALSE; neichesser only). Overall values use the means over loci. null when undefined.")]
    public static NeiGstResultItem NeiGst(
        [Description("Loci; each has a population list with the genotypes of that population: [allele1, allele2], or [allele] when haploid (negative allele = missing).")] GenotypeLocusItem[] loci,
        [Description("Estimator: neichesser (default) or allelesampling; case-insensitive.")] string? estimator = "neichesser",
        [Description("Haploid data: one allele per individual (default false).")] bool haploid = false)
    {
        var kind = NormalizeOption(estimator) switch
        {
            "" or "neichesser" or "neichesser1983" => PopulationGeneticsAnalyzer.GeneDiversityEstimator.NeiChesser1983,
            "allelesampling" or "mmod" => PopulationGeneticsAnalyzer.GeneDiversityEstimator.AlleleSampling,
            _ => throw new ArgumentException($"Unknown estimator '{estimator}': expected neichesser or allelesampling.", nameof(estimator)),
        };

        if (haploid && kind != PopulationGeneticsAnalyzer.GeneDiversityEstimator.NeiChesser1983)
            throw new ArgumentException("Haploid data use the neichesser estimator (hierfstat); mmod's form assumes diploids.", nameof(estimator));
        var r = haploid
            ? PopulationGeneticsAnalyzer.CalculateNeiGstHaploid(ToHaploidLocusGenotypes(loci))
            : PopulationGeneticsAnalyzer.CalculateNeiGst(ToLocusGenotypes(loci), kind);
        return new NeiGstResultItem(
            kind == PopulationGeneticsAnalyzer.GeneDiversityEstimator.NeiChesser1983 ? "neichesser" : "allelesampling",
            r.Populations, r.LociAnalysed, ToItem(r.Overall),
            r.Loci.Select((l, i) => new GeneDiversityLocusItem(i, loci[i].LocusId, ToItem(l))).ToList());
    }

    private static GeneDiversityItem ToItem(PopulationGeneticsAnalyzer.GeneDiversityStatistics s) => new(
        NullIfNotFinite(s.Ho), NullIfNotFinite(s.Hs), NullIfNotFinite(s.Ht), NullIfNotFinite(s.Dst),
        NullIfNotFinite(s.Dstp), NullIfNotFinite(s.Htp), NullIfNotFinite(s.Gst), NullIfNotFinite(s.GstPrime),
        NullIfNotFinite(s.GstHedrick), NullIfNotFinite(s.DJost), NullIfNotFinite(s.Fis));

    private static IReadOnlyList<IReadOnlyList<IReadOnlyList<(int Allele1, int Allele2)>>> ToLocusGenotypes(GenotypeLocusItem[] loci)
    {
        ArgumentNullException.ThrowIfNull(loci);
        return loci.Select(locus =>
        {
            if (locus?.Populations is null)
                throw new ArgumentException("Every locus needs a populations list.");
            return (IReadOnlyList<IReadOnlyList<(int, int)>>)locus.Populations.Select(pop =>
            {
                if (pop?.Genotypes is null)
                    throw new ArgumentException("Every population needs a genotypes list.");
                return (IReadOnlyList<(int, int)>)pop.Genotypes.Select(g =>
                {
                    if (g is null || g.Length != 2)
                        throw new ArgumentException("A diploid genotype has exactly two alleles: [allele1, allele2].");
                    return (g[0], g[1]);
                }).ToList();
            }).ToList();
        }).ToList();
    }

    private static IReadOnlyList<IReadOnlyList<IReadOnlyList<int>>> ToHaploidLocusGenotypes(GenotypeLocusItem[] loci)
    {
        ArgumentNullException.ThrowIfNull(loci);
        return loci.Select(locus =>
        {
            if (locus?.Populations is null)
                throw new ArgumentException("Every locus needs a populations list.");
            return (IReadOnlyList<IReadOnlyList<int>>)locus.Populations.Select(pop =>
            {
                if (pop?.Genotypes is null)
                    throw new ArgumentException("Every population needs a genotypes list.");
                return (IReadOnlyList<int>)pop.Genotypes.Select(g =>
                {
                    if (g is null || g.Length != 1)
                        throw new ArgumentException("A haploid genotype has exactly one allele: [allele].");
                    return g[0];
                }).ToList();
            }).ToList();
        }).ToList();
    }

    // Option strings are matched ignoring case, surrounding blanks, '-' and '_'; null means the default.
    private static string NormalizeOption(string? value) =>
        (value ?? string.Empty).Trim().ToLowerInvariant().Replace("-", "").Replace("_", "");

    private static PopulationGeneticsAnalyzer.FstEstimator ParseFstEstimator(string? estimator) => NormalizeOption(estimator) switch
    {
        "" or "wright" => PopulationGeneticsAnalyzer.FstEstimator.Wright,
        "hudson" => PopulationGeneticsAnalyzer.FstEstimator.Hudson,
        _ => throw new ArgumentException($"Unknown estimator '{estimator}': expected wright or hudson.", nameof(estimator)),
    };

    // -------- Linkage Disequilibrium --------

    [McpServerTool(Name = "linkage_disequilibrium", Title = "Population — Linkage Disequilibrium", ReadOnly = true)]
    [Description("Pairwise linkage disequilibrium from unphased diploid genotypes (0/1/2, negative = missing). D, |D'| and haplotypeRSquared use maximum-likelihood haplotype frequencies; rSquared is the squared allele-count correlation (PLINK --r2). Undefined values (monomorphic variant, no data) are null.")]
    public static LinkageDisequilibriumResult LinkageDisequilibrium(
        [Description("Variant 1 identifier.")] string variant1Id,
        [Description("Variant 2 identifier.")] string variant2Id,
        [Description("Per-individual genotype pairs at the two variants (0/1/2, negative = missing).")] GenotypePairItem[] genotypes,
        [Description("Genomic distance between variants (e.g., bp).")] int distance)
    {
        var pairs = genotypes.Select(g => (g.Geno1, g.Geno2));
        var ld = PopulationGeneticsAnalyzer.CalculateLD(variant1Id, variant2Id, pairs, distance);
        return new LinkageDisequilibriumResult(
            ld.Variant1, ld.Variant2, NullIfNotFinite(ld.DPrime), NullIfNotFinite(ld.RSquared), ld.Distance,
            NullIfNotFinite(ld.D), NullIfNotFinite(ld.HaplotypeRSquared));
    }

    [McpServerTool(Name = "haplotype_blocks", Title = "Population — Haplotype Blocks", ReadOnly = true)]
    [Description("Haplotype blocks by the D' confidence-interval definition of Gabriel et al. (2002), as in Haploview and PLINK --blocks, with EM haplotype frequencies per block. Variants of one chromosome; founders only and hemizygous chromosome-X males on request.")]
    public static HaplotypeBlocksResult HaplotypeBlocks(
        [Description("Variants with positions and per-individual genotypes (0/1/2, negative = missing).")] VariantGenotypesItem[] variants,
        [Description("Ignore variants with a smaller minor allele frequency (default 0.05).")] double minMaf = 0.05,
        [Description("Lower D' confidence bound for strong LD (default 0.70).")] double strongLowCi = 0.70,
        [Description("Upper D' confidence bound for strong LD (default 0.98).")] double strongHighCi = 0.98,
        [Description("Upper D' confidence bound below which a pair shows recombination (default 0.90).")] double recombinationHighCi = 0.90,
        [Description("Strong-LD share of informative pairs that must be exceeded (default 0.95).")] double informativeFraction = 0.95,
        [Description("Maximum block span in bp (default 200000).")] int maxSpan = 200_000,
        [Description("Limit 2-variant blocks to 20 kb and 3-variant blocks to 30 kb (default true).")] bool limitSmallBlockSpan = true,
        [Description("Haplotypes of a block with a smaller estimated frequency are not reported (default 0.01).")] double minHaplotypeFrequency = 0.01,
        [Description("Per individual: true when it is a founder; only founders are used, as PLINK and Haploview do (default: all).")] bool[]? founders = null,
        [Description("The variants are on non-pseudoautosomal chromosome X: males are hemizygous, male heterozygotes count as missing (default false).")] bool chromosomeX = false,
        [Description("Per individual: true for males; required with chromosomeX.")] bool[]? males = null)
    {
        var input = variants.Select(v => (v.VariantId, v.Position, (IReadOnlyList<int>)v.Genotypes.ToArray()));
        var options = new PopulationGeneticsAnalyzer.HaplotypeBlockOptions
        {
            MinMaf = minMaf,
            StrongLowCi = strongLowCi,
            StrongHighCi = strongHighCi,
            RecombinationHighCi = recombinationHighCi,
            InformativeFraction = informativeFraction,
            MaxSpan = maxSpan,
            LimitSmallBlockSpan = limitSmallBlockSpan,
            MinHaplotypeFrequency = minHaplotypeFrequency,
            Founders = founders,
            ChromosomeX = chromosomeX,
            Males = males,
        };
        var blocks = PopulationGeneticsAnalyzer
            .FindHaplotypeBlocks(input, options)
            .Select(b => new HaplotypeBlockItem(
                b.Start,
                b.End,
                b.Variants.ToList(),
                b.Haplotypes.Select(h => new HaplotypeFrequencyItem(h.Haplotype, h.Frequency)).ToList()))
            .ToList();
        return new HaplotypeBlocksResult(blocks);
    }

    // -------- Selection --------

    [McpServerTool(Name = "integrated_haplotype_score", Title = "Population — Integrated Haplotype Score (iHS)", ReadOnly = true)]
    [Description("Compute integrated haplotype score iHS = ln(iHH₁ / iHH₀) (derived over ancestral; selscan / scikit-allel sign) by trapezoidal integration of precomputed EHH curves over genomic positions. Null when an integrated area is zero; invalid curves are an error.")]
    public static IhsResult IntegratedHaplotypeScore(
        [Description("EHH values for the ancestral (0) allele, aligned with positions.")] double[] ehh0,
        [Description("EHH values for the derived (1) allele, aligned with positions.")] double[] ehh1,
        [Description("Genomic positions corresponding to ehh0/ehh1 entries.")] int[] positions)
    {
        var ihs = PopulationGeneticsAnalyzer.CalculateIHS(ehh0, ehh1, positions);
        return new IhsResult(NullIfNotFinite(ihs));
    }

    [McpServerTool(Name = "ihs_from_haplotypes", Title = "Population — iHS from phased haplotypes", ReadOnly = true)]
    [Description("Unstandardized iHS = ln(iHH_ancestral / iHH_derived) (Voight et al. 2006 sign) at a focal SNP from phased haplotype strings (one allele per marker, '0' ancestral, '1' derived at the core). EHH is integrated by the trapezoid rule up to minEhh, with Voight's edge, gap and MAF rules (scikit-allel ihs, rehh). Missing alleles ('.' and '?' by default) follow missingAlleleHandling: assume_shared (scikit-allel: pairs keep sharing across a missing allele, default) or exclude_chromosome (rehh: the chromosome leaves its haplotype group). Values are null when undefined. Optional isAccessible (scikit-allel is_accessible) makes marker distances the accessible fraction of each gap.")]
    public static HaplotypeIhsResult IhsFromHaplotypes(
        [Description("Phased haplotypes, one string per chromosome; equal length, one character per marker.")] string[] haplotypes,
        [Description("Marker positions (strictly increasing), one per character.")] int[] positions,
        [Description("Index of the focal SNP.")] int coreIndex,
        [Description("Stop where EHH reaches this value (default 0.05).")] double minEhh = 0.05,
        [Description("Integrate to the chromosome edge when EHH has not decayed (default false: null).")] bool includeEdges = false,
        [Description("The iHS is null unless the minor allele frequency exceeds this (default 0.05).")] double minMaf = 0.05,
        [Description("Gaps wider than this are rescaled (default 20000); null disables.")] double? gapScale = 20000,
        [Description("Null result when a gap wider than this is crossed (default 200000); null disables.")] double? maxGap = 200000,
        [Description("Optional genetic-map positions (same length) to integrate over.")] double[]? mapPositions = null,
        [Description("Missing alleles: assume_shared (default) or exclude_chromosome.")] string? missingAlleleHandling = "assume_shared",
        [Description("Characters read as missing (default \".?\"); must not contain 0 or 1.")] string? missingAlleles = PopulationGeneticsAnalyzer.DefaultMissingAlleles,
        [Description("Optional genome accessibility mask (scikit-allel is_accessible): element i is the base at 1-based position i + 1, longer than the last position. Distances between markers are then the accessible fraction of each gap (gapScale is not applied; maxGap still uses the physical gap).")] bool[]? isAccessible = null)
    {
        var options = new PopulationGeneticsAnalyzer.IhsOptions
        {
            MinEhh = minEhh,
            IncludeEdges = includeEdges,
            MinMaf = minMaf,
            GapScale = gapScale,
            MaxGap = maxGap,
            IsAccessible = isAccessible,
            MissingData = ParseMissingHandling(missingAlleleHandling),
            MissingAlleles = missingAlleles ?? PopulationGeneticsAnalyzer.DefaultMissingAlleles,
        };
        var r = PopulationGeneticsAnalyzer.CalculateIHS(haplotypes, positions, coreIndex, options, mapPositions);
        return new HaplotypeIhsResult(
            NullIfNotFinite(r.UnstandardizedIHS), NullIfNotFinite(r.IhhAncestral), NullIfNotFinite(r.IhhDerived), r.DerivedAlleleFrequency);
    }

    [McpServerTool(Name = "ehh_decay", Title = "Population — EHH decay from a core SNP", ReadOnly = true)]
    [Description("Extended haplotype homozygosity (EHH) of the chromosomes carrying coreAllele at the core marker, at every marker moving away in both directions (1 at the core; Sabeti et al. 2002; scikit-allel ehh_decay; rehh calc_ehh). Missing alleles ('.' and '?' by default) follow missingAlleleHandling: assume_shared (scikit-allel ihs) or exclude_chromosome (rehh). null where undefined (fewer than two chromosomes).")]
    public static EhhDecayResult EhhDecay(
        [Description("Phased haplotypes, one string per chromosome; equal length.")] string[] haplotypes,
        [Description("Index of the core marker.")] int coreIndex,
        [Description("Core allele character selecting the chromosomes (e.g. \"1\").")] string coreAllele,
        [Description("Missing alleles: assume_shared (default) or exclude_chromosome.")] string? missingAlleleHandling = "assume_shared",
        [Description("Characters read as missing (default \".?\").")] string? missingAlleles = PopulationGeneticsAnalyzer.DefaultMissingAlleles)
    {
        if (string.IsNullOrEmpty(coreAllele) || coreAllele.Length != 1)
            throw new ArgumentException("coreAllele must be a single character.", nameof(coreAllele));
        var missing = missingAlleles ?? PopulationGeneticsAnalyzer.DefaultMissingAlleles;
        var curve = PopulationGeneticsAnalyzer.CalculateEhhDecay(
            haplotypes, coreIndex, coreAllele[0], ParseMissingHandling(missingAlleleHandling), missing);
        int carriers = haplotypes.Count(h => h[coreIndex] == coreAllele[0] && !missing.Contains(coreAllele[0]));
        return new EhhDecayResult(carriers, curve.Select(NullIfNotFinite).ToList());
    }

    [McpServerTool(Name = "ihs_unphased", Title = "Population — unphased iHS from genotypes", ReadOnly = true)]
    [Description("Unphased iHS from multilocus genotypes (selscan --ihs --unphased; Szpiech & Hernandez 2014): one string per individual, one digit per marker (0/1/2 = copies of the derived allele). Individuals are grouped by identical genotype strings from the core; score = ln(iHH2/ciHH2) or -ln(iHH0/ciHH0), whichever has the larger positive value (natural log; selscan prints log10). Null when the SNP fails the MAF/heterozygosity filters, an area is zero, EHH does not decay before an edge (unless includeEdges) or a gap exceeds maxGap.")]
    public static UnphasedIhsToolResult IhsUnphased(
        [Description("Genotypes, one string per individual; characters 0, 1 or 2.")] string[] genotypes,
        [Description("Marker positions (strictly increasing), one per character.")] int[] positions,
        [Description("Index of the focal SNP.")] int coreIndex,
        [Description("Stop where a genotype class reaches this EHH (default 0.05).")] double minEhh = 0.05,
        [Description("Integrate to the chromosome edge when EHH has not decayed (default false: null).")] bool includeEdges = false,
        [Description("The score is null unless the minor allele frequency is at least this (default 0.05).")] double minMaf = 0.05,
        [Description("Gaps wider than this are rescaled (default 20000); null disables.")] double? gapScale = 20000,
        [Description("Null result when a gap wider than this is crossed (default 200000); null disables.")] double? maxGap = 200000,
        [Description("Stop at the first marker at least this far from the core (default 1000000); null disables.")] double? maxExtend = 1000000,
        [Description("Optional genetic-map positions (same length) to integrate over.")] double[]? mapPositions = null)
    {
        var r = PopulationGeneticsAnalyzer.CalculateUnphasedIHS(genotypes, positions, coreIndex,
            new PopulationGeneticsAnalyzer.UnphasedIhsOptions
            {
                MinEhh = minEhh, IncludeEdges = includeEdges, MinMaf = minMaf, GapScale = gapScale, MaxGap = maxGap, MaxExtend = maxExtend,
            }, mapPositions);
        return new UnphasedIhsToolResult(
            NullIfNotFinite(r.Score), NullIfNotFinite(r.IhhDerived), NullIfNotFinite(r.IhhAncestral),
            NullIfNotFinite(r.CihhDerived), NullIfNotFinite(r.CihhAncestral), r.DerivedAlleleFrequency);
    }

    [McpServerTool(Name = "nsl_from_haplotypes", Title = "Population — nSL from phased haplotypes", ReadOnly = true)]
    [Description("Number of segregating sites by length (nSL; Ferrer-Admetlla et al. 2014) at a focal SNP from phased haplotype strings. convention scikit_allel (default, scikit-allel nsl): SL = mean number of consecutive SNPs shared by pairs of chromosomes carrying a core allele (no EHH cutoff or gap handling; the core counts once per direction); missing alleles ('.' and '?' by default) keep a pair sharing. convention selscan (selscan --nsl 3.2.0; needs positions): the trapezoid integral of the EHH curve against the SNP index (a step across a gap wider than gapScale counts gapScale/gap), at most maxExtend SNPs per side or until all chromosomes are unique, after SNPs below minMaf are removed from the panel (unless keepLowFreq); null when the core touches the chromosome end first (unless includeEdges) or a gap exceeds maxGap; haplotypes of 0/1 only. Score = ln(SL_derived / SL_ancestral), the opposite sign to iHS. Null when fewer than two chromosomes carry an allele or the MAF filter rejects the SNP.")]
    public static NslToolResult NslFromHaplotypes(
        [Description("Phased haplotypes, one string per chromosome; equal length ('0' ancestral, '1' derived at the core).")] string[] haplotypes,
        [Description("Index of the focal SNP.")] int coreIndex,
        [Description("The score is null unless the minor allele frequency exceeds this (default 0.05; 0 reproduces scikit-allel). With convention selscan: selscan's --maf, a SNP is kept at equality.")] double minMaf = 0.05,
        [Description("Characters read as missing (default \".?\"); the selscan convention accepts none.")] string? missingAlleles = PopulationGeneticsAnalyzer.DefaultMissingAlleles,
        [Description("Definition: scikit_allel (default) or selscan.")] string? convention = "scikit_allel",
        [Description("Marker positions (strictly increasing), one per character; required for convention selscan, validated otherwise.")] int[]? positions = null,
        [Description("selscan only: integrate to the chromosome edge when nothing stopped earlier (--trunc-ok; default false: null).")] bool includeEdges = false,
        [Description("selscan only: keep SNPs below minMaf in the haplotype panel (--keep-low-freq; default false).")] bool keepLowFreq = false,
        [Description("selscan only: a step across a gap wider than this counts gapScale/gap (default 20000); null disables.")] double? gapScale = 20000,
        [Description("selscan only: null result when a gap wider than this is crossed (default 200000); null disables.")] double? maxGap = 200000,
        [Description("selscan only: SNPs integrated on each side of the core (--max-extend-nsl, default 100); null disables.")] int? maxExtend = 100)
    {
        var parsed = NormalizeOption(convention) switch
        {
            "" or "scikitallel" => PopulationGeneticsAnalyzer.NslConvention.ScikitAllel,
            "selscan" => PopulationGeneticsAnalyzer.NslConvention.Selscan,
            _ => throw new ArgumentException($"Unknown convention '{convention}': expected scikit_allel or selscan.", nameof(convention)),
        };
        var options = new PopulationGeneticsAnalyzer.NslOptions
        {
            MinMaf = minMaf,
            MissingAlleles = missingAlleles ?? PopulationGeneticsAnalyzer.DefaultMissingAlleles,
            Convention = parsed,
            IncludeEdges = includeEdges,
            KeepLowFreq = keepLowFreq,
            GapScale = gapScale,
            MaxGap = maxGap,
            MaxExtend = maxExtend,
        };
        var r = positions is null
            ? PopulationGeneticsAnalyzer.CalculateNsl(haplotypes, coreIndex, options)
            : PopulationGeneticsAnalyzer.CalculateNsl(haplotypes, positions, coreIndex, options);
        return new NslToolResult(NullIfNotFinite(r.UnstandardizedNsl), NullIfNotFinite(r.SlAncestral), NullIfNotFinite(r.SlDerived), r.DerivedAlleleFrequency);
    }

    [McpServerTool(Name = "ihh12_from_haplotypes", Title = "Population — iHH12 from phased haplotypes", ReadOnly = true)]
    [Description("Integrated EHH of the two most frequent haplotypes merged (iHH12; Torres et al. 2018; selscan --ihh12): EHH12 = [sum C(n_h,2) - C(n1,2) - C(n2,2) + C(n1+n2,2)] / C(N,2) over all chromosomes, 1 at the core, trapezoid-integrated with the iHS stopping rules (minEhh, gap scaling, maxGap, maxExtend). Haplotypes must have no missing alleles. Null when EHH12 does not decay before an edge (unless includeEdges), a gap exceeds maxGap, or the MAF filter rejects the SNP.")]
    public static Ihh12ToolResult Ihh12FromHaplotypes(
        [Description("Phased haplotypes without missing alleles, one string per chromosome; the core must be 0 or 1.")] string[] haplotypes,
        [Description("Marker positions (strictly increasing), one per character.")] int[] positions,
        [Description("Index of the focal SNP.")] int coreIndex,
        [Description("Stop where EHH12 reaches this value (default 0.05).")] double minEhh = 0.05,
        [Description("Integrate to the chromosome edge when EHH12 has not decayed (default false: null).")] bool includeEdges = false,
        [Description("Null unless the minor allele frequency exceeds this (default 0.05).")] double minMaf = 0.05,
        [Description("Gaps wider than this are rescaled (default 20000); null disables.")] double? gapScale = 20000,
        [Description("Null result when a gap wider than this is crossed (default 200000); null disables.")] double? maxGap = 200000,
        [Description("Stop at the first marker at least this far from the core (selscan default 1000000); null disables.")] double? maxExtend = null,
        [Description("Optional genetic-map positions (same length) to integrate over.")] double[]? mapPositions = null)
    {
        var r = PopulationGeneticsAnalyzer.CalculateIhh12(haplotypes, positions, coreIndex,
            new PopulationGeneticsAnalyzer.IhsOptions
            {
                MinEhh = minEhh, IncludeEdges = includeEdges, MinMaf = minMaf, GapScale = gapScale, MaxGap = maxGap, MaxExtend = maxExtend,
            }, mapPositions);
        return new Ihh12ToolResult(NullIfNotFinite(r.Ihh12), r.DerivedAlleleFrequency);
    }

    [McpServerTool(Name = "xpehh_scan", Title = "Population — XP-EHH scan between two populations", ReadOnly = true)]
    [Description("Unstandardized cross-population EHH ln(iHH1/iHH2) at every marker (Sabeti et al. 2007), positive when population 1 has the longer haplotypes. method scikit_allel (default): each population's whole-sample EHH is integrated to its own cutoff (scikit-allel xpehh). method selscan: both integrated over the range where the pooled EHH exceeds the cutoff, sites monomorphic in the pooled sample dropped, no missing alleles (selscan --xpehh, natural log). Null where undefined. Optional isAccessible (scikit_allel method) makes marker distances the accessible fraction of each gap.")]
    public static XpEhhScanResult XpehhScan(
        [Description("Phased haplotypes of population 1, one string per chromosome.")] string[] haplotypes1,
        [Description("Phased haplotypes of population 2 (any number of chromosomes).")] string[] haplotypes2,
        [Description("Marker positions (strictly increasing), shared by both populations.")] int[] positions,
        [Description("Definition: scikit_allel (default) or selscan.")] string? method = "scikit_allel",
        [Description("Stop where EHH reaches this value (default 0.05).")] double minEhh = 0.05,
        [Description("Integrate to the chromosome edge when EHH has not decayed (default false: null).")] bool includeEdges = false,
        [Description("Gaps wider than this are rescaled (default 20000); null disables.")] double? gapScale = 20000,
        [Description("Null result when a gap wider than this is crossed (default 200000); null disables.")] double? maxGap = 200000,
        [Description("Stop at the first marker at least this far from the core; null disables (default).")] double? maxExtend = null,
        [Description("Optional genetic-map positions (same length) to integrate over.")] double[]? mapPositions = null,
        [Description("Missing alleles (scikit_allel only): assume_shared (default) or exclude_chromosome.")] string? missingAlleleHandling = "assume_shared",
        [Description("Characters read as missing (default \".?\").")] string? missingAlleles = PopulationGeneticsAnalyzer.DefaultMissingAlleles,
        [Description("Optional genome accessibility mask (scikit-allel is_accessible; method scikit_allel only): element i is the base at 1-based position i + 1, longer than the last position; marker distances become the accessible fraction of each gap (gapScale not applied).")] bool[]? isAccessible = null)
    {
        var parsed = NormalizeOption(method) switch
        {
            "" or "scikitallel" => PopulationGeneticsAnalyzer.XpEhhMethod.ScikitAllel,
            "selscan" => PopulationGeneticsAnalyzer.XpEhhMethod.Selscan,
            _ => throw new ArgumentException($"Unknown method '{method}': expected scikit_allel or selscan.", nameof(method)),
        };
        var scores = PopulationGeneticsAnalyzer.ScanXpEhh(haplotypes1, haplotypes2, positions,
            new PopulationGeneticsAnalyzer.XpEhhOptions
            {
                Method = parsed, MinEhh = minEhh, IncludeEdges = includeEdges, GapScale = gapScale, MaxGap = maxGap, MaxExtend = maxExtend,
                IsAccessible = isAccessible,
                MissingData = ParseMissingHandling(missingAlleleHandling),
                MissingAlleles = missingAlleles ?? PopulationGeneticsAnalyzer.DefaultMissingAlleles,
            }, mapPositions);
        return new XpEhhScanResult(scores.Select(NullIfNotFinite).ToList());
    }

    [McpServerTool(Name = "rehh_scan", Title = "Population — rehh scan_hh (iHH, iES, inES, iHS)", ReadOnly = true)]
    [Description("Per-marker integrated EHH of both core alleles, iES (EHHS integral) and inES (normalised EHHS integral) as R rehh scan_hh (Gautier & Vitalis 2012; Klassmann & Gautier 2022), with the standardised iHS of rehh ihh2ihs (frequency bins). phased=false treats consecutive pairs of haplotype strings as the two chromosomes of an individual and uses the core-homozygous individuals (EHH = fraction of individuals homozygous over the window). Digits are alleles, missing characters leave haplotype groups. Null where undefined.")]
    public static RehhScanToolResult RehhScan(
        [Description("Haplotypes, one string per chromosome (two consecutive per individual when phased=false); digits are alleles, '0' ancestral.")] string[] haplotypes,
        [Description("Marker positions (strictly increasing).")] int[] positions,
        [Description("true (default): phased chromosomes; false: unphased individuals.")] bool phased = true,
        [Description("true (default): ancestral '0' versus the most frequent derived allele; false: major versus second-most frequent allele.")] bool polarized = true,
        [Description("EHH limit (default 0.05).")] double limEhh = 0.05,
        [Description("EHHS limit (default 0.05).")] double limEhhs = 0.05,
        [Description("Stop when fewer chromosomes remain (default 2).")] int limHaplo = 2,
        [Description("Stop when fewer homozygous chromosomes remain, unphased data (default 2).")] int limHomoHaplo = 2,
        [Description("Gaps wider than this are integrated as this width; null = no scaling.")] int? scaleGap = null,
        [Description("Integration stops at a gap wider than this; null = no limit.")] int? maxGap = null,
        [Description("Null integrals when the curve has not decayed at an edge or crosses maxGap (default true).")] bool discardIntegrationAtBorder = true,
        [Description("Integrate the piecewise linear curve down to the limit (default true).")] bool interpolate = true,
        [Description("iHS frequency bin width (default 0.05; a value of 1 or more is a number of bins).")] double freqBin = 0.05,
        [Description("Minor allele frequency limit of the iHS standardisation (default 0.05).")] double minMaf = 0.05,
        [Description("Characters read as missing (default \".?\").")] string? missingAlleles = PopulationGeneticsAnalyzer.DefaultMissingAlleles,
        [Description("Lower y bound of the integrated EHH area (rehh lower_ehh_y_bound; 0 for hapbin compatibility); null = limEhh.")] double? lowerEhhYBound = null,
        [Description("Lower y bound of the integrated EHHS area (rehh lower_ehhs_y_bound); null = limEhhs.")] double? lowerEhhsYBound = null,
        [Description("Markers with fewer evaluated chromosomes than this for either allele are left out of the iHS standardisation (rehh ihh2ihs min_nhaplo, at least 2); null = keep all.")] int? minNhaplo = null)
    {
        var options = new PopulationGeneticsAnalyzer.RehhScanOptions
        {
            Phased = phased, Polarized = polarized, LimEhh = limEhh, LimEhhs = limEhhs, LimHaplo = limHaplo, LimHomoHaplo = limHomoHaplo,
            ScaleGap = scaleGap, MaxGap = maxGap, DiscardIntegrationAtBorder = discardIntegrationAtBorder, Interpolate = interpolate,
            MissingAlleles = missingAlleles ?? PopulationGeneticsAnalyzer.DefaultMissingAlleles,
            LowerEhhYBound = lowerEhhYBound, LowerEhhsYBound = lowerEhhsYBound,
        };
        var rows = PopulationGeneticsAnalyzer.ScanRehh(haplotypes, positions, options);
        var ihs = PopulationGeneticsAnalyzer.StandardizeRehhIhs(rows, freqBin, minMaf, minNhaplo);
        return new RehhScanToolResult(rows.Select((r, i) => new RehhScanRowItem(
            r.Position, NullIfNotFinite(r.FreqFirst), NullIfNotFinite(r.FreqSecond), r.NhaploFirst, r.NhaploSecond,
            NullIfNotFinite(r.IhhFirst), NullIfNotFinite(r.IhhSecond), NullIfNotFinite(r.Ies), NullIfNotFinite(r.Ines), NullIfNotFinite(ihs[i]))).ToList());
    }

    [McpServerTool(Name = "rehh_cross_population", Title = "Population — Rsb / XP-EHH from two rehh scans", ReadOnly = true)]
    [Description("Rsb (inES; Tang et al. 2007) or XP-EHH (iES; Sabeti et al. 2007) of two populations as R rehh ines2rsb / ies2xpehh: each population is scanned as in rehh_scan, markers present in both are merged by position, and ln(integral1/integral2) is standardised by its median (rsb) or mean (xpehh) and its sample standard deviation, with the two-sided p-value 2*Phi(-|z|). Null where undefined.")]
    public static RehhCrossPopulationResult RehhCrossPopulation(
        [Description("Haplotypes of population 1, one string per chromosome.")] string[] haplotypes1,
        [Description("Marker positions of population 1 (strictly increasing).")] int[] positions1,
        [Description("Haplotypes of population 2, one string per chromosome.")] string[] haplotypes2,
        [Description("Marker positions of population 2 (strictly increasing).")] int[] positions2,
        [Description("Statistic: rsb (default) or xpehh.")] string? statistic = "rsb",
        [Description("true (default): phased chromosomes; false: unphased individuals (consecutive pairs).")] bool phased = true,
        [Description("EHH(S) limit (default 0.05).")] double limEhh = 0.05,
        [Description("Gaps wider than this are integrated as this width; null = no scaling.")] int? scaleGap = null,
        [Description("Integration stops at a gap wider than this; null = no limit.")] int? maxGap = null,
        [Description("Drop markers with fewer evaluated chromosomes than this (both alleles); null = keep all.")] int? minNhaplo = null,
        [Description("Null integrals when a curve has not decayed at an edge or crosses maxGap (default true).")] bool discardIntegrationAtBorder = true,
        [Description("Characters read as missing (default \".?\").")] string? missingAlleles = PopulationGeneticsAnalyzer.DefaultMissingAlleles,
        [Description("true (default): ancestral '0' versus the most frequent derived allele; false: major versus second-most frequent allele.")] bool polarized = true,
        [Description("EHHS limit; null = limEhh.")] double? limEhhs = null,
        [Description("Stop when fewer chromosomes remain (default 2).")] int limHaplo = 2,
        [Description("Stop when fewer homozygous chromosomes remain, unphased data (default 2).")] int limHomoHaplo = 2,
        [Description("Integrate the piecewise linear curve down to the limit (default true).")] bool interpolate = true,
        [Description("Lower y bound of the integrated EHHS area (rehh lower_ehhs_y_bound); null = the EHHS limit.")] double? lowerEhhsYBound = null)
    {
        var kind = NormalizeOption(statistic) switch
        {
            "" or "rsb" => PopulationGeneticsAnalyzer.RehhCrossPopulationStatistic.Rsb,
            "xpehh" => PopulationGeneticsAnalyzer.RehhCrossPopulationStatistic.XpEhh,
            _ => throw new ArgumentException($"Unknown statistic '{statistic}': expected rsb or xpehh.", nameof(statistic)),
        };
        var options = new PopulationGeneticsAnalyzer.RehhScanOptions
        {
            Phased = phased, Polarized = polarized, LimEhh = limEhh, LimEhhs = limEhhs ?? limEhh, LimHaplo = limHaplo, LimHomoHaplo = limHomoHaplo,
            ScaleGap = scaleGap, MaxGap = maxGap, DiscardIntegrationAtBorder = discardIntegrationAtBorder, Interpolate = interpolate,
            MissingAlleles = missingAlleles ?? PopulationGeneticsAnalyzer.DefaultMissingAlleles, LowerEhhsYBound = lowerEhhsYBound,
        };
        var scan1 = PopulationGeneticsAnalyzer.ScanRehh(haplotypes1, positions1, options);
        var scan2 = PopulationGeneticsAnalyzer.ScanRehh(haplotypes2, positions2, options);
        var rows = PopulationGeneticsAnalyzer.CompareRehhPopulations(scan1, scan2, kind, minNhaplo);
        return new RehhCrossPopulationResult(rows.Select(r => new RehhCrossPopulationItem(
            r.Position, NullIfNotFinite(r.Unstandardized), NullIfNotFinite(r.Score),
            NullIfNotFinite(r.PValue))).ToList());
    }

    private static PopulationGeneticsAnalyzer.MissingAlleleHandling ParseMissingHandling(string? value) => NormalizeOption(value) switch
    {
        "" or "assumeshared" => PopulationGeneticsAnalyzer.MissingAlleleHandling.AssumeShared,
        "excludechromosome" => PopulationGeneticsAnalyzer.MissingAlleleHandling.ExcludeChromosome,
        _ => throw new ArgumentException($"Unknown missingAlleleHandling '{value}': expected assume_shared or exclude_chromosome.", nameof(value)),
    };

    [McpServerTool(Name = "ehh", Title = "Population — Extended Haplotype Homozygosity", ReadOnly = true)]
    [Description("Extended haplotype homozygosity (EHH; Sabeti et al. 2002) of a set of extended haplotypes: the fraction of chromosome pairs identical over the whole window. 1 for one chromosome, 0 for none. Missing alleles ('.' and '?' by default) follow missingAlleleHandling: assume_shared (scikit-allel, default) or exclude_chromosome (rehh; null when fewer than two chromosomes remain). For the decay around a core SNP use ehh_decay.")]
    public static EhhResult Ehh(
        [Description("Extended haplotypes over the window, one string per core-carrying chromosome, all of equal length.")] string[] haplotypes,
        [Description("Missing alleles: assume_shared (default) or exclude_chromosome.")] string? missingAlleleHandling = "assume_shared",
        [Description("Characters read as missing (default \".?\").")] string? missingAlleles = PopulationGeneticsAnalyzer.DefaultMissingAlleles)
    {
        return new EhhResult(NullIfNotFinite(PopulationGeneticsAnalyzer.CalculateEhh(
            haplotypes, ParseMissingHandling(missingAlleleHandling), missingAlleles ?? PopulationGeneticsAnalyzer.DefaultMissingAlleles)));
    }

    [McpServerTool(Name = "standardize_ihs", Title = "Population — Standardize iHS", ReadOnly = true)]
    [Description("Standardize unstandardized iHS values within equal-width derived-allele-frequency bins: (x - bin mean) / bin sample SD (Voight et al. 2006; rehh ihh2ihs). Input the values and frequencies returned by ihs_from_haplotypes for many SNPs. Output is aligned with the input; null where the input is null, or the SNP is alone in its bin or the bin has no spread.")]
    public static StandardizeIhsResult StandardizeIhs(
        [Description("One entry per SNP: unstandardized iHS (null = undefined) and derived allele frequency in [0,1].")] IhsScoreItem[] scores,
        [Description("Number of equal-width frequency bins over [0,1] (default 20, width 0.05).")] int binCount = 20)
    {
        ArgumentNullException.ThrowIfNull(scores);
        if (scores.Any(s => s is null))
            throw new ArgumentException("A score entry cannot be null.", nameof(scores));
        var input = scores.Select(s => (s.Unstandardized ?? double.NaN, s.DerivedAlleleFrequency)).ToList();
        return new StandardizeIhsResult(
            PopulationGeneticsAnalyzer.StandardizeIHS(input, binCount).Select(NullIfNotFinite).ToList());
    }

    [McpServerTool(Name = "scan_ihs_windows", Title = "Population — Windowed iHS Selection Scan", ReadOnly = true)]
    [Description("Genome scan of standardized iHS values in consecutive non-overlapping windows of SNPs, reporting per window the proportion of SNPs with |iHS| above the threshold (Voight et al. 2006). SNPs must be in genomic order; null (no score) entries are skipped before the windows are cut; the last window may be shorter.")]
    public static IhsWindowScanResult ScanIhsWindows(
        [Description("Standardized iHS of each SNP in genomic order (null = no score).")] double?[] standardizedScores,
        [Description("Number of scored SNPs per window (default 50).")] int windowSize = 50,
        [Description("|iHS| above which a SNP is extreme (default 2).")] double extremeThreshold = 2.0)
    {
        ArgumentNullException.ThrowIfNull(standardizedScores);
        var windows = PopulationGeneticsAnalyzer
            .ScanForSelection(standardizedScores.Select(s => s ?? double.NaN).ToList(), windowSize, extremeThreshold)
            .Select(w => new IhsWindowItem(w.WindowIndex, w.SnpCount, w.ExtremeCount, w.ProportionExtreme))
            .ToList();
        return new IhsWindowScanResult(windows);
    }

    [McpServerTool(Name = "scan_selection_signals", Title = "Population — Scan Selection Signals", ReadOnly = true)]
    [Description("Scan genomic regions for selection signals using Tajima's D, Fst, and iHS thresholds. Emits one signal per crossing test per region. pValue is the two-sided normal tail 2Φ(−|z|) for TajimasD and (standardized) iHS, and null for Fst (a bare Fst has no sourced null distribution).")]
    public static ScanSelectionSignalsResult ScanSelectionSignals(
        [Description("Regions with precomputed Tajima's D, Fst, and iHS scores.")] RegionItem[] regions,
        [Description("Tajima's D threshold for negative-D selection signal (default -2.0).")] double tajimaDThreshold = -2.0,
        [Description("Fst threshold for differentiation signal (default 0.25).")] double fstThreshold = 0.25,
        [Description("|iHS| threshold for haplotype-based selection signal (default 2.0).")] double ihsThreshold = 2.0)
    {
        var input = regions.Select(r => (r.Region, r.Start, r.End, r.TajimaD, r.Fst, r.IHS));
        var signals = PopulationGeneticsAnalyzer
            .ScanForSelection(input, tajimaDThreshold, fstThreshold, ihsThreshold)
            .Select(s => new SelectionSignalItem(
                s.Region, s.Start, s.End, s.Score, s.TestType, NullIfNotFinite(s.PValue), s.Interpretation))
            .ToList();
        return new ScanSelectionSignalsResult(signals);
    }

    // Bounds on the work of one server call (the library itself has no such limits).
    private const int MaxBootstrapReplicates = 10_000;
    private const int MaxAncestryIterations = 100_000;
    private const int MaxSecantConditions = 20;
    private const int MaxAncestralPopulations = 100;
    private const int MaxCrossValidationFolds = 100;
    private const int MaxCrossValidationIterations = 1_000;

    private static void CheckLimit(int value, int limit, string name)
    {
        if (value > limit)
            throw new ArgumentException($"{name} is limited to {limit}.", name);
    }

    [McpServerTool(Name = "estimate_ancestry", Title = "Population — Estimate Ancestry", ReadOnly = true)]
    [Description("Estimate per-individual ancestry proportions against fixed reference allele frequencies (projection mode, ADMIXTURE -P): maximum likelihood of the binomial admixture model, optionally sparsity-penalized (lambda, epsilon) and with block-bootstrap standard errors. To estimate the frequencies too, with labelled reference individuals, use estimate_ancestry_unsupervised with populationLabels. Fails if frequencies are outside [0,1], panels differ in length or repeat an id, an individual's genotype count differs from the panels, or an individual has no informative genotype.")]
    public static EstimateAncestryResult EstimateAncestry(
        [Description("Individuals with per-SNP genotypes (0/1/2 copies of allele 1; other values are missing). Every individual needs one value per panel SNP.")] IndividualItem[] individuals,
        [Description("Reference populations with per-SNP allele-1 frequencies in [0,1].")] RefPopItem[] referencePops,
        [Description("Maximum iterations per individual (default 100, at most 100000).")] int maxIterations = 100,
        [Description("Optimizer: block (default; ADMIXTURE block relaxation) or em (FRAPPE EM, converges slowly).")] string algorithm = "block",
        [Description("Stop when the log-likelihood gain is below this value (default 1e-4).")] double tolerance = 1e-4,
        [Description("Moving-block-bootstrap replicates for standard errors (ADMIXTURE -B; 0 = none, default; at most 10000; block algorithm only).")] int bootstrapReplicates = 0,
        [Description("Bootstrap block length in SNPs; default: derived from snpPositions (10 Mb / mean marker spacing).")] int? bootstrapBlockSize = null,
        [Description("Chromosome and position of every SNP, to derive the block length.")] SnpPositionItem[]? snpPositions = null,
        [Description("Seed of the bootstrap block sampler (default 43).")] int seed = 43,
        [Description("Penalized estimation strength (ADMIXTURE -l; 0 = maximum likelihood, default; block algorithm only).")] double lambda = 0,
        [Description("Penalty shape epsilon in (0, 1) (ADMIXTURE -e, default 0.1).")] double epsilon = 0.1,
        [Description("Haploid genotypes (ADMIXTURE --haploid): \"*\" or \"sex:chromosomes\" with sex male, female or * and chromosomes * or a comma-separated list, e.g. \"male:23,24\". Haploid genotypes are coded 0 or 2 (1 is an error). Default: all diploid.")] string? haploid = null,
        [Description("Sex of every individual as in a PLINK .fam file (1 male, 2 female, other unknown); needed when haploid names male or female.")] int[]? sexes = null,
        [Description("Chromosome of every SNP, needed when haploid lists chromosomes; default: taken from snpPositions.")] string[]? snpChromosomes = null)
    {
        CheckLimit(maxIterations, MaxAncestryIterations, nameof(maxIterations));
        CheckLimit(bootstrapReplicates, MaxBootstrapReplicates, nameof(bootstrapReplicates));
        var ancestryAlgorithm = ParseAncestryAlgorithm(algorithm);
        var haploidy = Haploidy(haploid, sexes, snpChromosomes, snpPositions);
        var ind = individuals.Select(i => (i.IndividualId, (IReadOnlyList<int>)i.Genotypes.ToArray()));
        var refs = referencePops.Select(r => (r.PopulationId, (IReadOnlyList<double>)r.AlleleFrequencies.ToArray()));

        if (bootstrapReplicates != 0)
        {
            if (ancestryAlgorithm != PopulationGeneticsAnalyzer.AncestryAlgorithm.BlockRelaxation)
                throw new ArgumentException("Bootstrap standard errors use the block algorithm.", nameof(algorithm));
            var result = PopulationGeneticsAnalyzer.EstimateAncestryBootstrap(
                ind, refs, Bootstrap(bootstrapReplicates, bootstrapBlockSize, snpPositions, seed), maxIterations, tolerance, lambda, epsilon,
                haploidy);
            return new EstimateAncestryResult(
                AncestryItems(result.Individuals, result.Bootstrap), result.Bootstrap.BlockSize);
        }

        var items = PopulationGeneticsAnalyzer
            .EstimateAncestry(ind, refs, maxIterations, ancestryAlgorithm, tolerance, lambda, epsilon, haploidy)
            .ToList();
        return new EstimateAncestryResult(AncestryItems(items, null));
    }

    [McpServerTool(Name = "estimate_ancestry_unsupervised", Title = "Population — Estimate Ancestry (unsupervised)", ReadOnly = true)]
    [Description("ADMIXTURE with estimated allele frequencies: joint maximum-likelihood estimation of the ancestry proportions of every individual and the allele frequencies of K ancestral populations (block relaxation with quasi-Newton acceleration). Unsupervised by default; populationLabels gives the --supervised mode (labelled individuals keep 100% ancestry of their population). Optional sparsity penalty (-l/-e), v-fold cross-validation error to choose K (--cv) and block-bootstrap standard errors (-B). A local maximum that depends on the seed; unsupervised population labels K1..Kk are arbitrary.")]
    public static EstimateAncestryUnsupervisedResult EstimateAncestryUnsupervised(
        [Description("Individuals with per-SNP genotypes (0/1/2 copies of the counted allele; other values are missing), all of the same length.")] IndividualItem[] individuals,
        [Description("K, the number of ancestral populations (1 to 100). With populationLabels it must equal the number of distinct labels.")] int populations,
        [Description("Seed of the random start, the cross-validation folds and the bootstrap (default 43).")] int seed = 43,
        [Description("Optimizer: block (default) or em (FRAPPE EM).")] string algorithm = "block",
        [Description("Secant conditions of the quasi-Newton acceleration (default 3; 0 = no acceleration; at most 20).")] int secantConditions = 3,
        [Description("Maximum iterations (default 1000, at most 100000).")] int maxIterations = 1000,
        [Description("Stop when the log-likelihood changes by less than this (default 1e-4).")] double tolerance = 1e-4,
        [Description("Moving-block-bootstrap replicates for standard errors of the proportions (ADMIXTURE -B; 0 = none, default; at most 10000).")] int bootstrapReplicates = 0,
        [Description("Bootstrap block length in SNPs; default: derived from snpPositions (10 Mb / mean marker spacing).")] int? bootstrapBlockSize = null,
        [Description("Chromosome and position of every SNP, to derive the block length.")] SnpPositionItem[]? snpPositions = null,
        [Description("Supervised mode (ADMIXTURE --supervised): one entry per individual as in the .pop file; a label starting with a letter or digit marks a reference of that population, null or \"-\" an individual to estimate.")] string?[]? populationLabels = null,
        [Description("Penalized estimation strength (ADMIXTURE -l; 0 = maximum likelihood, default; block algorithm only).")] double lambda = 0,
        [Description("Penalty shape epsilon in (0, 1) (ADMIXTURE -e, default 0.1).")] double epsilon = 0.1,
        [Description("Folds v of the cross-validation error (ADMIXTURE --cv, its default is 5; 2 to 100; 0 = none, default).")] int crossValidationFolds = 0,
        [Description("Re-estimation iterations per cross-validation fold (ADMIXTURE -c, default 3, at most 1000).")] int crossValidationIterations = 3,
        [Description("Haploid genotypes (ADMIXTURE --haploid): \"*\" or \"sex:chromosomes\" with sex male, female or * and chromosomes * or a comma-separated list, e.g. \"male:23,24\". Haploid genotypes are coded 0 or 2 (1 is an error). Default: all diploid.")] string? haploid = null,
        [Description("Sex of every individual as in a PLINK .fam file (1 male, 2 female, other unknown); needed when haploid names male or female.")] int[]? sexes = null,
        [Description("Chromosome of every SNP, needed when haploid lists chromosomes; default: taken from snpPositions.")] string[]? snpChromosomes = null)
    {
        CheckLimit(populations, MaxAncestralPopulations, nameof(populations));
        CheckLimit(secantConditions, MaxSecantConditions, nameof(secantConditions));
        CheckLimit(maxIterations, MaxAncestryIterations, nameof(maxIterations));
        CheckLimit(bootstrapReplicates, MaxBootstrapReplicates, nameof(bootstrapReplicates));
        CheckLimit(crossValidationFolds, MaxCrossValidationFolds, nameof(crossValidationFolds));
        CheckLimit(crossValidationIterations, MaxCrossValidationIterations, nameof(crossValidationIterations));
        ArgumentOutOfRangeException.ThrowIfLessThan(populations, 1);
        if (populationLabels is not null)
        {
            // Fail before the estimation when K contradicts the .pop rules.
            int labelled = populationLabels
                .Select(l => l?.Trim())
                .Where(l => !string.IsNullOrEmpty(l) && char.IsLetterOrDigit(l[0]))
                .Distinct(StringComparer.Ordinal)
                .Count();
            if (labelled != populations)
                throw new ArgumentException($"populations = {populations}, but there are {labelled} distinct population labels.", nameof(populations));
        }

        var options = new PopulationGeneticsAnalyzer.UnsupervisedAncestryOptions
        {
            Seed = seed,
            Algorithm = ParseAncestryAlgorithm(algorithm),
            SecantConditions = secantConditions,
            MaxIterations = maxIterations,
            Tolerance = tolerance,
            Lambda = lambda,
            Epsilon = epsilon,
            Haploidy = Haploidy(haploid, sexes, snpChromosomes, snpPositions),
            Bootstrap = bootstrapReplicates == 0
                ? null
                : Bootstrap(bootstrapReplicates, bootstrapBlockSize, snpPositions, seed),
        };
        var ind = individuals.Select(i => (i.IndividualId, (IReadOnlyList<int>)i.Genotypes.ToArray()));

        PopulationGeneticsAnalyzer.AncestryCrossValidationResult? crossValidation = null;
        PopulationGeneticsAnalyzer.AncestryModelResult result;
        if (crossValidationFolds != 0)
        {
            crossValidation = PopulationGeneticsAnalyzer.CrossValidateAncestry(
                ind, populations, crossValidationFolds, options, crossValidationIterations, populationLabels);
            result = crossValidation.Model;
        }
        else
        {
            result = populationLabels is null
                ? PopulationGeneticsAnalyzer.EstimateAncestryUnsupervised(ind, populations, options)
                : PopulationGeneticsAnalyzer.EstimateAncestrySupervised(ind, populationLabels, options);
        }

        return new EstimateAncestryUnsupervisedResult(
            AncestryItems(result.Individuals, result.Bootstrap),
            result.Populations
                .Select(p => new AncestralPopulationItem(p.PopulationId, p.AlleleFrequencies.Select(NullIfNotFinite).ToList()))
                .ToList(),
            result.LogLikelihood,
            result.Iterations,
            result.Converged,
            result.Bootstrap?.BlockSize,
            result.Objective,
            crossValidation?.Error,
            crossValidation?.FoldErrors);
    }

    private static PopulationGeneticsAnalyzer.AncestryAlgorithm ParseAncestryAlgorithm(string? algorithm) =>
        (algorithm ?? string.Empty).Trim().ToLowerInvariant() switch
        {
            "" or "block" => PopulationGeneticsAnalyzer.AncestryAlgorithm.BlockRelaxation,
            "em" => PopulationGeneticsAnalyzer.AncestryAlgorithm.FrappeEm,
            _ => throw new ArgumentException($"Unknown algorithm '{algorithm}': expected block or em.", nameof(algorithm)),
        };

    private static PopulationGeneticsAnalyzer.AncestryHaploidy? Haploidy(
        string? specification, int[]? sexes, string[]? chromosomes, SnpPositionItem[]? positions) =>
        specification is null
            ? null
            : new(
                specification,
                sexes?.Select(code => code is 1 or 2
                    ? (PopulationGeneticsAnalyzer.AncestrySex)code
                    : PopulationGeneticsAnalyzer.AncestrySex.Unknown).ToList(),
                chromosomes ?? positions?.Select(p => p.Chromosome).ToArray());

    private static PopulationGeneticsAnalyzer.AncestryBootstrapOptions Bootstrap(
        int replicates, int? blockSize, SnpPositionItem[]? positions, int seed) =>
        new()
        {
            Replicates = replicates,
            BlockSize = blockSize,
            SnpPositions = positions?.Select(p => (p.Chromosome, p.Position)).ToList(),
            Seed = seed,
        };

    private static List<AncestryProportionItem> AncestryItems(
        IReadOnlyList<PopulationGeneticsAnalyzer.AncestryProportion> estimates,
        PopulationGeneticsAnalyzer.AncestryBootstrapSummary? bootstrap) =>
        estimates
            .Select((a, i) => new AncestryProportionItem(
                a.IndividualId,
                a.Proportions.ToDictionary(kv => kv.Key, kv => kv.Value),
                bootstrap?.StandardErrors[i].Proportions.ToDictionary(kv => kv.Key, kv => kv.Value),
                bootstrap?.Bias[i].Proportions.ToDictionary(kv => kv.Key, kv => kv.Value)))
            .ToList();

    // -------- Inbreeding / ROH --------

    [McpServerTool(Name = "inbreeding_from_roh", Title = "Population — Inbreeding from ROH", ReadOnly = true)]
    [Description("Estimate the genomic inbreeding coefficient F_ROH = Σ(end − start) / genomeLength (McQuillan et al. 2008). null when genomeLength is not positive.")]
    public static InbreedingFromRohResult InbreedingFromRoh(
        [Description("Autosomal runs of homozygosity as {start, end} segments; each contributes end − start.")] RohSegmentItem[] rohSegments,
        [Description("SNP-covered autosomal genome length L_AUTO in bp.")] long genomeLength)
    {
        var segs = rohSegments.Select(s => (s.Start, s.End));
        var f = PopulationGeneticsAnalyzer.CalculateInbreedingFromROH(segs, genomeLength);
        return new InbreedingFromRohResult(NullIfNotFinite(f));
    }

    [McpServerTool(Name = "runs_of_homozygosity", Title = "Population — Runs of Homozygosity", ReadOnly = true)]
    [Description("Identify runs of homozygosity (ROH) on one chromosome from per-SNP genotype calls: PLINK --homozyg scanning window (default) or the consecutive-runs method (detectRUNS).")]
    public static RunsOfHomozygosityResult RunsOfHomozygosity(
        [Description("Per-SNP {position, genotype} entries of one chromosome (genotype: 0=hom-ref, 1=het, 2=hom-alt, negative=missing).")] GenotypePositionItem[] genotypes,
        [Description("Minimum number of SNPs in a run (default 100).")] int minSnps = 100,
        [Description("Minimum run length in bp (default 1,000,000).")] int minLength = 1_000_000,
        [Description("Maximum heterozygotes in a run (default: unlimited for plink, 0 for consecutive).")] int? maxHeterozygotes = null,
        [Description("Maximum distance in bp between neighbouring SNPs of a run (default 1,000,000).")] int maxGap = 1_000_000,
        [Description("Detection method: plink (default) or consecutive.")] string method = "plink",
        [Description("plink only: scanning window size in SNPs (default 50).")] int windowSnps = 50,
        [Description("plink only: heterozygotes allowed in a window hit (default 1).")] int windowMaxHeterozygotes = 1,
        [Description("plink only: missing calls allowed in a window hit (default 5).")] int windowMaxMissing = 5,
        [Description("plink only: minimum window hit rate, in (0, 1] (default 0.05).")] double windowThreshold = 0.05,
        [Description("plink only: maximum bp per SNP of a run (default 50,000).")] int maxBpPerSnp = 50_000,
        [Description("consecutive only: missing calls allowed in a run (default 0).")] int maxMissing = 0)
    {
        var input = genotypes.Select(g => (g.Position, g.Genotype));
        var runs = (method ?? string.Empty).Trim().ToLowerInvariant() switch
        {
            "plink" => PopulationGeneticsAnalyzer.FindROH(input, minSnps, minLength, maxHeterozygotes, maxGap,
                windowSnps, windowMaxHeterozygotes, windowMaxMissing, windowThreshold, maxBpPerSnp),
            "consecutive" => PopulationGeneticsAnalyzer.FindROHConsecutive(input, minSnps, minLength,
                maxHeterozygotes ?? 0, maxGap, maxMissing),
            _ => throw new ArgumentException($"Unknown method '{method}': expected plink or consecutive.", nameof(method)),
        };
        var items = runs.Select(r => new RohRegionItem(r.Start, r.End, r.SnpCount)).ToList();
        return new RunsOfHomozygosityResult(items);
    }

    #endregion
}
