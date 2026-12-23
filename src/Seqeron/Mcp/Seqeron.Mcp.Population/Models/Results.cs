using System.Text.Json.Serialization;

namespace Seqeron.Mcp.Population.Tools;

// A documented "null when undefined" member carries JsonIgnore(Condition = Never): the MCP serializer
// (McpJsonUtilities.DefaultOptions) otherwise drops null properties, contradicting the declared output schema.

// ================================
// Allele Frequency
// ================================

/// <summary>Result of allele_frequencies operation.</summary>
public record AlleleFrequenciesResult([property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? MajorFreq, [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? MinorFreq);

/// <summary>Result of minor_allele_frequency operation.</summary>
public record MinorAlleleFrequencyResult([property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Maf);

/// <summary>
/// Genetic variant with allele frequency data. Mirrors
/// <c>PopulationGeneticsAnalyzer.Variant</c> as an MCP-friendly DTO.
/// </summary>
public record VariantItem(
    string Id,
    string Chromosome,
    int Position,
    string ReferenceAllele,
    string AlternateAllele,
    double AlleleFrequency,
    int SampleCount);

/// <summary>Result of filter_variants_by_maf operation.</summary>
public record FilterVariantsByMafResult(IReadOnlyList<VariantItem> Items);

// ================================
// Diversity Statistics
// ================================

/// <summary>Result of nucleotide_diversity operation.</summary>
public record NucleotideDiversityResult([property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Pi);

/// <summary>Result of wattersons_theta operation.</summary>
public record WattersonsThetaResult([property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Theta);

/// <summary>Result of tajimas_d operation.</summary>
public record TajimasDResult([property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? TajimasD, [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? PValueNormal, [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? PValueBeta);

/// <summary>Result of diversity_statistics operation.</summary>
public record DiversityStatisticsResult(
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? NucleotideDiversity,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? WattersonTheta,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? TajimasD,
    int SegregatingSites,
    int SampleSize,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? HeterozygosityObserved,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? HeterozygosityExpected,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? HeterozygosityExpectedUnbiased,
    int AnalyzedSites,
    string MissingData,
    double SumOfPairwiseDifferences,
    long MutationCount,
    long DifferingComparisons,
    long TotalComparisons,
    long MissingComparisons);

// ================================
// Hardy-Weinberg
// ================================

/// <summary>
/// Result of hardy_weinberg_test operation (major = A, minor = a). The member names are spelled out because
/// the MCP serializer binds names case-insensitively: members named after AA / Aa / aa differ only by letter
/// case and made the server fail at start-up.
/// </summary>
public record HardyWeinbergTestResult(
    string VariantId,
    int ObservedHomozygousMajor,
    int ObservedHeterozygous,
    int ObservedHomozygousMinor,
    double ExpectedHomozygousMajor,
    double ExpectedHeterozygous,
    double ExpectedHomozygousMinor,
    double ChiSquare,
    double PValue,
    bool InEquilibrium);

/// <summary>Result of hardy_weinberg_x_test operation (biallelic X-chromosomal marker, alleles A and B).</summary>
public record HardyWeinbergXTestResult(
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
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? MaleAlleleFrequency,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? FemaleAlleleFrequency,
    double ChiSquare,
    double PValue,
    bool InEquilibrium);

/// <summary>Result of hardy_weinberg_multiallelic_test operation.</summary>
public record HardyWeinbergMultiallelicTestResult(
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
    string Method,
    long Evaluations,
    double StandardError,
    bool InEquilibrium);

// ================================
// F-statistics
// ================================

/// <summary>Per-variant allele frequency entry for Fst computation.</summary>
public record AlleleItem(double AlleleFreq, int SampleSize);

/// <summary>Per-population allele frequency vector for pairwise Fst.</summary>
public record PopulationItem(string PopulationId, IReadOnlyList<AlleleItem> Variants);

/// <summary>Result of fst operation.</summary>
public record FstResult([property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Fst);

/// <summary>Result of pairwise_fst operation.</summary>
public record PairwiseFstResult(
    IReadOnlyList<string> PopulationIds,
    IReadOnlyList<IReadOnlyList<double?>> Matrix);

/// <summary>Per-variant input row for f_statistics operation.</summary>
public record VariantDataItem(
    int HetObs1,
    int N1,
    int HetObs2,
    int N2,
    double AlleleFreq1,
    double AlleleFreq2);

/// <summary>Result of f_statistics operation.</summary>
public record FStatisticsResult(
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Fst,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Fis,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Fit,
    string Population1,
    string Population2);

// ================================
// Linkage Disequilibrium
// ================================

/// <summary>Pair of genotypes (0/1/2 encoding) at two variants.</summary>
public record GenotypePairItem(int Geno1, int Geno2);

/// <summary>Result of linkage_disequilibrium operation.</summary>
public record LinkageDisequilibriumResult(
    string Variant1,
    string Variant2,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? DPrime,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? RSquared,
    double Distance,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? D,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? HaplotypeRSquared);

/// <summary>Variant with positional and per-individual genotype data.</summary>
public record VariantGenotypesItem(
    string VariantId,
    int Position,
    IReadOnlyList<int> Genotypes);

/// <summary>Haplotype frequency entry inside a haplotype block.</summary>
public record HaplotypeFrequencyItem(string Haplotype, double Frequency);

/// <summary>A haplotype block discovered by haplotype_blocks.</summary>
public record HaplotypeBlockItem(
    int Start,
    int End,
    IReadOnlyList<string> Variants,
    IReadOnlyList<HaplotypeFrequencyItem> Haplotypes);

/// <summary>Result of haplotype_blocks operation.</summary>
public record HaplotypeBlocksResult(IReadOnlyList<HaplotypeBlockItem> Items);

// ================================
// Selection
// ================================

/// <summary>Result of integrated_haplotype_score operation.</summary>
public record IhsResult([property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Ihs);

/// <summary>Per-region input for scan_selection_signals.</summary>
public record RegionItem(
    string Region,
    int Start,
    int End,
    double TajimaD,
    double Fst,
    double IHS);

/// <summary>A selection signal emitted by scan_selection_signals.</summary>
public record SelectionSignalItem(
    string Region,
    int Start,
    int End,
    double Score,
    string TestType,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? PValue,
    string Interpretation);

/// <summary>Result of scan_selection_signals operation.</summary>
public record ScanSelectionSignalsResult(IReadOnlyList<SelectionSignalItem> Items);

/// <summary>Individual with per-SNP genotypes (0/1/2).</summary>
public record IndividualItem(string IndividualId, IReadOnlyList<int> Genotypes);

/// <summary>Reference population with per-SNP allele frequencies.</summary>
public record RefPopItem(string PopulationId, IReadOnlyList<double> AlleleFrequencies);

/// <summary>Ancestry proportion for one individual across reference populations.</summary>
public record AncestryProportionItem(
    string IndividualId,
    IReadOnlyDictionary<string, double> Proportions);

/// <summary>Result of estimate_ancestry operation.</summary>
public record EstimateAncestryResult(IReadOnlyList<AncestryProportionItem> Items);

// ================================
// Inbreeding / ROH
// ================================

/// <summary>An ROH segment with start/end coordinates.</summary>
public record RohSegmentItem(int Start, int End);

/// <summary>Result of inbreeding_from_roh operation.</summary>
public record InbreedingFromRohResult([property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? InbreedingCoefficient);

/// <summary>Per-position genotype call for runs_of_homozygosity input.</summary>
public record GenotypePositionItem(int Position, int Genotype);

/// <summary>An ROH region produced by runs_of_homozygosity.</summary>
public record RohRegionItem(int Start, int End, int SnpCount);

/// <summary>Result of runs_of_homozygosity operation.</summary>
public record RunsOfHomozygosityResult(IReadOnlyList<RohRegionItem> Items);
