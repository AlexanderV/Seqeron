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

/// <summary>Result of multiallelic_allele_frequencies operation; element i is the frequency of allele i.</summary>
public record MultiallelicAlleleFrequenciesResult(IReadOnlyList<double> Frequencies);

/// <summary>Result of observed_heterozygosity operation.</summary>
public record ObservedHeterozygosityResult([property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? HeterozygosityObserved);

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

/// <summary>One population's genotypes at a locus: each genotype is <c>[allele1, allele2]</c>, an allele &lt; 0 is missing.</summary>
public record PopulationGenotypesItem(string PopulationId, int[][] Genotypes);

/// <summary>One locus: the genotypes of every population.</summary>
public record GenotypeLocusItem(string? LocusId, IReadOnlyList<PopulationGenotypesItem> Populations);

/// <summary>Variance components of one allele (Weir &amp; Cockerham 1984).</summary>
public record WeirCockerhamAlleleItem(int Allele, double? A, double? B, double? C);

/// <summary>Weir &amp; Cockerham estimates of one locus.</summary>
public record WeirCockerhamLocusItem(
    int LocusIndex,
    string? LocusId,
    bool Analysed,
    int PopulationsWithData,
    int IndividualsGenotyped,
    double? MeanSampleSize,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Fst,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Fit,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Fis,
    double? A,
    double? B,
    double? C,
    IReadOnlyList<WeirCockerhamAlleleItem> Alleles);

/// <summary>Result of weir_cockerham_fst operation.</summary>
public record WeirCockerhamFstResult(
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Fst,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Fit,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Fis,
    double? A,
    double? B,
    double? C,
    int LociAnalysed,
    IReadOnlyList<WeirCockerhamLocusItem> Loci);

/// <summary>Gene diversities and differentiation statistics (all null when undefined).</summary>
public record GeneDiversityItem(
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Ho,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Hs,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Ht,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Dst,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Dstp,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Htp,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Gst,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? GstPrime,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? GstHedrick,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? DJost,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Fis);

/// <summary>Per-locus gene diversities with the locus identifier.</summary>
public record GeneDiversityLocusItem(int LocusIndex, string? LocusId, GeneDiversityItem Statistics);

/// <summary>Result of nei_gst operation.</summary>
public record NeiGstResultItem(
    string Estimator,
    int Populations,
    int LociAnalysed,
    GeneDiversityItem Overall,
    IReadOnlyList<GeneDiversityLocusItem> Loci);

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

/// <summary>Result of ihs_from_haplotypes operation (Voight sign: ln(iHH ancestral / iHH derived)).</summary>
public record HaplotypeIhsResult(
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? UnstandardizedIhs,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? IhhAncestral,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? IhhDerived,
    double DerivedAlleleFrequency);

/// <summary>Result of ihs_unphased operation (selscan MLG; natural log).</summary>
public record UnphasedIhsToolResult(
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Score,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? IhhDerived,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? IhhAncestral,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? CihhDerived,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? CihhAncestral,
    double DerivedAlleleFrequency);

/// <summary>Result of nsl_from_haplotypes operation (ln(SL derived / SL ancestral)).</summary>
public record NslToolResult(
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? UnstandardizedNsl,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? SlAncestral,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? SlDerived,
    double DerivedAlleleFrequency);

/// <summary>Result of ihh12_from_haplotypes operation.</summary>
public record Ihh12ToolResult(
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Ihh12,
    double DerivedAlleleFrequency);

/// <summary>Result of xpehh_scan operation: one score per marker.</summary>
public record XpEhhScanResult(IReadOnlyList<double?> Scores);

/// <summary>One marker of a rehh_scan result.</summary>
public record RehhScanRowItem(
    int Position,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? FreqFirst,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? FreqSecond,
    int NhaploFirst,
    int NhaploSecond,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? IhhFirst,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? IhhSecond,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Ies,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Ines,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Ihs);

/// <summary>Result of rehh_scan operation.</summary>
public record RehhScanToolResult(IReadOnlyList<RehhScanRowItem> Markers);

/// <summary>One merged marker of a rehh_cross_population result.</summary>
public record RehhCrossPopulationItem(
    int Position,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Unstandardized,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Score,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? PValue);

/// <summary>Result of rehh_cross_population operation.</summary>
public record RehhCrossPopulationResult(IReadOnlyList<RehhCrossPopulationItem> Markers);

/// <summary>Result of ehh_decay operation.</summary>
public record EhhDecayResult(
    int Carriers,
    IReadOnlyList<double?> Ehh);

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

/// <summary>Ancestry proportion for one individual across reference populations; standard errors and bias
/// only when bootstrap replicates were requested.</summary>
public record AncestryProportionItem(
    string IndividualId,
    IReadOnlyDictionary<string, double> Proportions,
    IReadOnlyDictionary<string, double>? StandardErrors = null,
    IReadOnlyDictionary<string, double>? Bias = null);

/// <summary>Result of estimate_ancestry operation.</summary>
public record EstimateAncestryResult(IReadOnlyList<AncestryProportionItem> Items, int? BlockSize = null);

/// <summary>Chromosome and base-pair position of one SNP (bootstrap block size).</summary>
public record SnpPositionItem(string Chromosome, long Position);

/// <summary>Estimated allele frequencies of one ancestral population (null for a SNP without genotypes).</summary>
public record AncestralPopulationItem(string PopulationId, IReadOnlyList<double?> AlleleFrequencies);

/// <summary>Result of estimate_ancestry_unsupervised operation.</summary>
public record EstimateAncestryUnsupervisedResult(
    IReadOnlyList<AncestryProportionItem> Items,
    IReadOnlyList<AncestralPopulationItem> Populations,
    double LogLikelihood,
    int Iterations,
    bool Converged,
    int? BlockSize = null,
    double Objective = 0,
    double? CrossValidationError = null,
    IReadOnlyList<double>? CrossValidationFoldErrors = null);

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

/// <summary>Result of ehh operation.</summary>
public record EhhResult([property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Ehh);

/// <summary>One SNP of standardize_ihs input.</summary>
public record IhsScoreItem(double? Unstandardized, double DerivedAlleleFrequency);

/// <summary>Result of standardize_ihs operation, aligned with the input.</summary>
public record StandardizeIhsResult(IReadOnlyList<double?> Standardized);

/// <summary>One window of scan_ihs_windows.</summary>
public record IhsWindowItem(int WindowIndex, int SnpCount, int ExtremeCount, double ProportionExtreme);

/// <summary>Result of scan_ihs_windows operation.</summary>
public record IhsWindowScanResult(IReadOnlyList<IhsWindowItem> Windows);
