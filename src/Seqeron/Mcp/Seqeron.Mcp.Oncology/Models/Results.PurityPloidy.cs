// MCP-ONCO-001 - structured inputs and results of the purity / ploidy / WGD / ASCAT / Battenberg tools.
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (record shape rules; rule 7 "JSON in, JSON out")
// Backing units: ONCO-PURITY-001, ONCO-PLOIDY-001, ONCO-ASCAT-001
//
// Research-grade, alpha, not for clinical or diagnostic use.
namespace Seqeron.Mcp.Oncology.Tools;

// ================================
// Purity, ploidy, WGD, ASCAT, Battenberg (ONCO-PURITY-001, ONCO-PLOIDY-001, ONCO-ASCAT-001)
// ================================

/// <summary>
/// One mutation used for the allele-specific purity inversion. Mirrors
/// <c>OncologyAnalyzer.PurityVariant</c> (CNAqc, Antonello et al. 2024, Genome Biology 25(1):38).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Vaf">Variant allele frequency of the mutation, a fraction in [0, 1].</param>
/// <param name="Multiplicity">Mutation multiplicity m (mutant copies per tumour cell), at least 1.</param>
/// <param name="TumorTotalCopyNumber">Total tumour copy number n of the segment the mutation sits on.</param>
public record PurityVariantItem(double Vaf, int Multiplicity, int TumorTotalCopyNumber)
{
    /// <summary>Normal (germline) copy number CN_n at the locus; 2 on an autosome, 1 on the non-PAR X/Y of an XY individual.</summary>
    public int NormalCopyNumber { get; init; } = 2;
}

/// <summary>
/// One per-locus allele-specific measurement. Mirrors <c>OncologyAnalyzer.AlleleSpecificLocus</c>
/// (ASCAT, Van Loo et al. 2010, PNAS 107(39):16910-16915).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Chromosome">Chromosome label; loci of one chromosome must be contiguous in the input.</param>
/// <param name="Position">Locus position in base pairs.</param>
/// <param name="LogR">Tumour logR at the locus (finite, or NaN for R's NA where the overload allows it).</param>
/// <param name="Baf">Tumour B-allele frequency at the locus, a fraction in [0, 1] (or NaN for NA).</param>
public record AlleleSpecificLocusItem(string Chromosome, long Position, double LogR, double Baf);

/// <summary>
/// One segment summary of an allele-specific segmentation. Mirrors
/// <c>OncologyAnalyzer.AlleleSpecificSegmentSummary</c> (ASCAT <c>ascat.aspcf</c>).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Chromosome">Chromosome label of the segment.</param>
/// <param name="Start">Position of the segment's first locus.</param>
/// <param name="End">Position of the segment's last locus.</param>
/// <param name="LocusCount">Number of loci in the segment.</param>
/// <param name="MeanLogR">Segmented logR level of the segment.</param>
/// <param name="MeanBaf">Segmented (mirrored) BAF level of the segment.</param>
public record AlleleSpecificSegmentSummaryItem(
    string Chromosome,
    long Start,
    long End,
    int LocusCount,
    double MeanLogR,
    double MeanBaf);

/// <summary>
/// One ASPCF segment. Mirrors <c>OncologyAnalyzer.AspcfSegment</c> (ASCAT <c>ascat.aspcf</c>).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Chromosome">Chromosome label of the segment.</param>
/// <param name="Start">Position of the segment's first locus.</param>
/// <param name="End">Position of the segment's last locus.</param>
/// <param name="LocusCount">Number of loci in the segment.</param>
/// <param name="HeterozygousLocusCount">Number of germline-heterozygous loci that carry a segmented BAF.</param>
/// <param name="MeanLogR">Segmented logR level of the segment.</param>
/// <param name="MeanBaf">Segmented BAF level, or null when the segment has none (R's NA).</param>
public record AspcfSegmentItem(
    string Chromosome,
    long Start,
    long End,
    int LocusCount,
    int HeterozygousLocusCount,
    double MeanLogR,
    double? MeanBaf);

/// <summary>
/// An ASPCF segmentation, as produced by <c>segment_allele_specific_aspcf</c>,
/// <c>segment_allele_specific_aspcf_samples</c> and <c>segment_allele_specific_as_multipcf</c> and fed back
/// unchanged into <c>fit_purity_ploidy_from_aspcf</c> / <c>evaluate_purity_ploidy_from_aspcf</c>
/// (Evidence rule 7, "JSON in, JSON out"). Mirrors <c>OncologyAnalyzer.AspcfSegmentation</c>
/// (ASCAT <c>ascat.aspcf</c> / <c>ascat.asmultipcf</c>).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Loci">The loci that were segmented, in input order.</param>
/// <param name="GermlineHeterozygous">Germline genotype per locus after any re-genotyping (true = heterozygous).</param>
/// <param name="SegmentedLogR">Segmented logR per locus; NaN is R's NA, as in ASCAT's own vector.</param>
/// <param name="SegmentedBaf">Segmented BAF per locus; NaN is R's NA (a homozygous or dropped probe).</param>
/// <param name="Segments">The segments, in genome order.</param>
public record AspcfSegmentationItem(
    IReadOnlyList<AlleleSpecificLocusItem> Loci,
    IReadOnlyList<bool> GermlineHeterozygous,
    IReadOnlyList<double> SegmentedLogR,
    IReadOnlyList<double> SegmentedBaf,
    IReadOnlyList<AspcfSegmentItem> Segments);

/// <summary>
/// ASCAT's sex model. Mirrors <c>OncologyAnalyzer.AscatSexModel</c> (ASCAT <c>gender</c> and <c>X_nonPAR</c>).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Gender">ASCAT gender, case-insensitive: XX or XY.</param>
public record AscatSexModelItem(string Gender)
{
    /// <summary>Start of the X non-PAR interval (ASCAT <c>X_nonPAR</c>); omit for no interval.</summary>
    public long? XNonParStart { get; init; }

    /// <summary>End of the X non-PAR interval (ASCAT <c>X_nonPAR</c>); omit for no interval.</summary>
    public long? XNonParEnd { get; init; }
}

/// <summary>
/// One sample of a multi-sample <c>ascat.aspcf</c> run. Mirrors <c>OncologyAnalyzer.AspcfSampleInput</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Loci">The sample's per-locus logR/BAF in genome order.</param>
/// <param name="GermlineHeterozygous">Germline genotype per locus (true = heterozygous), one per locus.</param>
public record AspcfSampleInputItem(
    IReadOnlyList<AlleleSpecificLocusItem> Loci,
    IReadOnlyList<bool> GermlineHeterozygous)
{
    /// <summary>The sample's sex model; omit for no male X non-PAR re-genotyping.</summary>
    public AscatSexModelItem? SexModel { get; init; }

    /// <summary>The sample's germline BAF per locus (ASCAT <c>Germline_BAF</c>); omit for the <c>sample()</c> branch.</summary>
    public IReadOnlyList<double>? GermlineBaf { get; init; }
}

/// <summary>
/// Options of the joint multi-sample ASPCF. Mirrors <c>OncologyAnalyzer.AsMultiPcfOptions</c>
/// (ASCAT <c>ascat.asmultipcf</c>). Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
public record AsMultipcfOptionsItem
{
    /// <summary>Per-sample weights (ASCAT <c>wsample</c>), of length S or 2S; omit for equal weights.</summary>
    public IReadOnlyList<double>? SampleWeights { get; init; }

    /// <summary>PCF algorithm, case-insensitive: Exact (default) or Fast.</summary>
    public string? Algorithm { get; init; }

    /// <summary>Whether the joint breakpoints are refined (ASCAT <c>refine</c>, default true).</summary>
    public bool Refine { get; init; } = true;
}

/// <summary>
/// A Battenberg segment with the phased BAFs of its SNPs. Mirrors
/// <c>OncologyAnalyzer.SubclonalSegmentSnpBafs</c> (Battenberg <c>determine_copynumber</c>).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Segment">The segment summary (logR level and BAFseg).</param>
/// <param name="PhasedSnpBafs">The segment's phased SNP BAFs (Battenberg <c>BAFke</c>).</param>
public record SubclonalSegmentSnpBafsItem(
    AlleleSpecificSegmentSummaryItem Segment,
    IReadOnlyList<double> PhasedSnpBafs);

/// <summary>
/// One copy-number state of a Battenberg segment. Mirrors
/// <c>OncologyAnalyzer.SubclonalCopyNumberState</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="MajorCopyNumber">Copy number of the major allele in this state.</param>
/// <param name="MinorCopyNumber">Copy number of the minor allele in this state.</param>
/// <param name="CellFraction">Fraction of tumour cells carrying this state (Battenberg <c>frac</c>).</param>
/// <param name="TotalCopyNumber">Major + minor copy number of this state.</param>
public record SubclonalCopyNumberStateItem(
    int MajorCopyNumber,
    int MinorCopyNumber,
    double CellFraction,
    int TotalCopyNumber);

/// <summary>
/// The sub-clonal fit of one segment. Mirrors <c>OncologyAnalyzer.SubclonalSegmentFit</c>
/// (Nik-Zainal et al. 2012, Cell 149(5):994-1007, Battenberg).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Segment">The segment that was fitted.</param>
/// <param name="PrimaryState">The first copy-number state (Battenberg <c>nMaj1_A</c> / <c>nMin1_A</c>).</param>
/// <param name="SecondaryState">The second state of a sub-clonal segment, or null for a clonal one.</param>
/// <param name="IsSubclonal">Whether the segment needs two states.</param>
public record SubclonalSegmentFitItem(
    AlleleSpecificSegmentSummaryItem Segment,
    SubclonalCopyNumberStateItem PrimaryState,
    SubclonalCopyNumberStateItem? SecondaryState,
    bool IsSubclonal);

/// <summary>
/// A sub-clonal fit with the Battenberg per-SNP t-test. Mirrors
/// <c>OncologyAnalyzer.SubclonalSegmentTestedFit</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Fit">The sub-clonal fit of the segment.</param>
/// <param name="PValue">The t-test p-value against the nearest clonal level (Battenberg <c>pval</c>).</param>
public record SubclonalSegmentTestedFitItem(SubclonalSegmentFitItem Fit, double PValue);

/// <summary>
/// One of Battenberg's six alternative sub-clonal solutions (A-F). Mirrors
/// <c>OncologyAnalyzer.BattenbergSubclonalSolution</c>; an unreachable solution is NA in R and reaches the
/// model as JSON null (Evidence INV-7).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="MajorCopyNumber1">Major copy number of the first state, or null (NA).</param>
/// <param name="MinorCopyNumber1">Minor copy number of the first state, or null (NA).</param>
/// <param name="Fraction1">Cell fraction of the first state, or null (NA).</param>
/// <param name="MajorCopyNumber2">Major copy number of the second state, or null (NA).</param>
/// <param name="MinorCopyNumber2">Minor copy number of the second state, or null (NA).</param>
/// <param name="Fraction2">Cell fraction of the second state, or null (NA).</param>
/// <param name="FractionSd">Analytic standard deviation of the fraction, or null (NA).</param>
/// <param name="FractionBootstrapSd">Bootstrap standard deviation of the fraction, or null (NA).</param>
/// <param name="Fraction1Lower">2.5th percentile of the bootstrapped first fraction, or null (NA).</param>
/// <param name="Fraction1Upper">97.5th percentile of the bootstrapped first fraction, or null (NA).</param>
public record BattenbergSubclonalSolutionItem(
    int? MajorCopyNumber1,
    int? MinorCopyNumber1,
    double? Fraction1,
    int? MajorCopyNumber2,
    int? MinorCopyNumber2,
    double? Fraction2,
    double? FractionSd,
    double? FractionBootstrapSd,
    double? Fraction1Lower,
    double? Fraction1Upper);

/// <summary>
/// One row of the Battenberg sub-clone table. Mirrors <c>OncologyAnalyzer.BattenbergSegmentCall</c>; it is
/// handed from one tool to the next unchanged (Evidence rule 7).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Fit">The sub-clonal fit of the segment.</param>
/// <param name="PValue">The per-SNP t-test p-value (Battenberg <c>pval</c>).</param>
/// <param name="Baf">The segment's BAFseg (Battenberg <c>BAF</c>).</param>
/// <param name="TotalCopyNumber">The segment's total copy number (Battenberg <c>ntot</c>).</param>
/// <param name="Solutions">The six alternative solutions A-F, in Battenberg order.</param>
/// <param name="IsMasked">Whether <c>mask_high_copy_number_segments</c> masked this segment.</param>
public record BattenbergSegmentCallItem(
    SubclonalSegmentFitItem Fit,
    double PValue,
    double Baf,
    double TotalCopyNumber,
    IReadOnlyList<BattenbergSubclonalSolutionItem> Solutions,
    bool IsMasked);

/// <summary>
/// One SNP of a phased-BAF track. Mirrors <c>OncologyAnalyzer.PhasedBafSnp</c>
/// (Battenberg <c>segment.baf.phased</c>).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Chromosome">Chromosome label of the SNP.</param>
/// <param name="Position">SNP position in base pairs.</param>
/// <param name="Baf">Phased B-allele frequency of the SNP, a fraction in [0, 1].</param>
public record PhasedBafSnpItem(string Chromosome, long Position, double Baf);

/// <summary>
/// One segmented SNP of a phased-BAF segmentation. Mirrors
/// <c>OncologyAnalyzer.PhasedBafSegmentedSnp</c> (Battenberg <c>segment.baf.phased</c>); it travels from
/// <c>segment_phased_baf</c> through the Battenberg chain unchanged (Evidence rule 7).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Chromosome">Chromosome label of the SNP.</param>
/// <param name="Position">SNP position in base pairs.</param>
/// <param name="Baf">The SNP's input BAF.</param>
/// <param name="BafPhased">The SNP's BAF after the haplotype-block correction (Battenberg <c>BAFphased</c>).</param>
/// <param name="BafSegment">The segment's BAF level (Battenberg <c>BAFseg</c>); NaN where it was masked.</param>
public record PhasedBafSegmentedSnpItem(
    string Chromosome,
    long Position,
    double Baf,
    double BafPhased,
    double BafSegment);

/// <summary>
/// One logR probe. Mirrors <c>OncologyAnalyzer.LogRProbe</c> (Battenberg <c>determine_copynumber</c>).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Chromosome">Chromosome label of the probe.</param>
/// <param name="Position">Probe position in base pairs.</param>
/// <param name="LogR">The probe's logR; NaN (R's NA) and infinite probes are dropped by Battenberg.</param>
public record LogRProbeItem(string Chromosome, long Position, double LogR);

/// <summary>
/// A prior breakpoint of the phased-BAF segmentation. Mirrors
/// <c>OncologyAnalyzer.BattenbergPriorBreakpoint</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Chromosome">Chromosome label of the breakpoint.</param>
/// <param name="Position">Position of the breakpoint in base pairs.</param>
public record BattenbergPriorBreakpointItem(string Chromosome, long Position);

/// <summary>
/// Options of the phased-BAF segmentation. Mirrors
/// <c>OncologyAnalyzer.BattenbergPhasedSegmentationOptions</c> (Battenberg <c>segment.baf.phased</c>).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
public record BattenbergPhasedSegmentationOptionsItem
{
    /// <summary>PCF penalty of the BAF segmentation (Battenberg <c>gamma</c>, default 10).</summary>
    public double Gamma { get; init; } = 10.0;

    /// <summary>PCF penalty of the haplotype-block phasing step (Battenberg <c>phasegamma</c>, default 3).</summary>
    public double PhaseGamma { get; init; } = 3.0;

    /// <summary>Minimum SNPs per segment (Battenberg <c>kmin</c>, default 3, at least 1).</summary>
    public int Kmin { get; init; } = 3;

    /// <summary>Minimum SNPs per phasing block (Battenberg <c>phasekmin</c>, default 3).</summary>
    public int PhaseKmin { get; init; } = 3;

    /// <summary>Whether the segmentation is skipped (Battenberg <c>no.segmentation</c>).</summary>
    public bool NoSegmentation { get; init; }

    /// <summary>Segment BAF statistic, case-insensitive: Median, Mean or MedianUnlessExtreme (default).</summary>
    public string? SegmentBafOption { get; init; }

    /// <summary>Prior breakpoints that every segmentation must respect; omit for none.</summary>
    public IReadOnlyList<BattenbergPriorBreakpointItem>? PriorBreakpoints { get; init; }
}

/// <summary>
/// One merged Battenberg segment. Mirrors <c>OncologyAnalyzer.BattenbergMergedSegment</c>
/// (Battenberg <c>merge_segments</c>).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Chromosome">Chromosome label of the merged segment.</param>
/// <param name="Start">Start of the merged segment in base pairs.</param>
/// <param name="End">End of the merged segment in base pairs.</param>
/// <param name="Baf">BAF of the merged segment (recomputed by <c>merge_segments</c>).</param>
/// <param name="LogR">LogR of the merged segment (recomputed by <c>merge_segments</c>).</param>
/// <param name="Call">The kept sub-clone call (the first of the merged segments).</param>
/// <param name="WasMerged">Whether this row is the result of a merge.</param>
public record BattenbergMergedSegmentItem(
    string Chromosome,
    long Start,
    long End,
    double Baf,
    double LogR,
    BattenbergSegmentCallItem Call,
    bool WasMerged);

/// <summary>
/// The result of Battenberg's segment merge. Mirrors <c>OncologyAnalyzer.BattenbergSegmentMerge</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Segments">The merged segments, in genome order.</param>
/// <param name="SegmentedSnps">The segmented SNPs with the rewritten BAFseg.</param>
public record BattenbergSegmentMergeItem(
    IReadOnlyList<BattenbergMergedSegmentItem> Segments,
    IReadOnlyList<PhasedBafSegmentedSnpItem> SegmentedSnps);

/// <summary>
/// The result of Battenberg's high-copy-number masking. Mirrors
/// <c>OncologyAnalyzer.BattenbergHighCopyNumberMask</c> (Battenberg <c>mask_high_cn_segments</c>).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Calls">The sub-clone calls, with the masked ones flagged and their copy numbers set to null.</param>
/// <param name="SegmentedSnps">The segmented SNPs; a masked segment's SNPs lose their BAFseg.</param>
/// <param name="MaskedCount">Number of masked segments (Battenberg <c>masked_count</c>).</param>
/// <param name="MaskedSize">Total masked length in base pairs (Battenberg <c>masked_size</c>).</param>
public record BattenbergHighCopyNumberMaskItem(
    IReadOnlyList<BattenbergSegmentCallItem> Calls,
    IReadOnlyList<PhasedBafSegmentedSnpItem> SegmentedSnps,
    int MaskedCount,
    long MaskedSize);

/// <summary>
/// A tumour purity and ploidy fit. Mirrors <c>OncologyAnalyzer.PurityPloidyFit</c>
/// (ASCAT <c>ascat.runAscat</c>, Van Loo et al. 2010, PNAS 107(39):16910-16915).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Purity">Fitted tumour purity rho.</param>
/// <param name="Ploidy">Probe-weighted mean total copy number of the fitted profile.</param>
/// <param name="GoodnessOfFit">ASCAT goodness of fit in percent.</param>
/// <param name="Psi">The psi the fit was scored at (ASCAT <c>psi</c>).</param>
/// <param name="IsNonAberrant">Whether ASCAT judged the sample non-aberrant.</param>
/// <param name="Segments">The fitted integer allele-specific segments, in input order.</param>
public record PurityPloidyFitItem(
    double Purity,
    double Ploidy,
    double GoodnessOfFit,
    double Psi,
    bool IsNonAberrant,
    IReadOnlyList<AlleleSpecificSegmentItem> Segments);

/// <summary>
/// One mutation of a CNAqc peak analysis. Mirrors <c>OncologyAnalyzer.PurityPeakMutation</c>
/// (CNAqc, Antonello et al. 2024, Genome Biology 25(1):38).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Vaf">Variant allele frequency of the mutation, a fraction in [0, 1].</param>
/// <param name="MajorCopyNumber">Major copy number of the mutation's karyotype.</param>
/// <param name="MinorCopyNumber">Minor copy number of the mutation's karyotype.</param>
public record PurityPeakMutationItem(double Vaf, int MajorCopyNumber, int MinorCopyNumber)
{
    /// <summary>Alternate read count of the mutation (CNAqc <c>NV</c>); 0 when unknown.</summary>
    public int AlternateReads { get; init; }

    /// <summary>Sequencing depth of the mutation (CNAqc <c>DP</c>); 0 when unknown.</summary>
    public int Depth { get; init; }
}

/// <summary>
/// One allele-specific karyotype, major:minor. Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Major">Major allele copy number.</param>
/// <param name="Minor">Minor allele copy number.</param>
public record KaryotypeItem(int Major, int Minor);

/// <summary>
/// Caller-supplied mixture peaks of one karyotype (CNAqc <c>mixture</c> peaks).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Major">Major allele copy number of the karyotype.</param>
/// <param name="Minor">Minor allele copy number of the karyotype.</param>
/// <param name="Peaks">The mixture peak positions of that karyotype.</param>
public record MixturePeaksItem(int Major, int Minor, IReadOnlyList<double> Peaks);

/// <summary>
/// Options of the CNAqc peak analyses. Mirrors <c>OncologyAnalyzer.PurityPeakOptions</c>
/// (CNAqc <c>analyze_peaks</c>). Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
public record PurityPeakOptionsItem
{
    /// <summary>Karyotypes to analyse; omit for CNAqc's five simple clonal karyotypes 1:0, 1:1, 2:0, 2:1, 2:2.</summary>
    public IReadOnlyList<KaryotypeItem>? Karyotypes { get; init; }

    /// <summary>Minimum fraction of mutations a karyotype must carry (CNAqc <c>min_karyotype_size</c>, default 0).</summary>
    public double MinKaryotypeSize { get; init; }

    /// <summary>Minimum absolute mutation count per karyotype (CNAqc <c>min_absolute_karyotype_mutations</c>, default 100).</summary>
    public int MinAbsoluteKaryotypeMutations { get; init; } = 100;

    /// <summary>Purity error epsilon of the matching band (CNAqc <c>purity_error</c>, default 0.05, below 1).</summary>
    public double PurityError { get; init; } = 0.05;

    /// <summary>VAF tolerance of the peak matching (CNAqc <c>VAF_tolerance</c>, default 0.015).</summary>
    public double VafTolerance { get; init; } = 0.015;

    /// <summary>Kernel-density bandwidth adjustment (CNAqc <c>adjust</c>, default 1).</summary>
    public double KernelAdjust { get; init; } = 1.0;

    /// <summary>Peak-matching strategy, case-insensitive: Closest (default) or Rightmost.</summary>
    public string? MatchingStrategy { get; init; }

    /// <summary>Minimum VAF a mutation must have to enter the analysis (CNAqc <c>min_VAF</c>, default 0).</summary>
    public double MinVaf { get; init; }

    /// <summary>Caller-supplied mixture peaks per karyotype; omit to estimate the peaks from the data.</summary>
    public IReadOnlyList<MixturePeaksItem>? MixturePeaks { get; init; }

    /// <summary>Whether CNAqc's legacy density coordinates are used.</summary>
    public bool LegacyDensityCoordinates { get; init; }

    /// <summary>Whether mixture peaks are fitted; omit for the CNAqc default of the chosen karyotype.</summary>
    public bool? FitMixturePeaks { get; init; }

    /// <summary>Number of bootstrap replicates of the peak estimation (CNAqc <c>n_bootstrap</c>, default 1).</summary>
    public int BootstrapCount { get; init; } = 1;

    /// <summary>Seed of the bootstrap resampling; the default 0 keeps the result a pure function of the arguments.</summary>
    public int Seed { get; init; }
}

/// <summary>
/// A kernel-density estimate. Mirrors <c>StatisticsHelper.KernelDensityEstimate</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="X">The grid the density was evaluated on.</param>
/// <param name="Y">The density at each grid point.</param>
/// <param name="Bandwidth">The bandwidth of the kernel.</param>
public record KernelDensityEstimateItem(
    IReadOnlyList<double> X,
    IReadOnlyList<double> Y,
    double Bandwidth);

/// <summary>
/// One peak of the VAF density. Mirrors <c>OncologyAnalyzer.PurityDataPeak</c> (CNAqc).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="X">VAF position of the peak.</param>
/// <param name="Y">Density height of the peak.</param>
/// <param name="CountsPerBin">Mutations in the peak's bin, or null when CNAqc does not count them.</param>
/// <param name="Discarded">Whether CNAqc discarded the peak.</param>
/// <param name="Source">Where the peak came from: Kde or Mixture.</param>
public record PurityDataPeakItem(
    double X,
    double Y,
    int? CountsPerBin,
    bool Discarded,
    string Source);

/// <summary>
/// One expected peak and the data peak matched to it. Mirrors <c>OncologyAnalyzer.PurityPeakMatch</c>
/// (CNAqc <c>expected_vaf_peak</c> / <c>delta_vaf_karyo</c>).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="MajorCopyNumber">Major copy number of the karyotype.</param>
/// <param name="MinorCopyNumber">Minor copy number of the karyotype.</param>
/// <param name="Multiplicity">Mutation multiplicity m of the expected peak.</param>
/// <param name="ExpectedPeak">The expected VAF peak v_m.</param>
/// <param name="DeltaVaf">The half-width of the matching band delta_m.</param>
/// <param name="MatchedPeak">The data peak that was matched.</param>
/// <param name="OffsetVaf">Offset of the matched peak from the expected peak in VAF units.</param>
/// <param name="Offset">Offset in units of the matching band.</param>
/// <param name="Weight">CNAqc's weight of this peak.</param>
/// <param name="Matched">Whether the data peak falls inside the band.</param>
public record PurityPeakMatchItem(
    int MajorCopyNumber,
    int MinorCopyNumber,
    int Multiplicity,
    double ExpectedPeak,
    double DeltaVaf,
    PurityDataPeakItem MatchedPeak,
    double OffsetVaf,
    double Offset,
    double Weight,
    bool Matched);

/// <summary>
/// The peak analysis of one karyotype. Mirrors <c>OncologyAnalyzer.PurityPeakKaryotype</c> (CNAqc).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="MajorCopyNumber">Major copy number of the karyotype.</param>
/// <param name="MinorCopyNumber">Minor copy number of the karyotype.</param>
/// <param name="MutationCount">Mutations on this karyotype.</param>
/// <param name="Weight">CNAqc's weight of this karyotype.</param>
/// <param name="Score">CNAqc's score of this karyotype.</param>
/// <param name="Pass">Whether the karyotype passes CNAqc's QC.</param>
/// <param name="Density">The VAF kernel-density estimate of this karyotype.</param>
/// <param name="Peaks">The peaks of that density.</param>
/// <param name="Matches">The expected peaks and their matches.</param>
public record PurityPeakKaryotypeItem(
    int MajorCopyNumber,
    int MinorCopyNumber,
    int MutationCount,
    double Weight,
    double Score,
    bool Pass,
    KernelDensityEstimateItem Density,
    IReadOnlyList<PurityDataPeakItem> Peaks,
    IReadOnlyList<PurityPeakMatchItem> Matches);

/// <summary>
/// One expected peak of a complex karyotype. Mirrors
/// <c>OncologyAnalyzer.ComplexKaryotypeExpectedPeak</c> (CNAqc <c>analyze_peaks_general</c>).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="MajorCopyNumber">Major copy number of the karyotype.</param>
/// <param name="MinorCopyNumber">Minor copy number of the karyotype.</param>
/// <param name="Multiplicity">Mutation multiplicity m of the expected peak.</param>
/// <param name="ExpectedPeak">The expected VAF peak v_m.</param>
/// <param name="Matched">Whether a data peak was matched to it.</param>
public record ComplexKaryotypeExpectedPeakItem(
    int MajorCopyNumber,
    int MinorCopyNumber,
    int Multiplicity,
    double ExpectedPeak,
    bool Matched);

/// <summary>
/// The peak analysis of one complex karyotype. Mirrors
/// <c>OncologyAnalyzer.ComplexKaryotypePeakResult</c> (CNAqc <c>analyze_peaks_general</c>).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="MajorCopyNumber">Major copy number of the karyotype.</param>
/// <param name="MinorCopyNumber">Minor copy number of the karyotype.</param>
/// <param name="MutationCount">Mutations on this karyotype.</param>
/// <param name="MatchedPeaks">Expected peaks that were matched.</param>
/// <param name="MismatchedPeaks">Expected peaks that were not matched.</param>
/// <param name="MatchedProportion">Matched fraction of the expected peaks.</param>
/// <param name="Pass">Whether the karyotype passes CNAqc's QC.</param>
/// <param name="Density">The VAF kernel-density estimate of this karyotype.</param>
/// <param name="Peaks">The peaks of that density.</param>
/// <param name="ExpectedPeaks">The expected peaks of this karyotype.</param>
public record ComplexKaryotypePeakResultItem(
    int MajorCopyNumber,
    int MinorCopyNumber,
    int MutationCount,
    int MatchedPeaks,
    int MismatchedPeaks,
    double MatchedProportion,
    bool Pass,
    KernelDensityEstimateItem Density,
    IReadOnlyList<PurityDataPeakItem> Peaks,
    IReadOnlyList<ComplexKaryotypeExpectedPeakItem> ExpectedPeaks);

/// <summary>
/// One sub-clonal segment of the CNAqc sub-clonal peak analysis. Mirrors
/// <c>OncologyAnalyzer.SubclonalPeakSegment</c> (CNAqc <c>analyze_peaks_subclonal</c>).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Chromosome">Chromosome label of the segment.</param>
/// <param name="Start">Segment start in base pairs.</param>
/// <param name="End">Segment end in base pairs.</param>
/// <param name="MajorCopyNumber">Major copy number of the first subclone.</param>
/// <param name="MinorCopyNumber">Minor copy number of the first subclone.</param>
/// <param name="SecondMajorCopyNumber">Major copy number of the second subclone.</param>
/// <param name="SecondMinorCopyNumber">Minor copy number of the second subclone.</param>
/// <param name="Ccf">Cancer cell fraction of the first subclone, in (0, 1).</param>
/// <param name="Vafs">The segment's mutation VAFs.</param>
public record SubclonalPeakSegmentItem(
    string Chromosome,
    long Start,
    long End,
    int MajorCopyNumber,
    int MinorCopyNumber,
    int SecondMajorCopyNumber,
    int SecondMinorCopyNumber,
    double Ccf,
    IReadOnlyList<double> Vafs);

/// <summary>
/// Options of the sub-clonal peak analysis. Mirrors <c>OncologyAnalyzer.SubclonalPeakOptions</c> (CNAqc).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
public record SubclonalPeakOptionsItem
{
    /// <summary>Minimum mutations a segment must exceed to be analysed (CNAqc, default 100).</summary>
    public int MinMutations { get; init; } = 100;

    /// <summary>Purity error epsilon of the matching band (CNAqc <c>epsilon</c>, default 0.05).</summary>
    public double Epsilon { get; init; } = 0.05;

    /// <summary>Kernel-density bandwidth adjustment (CNAqc <c>adjust</c>, default 1).</summary>
    public double KernelAdjust { get; init; } = 1.0;

    /// <summary>The ancestral karyotype the models start from (CNAqc, default 1:1).</summary>
    public KaryotypeItem? StartingState { get; init; }

    /// <summary>Seed of the bootstrap resampling; the default 0 keeps the result a pure function of the arguments.</summary>
    public int Seed { get; init; }

    /// <summary>Whether CNAqc's legacy density coordinates are used.</summary>
    public bool LegacyDensityCoordinates { get; init; }

    /// <summary>Number of bootstrap replicates (CNAqc <c>n_bootstrap</c>, default 1).</summary>
    public int BootstrapCount { get; init; } = 1;
}

/// <summary>
/// One expected peak of a sub-clonal evolutionary model. Mirrors
/// <c>OncologyAnalyzer.SubclonalExpectedPeak</c> (CNAqc <c>expectations_subclonal</c>).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="ModelId">The model's genotype path, e.g. "A1B1 -&gt; A1A2B1 | A1B1".</param>
/// <param name="Model">The model class: Branching or Linear.</param>
/// <param name="MutationId">CNAqc's identifier of the mutation group this peak belongs to.</param>
/// <param name="FirstCloneCopies">Mutant copies in the first subclone.</param>
/// <param name="SecondCloneCopies">Mutant copies in the second subclone.</param>
/// <param name="FirstCloneGenotype">Genotype of the first subclone, or null.</param>
/// <param name="SecondCloneGenotype">Genotype of the second subclone, or null.</param>
/// <param name="Shared">Whether both subclones carry the mutation.</param>
/// <param name="ExpectedPeak">The expected VAF peak.</param>
/// <param name="Matched">Whether a data peak was matched to it.</param>
public record SubclonalExpectedPeakItem(
    string ModelId,
    string Model,
    string MutationId,
    int FirstCloneCopies,
    int SecondCloneCopies,
    string? FirstCloneGenotype,
    string? SecondCloneGenotype,
    bool Shared,
    double ExpectedPeak,
    bool Matched);

/// <summary>
/// The score of one candidate evolutionary model. Mirrors
/// <c>OncologyAnalyzer.SubclonalModelScore</c> (CNAqc).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="ModelId">The model's genotype path.</param>
/// <param name="Model">The model class: Branching or Linear.</param>
/// <param name="MatchedProportion">Fraction of the model's expected peaks that were matched.</param>
public record SubclonalModelScoreItem(string ModelId, string Model, double MatchedProportion);

/// <summary>
/// The sub-clonal peak analysis of one segment. Mirrors
/// <c>OncologyAnalyzer.SubclonalSegmentPeakResult</c> (CNAqc <c>analyze_peaks_subclonal</c>).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Segment">The analysed segment.</param>
/// <param name="Density">The VAF kernel-density estimate of the segment.</param>
/// <param name="Peaks">The peaks of that density.</param>
/// <param name="ExpectedPeaks">The expected peaks of every candidate model.</param>
/// <param name="Rankings">The candidate models with their matched proportion.</param>
/// <param name="BestModels">The best-scoring models.</param>
public record SubclonalSegmentPeakResultItem(
    SubclonalPeakSegmentItem Segment,
    KernelDensityEstimateItem Density,
    IReadOnlyList<PurityDataPeakItem> Peaks,
    IReadOnlyList<SubclonalExpectedPeakItem> ExpectedPeaks,
    IReadOnlyList<SubclonalModelScoreItem> Rankings,
    IReadOnlyList<SubclonalModelScoreItem> BestModels);

/// <summary>
/// One binomial-mixture fit. Mirrors <c>OncologyAnalyzer.BinomialMixtureFit</c>
/// (BMix, Caravagna et al.; <c>bmixfit</c>).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Components">Number of binomial components K of the fit.</param>
/// <param name="Means">The K binomial means.</param>
/// <param name="MixingProportions">The K mixing proportions, which sum to 1.</param>
/// <param name="NegativeLogLikelihood">Negative log-likelihood of the fit.</param>
/// <param name="Bic">Bayesian information criterion of the fit.</param>
/// <param name="Icl">Integrated complete likelihood of the fit (BMix's selection criterion).</param>
public record BinomialMixtureFitItem(
    int Components,
    double[] Means,
    double[] MixingProportions,
    double NegativeLogLikelihood,
    double Bic,
    double Icl);

/// <summary>
/// The result of <c>estimate_purity</c>. Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Purity">The median per-variant tumour purity.</param>
public record EstimatePurityResult(double Purity);

/// <summary>
/// The result of <c>estimate_purity_from_vaf</c>. Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Purity">Twice the variant allele frequency.</param>
public record EstimatePurityFromVafResult(double Purity);

/// <summary>
/// The result of <c>estimate_purity_from_vaf_list</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Purity">Twice the median variant allele frequency.</param>
public record EstimatePurityFromVafListResult(double Purity);

/// <summary>
/// The result of <c>estimate_tumor_ploidy</c>. Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Ploidy">The length- (or probe-) weighted mean total copy number.</param>
public record EstimateTumorPloidyResult(double Ploidy);

/// <summary>
/// The result of <c>detect_whole_genome_doubling</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="IsWholeGenomeDoubled">Whether more than half of the autosomal genome has major copy number &gt;= 2.</param>
public record DetectWholeGenomeDoublingResult(bool IsWholeGenomeDoubled);

/// <summary>
/// The result of <c>detect_whole_genome_doubling_supplied_length</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="IsWholeGenomeDoubled">Whether more than half of the interrogated span has major copy number &gt;= 2.</param>
public record DetectWholeGenomeDoublingSuppliedLengthResult(bool IsWholeGenomeDoubled);

/// <summary>
/// The result of <c>ascat_genome_metrics</c>. Mirrors <c>OncologyAnalyzer.AscatGenomeMetrics</c>
/// (ASCAT <c>ascat.metrics</c>). Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="ModeMinorAllele">ASCAT <c>mode_minA</c>: the length-weighted modal minor copy number.</param>
/// <param name="ModeMajorAllele">ASCAT <c>mode_majA</c>: the length-weighted modal major copy number.</param>
/// <param name="WgdStatus">ASCAT <c>WGD</c> status: NoWgd, Wgd, WgdPlus or NotAvailable.</param>
/// <param name="WgdLabel">ASCAT's label of that status: "0", "1", "1+" or "NA".</param>
/// <param name="GenomicInstability">ASCAT <c>GI</c>, or null where it is undefined.</param>
/// <param name="LossOfHeterozygosity">ASCAT <c>LOH</c>: the length fraction with minor copy number 0.</param>
public record AscatGenomeMetricsResult(
    int ModeMinorAllele,
    int ModeMajorAllele,
    string WgdStatus,
    string WgdLabel,
    double? GenomicInstability,
    double? LossOfHeterozygosity);

/// <summary>
/// The result of <c>derive_mutation_multiplicity</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Multiplicity">The mutation multiplicity m recovered from the VAF.</param>
public record DeriveMutationMultiplicityResult(int Multiplicity);

/// <summary>
/// The result of <c>segment_allele_specific</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Segments">The segment summaries, in input order.</param>
public record SegmentAlleleSpecificResult(IReadOnlyList<AlleleSpecificSegmentSummaryItem> Segments);

/// <summary>
/// The result of <c>analyze_purity_peaks</c>. Mirrors <c>OncologyAnalyzer.PurityPeakAnalysis</c> (CNAqc).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Purity">The purity that was QC'd, echoed back.</param>
/// <param name="Score">CNAqc's overall score.</param>
/// <param name="Pass">Whether the purity passes CNAqc's QC, or null when nothing was analysed.</param>
/// <param name="Karyotypes">The per-karyotype analyses.</param>
/// <param name="Matches">Every expected peak of every karyotype with its match.</param>
public record AnalyzePurityPeaksResult(
    double Purity,
    double Score,
    bool? Pass,
    IReadOnlyList<PurityPeakKaryotypeItem> Karyotypes,
    IReadOnlyList<PurityPeakMatchItem> Matches);

/// <summary>
/// The result of <c>analyze_complex_karyotype_peaks</c>. Mirrors
/// <c>OncologyAnalyzer.ComplexKaryotypePeakAnalysis</c> (CNAqc <c>analyze_peaks_general</c>).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Purity">The purity that was QC'd, echoed back.</param>
/// <param name="Ran">Whether any complex karyotype cleared CNAqc's gate.</param>
/// <param name="Karyotypes">The per-karyotype analyses.</param>
/// <param name="ExpectedPeaks">Every expected peak of every analysed karyotype.</param>
public record AnalyzeComplexKaryotypePeaksResult(
    double Purity,
    bool Ran,
    IReadOnlyList<ComplexKaryotypePeakResultItem> Karyotypes,
    IReadOnlyList<ComplexKaryotypeExpectedPeakItem> ExpectedPeaks);

/// <summary>
/// The result of <c>fit_binomial_mixture</c>. Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Best">The fit the ICL selected.</param>
/// <param name="Grid">One entry per requested component count, null where the fit was dropped.</param>
public record FitBinomialMixtureResult(
    BinomialMixtureFitItem Best,
    IReadOnlyList<BinomialMixtureFitItem?> Grid);

/// <summary>
/// The result of <c>call_battenberg_subclones</c>. Mirrors
/// <c>OncologyAnalyzer.BattenbergSubcloneCalls</c> (Battenberg <c>callSubclones</c>).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="InitialCalls">The first <c>determine_copynumber</c> pass.</param>
/// <param name="Merge">The segment merge of step 2.</param>
/// <param name="Mask">The high-copy-number masking of the last step.</param>
/// <param name="Calls">The final sub-clone table (the masking's calls).</param>
public record BattenbergSubcloneCallsItem(
    IReadOnlyList<BattenbergSegmentCallItem> InitialCalls,
    BattenbergSegmentMergeItem Merge,
    BattenbergHighCopyNumberMaskItem Mask,
    IReadOnlyList<BattenbergSegmentCallItem> Calls);
