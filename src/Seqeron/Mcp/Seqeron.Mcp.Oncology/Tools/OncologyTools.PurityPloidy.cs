// MCP-ONCO-001 - tumour purity, ploidy, whole-genome doubling, ASCAT/ASPCF and Battenberg tools.
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// Backing units: ONCO-PURITY-001, ONCO-PLOIDY-001, ONCO-ASCAT-001
//
// Research-grade, alpha, not for clinical or diagnostic use.
using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Infrastructure;
using Seqeron.Genomics.Oncology;

namespace Seqeron.Mcp.Oncology.Tools;

/// <summary>
/// Tumour purity and ploidy, whole-genome doubling, the ASCAT grid search, ASPCF segmentation and the
/// Battenberg sub-clone chain. Bindings over <c>OncologyAnalyzer.CopyNumberPloidy.cs</c> and
/// <c>OncologyAnalyzer.SomaticCalling.cs</c> (units ONCO-PURITY-001, ONCO-PLOIDY-001, ONCO-ASCAT-001).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
public partial class OncologyTools
{
    #region Tumour purity (ONCO-PURITY-001)

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.EstimatePurity(IEnumerable&lt;PurityVariant&gt;)</c>
    /// (<c>src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.SomaticCalling.cs</c>): the
    /// median of the per-variant allele-specific purity inversion
    /// pi = CN_n * v / [m + v * (CN_n - n)] (CNAqc, Antonello et al. 2024, Genome Biology 25(1):38;
    /// Carter et al. 2012, Nature Biotechnology 30(5):413-421).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="variants">The mutations with their multiplicity and segment copy number.</param>
    /// <returns>The median per-variant purity.</returns>
    [McpServerTool(Name = "estimate_purity", Title = "Oncology — Estimate Purity", ReadOnly = true, OpenWorld = false)]
    [Description("Estimate tumour purity from mutations whose multiplicity and segment copy number are known: each variant inverts the allele-frequency model v = m x pi / [CN_n x (1 - pi) + pi x n] and the estimate is their median (CNAqc, Antonello et al. 2024, Genome Biology 25(1):38; Carter et al. 2012, Nature Biotechnology 30(5):413-421)." + ResearchGrade)]
    public static EstimatePurityResult EstimatePurity(
        [Description("Mutations: VAF in [0, 1], multiplicity >= 1 and <= the total copy number, normal copy number > 0 (default 2).")] PurityVariantItem[] variants)
        => new(OncologyAnalyzer.EstimatePurity(ToPurityVariants(variants)));

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.EstimatePurityFromVaf(double)</c>: the clonal heterozygous
    /// diploid special case purity = 2 * VAF (CNAqc).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="vaf">Variant allele frequency of a clonal heterozygous mutation.</param>
    /// <returns>Twice the allele frequency.</returns>
    [McpServerTool(Name = "estimate_purity_from_vaf", Title = "Oncology — Estimate Purity from VAF", ReadOnly = true, OpenWorld = false)]
    [Description("Tumour purity of a single clonal heterozygous mutation in a diploid region: purity = 2 x VAF (CNAqc, Antonello et al. 2024, Genome Biology 25(1):38)." + ResearchGrade)]
    public static EstimatePurityFromVafResult EstimatePurityFromVaf(
        [Description("Variant allele frequency of the mutation, a fraction in [0, 1].")] double vaf)
    {
        RequireFraction(vaf, nameof(vaf));

        return new EstimatePurityFromVafResult(OncologyAnalyzer.EstimatePurityFromVaf(vaf));
    }

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.EstimatePurityFromVAF(IEnumerable&lt;VariantObservation&gt;)</c>:
    /// twice the median VAF of the observations (CNAqc).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="variants">The variant observations with their read counts.</param>
    /// <returns>Twice the median allele frequency.</returns>
    [McpServerTool(Name = "estimate_purity_from_vaf_list", Title = "Oncology — Estimate Purity from VAF List", ReadOnly = true, OpenWorld = false)]
    [Description("Tumour purity from a list of clonal heterozygous mutations: purity = 2 x median VAF of the observations (CNAqc, Antonello et al. 2024, Genome Biology 25(1):38)." + ResearchGrade)]
    public static EstimatePurityFromVafListResult EstimatePurityFromVafList(
        [Description("Variant observations with tumour and normal read counts; at least one is required.")] VariantObservationItem[] variants)
    {
        RequireNotNull(variants, nameof(variants));
        RequireNotEmpty(variants.Length, nameof(variants));

        return new EstimatePurityFromVafListResult(
            OncologyAnalyzer.EstimatePurityFromVAF(ToVariantObservations(variants)));
    }

    #endregion

    #region Tumour ploidy and whole-genome doubling (ONCO-PLOIDY-001)

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.EstimatePloidy(IEnumerable&lt;AlleleSpecificSegment&gt;)</c> and its
    /// probe-count overload (<c>OncologyAnalyzer.CopyNumberPloidy.cs</c>): the length- (or probe-) weighted
    /// mean total copy number of the profile (Patchwork, Mayrhofer et al. 2013, Genome Medicine 5(1):4).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="segments">The allele-specific segments.</param>
    /// <param name="probeCounts">Optional probe count per segment, which replaces the length weighting.</param>
    /// <returns>The weighted mean total copy number.</returns>
    [McpServerTool(Name = "estimate_tumor_ploidy", Title = "Oncology — Estimate Tumor Ploidy", ReadOnly = true, OpenWorld = false)]
    [Description("Tumour ploidy of an allele-specific copy-number profile: the length-weighted mean total copy number sum(CN x length) / sum(length), or the probe-weighted mean when a probe count per segment is given (Patchwork, Mayrhofer et al. 2013, Genome Medicine 5(1):4; ASCAT)." + ResearchGrade)]
    public static EstimateTumorPloidyResult EstimateTumorPloidy(
        [Description("Allele-specific copy-number segments; start < end and copy numbers >= 0.")] AlleleSpecificSegmentItem[] segments,
        [Description("Probe count per segment (>= 1), one per segment; omit for the length weighting.")] int[]? probeCounts = null)
    {
        var library = ToPloidySegments(segments, nameof(segments), requirePositiveLength: true);

        return new EstimateTumorPloidyResult(probeCounts is null
            ? OncologyAnalyzer.EstimatePloidy(library)
            : OncologyAnalyzer.EstimatePloidy(library, probeCounts));
    }

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.DetectWholeGenomeDoubling(IEnumerable&lt;AlleleSpecificSegment&gt;)</c>
    /// and its assembly overload: more than half of the autosomal reference genome at major copy number &gt;= 2
    /// (Bielski et al. 2018, Nature Genetics 50(8):1189-1195; facets-suite <c>is_genome_doubled</c>).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="segments">The allele-specific segments.</param>
    /// <param name="genome">Reference assembly supplying the autosomal genome length.</param>
    /// <returns>Whether the profile is whole-genome doubled.</returns>
    [McpServerTool(Name = "detect_whole_genome_doubling", Title = "Oncology — Detect Whole-Genome Doubling", ReadOnly = true, OpenWorld = false)]
    [Description("Whole-genome-doubling call against a reference assembly: true when segments with MAJOR allele copy number >= 2 cover strictly more than half of the autosomal genome (sum of chr1-22) (Bielski et al. 2018, Nature Genetics 50(8):1189-1195; facets-suite is_genome_doubled)." + ResearchGrade)]
    public static DetectWholeGenomeDoublingResult DetectWholeGenomeDoubling(
        [Description("Allele-specific copy-number segments; start <= end and copy numbers >= 0. An empty profile is not doubled.")] AlleleSpecificSegmentItem[] segments,
        [Description("Reference assembly of the autosomal genome length, case-insensitive: GRCh38 (default) or GRCh37.")] string? genome = null)
        => new(OncologyAnalyzer.DetectWholeGenomeDoubling(
            ToPloidySegments(segments, nameof(segments)),
            ParseEnum(genome, nameof(genome), OncologyAnalyzer.ReferenceGenome.GRCh38)));

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.DetectWholeGenomeDoublingFromSuppliedLength(IEnumerable&lt;AlleleSpecificSegment&gt;)</c>:
    /// the same rule against the interrogated span of the supplied segments
    /// (facets-suite <c>get_sample_genome</c> / <c>is_genome_doubled</c>).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="segments">The allele-specific segments.</param>
    /// <returns>Whether the profile is whole-genome doubled.</returns>
    [McpServerTool(Name = "detect_whole_genome_doubling_supplied_length", Title = "Oncology — Detect Whole-Genome Doubling (Supplied Length)", ReadOnly = true, OpenWorld = false)]
    [Description("Whole-genome-doubling call against the INTERROGATED span instead of a reference assembly: the denominator is per autosome max(end) - min(start) of the supplied segments, so a gap inside a chromosome still counts (facets-suite get_sample_genome; Bielski et al. 2018, Nature Genetics 50(8):1189-1195)." + ResearchGrade)]
    public static DetectWholeGenomeDoublingSuppliedLengthResult DetectWholeGenomeDoublingSuppliedLength(
        [Description("Allele-specific copy-number segments; at least one autosomal segment is required, start <= end and copy numbers >= 0.")] AlleleSpecificSegmentItem[] segments)
        => new(OncologyAnalyzer.DetectWholeGenomeDoublingFromSuppliedLength(
            ToPloidySegments(segments, nameof(segments))));

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.ComputeAscatGenomeMetrics(IEnumerable&lt;AlleleSpecificSegment&gt;)</c>: ASCAT's
    /// <c>ascat.metrics</c> allele modes, WGD status, genomic instability and LOH fraction
    /// (Van Loo et al. 2010, PNAS 107(39):16910-16915; Ross et al. 2021, Bioinformatics 37(13):1909-1911).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="segments">The allele-specific segments.</param>
    /// <returns>The ASCAT genome metrics of the profile.</returns>
    [McpServerTool(Name = "ascat_genome_metrics", Title = "Oncology — ASCAT Genome Metrics", ReadOnly = true, OpenWorld = false)]
    [Description("ASCAT ascat.metrics of an allele-specific profile: the length-weighted modal minor and major allele copy numbers (capped at 5), the whole-genome-doubling status derived from the major mode (0 / 1 / 1+ / NA), the genomic instability GI and the LOH length fraction. Sex chromosomes are excluded (Van Loo et al. 2010, PNAS 107(39):16910-16915; Ross et al. 2021, Bioinformatics 37(13):1909-1911)." + ResearchGrade)]
    public static AscatGenomeMetricsResult AscatGenomeMetrics(
        [Description("Allele-specific copy-number segments; at least one autosomal segment is required, start <= end and copy numbers >= 0.")] AlleleSpecificSegmentItem[] segments)
    {
        var metrics = OncologyAnalyzer.ComputeAscatGenomeMetrics(
            ToPloidySegments(segments, nameof(segments)));

        return new AscatGenomeMetricsResult(
            metrics.ModeMinorAllele,
            metrics.ModeMajorAllele,
            metrics.WgdStatus.ToString(),
            metrics.WgdLabel,
            metrics.GenomicInstability is double instability ? NullIfNotFinite(instability) : null,
            NullIfNotFinite(metrics.LossOfHeterozygosity));
    }

    #endregion

    #region ASCAT purity / ploidy fitting (ONCO-ASCAT-001)

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.DeriveMultiplicity(double, double, int, int)</c>: the mutation multiplicity m
    /// recovered from a VAF at a known purity and allele-specific copy number
    /// (Van Loo et al. 2010, PNAS 107(39):16910-16915).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="vaf">Variant allele frequency of the mutation.</param>
    /// <param name="purity">Tumour purity rho.</param>
    /// <param name="totalCopyNumber">Total copy number of the segment.</param>
    /// <param name="majorCopyNumber">Major allele copy number of the segment.</param>
    /// <returns>The mutation multiplicity.</returns>
    [McpServerTool(Name = "derive_mutation_multiplicity", Title = "Oncology — Derive Mutation Multiplicity", ReadOnly = true, OpenWorld = false)]
    [Description("Recover a mutation's multiplicity (how many tumour copies carry it) from its VAF, the tumour purity and the segment's allele-specific copy number, bounded by the major copy number (Van Loo et al. 2010, PNAS 107(39):16910-16915, ASCAT)." + ResearchGrade)]
    public static DeriveMutationMultiplicityResult DeriveMutationMultiplicity(
        [Description("Variant allele frequency of the mutation, a fraction in [0, 1].")] double vaf,
        [Description("Tumour purity rho in (0, 1].")] double purity,
        [Description("Total copy number of the segment (>= 1).")] int totalCopyNumber,
        [Description("Major allele copy number of the segment (>= 1 and <= the total copy number).")] int majorCopyNumber)
    {
        RequireFraction(vaf, nameof(vaf));
        RequirePurity(purity, nameof(purity));
        RequireAtLeast(totalCopyNumber, 1, nameof(totalCopyNumber));
        RequireAtLeast(majorCopyNumber, 1, nameof(majorCopyNumber));
        if (majorCopyNumber > totalCopyNumber)
        {
            throw new ArgumentException(
                $"The major copy number {majorCopyNumber} cannot exceed the total copy number {totalCopyNumber}.",
                nameof(majorCopyNumber));
        }

        return new DeriveMutationMultiplicityResult(
            OncologyAnalyzer.DeriveMultiplicity(vaf, purity, totalCopyNumber, majorCopyNumber));
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.SegmentAlleleSpecific(IEnumerable&lt;AlleleSpecificLocus&gt;, double, double, int)</c>:
    /// ASCAT's <c>ascat.aspcf</c> at the default penalty 70; the legacy greedy thresholds have no ASPCF
    /// meaning and are ignored by the library (Nilsen et al. 2012, BMC Genomics 13:591;
    /// Van Loo et al. 2010, PNAS 107(39):16910-16915).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="loci">The per-locus logR and BAF measurements.</param>
    /// <param name="logRChangeThreshold">Legacy greedy threshold, ignored by the ASPCF segmentation.</param>
    /// <param name="bafChangeThreshold">Legacy greedy threshold, ignored by the ASPCF segmentation.</param>
    /// <param name="minLociPerSegment">Legacy minimum segment size, ignored by the ASPCF segmentation.</param>
    /// <returns>The segment summaries, in input order.</returns>
    [McpServerTool(Name = "segment_allele_specific", Title = "Oncology — Segment Allele-Specific", ReadOnly = true, OpenWorld = false)]
    [Description("Allele-specific segmentation of a logR / BAF track: runs ASCAT's ascat.aspcf at its default penalty 70 and returns one summary (mean logR, mirrored BAF level) per segment. The legacy greedy thresholds are accepted for compatibility and have no effect on the ASPCF dynamic programme (Nilsen et al. 2012, BMC Genomics 13:591; Van Loo et al. 2010, PNAS 107(39):16910-16915)." + ResearchGrade)]
    public static SegmentAlleleSpecificResult SegmentAlleleSpecific(
        [Description("Per-locus measurements in genome order; logR must be finite and BAF a fraction in [0, 1].")] AlleleSpecificLocusItem[] loci,
        [Description("Legacy greedy logR threshold; ignored by the ASPCF segmentation (default 0.5).")] double logRChangeThreshold = 0.5,
        [Description("Legacy greedy BAF threshold; ignored by the ASPCF segmentation (library default 0.1).")] double bafChangeThreshold = 0.1,
        [Description("Legacy minimum loci per segment; ignored by the ASPCF segmentation (library default 1).")] int minLociPerSegment = 1)
        => new(ToSegmentSummaryItems(OncologyAnalyzer.SegmentAlleleSpecific(
            ToLoci(loci, nameof(loci)), logRChangeThreshold, bafChangeThreshold, minLociPerSegment)));

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.SegmentAlleleSpecificAspcf(IEnumerable&lt;AlleleSpecificLocus&gt;, IReadOnlyList&lt;bool&gt;, AscatMaleXGenotyping, double)</c>
    /// and its germline-only overload: ASCAT's <c>ascat.aspcf</c> with the per-locus segmented logR/BAF
    /// (Nilsen et al. 2012, BMC Genomics 13:591; Van Loo et al. 2010, PNAS 107(39):16910-16915).
    /// The seed is required because the male X non-PAR re-genotyping of
    /// <c>AscatMaleXGenotyping.DefaultSeed()</c> is the wall clock (Evidence D-5 / ASM-7).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="loci">The per-locus logR and BAF measurements.</param>
    /// <param name="penalty">ASPCF penalty gamma per breakpoint.</param>
    /// <param name="seed">R <c>set.seed</c> value of the male X non-PAR re-genotyping.</param>
    /// <param name="germlineHeterozygous">Germline genotype per locus, or null for all heterozygous.</param>
    /// <param name="sexModel">Sex model of the male X non-PAR re-genotyping, or null for none.</param>
    /// <param name="germlineBaf">Germline BAF per locus of the re-genotyping, or null.</param>
    /// <returns>The segmentation: loci, genotypes, segmented logR/BAF and segments.</returns>
    [McpServerTool(Name = "segment_allele_specific_aspcf", Title = "Oncology — Segment Allele-Specific (ASPCF)", ReadOnly = true, OpenWorld = false)]
    [Description("ASCAT ascat.aspcf allele-specific piecewise-constant fitting of one sample: returns the per-locus segmented logR and BAF plus the segments. Germline-homozygous loci are averaged into the logR only, and with a sex model the male X non-PAR loci are re-genotyped from the seeded R random stream (Nilsen et al. 2012, BMC Genomics 13:591; Van Loo et al. 2010, PNAS 107(39):16910-16915)." + ResearchGrade)]
    public static AspcfSegmentationItem SegmentAlleleSpecificAspcf(
        [Description("Per-locus measurements in genome order; logR finite or NaN (R's NA) and BAF a fraction in [0, 1] or NaN.")] AlleleSpecificLocusItem[] loci,
        [Description("ASPCF penalty gamma per breakpoint (> 0, finite); ASCAT's default is 70.")] double penalty,
        [Description("R set.seed value of the male X non-PAR re-genotyping; required, because the library default is the wall clock.")] int seed,
        [Description("Germline genotype per locus (true = heterozygous), one per locus; omit for all heterozygous.")] bool[]? germlineHeterozygous = null,
        [Description("Sex model of the male X non-PAR re-genotyping (gender XX or XY with an optional interval); omit for no re-genotyping.")] AscatSexModelItem? sexModel = null,
        [Description("Germline BAF per locus used by the re-genotyping, one per locus; omit for ASCAT's sample() branch.")] double[]? germlineBaf = null)
    {
        var library = ToLoci(loci, nameof(loci));
        RequirePositive(penalty, nameof(penalty));
        bool[] genotypes = germlineHeterozygous ?? AllHeterozygous(library.Length);

        OncologyAnalyzer.AspcfSegmentation segmentation = sexModel is null
            ? OncologyAnalyzer.SegmentAlleleSpecificAspcf(library, genotypes, penalty)
            : OncologyAnalyzer.SegmentAlleleSpecificAspcf(
                library,
                genotypes,
                new OncologyAnalyzer.AscatMaleXGenotyping(ToSexModel(sexModel, nameof(sexModel)), seed, germlineBaf),
                penalty);

        return ToAspcfSegmentationItem(segmentation);
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.SegmentAlleleSpecificAspcfSamples(IReadOnlyList&lt;AspcfSampleInput&gt;, int?, double)</c>:
    /// <c>ascat.aspcf</c> over several samples that share ONE seeded random stream
    /// (VanLoo-lab/ascat <c>ascat.aspcf.R</c>; Ross et al. 2021, Bioinformatics 37(13):1909-1911).
    /// The seed is required because the library default is the wall clock (Evidence D-5 / ASM-7).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="samples">The samples in ASCAT's <c>selectsamples</c> order.</param>
    /// <param name="seed">R <c>set.seed</c> value, set once before the sample loop.</param>
    /// <param name="penalty">ASPCF penalty gamma, shared by all samples.</param>
    /// <returns>One segmentation per sample, in input order.</returns>
    [McpServerTool(Name = "segment_allele_specific_aspcf_samples", Title = "Oncology — Segment Allele-Specific (ASPCF, Samples)", ReadOnly = true, OpenWorld = false)]
    [Description("ASCAT ascat.aspcf over several samples in one call: each sample is segmented as the single-sample tool, but the male X non-PAR re-genotyping of all samples draws from ONE R random stream in sample order, so a later male sample continues where the previous one stopped (VanLoo-lab/ascat ascat.aspcf.R; Ross et al. 2021, Bioinformatics 37(13):1909-1911)." + ResearchGrade)]
    public static IReadOnlyList<AspcfSegmentationItem> SegmentAlleleSpecificAspcfSamples(
        [Description("The samples, each with its loci and one germline genotype per locus, in ASCAT's selectsamples order.")] AspcfSampleInputItem[] samples,
        [Description("R set.seed value, set once before the sample loop; required, because the library default is the wall clock.")] int seed,
        [Description("ASPCF penalty gamma per breakpoint (> 0, finite), shared by all samples; ASCAT's default is 70.")] double penalty = 70.0)
    {
        RequireNotNull(samples, nameof(samples));
        RequirePositive(penalty, nameof(penalty));

        var segmentations = OncologyAnalyzer.SegmentAlleleSpecificAspcfSamples(
            ToAspcfSampleInputs(samples, nameof(samples)), seed, penalty);

        var items = new AspcfSegmentationItem[segmentations.Count];
        for (int i = 0; i < items.Length; i++)
        {
            items[i] = ToAspcfSegmentationItem(segmentations[i]);
        }

        return items;
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.SegmentAlleleSpecificAsMultiPcf(IReadOnlyList&lt;IReadOnlyList&lt;AlleleSpecificLocus&gt;&gt;, IReadOnlyList&lt;bool&gt;?, double, AsMultiPcfOptions?)</c>:
    /// ASCAT's joint multi-sample <c>ascat.asmultipcf</c> (Nilsen et al. 2012, BMC Genomics 13:591;
    /// Ross et al. 2021, Bioinformatics 37(13):1909-1911).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="samples">The cohort: one locus list per sample over the same probe set.</param>
    /// <param name="germlineHeterozygous">One shared germline genotype per probe, or null for all heterozygous.</param>
    /// <param name="penalty">Joint PCF penalty gamma.</param>
    /// <param name="options">Sample weights, algorithm and refinement.</param>
    /// <returns>One segmentation per sample, in input order.</returns>
    [McpServerTool(Name = "segment_allele_specific_as_multipcf", Title = "Oncology — Segment Allele-Specific (asmultipcf)", ReadOnly = true, OpenWorld = false)]
    [Description("ASCAT ascat.asmultipcf: JOINT allele-specific segmentation of a cohort over one shared probe set, so every sample receives the same breakpoints. At least two samples are required and every sample must carry the same probes (Nilsen et al. 2012, BMC Genomics 13:591; Ross et al. 2021, Bioinformatics 37(13):1909-1911)." + ResearchGrade)]
    public static IReadOnlyList<AspcfSegmentationItem> SegmentAlleleSpecificAsMultipcf(
        [Description("One locus list per sample, all over the same probe set and in genome order; at least two samples.")] IReadOnlyList<AlleleSpecificLocusItem>[] samples,
        [Description("One shared germline genotype per probe (true = heterozygous); omit for all heterozygous.")] bool[]? germlineHeterozygous = null,
        [Description("Joint PCF penalty gamma per breakpoint (> 0, finite); ASCAT's default is 70.")] double penalty = 70.0,
        [Description("Optional sample weights (length S or 2S, non-negative), PCF algorithm (Exact or Fast) and breakpoint refinement.")] AsMultipcfOptionsItem? options = null)
    {
        RequireNotNull(samples, nameof(samples));
        RequirePositive(penalty, nameof(penalty));

        var cohort = new IReadOnlyList<OncologyAnalyzer.AlleleSpecificLocus>[samples.Length];
        for (int s = 0; s < samples.Length; s++)
        {
            RequireNotNull(samples[s], nameof(samples));
            cohort[s] = ToLoci(samples[s], nameof(samples));
        }

        var segmentations = OncologyAnalyzer.SegmentAlleleSpecificAsMultiPcf(
            cohort, germlineHeterozygous, penalty, ToAsMultiPcfOptions(options, nameof(options)));

        var items = new AspcfSegmentationItem[segmentations.Count];
        for (int i = 0; i < items.Length; i++)
        {
            items[i] = ToAspcfSegmentationItem(segmentations[i]);
        }

        return items;
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.FitPurityPloidy(IReadOnlyList&lt;AlleleSpecificSegmentSummary&gt;, AscatSexModel, …)</c>
    /// and its sex-model-free overload: ASCAT's grid search over purity and ploidy
    /// (Van Loo et al. 2010, PNAS 107(39):16910-16915, <c>ascat.runAscat</c>).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="segments">The segment summaries to fit.</param>
    /// <param name="sexModel">Optional sex model; the library default is a female sample.</param>
    /// <param name="purityMin">Lower bound of the purity grid.</param>
    /// <param name="purityMax">Upper bound of the purity grid.</param>
    /// <param name="purityStep">Step of the purity grid.</param>
    /// <param name="ploidyMin">Lower bound of the ploidy grid.</param>
    /// <param name="ploidyMax">Upper bound of the ploidy grid.</param>
    /// <param name="ploidyStep">Step of the ploidy grid.</param>
    /// <param name="gamma">ASCAT gamma (the sequencing default is 1).</param>
    /// <returns>The fitted purity, ploidy, goodness of fit and integer segments.</returns>
    [McpServerTool(Name = "fit_purity_ploidy", Title = "Oncology — Fit Purity and Ploidy", ReadOnly = true, OpenWorld = false)]
    [Description("ASCAT grid search for tumour purity and ploidy over segment summaries: scores every (rho, psi) of the grid by the distance of the implied allele copy numbers to whole numbers and returns the best solution with its goodness of fit and integer allele-specific segments (Van Loo et al. 2010, PNAS 107(39):16910-16915, ascat.runAscat)." + ResearchGrade)]
    public static PurityPloidyFitItem FitPurityPloidy(
        [Description("Segment summaries with a locus count >= 1, a finite logR and a BAF in [0, 1]; at least one segment.")] AlleleSpecificSegmentSummaryItem[] segments,
        [Description("Sex model (gender XX or XY with an optional X non-PAR interval); omit for ASCAT's female default.")] AscatSexModelItem? sexModel = null,
        [Description("Lower bound of the purity grid (library default 0.1).")] double purityMin = 0.1,
        [Description("Upper bound of the purity grid (library default 1.05).")] double purityMax = 1.05,
        [Description("Step of the purity grid (> 0; library default 0.01).")] double purityStep = 0.01,
        [Description("Lower bound of the ploidy grid (library default 1.5).")] double ploidyMin = 1.5,
        [Description("Upper bound of the ploidy grid (library default 5.5).")] double ploidyMax = 5.5,
        [Description("Step of the ploidy grid (> 0; library default 0.05).")] double ploidyStep = 0.05,
        [Description("ASCAT gamma, the fraction of the logR shift a copy-number change produces (> 0; sequencing default 1).")] double gamma = 1.0)
    {
        var library = ToSegmentSummaries(segments, nameof(segments));
        RequireGrid(purityMin, purityMax, purityStep, nameof(purityMin), nameof(purityMax), nameof(purityStep));
        RequireGrid(ploidyMin, ploidyMax, ploidyStep, nameof(ploidyMin), nameof(ploidyMax), nameof(ploidyStep));
        RequirePositive(gamma, nameof(gamma));

        return ToPurityPloidyFitItem(sexModel is null
            ? OncologyAnalyzer.FitPurityPloidy(
                library, purityMin, purityMax, purityStep, ploidyMin, ploidyMax, ploidyStep, gamma)
            : OncologyAnalyzer.FitPurityPloidy(
                library, ToSexModel(sexModel, nameof(sexModel)),
                purityMin, purityMax, purityStep, ploidyMin, ploidyMax, ploidyStep, gamma));
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.EvaluatePurityPloidy(IReadOnlyList&lt;AlleleSpecificSegmentSummary&gt;, AscatSexModel, double, double, double)</c>
    /// and its sex-model-free overload: ASCAT's <c>rho_manual</c> / <c>psi_manual</c> path
    /// (Van Loo et al. 2010, PNAS 107(39):16910-16915).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="segments">The segment summaries to score.</param>
    /// <param name="purity">The purity rho to score at.</param>
    /// <param name="ploidy">The ploidy psi to score at.</param>
    /// <param name="sexModel">Optional sex model; the library default is a female sample.</param>
    /// <param name="gamma">ASCAT gamma (the sequencing default is 1).</param>
    /// <returns>The integer segments and the goodness of fit at that (rho, psi).</returns>
    [McpServerTool(Name = "evaluate_purity_ploidy", Title = "Oncology — Evaluate Purity and Ploidy", ReadOnly = true, OpenWorld = false)]
    [Description("Score ONE purity / ploidy pair instead of searching: ASCAT's manual (rho, psi) path returns the implied integer allele-specific segments and the goodness of fit at that pair, so a caller-supplied solution can be checked (Van Loo et al. 2010, PNAS 107(39):16910-16915, ascat.runAscat rho_manual / psi_manual)." + ResearchGrade)]
    public static PurityPloidyFitItem EvaluatePurityPloidy(
        [Description("Segment summaries with a locus count >= 1, a finite logR and a BAF in [0, 1]; at least one segment.")] AlleleSpecificSegmentSummaryItem[] segments,
        [Description("Tumour purity rho in (0, 1].")] double purity,
        [Description("Tumour ploidy psi (> 0).")] double ploidy,
        [Description("Sex model (gender XX or XY with an optional X non-PAR interval); omit for ASCAT's female default.")] AscatSexModelItem? sexModel = null,
        [Description("ASCAT gamma (> 0; sequencing default 1).")] double gamma = 1.0)
    {
        var library = ToSegmentSummaries(segments, nameof(segments));
        RequirePurity(purity, nameof(purity));
        RequirePositive(ploidy, nameof(ploidy));
        RequirePositive(gamma, nameof(gamma));

        return ToPurityPloidyFitItem(sexModel is null
            ? OncologyAnalyzer.EvaluatePurityPloidy(library, purity, ploidy, gamma)
            : OncologyAnalyzer.EvaluatePurityPloidy(
                library, ToSexModel(sexModel, nameof(sexModel)), purity, ploidy, gamma));
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.FitPurityPloidyFromAspcf(AspcfSegmentation, AscatSexModel, …)</c> and its
    /// sex-model-free overload: the ASCAT grid search on the heterozygous probes of an ASPCF segmentation
    /// (Van Loo et al. 2010, PNAS 107(39):16910-16915, <c>ascat.runAscat</c>).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="segmentation">An ASPCF segmentation, as returned by the segmentation tools.</param>
    /// <param name="sexModel">Optional sex model; the library default is a female sample.</param>
    /// <param name="purityMin">Lower bound of the purity grid.</param>
    /// <param name="purityMax">Upper bound of the purity grid.</param>
    /// <param name="purityStep">Step of the purity grid.</param>
    /// <param name="ploidyMin">Lower bound of the ploidy grid.</param>
    /// <param name="ploidyMax">Upper bound of the ploidy grid.</param>
    /// <param name="ploidyStep">Step of the ploidy grid.</param>
    /// <param name="gamma">ASCAT gamma (the sequencing default is 1).</param>
    /// <returns>The fitted purity, ploidy, goodness of fit and integer segments.</returns>
    [McpServerTool(Name = "fit_purity_ploidy_from_aspcf", Title = "Oncology — Fit Purity and Ploidy (ASPCF)", ReadOnly = true, OpenWorld = false)]
    [Description("ASCAT grid search for purity and ploidy directly on an ASPCF segmentation: the objective runs over the germline-heterozygous autosomal probes that carry a segmented BAF, exactly as ascat.runAscat does after ascat.aspcf. Feed back a segmentation returned by segment_allele_specific_aspcf, _samples or _as_multipcf (Van Loo et al. 2010, PNAS 107(39):16910-16915)." + ResearchGrade)]
    public static PurityPloidyFitItem FitPurityPloidyFromAspcf(
        [Description("An ASPCF segmentation as returned by the segmentation tools, fed back unchanged.")] AspcfSegmentationItem segmentation,
        [Description("Sex model (gender XX or XY with an optional X non-PAR interval); omit for ASCAT's female default.")] AscatSexModelItem? sexModel = null,
        [Description("Lower bound of the purity grid (library default 0.1).")] double purityMin = 0.1,
        [Description("Upper bound of the purity grid (library default 1.05).")] double purityMax = 1.05,
        [Description("Step of the purity grid (> 0; library default 0.01).")] double purityStep = 0.01,
        [Description("Lower bound of the ploidy grid (library default 1.5).")] double ploidyMin = 1.5,
        [Description("Upper bound of the ploidy grid (library default 5.5).")] double ploidyMax = 5.5,
        [Description("Step of the ploidy grid (> 0; library default 0.05).")] double ploidyStep = 0.05,
        [Description("ASCAT gamma (> 0; sequencing default 1).")] double gamma = 1.0)
    {
        var library = ToAspcfSegmentation(segmentation, nameof(segmentation));
        RequireGrid(purityMin, purityMax, purityStep, nameof(purityMin), nameof(purityMax), nameof(purityStep));
        RequireGrid(ploidyMin, ploidyMax, ploidyStep, nameof(ploidyMin), nameof(ploidyMax), nameof(ploidyStep));
        RequirePositive(gamma, nameof(gamma));

        return ToPurityPloidyFitItem(sexModel is null
            ? OncologyAnalyzer.FitPurityPloidyFromAspcf(
                library, purityMin, purityMax, purityStep, ploidyMin, ploidyMax, ploidyStep, gamma)
            : OncologyAnalyzer.FitPurityPloidyFromAspcf(
                library, ToSexModel(sexModel, nameof(sexModel)),
                purityMin, purityMax, purityStep, ploidyMin, ploidyMax, ploidyStep, gamma));
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.EvaluatePurityPloidyFromAspcf(AspcfSegmentation, AscatSexModel, double, double, double)</c>
    /// and its sex-model-free overload: ASCAT's manual (rho, psi) path on an ASPCF segmentation
    /// (Van Loo et al. 2010, PNAS 107(39):16910-16915).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="segmentation">An ASPCF segmentation, as returned by the segmentation tools.</param>
    /// <param name="purity">The purity rho to score at.</param>
    /// <param name="ploidy">The ploidy psi to score at.</param>
    /// <param name="sexModel">Optional sex model; the library default is a female sample.</param>
    /// <param name="gamma">ASCAT gamma (the sequencing default is 1).</param>
    /// <returns>The integer segments and the goodness of fit at that (rho, psi).</returns>
    [McpServerTool(Name = "evaluate_purity_ploidy_from_aspcf", Title = "Oncology — Evaluate Purity and Ploidy (ASPCF)", ReadOnly = true, OpenWorld = false)]
    [Description("Score ONE purity / ploidy pair on an ASPCF segmentation: ASCAT's manual (rho, psi) path returns the implied integer allele-specific segments and the goodness of fit, so a caller-supplied solution can be checked against the segmentation it came from (Van Loo et al. 2010, PNAS 107(39):16910-16915)." + ResearchGrade)]
    public static PurityPloidyFitItem EvaluatePurityPloidyFromAspcf(
        [Description("An ASPCF segmentation as returned by the segmentation tools, fed back unchanged.")] AspcfSegmentationItem segmentation,
        [Description("Tumour purity rho in (0, 1].")] double purity,
        [Description("Tumour ploidy psi (> 0).")] double ploidy,
        [Description("Sex model (gender XX or XY with an optional X non-PAR interval); omit for ASCAT's female default.")] AscatSexModelItem? sexModel = null,
        [Description("ASCAT gamma (> 0; sequencing default 1).")] double gamma = 1.0)
    {
        var library = ToAspcfSegmentation(segmentation, nameof(segmentation));
        RequirePurity(purity, nameof(purity));
        RequirePositive(ploidy, nameof(ploidy));
        RequirePositive(gamma, nameof(gamma));

        return ToPurityPloidyFitItem(sexModel is null
            ? OncologyAnalyzer.EvaluatePurityPloidyFromAspcf(library, purity, ploidy, gamma)
            : OncologyAnalyzer.EvaluatePurityPloidyFromAspcf(
                library, ToSexModel(sexModel, nameof(sexModel)), purity, ploidy, gamma));
    }

    #endregion

    #region Battenberg sub-clonal copy number (ONCO-ASCAT-001)

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.FitSubclonalCopyNumber(IReadOnlyList&lt;AlleleSpecificSegmentSummary&gt;, double, double, double)</c>:
    /// Battenberg's <c>determine_copynumber</c> mixture of the nearest edge of the copy-number square
    /// (Nik-Zainal et al. 2012, Cell 149(5):994-1007).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="segments">The segment summaries to fit.</param>
    /// <param name="purity">Tumour purity rho.</param>
    /// <param name="ploidy">Tumour ploidy psi_t.</param>
    /// <param name="gamma">ASCAT gamma (the sequencing default is 1).</param>
    /// <returns>One fit per segment, in input order.</returns>
    [McpServerTool(Name = "fit_subclonal_copy_number", Title = "Oncology — Fit Sub-clonal Copy Number", ReadOnly = true, OpenWorld = false)]
    [Description("Battenberg determine_copynumber on segment summaries: a segment within maxdist 0.01 of a whole-number corner is called clonal with cell fraction 1, otherwise it is a mixture of the two states of the NEAREST EDGE of the copy-number square (the states differ in one allele), with their cell fractions (Nik-Zainal et al. 2012, Cell 149(5):994-1007)." + ResearchGrade)]
    public static IReadOnlyList<SubclonalSegmentFitItem> FitSubclonalCopyNumber(
        [Description("Segment summaries with a locus count >= 1, a finite logR and a BAF in [0, 1].")] AlleleSpecificSegmentSummaryItem[] segments,
        [Description("Tumour purity rho in (0, 1].")] double purity,
        [Description("Tumour ploidy psi_t (> 0).")] double ploidy,
        [Description("ASCAT gamma (> 0; sequencing default 1).")] double gamma = 1.0)
    {
        var library = ToSegmentSummaries(segments, nameof(segments), requireNonEmpty: false);
        RequirePurity(purity, nameof(purity));
        RequirePositive(ploidy, nameof(ploidy));
        RequirePositive(gamma, nameof(gamma));

        var fits = OncologyAnalyzer.FitSubclonalCopyNumber(library, purity, ploidy, gamma);
        var items = new SubclonalSegmentFitItem[fits.Count];
        for (int i = 0; i < items.Length; i++)
        {
            items[i] = ToSubclonalSegmentFitItem(fits[i]);
        }

        return items;
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.FitSubclonalCopyNumberWithSnpTest(IReadOnlyList&lt;SubclonalSegmentSnpBafs&gt;, double, double, double, double, double)</c>:
    /// the same fit with Battenberg's per-SNP t-test against the nearest clonal BAF level
    /// (Nik-Zainal et al. 2012, Cell 149(5):994-1007).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="segments">The segments with their phased SNP BAFs.</param>
    /// <param name="purity">Tumour purity rho.</param>
    /// <param name="ploidy">Tumour ploidy psi_t.</param>
    /// <param name="gamma">ASCAT gamma.</param>
    /// <param name="significanceLevel">Battenberg <c>siglevel</c>.</param>
    /// <param name="maxBafDistance">Battenberg <c>maxdist</c>.</param>
    /// <returns>One tested fit per segment, in input order.</returns>
    [McpServerTool(Name = "fit_subclonal_copy_number_snp_test", Title = "Oncology — Fit Sub-clonal Copy Number (SNP Test)", ReadOnly = true, OpenWorld = false)]
    [Description("Battenberg determine_copynumber with the per-SNP t-test: the segment's phased SNP BAFs are tested against the BAF the nearest clonal state would produce, and only a p-value at or below siglevel (0.05) makes the segment sub-clonal, which can override the maxdist rule in either direction (Nik-Zainal et al. 2012, Cell 149(5):994-1007)." + ResearchGrade)]
    public static IReadOnlyList<SubclonalSegmentTestedFitItem> FitSubclonalCopyNumberSnpTest(
        [Description("Segments with their phased SNP BAFs; each needs at least one BAF in [0, 1].")] SubclonalSegmentSnpBafsItem[] segments,
        [Description("Tumour purity rho in (0, 1].")] double purity,
        [Description("Tumour ploidy psi_t (> 0).")] double ploidy,
        [Description("ASCAT gamma (> 0; sequencing default 1).")] double gamma = 1.0,
        [Description("Battenberg siglevel, the t-test cut-off (default 0.05).")] double significanceLevel = 0.05,
        [Description("Battenberg maxdist, the BAF distance within which a segment is clonal (default 0.01).")] double maxBafDistance = OncologyAnalyzer.BattenbergMaxBafDistance)
    {
        var library = ToSnpBafSegments(segments, nameof(segments));
        RequirePurity(purity, nameof(purity));
        RequirePositive(ploidy, nameof(ploidy));
        RequirePositive(gamma, nameof(gamma));
        RequireFinite(significanceLevel, nameof(significanceLevel));
        RequireFinite(maxBafDistance, nameof(maxBafDistance));

        var fits = OncologyAnalyzer.FitSubclonalCopyNumberWithSnpTest(
            library, purity, ploidy, gamma, significanceLevel, maxBafDistance);
        var items = new SubclonalSegmentTestedFitItem[fits.Count];
        for (int i = 0; i < items.Length; i++)
        {
            items[i] = new SubclonalSegmentTestedFitItem(
                ToSubclonalSegmentFitItem(fits[i].Fit), fits[i].PValue);
        }

        return items;
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.FitSubclonalCopyNumberWithBootstrap(IReadOnlyList&lt;SubclonalSegmentSnpBafs&gt;, double, double, int, double, double, double, int)</c>:
    /// the Battenberg sub-clone table with its six alternative solutions and the bootstrapped cell fractions
    /// (Nik-Zainal et al. 2012, Cell 149(5):994-1007). The seed is required because the library resamples
    /// (Evidence D-5 / ASM-7).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="segments">The segments with their phased SNP BAFs.</param>
    /// <param name="purity">Tumour purity rho.</param>
    /// <param name="ploidy">Tumour ploidy psi_t.</param>
    /// <param name="seed">R <c>set.seed</c> value of the bootstrap.</param>
    /// <param name="gamma">ASCAT gamma.</param>
    /// <param name="significanceLevel">Battenberg <c>siglevel</c>.</param>
    /// <param name="maxBafDistance">Battenberg <c>maxdist</c>.</param>
    /// <param name="permutations">Battenberg <c>noperms</c>.</param>
    /// <returns>One sub-clone call per segment, in input order.</returns>
    [McpServerTool(Name = "fit_subclonal_copy_number_bootstrap", Title = "Oncology — Fit Sub-clonal Copy Number (Bootstrap)", ReadOnly = true, OpenWorld = false)]
    [Description("Battenberg determine_copynumber with the bootstrap: returns the sub-clone table - p-value, BAF, total copy number and the six alternative solutions A-F, each with its two states, cell fractions, analytic and bootstrap standard deviations and the 95 % interval of the first fraction. An unreachable solution is NA in R and reaches the model as null (Nik-Zainal et al. 2012, Cell 149(5):994-1007)." + ResearchGrade)]
    public static IReadOnlyList<BattenbergSegmentCallItem> FitSubclonalCopyNumberBootstrap(
        [Description("Segments with their phased SNP BAFs; each needs at least one BAF in [0, 1], because the bootstrap resamples them.")] IReadOnlyList<SubclonalSegmentSnpBafsItem> segments,
        [Description("Tumour purity rho in (0, 1].")] double purity,
        [Description("Tumour ploidy psi_t (> 0).")] double ploidy,
        [Description("R set.seed value of the bootstrap; required, so that two identical calls give identical results.")] int seed,
        [Description("ASCAT gamma (> 0; sequencing default 1).")] double gamma = 1.0,
        [Description("Battenberg siglevel, the t-test cut-off (default 0.05).")] double significanceLevel = 0.05,
        [Description("Battenberg maxdist, the BAF distance within which a segment is clonal (default 0.01).")] double maxBafDistance = OncologyAnalyzer.BattenbergMaxBafDistance,
        [Description("Battenberg noperms, the number of bootstrap resamples (>= 1; default 1000).")] int permutations = OncologyAnalyzer.BattenbergDefaultPermutations)
    {
        var library = ToSnpBafSegments(segments, nameof(segments));
        RequirePurity(purity, nameof(purity));
        RequirePositive(ploidy, nameof(ploidy));
        RequirePositive(gamma, nameof(gamma));
        RequireFinite(significanceLevel, nameof(significanceLevel));
        RequireFinite(maxBafDistance, nameof(maxBafDistance));
        RequireAtLeast(permutations, 1, nameof(permutations));

        return ToSegmentCallItems(OncologyAnalyzer.FitSubclonalCopyNumberWithBootstrap(
            library, purity, ploidy, seed, gamma, significanceLevel, maxBafDistance, permutations));
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.SegmentPhasedBaf(IReadOnlyList&lt;PhasedBafSnp&gt;, BattenbergPhasedSegmentationOptions?)</c>:
    /// Battenberg's <c>segment.baf.phased</c> haplotype-block correction and PCF segmentation
    /// (Nik-Zainal et al. 2012, Cell 149(5):994-1007; Nilsen et al. 2012, BMC Genomics 13:591).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="snps">The phased SNPs in genome order.</param>
    /// <param name="options">PCF penalties, minimum segment sizes and the segment BAF statistic.</param>
    /// <returns>Every SNP with its corrected BAF and its segment's BAF level.</returns>
    [McpServerTool(Name = "segment_phased_baf", Title = "Oncology — Segment Phased BAF", ReadOnly = true, OpenWorld = false)]
    [Description("Battenberg segment.baf.phased: corrects the phased BAFs block by block (a block whose mean sits below 0.5 is mirrored), segments them with the PCF dynamic programme and gives every SNP its segment's BAF level (BAFseg) (Nik-Zainal et al. 2012, Cell 149(5):994-1007; Nilsen et al. 2012, BMC Genomics 13:591)." + ResearchGrade)]
    public static IReadOnlyList<PhasedBafSegmentedSnpItem> SegmentPhasedBaf(
        [Description("Phased SNPs in genome order; each BAF is a fraction in [0, 1].")] PhasedBafSnpItem[] snps,
        [Description("Optional PCF options: gamma, phaseGamma, kmin, phaseKmin, noSegmentation, the segment BAF statistic (Median, Mean, MedianUnlessExtreme) and prior breakpoints.")] BattenbergPhasedSegmentationOptionsItem? options = null)
        => ToSegmentedSnpItems(OncologyAnalyzer.SegmentPhasedBaf(
            ToPhasedBafSnps(snps, nameof(snps)),
            ToPhasedSegmentationOptions(options, nameof(options))));

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.BuildBattenbergSegments(IReadOnlyList&lt;PhasedBafSegmentedSnp&gt;, IReadOnlyList&lt;LogRProbe&gt;)</c>:
    /// the segment construction of Battenberg's <c>determine_copynumber</c>
    /// (Nik-Zainal et al. 2012, Cell 149(5):994-1007).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="segmentedSnps">The segmented SNPs of <c>segment_phased_baf</c>.</param>
    /// <param name="logR">The logR probes of the same sample.</param>
    /// <returns>One segment per BAFseg run, with its phased SNP BAFs.</returns>
    [McpServerTool(Name = "build_battenberg_segments", Title = "Oncology — Build Battenberg Segments", ReadOnly = true, OpenWorld = false)]
    [Description("Turn segmented SNPs and logR probes into Battenberg segments: one segment per run of equal BAFseg within a chromosome, carrying the mean logR of the probes inside it (infinite probes are dropped, a segment with no usable probe gets logR 0) and the segment's phased SNP BAFs (Nik-Zainal et al. 2012, Cell 149(5):994-1007)." + ResearchGrade)]
    public static IReadOnlyList<SubclonalSegmentSnpBafsItem> BuildBattenbergSegments(
        [Description("Segmented SNPs as returned by segment_phased_baf; BAFs are fractions in [0, 1].")] IReadOnlyList<PhasedBafSegmentedSnpItem> segmentedSnps,
        [Description("LogR probes of the same sample, in genome order.")] IReadOnlyList<LogRProbeItem> logR)
    {
        var segments = OncologyAnalyzer.BuildBattenbergSegments(
            ToSegmentedSnps(segmentedSnps, nameof(segmentedSnps)), ToLogRProbes(logR, nameof(logR)));

        var items = new SubclonalSegmentSnpBafsItem[segments.Count];
        for (int i = 0; i < items.Length; i++)
        {
            items[i] = new SubclonalSegmentSnpBafsItem(
                ToSegmentSummaryItem(segments[i].Segment), segments[i].PhasedSnpBafs);
        }

        return items;
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.MergeBattenbergSegments(IReadOnlyList&lt;BattenbergSegmentCall&gt;, IReadOnlyList&lt;PhasedBafSegmentedSnp&gt;, IReadOnlyList&lt;LogRProbe&gt;, double, double, double, BattenbergSegmentBafOption)</c>:
    /// Battenberg's <c>merge_segments</c> (Nik-Zainal et al. 2012, Cell 149(5):994-1007).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="calls">The sub-clone calls to merge.</param>
    /// <param name="segmentedSnps">The segmented SNPs of the same sample.</param>
    /// <param name="logR">The logR probes of the same sample.</param>
    /// <param name="purity">Tumour purity rho.</param>
    /// <param name="ploidy">Tumour ploidy psi_t.</param>
    /// <param name="gamma">ASCAT gamma.</param>
    /// <param name="bafOption">The segment BAF statistic.</param>
    /// <returns>The merged segments and the rewritten segmented SNPs.</returns>
    [McpServerTool(Name = "merge_battenberg_segments", Title = "Oncology — Merge Battenberg Segments", ReadOnly = true, OpenWorld = false)]
    [Description("Battenberg merge_segments: neighbouring segments that carry the same clonal solution, or whose sub-clonal cell fractions do not differ by the t-test, are merged when they lie close enough together, and the merged rows get a recomputed BAF and logR while keeping the FIRST segment's solution (Nik-Zainal et al. 2012, Cell 149(5):994-1007)." + ResearchGrade)]
    public static BattenbergSegmentMergeItem MergeBattenbergSegments(
        [Description("Sub-clone calls as returned by fit_subclonal_copy_number_bootstrap, fed back unchanged.")] IReadOnlyList<BattenbergSegmentCallItem> calls,
        [Description("Segmented SNPs of the same sample, as returned by segment_phased_baf.")] IReadOnlyList<PhasedBafSegmentedSnpItem> segmentedSnps,
        [Description("LogR probes of the same sample, in genome order.")] IReadOnlyList<LogRProbeItem> logR,
        [Description("Tumour purity rho in (0, 1].")] double purity,
        [Description("Tumour ploidy psi_t (> 0).")] double ploidy,
        [Description("ASCAT gamma (> 0; sequencing default 1).")] double gamma = 1.0,
        [Description("Segment BAF statistic, case-insensitive: Median, Mean or MedianUnlessExtreme (default).")] string? bafOption = null)
    {
        var libraryCalls = ToSegmentCalls(calls, nameof(calls));
        var snps = ToSegmentedSnps(segmentedSnps, nameof(segmentedSnps));
        var probes = ToLogRProbes(logR, nameof(logR));
        RequirePurity(purity, nameof(purity));
        RequirePositive(ploidy, nameof(ploidy));
        RequirePositive(gamma, nameof(gamma));

        return ToSegmentMergeItem(OncologyAnalyzer.MergeBattenbergSegments(
            libraryCalls, snps, probes, purity, ploidy, gamma,
            ParseEnum(bafOption, nameof(bafOption), OncologyAnalyzer.BattenbergSegmentBafOption.MedianUnlessExtreme)));
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.MaskHighCopyNumberSegments(IReadOnlyList&lt;BattenbergSegmentCall&gt;, IReadOnlyList&lt;PhasedBafSegmentedSnp&gt;, int)</c>:
    /// Battenberg's <c>mask_high_cn_segments</c> (Nik-Zainal et al. 2012, Cell 149(5):994-1007).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="calls">The sub-clone calls to mask.</param>
    /// <param name="segmentedSnps">The segmented SNPs of the same sample.</param>
    /// <param name="maxAllowedState">Battenberg <c>max_allowed_state</c>.</param>
    /// <returns>The flagged calls, the SNPs with the masked BAFseg removed and the masked count and size.</returns>
    [McpServerTool(Name = "mask_high_copy_number_segments", Title = "Oncology — Mask High Copy-Number Segments", ReadOnly = true, OpenWorld = false)]
    [Description("Battenberg mask_high_cn_segments: a segment whose copy number exceeds max_allowed_state (default 250) is flagged, its copy numbers become NA (null) while the cell fractions are kept, and the SNPs inside the half-open masked range lose their BAFseg; the masked segment count and total masked length are reported (Nik-Zainal et al. 2012, Cell 149(5):994-1007)." + ResearchGrade)]
    public static BattenbergHighCopyNumberMaskItem MaskHighCopyNumberSegments(
        [Description("Sub-clone calls as returned by the Battenberg fitting tools, fed back unchanged.")] IReadOnlyList<BattenbergSegmentCallItem> calls,
        [Description("Segmented SNPs of the same sample.")] IReadOnlyList<PhasedBafSegmentedSnpItem> segmentedSnps,
        [Description("Battenberg max_allowed_state, the highest copy number kept (>= 1; default 250).")] int maxAllowedState = OncologyAnalyzer.BattenbergMaxAllowedState)
    {
        var libraryCalls = ToSegmentCalls(calls, nameof(calls));
        var snps = ToSegmentedSnps(segmentedSnps, nameof(segmentedSnps));
        RequireAtLeast(maxAllowedState, 1, nameof(maxAllowedState));

        return ToHighCopyNumberMaskItem(
            OncologyAnalyzer.MaskHighCopyNumberSegments(libraryCalls, snps, maxAllowedState));
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.CallBattenbergSubclones(IReadOnlyList&lt;PhasedBafSegmentedSnp&gt;, IReadOnlyList&lt;LogRProbe&gt;, double, double, int, …)</c>:
    /// Battenberg's <c>callSubclones</c> driver, which chains the fit, the merge, a second fit and the
    /// masking on ONE seeded random stream (Nik-Zainal et al. 2012, Cell 149(5):994-1007). The seed is
    /// required because the library default is the wall clock (Evidence D-5 / ASM-7).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="segmentedSnps">The segmented SNPs of <c>segment_phased_baf</c>.</param>
    /// <param name="logR">The logR probes of the same sample.</param>
    /// <param name="purity">Tumour purity rho.</param>
    /// <param name="ploidy">Tumour ploidy psi_t.</param>
    /// <param name="seed">R <c>set.seed</c> value, set once before the whole chain.</param>
    /// <param name="gamma">ASCAT gamma.</param>
    /// <param name="significanceLevel">Battenberg <c>siglevel</c>.</param>
    /// <param name="maxBafDistance">Battenberg <c>maxdist</c>.</param>
    /// <param name="permutations">Battenberg <c>noperms</c>.</param>
    /// <param name="maxAllowedState">Battenberg <c>max_allowed_state</c>.</param>
    /// <param name="bafOption">The segment BAF statistic.</param>
    /// <returns>The first pass, the merge, the masking and the final sub-clone table.</returns>
    [McpServerTool(Name = "call_battenberg_subclones", Title = "Oncology — Call Battenberg Subclones", ReadOnly = true, OpenWorld = false)]
    [Description("Battenberg callSubclones end to end: builds the segments, fits them with the bootstrap, merges neighbouring segments, fits the merged segments on the SAME continued random stream and masks the high-copy-number segments, returning every intermediate step beside the final sub-clone table (Nik-Zainal et al. 2012, Cell 149(5):994-1007)." + ResearchGrade)]
    public static BattenbergSubcloneCallsItem CallBattenbergSubclones(
        [Description("Segmented SNPs as returned by segment_phased_baf.")] IReadOnlyList<PhasedBafSegmentedSnpItem> segmentedSnps,
        [Description("LogR probes of the same sample, in genome order.")] IReadOnlyList<LogRProbeItem> logR,
        [Description("Tumour purity rho in (0, 1].")] double purity,
        [Description("Tumour ploidy psi_t (> 0).")] double ploidy,
        [Description("R set.seed value, set once before the whole chain; required, because the library default is the wall clock.")] int seed,
        [Description("ASCAT gamma (> 0; sequencing default 1).")] double gamma = 1.0,
        [Description("Battenberg siglevel, the t-test cut-off (default 0.05).")] double significanceLevel = 0.05,
        [Description("Battenberg maxdist, the BAF distance within which a segment is clonal (default 0.01).")] double maxBafDistance = OncologyAnalyzer.BattenbergMaxBafDistance,
        [Description("Battenberg noperms, the number of bootstrap resamples (>= 1; default 1000).")] int permutations = OncologyAnalyzer.BattenbergDefaultPermutations,
        [Description("Battenberg max_allowed_state, the highest copy number kept (>= 1; default 250).")] int maxAllowedState = OncologyAnalyzer.BattenbergMaxAllowedState,
        [Description("Segment BAF statistic, case-insensitive: Median, Mean or MedianUnlessExtreme (default).")] string? bafOption = null)
    {
        var snps = ToSegmentedSnps(segmentedSnps, nameof(segmentedSnps));
        var probes = ToLogRProbes(logR, nameof(logR));
        RequirePurity(purity, nameof(purity));
        RequirePositive(ploidy, nameof(ploidy));
        RequirePositive(gamma, nameof(gamma));
        RequireFinite(significanceLevel, nameof(significanceLevel));
        RequireFinite(maxBafDistance, nameof(maxBafDistance));
        RequireAtLeast(permutations, 1, nameof(permutations));
        RequireAtLeast(maxAllowedState, 1, nameof(maxAllowedState));

        var calls = OncologyAnalyzer.CallBattenbergSubclones(
            snps, probes, purity, ploidy, seed, gamma, significanceLevel, maxBafDistance, permutations,
            maxAllowedState,
            ParseEnum(bafOption, nameof(bafOption), OncologyAnalyzer.BattenbergSegmentBafOption.MedianUnlessExtreme));

        var mask = ToHighCopyNumberMaskItem(calls.Mask);

        return new BattenbergSubcloneCallsItem(
            ToSegmentCallItems(calls.InitialCalls), ToSegmentMergeItem(calls.Merge), mask, mask.Calls);
    }

    #endregion

    #region CNAqc peak analyses and BMix (ONCO-PURITY-001)

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.AnalyzePurityPeaks(IEnumerable&lt;PurityPeakMutation&gt;, double, PurityPeakOptions?)</c>:
    /// CNAqc's <c>analyze_peaks</c> over the five simple clonal karyotypes
    /// (Antonello et al. 2024, Genome Biology 25(1):38).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="mutations">The mutations with their karyotype.</param>
    /// <param name="purity">The purity under QC.</param>
    /// <param name="options">CNAqc's gates, bands and matching strategy.</param>
    /// <returns>The per-karyotype peak analysis and every expected peak with its match.</returns>
    [McpServerTool(Name = "analyze_purity_peaks", Title = "Oncology — Analyze Purity Peaks", ReadOnly = true, OpenWorld = false)]
    [Description("CNAqc analyze_peaks: for each of the five simple clonal karyotypes (1:0, 1:1, 2:0, 2:1, 2:2) the expected VAF peaks v_m = m x pi / [CN_n x (1 - pi) + pi x n] are compared with the peaks of the mutations' VAF density inside the band delta_m = 2 x m x epsilon / (2 + pi x (ploidy - 2))^2, which QCs the supplied purity (Antonello et al. 2024, Genome Biology 25(1):38)." + ResearchGrade)]
    public static AnalyzePurityPeaksResult AnalyzePurityPeaks(
        [Description("Mutations with their karyotype; VAF in [0, 1] and major >= minor >= 0.")] PurityPeakMutationItem[] mutations,
        [Description("The tumour purity under QC, in (0, 1].")] double purity,
        [Description("Optional CNAqc options: karyotypes, minimum karyotype size and count, purity error, VAF tolerance, kernel adjustment, matching strategy and mixture peaks.")] PurityPeakOptionsItem? options = null)
    {
        var library = ToPurityPeakMutations(mutations, nameof(mutations));
        RequirePurity(purity, nameof(purity));

        var analysis = OncologyAnalyzer.AnalyzePurityPeaks(
            library, purity, ToPurityPeakOptions(options, nameof(options)));

        return new AnalyzePurityPeaksResult(
            analysis.Purity,
            analysis.Score,
            analysis.Pass,
            [.. analysis.Karyotypes.Select(ToPurityPeakKaryotypeItem)],
            [.. analysis.Matches.Select(ToPurityPeakMatchItem)]);
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.AnalyzeComplexKaryotypePeaks(IEnumerable&lt;PurityPeakMutation&gt;, double, PurityPeakOptions?)</c>:
    /// CNAqc's <c>analyze_peaks_general</c> over the karyotypes that are not simple clonal ones
    /// (Antonello et al. 2024, Genome Biology 25(1):38).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="mutations">The mutations with their karyotype.</param>
    /// <param name="purity">The purity under QC.</param>
    /// <param name="options">CNAqc's gates and bands.</param>
    /// <returns>The per-karyotype analysis and every expected peak.</returns>
    [McpServerTool(Name = "analyze_complex_karyotype_peaks", Title = "Oncology — Analyze Complex Karyotype Peaks", ReadOnly = true, OpenWorld = false)]
    [Description("CNAqc analyze_peaks_general: the peak analysis of the COMPLEX karyotypes, i.e. every karyotype other than 1:0, 1:1, 2:0, 2:1 and 2:2, whose expected peaks run over every multiplicity up to the major copy number (Antonello et al. 2024, Genome Biology 25(1):38)." + ResearchGrade)]
    public static AnalyzeComplexKaryotypePeaksResult AnalyzeComplexKaryotypePeaks(
        [Description("Mutations with their karyotype; VAF in [0, 1] and major >= minor >= 0.")] PurityPeakMutationItem[] mutations,
        [Description("The tumour purity under QC, in (0, 1].")] double purity,
        [Description("Optional CNAqc options: minimum karyotype size and count, purity error, VAF tolerance and kernel adjustment.")] PurityPeakOptionsItem? options = null)
    {
        var library = ToPurityPeakMutations(mutations, nameof(mutations));
        RequirePurity(purity, nameof(purity));

        var analysis = OncologyAnalyzer.AnalyzeComplexKaryotypePeaks(
            library, purity, ToPurityPeakOptions(options, nameof(options)));

        return new AnalyzeComplexKaryotypePeaksResult(
            analysis.Purity,
            analysis.Ran,
            [.. analysis.Karyotypes.Select(ToComplexKaryotypePeakResultItem)],
            [.. analysis.ExpectedPeaks.Select(ToComplexKaryotypeExpectedPeakItem)]);
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.AnalyzeSubclonalPurityPeaks(IEnumerable&lt;SubclonalPeakSegment&gt;, double, SubclonalPeakOptions?)</c>:
    /// CNAqc's <c>analyze_peaks_subclonal</c> (Antonello et al. 2024, Genome Biology 25(1):38).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="segments">The sub-clonal segments with their mutation VAFs.</param>
    /// <param name="purity">The purity under QC.</param>
    /// <param name="options">CNAqc's gate, band and starting state.</param>
    /// <returns>One analysis per analysed segment.</returns>
    [McpServerTool(Name = "analyze_subclonal_purity_peaks", Title = "Oncology — Analyze Sub-clonal Purity Peaks", ReadOnly = true, OpenWorld = false)]
    [Description("CNAqc analyze_peaks_subclonal: on a segment that carries two sub-clonal karyotypes, the candidate evolutionary models (linear orderings and the branching one) each predict VAF peaks, which are matched against the segment's VAF density and ranked by the matched proportion (Antonello et al. 2024, Genome Biology 25(1):38)." + ResearchGrade)]
    public static IReadOnlyList<SubclonalSegmentPeakResultItem> AnalyzeSubclonalPurityPeaks(
        [Description("Sub-clonal segments: two simple clonal karyotypes, the first subclone's CCF in (0, 1) and the mutation VAFs in [0, 1].")] SubclonalPeakSegmentItem[] segments,
        [Description("The tumour purity under QC, in (0, 1].")] double purity,
        [Description("Optional CNAqc options: minimum mutations, epsilon, kernel adjustment and the ancestral starting state.")] SubclonalPeakOptionsItem? options = null)
    {
        var library = ToSubclonalPeakSegments(segments, nameof(segments));
        RequirePurity(purity, nameof(purity));

        var results = OncologyAnalyzer.AnalyzeSubclonalPurityPeaks(
            library, purity, ToSubclonalPeakOptions(options, nameof(options)));

        return [.. results.Select(ToSubclonalSegmentPeakResultItem)];
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.FitBinomialMixture(IReadOnlyList&lt;int&gt;, IReadOnlyList&lt;int&gt;, int, IReadOnlyList&lt;int&gt;?)</c>:
    /// BMix's binomial mixture fit with ICL selection (Caravagna et al., BMix <c>bmixfit</c>). The seed is
    /// required because the k-means starts are random (Evidence D-5 / ASM-7).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="alternateReads">Alternate read count per mutation.</param>
    /// <param name="depths">Sequencing depth per mutation.</param>
    /// <param name="seed">R <c>set.seed</c> value of the k-means starts.</param>
    /// <param name="components">The component counts to try (BMix <c>K.Binomials</c>).</param>
    /// <returns>The ICL-selected fit and the whole grid, with null where a fit was dropped.</returns>
    [McpServerTool(Name = "fit_binomial_mixture", Title = "Oncology — Fit Binomial Mixture", ReadOnly = true, OpenWorld = false)]
    [Description("BMix binomial mixture of read counts: fits a K-component binomial mixture for every requested K by expectation maximisation from k-means starts and selects the K with the best integrated complete likelihood (ICL); a K that R's kmeans cannot start is reported as a missing grid entry (BMix bmixfit, Caravagna et al.)." + ResearchGrade)]
    public static FitBinomialMixtureResult FitBinomialMixture(
        [Description("Alternate read count per mutation (>= 0 and <= its depth).")] int[] alternateReads,
        [Description("Sequencing depth per mutation (> 0), one per alternate count.")] int[] depths,
        [Description("R set.seed value of the k-means starts; required, so that two identical calls give identical results.")] int seed,
        [Description("Component counts to try (BMix K.Binomials, each >= 1); omit for the library's default grid.")] int[]? components = null)
    {
        RequireNotNull(alternateReads, nameof(alternateReads));
        RequireNotNull(depths, nameof(depths));

        // BMix reads one (NV, DP) pair per mutation with 1 <= DP and 0 <= NV <= DP (ONCO-PURITY-001, BMix
        // bmixfit); the library reports a violation as ArgumentOutOfRangeException, which is not an MCP
        // tool error, so the tool checks the same contract itself (INV-4).
        if (alternateReads.Length != depths.Length)
        {
            throw new ArgumentException(
                $"One depth per alternate count is needed (got {alternateReads.Length} and {depths.Length}).",
                nameof(depths));
        }

        for (int i = 0; i < depths.Length; i++)
        {
            if (depths[i] < 1 || alternateReads[i] < 0 || alternateReads[i] > depths[i])
            {
                throw new ArgumentException(
                    $"Each mutation needs 1 <= DP and 0 <= NV <= DP (got NV {alternateReads[i]}, DP {depths[i]}).",
                    nameof(depths));
            }
        }

        if (components is not null)
        {
            foreach (int k in components)
            {
                RequireAtLeast(k, 1, nameof(components));
            }
        }

        (OncologyAnalyzer.BinomialMixtureFit best, var grid) =
            OncologyAnalyzer.FitBinomialMixture(alternateReads, depths, seed, components);

        return new FitBinomialMixtureResult(
            ToBinomialMixtureFitItem(best)!,
            [.. grid.Select(ToBinomialMixtureFitItem)]);
    }

    #endregion

    #region Argument shaping

    private static OncologyAnalyzer.PurityVariant[] ToPurityVariants(PurityVariantItem[] variants)
    {
        RequireNotNull(variants, nameof(variants));
        RequireNotEmpty(variants.Length, nameof(variants));

        var library = new OncologyAnalyzer.PurityVariant[variants.Length];
        for (int i = 0; i < variants.Length; i++)
        {
            PurityVariantItem variant = variants[i];
            RequireNotNull(variant, nameof(variants));
            RequireFraction(variant.Vaf, nameof(variants));
            RequireAtLeast(variant.Multiplicity, 1, nameof(variants));
            if (variant.Multiplicity > variant.TumorTotalCopyNumber)
            {
                throw new ArgumentException(
                    $"The multiplicity {variant.Multiplicity} cannot exceed the total copy number " +
                    $"{variant.TumorTotalCopyNumber}.",
                    nameof(variants));
            }

            RequireAtLeast(variant.NormalCopyNumber, 1, nameof(variants));
            library[i] = new OncologyAnalyzer.PurityVariant(
                variant.Vaf, variant.Multiplicity, variant.TumorTotalCopyNumber)
            {
                NormalCopyNumber = variant.NormalCopyNumber,
            };
        }

        return library;
    }

    private static OncologyAnalyzer.AlleleSpecificSegment[] ToPloidySegments(
        AlleleSpecificSegmentItem[] segments, string parameterName, bool requirePositiveLength = false)
    {
        RequireNotNull(segments, parameterName);

        var library = new OncologyAnalyzer.AlleleSpecificSegment[segments.Length];
        for (int i = 0; i < segments.Length; i++)
        {
            AlleleSpecificSegmentItem segment = segments[i];
            RequireNotNull(segment, parameterName);
            RequireSymbol(segment.Chromosome, parameterName);
            if (segment.End < segment.Start || (requirePositiveLength && segment.End <= segment.Start))
            {
                throw new ArgumentException(
                    $"A segment needs start {(requirePositiveLength ? "<" : "<=")} end " +
                    $"(got {segment.Start}-{segment.End}).",
                    parameterName);
            }

            RequireNonNegative(segment.MajorCopyNumber, parameterName);
            RequireNonNegative(segment.MinorCopyNumber, parameterName);
            library[i] = new OncologyAnalyzer.AlleleSpecificSegment(
                segment.Chromosome, segment.Start, segment.End,
                segment.MajorCopyNumber, segment.MinorCopyNumber);
        }

        return library;
    }

    private static OncologyAnalyzer.AlleleSpecificLocus[] ToLoci(
        IReadOnlyList<AlleleSpecificLocusItem> loci, string parameterName)
    {
        RequireNotNull(loci, parameterName);

        var library = new OncologyAnalyzer.AlleleSpecificLocus[loci.Count];
        for (int i = 0; i < library.Length; i++)
        {
            AlleleSpecificLocusItem locus = loci[i];
            RequireNotNull(locus, parameterName);
            RequireSymbol(locus.Chromosome, parameterName);
            if (double.IsInfinity(locus.LogR))
            {
                throw new ArgumentException(
                    $"A locus logR must be finite or NaN (R's NA), got {locus.LogR}.", parameterName);
            }

            if (!double.IsNaN(locus.Baf) && locus.Baf is < 0.0 or > 1.0)
            {
                throw new ArgumentException(
                    $"A locus BAF is a fraction in [0, 1] (got {locus.Baf}).", parameterName);
            }

            library[i] = new OncologyAnalyzer.AlleleSpecificLocus(
                locus.Chromosome, locus.Position, locus.LogR, locus.Baf);
        }

        return library;
    }

    private static OncologyAnalyzer.AlleleSpecificSegmentSummary[] ToSegmentSummaries(
        IReadOnlyList<AlleleSpecificSegmentSummaryItem> segments, string parameterName, bool requireNonEmpty = true)
    {
        RequireNotNull(segments, parameterName);
        if (requireNonEmpty)
        {
            RequireNotEmpty(segments.Count, parameterName);
        }

        var library = new OncologyAnalyzer.AlleleSpecificSegmentSummary[segments.Count];
        for (int i = 0; i < library.Length; i++)
        {
            library[i] = ToSegmentSummary(segments[i], parameterName);
        }

        return library;
    }

    private static OncologyAnalyzer.AlleleSpecificSegmentSummary ToSegmentSummary(
        AlleleSpecificSegmentSummaryItem segment, string parameterName)
    {
        RequireNotNull(segment, parameterName);
        RequireSymbol(segment.Chromosome, parameterName);
        RequireAtLeast(segment.LocusCount, 1, parameterName);
        RequireFinite(segment.MeanLogR, parameterName);
        if (!double.IsNaN(segment.MeanBaf) && segment.MeanBaf is < 0.0 or > 1.0)
        {
            throw new ArgumentException(
                $"A segment BAF is a fraction in [0, 1] (got {segment.MeanBaf}).", parameterName);
        }

        return new OncologyAnalyzer.AlleleSpecificSegmentSummary(
            segment.Chromosome, segment.Start, segment.End,
            segment.MeanLogR, segment.MeanBaf, segment.LocusCount);
    }

    private static OncologyAnalyzer.AscatSexModel ToSexModel(AscatSexModelItem sexModel, string parameterName)
    {
        RequireNotNull(sexModel, parameterName);
        var gender = ParseEnum<OncologyAnalyzer.AscatGender>(sexModel.Gender, parameterName);
        if (sexModel.XNonParStart is not long start || sexModel.XNonParEnd is not long end)
        {
            return new OncologyAnalyzer.AscatSexModel(gender);
        }

        if (start > end)
        {
            throw new ArgumentException(
                $"The X non-PAR interval needs start <= end (got {start}-{end}).", parameterName);
        }

        return new OncologyAnalyzer.AscatSexModel(gender, (start, end));
    }

    private static OncologyAnalyzer.AspcfSampleInput[] ToAspcfSampleInputs(
        AspcfSampleInputItem[] samples, string parameterName)
    {
        var library = new OncologyAnalyzer.AspcfSampleInput[samples.Length];
        for (int i = 0; i < samples.Length; i++)
        {
            AspcfSampleInputItem? sample = samples[i];
            if (sample is null)
            {
                // The library reports a null sample as an ArgumentException naming its index.
                library[i] = null!;
                continue;
            }

            RequireNotNull(sample.GermlineHeterozygous, parameterName);
            library[i] = new OncologyAnalyzer.AspcfSampleInput(
                ToLoci(sample.Loci, parameterName), sample.GermlineHeterozygous)
            {
                SexModel = sample.SexModel is null ? null : ToSexModel(sample.SexModel, parameterName),
                GermlineBaf = sample.GermlineBaf,
            };
        }

        return library;
    }

    private static OncologyAnalyzer.AsMultiPcfOptions? ToAsMultiPcfOptions(
        AsMultipcfOptionsItem? options, string parameterName)
    {
        if (options is null)
        {
            return null;
        }

        if (options.SampleWeights is { } weights)
        {
            foreach (double weight in weights)
            {
                RequireFinite(weight, parameterName);
                if (weight < 0.0)
                {
                    throw new ArgumentException(
                        $"A sample weight is non-negative (got {weight}).", parameterName);
                }
            }
        }

        return new OncologyAnalyzer.AsMultiPcfOptions
        {
            SampleWeights = options.SampleWeights,
            Algorithm = ParseEnum(
                options.Algorithm, parameterName, OncologyAnalyzer.AsMultiPcfAlgorithm.Exact),
            Refine = options.Refine,
        };
    }

    private static OncologyAnalyzer.AspcfSegmentation ToAspcfSegmentation(
        AspcfSegmentationItem segmentation, string parameterName)
    {
        RequireNotNull(segmentation, parameterName);
        RequireNotNull(segmentation.GermlineHeterozygous, parameterName);
        RequireNotNull(segmentation.SegmentedLogR, parameterName);
        RequireNotNull(segmentation.SegmentedBaf, parameterName);
        RequireNotNull(segmentation.Segments, parameterName);

        var loci = ToLoci(segmentation.Loci, parameterName);
        if (segmentation.GermlineHeterozygous.Count != loci.Length
            || segmentation.SegmentedLogR.Count != loci.Length
            || segmentation.SegmentedBaf.Count != loci.Length)
        {
            throw new ArgumentException(
                "A segmentation carries one germline genotype, one segmented logR and one segmented BAF per locus.",
                parameterName);
        }

        var segments = new OncologyAnalyzer.AspcfSegment[segmentation.Segments.Count];
        for (int i = 0; i < segments.Length; i++)
        {
            AspcfSegmentItem segment = segmentation.Segments[i];
            RequireNotNull(segment, parameterName);
            RequireSymbol(segment.Chromosome, parameterName);
            segments[i] = new OncologyAnalyzer.AspcfSegment(
                segment.Chromosome, segment.Start, segment.End, segment.MeanLogR,
                segment.MeanBaf ?? double.NaN, segment.LocusCount, segment.HeterozygousLocusCount);
        }

        return new OncologyAnalyzer.AspcfSegmentation(
            loci,
            [.. segmentation.GermlineHeterozygous],
            [.. segmentation.SegmentedLogR],
            [.. segmentation.SegmentedBaf],
            segments);
    }

    private static OncologyAnalyzer.SubclonalSegmentSnpBafs[] ToSnpBafSegments(
        IReadOnlyList<SubclonalSegmentSnpBafsItem> segments, string parameterName)
    {
        RequireNotNull(segments, parameterName);

        var library = new OncologyAnalyzer.SubclonalSegmentSnpBafs[segments.Count];
        for (int i = 0; i < library.Length; i++)
        {
            SubclonalSegmentSnpBafsItem segment = segments[i];
            RequireNotNull(segment, parameterName);
            // A segment may carry no phased SNP BAF at all: Battenberg's determine_copynumber takes
            // sd(BAFke) = NA for fewer than two SNPs and sets pval = 0 (ONCO-ASCAT-001 Evidence F39,
            // R/fitcopynumber.R), which the backing unit implements and documents ("may be empty").
            RequireNotNull(segment.PhasedSnpBafs, parameterName);
            foreach (double baf in segment.PhasedSnpBafs)
            {
                if (baf is < 0.0 or > 1.0)
                {
                    throw new ArgumentException(
                        $"A phased SNP BAF is a fraction in [0, 1] (got {baf}).", parameterName);
                }
            }

            library[i] = new OncologyAnalyzer.SubclonalSegmentSnpBafs(
                ToSegmentSummary(segment.Segment, parameterName), segment.PhasedSnpBafs);
        }

        return library;
    }

    private static OncologyAnalyzer.PhasedBafSnp[] ToPhasedBafSnps(
        IReadOnlyList<PhasedBafSnpItem> snps, string parameterName)
    {
        RequireNotNull(snps, parameterName);

        var library = new OncologyAnalyzer.PhasedBafSnp[snps.Count];
        for (int i = 0; i < library.Length; i++)
        {
            PhasedBafSnpItem snp = snps[i];
            RequireNotNull(snp, parameterName);
            RequireSymbol(snp.Chromosome, parameterName);
            if (snp.Baf is < 0.0 or > 1.0)
            {
                throw new ArgumentException(
                    $"A phased BAF is a fraction in [0, 1] (got {snp.Baf}).", parameterName);
            }

            library[i] = new OncologyAnalyzer.PhasedBafSnp(snp.Chromosome, snp.Position, snp.Baf);
        }

        return library;
    }

    private static OncologyAnalyzer.PhasedBafSegmentedSnp[] ToSegmentedSnps(
        IReadOnlyList<PhasedBafSegmentedSnpItem> snps, string parameterName)
    {
        RequireNotNull(snps, parameterName);

        var library = new OncologyAnalyzer.PhasedBafSegmentedSnp[snps.Count];
        for (int i = 0; i < library.Length; i++)
        {
            PhasedBafSegmentedSnpItem snp = snps[i];
            RequireNotNull(snp, parameterName);
            RequireSymbol(snp.Chromosome, parameterName);
            RequireBafOrNa(snp.Baf, parameterName);
            RequireBafOrNa(snp.BafPhased, parameterName);
            RequireBafOrNa(snp.BafSegment, parameterName);
            library[i] = new OncologyAnalyzer.PhasedBafSegmentedSnp(
                snp.Chromosome, snp.Position, snp.Baf, snp.BafPhased, snp.BafSegment);
        }

        return library;
    }

    private static OncologyAnalyzer.LogRProbe[] ToLogRProbes(
        IReadOnlyList<LogRProbeItem> probes, string parameterName)
    {
        RequireNotNull(probes, parameterName);

        var library = new OncologyAnalyzer.LogRProbe[probes.Count];
        for (int i = 0; i < library.Length; i++)
        {
            LogRProbeItem probe = probes[i];
            RequireNotNull(probe, parameterName);
            RequireSymbol(probe.Chromosome, parameterName);
            library[i] = new OncologyAnalyzer.LogRProbe(probe.Chromosome, probe.Position, probe.LogR);
        }

        return library;
    }

    private static OncologyAnalyzer.BattenbergPhasedSegmentationOptions? ToPhasedSegmentationOptions(
        BattenbergPhasedSegmentationOptionsItem? options, string parameterName)
    {
        if (options is null)
        {
            return null;
        }

        RequireFinite(options.Gamma, parameterName);
        RequireFinite(options.PhaseGamma, parameterName);
        RequireAtLeast(options.Kmin, 1, parameterName);
        RequireAtLeast(options.PhaseKmin, 1, parameterName);

        var breakpoints = options.PriorBreakpoints is null
            ? Array.Empty<OncologyAnalyzer.BattenbergPriorBreakpoint>()
            : [.. options.PriorBreakpoints.Select(b =>
            {
                RequireNotNull(b, parameterName);
                RequireSymbol(b.Chromosome, parameterName);
                return new OncologyAnalyzer.BattenbergPriorBreakpoint(b.Chromosome, b.Position);
            })];

        return new OncologyAnalyzer.BattenbergPhasedSegmentationOptions
        {
            Gamma = options.Gamma,
            PhaseGamma = options.PhaseGamma,
            Kmin = options.Kmin,
            PhaseKmin = options.PhaseKmin,
            NoSegmentation = options.NoSegmentation,
            SegmentBafOption = ParseEnum(
                options.SegmentBafOption, parameterName,
                OncologyAnalyzer.BattenbergSegmentBafOption.MedianUnlessExtreme),
            PriorBreakpoints = breakpoints,
        };
    }

    private static OncologyAnalyzer.BattenbergSegmentCall[] ToSegmentCalls(
        IReadOnlyList<BattenbergSegmentCallItem> calls, string parameterName)
    {
        RequireNotNull(calls, parameterName);

        var library = new OncologyAnalyzer.BattenbergSegmentCall[calls.Count];
        for (int i = 0; i < library.Length; i++)
        {
            BattenbergSegmentCallItem call = calls[i];
            RequireNotNull(call, parameterName);
            RequireNotNull(call.Solutions, parameterName);
            library[i] = new OncologyAnalyzer.BattenbergSegmentCall(
                ToSubclonalSegmentFit(call.Fit, parameterName),
                call.PValue,
                call.Baf,
                call.TotalCopyNumber,
                [.. call.Solutions.Select(s =>
                {
                    RequireNotNull(s, parameterName);
                    return new OncologyAnalyzer.BattenbergSubclonalSolution(
                        s.MajorCopyNumber1, s.MinorCopyNumber1, s.Fraction1 ?? double.NaN,
                        s.MajorCopyNumber2, s.MinorCopyNumber2, s.Fraction2 ?? double.NaN,
                        s.FractionSd ?? double.NaN, s.FractionBootstrapSd ?? double.NaN,
                        s.Fraction1Lower ?? double.NaN, s.Fraction1Upper ?? double.NaN);
                })])
            {
                IsMasked = call.IsMasked,
            };
        }

        return library;
    }

    private static OncologyAnalyzer.SubclonalSegmentFit ToSubclonalSegmentFit(
        SubclonalSegmentFitItem fit, string parameterName)
    {
        RequireNotNull(fit, parameterName);
        RequireNotNull(fit.PrimaryState, parameterName);

        return new OncologyAnalyzer.SubclonalSegmentFit(
            ToSegmentSummary(fit.Segment, parameterName),
            new OncologyAnalyzer.SubclonalCopyNumberState(
                fit.PrimaryState.MajorCopyNumber, fit.PrimaryState.MinorCopyNumber,
                fit.PrimaryState.CellFraction),
            fit.SecondaryState is null
                ? null
                : new OncologyAnalyzer.SubclonalCopyNumberState(
                    fit.SecondaryState.MajorCopyNumber, fit.SecondaryState.MinorCopyNumber,
                    fit.SecondaryState.CellFraction),
            fit.IsSubclonal);
    }

    private static OncologyAnalyzer.PurityPeakMutation[] ToPurityPeakMutations(
        PurityPeakMutationItem[] mutations, string parameterName)
    {
        RequireNotNull(mutations, parameterName);

        var library = new OncologyAnalyzer.PurityPeakMutation[mutations.Length];
        for (int i = 0; i < library.Length; i++)
        {
            PurityPeakMutationItem mutation = mutations[i];
            RequireNotNull(mutation, parameterName);
            RequireFraction(mutation.Vaf, parameterName);
            RequireNonNegative(mutation.MinorCopyNumber, parameterName);
            RequireNonNegative(mutation.MajorCopyNumber, parameterName);
            if (mutation.MajorCopyNumber < mutation.MinorCopyNumber)
            {
                throw new ArgumentException(
                    $"A karyotype needs major >= minor (got {mutation.MajorCopyNumber}:{mutation.MinorCopyNumber}).",
                    parameterName);
            }

            RequireNonNegative(mutation.AlternateReads, parameterName);
            RequireNonNegative(mutation.Depth, parameterName);
            library[i] = new OncologyAnalyzer.PurityPeakMutation(
                mutation.Vaf, mutation.MajorCopyNumber, mutation.MinorCopyNumber)
            {
                AlternateReads = mutation.AlternateReads,
                Depth = mutation.Depth,
            };
        }

        return library;
    }

    private static OncologyAnalyzer.PurityPeakOptions? ToPurityPeakOptions(
        PurityPeakOptionsItem? options, string parameterName)
    {
        if (options is null)
        {
            return null;
        }

        RequireUnitInterval(options.MinKaryotypeSize, parameterName);
        RequireNonNegative(options.MinAbsoluteKaryotypeMutations, parameterName);
        RequireBelowOne(options.PurityError, parameterName);
        RequireUnitInterval(options.VafTolerance, parameterName);
        RequirePositive(options.KernelAdjust, parameterName);
        RequireUnitInterval(options.MinVaf, parameterName);
        RequireAtLeast(options.BootstrapCount, 1, parameterName);

        var library = new OncologyAnalyzer.PurityPeakOptions
        {
            MinKaryotypeSize = options.MinKaryotypeSize,
            MinAbsoluteKaryotypeMutations = options.MinAbsoluteKaryotypeMutations,
            PurityError = options.PurityError,
            VafTolerance = options.VafTolerance,
            KernelAdjust = options.KernelAdjust,
            MatchingStrategy = ParseEnum(
                options.MatchingStrategy, parameterName, OncologyAnalyzer.PurityPeakMatchingStrategy.Closest),
            MinVaf = options.MinVaf,
            LegacyDensityCoordinates = options.LegacyDensityCoordinates,
            FitMixturePeaks = options.FitMixturePeaks,
            BootstrapCount = options.BootstrapCount,
            Seed = options.Seed,
        };

        if (options.Karyotypes is { } karyotypes)
        {
            library = library with
            {
                Karyotypes = [.. karyotypes.Select(k =>
                {
                    RequireNotNull(k, parameterName);
                    return (k.Major, k.Minor);
                })],
            };
        }

        if (options.MixturePeaks is { } mixture)
        {
            var peaks = new Dictionary<(int Major, int Minor), IReadOnlyList<double>>();
            foreach (MixturePeaksItem entry in mixture)
            {
                RequireNotNull(entry, parameterName);
                RequireNotNull(entry.Peaks, parameterName);
                peaks[(entry.Major, entry.Minor)] = entry.Peaks;
            }

            library = library with { MixturePeaks = peaks };
        }

        return library;
    }

    private static OncologyAnalyzer.SubclonalPeakSegment[] ToSubclonalPeakSegments(
        SubclonalPeakSegmentItem[] segments, string parameterName)
    {
        RequireNotNull(segments, parameterName);

        var library = new OncologyAnalyzer.SubclonalPeakSegment[segments.Length];
        for (int i = 0; i < library.Length; i++)
        {
            SubclonalPeakSegmentItem segment = segments[i];
            RequireNotNull(segment, parameterName);
            RequireSymbol(segment.Chromosome, parameterName);
            RequireNotNull(segment.Vafs, parameterName);
            if (segment.Ccf is <= 0.0 or >= 1.0 || !double.IsFinite(segment.Ccf))
            {
                throw new ArgumentException(
                    $"The first subclone's cell fraction is in (0, 1) (got {segment.Ccf}).", parameterName);
            }

            foreach (double vaf in segment.Vafs)
            {
                RequireFraction(vaf, parameterName);
            }

            library[i] = new OncologyAnalyzer.SubclonalPeakSegment(
                segment.Chromosome, segment.Start, segment.End,
                segment.MajorCopyNumber, segment.MinorCopyNumber,
                segment.SecondMajorCopyNumber, segment.SecondMinorCopyNumber,
                segment.Ccf, segment.Vafs);
        }

        return library;
    }

    private static OncologyAnalyzer.SubclonalPeakOptions? ToSubclonalPeakOptions(
        SubclonalPeakOptionsItem? options, string parameterName)
    {
        if (options is null)
        {
            return null;
        }

        RequireNonNegative(options.MinMutations, parameterName);
        RequireBelowOne(options.Epsilon, parameterName);
        RequirePositive(options.KernelAdjust, parameterName);
        RequireAtLeast(options.BootstrapCount, 1, parameterName);

        var library = new OncologyAnalyzer.SubclonalPeakOptions
        {
            MinMutations = options.MinMutations,
            Epsilon = options.Epsilon,
            KernelAdjust = options.KernelAdjust,
            Seed = options.Seed,
            LegacyDensityCoordinates = options.LegacyDensityCoordinates,
            BootstrapCount = options.BootstrapCount,
        };

        return options.StartingState is null
            ? library
            : library with { StartingState = (options.StartingState.Major, options.StartingState.Minor) };
    }

    private static bool[] AllHeterozygous(int count)
    {
        var genotypes = new bool[count];
        Array.Fill(genotypes, true);
        return genotypes;
    }

    private static void RequireBafOrNa(double baf, string parameterName)
    {
        if (!double.IsNaN(baf) && baf is < 0.0 or > 1.0)
        {
            throw new ArgumentException($"A BAF is a fraction in [0, 1] (got {baf}).", parameterName);
        }
    }

    private static void RequireNotEmpty(int count, string parameterName)
    {
        if (count == 0)
        {
            throw new ArgumentException("At least one entry is required.", parameterName);
        }
    }

    private static void RequireUnitInterval(double value, string parameterName)
        => RequireFraction(value, parameterName);

    private static void RequireBelowOne(double value, string parameterName)
    {
        RequireFinite(value, parameterName);
        if (value is < 0.0 or >= 1.0)
        {
            throw new ArgumentException($"A value in [0, 1) is required (got {value}).", parameterName);
        }
    }

    private static void RequirePurity(double purity, string parameterName)
    {
        RequireFinite(purity, parameterName);
        if (purity is <= 0.0 or > 1.0)
        {
            throw new ArgumentException($"A purity in (0, 1] is required (got {purity}).", parameterName);
        }
    }

    private static void RequirePositive(double value, string parameterName)
    {
        RequireFinite(value, parameterName);
        if (value <= 0.0)
        {
            throw new ArgumentException($"A positive value is required (got {value}).", parameterName);
        }
    }

    private static void RequireAtLeast(int value, int minimum, string parameterName)
    {
        if (value < minimum)
        {
            throw new ArgumentException($"A value of at least {minimum} is required (got {value}).", parameterName);
        }
    }

    private static void RequireGrid(
        double min, double max, double step, string minName, string maxName, string stepName)
    {
        RequireFinite(min, minName);
        RequireFinite(max, maxName);
        RequirePositive(step, stepName);
        if (min > max)
        {
            throw new ArgumentException($"The grid bounds must be ordered (got {min} > {max}).", minName);
        }
    }

    #endregion

    #region Result shaping

    private static AlleleSpecificSegmentSummaryItem ToSegmentSummaryItem(
        in OncologyAnalyzer.AlleleSpecificSegmentSummary segment)
        => new(segment.Chromosome, segment.Start, segment.End, segment.LocusCount,
            segment.MeanLogR, segment.MeanBAF);

    private static AlleleSpecificSegmentSummaryItem[] ToSegmentSummaryItems(
        IReadOnlyList<OncologyAnalyzer.AlleleSpecificSegmentSummary> segments)
    {
        var items = new AlleleSpecificSegmentSummaryItem[segments.Count];
        for (int i = 0; i < items.Length; i++)
        {
            items[i] = ToSegmentSummaryItem(segments[i]);
        }

        return items;
    }

    private static AspcfSegmentationItem ToAspcfSegmentationItem(OncologyAnalyzer.AspcfSegmentation segmentation)
    {
        var loci = new AlleleSpecificLocusItem[segmentation.Loci.Count];
        for (int i = 0; i < loci.Length; i++)
        {
            OncologyAnalyzer.AlleleSpecificLocus locus = segmentation.Loci[i];
            loci[i] = new AlleleSpecificLocusItem(locus.Chromosome, locus.Position, locus.LogR, locus.BAF);
        }

        var segments = new AspcfSegmentItem[segmentation.Segments.Count];
        for (int i = 0; i < segments.Length; i++)
        {
            OncologyAnalyzer.AspcfSegment segment = segmentation.Segments[i];
            segments[i] = new AspcfSegmentItem(
                segment.Chromosome, segment.Start, segment.End, segment.LocusCount,
                segment.HeterozygousLocusCount, segment.MeanLogR, NullIfNotFinite(segment.MeanBAF));
        }

        return new AspcfSegmentationItem(
            loci, segmentation.GermlineHeterozygous, segmentation.SegmentedLogR, segmentation.SegmentedBaf, segments);
    }

    private static PurityPloidyFitItem ToPurityPloidyFitItem(in OncologyAnalyzer.PurityPloidyFit fit)
    {
        var segments = new AlleleSpecificSegmentItem[fit.Segments.Count];
        for (int i = 0; i < segments.Length; i++)
        {
            OncologyAnalyzer.AlleleSpecificSegment segment = fit.Segments[i];
            segments[i] = new AlleleSpecificSegmentItem(
                segment.Chromosome, segment.Start, segment.End,
                segment.MajorCopyNumber, segment.MinorCopyNumber);
        }

        return new PurityPloidyFitItem(
            fit.Purity, fit.Ploidy, fit.GoodnessOfFit, fit.Psi, fit.IsNonAberrant, segments);
    }

    private static SubclonalCopyNumberStateItem ToSubclonalStateItem(
        in OncologyAnalyzer.SubclonalCopyNumberState state)
        => new(state.MajorCopyNumber, state.MinorCopyNumber, state.CellFraction, state.TotalCopyNumber);

    private static SubclonalSegmentFitItem ToSubclonalSegmentFitItem(in OncologyAnalyzer.SubclonalSegmentFit fit)
        => new(
            ToSegmentSummaryItem(fit.Segment),
            ToSubclonalStateItem(fit.PrimaryState),
            fit.SecondaryState is { } secondary ? ToSubclonalStateItem(secondary) : null,
            fit.IsSubclonal);

    private static BattenbergSegmentCallItem ToSegmentCallItem(OncologyAnalyzer.BattenbergSegmentCall call)
        => new(
            ToSubclonalSegmentFitItem(call.Fit),
            call.PValue,
            call.Baf,
            call.TotalCopyNumber,
            [.. call.Solutions.Select(s => new BattenbergSubclonalSolutionItem(
                s.MajorCopyNumber1, s.MinorCopyNumber1, NullIfNotFinite(s.Fraction1),
                s.MajorCopyNumber2, s.MinorCopyNumber2, NullIfNotFinite(s.Fraction2),
                NullIfNotFinite(s.FractionSd), NullIfNotFinite(s.FractionBootstrapSd),
                NullIfNotFinite(s.Fraction1Lower), NullIfNotFinite(s.Fraction1Upper)))],
            call.IsMasked);

    private static IReadOnlyList<BattenbergSegmentCallItem> ToSegmentCallItems(
        IReadOnlyList<OncologyAnalyzer.BattenbergSegmentCall> calls)
        => [.. calls.Select(ToSegmentCallItem)];

    private static PhasedBafSegmentedSnpItem ToSegmentedSnpItem(
        in OncologyAnalyzer.PhasedBafSegmentedSnp snp)
        => new(snp.Chromosome, snp.Position, snp.Baf, snp.BafPhased, snp.BafSegment);

    private static IReadOnlyList<PhasedBafSegmentedSnpItem> ToSegmentedSnpItems(
        IReadOnlyList<OncologyAnalyzer.PhasedBafSegmentedSnp> snps)
    {
        var items = new PhasedBafSegmentedSnpItem[snps.Count];
        for (int i = 0; i < items.Length; i++)
        {
            items[i] = ToSegmentedSnpItem(snps[i]);
        }

        return items;
    }

    private static BattenbergSegmentMergeItem ToSegmentMergeItem(OncologyAnalyzer.BattenbergSegmentMerge merge)
        => new(
            [.. merge.Segments.Select(s => new BattenbergMergedSegmentItem(
                s.Chromosome, s.Start, s.End, s.Baf, s.LogR, ToSegmentCallItem(s.Call), s.WasMerged))],
            ToSegmentedSnpItems(merge.SegmentedSnps));

    private static BattenbergHighCopyNumberMaskItem ToHighCopyNumberMaskItem(
        OncologyAnalyzer.BattenbergHighCopyNumberMask mask)
        => new(
            ToSegmentCallItems(mask.Calls),
            ToSegmentedSnpItems(mask.SegmentedSnps),
            mask.MaskedCount,
            mask.MaskedSize);

    private static KernelDensityEstimateItem ToDensityItem(KernelDensityEstimate density)
        => new(density.X, density.Y, density.Bandwidth);

    private static PurityDataPeakItem ToDataPeakItem(in OncologyAnalyzer.PurityDataPeak peak)
        => new(peak.X, peak.Y, peak.CountsPerBin, peak.Discarded, peak.Source.ToString());

    private static PurityPeakMatchItem ToPurityPeakMatchItem(OncologyAnalyzer.PurityPeakMatch match)
        => new(
            match.MajorCopyNumber,
            match.MinorCopyNumber,
            match.Multiplicity,
            match.ExpectedPeak,
            match.DeltaVaf,
            ToDataPeakItem(match.MatchedPeak),
            match.OffsetVaf,
            match.Offset,
            match.Weight,
            match.Matched);

    private static PurityPeakKaryotypeItem ToPurityPeakKaryotypeItem(OncologyAnalyzer.PurityPeakKaryotype karyotype)
        => new(
            karyotype.MajorCopyNumber,
            karyotype.MinorCopyNumber,
            karyotype.MutationCount,
            karyotype.Weight,
            karyotype.Score,
            karyotype.Pass,
            ToDensityItem(karyotype.Density),
            [.. karyotype.Peaks.Select(p => ToDataPeakItem(p))],
            [.. karyotype.Matches.Select(ToPurityPeakMatchItem)]);

    private static ComplexKaryotypeExpectedPeakItem ToComplexKaryotypeExpectedPeakItem(
        OncologyAnalyzer.ComplexKaryotypeExpectedPeak peak)
        => new(peak.MajorCopyNumber, peak.MinorCopyNumber, peak.Multiplicity, peak.ExpectedPeak, peak.Matched);

    private static ComplexKaryotypePeakResultItem ToComplexKaryotypePeakResultItem(
        OncologyAnalyzer.ComplexKaryotypePeakResult result)
        => new(
            result.MajorCopyNumber,
            result.MinorCopyNumber,
            result.MutationCount,
            result.MatchedPeaks,
            result.MismatchedPeaks,
            result.MatchedProportion,
            result.Pass,
            ToDensityItem(result.Density),
            [.. result.Peaks.Select(p => ToDataPeakItem(p))],
            [.. result.ExpectedPeaks.Select(ToComplexKaryotypeExpectedPeakItem)]);

    private static SubclonalSegmentPeakResultItem ToSubclonalSegmentPeakResultItem(
        OncologyAnalyzer.SubclonalSegmentPeakResult result)
        => new(
            new SubclonalPeakSegmentItem(
                result.Segment.Chromosome,
                result.Segment.Start,
                result.Segment.End,
                result.Segment.MajorCopyNumber,
                result.Segment.MinorCopyNumber,
                result.Segment.SecondMajorCopyNumber,
                result.Segment.SecondMinorCopyNumber,
                result.Segment.Ccf,
                result.Segment.Vafs),
            ToDensityItem(result.Density),
            [.. result.Peaks.Select(p => ToDataPeakItem(p))],
            [.. result.ExpectedPeaks.Select(p => new SubclonalExpectedPeakItem(
                p.ModelId, p.Model.ToString(), p.MutationId, p.FirstCloneCopies, p.SecondCloneCopies,
                p.FirstCloneGenotype, p.SecondCloneGenotype, p.Shared, p.ExpectedPeak, p.Matched))],
            [.. result.Rankings.Select(m => new SubclonalModelScoreItem(
                m.ModelId, m.Model.ToString(), m.MatchedProportion))],
            [.. result.BestModels.Select(m => new SubclonalModelScoreItem(
                m.ModelId, m.Model.ToString(), m.MatchedProportion))]);

    private static BinomialMixtureFitItem? ToBinomialMixtureFitItem(OncologyAnalyzer.BinomialMixtureFit? fit)
        => fit is null
            ? null
            : new BinomialMixtureFitItem(
                fit.Components,
                [.. fit.Means],
                [.. fit.MixingProportions],
                fit.NegativeLogLikelihood,
                fit.Bic,
                fit.Icl);

    #endregion
}
