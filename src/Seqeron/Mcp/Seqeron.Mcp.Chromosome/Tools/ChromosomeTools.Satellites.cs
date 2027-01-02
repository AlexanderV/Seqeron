using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Mcp.Chromosome.Models;
using SourceCa = Seqeron.Genomics.Chromosome.ChromosomeAnalyzer;

namespace Seqeron.Mcp.Chromosome.Tools;

// Depth, telomere, centromere and alpha-satellite tools over ChromosomeAnalyzer.
public partial class ChromosomeTools
{
    [McpServerTool(Name = "estimate_ploidy_from_segmented_depth", Title = "Ploidy — Estimate from uncalibrated depth", ReadOnly = true)]
    [Description("Mean copy number of a genome and integer copy number of every bin from a segmented read-depth profile without a diploid reference depth: the multiplier that brings all bins closest to integers (Ginkgo, sum of squares). A flat profile fits every integer and gives the lowest one.")]
    public static SourceCa.DepthPloidyEstimate EstimatePloidyFromSegmentedDepth(
        [Description("Depth of every equal-sized bin, each set to the median of its segment (finite, >= 0, not all 0).")] IReadOnlyList<double> segmentedDepths,
        [Description("Smallest multiplier tried (default 1.5).")] double minPloidy = 1.5,
        [Description("Largest multiplier tried (default 6).")] double maxPloidy = 6.0,
        [Description("Step between the multipliers (default 0.05).")] double step = 0.05,
        [Description("Independent ploidy estimate, e.g. from flow cytometry; only multipliers closer than 0.4 to it are tried.")] double? priorPloidy = null) =>
        SourceCa.EstimatePloidyFromSegmentedDepth(segmentedDepths, minPloidy, maxPloidy, step, priorPloidy);

    [McpServerTool(Name = "calculate_bin_gc_content", Title = "Aneuploidy — GC content of depth bins", ReadOnly = true)]
    [Description("GC fraction of consecutive bins of one chromosome: the value for this chromosome in the binGcContent input of detect_aneuploidy. A bin without A, C, G, T or U is \"NaN\".")]
    public static BinGcContentResult CalculateBinGcContent(
        [Description("Chromosome sequence.")] string sequence,
        [Description("Bin size in bp (default 1,000,000); the same as in detect_aneuploidy.")] int binSize = 1_000_000)
    {
        RequireSequence(sequence);
        return new(SourceCa.CalculateBinGcContent(sequence, binSize));
    }

    [McpServerTool(Name = "find_interstitial_telomeric_repeats", Title = "Telomeres — Find interstitial repeats", ReadOnly = true)]
    [Description("Find arrays of the telomere repeat, on either strand, that are not part of the telomeres at the sequence ends (maximal scoring segments of the seqtk telo scores).")]
    public static InterstitialTelomericRepeatsResult FindInterstitialTelomericRepeats(
        [Description("Chromosome sequence.")] string sequence,
        [Description("Repeat unit as it reads at the 3' end (default TTAGGG, vertebrate).")] string telomereRepeat = "TTAGGG",
        [Description("Minimum number of exact units (>= 1, default 4).")] int minRepeats = 4,
        [Description("Score penalty of a k-mer that is not the repeat (>= 1, default 1).")] int penalty = 1,
        [Description("Variant repeats that count as the repeat, same length and orientation, e.g. TCAGGG (default none).")] IReadOnlyList<string>? variantRepeats = null)
    {
        RequireItems(variantRepeats);
        RequireSequence(sequence);
        return new(SourceCa.FindInterstitialTelomericRepeats(sequence, telomereRepeat, minRepeats, penalty, variantRepeats));
    }

    [McpServerTool(Name = "find_centromere_candidates", Title = "Centromere — Rank candidate regions", ReadOnly = true)]
    [Description("Candidate centromeric regions of one or more chromosomes, best first: the arrays of the most abundant tandem repeats (Melters et al. 2013; limits of quarTeT CentroMiner). Give all chromosomes of a genome together, since repeats are ranked by their abundance in the whole input. Takes minutes for tens of megabases.")]
    public static CentromereCandidatesResult FindCentromereCandidates(
        [Description("Chromosomes (id, sequence).")] IReadOnlyList<NamedSequence> chromosomes,
        [Description("Shortest repeat monomer in bp (default 100).")] int minPeriod = 100,
        [Description("Longest repeat monomer in bp (default 200, at most 2000).")] int maxPeriod = 200,
        [Description("Minimum identity (0-1) of two monomers of one repeat family (default 0.8).")] double minMonomerIdentity = 0.8,
        [Description("Largest length difference in bp of two monomers of one family (default 10).")] int maxPeriodDifference = 10,
        [Description("Largest gap in bp between two arrays of one region (default 50,000).")] int maxGap = 50_000,
        [Description("Shortest region reported in bp (default 100,000).")] int minRegionLength = 100_000)
    {
        RequireItems(chromosomes);
        ArgumentNullException.ThrowIfNull(chromosomes);
        return new(SourceCa.FindCentromereCandidates(chromosomes.Select(c => (c.Id, c.Sequence)), new()
        {
            MinPeriod = minPeriod,
            MaxPeriod = maxPeriod,
            MinMonomerIdentity = minMonomerIdentity,
            MaxPeriodDifference = maxPeriodDifference,
            MaxGap = maxGap,
            MinRegionLength = minRegionLength
        }));
    }

    [McpServerTool(Name = "detect_alpha_satellite", Title = "Alpha satellite — Detect", ReadOnly = true)]
    [Description("Test whether a sequence is human alpha satellite: monomers at least 65 % identical to a reference consensus, on either strand, must cover at least half of it. Also reports the ~171 bp periodicity, the AT content and the number of CENP-B boxes.")]
    public static AlphaSatelliteDetectionResult DetectAlphaSatellite(
        [Description("DNA sequence.")] string sequence)
    {
        RequireSequence(sequence);
        var r = SourceCa.DetectAlphaSatellite(sequence);
        return new(r.IsAlphaSatellite, r.PeriodicityScore, r.BestPeriod, r.AtContent, r.CenpBBoxCount,
            r.MonomerCount, r.MonomerCoverage, r.MeanMonomerIdentity);
    }

    [McpServerTool(Name = "find_cenp_b_boxes", Title = "Alpha satellite — Find CENP-B boxes", ReadOnly = true)]
    [Description("Find the 17-bp CENP-B boxes (YTTCGTTGGAARCGGGA) on both strands. Positions are 0-based starts on the given strand.")]
    public static CenpBBoxesResult FindCenpBBoxes(
        [Description("DNA sequence.")] string sequence)
    {
        RequireSequence(sequence);
        return new(SourceCa.FindCenpBBoxes(sequence), SourceCa.FindReverseCenpBBoxes(sequence));
    }

    [McpServerTool(Name = "decompose_alpha_satellite", Title = "Alpha satellite — Split into monomers", ReadOnly = true)]
    [Description("Split an alpha-satellite array into its monomers and name the closest reference consensus of each (string decomposition, Dvorkina et al. 2020). Works on either strand.")]
    public static AlphaSatelliteMonomersResult DecomposeAlphaSatellite(
        [Description("DNA sequence.")] string sequence,
        [Description("Leave out monomers less identical than this percentage to their reference (0-100, default 65); 0 returns the complete decomposition.")] double minIdentityPercent = 65,
        [Description("Reference monomers instead of the 37 bundled human ones: { name, sequence, boxType (A, B, None), family (optional) }.")] IReadOnlyList<AlphaSatelliteReferenceInput>? reference = null)
    {
        RequireItems(reference);
        RequireSequence(sequence);
        return new(ToItems(SourceCa.DecomposeAlphaSatellite(sequence, ToReference(reference), minIdentityPercent)));
    }

    [McpServerTool(Name = "detect_higher_order_repeat", Title = "Alpha satellite — Dominant higher-order repeat", ReadOnly = true)]
    [Description("Dominant higher-order repeat (HOR) of an alpha-satellite array: the most frequent distance, in monomers, from a monomer to its next copy of at least 95 % identity. For all HORs of an array, nested ones included, use annotate_higher_order_repeats.")]
    public static HigherOrderRepeatDetectionResult DetectHigherOrderRepeat(
        [Description("Alpha-satellite array.")] string sequence,
        [Description("Monomer length in bp. With the default 171, alpha satellite is cut at its real monomer boundaries; any other sequence or length is cut into pieces of this length.")] int monomerLength = 171)
    {
        RequireSequence(sequence);
        var r = SourceCa.DetectHigherOrderRepeat(sequence, monomerLength);
        return new(r.HasHigherOrderStructure, r.MonomersPerUnit, r.HorUnitLengthBp, r.HorCopyNumber, r.MonomerCount,
            r.MeanInterHorIdentity, r.MeanIntraHorIdentity, r.PeriodSupport);
    }

    [McpServerTool(Name = "annotate_higher_order_repeats", Title = "Alpha satellite — Annotate all higher-order repeats", ReadOnly = true)]
    [Description("Find every higher-order repeat (HOR) of an alpha-satellite array, best score first, including HORs with tandem repeats inside the unit and minor HORs (hierarchical tandem repeat mining, Gao et al. 2023). Near-identical monomers share a type number.")]
    public static HigherOrderRepeatAnnotationResult AnnotateHigherOrderRepeats(
        [Description("Alpha-satellite array.")] string sequence,
        [Description("Monomers more similar than this percentage are linked to one type, in [50, 100). Omit to try 94, 94.5, ... 99.5 and keep the one with the largest coverage by HORs.")] double? typeSimilarityPercent = null,
        [Description("Longest unit in monomers, nested repeats counted once (default 40).")] int maxUnitMonomers = 40,
        [Description("Reference monomers instead of the 37 bundled human ones: { name, sequence, boxType (A, B, None), family (optional) }.")] IReadOnlyList<AlphaSatelliteReferenceInput>? reference = null)
    {
        RequireItems(reference);
        RequireSequence(sequence);
        var annotation = SourceCa.AnnotateHigherOrderRepeats(
            sequence, typeSimilarityPercent, maxUnitMonomers, ToReference(reference));
        return new(ToItems(annotation.Monomers), annotation.MonomerTypes, annotation.TypeSimilarityPercent, annotation.Repeats);
    }

    [McpServerTool(Name = "find_higher_order_repeat_copies", Title = "Alpha satellite — Copies of a higher-order repeat", ReadOnly = true)]
    [Description("Split an array into the copies of one higher-order repeat and show how each differs from the canonical unit: monomers deleted, duplicated in tandem or foreign to the unit. Takes monomers, monomerTypes and the canonicalUnit of one repeat from annotate_higher_order_repeats.")]
    public static HigherOrderRepeatCopiesResult FindHigherOrderRepeatCopies(
        [Description("Monomers of the array in order (start, end), from annotate_higher_order_repeats.")] IReadOnlyList<MonomerSpan> monomers,
        [Description("Type of every monomer, from annotate_higher_order_repeats.")] IReadOnlyList<int> monomerTypes,
        [Description("canonicalUnit of the repeat: the monomer types of one copy.")] IReadOnlyList<int> canonicalUnit)
    {
        RequireItems(monomers);
        ArgumentNullException.ThrowIfNull(monomers);
        ArgumentNullException.ThrowIfNull(monomerTypes);
        ArgumentNullException.ThrowIfNull(canonicalUnit);
        if (monomers.Count != monomerTypes.Count)
            throw new ArgumentException("Every monomer needs a type", nameof(monomerTypes));

        // The copies depend on the positions, the types and the canonical unit only.
        var annotation = new SourceCa.HigherOrderRepeatAnnotation(
            monomers.Select(m => new SourceCa.AlphaSatelliteMonomer(m.Start, m.End, false, default, double.NaN)).ToList(),
            monomerTypes, double.NaN, []);
        var repeat = new SourceCa.HigherOrderRepeat(canonicalUnit, 0, 0, 0, [], canonicalUnit);
        return new(SourceCa.FindHigherOrderRepeatCopies(annotation, repeat));
    }

    [McpServerTool(Name = "assign_suprachromosomal_family", Title = "Alpha satellite — Suprachromosomal family", ReadOnly = true)]
    [Description("Assign the suprachromosomal family of an alpha-satellite array: the family of the reference class that most monomers are closest to (SF1-SF17, SF01, SF02). Pass one array; neighbouring pericentromeric layers belong to different families.")]
    public static SuprachromosomalFamilyAssignment AssignSuprachromosomalFamily(
        [Description("Alpha-satellite array or single monomer.")] string sequence,
        [Description("Reference monomers instead of the 37 bundled human ones: { name, sequence, boxType (A, B, None), family (optional) }. Without families only A/B patterns are used, and SF1 or SF2 needs the Permissive limitation mode.")] IReadOnlyList<AlphaSatelliteReferenceInput>? reference = null)
    {
        RequireItems(reference);
        RequireSequence(sequence);
        var r = SourceCa.AssignSuprachromosomalFamily(sequence, ToReference(reference));
        return new(r.IsAlphaSatellite, r.Family.ToString(), r.MonomersPerUnit,
            r.BoxTypePattern.Select(b => b.ToString()).ToList(), r.BestReferenceName, r.MeanReferenceIdentity, r.FamilySupport);
    }

    private static void RequireSequence(string sequence)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
    }

    private static List<AlphaSatelliteMonomerItem> ToItems(IEnumerable<SourceCa.AlphaSatelliteMonomer> monomers) =>
        monomers.Select(m => new AlphaSatelliteMonomerItem(m.Start, m.End, m.IsReverseStrand,
            m.Reference.Name, m.Reference.BoxType.ToString(), m.Reference.Family.ToString(), m.Identity)).ToList();

    private static List<SourceCa.AlphaSatelliteReferenceMonomer>? ToReference(IReadOnlyList<AlphaSatelliteReferenceInput>? reference) =>
        reference?.Select(r => new SourceCa.AlphaSatelliteReferenceMonomer(r.Name, "", r.Sequence,
            ParseName<SourceCa.AlphaSatelliteBoxType>(r.BoxType), ParseName<SourceCa.SuprachromosomalFamily>(r.Family))).ToList();

    private static T ParseName<T>(string name) where T : struct, Enum =>
        Enum.GetNames<T>().Contains(name, StringComparer.OrdinalIgnoreCase)
            ? Enum.Parse<T>(name, ignoreCase: true)
            : throw new ArgumentException($"Unknown {typeof(T).Name} '{name}'. Valid values: {string.Join(", ", Enum.GetNames<T>())}");
}
