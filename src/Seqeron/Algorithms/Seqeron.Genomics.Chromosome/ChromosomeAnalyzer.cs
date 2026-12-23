namespace Seqeron.Genomics.Chromosome;

/// <summary>
/// Provides chromosome-level analysis algorithms.
/// Includes karyotyping, centromere/telomere detection, synteny analysis, and aneuploidy detection.
/// </summary>
public static class ChromosomeAnalyzer
{
    #region Constants

    /// <summary>
    /// Human telomere repeat sequence.
    /// </summary>
    public const string HumanTelomereRepeat = "TTAGGG";

    /// <summary>
    /// Human centromere alpha-satellite consensus.
    /// </summary>
    public const string AlphaSatelliteConsensus = "AATGAATATTTCTTTTATGTTCCTTAAAGTAGAAATGTCAAGAATATGTTAAGCCTTAAATG";

    /// <summary>
    /// Length in base pairs of the human alpha-satellite (alphoid) monomer — the fundamental
    /// tandemly-repeated unit of human centromeric DNA.
    /// Source: Willard HF (1985); Waye JS, Willard HF (1987); review Hartley G, O'Neill RJ (2019),
    /// Alpha satellite DNA biology (PMC6121732): "Alpha satellite DNA is composed of fundamental
    /// 171bp monomeric repeat units."
    /// </summary>
    public const int AlphaSatelliteMonomerLength = 171;

    /// <summary>
    /// Canonical 17-bp CENP-B box consensus motif, written with IUPAC ambiguity codes:
    /// 5'-YTTCGTTGGAARCGGGA-3' (Y = C/T, R = A/G).
    /// Source: Masumoto H, Masukata H, Muro Y, Nozaki N, Okazaki T (1989), J Cell Biol 109(4):1963-1973;
    /// consensus as reported in PMC6121732 ("5'-T/CTCGTTGGAAA/GCGGGA-3'") and PMC4843215
    /// ("YTTCGTTGGAARCGGGA"). CENP-B binds this 17-bp sequence within a subset of alpha-satellite monomers.
    /// </summary>
    public const string CenpBBoxConsensus = "YTTCGTTGGAARCGGGA";

    #endregion

    #region Records

    /// <summary>
    /// Represents a chromosome.
    /// </summary>
    public readonly record struct Chromosome(
        string Name,
        long Length,
        int? CentromereStart,
        int? CentromereEnd,
        int? TelomereStartLength,
        int? TelomereEndLength,
        double GcContent,
        string? CytogeneticBand);

    /// <summary>
    /// Karyotype information.
    /// </summary>
    public readonly record struct Karyotype(
        int TotalChromosomes,
        int AutosomeCount,
        IReadOnlyList<string> SexChromosomes,
        long TotalGenomeSize,
        double MeanChromosomeLength,
        int PloidyLevel,
        bool HasAneuploidy,
        IReadOnlyList<string> Abnormalities);

    /// <summary>
    /// Cytogenetic band (G-band).
    /// </summary>
    public readonly record struct CytogeneticBand(
        string Chromosome,
        int Start,
        int End,
        string Name,
        string Stain,
        double GcContent,
        double GeneDensity);

    /// <summary>
    /// Telomere analysis result.
    /// </summary>
    public readonly record struct TelomereResult(
        string Chromosome,
        bool Has5PrimeTelomere,
        int TelomereLength5Prime,
        bool Has3PrimeTelomere,
        int TelomereLength3Prime,
        double RepeatPurity5Prime,
        double RepeatPurity3Prime,
        bool IsCriticallyShort);

    /// <summary>
    /// Centromere analysis result.
    /// </summary>
    public readonly record struct CentromereResult(
        string Chromosome,
        int? Start,
        int? End,
        int Length,
        string CentromereType,
        double AlphaSatelliteContent,
        bool IsAcrocentric);

    /// <summary>
    /// Alpha-satellite (alphoid) specific detection result.
    /// Unlike <see cref="CentromereResult.AlphaSatelliteContent"/> (a generic tandem-repeat-density
    /// score), this captures alpha-satellite-specific molecular signatures: a ~171 bp tandem
    /// periodicity and CENP-B box occurrences.
    /// </summary>
    /// <param name="IsAlphaSatellite">True when both molecular signatures are met:
    /// strong ~171 bp tandem periodicity AND the sequence is AT-rich (alpha satellite is AT-rich).</param>
    /// <param name="PeriodicityScore">Self-similarity (fraction of bases identical to the base
    /// <see cref="AlphaSatelliteMonomerLength"/> positions upstream), in [0,1]. ~1 for a clean
    /// tandem array, ~0.25 for random DNA.</param>
    /// <param name="BestPeriod">The repeat period (bp) with the highest self-similarity within the
    /// searched tolerance window around 171 bp, or 0 if none searched.</param>
    /// <param name="AtContent">Fraction of A/T bases in [0,1].</param>
    /// <param name="CenpBBoxCount">Number of CENP-B box (17-bp) matches found.</param>
    public readonly record struct AlphaSatelliteResult(
        bool IsAlphaSatellite,
        double PeriodicityScore,
        int BestPeriod,
        double AtContent,
        int CenpBBoxCount);

    /// <summary>
    /// Higher-order repeat (HOR) structure of an alpha-satellite array.
    /// An alpha-satellite HOR is a block of <see cref="MonomersPerUnit"/> distinct ~171 bp monomers
    /// that is itself tandemly repeated with high identity between copies (inter-HOR), while the
    /// monomers WITHIN one unit are much more divergent (intra-HOR). Source: McNulty SM, Sullivan BA
    /// (2018), "Alpha satellite DNA biology" (PMC6121732): "A defined number of individual monomers …
    /// that are 50–70% identical in sequence are arranged tandemly to form a HOR unit"; "HOR within a
    /// given array are 97–100% identical".
    /// </summary>
    /// <param name="HasHigherOrderStructure">True when a HOR period ≥ 2 monomers was detected (the
    /// array is organised into multi-monomer HOR units), false for a purely monomeric / single-monomer
    /// homogeneous array.</param>
    /// <param name="MonomersPerUnit">The HOR period: number of monomers per HOR unit (the smallest
    /// block size k such that monomers k apart are inter-HOR identical across the array). 1 when there
    /// is no multi-monomer HOR organisation.</param>
    /// <param name="HorUnitLengthBp">Length of one HOR unit in base pairs
    /// (<see cref="MonomersPerUnit"/> × 171 bp).</param>
    /// <param name="HorCopyNumber">Number of complete HOR units tiling the analysed monomers
    /// (⌊monomer count / <see cref="MonomersPerUnit"/>⌋).</param>
    /// <param name="MonomerCount">Number of ~171 bp monomers the array was split into.</param>
    /// <param name="MeanInterHorIdentity">Mean percent identity between monomers at the same position
    /// in different HOR copies (i and i+period). NaN when there are no inter-HOR pairs.</param>
    /// <param name="MeanIntraHorIdentity">Mean percent identity between distinct monomers within one
    /// HOR unit. NaN when the unit has a single monomer.</param>
    public readonly record struct HorResult(
        bool HasHigherOrderStructure,
        int MonomersPerUnit,
        int HorUnitLengthBp,
        int HorCopyNumber,
        int MonomerCount,
        double MeanInterHorIdentity,
        double MeanIntraHorIdentity);

    /// <summary>
    /// Monomer A/B "box" type of an alpha-satellite monomer (McNulty &amp; Sullivan 2018, PMC6121732).
    /// B-type monomers carry the 17-bp CENP-B box (J2, D1, W1–W3, R1); A-type monomers carry the
    /// pJα box instead (J1, D2, W4, W5, M1, R2).
    /// </summary>
    public enum AlphaSatelliteBoxType
    {
        /// <summary>Neither an A- nor a B-type monomer could be assigned (not alpha-satellite, or below threshold).</summary>
        None,
        /// <summary>A-type monomer (pJα box; J1, D2, W4, W5, M1, R2). No CENP-B box.</summary>
        A,
        /// <summary>B-type monomer (CENP-B box; J2, D1, W1–W3, R1).</summary>
        B
    }

    /// <summary>
    /// Suprachromosomal family (SF) of human alpha satellite, per the Shepelev/Alexandrov
    /// classification (Shepelev et al. 2009, PLOS Genet 5:e1000641; review McNulty &amp; Sullivan
    /// 2018, PMC6121732). SF1/SF2 are dimeric, SF3 pentameric, SF4 monomeric, SF5 irregular.
    /// </summary>
    public enum SuprachromosomalFamily
    {
        /// <summary>Not assignable to a single SF (not alpha-satellite, or an SF-ambiguous pattern).</summary>
        Unknown,
        /// <summary>The dimeric live family pair (SF1 = J1·J2 or SF2 = D1·D2). The two cannot be
        /// separated from the bundled CC0 reference (both are A→B dimers); SF-resolved consensus
        /// monomers are needed to pick SF1 vs SF2.</summary>
        Sf1OrSf2Dimeric,
        /// <summary>SF3 — pentameric (W1–W5) live family (e.g. HSA1, 11, 17, X).</summary>
        Sf3,
        /// <summary>SF4 — monomeric, single A-type (M1) class (e.g. acrocentric p-arms, HSA Y).</summary>
        Sf4,
        /// <summary>SF5 — irregular A/B (R1·R2) alternation (older "dead" pericentromeric layer).</summary>
        Sf5
    }

    /// <summary>
    /// One reference alpha-satellite consensus monomer (bundled CC0 Dfam record).
    /// </summary>
    /// <param name="Name">Dfam family name (e.g. "ALRb").</param>
    /// <param name="Accession">Dfam accession (e.g. "DF000000015").</param>
    /// <param name="Sequence">Consensus nucleotide sequence (upper-case, may contain N).</param>
    /// <param name="BoxType">A/B box type of the consensus (A or B).</param>
    public readonly record struct AlphaSatelliteReferenceMonomer(
        string Name,
        string Accession,
        string Sequence,
        AlphaSatelliteBoxType BoxType);

    /// <summary>
    /// Result of <see cref="ChromosomeAnalyzer.AssignSuprachromosomalFamily(string,IReadOnlyList{AlphaSatelliteReferenceMonomer}?)"/>.
    /// </summary>
    /// <param name="IsAlphaSatellite">True when at least one monomer matched the bundled
    /// alpha-satellite reference above the identity threshold.</param>
    /// <param name="Family">The assigned suprachromosomal family (or
    /// <see cref="SuprachromosomalFamily.Unknown"/>).</param>
    /// <param name="MonomersPerUnit">The detected HOR period in monomers (1 = monomeric).</param>
    /// <param name="BoxTypePattern">Per-monomer A/B box type of the first HOR unit, in order.</param>
    /// <param name="BestReferenceName">Dfam name of the single best-matching reference monomer
    /// across the array, or null when no monomer matched.</param>
    /// <param name="MeanReferenceIdentity">Mean best-match identity (%) to the reference set over
    /// the array's monomers; NaN when no monomers were assessed.</param>
    public readonly record struct SuprachromosomalFamilyResult(
        bool IsAlphaSatellite,
        SuprachromosomalFamily Family,
        int MonomersPerUnit,
        IReadOnlyList<AlphaSatelliteBoxType> BoxTypePattern,
        string? BestReferenceName,
        double MeanReferenceIdentity);

    /// <summary>
    /// Synteny block between species.
    /// </summary>
    public readonly record struct SyntenyBlock(
        string Species1Chromosome,
        int Species1Start,
        int Species1End,
        string Species2Chromosome,
        int Species2Start,
        int Species2End,
        char Strand,
        int GeneCount,
        double SequenceIdentity);

    /// <summary>
    /// Chromosomal rearrangement.
    /// </summary>
    public readonly record struct ChromosomalRearrangement(
        string Type,
        string Chromosome1,
        int Position1,
        string? Chromosome2,
        int? Position2,
        int? Size,
        string? Description);

    /// <summary>
    /// Copy number state of one genomic bin.
    /// </summary>
    /// <param name="Chromosome">Chromosome name.</param>
    /// <param name="Start">Bin start (0-based, inclusive).</param>
    /// <param name="End">Bin end (inclusive).</param>
    /// <param name="CopyNumber">Integer copy number.</param>
    /// <param name="LogRatio">log2(depth / baseline); −∞ for a bin without coverage.</param>
    /// <param name="Confidence">Agreement of the observed depth ratio with the called copy number, 0–1.</param>
    public readonly record struct CopyNumberState(
        string Chromosome,
        int Start,
        int End,
        int CopyNumber,
        // −∞ (a bin with zero depth) is written as the JSON literal "-Infinity" instead of failing serialization.
        [property: System.Text.Json.Serialization.JsonNumberHandling(System.Text.Json.Serialization.JsonNumberHandling.AllowNamedFloatingPointLiterals)] double LogRatio,
        double Confidence);

    #endregion

    #region Karyotype Analysis

    /// <summary>
    /// Summarises a chromosome complement and reports numerical (whole-chromosome) abnormalities relative to the
    /// expected ploidy.
    /// </summary>
    /// <remarks>
    /// <para>Autosomes are grouped by base name (a trailing <c>_N</c> copy index is removed; a RefSeq accession such as
    /// <c>NC_000001</c> is kept whole). A group whose copy count differs from <paramref name="expectedPloidyLevel"/> is
    /// labelled with the absolute-count term (Monosomy = 1, Disomy = 2, Trisomy = 3, …), e.g. "Trisomy chr21".</para>
    /// <para>Sex chromosomes are assessed together by their total number, because that is how sex-chromosome aneuploidies
    /// are named: 45,X is a monosomy; 47,XXX, 47,XXY and 47,XYY are trisomies; 48,XXYY a tetrasomy; 49,XXXXY a pentasomy;
    /// 46,XX and 46,XY are euploid. The label is "Trisomy chrX" when all copies are one chromosome, otherwise
    /// "Trisomy sex chromosomes (chrX, chrX, chrY)". The composition is not judged (two Y chromosomes count as two).
    /// When the input has no sex chromosome and <paramref name="expectedSexChromosomeCount"/> is null, sex chromosomes are
    /// not assessed.</para>
    /// <para>Deviations are relative to the ploidy level the caller declares (as ISCN counts are written relative to a
    /// stated level, e.g. <c>81&lt;3n&gt;</c>): a complete triploid set analysed with ploidy 2 reports every chromosome as
    /// trisomic; pass 3 to analyse it as euploid 3n.</para>
    /// </remarks>
    /// <param name="chromosomes">One entry per physical chromosome copy. Empty → zeroed karyotype.</param>
    /// <param name="expectedPloidyLevel">Expected copies of every autosome (≥ 1).</param>
    /// <param name="expectedSexChromosomeCount">Expected total number of sex chromosomes; null = one per chromosome set
    /// (<paramref name="expectedPloidyLevel"/>). Set it for other systems, e.g. 1 for an X0 male, 10 for a platypus.</param>
    /// <param name="expectedAutosomes">Autosome names that must be present; a missing one is reported as "Nullisomy".
    /// Null = absent autosomes cannot be detected.</param>
    /// <exception cref="ArgumentNullException"><paramref name="chromosomes"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="expectedPloidyLevel"/> &lt; 1 or
    /// <paramref name="expectedSexChromosomeCount"/> &lt; 0.</exception>
    public static Karyotype AnalyzeKaryotype(
        IEnumerable<(string Name, long Length, bool IsSexChromosome)> chromosomes,
        int expectedPloidyLevel = 2,
        int? expectedSexChromosomeCount = null,
        IEnumerable<string>? expectedAutosomes = null)
    {
        ArgumentNullException.ThrowIfNull(chromosomes);
        ArgumentOutOfRangeException.ThrowIfLessThan(expectedPloidyLevel, 1);
        if (expectedSexChromosomeCount < 0)
            throw new ArgumentOutOfRangeException(nameof(expectedSexChromosomeCount), expectedSexChromosomeCount,
                "The expected number of sex chromosomes cannot be negative.");

        var chromList = chromosomes.ToList();

        if (chromList.Count == 0)
        {
            return new Karyotype(0, 0, new List<string>(), 0, 0, 0, false, new List<string>());
        }

        var sexChroms = chromList.Where(c => c.IsSexChromosome).Select(c => c.Name).ToList();
        var autosomes = chromList.Where(c => !c.IsSexChromosome).ToList();

        long totalSize = chromList.Sum(c => c.Length);
        double meanLength = totalSize / (double)chromList.Count;

        var abnormalities = new List<string>();

        // Group autosomes by base name (e.g., "chr1" from "chr1_1", "chr1_2")
        var autosomeGroups = autosomes
            .GroupBy(c => GetChromosomeBaseName(c.Name))
            .ToList();

        foreach (var group in autosomeGroups)
        {
            int count = group.Count();
            if (count != expectedPloidyLevel)
            {
                abnormalities.Add($"{GetAneuploidyTerm(count)} {group.Key}");
            }
        }

        if (expectedAutosomes is not null)
        {
            var present = autosomeGroups.Select(g => g.Key).ToHashSet(StringComparer.Ordinal);
            abnormalities.AddRange(expectedAutosomes
                .Select(GetChromosomeBaseName)
                .Distinct(StringComparer.Ordinal)
                .Where(name => !present.Contains(name))
                .Select(name => $"{GetAneuploidyTerm(0)} {name}"));
        }

        if ((sexChroms.Count > 0 || expectedSexChromosomeCount.HasValue)
            && sexChroms.Count != (expectedSexChromosomeCount ?? expectedPloidyLevel))
        {
            abnormalities.Add($"{GetAneuploidyTerm(sexChroms.Count)} {DescribeSexChromosomes(sexChroms)}");
        }

        return new Karyotype(
            chromList.Count,
            autosomes.Count,
            sexChroms,
            totalSize,
            meanLength,
            expectedPloidyLevel,
            abnormalities.Count > 0,
            abnormalities);
    }

    /// <summary>"chrX" when every copy is the same chromosome, else "sex chromosomes (chrX, chrX, chrY)" (ordinal order).</summary>
    private static string DescribeSexChromosomes(IReadOnlyList<string> names)
    {
        var baseNames = names.Select(GetChromosomeBaseName).Order(StringComparer.Ordinal).ToList();
        if (baseNames.Count == 0)
            return "sex chromosomes";

        return baseNames[0] == baseNames[^1]
            ? baseNames[0]
            : $"sex chromosomes ({string.Join(", ", baseNames)})";
    }

    /// <summary>
    /// Standard cytogenetic term for an absolute copy count (Monosomy = 1, Disomy = 2, …).
    /// </summary>
    private static string GetAneuploidyTerm(int copyCount) => copyCount switch
    {
        0 => "Nullisomy",
        1 => "Monosomy",
        2 => "Disomy",
        3 => "Trisomy",
        4 => "Tetrasomy",
        5 => "Pentasomy",
        _ => $"Polysomy ({copyCount} copies)"
    };

    /// <summary>
    /// Gets base chromosome name (strips copy suffixes).
    /// </summary>
    private static string GetChromosomeBaseName(string name)
    {
        // Strips a trailing "_" + decimal digits copy index, e.g. "chr1_2" -> "chr1". Anything else (letters, signs,
        // blanks) belongs to the name, and so do the digits of a RefSeq accession ("NC_000001").
        int underscoreIdx = name.LastIndexOf('_');
        if (underscoreIdx <= 0 || underscoreIdx == name.Length - 1)
            return name;

        var suffix = name.AsSpan(underscoreIdx + 1);
        return suffix.ContainsAnyExceptInRange('0', '9') || IsRefSeqAccession(name, underscoreIdx)
            ? name
            : name[..underscoreIdx];
    }

    /// <summary>RefSeq accession without version: two capital letters, underscore, at least six digits (NCBI RefSeq).</summary>
    private static bool IsRefSeqAccession(string name, int underscoreIdx)
        => underscoreIdx == 2
           && char.IsAsciiLetterUpper(name[0]) && char.IsAsciiLetterUpper(name[1])
           && name.Length - underscoreIdx - 1 >= 6;

    /// <summary>
    /// Ploidy from read depth calibrated against a known diploid depth: with ratio = median / diploid depth, the copy
    /// number is <c>2 · ratio</c> (CNVkit <c>n = r · 2^log2</c> with r = 2), rounded half-to-even and clamped to
    /// [1, <paramref name="maxPloidy"/>].
    /// </summary>
    /// <remarks>
    /// The depths must keep the scale of <paramref name="expectedDiploidDepth"/>. Depths divided by their own mean or
    /// median carry no absolute scale and always give 2; use <see cref="EstimatePloidyFromSegmentedDepth"/> for those.
    /// <c>Confidence</c> = max(0, 1 − 2·|2·ratio − ploidy|) is a linear distance-to-integer score (1 at an integer copy
    /// number, 0 half-way between two or beyond the clamp). It is not a probability.
    /// </remarks>
    /// <param name="normalizedDepths">Depths (finite, ≥ 0). Empty → (2, 0).</param>
    /// <param name="expectedDiploidDepth">Depth of a diploid locus on the same scale (finite, &gt; 0).</param>
    /// <param name="maxPloidy">Upper clamp (≥ 1), default 8. Raise it for higher polyploids.</param>
    /// <exception cref="ArgumentNullException"><paramref name="normalizedDepths"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="expectedDiploidDepth"/> is not finite positive, or
    /// <paramref name="maxPloidy"/> &lt; 1.</exception>
    /// <exception cref="ArgumentException">A depth is NaN, infinite or negative (remove bins without data first).</exception>
    public static (int PloidyLevel, double Confidence) DetectPloidy(
        IEnumerable<double> normalizedDepths,
        double expectedDiploidDepth = 1.0,
        int maxPloidy = 8)
    {
        ArgumentNullException.ThrowIfNull(normalizedDepths);
        if (!double.IsFinite(expectedDiploidDepth) || expectedDiploidDepth <= 0)
            throw new ArgumentOutOfRangeException(nameof(expectedDiploidDepth), expectedDiploidDepth,
                "Expected diploid depth must be a finite positive number.");
        ArgumentOutOfRangeException.ThrowIfLessThan(maxPloidy, 1);

        var depths = ToValidatedDepths(normalizedDepths, nameof(normalizedDepths));

        if (depths.Count == 0)
            return (2, 0);

        double copies = StatisticsHelper.Median(depths) / expectedDiploidDepth * 2;
        int ploidy = (int)Math.Clamp(Math.Round(copies), 1, maxPloidy);
        double confidence = Math.Max(0, 1.0 - Math.Abs(copies - ploidy) * 2);

        return (ploidy, confidence);
    }

    private static List<double> ToValidatedDepths(IEnumerable<double> depths, string paramName)
    {
        var list = depths.ToList();
        foreach (double depth in list)
        {
            if (!double.IsFinite(depth) || depth < 0)
                throw new ArgumentException($"Depths must be finite and non-negative, but one is {depth}.", paramName);
        }

        return list;
    }

    /// <summary>
    /// Result of <see cref="EstimatePloidyFromSegmentedDepth"/>.
    /// </summary>
    /// <param name="Ploidy">Copy-number multiplier = mean copy number of the genome (not necessarily an integer).</param>
    /// <param name="SumOfSquares">Sum of squared distances of the scaled depths to the nearest integers at that multiplier.</param>
    /// <param name="CopyNumbers">Integer copy number of every input bin.</param>
    public readonly record struct DepthPloidyEstimate(
        double Ploidy,
        double SumOfSquares,
        IReadOnlyList<int> CopyNumbers);

    /// <summary>
    /// Ploidy (mean copy number) and integer copy numbers from an uncalibrated depth profile: the sum-of-squares method of
    /// Ginkgo (Garvin et al. 2015, Nat Methods 12:1058; <c>scripts/process.R</c>, "Determine Copy Number (SoS Method)").
    /// </summary>
    /// <remarks>
    /// The profile is divided by its mean and multiplied by every candidate of the grid minPloidy, minPloidy + step, …,
    /// maxPloidy; the candidate with the smallest Σ(x − round(x))² wins, the lowest one on a tie. No diploid reference
    /// depth is needed, but the genome must contain more than one copy-number state: a flat profile fits every integer
    /// equally and returns the lowest (2 by default). <paramref name="priorPloidy"/> (e.g. from flow cytometry) resolves
    /// this: only candidates closer than 0.4 to it are considered, as in Ginkgo.
    /// </remarks>
    /// <param name="segmentedDepths">Depth per equal-sized bin, each bin set to its segment's median (Ginkgo uses CBS
    /// segments). Finite, ≥ 0, not all 0.</param>
    /// <param name="minPloidy">Smallest candidate (Ginkgo 1.5).</param>
    /// <param name="maxPloidy">Largest candidate (Ginkgo 6).</param>
    /// <param name="step">Grid step (Ginkgo 0.05).</param>
    /// <param name="priorPloidy">Optional independent ploidy estimate.</param>
    /// <exception cref="ArgumentNullException"><paramref name="segmentedDepths"/> is null.</exception>
    /// <exception cref="ArgumentException">No positive depth, an invalid depth, or no candidate within 0.4 of
    /// <paramref name="priorPloidy"/>.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The grid is not finite, positive and ascending.</exception>
    public static DepthPloidyEstimate EstimatePloidyFromSegmentedDepth(
        IEnumerable<double> segmentedDepths,
        double minPloidy = 1.5,
        double maxPloidy = 6.0,
        double step = 0.05,
        double? priorPloidy = null)
    {
        const double priorWindow = 0.4;    // Ginkgo: abs(CNmult - estimate) < .4
        const double gridTolerance = 1e-10; // R seq.default: n = floor((to - from) / by + 1e-10)

        ArgumentNullException.ThrowIfNull(segmentedDepths);
        if (!double.IsFinite(minPloidy) || minPloidy <= 0)
            throw new ArgumentOutOfRangeException(nameof(minPloidy), minPloidy, "Must be finite and positive.");
        if (!double.IsFinite(maxPloidy) || maxPloidy < minPloidy)
            throw new ArgumentOutOfRangeException(nameof(maxPloidy), maxPloidy, "Must be finite and not below minPloidy.");
        if (!double.IsFinite(step) || step <= 0)
            throw new ArgumentOutOfRangeException(nameof(step), step, "Must be finite and positive.");

        var depths = ToValidatedDepths(segmentedDepths, nameof(segmentedDepths));
        double mean = depths.Count == 0 ? 0 : depths.Average();
        if (mean <= 0)
            throw new ArgumentException("At least one depth must be positive.", nameof(segmentedDepths));

        var profile = depths.Select(d => d / mean).ToArray();
        double steps = Math.Floor((maxPloidy - minPloidy) / step + gridTolerance);
        double best = double.NaN, bestError = double.PositiveInfinity;

        for (long i = 0; i <= steps; i++)
        {
            double candidate = minPloidy + i * step;
            if (priorPloidy.HasValue && !(Math.Abs(candidate - priorPloidy.Value) < priorWindow))
                continue;

            double error = 0;
            foreach (double value in profile)
            {
                double scaled = value * candidate;
                double residual = scaled - Math.Round(scaled);
                error += residual * residual;
            }

            if (error < bestError)
            {
                best = candidate;
                bestError = error;
            }
        }

        if (double.IsNaN(best))
            throw new ArgumentException("No candidate ploidy lies within 0.4 of the prior.", nameof(priorPloidy));

        return new DepthPloidyEstimate(best, bestError, profile.Select(v => (int)Math.Round(v * best)).ToArray());
    }

    #endregion

    #region Telomere Analysis

    /// <summary>
    /// Analyzes telomeric repeat tracts at both chromosome ends using the maximal-scoring-segment
    /// scan of <c>seqtk telo</c> (H. Li, seqtk 1.5-r133, <c>stk_telo</c>; github.com/lh3/seqtk).
    /// </summary>
    /// <remarks>
    /// <para>Algorithm (faithful port of <c>stk_telo</c>): every rotation of the motif is a hit k-mer
    /// (rotations make the scan phase-independent, so a tract ending in a partial repeat unit is still
    /// found). Scanning from the 5' terminus inward, the k-mer ending at position i is compared with the
    /// rotations of reverse-complement(<paramref name="telomereRepeat"/>) (CCCTAA for TTAGGG); from the
    /// 3' terminus inward, the k-mer starting at i is compared with the rotations of
    /// <paramref name="telomereRepeat"/>. Each scored position adds +1 for a hit and −<paramref name="penalty"/>
    /// otherwise (5' scoring starts at i ≥ k, 3' scoring at n − i ≥ k, exactly as in seqtk); a base other
    /// than A/C/G/T (case-insensitive) resets the k-mer. The tract ends at the position of maximal
    /// cumulative score; the scan stops (X-drop) once the score falls more than <paramref name="maxDrop"/>
    /// below the maximum. Tract length = maxPos + 1 (5') or n − maxPos (3'); 0 when the maximum score is ≤ 0.
    /// The 3' scan does not enter an accepted 5' tract (seqtk's <c>st</c>).</para>
    /// <para>Seqeron extensions (not in seqtk): the scan is additionally confined to
    /// <paramref name="searchLength"/> bases from each end; presence is gated by the tract length
    /// (<paramref name="minTelomereLength"/>) instead of seqtk's min score (default 300);
    /// <c>RepeatPurity</c> = motif hits / scored positions inside the reported tract (derived from the
    /// same score profile: purity = (maxScore + p·scored) / ((1 + p)·scored)).</para>
    /// </remarks>
    /// <param name="chromosomeName">Name copied to the result.</param>
    /// <param name="sequence">Chromosome sequence (5'→3', top strand). Null/empty → no telomeres, critically short.</param>
    /// <param name="telomereRepeat">3'-end (G-rich) repeat unit, A/C/G/T only (default TTAGGG).</param>
    /// <param name="searchLength">Maximum distance from each end that is scanned.</param>
    /// <param name="minTelomereLength">Minimum tract length for <c>Has*Telomere</c>.</param>
    /// <param name="criticalLength">A detected tract shorter than this sets <c>IsCriticallyShort</c>.</param>
    /// <param name="penalty">Score penalty for a non-motif position (seqtk <c>-p</c>, default 1; sign ignored).</param>
    /// <param name="maxDrop">X-drop: stop when the score falls this far below the maximum (seqtk <c>-d</c>, default 2000).</param>
    public static TelomereResult AnalyzeTelomeres(
        string chromosomeName,
        string sequence,
        string telomereRepeat = "TTAGGG",
        int searchLength = 10000,
        int minTelomereLength = 500,
        int criticalLength = 3000,
        int penalty = 1,
        int maxDrop = 2000)
    {
        if (string.IsNullOrEmpty(sequence))
        {
            return new TelomereResult(chromosomeName, false, 0, false, 0, 0, 0, true);
        }

        if (string.IsNullOrEmpty(telomereRepeat))
            throw new ArgumentException("Telomere repeat cannot be null or empty.", nameof(telomereRepeat));

        telomereRepeat = SequenceCase.ToUpperAscii(telomereRepeat);
        foreach (char c in telomereRepeat)
        {
            if (c is not ('A' or 'C' or 'G' or 'T'))
                throw new ArgumentException(
                    "Telomere repeat must contain only A/C/G/T (seqtk telo asserts an unambiguous motif).",
                    nameof(telomereRepeat));
        }

        if (penalty < 0) penalty = -penalty; // seqtk: if (penalty < 0) penalty = -penalty
        sequence = SequenceCase.ToUpperAscii(sequence);
        int n = sequence.Length;
        int k = telomereRepeat.Length;
        int window = Math.Min(Math.Max(searchLength, 0), n);

        var rotations3 = Rotations(telomereRepeat);
        var rotations5 = Rotations(DnaSequence.GetReverseComplementString(telomereRepeat));

        // 5' end: k-mer ending at i vs rotations of RC(motif) (CCCTAA for TTAGGG).
        long score = 0, max = 0;
        int maxI = -1, run = 0, hits = 0, hitsAtMax = 0;
        for (int i = 0; i < window; i++)
        {
            bool hit = false;
            if (IsAcgt(sequence[i]))
            {
                if (++run >= k && rotations5.Contains(sequence.Substring(i - k + 1, k)))
                    hit = true;
            }
            else run = 0;

            if (i >= k)
            {
                score += hit ? 1 : -penalty;
                if (hit) hits++;
            }
            if (score > max) { max = score; maxI = i; hitsAtMax = hits; }
            else if (max - score > maxDrop) break;
        }
        int length5 = max > 0 ? maxI + 1 : 0;
        int scored5 = max > 0 ? maxI - k + 1 : 0;
        double purity5 = scored5 > 0 ? hitsAtMax / (double)scored5 : 0;
        bool has5Prime = length5 >= minTelomereLength && length5 > 0;

        // 3' end: k-mer starting at i vs rotations of the motif; do not enter an accepted 5' tract.
        int stop = Math.Max(has5Prime ? length5 : 0, n - window);
        score = 0; max = 0; maxI = -1; run = 0; hits = 0; hitsAtMax = 0;
        for (int i = n - 1; i >= stop; i--)
        {
            bool hit = false;
            if (IsAcgt(sequence[i]))
            {
                if (++run >= k && rotations3.Contains(sequence.Substring(i, k)))
                    hit = true;
            }
            else run = 0;

            if (n - i >= k)
            {
                score += hit ? 1 : -penalty;
                if (hit) hits++;
            }
            if (score > max) { max = score; maxI = i; hitsAtMax = hits; }
            else if (max - score > maxDrop) break;
        }
        int length3 = max > 0 ? n - maxI : 0;
        int scored3 = max > 0 ? n - maxI - k + 1 : 0;
        double purity3 = scored3 > 0 ? hitsAtMax / (double)scored3 : 0;
        bool has3Prime = length3 >= minTelomereLength && length3 > 0;

        bool isCritical = (has5Prime && length5 < criticalLength) ||
                          (has3Prime && length3 < criticalLength);

        return new TelomereResult(
            chromosomeName,
            has5Prime, length5,
            has3Prime, length3,
            purity5, purity3,
            isCritical);

        static bool IsAcgt(char c) => c is 'A' or 'C' or 'G' or 'T';

        static HashSet<string> Rotations(string motif)
        {
            var set = new HashSet<string>(StringComparer.Ordinal);
            for (int r = 0; r < motif.Length; r++)
                set.Add(motif[r..] + motif[..r]);
            return set;
        }
    }

    /// <summary>
    /// Estimates telomere length from qPCR T/S ratio.
    /// </summary>
    public static double EstimateTelomereLengthFromTSRatio(
        double tsRatio,
        double referenceRatio = 1.0,
        double referenceLength = 7000)
    {
        // T/S ratio is proportional to telomere length
        return referenceLength * tsRatio / referenceRatio;
    }

    #endregion

    #region Centromere Analysis

    /// <summary>
    /// Locates a single candidate centromeric region with a repeat-density heuristic and classifies
    /// the chromosome by the Levan, Fredga &amp; Sandberg (1964) arm-ratio nomenclature.
    /// </summary>
    /// <remarks>
    /// <para><b>Heuristic (declared limitation, CHROM-CENT-001):</b> the localisation step is NOT a
    /// published centromere finder. Windows of <paramref name="windowSize"/> bp (step
    /// <c>windowSize/4</c>, windows fully inside the sequence) are scored as
    /// <c>repeatContent × (1 − gcVariability)</c>, where <c>repeatContent</c> is the fraction of 15-mer
    /// positions whose (N-free) 15-mer occurs more than once in the window and <c>gcVariability</c> is the
    /// population standard deviation of GC fractions over consecutive, non-overlapping 1-kb sub-windows.
    /// The best-scoring window whose <c>repeatContent</c> exceeds <paramref name="minAlphaSatelliteContent"/>
    /// is extended by adjacent half-windows while their repeat content is ≥ 0.7 × the threshold.
    /// Functional centromere identity is epigenetic (CENP-A chromatin) and cannot be derived from
    /// sequence alone (Mehta, Agarwal &amp; Ghosh 2010); for human alpha-satellite-specific signals use
    /// <see cref="DetectAlphaSatellite"/>, <see cref="DetectHigherOrderRepeat"/> and
    /// <see cref="AssignSuprachromosomalFamily"/>. <see cref="CentromereResult.AlphaSatelliteContent"/>
    /// is the composite heuristic score, not an alpha-satellite fraction.</para>
    /// <para>Classification uses r = long arm / short arm about the region midpoint:
    /// r ≤ 1.7 metacentric, ≤ 3.0 submetacentric, &lt; 7.0 subtelocentric, otherwise acrocentric;
    /// telocentric when the short arm is 0.</para>
    /// </remarks>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="windowSize"/> ≤ 0.</exception>
    public static CentromereResult AnalyzeCentromere(
        string chromosomeName,
        string sequence,
        int windowSize = 100000,
        double minAlphaSatelliteContent = 0.3)
    {
        if (windowSize <= 0)
            throw new ArgumentOutOfRangeException(nameof(windowSize), windowSize, "Window size must be positive.");

        if (string.IsNullOrEmpty(sequence))
        {
            return new CentromereResult(chromosomeName, null, null, 0, "Unknown", 0, false);
        }

        sequence = SequenceCase.ToUpperAscii(sequence);

        // Scan step (windowSize/4) and boundary-extension step (windowSize/2). Clamped to >= 1 so a
        // window smaller than 4 bp cannot produce a zero step (previously an infinite loop).
        int scanStep = Math.Max(1, windowSize / 4);
        int extendStep = Math.Max(1, windowSize / 2);

        // Scan for regions with high repetitive content and low GC variability
        int? centStart = null;
        int? centEnd = null;
        double maxScore = 0;

        // Every window fully inside the sequence, including the one ending exactly at its end
        // (i == Length - windowSize); a sequence exactly windowSize long is therefore analysed.
        for (int i = 0; i <= sequence.Length - windowSize; i += scanStep)
        {
            int end = Math.Min(i + windowSize, sequence.Length);
            string window = sequence[i..end];

            // Check for alpha-satellite-like content
            double repeatContent = EstimateRepeatContent(window);
            double gcVariability = CalculateGcVariability(window, 1000);

            // Centromeres have high repeat content and low GC variability
            double score = repeatContent * (1 - gcVariability);

            if (score > maxScore && repeatContent > minAlphaSatelliteContent)
            {
                maxScore = score;
                centStart = i;
                centEnd = end;
            }
        }

        // Extend centromere boundaries
        if (centStart.HasValue && centEnd.HasValue)
        {
            // Extend left
            // (a full adjacent half-window must fit: centStart >= extendStep, so the region can reach 0)
            while (centStart >= extendStep)
            {
                string window = sequence[(centStart.Value - extendStep)..centStart.Value];
                if (EstimateRepeatContent(window) >= minAlphaSatelliteContent * 0.7)
                    centStart -= extendStep;
                else
                    break;
            }

            // Extend right (can reach sequence.Length)
            while (centEnd <= sequence.Length - extendStep)
            {
                string window = sequence[centEnd.Value..(centEnd.Value + extendStep)];
                if (EstimateRepeatContent(window) >= minAlphaSatelliteContent * 0.7)
                    centEnd += extendStep;
                else
                    break;
            }
        }

        int length = centStart.HasValue && centEnd.HasValue ? centEnd.Value - centStart.Value : 0;

        // Determine centromere type
        string centType = DetermineCentromereType(sequence.Length, centStart, centEnd);
        bool isAcrocentric = centType == "Acrocentric";

        return new CentromereResult(
            chromosomeName,
            centStart,
            centEnd,
            length,
            centType,
            maxScore,
            isAcrocentric);
    }

    /// <summary>
    /// Estimates repeat content using k-mer frequency.
    /// </summary>
    private static double EstimateRepeatContent(string sequence, int kmerSize = 15)
    {
        if (sequence.Length < kmerSize * 2)
            return 0;

        // Canonical k-mer counting (KMER-COUNT-001); k-mers spanning an N are not evidence of repetition.
        var kmerCounts = KmerAnalyzer.CountKmers(sequence, kmerSize);

        // Count positions whose (N-free) k-mer occurs more than once
        int totalRepeatInstances = kmerCounts
            .Where(kv => kv.Value > 1 && !kv.Key.Contains('N'))
            .Sum(kv => kv.Value);

        return totalRepeatInstances / (double)(sequence.Length - kmerSize + 1);
    }

    /// <summary>
    /// Calculates GC content variability.
    /// </summary>
    private static double CalculateGcVariability(string sequence, int windowSize)
    {
        var gcValues = new List<double>();

        // All consecutive full sub-windows, including the last one ending exactly at the end.
        for (int i = 0; i <= sequence.Length - windowSize; i += windowSize)
        {
            string window = sequence.Substring(i, windowSize);
            gcValues.Add(window.CalculateGcFractionFast());
        }

        if (gcValues.Count < 2)
            return 0;

        double mean = gcValues.Average();
        double variance = gcValues.Sum(v => (v - mean) * (v - mean)) / gcValues.Count;

        return Math.Sqrt(variance);
    }

    /// <summary>
    /// Determines centromere type based on arm ratio per Levan et al. (1964).
    /// Source: Levan A, Fredga K, Sandberg AA. "Nomenclature for centromeric position
    /// on chromosomes". Hereditas. 1964;52(2):201-220.
    /// </summary>
    private static string DetermineCentromereType(int chromosomeLength, int? centStart, int? centEnd)
    {
        if (!centStart.HasValue || !centEnd.HasValue)
            return "Unknown";

        int centMid = (centStart.Value + centEnd.Value) / 2;
        int pArm = Math.Min(centMid, chromosomeLength - centMid);
        int qArm = Math.Max(centMid, chromosomeLength - centMid);

        if (pArm == 0)
            return "Telocentric";

        double armRatio = (double)qArm / pArm;

        return armRatio switch
        {
            <= 1.7 => "Metacentric",
            <= 3.0 => "Submetacentric",
            < 7.0 => "Subtelocentric",
            _ => "Acrocentric"
        };
    }

    #endregion

    #region Alpha-Satellite-Specific Detection

    // Sourced parameters for alpha-satellite-specific detection.
    //
    // Monomer period: alpha satellite is a tandem repeat of a ~171 bp monomer
    //   (Willard 1985; Waye & Willard 1987; review PMC6121732). See AlphaSatelliteMonomerLength.
    // Period tolerance: monomers diverge and indels occur, so the observed tandem period varies
    //   slightly around 171 bp; we scan a small window around the canonical length and take the best.
    // AT-richness: alpha satellite is described as an "AT-rich 171-bp alphoid monomer" (PMC6121732).
    //   A balanced AT content is 0.5; alpha satellite sits above it, so we require AT > 0.5.
    // Periodicity threshold: monomers within an array share 50-70% identity (PMC6121732), so
    //   base-level self-similarity at the monomer period for a genuine tandem array is well above
    //   the ~0.25 expected for random DNA. We require periodicity >= 0.50 (the lower bound of the
    //   reported 50-70% monomer identity).

    /// <summary>Half-width (bp) of the period search window scanned around the 171 bp monomer length.</summary>
    private const int MonomerPeriodTolerance = 5;

    /// <summary>Minimum base-level self-similarity at the monomer period to call a tandem array
    /// (lower bound of the 50-70% intra-array monomer identity, PMC6121732).</summary>
    private const double MinPeriodicityScore = 0.50;

    /// <summary>Minimum AT fraction for the AT-rich alpha-satellite signature (above the 0.5 balance point).</summary>
    private const double MinAlphaSatelliteAtContent = 0.50;

    /// <summary>Length (bp) of the CENP-B box motif (Masumoto et al. 1989).</summary>
    private const int CenpBBoxLength = 17;

    /// <summary>
    /// Detects alpha-satellite (alphoid)-specific signal in a sequence: a ~171 bp tandem periodicity
    /// combined with AT-richness, plus a count of CENP-B box occurrences. This is alpha-satellite
    /// SPECIFIC, in contrast to <see cref="AnalyzeCentromere"/> whose
    /// <see cref="CentromereResult.AlphaSatelliteContent"/> is a generic tandem-repeat-density score.
    /// </summary>
    /// <param name="sequence">DNA sequence to test (case-insensitive).</param>
    /// <returns>An <see cref="AlphaSatelliteResult"/>. For an empty/too-short sequence, returns a
    /// no-signal result (not alpha-satellite, zero scores).</returns>
    public static AlphaSatelliteResult DetectAlphaSatellite(string sequence)
    {
        // Need at least two monomers plus the tolerance to measure periodicity at the monomer period.
        int minLength = AlphaSatelliteMonomerLength + MonomerPeriodTolerance + 1;
        if (string.IsNullOrEmpty(sequence) || sequence.Length < minLength)
            return new AlphaSatelliteResult(false, 0, 0, 0, 0);

        sequence = SequenceCase.ToUpperAscii(sequence);

        // 1) AT content (alpha satellite is AT-rich).
        int atCount = 0;
        int acgtCount = 0;
        foreach (char c in sequence)
        {
            if (c is 'A' or 'T') { atCount++; acgtCount++; }
            else if (c is 'C' or 'G') { acgtCount++; }
        }
        double atContent = acgtCount > 0 ? atCount / (double)acgtCount : 0;

        // 2) Tandem periodicity: scan periods around the 171 bp monomer length and keep the best
        //    base-level self-similarity (fraction of positions identical to the base `period` upstream).
        double bestScore = 0;
        int bestPeriod = 0;
        int lowPeriod = AlphaSatelliteMonomerLength - MonomerPeriodTolerance;
        int highPeriod = AlphaSatelliteMonomerLength + MonomerPeriodTolerance;

        for (int period = lowPeriod; period <= highPeriod; period++)
        {
            if (period >= sequence.Length)
                break;

            int matches = 0;
            int comparisons = sequence.Length - period;
            for (int i = period; i < sequence.Length; i++)
            {
                if (sequence[i] == sequence[i - period])
                    matches++;
            }

            double score = comparisons > 0 ? matches / (double)comparisons : 0;
            if (score > bestScore)
            {
                bestScore = score;
                bestPeriod = period;
            }
        }

        // 3) CENP-B box occurrences.
        int cenpBCount = CountCenpBBoxes(sequence);

        bool isAlphaSatellite = bestScore >= MinPeriodicityScore && atContent > MinAlphaSatelliteAtContent;

        return new AlphaSatelliteResult(isAlphaSatellite, bestScore, bestPeriod, atContent, cenpBCount);
    }

    /// <summary>
    /// Finds the start positions (0-based) of all forward-strand CENP-B box matches in a sequence.
    /// The CENP-B box is the 17-bp consensus 5'-YTTCGTTGGAARCGGGA-3' (Masumoto et al. 1989), where
    /// Y = C/T and R = A/G; all other consensus positions must match exactly.
    /// </summary>
    /// <param name="sequence">DNA sequence to scan (case-insensitive).</param>
    /// <returns>0-based start indices of each match, in ascending order.</returns>
    public static IReadOnlyList<int> FindCenpBBoxes(string sequence)
    {
        var positions = new List<int>();
        if (string.IsNullOrEmpty(sequence) || sequence.Length < CenpBBoxLength)
            return positions;

        string upper = SequenceCase.ToUpperAscii(sequence);
        for (int i = 0; i <= upper.Length - CenpBBoxLength; i++)
        {
            if (MatchesIupac(upper, i, CenpBBoxConsensus))
                positions.Add(i);
        }

        return positions;
    }

    // --- Higher-order repeat (HOR) structure detection (opt-in; additive to monomer detection) ---
    //
    // Sourced thresholds. An alpha-satellite HOR is a block of N ~171 bp monomers tandemly repeated;
    // copies of the same HOR position are near-identical (inter-HOR) while distinct monomers within a
    // unit are divergent (intra-HOR):
    //   - Inter-HOR identity: "HOR within a given array are 97–100% identical"; HOR copies "differ in
    //     sequence by only a few percent"; "mutual sequence divergence of <5%". (McNulty & Sullivan 2018,
    //     PMC6121732; Rosandić et al. 2024, PMC11050224; Alkan et al. 2007.) We require >= 95% identity
    //     between monomers k apart to accept k as a HOR period (the conservative <5%-divergence bound).
    //   - Intra-HOR monomer identity: monomers within a unit "are 50–70% identical" / "differ in
    //     sequence by 10–40%" (PMC6121732). These are NOT inter-HOR identical, so a true HOR period is
    //     the SMALLEST k for which the k-periodic identity clears the inter-HOR bar — at k=1 (adjacent
    //     monomers) a multi-monomer HOR fails the bar because adjacent monomers are only 50–70% identical.
    //   - HOR period definition: "HOR unit length is determined by where the next monomer shows nearly
    //     total sequence identity to the first monomer in the HOR" (PMC6121732) — i.e. monomer-level
    //     identity periodicity, exactly the k we search for.

    /// <summary>Minimum percent identity between two monomers k apart for k to be accepted as a HOR
    /// period — the conservative inter-HOR bound (HOR copies differ by &lt;5%, i.e. are 97–100%
    /// identical; PMC6121732 / Rosandić 2024 / Alkan 2007).</summary>
    private const double InterHorMinIdentityPercent = 95.0;

    /// <summary>Fraction of k-periodic monomer pairs that must clear
    /// <see cref="InterHorMinIdentityPercent"/> for k to count as a consistent HOR period. A HOR array
    /// is highly homogeneous, so the periodicity must hold across (essentially all of) the array, not
    /// at a single pair.</summary>
    private const double HorPeriodConsistencyFraction = 0.90;

    /// <summary>
    /// Detects higher-order repeat (HOR) structure in an alpha-satellite array. The array is split
    /// into consecutive ~171 bp monomers; the monomer-vs-monomer identity is computed with the
    /// library aligner (<see cref="SequenceAligner.GlobalAlign(string,string,ScoringMatrix?)"/> +
    /// <see cref="SequenceAligner.CalculateStatistics"/>); the HOR period is the SMALLEST block size
    /// k (≥ 1) such that monomers k apart are inter-HOR identical (≥ 95%) consistently across the
    /// array. This is opt-in and additive: it does not change <see cref="DetectAlphaSatellite"/>,
    /// <see cref="AnalyzeCentromere"/>, or the Levan classification.
    /// </summary>
    /// <param name="sequence">Alpha-satellite array (case-insensitive). Should already be alpha-satellite;
    /// this method does not re-test the alphoid signature.</param>
    /// <param name="monomerLength">Monomer length used to split the array (default 171 bp, the alphoid
    /// monomer; Willard 1985 / PMC6121732).</param>
    /// <returns>An <see cref="HorResult"/>. For fewer than two monomers, returns a no-structure result
    /// (period 1, copy number = monomer count, NaN identities).</returns>
    public static HorResult DetectHigherOrderRepeat(string sequence, int monomerLength = AlphaSatelliteMonomerLength)
    {
        if (monomerLength < 1)
            throw new ArgumentOutOfRangeException(nameof(monomerLength), "Monomer length must be positive.");

        if (string.IsNullOrEmpty(sequence))
            return new HorResult(false, 1, monomerLength, 0, 0, double.NaN, double.NaN);

        string upper = SequenceCase.ToUpperAscii(sequence);

        // 1) Split the array into consecutive full monomers (trailing partial monomer is ignored).
        int monomerCount = upper.Length / monomerLength;
        if (monomerCount < 2)
            return new HorResult(false, 1, monomerLength, monomerCount, monomerCount, double.NaN, double.NaN);

        var monomers = new string[monomerCount];
        for (int i = 0; i < monomerCount; i++)
            monomers[i] = upper.Substring(i * monomerLength, monomerLength);

        // 2) Pairwise monomer identity (percent), via the library global aligner. Cached on demand so
        //    each (i,j) pair is aligned at most once.
        var identityCache = new Dictionary<(int, int), double>();
        double Identity(int a, int b)
        {
            if (a == b) return 100.0;
            var key = a < b ? (a, b) : (b, a);
            if (identityCache.TryGetValue(key, out double cached))
                return cached;
            var alignment = SequenceAligner.GlobalAlign(monomers[key.Item1], monomers[key.Item2]);
            double id = SequenceAligner.CalculateStatistics(alignment).Identity;
            identityCache[key] = id;
            return id;
        }

        // 3) Find the smallest period k (1 <= k <= monomerCount/2) whose k-periodic monomer pairs are
        //    inter-HOR identical consistently across the array. k = 1 means a homogeneous single-monomer
        //    repeat (no multi-monomer HOR); k >= 2 is a genuine HOR period.
        int detectedPeriod = 0;
        int maxPeriod = monomerCount / 2;
        for (int k = 1; k <= maxPeriod; k++)
        {
            int pairs = 0, consistent = 0;
            for (int i = 0; i + k < monomerCount; i++)
            {
                pairs++;
                if (Identity(i, i + k) >= InterHorMinIdentityPercent)
                    consistent++;
            }

            if (pairs > 0 && consistent >= HorPeriodConsistencyFraction * pairs)
            {
                detectedPeriod = k;
                break;
            }
        }

        // 4) No periodic high-identity structure at any k: the monomers are mutually divergent and not
        //    HOR-organised. Report no structure (period 1 = treat each monomer as its own unit).
        if (detectedPeriod == 0)
        {
            double intraNoHor = MeanPairwiseIdentity(monomers.Length, 0, monomers.Length, Identity);
            return new HorResult(false, 1, monomerLength, monomerCount, monomerCount, double.NaN, intraNoHor);
        }

        int copyNumber = monomerCount / detectedPeriod;
        int unitLengthBp = detectedPeriod * monomerLength;

        // 5) Inter-HOR identity: mean identity between monomers at the same unit position in different
        //    copies (i and i+period across the array).
        double interSum = 0; int interN = 0;
        for (int i = 0; i + detectedPeriod < monomerCount; i++)
        {
            interSum += Identity(i, i + detectedPeriod);
            interN++;
        }
        double meanInter = interN > 0 ? interSum / interN : double.NaN;

        // 6) Intra-HOR identity: mean identity between the distinct monomers WITHIN the first unit.
        double meanIntra = detectedPeriod >= 2
            ? MeanPairwiseIdentity(detectedPeriod, 0, detectedPeriod, Identity)
            : double.NaN;

        bool hasHor = detectedPeriod >= 2;
        return new HorResult(hasHor, detectedPeriod, unitLengthBp, copyNumber, monomerCount, meanInter, meanIntra);
    }

    /// <summary>
    /// Mean of all distinct unordered pairwise identities among monomer indices [start, end).
    /// Returns NaN when fewer than two indices are in range.
    /// </summary>
    private static double MeanPairwiseIdentity(int count, int start, int end, Func<int, int, double> identity)
    {
        double sum = 0; int n = 0;
        for (int i = start; i < end && i < count; i++)
            for (int j = i + 1; j < end && j < count; j++)
            {
                sum += identity(i, j);
                n++;
            }

        return n > 0 ? sum / n : double.NaN;
    }

    /// <summary>Counts CENP-B box matches (see <see cref="FindCenpBBoxes"/>).</summary>
    private static int CountCenpBBoxes(string upperSequence)
    {
        int count = 0;
        for (int i = 0; i <= upperSequence.Length - CenpBBoxLength; i++)
        {
            if (MatchesIupac(upperSequence, i, CenpBBoxConsensus))
                count++;
        }

        return count;
    }

    /// <summary>
    /// Returns true if the window of <paramref name="upperSequence"/> starting at
    /// <paramref name="start"/> matches the IUPAC <paramref name="pattern"/>. Only the ambiguity
    /// codes occurring in the CENP-B box consensus (Y = C/T, R = A/G) are supported.
    /// </summary>
    private static bool MatchesIupac(string upperSequence, int start, string pattern)
    {
        for (int j = 0; j < pattern.Length; j++)
        {
            char c = upperSequence[start + j];
            char p = pattern[j];
            bool ok = p switch
            {
                'Y' => c is 'C' or 'T',
                'R' => c is 'A' or 'G',
                _ => c == p
            };
            if (!ok)
                return false;
        }

        return true;
    }

    #endregion

    #region Suprachromosomal-Family Assignment (opt-in; bundled CC0 reference)

    // Suprachromosomal-family (SF) assignment for a detected alpha-satellite monomer/HOR.
    //
    // Reference data (bundled, CC0): three Dfam human alpha-satellite consensus monomers —
    //   ALR (DF000000029, A-type), ALRa (DF000000014, A-type), ALRb (DF000000015, B-type).
    //   Provenance + CC0 licence: Resources/README.md. The A/B-box type of each consensus is
    //   sequence-verifiable: ALRb carries the 17-bp CENP-B box (B-type); ALR/ALRa do not (A-type).
    //
    // SF taxonomy (sourced facts):
    //   - SF1 = J1·J2 DIMERIC; SF2 = D1·D2 DIMERIC; SF3 = W1–W5 PENTAMERIC; SF4 = M1 MONOMERIC;
    //     SF5 = R1·R2 irregular. (Shepelev et al. 2009, PLOS Genet 5:e1000641;
    //     review McNulty & Sullivan 2018, PMC6121732.)
    //   - A-type monomers: J1, D2, W4, W5, M1, R2. B-type monomers: J2, D1, W1–W3, R1.
    //     "B-type monomers contain CENP-B boxes; A-type contain pJα binding sites." (PMC6121732.)
    //
    // Assignment rule (from the two reproducible SF-determining signals — HOR periodicity and the
    // A/B-box composition of one HOR unit):
    //   period 5, pattern has B-type then A-type tail (3 B + 2 A in W1–W5 order) → SF3;
    //   period 1 (monomeric), A-type                                            → SF4;
    //   period 2, an A-then-B (or B-then-A) dimer                               → {SF1, SF2} (not separable);
    //   any other A/B mix with no regular period (and ≥1 of each box type)       → SF5;
    //   otherwise                                                                → Unknown.
    // SF1 vs SF2 cannot be separated by the bundled CC0 reference (both are dimeric A→B); doing so
    // needs the SF-resolved consensus monomer library, which is not CC0 — see Resources/README.md.

    /// <summary>Minimum best-match identity (%) of a query monomer to the bundled alpha-satellite
    /// reference for the monomer to be accepted as alpha-satellite. Alphoid monomers diverge ~16%
    /// from a consensus and 50–70% from each other (Waye &amp; Willard 1987, NAR 15:6751;
    /// McNulty &amp; Sullivan 2018, PMC6121732), so a conservative ≥ 60% identity to the closest
    /// reference monomer is required.</summary>
    private const double MinReferenceIdentityPercent = 60.0;

    private static readonly Lazy<IReadOnlyList<AlphaSatelliteReferenceMonomer>> BundledReference =
        new(LoadBundledReferenceCore);

    /// <summary>
    /// Loads the bundled CC0 alpha-satellite consensus monomer reference (Dfam ALR, ALRa, ALRb).
    /// These resolve alpha-satellite identity and A-type vs B-type monomer typing.
    /// Provenance + CC0 (public-domain) licence: see <c>Resources/README.md</c>.
    /// </summary>
    /// <returns>The three bundled reference consensus monomers.</returns>
    public static IReadOnlyList<AlphaSatelliteReferenceMonomer> LoadBundledAlphaSatelliteReference()
        => BundledReference.Value;

    private static IReadOnlyList<AlphaSatelliteReferenceMonomer> LoadBundledReferenceCore()
    {
        const string resourceName = "Seqeron.Genomics.Chromosome.Resources.AlphaSatelliteReference.fasta";
        var asm = typeof(ChromosomeAnalyzer).Assembly;
        using var stream = asm.GetManifestResourceStream(resourceName)
            ?? throw new InvalidOperationException($"Embedded alpha-satellite reference not found: {resourceName}");
        using var reader = new System.IO.StreamReader(stream);

        var result = new List<AlphaSatelliteReferenceMonomer>(3);
        string? name = null, accession = null;
        AlphaSatelliteBoxType boxType = AlphaSatelliteBoxType.None;
        var seq = new System.Text.StringBuilder();

        void Flush()
        {
            if (name is not null)
                result.Add(new AlphaSatelliteReferenceMonomer(
                    name, accession ?? "", SequenceCase.ToUpperAscii(seq.ToString()), boxType));
        }

        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0)
                continue;

            if (line[0] == '>')
            {
                Flush();
                seq.Clear();
                // Header: ">NAME key=value key=value ..."
                var fields = line[1..].Split(' ', StringSplitOptions.RemoveEmptyEntries);
                name = fields.Length > 0 ? fields[0] : null;
                accession = null;
                boxType = AlphaSatelliteBoxType.None;
                foreach (var f in fields)
                {
                    int eq = f.IndexOf('=');
                    if (eq <= 0) continue;
                    string key = f[..eq];
                    string value = f[(eq + 1)..];
                    if (key == "acc") accession = value;
                    else if (key == "boxtype")
                        boxType = value == "B" ? AlphaSatelliteBoxType.B : AlphaSatelliteBoxType.A;
                }
            }
            else
            {
                seq.Append(line.Trim());
            }
        }
        Flush();

        if (result.Count == 0)
            throw new InvalidOperationException("Bundled alpha-satellite reference is empty.");

        return result;
    }

    /// <summary>
    /// Assigns the suprachromosomal family (SF) of an alpha-satellite monomer / HOR array.
    /// <para>
    /// This is <b>opt-in and additive</b>: it does not change <see cref="DetectAlphaSatellite"/>,
    /// <see cref="DetectHigherOrderRepeat"/>, <see cref="AnalyzeCentromere"/>, or the Levan
    /// classification. The array is split into ~171 bp monomers; each monomer is matched against
    /// the bundled CC0 reference (Dfam ALR/ALRa/ALRb) to confirm alpha-satellite identity and to
    /// type it A vs B; the HOR period comes from <see cref="DetectHigherOrderRepeat"/>; and the SF
    /// is assigned from the period + the A/B-box composition of one HOR unit per the
    /// Shepelev/Alexandrov classification (Shepelev 2009; McNulty &amp; Sullivan 2018, PMC6121732).
    /// </para>
    /// <para>
    /// The bundled reference resolves <see cref="SuprachromosomalFamily.Sf3"/> (pentameric),
    /// <see cref="SuprachromosomalFamily.Sf4"/> (monomeric A-type), and
    /// <see cref="SuprachromosomalFamily.Sf5"/> (irregular A/B), and narrows dimeric arrays to
    /// <see cref="SuprachromosomalFamily.Sf1OrSf2Dimeric"/>. SF1 vs SF2 cannot be separated from
    /// the CC0 data — see <c>Resources/README.md</c>.
    /// </para>
    /// </summary>
    /// <param name="sequence">Alpha-satellite array (case-insensitive).</param>
    /// <param name="reference">Reference consensus monomers; defaults to the bundled CC0 set
    /// (<see cref="LoadBundledAlphaSatelliteReference"/>) when null.</param>
    /// <returns>A <see cref="SuprachromosomalFamilyResult"/>. For an empty/too-short sequence or a
    /// sequence that does not match the reference, returns a not-alpha-satellite result with
    /// <see cref="SuprachromosomalFamily.Unknown"/>.</returns>
    public static SuprachromosomalFamilyResult AssignSuprachromosomalFamily(
        string sequence,
        IReadOnlyList<AlphaSatelliteReferenceMonomer>? reference = null)
    {
        var refMonomers = reference ?? LoadBundledAlphaSatelliteReference();
        if (refMonomers.Count == 0)
            throw new ArgumentException("Reference monomer set must not be empty.", nameof(reference));

        var empty = (IReadOnlyList<AlphaSatelliteBoxType>)Array.Empty<AlphaSatelliteBoxType>();

        int minLength = AlphaSatelliteMonomerLength;
        if (string.IsNullOrEmpty(sequence) || sequence.Length < minLength)
            return new SuprachromosomalFamilyResult(false, SuprachromosomalFamily.Unknown, 0, empty, null, double.NaN);

        string upper = SequenceCase.ToUpperAscii(sequence);

        // 1) Split into consecutive ~171 bp monomers (trailing partial monomer ignored).
        int monomerCount = upper.Length / AlphaSatelliteMonomerLength;
        if (monomerCount < 1)
            return new SuprachromosomalFamilyResult(false, SuprachromosomalFamily.Unknown, 0, empty, null, double.NaN);

        var monomers = new string[monomerCount];
        for (int i = 0; i < monomerCount; i++)
            monomers[i] = upper.Substring(i * AlphaSatelliteMonomerLength, AlphaSatelliteMonomerLength);

        // 2) Best-match each monomer to the reference: identity + box type of the best reference.
        var boxTypes = new AlphaSatelliteBoxType[monomerCount];
        double identitySum = 0;
        int matchedCount = 0;
        string? overallBestName = null;
        double overallBestIdentity = double.NegativeInfinity;

        for (int i = 0; i < monomerCount; i++)
        {
            double bestId = double.NegativeInfinity;
            AlphaSatelliteBoxType bestBox = AlphaSatelliteBoxType.None;
            string? bestName = null;

            foreach (var rm in refMonomers)
            {
                var alignment = SequenceAligner.GlobalAlign(monomers[i], rm.Sequence);
                double id = SequenceAligner.CalculateStatistics(alignment).Identity;
                if (id > bestId)
                {
                    bestId = id;
                    bestBox = rm.BoxType;
                    bestName = rm.Name;
                }
            }

            identitySum += bestId;
            if (bestId >= MinReferenceIdentityPercent)
            {
                boxTypes[i] = bestBox;
                matchedCount++;
            }
            else
            {
                boxTypes[i] = AlphaSatelliteBoxType.None;
            }

            if (bestId > overallBestIdentity)
            {
                overallBestIdentity = bestId;
                overallBestName = bestName;
            }
        }

        double meanIdentity = identitySum / monomerCount;

        // Not alpha-satellite when no monomer cleared the identity bar.
        if (matchedCount == 0)
            return new SuprachromosomalFamilyResult(false, SuprachromosomalFamily.Unknown, 0, empty, null, meanIdentity);

        // 3) HOR period (reuse the validated detector). 1 = monomeric.
        int period = DetectHigherOrderRepeat(upper).MonomersPerUnit;
        if (period < 1)
            period = 1;

        // 4) Box-type pattern of the first HOR unit (in order).
        int unitLen = Math.Min(period, monomerCount);
        var pattern = new AlphaSatelliteBoxType[unitLen];
        Array.Copy(boxTypes, 0, pattern, 0, unitLen);

        // 5) Assign SF from period + A/B composition.
        var family = ClassifyFamily(period, boxTypes, matchedCount, monomerCount);

        // SF1 (J1.J2) and SF2 (D1.D2) are both A->B dimers and cannot be separated from the bundled
        // CC0 reference. Strict mode throws rather than returning the unresolved Sf1OrSf2Dimeric call.
        if (family == SuprachromosomalFamily.Sf1OrSf2Dimeric)
            Seqeron.Genomics.Core.LimitationPolicy.Enforce("CHROM-CENT-001");

        return new SuprachromosomalFamilyResult(
            true, family, period, pattern, overallBestName, meanIdentity);
    }

    /// <summary>
    /// Assigns the SF from the HOR period and the A/B-box composition per the
    /// Shepelev/Alexandrov classification (see region comment for the sourced rules).
    /// </summary>
    private static SuprachromosomalFamily ClassifyFamily(
        int period, AlphaSatelliteBoxType[] boxTypes, int matchedCount, int monomerCount)
    {
        int aCount = boxTypes.Count(b => b == AlphaSatelliteBoxType.A);
        int bCount = boxTypes.Count(b => b == AlphaSatelliteBoxType.B);

        // SF3 — pentameric ancestry (W1–W5). The diagnostic is a HOR period that is a positive
        // multiple of five (5, 10, …) — SF3 arrays are built on a pentameric unit (Waye & Willard
        // 1986; Shepelev 2009; PMC6121732). Diverged-pentamer multimers (e.g. the dodecameric DXZ1
        // whose period is reported as 12) are NOT period-5 multiples and are NOT tagged SF3 from
        // the CC0 reference — see the residual.
        if (period >= 5 && period % 5 == 0)
            return SuprachromosomalFamily.Sf3;

        // SF4 — monomeric, A-type only (M1 is A-type). Require the array to be all A-type.
        // A monomeric array mixing A and B monomers without a regular period is the SF5-like
        // irregular R1/R2 pattern. A homogeneous B-only array matches no published SF
        // (every SF contains A-type monomers: J1, D2, W4/W5, M1, R2 — McNulty & Sullivan 2018)
        // → Unknown.
        if (period == 1)
        {
            if (bCount == 0 && aCount > 0)
                return SuprachromosomalFamily.Sf4;
            return aCount > 0 && bCount > 0
                ? SuprachromosomalFamily.Sf5
                : SuprachromosomalFamily.Unknown;
        }

        // SF1/SF2 — dimeric (J1·J2 or D1·D2). Both are exactly one A-type + one B-type monomer per
        // unit (J1=A, J2=B; D1=B, D2=A — McNulty & Sullivan 2018). A period-2 array whose unit is
        // not A+B (e.g. two A-type monomers) is not an SF1/SF2 dimer → Unknown.
        if (period == 2)
        {
            int unitA = 0, unitB = 0;
            for (int i = 0; i < Math.Min(2, boxTypes.Length); i++)
            {
                if (boxTypes[i] == AlphaSatelliteBoxType.A) unitA++;
                else if (boxTypes[i] == AlphaSatelliteBoxType.B) unitB++;
            }
            return unitA == 1 && unitB == 1
                ? SuprachromosomalFamily.Sf1OrSf2Dimeric
                : SuprachromosomalFamily.Unknown;
        }

        // SF5 — irregular A/B alternation with no regular HOR period but both box types present.
        if (aCount > 0 && bCount > 0)
            return SuprachromosomalFamily.Sf5;

        return SuprachromosomalFamily.Unknown;
    }

    #endregion

    #region Cytogenetic Bands

    /// <summary>
    /// Predicts G-band pattern from sequence.
    /// </summary>
    public static IEnumerable<CytogeneticBand> PredictGBands(
        string chromosomeName,
        string sequence,
        int bandSize = 5000000,
        double darkBandGcThreshold = 0.37,
        double lightBandGcThreshold = 0.45)
    {
        if (string.IsNullOrEmpty(sequence))
            yield break;

        sequence = SequenceCase.ToUpperAscii(sequence);
        int bandNumber = 1;
        int arm = 1; // p arm = 1, q arm = 2

        for (int i = 0; i < sequence.Length; i += bandSize)
        {
            int end = Math.Min(i + bandSize, sequence.Length);
            string region = sequence[i..end];

            // Calculate GC content
            int total = region.Count(c => c != 'N');
            double gcContent = total > 0 ? region.CalculateGcFractionFast() : 0.5;

            // Determine stain type
            string stain;
            if (gcContent < darkBandGcThreshold)
                stain = "gpos100"; // Dark band
            else if (gcContent < lightBandGcThreshold)
                stain = "gpos50";  // Medium band
            else
                stain = "gneg";    // Light band

            // Estimate gene density (simplified - AT-rich regions have lower gene density)
            double geneDensity = gcContent * 2; // Simplified correlation

            string bandName = $"{chromosomeName}{(arm == 1 ? "p" : "q")}{bandNumber}";

            yield return new CytogeneticBand(
                chromosomeName,
                i,
                end - 1,
                bandName,
                stain,
                gcContent,
                geneDensity);

            bandNumber++;

            // Switch arms at midpoint (simplified)
            if (i + bandSize >= sequence.Length / 2 && arm == 1)
            {
                arm = 2;
                bandNumber = 1;
            }
        }
    }

    /// <summary>
    /// Identifies heterochromatin regions.
    /// </summary>
    public static IEnumerable<(int Start, int End, string Type)> FindHeterochromatinRegions(
        string sequence,
        int windowSize = 100000,
        double minRepeatContent = 0.5)
    {
        if (string.IsNullOrEmpty(sequence))
            yield break;

        sequence = SequenceCase.ToUpperAscii(sequence);
        int? regionStart = null;

        for (int i = 0; i < sequence.Length - windowSize; i += windowSize / 2)
        {
            string window = sequence.Substring(i, windowSize);
            double repeatContent = EstimateRepeatContent(window);

            if (repeatContent >= minRepeatContent)
            {
                if (!regionStart.HasValue)
                    regionStart = i;
            }
            else if (regionStart.HasValue)
            {
                string type = DetermineHeterochromatinType(sequence, regionStart.Value, i);
                yield return (regionStart.Value, i - 1, type);
                regionStart = null;
            }
        }

        if (regionStart.HasValue)
        {
            yield return (regionStart.Value, sequence.Length - 1, "Constitutive");
        }
    }

    /// <summary>
    /// Determines heterochromatin type.
    /// </summary>
    private static string DetermineHeterochromatinType(string sequence, int start, int end)
    {
        // Check position
        double position = (start + end) / 2.0 / sequence.Length;

        if (position < 0.05 || position > 0.95)
            return "Telomeric";
        if (position > 0.45 && position < 0.55)
            return "Centromeric";

        return "Constitutive";
    }

    #endregion

    #region Synteny Analysis

    /// <summary>
    /// Identifies synteny blocks between two genomes.
    /// </summary>
    public static IEnumerable<SyntenyBlock> FindSyntenyBlocks(
        IEnumerable<(string Chr1, int Start1, int End1, string Gene1,
                    string Chr2, int Start2, int End2, string Gene2)> orthologPairs,
        int minGenes = 3,
        int maxGap = 10)
    {
        var pairs = orthologPairs.ToList();

        if (pairs.Count < minGenes)
            yield break;

        // Group by chromosome pairs
        var chromPairs = pairs.GroupBy(p => (p.Chr1, p.Chr2));

        foreach (var group in chromPairs)
        {
            // Sort by position in first genome
            var sorted = group.OrderBy(p => p.Start1).ToList();

            // Find collinear runs
            int blockStart = 0;
            bool isForward = true;

            for (int i = 1; i < sorted.Count; i++)
            {
                var prev = sorted[i - 1];
                var curr = sorted[i];

                // Check if positions are collinear
                bool collinear = false;
                bool currentForward = curr.Start2 > prev.End2;

                if (i == 1)
                    isForward = currentForward;

                if (currentForward == isForward)
                {
                    int gap1 = curr.Start1 - prev.End1;
                    int gap2 = Math.Abs(curr.Start2 - prev.End2);

                    if (gap1 <= maxGap * 1000000 && gap2 <= maxGap * 1000000)
                        collinear = true;
                }

                if (!collinear || i == sorted.Count - 1)
                {
                    int blockEnd = collinear ? i : i - 1;
                    int geneCount = blockEnd - blockStart + 1;

                    if (geneCount >= minGenes)
                    {
                        var blockGenes = sorted.Skip(blockStart).Take(geneCount).ToList();
                        var first = blockGenes[0];
                        var last = blockGenes[^1];

                        yield return new SyntenyBlock(
                            group.Key.Chr1,
                            first.Start1,
                            last.End1,
                            group.Key.Chr2,
                            Math.Min(first.Start2, last.Start2),
                            Math.Max(first.End2, last.End2),
                            isForward ? '+' : '-',
                            geneCount,
                            double.NaN); // Not computable from coordinate-only input
                    }

                    blockStart = i;
                    if (i < sorted.Count - 1)
                        isForward = sorted[i + 1].Start2 > curr.End2;
                }
            }
        }
    }

    /// <summary>
    /// Detects chromosomal rearrangements from synteny blocks.
    /// </summary>
    public static IEnumerable<ChromosomalRearrangement> DetectRearrangements(
        IEnumerable<SyntenyBlock> syntenyBlocks)
    {
        var blocks = syntenyBlocks.OrderBy(b => b.Species1Chromosome)
                                  .ThenBy(b => b.Species1Start)
                                  .ToList();

        for (int i = 0; i < blocks.Count - 1; i++)
        {
            var current = blocks[i];
            var next = blocks[i + 1];

            // Same chromosome in species1
            if (current.Species1Chromosome == next.Species1Chromosome)
            {
                // Check for inversion
                if (current.Species2Chromosome == next.Species2Chromosome &&
                    current.Strand != next.Strand)
                {
                    yield return new ChromosomalRearrangement(
                        "Inversion",
                        current.Species1Chromosome,
                        current.Species1End,
                        null,
                        next.Species1Start,
                        next.Species1Start - current.Species1End,
                        $"Inversion between {current.Species1Chromosome}:{current.Species1End}-{next.Species1Start}");
                }

                // Check for translocation
                if (current.Species2Chromosome != next.Species2Chromosome)
                {
                    yield return new ChromosomalRearrangement(
                        "Translocation",
                        current.Species1Chromosome,
                        current.Species1End,
                        next.Species2Chromosome,
                        next.Species2Start,
                        null,
                        $"Translocation from {current.Species2Chromosome} to {next.Species2Chromosome}");
                }

                // Check for deletion (same species2 chromosome, same strand, asymmetric gap)
                // Per Wikipedia (Chromosomal rearrangement): deletion = segment is removed
                if (current.Species2Chromosome == next.Species2Chromosome &&
                    current.Strand == next.Strand)
                {
                    int gap1 = next.Species1Start - current.Species1End;
                    int gap2 = current.Strand == '+'
                        ? next.Species2Start - current.Species2End
                        : current.Species2Start - next.Species2End;

                    if (gap1 > 0 && gap2 >= 0 && gap1 > gap2 * 2)
                    {
                        yield return new ChromosomalRearrangement(
                            "Deletion",
                            current.Species1Chromosome,
                            current.Species1End,
                            null,
                            next.Species1Start,
                            gap1 - Math.Max(0, gap2),
                            $"Deletion in species 2: {current.Species1Chromosome}:{current.Species1End}-{next.Species1Start}");
                    }
                }
            }
        }

        // Detect duplications: overlapping species 1 regions mapping to different species 2 locations
        // Per Wikipedia (Chromosomal rearrangement): duplication = segment is copied
        for (int i = 0; i < blocks.Count; i++)
        {
            for (int j = i + 1; j < blocks.Count; j++)
            {
                if (blocks[i].Species1Chromosome == blocks[j].Species1Chromosome)
                {
                    bool overlaps = blocks[i].Species1Start < blocks[j].Species1End &&
                                   blocks[j].Species1Start < blocks[i].Species1End;

                    if (overlaps)
                    {
                        bool sameTarget = blocks[i].Species2Chromosome == blocks[j].Species2Chromosome &&
                            blocks[i].Species2Start == blocks[j].Species2Start &&
                            blocks[i].Species2End == blocks[j].Species2End;

                        if (!sameTarget)
                        {
                            int overlapStart = Math.Max(blocks[i].Species1Start, blocks[j].Species1Start);
                            int overlapEnd = Math.Min(blocks[i].Species1End, blocks[j].Species1End);

                            yield return new ChromosomalRearrangement(
                                "Duplication",
                                blocks[i].Species1Chromosome,
                                overlapStart,
                                blocks[j].Species2Chromosome,
                                blocks[j].Species2Start,
                                overlapEnd - overlapStart,
                                $"Duplication: {blocks[i].Species1Chromosome}:{overlapStart}-{overlapEnd} maps to multiple locations");
                        }
                    }
                }
            }
        }
    }

    #endregion

    #region Aneuploidy Detection

    /// <summary>
    /// Integer copy number of fixed-width bins from read depth, calibrated against the depth of a normal chromosome.
    /// </summary>
    /// <remarks>
    /// <para>Per bin: v = log2(mean depth / <paramref name="medianDepth"/>); n = r·2^v for a pure sample, otherwise
    /// n = max(0, (r·2^v − x·(1 − p)) / p); the call is n rounded half-to-even. This is <c>cnvkit call -m clonal</c>
    /// (<see cref="CopyNumberMath"/>; CNVkit <c>cnvlib/call.py</c>) with r = <paramref name="ploidy"/>, p =
    /// <paramref name="purity"/> and x = the copies in the normal cells. The baseline is one depth for all chromosomes, so
    /// r is the same for sex chromosomes: a single X reads as 1. The cap <paramref name="maxCopyNumber"/> is not part of
    /// CNVkit.</para>
    /// <para>Bins are called independently. Depths are used as given: correct GC/mappability bias and leave out positions
    /// in assembly gaps beforehand, because zero depth is called as copy number 0. A bin or chromosome without
    /// observations gives no state. <c>Confidence</c> = 1 − min(1, |ratio implied by the call − 2^v|) is a distance score,
    /// not a probability.</para>
    /// </remarks>
    /// <param name="depthData">Depth observations; position ≥ 0, depth finite and ≥ 0. Empty → no states.</param>
    /// <param name="medianDepth">Depth at which a chromosome has <paramref name="ploidy"/> copies, usually the median depth
    /// of the autosomes. ≤ 0 → no states.</param>
    /// <param name="binSize">Bin width in bp (≥ 1).</param>
    /// <param name="ploidy">Copies at <paramref name="medianDepth"/> (≥ 1; CNVkit <c>--ploidy</c>).</param>
    /// <param name="purity">Fraction of cells carrying the aberrations, in (0, 1] (CNVkit <c>--purity</c>); also the
    /// fraction of abnormal cells of a mosaic sample. The copy numbers are then those of the abnormal cells.</param>
    /// <param name="expectedCopyNumbers">Copies in the normal cells for chromosomes that differ from
    /// <paramref name="ploidy"/>, e.g. chrX = 1 and chrY = 1 for a male. Used only when <paramref name="purity"/> &lt; 1.</param>
    /// <param name="maxCopyNumber">Largest reported copy number (≥ 1); a call at this value means "at least".</param>
    /// <returns>One state per occupied bin, in position order within each chromosome.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="depthData"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A parameter is out of range, or <paramref name="medianDepth"/> is NaN
    /// or infinite.</exception>
    /// <exception cref="ArgumentException">A depth is NaN, infinite or negative, a position is negative, or an expected
    /// copy number is negative.</exception>
    public static IEnumerable<CopyNumberState> DetectAneuploidy(
        IEnumerable<(string Chromosome, int Position, double Depth)> depthData,
        double medianDepth,
        int binSize = 1000000,
        int ploidy = 2,
        double purity = 1.0,
        IReadOnlyDictionary<string, int>? expectedCopyNumbers = null,
        int maxCopyNumber = 10)
    {
        ArgumentNullException.ThrowIfNull(depthData);
        if (!double.IsFinite(medianDepth))
            throw new ArgumentOutOfRangeException(nameof(medianDepth), medianDepth, "The baseline depth must be finite.");
        ArgumentOutOfRangeException.ThrowIfLessThan(binSize, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(ploidy, 1);
        CopyNumberMath.ValidatePurity(purity);
        ValidateExpectedCopyNumbers(expectedCopyNumbers);
        ArgumentOutOfRangeException.ThrowIfLessThan(maxCopyNumber, 1);

        var data = depthData.ToList();
        foreach (var (chromosome, position, depth) in data)
        {
            if (position < 0 || !double.IsFinite(depth) || depth < 0)
                throw new ArgumentException(
                    $"Positions must be non-negative and depths finite and non-negative, but {chromosome}:{position} has depth {depth}.",
                    nameof(depthData));
        }

        return medianDepth <= 0
            ? []
            : CallBins(data, medianDepth, binSize, ploidy, purity, expectedCopyNumbers, maxCopyNumber);
    }

    private static IEnumerable<CopyNumberState> CallBins(
        List<(string Chromosome, int Position, double Depth)> data,
        double medianDepth,
        int binSize,
        int ploidy,
        double purity,
        IReadOnlyDictionary<string, int>? expectedCopyNumbers,
        int maxCopyNumber)
    {
        foreach (var chromGroup in data.GroupBy(d => d.Chromosome))
        {
            int normalCopies = ExpectedCopies(chromGroup.Key, ploidy, expectedCopyNumbers);

            foreach (var bin in chromGroup.GroupBy(d => d.Position / binSize).OrderBy(g => g.Key))
            {
                double logRatio = Math.Log2(bin.Average(d => d.Depth) / medianDepth);

                double copies = CopyNumberMath.Log2RatioToAbsolute(logRatio, ploidy, normalCopies, purity);
                int copyNumber = (int)Math.Min(Math.Round(copies), maxCopyNumber);

                double impliedRatio = (purity * copyNumber + (1.0 - purity) * normalCopies) / ploidy;
                double observedRatio = Math.Pow(2, logRatio);
                double confidence = 1.0 - Math.Min(1.0, Math.Abs(impliedRatio - observedRatio));

                yield return new CopyNumberState(
                    chromGroup.Key,
                    bin.Key * binSize,
                    (int)Math.Min((bin.Key + 1L) * binSize - 1, int.MaxValue),
                    copyNumber,
                    logRatio,
                    confidence);
            }
        }
    }

    private static int ExpectedCopies(string chromosome, int ploidy, IReadOnlyDictionary<string, int>? expectedCopyNumbers)
        => expectedCopyNumbers is not null && expectedCopyNumbers.TryGetValue(chromosome, out int copies) ? copies : ploidy;

    private static void ValidateExpectedCopyNumbers(IReadOnlyDictionary<string, int>? expectedCopyNumbers)
    {
        if (expectedCopyNumbers is not null && expectedCopyNumbers.Values.Any(copies => copies < 0))
            throw new ArgumentException("Expected copy numbers cannot be negative.", nameof(expectedCopyNumbers));
    }

    /// <summary>
    /// Reports chromosomes on which one abnormal copy number covers at least <paramref name="minFraction"/> of the bins.
    /// </summary>
    /// <remarks>
    /// <para>The default 0.8 is the arm-level aneuploidy cutoff of Taylor et al. 2018 (Cancer Cell 33:676): an arm is
    /// altered when at least 80 % of it is. Here the fraction is a share of bins, so the states must have equal width, as
    /// from <see cref="DetectAneuploidy"/>. When two copy numbers share the largest fraction (possible only for
    /// <paramref name="minFraction"/> ≤ 0.5) none is dominant and nothing is reported.</para>
    /// <para>The term names the absolute copy count, as in <see cref="AnalyzeKaryotype"/> (Monosomy = 1, Disomy = 2 where 2
    /// is not expected, …; above 5 "Polysomy (N copies)").</para>
    /// </remarks>
    /// <param name="copyNumberStates">Per-bin states. Empty → no calls.</param>
    /// <param name="minFraction">Minimum share of bins with the dominant copy number, in (0, 1].</param>
    /// <param name="expectedPloidyLevel">Normal copies of a chromosome (≥ 1).</param>
    /// <param name="expectedCopyNumbers">Normal copies of chromosomes that differ from
    /// <paramref name="expectedPloidyLevel"/> (names matched exactly), e.g. chrX = 1 and chrY = 1 for a male, chrY = 0 for a
    /// female. Without it a normal male X is reported as a monosomy.</param>
    /// <exception cref="ArgumentNullException"><paramref name="copyNumberStates"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="minFraction"/> is outside (0, 1] or
    /// <paramref name="expectedPloidyLevel"/> &lt; 1.</exception>
    /// <exception cref="ArgumentException">A state or an expected copy number is negative.</exception>
    public static IEnumerable<(string Chromosome, int CopyNumber, string Type)> IdentifyWholeChromosomeAneuploidy(
        IEnumerable<CopyNumberState> copyNumberStates,
        double minFraction = 0.8,
        int expectedPloidyLevel = 2,
        IReadOnlyDictionary<string, int>? expectedCopyNumbers = null)
    {
        ArgumentNullException.ThrowIfNull(copyNumberStates);
        if (!(minFraction > 0 && minFraction <= 1))
            throw new ArgumentOutOfRangeException(nameof(minFraction), minFraction, "The minimum fraction must be in (0, 1].");
        ArgumentOutOfRangeException.ThrowIfLessThan(expectedPloidyLevel, 1);
        ValidateExpectedCopyNumbers(expectedCopyNumbers);

        var states = copyNumberStates.ToList();
        if (states.Any(s => s.CopyNumber < 0))
            throw new ArgumentException("Copy numbers cannot be negative.", nameof(copyNumberStates));

        return CallWholeChromosomes(states, minFraction, expectedPloidyLevel, expectedCopyNumbers);
    }

    private static IEnumerable<(string Chromosome, int CopyNumber, string Type)> CallWholeChromosomes(
        List<CopyNumberState> states,
        double minFraction,
        int expectedPloidyLevel,
        IReadOnlyDictionary<string, int>? expectedCopyNumbers)
    {
        foreach (var chromGroup in states.GroupBy(s => s.Chromosome))
        {
            var ranked = chromGroup
                .GroupBy(s => s.CopyNumber)
                .Select(g => (CopyNumber: g.Key, Bins: g.Count()))
                .OrderByDescending(g => g.Bins)
                .ToList();

            var dominant = ranked[0];
            bool isTied = ranked.Count > 1 && ranked[1].Bins == dominant.Bins;
            double fraction = dominant.Bins / (double)chromGroup.Count();

            if (!isTied
                && fraction >= minFraction
                && dominant.CopyNumber != ExpectedCopies(chromGroup.Key, expectedPloidyLevel, expectedCopyNumbers))
            {
                yield return (chromGroup.Key, dominant.CopyNumber, GetAneuploidyTerm(dominant.CopyNumber));
            }
        }
    }

    #endregion

    #region Utility Methods

    /// <summary>
    /// Calculates chromosome arm ratio (p/q).
    /// </summary>
    public static double CalculateArmRatio(int centromerePosition, int chromosomeLength)
    {
        if (centromerePosition <= 0 || chromosomeLength <= 0)
            return 0;

        int pArmLength = centromerePosition;
        int qArmLength = chromosomeLength - centromerePosition;

        return qArmLength > 0 ? pArmLength / (double)qArmLength : 0;
    }

    /// <summary>
    /// Classifies a chromosome by its arm ratio per Levan, Fredga &amp; Sandberg (1964),
    /// "Nomenclature for centromeric position on chromosomes", Hereditas 52(2):201-220.
    /// </summary>
    /// <param name="armRatio">Arm-length ratio of the two arms (either p/q or q/p — the value is
    /// normalised internally to r = long/short ≥ 1). A value ≤ 0 denotes a degenerate single-arm
    /// chromosome (one arm absent).</param>
    /// <returns>The Levan category. With r = long-arm / short-arm:
    /// metacentric (1.0 ≤ r ≤ 1.7), submetacentric (1.7 &lt; r ≤ 3.0),
    /// subtelocentric (3.0 &lt; r &lt; 7.0), acrocentric (r ≥ 7.0); telocentric when one arm is absent.
    /// Boundaries 1.7 / 3.0 / 7.0 and the long/short normalisation match
    /// <see cref="DetermineCentromereType"/>.</returns>
    public static string ClassifyChromosomeByArmRatio(double armRatio)
    {
        // Degenerate / single-arm chromosome → telocentric (centromere at one end).
        if (armRatio <= 0)
            return "Telocentric";

        // Normalise to r = long arm / short arm (≥ 1); the input may be p/q or q/p.
        double r = armRatio >= 1.0 ? armRatio : 1.0 / armRatio;

        return r switch
        {
            <= 1.7 => "Metacentric",
            <= 3.0 => "Submetacentric",
            < 7.0 => "Subtelocentric",
            _ => "Acrocentric"
        };
    }

    /// <summary>
    /// Estimates chromosome age from telomere length.
    /// </summary>
    public static double EstimateCellDivisionsFromTelomereLength(
        int currentLength,
        int birthLength = 15000,
        int lossPerDivision = 50)
    {
        if (lossPerDivision <= 0)
            return 0;

        int lost = birthLength - currentLength;
        return Math.Max(0, lost / (double)lossPerDivision);
    }

    #endregion
}
