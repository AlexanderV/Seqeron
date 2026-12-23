namespace Seqeron.Genomics.Chromosome;

/// <summary>
/// Provides chromosome-level analysis algorithms.
/// Includes karyotyping, centromere/telomere detection, synteny analysis, and aneuploidy detection.
/// </summary>
public static partial class ChromosomeAnalyzer
{
    #region Constants

    /// <summary>
    /// Human telomere repeat sequence.
    /// </summary>
    public const string HumanTelomereRepeat = "TTAGGG";

    /// <summary>
    /// Variant units interspersed with TTAGGG in the proximal part of human telomeres (Baird et al. 1995, EMBO J 14:5433).
    /// </summary>
    public static IReadOnlyList<string> HumanTelomereVariantRepeats { get; } =
        Array.AsReadOnly(new[] { "TCAGGG", "TGAGGG", "TTGGGG" });

    /// <summary>
    /// Human alpha-satellite consensus monomer (171 bp): Vissel B, Choo KH (1987), Nucleic Acids Res 15:6751-6752,
    /// "Human alpha satellite DNA - consensus sequence and conserved regions"; EMBL/ENA entry X07685.1.
    /// </summary>
    public const string AlphaSatelliteConsensus =
        "CATTCTCAGAAACTTCTTTGTGATGTGTGCATTCAACTCACAGAGTTGAACCTTCCTTTTCATAGAGCAGTTTTGAAACACTCTTTTTGTAGAATCTGCAA" +
        "GTGGATATTTGGACCGCTTTGAGGCCTTCGTTGGAAACGGGAATATCTTCATATAAAAACTAGACAGAAG";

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
    /// Synteny block between two genomes.
    /// </summary>
    /// <param name="Species1Chromosome">Chromosome of the first genome.</param>
    /// <param name="Species1Start">Lowest gene start on the first chromosome.</param>
    /// <param name="Species1End">Highest gene end on the first chromosome.</param>
    /// <param name="Species2Chromosome">Chromosome of the second genome.</param>
    /// <param name="Species2Start">Lowest gene start on the second chromosome.</param>
    /// <param name="Species2End">Highest gene end on the second chromosome.</param>
    /// <param name="Strand">'+' when the gene order is the same in both genomes, '-' when it is reversed.</param>
    /// <param name="GeneCount">Number of ortholog pairs in the block.</param>
    /// <param name="SequenceIdentity">Sequence identity; NaN when unknown, as for blocks found from coordinates.</param>
    public readonly record struct SyntenyBlock(
        string Species1Chromosome,
        int Species1Start,
        int Species1End,
        string Species2Chromosome,
        int Species2Start,
        int Species2End,
        char Strand,
        int GeneCount,
        [property: System.Text.Json.Serialization.JsonNumberHandling(System.Text.Json.Serialization.JsonNumberHandling.AllowNamedFloatingPointLiterals)] double SequenceIdentity);

    /// <summary>
    /// Chromosomal rearrangement of the second genome relative to the first.
    /// </summary>
    /// <param name="Type">"Inversion", "Translocation", "Duplication", "Deletion", "Insertion" or, when asked for,
    /// "DivergedRegion".</param>
    /// <param name="Chromosome1">Chromosome of the first genome.</param>
    /// <param name="Position1">Start of the affected region on <paramref name="Chromosome1"/>.</param>
    /// <param name="Chromosome2">Chromosome of the second genome that <paramref name="Position2"/> refers to; null when
    /// <paramref name="Position2"/> is the end of the region on <paramref name="Chromosome1"/>.</param>
    /// <param name="Position2">End of the region on the first genome, or the start of its counterpart on the second.</param>
    /// <param name="Size">Length of the affected region (end − start), for deletions and insertions the net length,
    /// for a diverged region the bases between the blocks in the first genome, for tandem copies the shared bases.</param>
    /// <param name="Description">Summary for display.</param>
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
    /// <param name="UnroundedCopyNumber">Copy number before rounding and capping (CNVkit <c>absolute_clonal</c>). Its distance
    /// from <paramref name="CopyNumber"/> shows how well the bin fits the call.</param>
    public readonly record struct CopyNumberState(
        string Chromosome,
        int Start,
        int End,
        int CopyNumber,
        // −∞ (a bin with zero depth) is written as the JSON literal "-Infinity" instead of failing serialization.
        [property: System.Text.Json.Serialization.JsonNumberHandling(System.Text.Json.Serialization.JsonNumberHandling.AllowNamedFloatingPointLiterals)] double LogRatio,
        double UnroundedCopyNumber);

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
    /// "Trisomy sex chromosomes (chrX, chrX, chrY)". When the input has no sex chromosome and
    /// <paramref name="expectedSexChromosomeCount"/> is null, sex chromosomes are not assessed.</para>
    /// <para>The composition is assessed where the total cannot show the defect: a complement with Y but no X, such as 46,YY,
    /// adds "Nullisomy chrX", because every euploid complement of two or more sets has the X of the egg (46,YY
    /// embryos "are presumed to be non-viable", PMC9784364). The same holds for W without Z. Only chromosomes
    /// named X, Y, Z or W, with or without "chr", are assessed this way; a haploid set may hold Y alone.</para>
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

        if (expectedPloidyLevel >= 2)
        {
            abnormalities.AddRange(MissingObligateSexChromosomes(sexChroms)
                .Select(name => $"{GetAneuploidyTerm(0)} {name}"));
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

    /// <summary>"chrX" for a complement with chrY but without chrX, "Z" for one with W but without Z.</summary>
    private static IEnumerable<string> MissingObligateSexChromosomes(IReadOnlyList<string> names)
    {
        var baseNames = names.Select(GetChromosomeBaseName).Distinct(StringComparer.Ordinal).ToList();
        foreach (var (hemizygous, obligate) in new[] { ("Y", "X"), ("W", "Z") })
        {
            string? present = baseNames.Find(name => IsChromosome(name, hemizygous));
            if (present is not null && !baseNames.Exists(name => IsChromosome(name, obligate)))
                yield return present[..^1] + (char.IsLower(present[^1]) ? obligate.ToLowerInvariant() : obligate);
        }

        static bool IsChromosome(string name, string symbol) =>
            name.Equals(symbol, StringComparison.OrdinalIgnoreCase)
            || name.Equals("chr" + symbol, StringComparison.OrdinalIgnoreCase);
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
    /// <c>UnroundedPloidy</c> is <c>2 · ratio</c> itself: near an integer the depth fits one ploidy, half-way between two it
    /// fits neither, and a value beyond <paramref name="maxPloidy"/> shows that the call was clamped.
    /// </remarks>
    /// <param name="normalizedDepths">Depths (finite, ≥ 0). Empty → (2, NaN).</param>
    /// <param name="expectedDiploidDepth">Depth of a diploid locus on the same scale (finite, &gt; 0).</param>
    /// <param name="maxPloidy">Upper clamp (≥ 1), default 8. Raise it for higher polyploids.</param>
    /// <exception cref="ArgumentNullException"><paramref name="normalizedDepths"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="expectedDiploidDepth"/> is not finite positive, or
    /// <paramref name="maxPloidy"/> &lt; 1.</exception>
    /// <exception cref="ArgumentException">A depth is NaN, infinite or negative (remove bins without data first).</exception>
    public static (int PloidyLevel, double UnroundedPloidy) DetectPloidy(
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
            return (2, double.NaN);

        double copies = StatisticsHelper.Median(depths) / expectedDiploidDepth * 2;
        int ploidy = (int)Math.Clamp(Math.Round(copies), 1, maxPloidy);

        return (ploidy, copies);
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
    /// Ginkgo (Garvin et al. 2015, Nat Methods 12:1058; <c>scripts/process.R</c>, "Determine Copy Number (SoS Method)"; BSD, see Resources/ChromosomeAnalyzer.LICENSE.md).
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
    /// scan of <c>seqtk telo</c> (H. Li, seqtk 1.5-r133, <c>stk_telo</c>; github.com/lh3/seqtk; MIT, see Resources/ChromosomeAnalyzer.LICENSE.md).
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
    /// (<paramref name="minTelomereLength"/>, 300 bp as in teloscope <c>--min-block-length</c>) instead of seqtk's min score
    /// (also 300);
    /// <c>RepeatPurity</c> = motif hits / scored positions inside the reported tract (derived from the
    /// same score profile: purity = (maxScore + p·scored) / ((1 + p)·scored)); rotations of the
    /// <paramref name="variantRepeats"/> can count as hits too. The proximal part of human telomeres contains TCAGGG,
    /// TGAGGG and TTGGGG units (Baird et al. 1995, EMBO J 14:5433), which seqtk scores as misses.</para>
    /// <para><c>IsCriticallyShort</c> looks at every measured tract, also one below
    /// <paramref name="minTelomereLength"/>, because the shortest telomere decides (Hemann et al. 2001, Cell 107:67). An
    /// end without any tract is not assessed: the sequence may simply not reach the chromosome end. The default 3000 bp is the
    /// limit below which HT Q-FISH studies of human blood count a telomere as short (e.g. Sanchez-Vazquez et al. 2021, Aging
    /// 13:1); it is no limit of function: telomeres that had fused kept at most 12.8 repeats (Capper et al. 2007, Genes Dev
    /// 21:2495).</para>
    /// </remarks>
    /// <param name="chromosomeName">Name copied to the result.</param>
    /// <param name="sequence">Chromosome sequence (5'→3', top strand). Null/empty → no telomeres.</param>
    /// <param name="telomereRepeat">3'-end (G-rich) repeat unit, A/C/G/T only (default TTAGGG).</param>
    /// <param name="searchLength">Maximum distance from each end that is scanned.</param>
    /// <param name="minTelomereLength">Minimum tract length for <c>Has*Telomere</c>.</param>
    /// <param name="criticalLength">A measured tract (length &gt; 0) shorter than this sets <c>IsCriticallyShort</c>.</param>
    /// <param name="penalty">Score penalty for a non-motif position (seqtk <c>-p</c>, default 1; sign ignored).</param>
    /// <param name="maxDrop">X-drop: stop when the score falls this far below the maximum (seqtk <c>-d</c>, default 2000).</param>
    /// <param name="variantRepeats">Variant units that count as hits, 3'-end orientation, as long as
    /// <paramref name="telomereRepeat"/>, e.g. <see cref="HumanTelomereVariantRepeats"/>. Null = none, as in seqtk.</param>
    /// <exception cref="ArgumentException">A repeat is empty, holds a base other than A/C/G/T, or a variant differs in
    /// length.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="maxDrop"/> is negative.</exception>
    public static TelomereResult AnalyzeTelomeres(
        string chromosomeName,
        string sequence,
        string telomereRepeat = "TTAGGG",
        int searchLength = 10000,
        int minTelomereLength = 300,
        int criticalLength = 3000,
        int penalty = 1,
        int maxDrop = 2000,
        IReadOnlyCollection<string>? variantRepeats = null)
    {
        if (string.IsNullOrEmpty(sequence))
        {
            return new TelomereResult(chromosomeName, false, 0, false, 0, 0, 0, false);
        }

        ArgumentOutOfRangeException.ThrowIfNegative(maxDrop);
        var units = ValidateTelomereRepeats(telomereRepeat, variantRepeats);

        if (penalty < 0) penalty = -penalty; // seqtk: if (penalty < 0) penalty = -penalty
        sequence = SequenceCase.ToUpperAscii(sequence);
        int n = sequence.Length;
        int k = telomereRepeat.Length;
        int window = Math.Min(Math.Max(searchLength, 0), n);

        var rotations3 = Rotations(units);
        var rotations5 = Rotations(units.Select(DnaSequence.GetReverseComplementString));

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

        bool isCritical = (length5 > 0 && length5 < criticalLength) ||
                          (length3 > 0 && length3 < criticalLength);

        return new TelomereResult(
            chromosomeName,
            has5Prime, length5,
            has3Prime, length3,
            purity5, purity3,
            isCritical);
    }

    private static bool IsAcgt(char c) => c is 'A' or 'C' or 'G' or 'T';

    private static HashSet<string> Rotations(IEnumerable<string> units) =>
        units.SelectMany(unit => Enumerable.Range(0, unit.Length).Select(r => unit[r..] + unit[..r]))
            .ToHashSet(StringComparer.Ordinal);

    /// <summary>The repeat followed by its variants, in upper case.</summary>
    private static List<string> ValidateTelomereRepeats(string telomereRepeat, IReadOnlyCollection<string>? variantRepeats)
    {
        RequireUnambiguous(telomereRepeat, nameof(telomereRepeat));
        var units = new List<string> { SequenceCase.ToUpperAscii(telomereRepeat) };
        foreach (string variant in variantRepeats ?? [])
        {
            RequireUnambiguous(variant, nameof(variantRepeats));
            if (variant.Length != telomereRepeat.Length)
                throw new ArgumentException("A variant repeat must be as long as the telomere repeat.", nameof(variantRepeats));
            units.Add(SequenceCase.ToUpperAscii(variant));
        }

        return units;

        static void RequireUnambiguous(string repeat, string paramName)
        {
            if (string.IsNullOrEmpty(repeat))
                throw new ArgumentException("Telomere repeat cannot be null or empty.", paramName);
            if (!SequenceCase.ToUpperAscii(repeat).All(IsAcgt))
                throw new ArgumentException(
                    "Telomere repeat must contain only A/C/G/T (seqtk telo asserts an unambiguous motif).", paramName);
        }
    }

    /// <summary>
    /// Estimates telomere length (bp) from a qPCR T/S ratio with a single-point calibration:
    /// <c>referenceLength · tsRatio / referenceRatio</c>.
    /// </summary>
    /// <remarks>
    /// T/S is proportional to the average telomere length (Cawthon 2002, Nucleic Acids Res 30:e47). TRF lengths also
    /// contain a subtelomeric part, so a calibration against TRF has an intercept: use
    /// <see cref="EstimateTelomereLengthFromCalibration"/> for those.
    /// </remarks>
    /// <param name="tsRatio">T/S ratio of the sample (finite, ≥ 0).</param>
    /// <param name="referenceRatio">T/S ratio of the reference DNA (finite, &gt; 0); 1 when the ratios are relative to it.</param>
    /// <param name="referenceLength">Telomere length measured for the reference DNA of the assay, in bp (finite, &gt; 0).</param>
    /// <exception cref="ArgumentOutOfRangeException">An argument is out of range.</exception>
    public static double EstimateTelomereLengthFromTSRatio(
        double tsRatio,
        double referenceRatio,
        double referenceLength)
    {
        RequireTsRatio(tsRatio);
        RequireFinitePositive(referenceRatio, nameof(referenceRatio));
        RequireFinitePositive(referenceLength, nameof(referenceLength));

        return referenceLength * tsRatio / referenceRatio;
    }

    /// <summary>
    /// Estimates telomere length (bp) from a qPCR T/S ratio with a linear calibration against TRF lengths:
    /// <c>intercept + slope · tsRatio</c>.
    /// </summary>
    /// <remarks>
    /// Example: NHANES 1999-2002 (Blackburn laboratory, IMR90 fibroblasts at different population doublings) gives
    /// bp = 3274 + 2413 · T/S. The coefficients hold only for the reference DNA and the protocol they were measured with
    /// (NHANES documentation, TELO_A), so there are no defaults. The line is not clamped: with a negative intercept a T/S
    /// ratio below the calibrated range can give a negative length.
    /// </remarks>
    /// <param name="tsRatio">T/S ratio of the sample (finite, ≥ 0).</param>
    /// <param name="slope">bp per unit of T/S (finite, &gt; 0).</param>
    /// <param name="intercept">Length in bp at T/S = 0 (finite).</param>
    /// <exception cref="ArgumentOutOfRangeException">An argument is out of range.</exception>
    public static double EstimateTelomereLengthFromCalibration(double tsRatio, double slope, double intercept)
    {
        RequireTsRatio(tsRatio);
        RequireFinitePositive(slope, nameof(slope));
        if (!double.IsFinite(intercept))
            throw new ArgumentOutOfRangeException(nameof(intercept), intercept, "Must be finite.");

        return intercept + slope * tsRatio;
    }

    private static void RequireTsRatio(double tsRatio)
    {
        if (!double.IsFinite(tsRatio) || tsRatio < 0)
            throw new ArgumentOutOfRangeException(nameof(tsRatio), tsRatio, "The T/S ratio must be finite and non-negative.");
    }

    private static void RequireFinitePositive(double value, string paramName)
    {
        if (!double.IsFinite(value) || value <= 0)
            throw new ArgumentOutOfRangeException(paramName, value, "Must be finite and positive.");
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
    /// <para>GC correction (<paramref name="binGcContent"/> given): the bins of all chromosomes together are fitted by
    /// LOWESS (<see cref="StatisticsHelper.Lowess"/>) as ln(depth) against GC fraction, and every depth is divided by the
    /// fitted one: <c>lowess.gc</c> of Baslan et al. 2012 (Nat Protoc 7:1024), also used by Ginkgo. The result is multiplied by
    /// the median depth of the fitted bins (Yoon et al. 2009, r·m/m_GC), so <paramref name="medianDepth"/> keeps its scale.
    /// Bins of zero depth are not fitted and stay zero. Give the whole genome: a chromosome alone, or a few bins, lets the
    /// curve follow the copy number itself.</para>
    /// <para>Bins are called independently. Mappability bias is not corrected; leave out positions in assembly gaps
    /// beforehand, because zero depth is called as copy number 0. A bin or chromosome without observations gives no state.
    /// The unrounded copy number is returned with every call, as CNVkit computes it.</para>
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
    /// <param name="binGcContent">GC fraction (0-1) of every bin of every chromosome, from <see cref="CalculateBinGcContent"/>
    /// with the same bin width; NaN for a bin without bases, whose depth is left as it is. Null (default) = no
    /// correction.</param>
    /// <param name="gcSpan">Share of the bins used in each local fit, in (0, 1]. The published 0.05 is meant for thousands of
    /// bins; it must cover at least 10.</param>
    /// <returns>One state per occupied bin, in position order within each chromosome.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="depthData"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A parameter is out of range, or <paramref name="medianDepth"/> is NaN
    /// or infinite.</exception>
    /// <exception cref="ArgumentException">A depth is NaN, infinite or negative, a position is negative, or an expected
    /// copy number is negative. Or, with GC correction, an occupied bin has no GC fraction, a fraction is outside [0, 1], or
    /// <paramref name="gcSpan"/> covers fewer than 10 bins.</exception>
    public static IEnumerable<CopyNumberState> DetectAneuploidy(
        IEnumerable<(string Chromosome, int Position, double Depth)> depthData,
        double medianDepth,
        int binSize = 1000000,
        int ploidy = 2,
        double purity = 1.0,
        IReadOnlyDictionary<string, int>? expectedCopyNumbers = null,
        int maxCopyNumber = 10,
        IReadOnlyDictionary<string, IReadOnlyList<double>>? binGcContent = null,
        double gcSpan = 0.05)
    {
        ArgumentNullException.ThrowIfNull(depthData);
        if (!double.IsFinite(medianDepth))
            throw new ArgumentOutOfRangeException(nameof(medianDepth), medianDepth, "The baseline depth must be finite.");
        ArgumentOutOfRangeException.ThrowIfLessThan(binSize, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(ploidy, 1);
        CopyNumberMath.ValidatePurity(purity);
        ValidateExpectedCopyNumbers(expectedCopyNumbers);
        ArgumentOutOfRangeException.ThrowIfLessThan(maxCopyNumber, 1);
        if (!(gcSpan > 0 && gcSpan <= 1))
            throw new ArgumentOutOfRangeException(nameof(gcSpan), gcSpan, "The span must be in (0, 1].");

        var data = depthData.ToList();
        foreach (var (chromosome, position, depth) in data)
        {
            if (position < 0 || !double.IsFinite(depth) || depth < 0)
                throw new ArgumentException(
                    $"Positions must be non-negative and depths finite and non-negative, but {chromosome}:{position} has depth {depth}.",
                    nameof(depthData));
        }

        if (medianDepth <= 0)
            return [];

        var bins = data
            .GroupBy(d => d.Chromosome)
            .SelectMany(chromosome => chromosome
                .GroupBy(d => d.Position / binSize)
                .OrderBy(bin => bin.Key)
                .Select(bin => new DepthBin(chromosome.Key, bin.Key, bin.Average(d => d.Depth))))
            .ToList();
        if (binGcContent is not null)
            bins = CorrectGcBias(bins, binGcContent, gcSpan);

        return CallBins(bins, medianDepth, binSize, ploidy, purity, expectedCopyNumbers, maxCopyNumber);
    }

    /// <summary>Mean depth of bin number <paramref name="Index"/> of a chromosome.</summary>
    private readonly record struct DepthBin(string Chromosome, int Index, double Depth);

    /// <summary>
    /// GC fraction (G+C among A, C, G, T/U) of consecutive bins of a chromosome, for the GC correction of
    /// <see cref="DetectAneuploidy"/>.
    /// </summary>
    /// <param name="sequence">Chromosome sequence (case-insensitive).</param>
    /// <param name="binSize">Bin width in bp (≥ 1), the same as for <see cref="DetectAneuploidy"/>.</param>
    /// <returns>One value per bin, the last bin possibly shorter; NaN for a bin without A, C, G, T or U.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="sequence"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="binSize"/> &lt; 1.</exception>
    public static IReadOnlyList<double> CalculateBinGcContent(string sequence, int binSize = 1000000)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        ArgumentOutOfRangeException.ThrowIfLessThan(binSize, 1);

        var fractions = new List<double>();
        for (long start = 0; start < sequence.Length; start += binSize)
        {
            var bin = sequence.AsSpan((int)start, (int)Math.Min(binSize, sequence.Length - start));
            var (gc, valid) = bin.CountGcAndValidNucleotides();
            fractions.Add(valid > 0 ? gc / (double)valid : double.NaN);
        }

        return fractions;
    }

    private const int MinBinsPerGcFit = 10;

    private static List<DepthBin> CorrectGcBias(
        List<DepthBin> bins, IReadOnlyDictionary<string, IReadOnlyList<double>> binGcContent, double gcSpan)
    {
        var gc = bins.Select(b => GcOf(b, binGcContent)).ToArray();
        int[] fitted = Enumerable.Range(0, bins.Count)
            .Where(i => bins[i].Depth > 0 && !double.IsNaN(gc[i]))
            .OrderBy(i => gc[i])
            .ToArray();
        if (fitted.Length == 0)
            return bins;
        if (gcSpan * fitted.Length < MinBinsPerGcFit)
            throw new ArgumentException(
                $"A span of {gcSpan} covers fewer than {MinBinsPerGcFit} of the {fitted.Length} bins with depth; the correction would remove copy-number changes. Use smaller bins or a larger span.",
                nameof(gcSpan));

        double[] curve = StatisticsHelper.Lowess(
            fitted.Select(i => gc[i]).ToArray(), fitted.Select(i => Math.Log(bins[i].Depth)).ToArray(), gcSpan);
        double scale = StatisticsHelper.Median(fitted.Select(i => bins[i].Depth).ToArray());

        var corrected = new List<DepthBin>(bins);
        for (int k = 0; k < fitted.Length; k++)
        {
            var bin = bins[fitted[k]];
            corrected[fitted[k]] = bin with { Depth = bin.Depth / Math.Exp(curve[k]) * scale };
        }

        return corrected;
    }

    private static double GcOf(DepthBin bin, IReadOnlyDictionary<string, IReadOnlyList<double>> binGcContent)
    {
        if (!binGcContent.TryGetValue(bin.Chromosome, out var fractions) || bin.Index >= fractions.Count)
            throw new ArgumentException($"There is no GC fraction for bin {bin.Index} of {bin.Chromosome}.", nameof(binGcContent));

        double gc = fractions[bin.Index];
        return double.IsNaN(gc) || gc is >= 0 and <= 1
            ? gc
            : throw new ArgumentException($"The GC fraction {gc} of bin {bin.Index} of {bin.Chromosome} is outside [0, 1].", nameof(binGcContent));
    }

    private static IEnumerable<CopyNumberState> CallBins(
        List<DepthBin> bins,
        double medianDepth,
        int binSize,
        int ploidy,
        double purity,
        IReadOnlyDictionary<string, int>? expectedCopyNumbers,
        int maxCopyNumber)
    {
        foreach (var (chromosome, index, depth) in bins)
        {
            int normalCopies = ExpectedCopies(chromosome, ploidy, expectedCopyNumbers);
            double logRatio = Math.Log2(depth / medianDepth);

            double copies = CopyNumberMath.Log2RatioToAbsolute(logRatio, ploidy, normalCopies, purity);
            int copyNumber = (int)Math.Min(Math.Round(copies), maxCopyNumber);

            yield return new CopyNumberState(
                chromosome,
                index * binSize,
                (int)Math.Min((index + 1L) * binSize - 1, int.MaxValue),
                copyNumber,
                logRatio,
                copies);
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
    /// <param name="centromerePosition">Length of the first arm (0 to <paramref name="chromosomeLength"/>).</param>
    /// <param name="chromosomeLength">Chromosome length (≥ 1).</param>
    /// <returns>p/q; 0 when one arm is absent (centromere at either end), which
    /// <see cref="ClassifyChromosomeByArmRatio"/> names telocentric.</returns>
    /// <exception cref="ArgumentOutOfRangeException">The length is not positive or the centromere lies outside the
    /// chromosome.</exception>
    public static double CalculateArmRatio(int centromerePosition, int chromosomeLength)
    {
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(chromosomeLength);
        ArgumentOutOfRangeException.ThrowIfNegative(centromerePosition);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(centromerePosition, chromosomeLength);

        int pArmLength = centromerePosition;
        int qArmLength = chromosomeLength - centromerePosition;

        return qArmLength > 0 ? pArmLength / (double)qArmLength : 0;
    }

    /// <summary>
    /// Classifies a chromosome by its arm ratio per Levan, Fredga &amp; Sandberg (1964),
    /// "Nomenclature for centromeric position on chromosomes", Hereditas 52(2):201-220.
    /// </summary>
    /// <param name="armRatio">Arm-length ratio of the two arms (either p/q or q/p — the value is
    /// normalised internally to r = long/short ≥ 1). A value ≤ 0 or +∞ denotes a degenerate single-arm
    /// chromosome (one arm absent).</param>
    /// <returns>The Levan category. With r = long-arm / short-arm:
    /// metacentric (1.0 ≤ r ≤ 1.7), submetacentric (1.7 &lt; r ≤ 3.0),
    /// subtelocentric (3.0 &lt; r &lt; 7.0), acrocentric (r ≥ 7.0); telocentric when one arm is absent.</returns>
    /// <exception cref="ArgumentException"><paramref name="armRatio"/> is NaN.</exception>
    public static string ClassifyChromosomeByArmRatio(double armRatio)
    {
        if (double.IsNaN(armRatio))
            throw new ArgumentException("The arm ratio is not a number.", nameof(armRatio));

        // Degenerate / single-arm chromosome → telocentric (centromere at one end).
        if (armRatio <= 0 || double.IsPositiveInfinity(armRatio))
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
    /// Estimates the number of cell divisions (population doublings) from the telomere length lost since birth:
    /// <c>max(0, (birthLength − currentLength) / lossPerDivision)</c>.
    /// </summary>
    /// <remarks>
    /// Linear loss without telomerase. In cultured human fibroblasts the mean loss is about 50 bp per generation (Levy et
    /// al. 1992, J Mol Biol 225:951); reviews give 30-150 bp for other cells. Telomeres at birth are 5-15 kb; the default
    /// is the upper end, so it gives the largest estimate. Pass measured values for a real estimate.
    /// </remarks>
    /// <param name="currentLength">Current mean telomere length in bp (≥ 0).</param>
    /// <param name="birthLength">Mean telomere length at birth in bp (≥ 1).</param>
    /// <param name="lossPerDivision">Mean loss per cell division in bp (≥ 1).</param>
    /// <returns>Cell divisions, not rounded; 0 when the telomeres are not shorter than at birth.</returns>
    /// <exception cref="ArgumentOutOfRangeException">An argument is out of range.</exception>
    public static double EstimateCellDivisionsFromTelomereLength(
        int currentLength,
        int birthLength = 15000,
        int lossPerDivision = 50)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(currentLength);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(birthLength);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(lossPerDivision);

        int lost = birthLength - currentLength;
        return Math.Max(0, lost / (double)lossPerDivision);
    }

    #endregion
}
