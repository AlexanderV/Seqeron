namespace Seqeron.Genomics.Annotation;

public static partial class StructuralVariantAnalyzer
{
    #region Absolute copy-number calling (CNVkit call: purity, ploidy, sex chromosomes)

    /// <summary>
    /// Options of <see cref="CallCopyNumbers"/>, the parameters of CNVkit <c>call -m clonal</c>.
    /// </summary>
    public sealed record CopyNumberCallOptions
    {
        /// <summary>Ploidy of the sample cells (CNVkit <c>--ploidy</c>, ≥ 1).</summary>
        public double Ploidy { get; init; } = DiploidPloidy;

        /// <summary>Tumour cell fraction in (0, 1] (CNVkit <c>--purity</c>); 1 is a pure sample.</summary>
        public double Purity { get; init; } = 1.0;

        /// <summary>
        /// Chromosomal sex of the sample (CNVkit <c>--sample-sex</c>). Null treats X and Y like autosomes (CNVkit
        /// always resolves a sex, guessing it from coverage when not given; no guess is made here).
        /// </summary>
        public bool? IsSampleFemale { get; init; }

        /// <summary>
        /// The reference used for the log2 ratios is male, i.e. has one X (CNVkit <c>--male-reference</c> /
        /// <c>-y</c>). Requires <see cref="IsSampleFemale"/>.
        /// </summary>
        public bool IsHaploidXReference { get; init; }

        /// <summary>
        /// Genome build whose pseudo-autosomal regions are treated as diploid (CNVkit
        /// <c>--diploid-parx-genome</c>): "grch37" or "grch38"; null disables. Requires <see cref="IsSampleFemale"/>.
        /// A segment is in a PAR when it lies entirely inside it (0-based inclusive coordinates).
        /// </summary>
        public string? DiploidParXGenome { get; init; }
    }

    // skgenome/genomebuild.py (CNVkit 0.9.14): half-open PAR1X, PAR2X, PAR1Y, PAR2Y.
    private static readonly Dictionary<string, (int Start, int End)[]> PseudoAutosomalRegions =
        new(StringComparer.OrdinalIgnoreCase)
        {
            ["grch37"] = [(60000, 2699520), (154931043, 155260560), (10000, 2649520), (59034049, 59363566)],
            ["grch38"] = [(10000, 2781479), (155701382, 156030895), (10000, 2781479), (56887902, 57217415)],
        };

    private enum SexClass { Autosome, X, Y, ParY }

    /// <summary>
    /// Re-calls the absolute copy number of segments for a given tumour purity, ploidy and sex, as CNVkit 0.9.14
    /// <c>call -m clonal</c> does (<c>cnvlib/call.py</c> <c>do_call</c>). Apply it to segments that carry the
    /// <b>observed</b> log2 ratio (the output of <see cref="DetectCNV"/> or <see cref="SegmentCopyNumber(IEnumerable{ValueTuple{string, int, double, double}}, CircularBinarySegmentation.Options?, IReadOnlyList{double}?)"/>),
    /// once: with purity &lt; 1 the returned log2 ratio is already rescaled.
    /// </summary>
    /// <remarks>
    /// <list type="bullet">
    /// <item>Purity 1: <c>n = r·2^v</c>, with reference copies <c>r = ploidy</c>, or <c>ploidy/2</c> on chrY and on
    /// chrX of a male reference (<c>_reference_copies_pure</c>). The log2 ratio and BAF are unchanged.</item>
    /// <item>Purity &lt; 1: <c>n = max(0, (r·2^v − x(1 − p))/p)</c> (<c>_log2_ratio_to_absolute</c>) with the
    /// reference copies <c>r</c> and expected copies <c>x</c> of
    /// <c>get_as_dframe_and_set_reference_and_expect_copies</c> (which floors <c>ploidy/2</c>, unlike the pure
    /// path, for odd ploidy); the log2 ratio becomes <c>log2(max(n/ploidy, 1e-3))</c>, plus 1 on chrY and on chrX of
    /// a male reference (<c>log2_ratios</c>), and the BAF <c>(b − 0.5(1 − p))/p</c> clamped to [0, 1]
    /// (<c>rescale_baf</c>).</item>
    /// <item>The copy number is <c>n</c> rounded half to even (numpy), saturated at <see cref="int.MaxValue"/>.</item>
    /// </list>
    /// CNVkit's default hard-threshold method (<c>-m threshold</c>) is provided by
    /// <c>Seqeron.Genomics.Oncology.OncologyAnalyzer.CallCopyNumber</c>. Allele-specific <c>cn1</c>/<c>cn2</c> are not
    /// produced.
    /// </remarks>
    /// <param name="segments">Segments with the observed log2 ratio.</param>
    /// <param name="options">Purity, ploidy and sex; null is the pure diploid call without sex handling.</param>
    /// <returns>The segments with re-called copy number, in input order.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="segments"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Ploidy &lt; 1 or not finite, or purity ∉ (0, 1].</exception>
    /// <exception cref="ArgumentException">Unknown PAR build, sex-dependent option without a sample sex, or a NaN log2 ratio.</exception>
    public static IEnumerable<CopyNumberSegment> CallCopyNumbers(
        IEnumerable<CopyNumberSegment> segments,
        CopyNumberCallOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(segments);
        options ??= new CopyNumberCallOptions();
        var par = ValidateCallOptions(options);

        return segments.Select(segment => CallSegment(segment, options, par)).ToList();
    }

    /// <summary>
    /// Identifies CNVs against the copy number expected for each segment's chromosome, as CNVkit <c>export vcf</c>
    /// (<c>segments2vcf</c> with <c>absolute_expect</c>): the ploidy on autosomes (and in PARs on X); on chrX the
    /// ploidy for a female and ⌊ploidy/2⌋ for a male; on chrY 0 for a female and ⌊ploidy/2⌋ for a male. Below is a
    /// deletion, above a duplication. Segments must already be called (<see cref="CallCopyNumbers"/>) with the same
    /// options.
    /// </summary>
    /// <param name="segments">Called segments.</param>
    /// <param name="options">The options used to call them.</param>
    /// <param name="minLength">Reporting filter on the closed length; 0 keeps all.</param>
    public static IEnumerable<StructuralVariant> IdentifyCNVs(
        IEnumerable<CopyNumberSegment> segments,
        CopyNumberCallOptions options,
        int minLength = 0)
    {
        ArgumentNullException.ThrowIfNull(segments);
        ArgumentNullException.ThrowIfNull(options);
        var par = ValidateCallOptions(options);

        return BuildCnvs(segments, segment => CopiesOf(segment, options, par).Expected, minLength);
    }

    private static (int Start, int End)[]? ValidateCallOptions(CopyNumberCallOptions options)
    {
        if (!double.IsFinite(options.Ploidy) || options.Ploidy < 1.0)
            throw new ArgumentOutOfRangeException(nameof(options), options.Ploidy, "Ploidy must be a finite number >= 1.");
        CopyNumberMath.ValidatePurity(options.Purity);

        if (options.IsSampleFemale is null && (options.IsHaploidXReference || options.DiploidParXGenome is not null))
            throw new ArgumentException("A male reference or a PAR genome build requires the sample sex.", nameof(options));

        if (options.DiploidParXGenome is null)
            return null;

        return PseudoAutosomalRegions.TryGetValue(options.DiploidParXGenome, out var regions)
            ? regions
            : throw new ArgumentException("The PAR genome build must be grch37 or grch38.", nameof(options));
    }

    private static SexClass ClassifySexChromosome(
        CopyNumberSegment segment, CopyNumberCallOptions options, (int Start, int End)[]? par)
    {
        if (options.IsSampleFemale is null)
            return SexClass.Autosome;

        string name = segment.Chromosome.StartsWith("chr", StringComparison.OrdinalIgnoreCase)
            ? segment.Chromosome[3..]
            : segment.Chromosome;

        bool Inside(int index) => par is not null && segment.Start >= par[index].Start && segment.End < par[index].End;

        if (name.Equals("X", StringComparison.OrdinalIgnoreCase))
            return Inside(0) || Inside(1) ? SexClass.Autosome : SexClass.X;
        if (name.Equals("Y", StringComparison.OrdinalIgnoreCase))
            return Inside(2) || Inside(3) ? SexClass.ParY : SexClass.Y;
        return SexClass.Autosome;
    }

    // get_as_dframe_and_set_reference_and_expect_copies: (reference, expected) copies, ploidy // 2 on sex chromosomes.
    private static (double Reference, double Expected) CopiesOf(
        CopyNumberSegment segment, CopyNumberCallOptions options, (int Start, int End)[]? par)
    {
        double ploidy = options.Ploidy;
        double half = Math.Floor(ploidy / 2);
        bool female = options.IsSampleFemale == true;

        return ClassifySexChromosome(segment, options, par) switch
        {
            SexClass.X => (options.IsHaploidXReference ? half : ploidy, female ? ploidy : half),
            SexClass.Y => (half, female ? 0 : half),
            SexClass.ParY => (0, 0),
            _ => (ploidy, ploidy),
        };
    }

    private static CopyNumberSegment CallSegment(
        CopyNumberSegment segment, CopyNumberCallOptions options, (int Start, int End)[]? par)
    {
        double log2 = segment.LogRatio;
        if (double.IsNaN(log2))
            throw new ArgumentException("A segment has a NaN log2 ratio.", nameof(segment));

        SexClass sex = ClassifySexChromosome(segment, options, par);
        bool haploidInReference = sex is SexClass.Y or SexClass.ParY || (sex == SexClass.X && options.IsHaploidXReference);
        double purity = options.Purity;

        if (purity >= 1.0)
        {
            // _reference_copies_pure: ploidy / 2 (not floored); PARs are not special here.
            bool y = sex is SexClass.Y or SexClass.ParY;
            double referenceCopies = y || (sex == SexClass.X && options.IsHaploidXReference)
                ? options.Ploidy / 2
                : options.Ploidy;
            double pure = CopyNumberMath.Log2RatioToAbsolute(log2, referenceCopies);
            return segment with { CopyNumber = RoundCopyNumber(pure) };
        }

        var (reference, expected) = CopiesOf(segment, options, par);
        double absolute = CopyNumberMath.Log2RatioToAbsolute(log2, reference, expected, purity);
        double rescaled = CopyNumberMath.AbsoluteToLog2Ratio(absolute, options.Ploidy);
        // log2_ratios: chr_x_filter / chr_y_filter exclude the PARs when a build is given.
        if (haploidInReference && sex != SexClass.ParY)
            rescaled += 1.0;

        double baf = segment.BAlleleFrequency;
        if (!double.IsNaN(baf))
            baf = Math.Clamp((baf - 0.5 * (1 - purity)) / purity, 0.0, 1.0);

        return segment with { CopyNumber = RoundCopyNumber(absolute), LogRatio = rescaled, BAlleleFrequency = baf };
    }

    private static int RoundCopyNumber(double copies) =>
        copies >= int.MaxValue ? int.MaxValue : (int)Math.Round(copies, MidpointRounding.ToEven);

    #endregion
}
