namespace Seqeron.Genomics.Alignment;

/// <summary>Program whose output <see cref="BlastSeg"/> reproduces exactly where the SEG implementations disagree.</summary>
public enum SegCompatibility
{
    /// <summary>The algorithm of <c>blast_seg.c</c> with every segment of a left trim kept, as in the original <c>seg.c</c>.</summary>
    None = 0,

    /// <summary>
    /// BLAST+ (<c>blast_seg.c</c>, <c>segmasker</c>, <c>tblastn</c>): of the segments found in a left trim only the last one is kept,
    /// because <c>s_SegSeq</c> overwrites the link to the others (<c>leftsegs-&gt;next = *segs</c>).
    /// </summary>
    BlastPlus = 1,

    /// <summary>
    /// The stand-alone program of Wootton &amp; Federhen (<c>seg.c</c>, <c>genwin.c</c>; <c>ncbi-seg</c>): its entropy arithmetic, its merge
    /// rule (a merged segment ends where the later one ends, even if that is earlier), its gap rule (without a limit on non-standard
    /// residues, a window with '-' is still not evaluated) and its cut-offs (a negative trigger is not raised to 0 and finds nothing).
    /// </summary>
    NcbiSeg = 2,
}

/// <summary>
/// Settings of the SEG low-complexity segmentation (<see cref="BlastSeg.FindSegments(byte[], SegOptions)"/>). The defaults are those of
/// BLAST+ <c>segmasker</c> (<c>SegParametersNewAa</c>); <see cref="NcbiSeg"/> holds the settings of the stand-alone <c>seg</c> program.
/// </summary>
public sealed record SegOptions
{
    /// <summary><c>kSegWindow</c>.</summary>
    public const int DefaultWindow = 12;

    /// <summary><c>kSegLocut</c>, <c>kSegHicut</c> (bits per residue).</summary>
    public const double DefaultLocut = 2.2, DefaultHicut = 2.5;

    /// <summary><c>sparamsp-&gt;maxtrim</c> and <c>sparamsp-&gt;maxbogus</c> of <c>SegParametersNewAa</c>.</summary>
    public const int DefaultMaxTrim = 50, DefaultMaxNonStandard = 2;

    /// <summary>
    /// The defaults of the stand-alone <c>seg</c> program: trim limit 100 (<c>int maxtrim = 100</c>), no limit on non-standard residues,
    /// <see cref="SegCompatibility.NcbiSeg"/>.
    /// </summary>
    public static SegOptions NcbiSeg { get; } = new()
    {
        MaxTrim = 100,
        MaxNonStandardResidues = null,
        Compatibility = SegCompatibility.NcbiSeg,
    };

    /// <summary>Trigger-window length W (default 12).</summary>
    public int Window { get; init; } = DefaultWindow;

    /// <summary>Trigger complexity K1 in bits per residue (default 2.2); a negative value acts as 0, with <see cref="SegCompatibility.NcbiSeg"/> it finds nothing.</summary>
    public double Locut { get; init; } = DefaultLocut;

    /// <summary>Extension complexity K2 in bits per residue (default 2.5); a value below <see cref="Locut"/> is raised to it.</summary>
    public double Hicut { get; init; } = DefaultHicut;

    /// <summary>
    /// Trim limit (<c>seg -t</c>, <c>maxtrim</c>; default 50, <c>seg</c>: 100): fewer than this many residues are cut from a raw segment.
    /// 0 and 1 switch the optimisation off.
    /// </summary>
    public int MaxTrim { get; init; } = DefaultMaxTrim;

    /// <summary>
    /// Most symbols other than the 20 standard residues that an evaluated window may hold (<c>maxbogus</c>; default 2);
    /// <see langword="null"/> = no limit, as in <c>seg</c>.
    /// </summary>
    public int? MaxNonStandardResidues { get; init; } = DefaultMaxNonStandard;

    /// <summary>
    /// Minimum length of a high-complexity segment (<c>seg -m</c>, <c>hilenmin</c>; default 0): shorter ones, also at the sequence ends,
    /// are merged into the adjacent low-complexity segments. Without effect when <see cref="MergeOverlaps"/> is off, as in <c>seg</c>.
    /// </summary>
    public int MinHighComplexityLength { get; init; }

    /// <summary>
    /// <see langword="true"/> (default): overlapping segments are merged. <see langword="false"/>: every segment is returned
    /// (<c>seg -o</c>; also the list that <c>segmasker</c> prints).
    /// </summary>
    public bool MergeOverlaps { get; init; } = true;

    /// <summary>Program to reproduce where the implementations disagree (default <see cref="SegCompatibility.None"/>).</summary>
    public SegCompatibility Compatibility { get; init; }

    internal static void Validate(SegOptions options)
    {
        if (options.Window <= 0)
            throw new ArgumentOutOfRangeException(nameof(options), "Window size must be positive.");
        if (double.IsNaN(options.Locut))
            throw new ArgumentOutOfRangeException(nameof(options), "Trigger complexity must be a number.");
        if (double.IsNaN(options.Hicut))
            throw new ArgumentOutOfRangeException(nameof(options), "Extension complexity must be a number.");
        if (options.MaxTrim < 0)
            throw new ArgumentOutOfRangeException(nameof(options), "Trim limit must not be negative.");
        if (options.MaxNonStandardResidues < 0)
            throw new ArgumentOutOfRangeException(nameof(options), "Limit on non-standard residues must not be negative.");
        if (options.MinHighComplexityLength < 0)
            throw new ArgumentOutOfRangeException(nameof(options), "Minimum high-complexity length must not be negative.");
        if (!Enum.IsDefined(options.Compatibility))
            throw new ArgumentOutOfRangeException(nameof(options), "Unknown SEG compatibility mode.");
    }
}
