using Seqeron.Genomics.Core;

namespace Seqeron.Genomics.Analysis;

/// <summary>
/// Bucher (1990) promoter weight matrices on their native scale with Bucher's optimised cut-off values, as
/// published by the Eukaryotic Promoter Database (EPD, SIB): epd.expasy.org/epd/promoter_elements/
/// tata_old.php (Table 3), init.php (Table 4, cap signal), ccaat.php (Table 5), gc.php (Table 6), opened
/// 2026-12-22. Each page gives Bucher's base-frequency table, the weight matrix W(b, i) (natural-log scale,
/// column maximum 0, two decimals), the optimised cut-off value and the preferred region relative to the
/// transcription start site.
/// </summary>
public static partial class MotifFinder
{
    /// <summary>
    /// The four Bucher (1990) promoter weight matrices with their native cut-offs (EPD promoter-element pages).
    /// Weights are held as exact hundredths, so window scores and the cut-off comparison are exact.
    /// </summary>
    /// <remarks>
    /// The EPD TATA-box count at position 3, base G, is 20 (column total 389, as every other column; also
    /// TRANSFAC M00252); JASPAR POL012.1 (<see cref="BucherPromoterMatrices.TataBox"/>) has 10 there. The EPD
    /// pages and the SSA/FindM promoter library (epd.expasy.org/ftp/pwmlib/*.wmx) differ in two weights —
    /// TATA W(G, −1) −4.28 (page) vs −4.38 (wmx) and CCAAT W(T, −1) −4.00 (page) vs −4.40 (wmx); the page
    /// values are used (for CCAAT, Bucher's ln(n/e + s/100) form reproduces −4.00).
    /// </remarks>
    public static class BucherNativeMatrices
    {
        /// <summary>TATA box (Bucher 1990 Table 3): positions −3…11, cut-off −8.16, position 0 in [−36, −20].</summary>
        public static BucherNativeMatrix TataBox { get; } = new(
            "TATA Box", "POL012.1", "Bucher 1990 Table 3", orientationIndependent: false, firstPosition: -3,
            new[,]
            {
                { 61, 16, 352, 3, 354, 268, 360, 222, 155, 56, 83, 82, 82, 68, 77 },
                { 145, 46, 0, 10, 0, 0, 3, 2, 44, 135, 147, 127, 118, 107, 101 },
                { 152, 18, 2, 2, 5, 0, 20, 44, 157, 150, 128, 128, 128, 139, 140 },
                { 31, 309, 35, 374, 30, 121, 6, 121, 33, 48, 31, 52, 61, 75, 71 },
            },
            new[,]
            {
                { -102, -305, 0, -461, 0, 0, 0, 0, -1, -94, -54, -48, -48, -74, -62 },
                { -28, -206, -522, -349, -517, -463, -412, -374, -113, -5, 0, -5, -11, -28, -40 },
                { 0, -274, -428, -461, -377, -473, -265, -150, 0, 0, -9, 0, 0, 0, 0 },
                { -168, 0, -228, 0, -234, -52, -365, -37, -140, -97, -140, -82, -66, -54, -61 },
            },
            cutOffHundredths: -816, cutOffPercent: 79.0, new BucherPreferredRegion(-36, -20, WholeMotif: false));

        /// <summary>Cap signal / initiator (Table 4): positions −2…5, cut-off −3.75, position 0 in [+1, +5].</summary>
        public static BucherNativeMatrix CapSignal { get; } = new(
            "Cap Signal", "POL002.1", "Bucher 1990 Table 4", orientationIndependent: false, firstPosition: -2,
            new[,]
            {
                { 49, 0, 288, 26, 77, 67, 45, 50 },
                { 48, 303, 0, 81, 95, 118, 85, 96 },
                { 69, 0, 0, 116, 0, 46, 73, 56 },
                { 137, 0, 15, 80, 131, 72, 100, 101 },
            },
            new[,]
            {
                { -114, -526, 0, -151, -65, -55, -91, -82 },
                { -116, 0, -521, -41, -45, 0, -29, -18 },
                { -75, -526, -521, 0, -456, -86, -38, -65 },
                { 0, -526, -274, -29, 0, -36, 0, 0 },
            },
            cutOffHundredths: -375, cutOffPercent: 81.4, new BucherPreferredRegion(1, 5, WholeMotif: false));

        /// <summary>CCAAT box (Table 5): positions −7…4, cut-off −4.54, whole motif in [−212, −57].</summary>
        public static BucherNativeMatrix CcaatBox { get; } = new(
            "CCAAT Box", "POL004.1", "Bucher 1990 Table 5", orientationIndependent: true, firstPosition: -7,
            new[,]
            {
                { 56, 32, 25, 102, 51, 0, 0, 175, 119, 17, 23, 116 },
                { 55, 52, 47, 1, 6, 173, 174, 0, 8, 0, 90, 6 },
                { 12, 43, 24, 70, 99, 1, 0, 0, 21, 15, 59, 52 },
                { 52, 48, 79, 2, 19, 1, 1, 0, 27, 143, 3, 1 },
            },
            new[,]
            {
                { -2, -49, -119, 0, -61, -439, -440, 0, 0, -212, -132, 0 },
                { -1, 0, -57, -346, -245, 0, 0, -437, -245, -427, 0, -264 },
                { -146, -24, -126, -40, 0, -403, -440, -437, -169, -226, -47, -81 },
                { 0, -1, 0, -316, -144, -399, -400, -437, -133, 0, -284, -357 },
            },
            cutOffHundredths: -454, cutOffPercent: 87.2, new BucherPreferredRegion(-212, -57, WholeMotif: true));

        /// <summary>GC box (Table 6): positions −6…7, cut-off −4.90, position 0 in [−164, +1].</summary>
        public static BucherNativeMatrix GcBox { get; } = new(
            "GC Box", "POL003.1", "Bucher 1990 Table 6", orientationIndependent: true, firstPosition: -6,
            new[,]
            {
                { 102, 97, 50, 67, 0, 2, 54, 46, 1, 79, 23, 0, 20, 40 },
                { 40, 31, 6, 1, 0, 0, 170, 1, 3, 0, 17, 166, 86, 24 },
                { 50, 112, 154, 206, 274, 272, 0, 224, 222, 171, 192, 35, 52, 109 },
                { 82, 34, 64, 0, 0, 0, 50, 3, 48, 24, 42, 73, 116, 101 },
            },
            new[,]
            {
                { 0, 0, -52, -39, -407, -342, -105, -109, -357, -3, -135, -398, -156, -72 },
                { -95, -112, -226, -325, -380, -423, 0, -367, -305, -352, -190, 0, -42, -145 },
                { -116, -38, 0, 0, 0, 0, -458, 0, 0, 0, 0, -183, -109, -27 },
                { -10, -100, -15, -375, -393, -402, -98, -334, -69, -114, -83, -56, 0, 0 },
            },
            cutOffHundredths: -490, cutOffPercent: 88.0, new BucherPreferredRegion(-164, 1, WholeMotif: false));

        /// <summary>All four matrices in Bucher's order: TATA box, cap signal, CCAAT box, GC box.</summary>
        public static IReadOnlyList<BucherNativeMatrix> All { get; } = new[] { TataBox, CapSignal, CcaatBox, GcBox };
    }

    /// <summary>
    /// Scans a sequence with the four <see cref="BucherNativeMatrices"/> on Bucher's native weight scale and
    /// reports every window whose score Σ W(b, i) is ≥ the element's optimised cut-off (EPD / Bucher 1990:
    /// TATA −8.16, cap −3.75, CCAAT −4.54, GC −4.90) — the EPD SSA FindM "all matches" rule.
    /// </summary>
    /// <remarks>
    /// Windows are scored through the canonical PWM scan (<see cref="ScanWithPwm"/> /
    /// <see cref="ScanWithPwmBothStrands"/>) on exact hundredths; <see cref="PromoterMatrixHit.Score"/> and
    /// <see cref="PromoterMatrixHit.Threshold"/> are on the native scale. With <paramref name="bothStrands"/>
    /// = true the orientation-independent CCAAT and GC boxes are also scanned on the minus strand.
    /// Windows with a non-ACGT symbol are skipped. Order: matrix order, then ascending position, '+' before '-'.
    /// </remarks>
    /// <param name="sequence">DNA sequence to scan.</param>
    /// <param name="bothStrands">Scan the orientation-independent matrices on both strands.</param>
    /// <returns>Promoter-element hits at or above the native cut-off.</returns>
    public static IEnumerable<PromoterMatrixHit> FindPromoterElementsByNativeCutoff(DnaSequence sequence, bool bothStrands = true)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        return FindPromoterElementsByNativeCutoffCore(sequence, bothStrands, tss: null);
    }

    /// <summary>
    /// As <see cref="FindPromoterElementsByNativeCutoff(DnaSequence, bool)"/>, keeping only the hits inside the
    /// element's EPD preferred region (<see cref="BucherNativeMatrix.PreferredRegion"/>) relative to the
    /// transcription start site at 0-based index <paramref name="transcriptionStartSite"/>. The sequence is in
    /// promoter orientation; EPD coordinates have no 0: the TSS is +1 and the base before it −1.
    /// </summary>
    /// <remarks>
    /// "Position 0" regions (TATA, cap, GC) test the site's reference column (column of position 0 on the
    /// site's own strand, mapped to the forward strand); the CCAAT region ("motif between") requires the whole
    /// window inside it.
    /// </remarks>
    /// <param name="sequence">DNA sequence to scan (promoter orientation).</param>
    /// <param name="transcriptionStartSite">0-based index of the +1 nucleotide; may lie outside the sequence.</param>
    /// <param name="bothStrands">Scan the orientation-independent matrices on both strands.</param>
    /// <returns>Promoter-element hits at or above the native cut-off within the preferred region.</returns>
    public static IEnumerable<PromoterMatrixHit> FindPromoterElementsByNativeCutoff(
        DnaSequence sequence, int transcriptionStartSite, bool bothStrands = true)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        return FindPromoterElementsByNativeCutoffCore(sequence, bothStrands, transcriptionStartSite);
    }

    /// <summary>
    /// EPD coordinate (TSS = +1, no 0) of the forward-strand index <paramref name="index"/> for the TSS at
    /// 0-based index <paramref name="transcriptionStartSite"/>.
    /// </summary>
    public static long EpdRelativePosition(int index, int transcriptionStartSite)
    {
        long d = (long)index - transcriptionStartSite;
        return d >= 0 ? d + 1 : d;
    }

    private static IEnumerable<PromoterMatrixHit> FindPromoterElementsByNativeCutoffCore(
        DnaSequence sequence, bool bothStrands, int? tss)
    {
        foreach (var element in BucherNativeMatrices.All)
        {
            IEnumerable<PwmStrandMatch> hits = bothStrands && element.OrientationIndependent
                ? ScanWithPwmBothStrands(sequence, element.HundredthsPwm, element.CutOffHundredths)
                : ScanWithPwm(sequence, element.HundredthsPwm, element.CutOffHundredths)
                    .Select(m => new PwmStrandMatch(m.Position, m.Position, '+', m.MatchedSequence, m.Pattern, m.Score));

            foreach (var hit in hits)
            {
                if (tss is int t && !element.InPreferredRegion(hit.Position, hit.Strand, t))
                    continue;
                yield return new PromoterMatrixHit(element.Name, element.MatrixId, hit.Position, hit.Strand,
                    hit.MatchedSequence, hit.Score / 100.0, element.CutOff);
            }
        }
    }
}

/// <summary>
/// EPD preferred region of a Bucher promoter element relative to the TSS (EPD coordinates, TSS = +1).
/// </summary>
/// <param name="From">First allowed coordinate (inclusive).</param>
/// <param name="To">Last allowed coordinate (inclusive).</param>
/// <param name="WholeMotif">True: the whole motif must lie in the region ("motif between", CCAAT box);
/// false: the motif's position 0 must ("Position 0 between").</param>
public readonly record struct BucherPreferredRegion(int From, int To, bool WholeMotif);

/// <summary>
/// A Bucher (1990) promoter weight matrix on its native scale (EPD promoter-element page): base counts,
/// weights W(b, i) in natural-log units (column maximum 0), optimised cut-off and preferred region.
/// </summary>
public sealed class BucherNativeMatrix
{
    private readonly int[,] _counts;
    private readonly int[,] _hundredths;

    internal BucherNativeMatrix(string name, string matrixId, string table, bool orientationIndependent, int firstPosition,
        int[,] counts, int[,] weightHundredths, int cutOffHundredths, double cutOffPercent, BucherPreferredRegion preferredRegion)
    {
        Name = name;
        MatrixId = matrixId;
        Table = table;
        OrientationIndependent = orientationIndependent;
        FirstPosition = firstPosition;
        _counts = counts;
        _hundredths = weightHundredths;
        Length = weightHundredths.GetLength(1);
        CutOffHundredths = cutOffHundredths;
        CutOff = cutOffHundredths / 100.0;
        CutOffPercent = cutOffPercent;
        PreferredRegion = preferredRegion;

        var scaled = new double[4, Length];
        for (int b = 0; b < 4; b++)
            for (int j = 0; j < Length; j++)
                scaled[b, j] = weightHundredths[b, j];
        HundredthsPwm = new PositionWeightMatrix(scaled, Length);
    }

    /// <summary>Element name (as <see cref="PromoterElementMatrix.Name"/>).</summary>
    public string Name { get; }

    /// <summary>JASPAR POLII ID of the same Bucher matrix (cross-reference to <see cref="MotifFinder.BucherPromoterMatrices"/>).</summary>
    public string MatrixId { get; }

    /// <summary>Source table in Bucher (1990), as cited by the EPD page.</summary>
    public string Table { get; }

    /// <summary>Whether the element acts in either orientation (scanned on both strands when requested).</summary>
    public bool OrientationIndependent { get; }

    /// <summary>Matrix length (columns).</summary>
    public int Length { get; }

    /// <summary>Bucher position label of column 0 (columns are labelled consecutively; position 0 is the reference).</summary>
    public int FirstPosition { get; }

    /// <summary>0-based column of Bucher position 0 (EPD SSA "reference position" − 1).</summary>
    public int ReferenceColumn => -FirstPosition;

    /// <summary>Optimised cut-off on the native weight scale (EPD "Optimized cut-off value").</summary>
    public double CutOff { get; }

    /// <summary>
    /// The cut-off as a relative score, 100·(CutOff − MinScore)/(MaxScore − MinScore) rounded as published
    /// (EPD pwmlib <c>CO</c> line; EPD SSA reports −8.16 as 79.04 %). The EPD TATA page prints "97%", a
    /// transposition of 79 % (−8.16 is 79.04 % of the −38.93…0 range).
    /// </summary>
    public double CutOffPercent { get; }

    /// <summary>EPD preferred region relative to the TSS.</summary>
    public BucherPreferredRegion PreferredRegion { get; }

    internal int CutOffHundredths { get; }

    internal PositionWeightMatrix HundredthsPwm { get; }

    /// <summary>Returns a copy of the 4 × L base-count table (rows A, C, G, T).</summary>
    public int[,] GetCounts() => (int[,])_counts.Clone();

    /// <summary>Returns the 4 × L native weight matrix W(b, i) (rows A, C, G, T), two-decimal values.</summary>
    public double[,] GetWeights()
    {
        var w = new double[4, Length];
        for (int b = 0; b < 4; b++)
            for (int j = 0; j < Length; j++)
                w[b, j] = _hundredths[b, j] / 100.0;
        return w;
    }

    /// <summary>Native score Σ W(b, i) of a window of length <see cref="Length"/>; NaN when it holds a non-ACGT symbol.</summary>
    /// <param name="window">Window read 5'→3' on the strand of the site (case-insensitive).</param>
    public double Score(string window)
    {
        ArgumentNullException.ThrowIfNull(window);
        if (window.Length != Length)
            throw new ArgumentException($"Window length must be {Length}.", nameof(window));
        return MotifFinder.ScorePwmWindow(window.ToUpperInvariant(), 0, HundredthsPwm) / 100.0;
    }

    internal bool InPreferredRegion(int windowStart, char strand, int tss)
    {
        if (PreferredRegion.WholeMotif)
        {
            return MotifFinder.EpdRelativePosition(windowStart, tss) >= PreferredRegion.From
                && MotifFinder.EpdRelativePosition(windowStart + Length - 1, tss) <= PreferredRegion.To;
        }

        int reference = strand == '+' ? windowStart + ReferenceColumn : windowStart + Length - 1 - ReferenceColumn;
        long rel = MotifFinder.EpdRelativePosition(reference, tss);
        return rel >= PreferredRegion.From && rel <= PreferredRegion.To;
    }
}
