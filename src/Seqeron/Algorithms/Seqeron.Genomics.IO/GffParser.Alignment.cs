using System.Globalization;

namespace Seqeron.Genomics.IO;

public static partial class GffParser
{
    #region Target and Gap (GFF3 alignments)

    /// <summary>The GFF3 <c>Target</c> attribute: <c>target_id start end [strand]</c>.</summary>
    /// <param name="TargetId">Name of the aligned sequence (may contain spaces, written <c>%20</c>).</param>
    /// <param name="Start">1-based first position in the target's own coordinates.</param>
    /// <param name="End">1-based last position (inclusive).</param>
    /// <param name="Strand">'+', '-' or null when not stated.</param>
    public readonly record struct GffTarget(string TargetId, int Start, int End, char? Strand)
    {
        /// <summary>Number of target residues covered.</summary>
        public int Length => End - Start + 1;
    }

    /// <summary>
    /// One <c>(operation, length)</c> pair of the GFF3 <c>Gap</c> attribute: M match, I gap in the reference,
    /// D gap in the target, F / R frameshift forward / reverse in the reference.
    /// </summary>
    public readonly record struct GapOperation(char Code, int Length);

    /// <summary>
    /// One operation of a <c>Gap</c> attribute placed on the reference and the target (1-based, inclusive).
    /// <list type="bullet">
    /// <item><description><c>M</c>: both ranges are set (an aligned block).</description></item>
    /// <item><description><c>I</c> (gap in the reference): only the target range is set.</description></item>
    /// <item><description><c>D</c> (gap in the target): only the reference range is set.</description></item>
    /// <item><description><c>F</c> (frameshift forward): the reference range holds the skipped nucleotides.</description></item>
    /// <item><description><c>R</c> (frameshift reverse): the reference range holds the nucleotides stepped back
    /// over, which the following block reads again.</description></item>
    /// </list>
    /// </summary>
    /// <param name="Code">The operation: M, I, D, F or R.</param>
    /// <param name="Length">The operation's length as written in <c>Gap</c>.</param>
    public readonly record struct GapBlock(
        char Code, int Length, int? ReferenceStart, int? ReferenceEnd, int? TargetStart, int? TargetEnd);

    private const string GapCodes = "MIDFR";

    /// <summary>
    /// Parses a (percent-decoded) <c>Target</c> value (GFF3 Spec v1.26): the trailing fields are
    /// <c>start end [+|-]</c> with 1 &lt;= start &lt;= end; everything before them is the target ID.
    /// </summary>
    public static bool TryParseTarget(string? value, out GffTarget target)
    {
        target = default;
        if (value is null)
            return false;

        string rest = value.TrimEnd(' ');
        string? Last()
        {
            int space = rest.LastIndexOf(' ');
            if (space < 0)
                return null;
            string token = rest[(space + 1)..];
            rest = rest[..space].TrimEnd(' ');
            return token;
        }

        string? token = Last();
        char? strand = null;
        if (token is "+" or "-")
        {
            strand = token[0];
            token = Last();
        }

        if (!int.TryParse(token, NumberStyles.None, CultureInfo.InvariantCulture, out int end) ||
            !int.TryParse(Last(), NumberStyles.None, CultureInfo.InvariantCulture, out int start) ||
            start < 1 || end < start || rest.Length == 0)
            return false;

        target = new GffTarget(rest, start, end, strand);
        return true;
    }

    /// <summary>
    /// Parses a <c>Gap</c> value (GFF3 Spec v1.26, "The Gap Attribute"): space-separated pairs of one of
    /// <c>M I D F R</c> and a positive length, for example <c>M8 D3 M6 I1 M6</c>.
    /// </summary>
    public static bool TryParseGap(string? value, out IReadOnlyList<GapOperation> operations)
    {
        var result = new List<GapOperation>();
        operations = result;
        if (value is null)
            return false;

        foreach (string token in value.Split(' ', StringSplitOptions.RemoveEmptyEntries))
        {
            if (token.Length < 2 || !GapCodes.Contains(token[0]) ||
                !int.TryParse(token.AsSpan(1), NumberStyles.None, CultureInfo.InvariantCulture, out int length) ||
                length < 1)
            {
                result.Clear();
                return false;
            }

            result.Add(new GapOperation(token[0], length));
        }

        return result.Count > 0;
    }

    /// <summary>The record's <c>Target</c>, or null when it has none or the value is malformed.</summary>
    public static GffTarget? GetTarget(GffRecord record) =>
        TryParseTarget(GetAttribute(record, "Target"), out var target) ? target : null;

    /// <summary>The record's <c>Gap</c> operations, or null when it has none or the value is malformed.</summary>
    public static IReadOnlyList<GapOperation>? GetGap(GffRecord record) =>
        TryParseGap(GetAttribute(record, "Gap"), out var operations) ? operations : null;

    /// <summary>
    /// Bases of the reference and residues of the target covered by a <c>Gap</c> string. M and D consume
    /// <paramref name="residueWidth"/> reference bases per unit (1; 3 for a protein target on a nucleotide
    /// reference), F and R move the reference forward / back by nucleotides, M and I consume target residues.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="residueWidth"/> is below 1.</exception>
    public static (long Reference, long Target) GetGapSpan(IEnumerable<GapOperation> operations, int residueWidth = 1)
    {
        ArgumentNullException.ThrowIfNull(operations);
        ArgumentOutOfRangeException.ThrowIfLessThan(residueWidth, 1);

        long reference = 0, target = 0;
        foreach (var (code, length) in operations)
        {
            switch (code)
            {
                case 'M': reference += (long)residueWidth * length; target += length; break;
                case 'I': target += length; break;
                case 'D': reference += (long)residueWidth * length; break;
                case 'F': reference += length; break;
                case 'R': reference -= length; break;
                default: throw new ArgumentException($"'{code}' is not a Gap operation.", nameof(operations));
            }
        }

        return (reference, target);
    }

    /// <summary>
    /// The reference bases per target residue (1, or 3 for a protein target) at which the record's
    /// <c>Gap</c> accounts exactly for both the feature length and the <c>Target</c> length; null when the
    /// record lacks either attribute or they are inconsistent with its coordinates.
    /// </summary>
    public static int? GetGapResidueWidth(GffRecord record)
    {
        if (GetTarget(record) is not { } target || GetGap(record) is not { } gap)
            return null;

        foreach (int width in new[] { 1, 3 })
        {
            var span = GetGapSpan(gap, width);
            if (span.Reference == (long)record.End - record.Start + 1 && span.Target == target.Length)
                return width;
        }

        return null;
    }

    /// <summary>
    /// The coordinate blocks of the record's <c>Gap</c> alignment, in the order of the operations, or null when
    /// <see cref="GetGapResidueWidth"/> is null (no <c>Target</c>/<c>Gap</c>, or they do not match the
    /// feature's coordinates) or when a block would lie outside the 1-based coordinates 1..2147483647 (frameshifts
    /// can step past either end although the totals match).
    /// <para>
    /// GFF3 Spec v1.26, "Alignments": <c>Gap</c> "is read from left to right" along the reference from the
    /// feature start and does not change when the match is reverse-complemented; <c>Target</c> always uses the
    /// target's own coordinates; the feature strand and the <c>Target</c> strand are multiplied together. So
    /// target positions ascend with the reference for +/+ and -/- and descend from the <c>Target</c> end for
    /// +/- and -/+ ('.', '?' and an absent <c>Target</c> strand count as '+').
    /// </para>
    /// </summary>
    public static IReadOnlyList<GapBlock>? GetGapBlocks(GffRecord record)
    {
        if (GetGapResidueWidth(record) is not { } width)
            return null;

        var target = GetTarget(record)!.Value;
        bool reverse = (record.Strand == '-') != (target.Strand == '-');
        return PlaceGap(GetGap(record)!, record.Start, reverse ? target.End : target.Start, reverse, width);
    }

    /// <summary>
    /// Places <c>Gap</c> operations on coordinates (see <see cref="GapBlock"/>).
    /// </summary>
    /// <param name="operations">Operations in reference order.</param>
    /// <param name="referenceStart">1-based reference position of the first operation.</param>
    /// <param name="targetPosition">1-based target position of the first residue consumed: the lowest one, or
    /// the highest one when <paramref name="targetReverse"/> is true.</param>
    /// <param name="targetReverse">True when target positions descend as reference positions ascend.</param>
    /// <param name="residueWidth">Reference bases per <c>M</c>/<c>D</c> unit (3 for a protein target).</param>
    /// <exception cref="ArgumentException">An operation code is unknown or a length is below 1.</exception>
    /// <exception cref="OverflowException">A block lies outside the positions 1..2147483647.</exception>
    public static IReadOnlyList<GapBlock> MapGap(
        IEnumerable<GapOperation> operations,
        int referenceStart,
        int targetPosition,
        bool targetReverse = false,
        int residueWidth = 1)
    {
        ArgumentNullException.ThrowIfNull(operations);
        ArgumentOutOfRangeException.ThrowIfLessThan(residueWidth, 1);

        return PlaceGap(operations, referenceStart, targetPosition, targetReverse, residueWidth)
            ?? throw new OverflowException($"A Gap block lies outside the positions 1..{int.MaxValue}.");
    }

    // MapGap; null when a block lies outside 1..int.MaxValue.
    private static IReadOnlyList<GapBlock>? PlaceGap(
        IEnumerable<GapOperation> operations, int referenceStart, int targetPosition, bool targetReverse, int residueWidth)
    {
        var blocks = new List<GapBlock>();
        long reference = referenceStart, target = targetPosition;
        int step = targetReverse ? -1 : 1;
        foreach (var (code, length) in operations)
        {
            if (!GapCodes.Contains(code) || length < 1)
                throw new ArgumentException($"'{code}{length}' is not a Gap operation.", nameof(operations));

            long referenceLength = code switch
            {
                'M' or 'D' => (long)residueWidth * length,
                'I' => 0,
                _ => length // frameshifts are in nucleotides
            };
            long targetLength = code is 'M' or 'I' ? length : 0;

            if (code == 'R')
                reference -= length;

            int? refStart = null, refEnd = null, targetStart = null, targetEnd = null;
            if (referenceLength > 0)
            {
                long last = reference + referenceLength - 1;
                if (reference < 1 || last > int.MaxValue)
                    return null;
                refStart = (int)reference;
                refEnd = (int)last;
            }

            if (targetLength > 0)
            {
                long last = target + step * (targetLength - 1);
                if (Math.Min(target, last) < 1 || Math.Max(target, last) > int.MaxValue)
                    return null;
                targetStart = (int)Math.Min(target, last);
                targetEnd = (int)Math.Max(target, last);
                target = last + step;
            }

            if (code != 'R')
                reference += referenceLength;

            blocks.Add(new GapBlock(code, length, refStart, refEnd, targetStart, targetEnd));
        }

        return blocks;
    }

    #endregion
}
