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

    #endregion
}
