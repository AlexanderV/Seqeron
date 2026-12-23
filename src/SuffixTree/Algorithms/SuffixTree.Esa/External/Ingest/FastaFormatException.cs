namespace SuffixTree.Esa.External;

/// <summary>What a FASTA input did wrong (ADR-005 section 7.2): the kind that <see cref="FastaFailure.Of"/> reports.</summary>
internal enum FastaError
{
    /// <summary>A CR that is not the byte before a LF (a lone CR, or a CR at the end of the input).</summary>
    LoneCr,

    /// <summary>A line that starts with <c>;</c>: comments are refused.</summary>
    Comment,

    /// <summary>A sequence line before the first header line.</summary>
    SequenceBeforeHeader,

    /// <summary>A byte below 0x21 (a space, a tab, a control byte) or 0x7F in a sequence line.</summary>
    ControlByte,

    /// <summary>A letter other than A, C, G, T under <see cref="FastaNPolicy.Reject"/>.</summary>
    NotNucleotide,

    /// <summary>A header whose name is not valid UTF-8.</summary>
    NameNotUtf8,

    /// <summary>A header whose name is longer than <see cref="FastaReader.MaxNameBytes"/> bytes.</summary>
    NameTooLong,

    /// <summary>A record that holds the separator letter of <see cref="FastaOptions.Separator"/> (work package S3.6).</summary>
    SeparatorInRecord,
}

/// <summary>Where and what: the line (1-based, lines are counted by LF), the byte offset (0-based, from the start of the input, a byte order mark included) and the kind of an error of a FASTA input.</summary>
/// <param name="Error">The kind.</param>
/// <param name="Line">The line.</param>
/// <param name="Offset">The offset.</param>
internal readonly record struct FastaErrorInfo(FastaError Error, long Line, long Offset);

/// <summary>
/// The error of a FASTA input that breaks the grammar: an <see cref="InvalidDataException"/> (the type is sealed, so the numbers travel in <see cref="Exception.Data"/>) whose message names the line and the byte offset. For an error of a whole line (a comment, a sequence
/// line before the first header) the offset is the first byte of the line; for a name that is not valid UTF-8 it is the first byte of the ill-formed sequence; for a name that is too long it is the <c>&gt;</c> of its line; for a byte it is the byte.
/// </summary>
internal static class FastaFailure
{
    private const string ErrorKey = "FastaError";
    private const string LineKey = "FastaLine";
    private const string OffsetKey = "FastaOffset";

    /// <summary>The exception for an error; <paramref name="message"/> says what is wrong, the line and the offset are put in front of it.</summary>
    internal static InvalidDataException Create(FastaError error, long line, long offset, string message)
    {
        var e = new InvalidDataException(string.Create(System.Globalization.CultureInfo.InvariantCulture, $"FASTA line {line}, byte offset {offset}: {message}"));
        e.Data[ErrorKey] = error;
        e.Data[LineKey] = line;
        e.Data[OffsetKey] = offset;
        return e;
    }

    /// <summary>What <paramref name="e"/> says about the error of a FASTA input, or null when it is not such an error.</summary>
    internal static FastaErrorInfo? Of(Exception e)
    {
        ArgumentNullException.ThrowIfNull(e);
        if (e.Data[ErrorKey] is FastaError error && e.Data[LineKey] is long line && e.Data[OffsetKey] is long offset) return new FastaErrorInfo(error, line, offset);
        return null;
    }
}
