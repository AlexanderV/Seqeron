namespace SuffixTree.Esa;

/// <summary>What the FASTA reader does with a letter that is not A, C, G or T (after <see cref="FastaOptions.CaseFold"/>), ADR-005 section 7.2.</summary>
public enum FastaNPolicy
{
    /// <summary>The default: every letter of a sequence line is a letter of the text (N, IUPAC codes, <c>*</c>, <c>-</c> and bytes above 0x7F included); nothing is refused for its value. The alphabet of the index is the set of letters that occur.</summary>
    Keep = 0,

    /// <summary>A sequence letter other than A, C, G, T (after the case fold) is refused: the build fails with an <see cref="System.IO.InvalidDataException"/> that names the record, the line, the byte and its offset.</summary>
    Reject = 1,
}

/// <summary>Which records of a FASTA input are indexed (ADR-005 section 4.2: no separator symbol is put between records).</summary>
public enum FastaRecords
{
    /// <summary>The default: the text is the letters of all records, in order, with nothing between them (a match may cross the border of two records; the record table lists the borders).</summary>
    Concatenate = 0,

    /// <summary>
    /// Only the first record is indexed and listed. <b>The rest of the input is not read and so not validated</b>: a malformed line after the end of the first record (the next header line, a comment, a stray byte) is not seen.
    /// </summary>
    First = 1,
}

/// <summary>
/// How a FASTA input is read (<see cref="IIndexInput.FromFasta"/>, <see cref="IIndexInput.FromStream(System.IO.Stream, FastaOptions)"/>; ADR-005 section 7.2). The grammar: lines end with LF or CRLF (a CR that is not followed by LF is an error); a
/// UTF-8 byte order mark at offset 0 is skipped; an empty line is skipped; a line that starts with <c>&gt;</c> is a header and its rest (any bytes but CR and LF, valid UTF-8, at most 2^20 bytes) is the name of a record; a line that starts with <c>;</c> is refused; any other line is a
/// sequence line, every byte of which is a letter of the text (a space, a control byte or 0x7F is refused) and which must follow a header. An error is an <see cref="System.IO.InvalidDataException"/> that names the line number and the byte offset.
/// </summary>
public sealed record FastaOptions
{
    /// <summary>The default: ASCII letters a to z are made A to Z, so that the index is of the sequence and the soft mask is not part of it. False keeps the case (a lower-case letter is another letter of the alphabet).</summary>
    public bool CaseFold { get; init; } = true;

    /// <summary>What is done with a letter that is not A, C, G or T; the default keeps it.</summary>
    public FastaNPolicy NPolicy { get; init; } = FastaNPolicy.Keep;

    /// <summary>Which records are indexed; the default is all of them, concatenated.</summary>
    public FastaRecords Records { get; init; } = FastaRecords.Concatenate;

    /// <summary>
    /// The default: the container gets a record table (the optional section kind 14, <c>DOCMAP</c>: the name and the start of every record), which makes it a container of format 1.1; every other section is byte for byte the section of the container of the cleaned text.
    /// False writes no table: the container is then byte for byte the container that the text file of the cleaned letters gives.
    /// </summary>
    public bool RecordTable { get; init; } = true;

    /// <summary>Refuses a value that is not a member of its enumeration; <paramref name="parameterName"/> is the name of the argument that held the options.</summary>
    /// <exception cref="ArgumentOutOfRangeException">An option holds a number that names no member.</exception>
    internal void Validate(string parameterName)
    {
        if (!Enum.IsDefined(NPolicy)) throw new ArgumentOutOfRangeException(parameterName, NPolicy, $"FastaOptions.NPolicy is {(int)NPolicy}: not a member of FastaNPolicy");
        if (!Enum.IsDefined(Records)) throw new ArgumentOutOfRangeException(parameterName, Records, $"FastaOptions.Records is {(int)Records}: not a member of FastaRecords");
    }
}
