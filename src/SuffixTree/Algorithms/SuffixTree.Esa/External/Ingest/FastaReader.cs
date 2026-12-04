#pragma warning disable S2325, S3881, S1694, S3453 // work package S2.11: the stubs of the first commit; removed with the implementation
namespace SuffixTree.Esa.External;

/// <summary>What a <see cref="FastaReader"/> produces: the cleaned letters, in pieces, and the records, as they are met.</summary>
internal interface IFastaSink
{
    /// <summary>The cleaned letters of one piece of input (the span is valid until the call returns).</summary>
    void Letters(ReadOnlySpan<byte> letters);

    /// <summary>A record starts: its name (the bytes of the header line after <c>&gt;</c>, valid UTF-8; the span is valid until the call returns) and the position in the cleaned text where its first letter is or would be.</summary>
    void Record(ReadOnlySpan<byte> name, long start);
}

/// <summary>
/// The FASTA reader of ADR-005 section 7.2: a streaming state machine over pieces of input of any size (the pieces may cut a line, a CRLF, a header or a byte order mark anywhere; the result does not depend on where). Work package S2.11: STUB, the behaviour is written
/// after the tests.
/// </summary>
internal sealed class FastaReader
{
    /// <summary>The longest name of a record, in bytes.</summary>
    internal const int MaxNameBytes = 1 << 20;

    internal FastaReader(FastaOptions options, IFastaSink sink, bool collectNames = true)
    {
        ArgumentNullException.ThrowIfNull(options);
        ArgumentNullException.ThrowIfNull(sink);
        _ = collectNames;
    }

    /// <summary>Bytes of input consumed.</summary>
    internal long Offset => throw new NotImplementedException();

    /// <summary>The line the reader is in, counting from 1.</summary>
    internal long Line => throw new NotImplementedException();

    /// <summary>Letters produced.</summary>
    internal long Letters => throw new NotImplementedException();

    /// <summary>Records met.</summary>
    internal long Records => throw new NotImplementedException();

    /// <summary>True once the reader needs no more input (<see cref="FastaRecords.First"/> and the second header met).</summary>
    internal bool Done => throw new NotImplementedException();

    /// <summary>Bytes of the buffers that the reader holds (the name buffer and the buffer of cleaned letters): a number that does not grow with the number of records.</summary>
    internal long HeldBytes => throw new NotImplementedException();

    /// <summary>Reads a piece of input. Returns false when the reader needs no more (the rest of the input is not read).</summary>
    /// <exception cref="InvalidDataException">The input breaks the grammar (<see cref="FastaFailure"/>).</exception>
    internal bool Feed(ReadOnlySpan<byte> input) => throw new NotImplementedException();

    /// <summary>The input has ended: a CR that waits for its LF is an error, the name of the last header is complete.</summary>
    /// <exception cref="InvalidDataException">The input ends inside a CRLF (<see cref="FastaFailure"/>).</exception>
    internal void Finish() => throw new NotImplementedException();
}
