#pragma warning disable S2325, S3881, S1694, S3453 // work package S2.11: the stubs of the first commit; removed with the implementation
namespace SuffixTree.Esa.External;

/// <summary>Receives a span (a delegate type, because a span cannot be a type argument of <c>Action</c>).</summary>
/// <param name="bytes">The bytes.</param>
internal delegate void SpanSink(ReadOnlySpan<byte> bytes);

/// <summary>
/// The writer of the record table that the FASTA ingest makes on the way (ADR-005 section 7.2, the DOCMAP section): the names and the starts of the records go straight to scratch files, through buffers of a fixed size, so that the memory held does not grow with the
/// number of records (a draft assembly of 10^6 contigs does not hold its 60 MB of names). <see cref="Complete"/> closes the table and fixes the payload, <see cref="Stream"/> hands the payload out in order. Work package S2.11: STUB.
/// </summary>
internal sealed class DocMapTable : IDisposable
{
    /// <summary>Default bytes of each of the three write buffers.</summary>
    internal const int DefaultBufferBytes = 1 << 16;

    internal DocMapTable(string directory, IoCounters? counters = null, int bufferBytes = DefaultBufferBytes)
    {
        ArgumentNullException.ThrowIfNull(directory);
        _ = (counters, bufferBytes);
    }

    /// <summary>Records added.</summary>
    internal long Count => throw new NotImplementedException();

    /// <summary>Bytes of names added.</summary>
    internal long NamesBytes => throw new NotImplementedException();

    /// <summary>Bytes of the payload of the section (known after <see cref="Complete"/>).</summary>
    internal long PayloadLength => throw new NotImplementedException();

    /// <summary>CRC-32C of the payload (known after <see cref="Complete"/>).</summary>
    internal uint Crc => throw new NotImplementedException();

    /// <summary>Bytes of the buffers held: three write buffers and one read buffer, a number that does not depend on the number of records.</summary>
    internal long HeldBytes => throw new NotImplementedException();

    /// <summary>Bytes of scratch files alive (the account of the build's <see cref="IoCounters"/>).</summary>
    internal long ScratchBytes => throw new NotImplementedException();

    /// <summary>Adds a record: its name and the position in the text of its first letter.</summary>
    internal void Add(ReadOnlySpan<byte> name, long start) => throw new NotImplementedException();

    /// <summary>Closes the table for a text of <paramref name="textLength"/> symbols: checks that the starts are in order and inside the text, fixes the length and the CRC of the payload.</summary>
    internal void Complete(long textLength) => throw new NotImplementedException();

    /// <summary>Hands the payload of the section, in order, to <paramref name="sink"/> (pieces of at most the buffer size).</summary>
    internal void Stream(SpanSink sink) => throw new NotImplementedException();

    /// <summary>Deletes the scratch files and takes their bytes off the account.</summary>
    public void Dispose() => throw new NotImplementedException();
}
