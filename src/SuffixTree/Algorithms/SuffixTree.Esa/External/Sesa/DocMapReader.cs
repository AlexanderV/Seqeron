#pragma warning disable S2325, S3881, S1694, S3453 // work package S2.11: the stubs of the first commit; removed with the implementation
namespace SuffixTree.Esa.External;

/// <summary>
/// The reader of the DOCMAP section (kind 14, ADR-005 section 7.2): the record table of a container built from FASTA. It lists the records (<see cref="Count"/>, <see cref="Name"/>, <see cref="Start"/>, <see cref="Length"/>); it does not map a position to its record
/// (<c>DocumentOf</c> belongs to S3). Work package S2.11: STUB.
/// </summary>
internal sealed class DocMapReader
{
    private DocMapReader()
    {
    }

    /// <summary>The number of records.</summary>
    internal long Count => throw new NotImplementedException();

    /// <summary>The length of the text.</summary>
    internal long TextLength => throw new NotImplementedException();

    /// <summary>The reader of the DOCMAP section of <paramref name="file"/>, or null when the container has none.</summary>
    /// <exception cref="InvalidDataException">The entry of the section does not describe a record table.</exception>
    internal static DocMapReader? Open(SesaFile file) => throw new NotImplementedException();

    /// <summary>The reader of a payload that lies at <paramref name="payload"/> (the whole section, <c>entry.Length</c> bytes) of a container of <paramref name="textLength"/> symbols and <paramref name="posWidth"/>-byte positions; the entry is checked first.</summary>
    /// <exception cref="InvalidDataException">The entry is not a DOCMAP entry of this container.</exception>
    internal static unsafe DocMapReader Create(byte* payload, SesaSection entry, long textLength, int posWidth) => throw new NotImplementedException();

    /// <summary>The checks of the entry of the section table, as the Sections level makes them: flags, count, element width, codec, parameters and the arithmetic of the length.</summary>
    /// <exception cref="InvalidDataException">The entry is not a DOCMAP entry of this container.</exception>
    internal static void CheckEntry(SesaSection entry, long textLength, int posWidth) => throw new NotImplementedException();

    /// <summary>The position in the text of the first letter of record <paramref name="index"/>.</summary>
    internal long Start(long index) => throw new NotImplementedException();

    /// <summary>The number of letters of record <paramref name="index"/>.</summary>
    internal long Length(long index) => throw new NotImplementedException();

    /// <summary>The bytes of the name of record <paramref name="index"/>.</summary>
    internal ReadOnlySpan<byte> NameBytes(long index) => throw new NotImplementedException();

    /// <summary>The name of record <paramref name="index"/>, decoded from UTF-8.</summary>
    internal string Name(long index) => throw new NotImplementedException();

    /// <summary>The checks of the Structure level: the first start is 0, the starts do not decrease and the last is at most the length of the text, the offsets of the names are in bounds and every name is valid UTF-8.</summary>
    /// <exception cref="InvalidDataException">The table is damaged.</exception>
    internal void Verify() => throw new NotImplementedException();
}
