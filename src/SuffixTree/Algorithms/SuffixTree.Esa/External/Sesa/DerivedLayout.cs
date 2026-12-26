using System.Numerics;

namespace SuffixTree.Esa.External;

/// <summary>
/// The arithmetic of the derived sections (work package S3.8): the widths of an entry and the lengths of the payloads. <c>DOCARRAY</c> and <c>DOCCOUNT</c> are arrays of numbers of a fixed width of bits, packed from bit 0 of the first 64-bit word upward, entry <c>i</c> at bits
/// <c>i w</c> to <c>i w + w - 1</c>, followed by one zero word (so that a read of two words never leaves the payload); <c>DOCBITS</c> is <c>B</c> blocks of 64 bytes (512 bits, bit p of the vector for the position p, 0 to n + 1) followed by <c>B + 1</c> counts of 4 bytes.
/// </summary>
internal static class DerivedLayout
{
    /// <summary>The version of the layout of the three payloads (the codec of their entries).</summary>
    internal const int Version = 1;

    /// <summary>Bits of a block of <c>DOCBITS</c> (the <c>PARAM0</c> of its entry).</summary>
    internal const int BlockBits = 512;

    /// <summary>Bytes of a block of <c>DOCBITS</c>.</summary>
    internal const int BlockBytes = BlockBits / 8;

    /// <summary>Bits of an entry of <c>DOCARRAY</c>: <c>max(1, ceil(log2 r))</c> (r = 1 and 2: 1 bit; 3 and 4: 2; 5 to 8: 3).</summary>
    internal static int ArrayWidth(long documents) => documents <= 2 ? 1 : 64 - BitOperations.LeadingZeroCount((ulong)(documents - 1));

    /// <summary>Bits of an entry of <c>DOCCOUNT</c>: <c>ceil(log2 (r + 1))</c>, the bit length of r (a count is 0 to r).</summary>
    internal static int CountWidth(long documents) => 64 - BitOperations.LeadingZeroCount((ulong)Math.Max(documents, 1));

    /// <summary>Bytes of a packed payload of <paramref name="entries"/> numbers of <paramref name="width"/> bits: the words that hold them and the zero word.</summary>
    internal static long PackedLength(long entries, int width) => 8 * ((((entries * width) + 63) / 64) + 1);

    /// <summary>Bytes of <c>DOCARRAY</c> for a text of <paramref name="textLength"/> letters in <paramref name="documents"/> documents (n + 1 entries).</summary>
    internal static long ArrayLength(long textLength, long documents) => PackedLength(textLength + 1, ArrayWidth(documents));

    /// <summary>Bytes of <c>DOCCOUNT</c> (n + 1 entries).</summary>
    internal static long CountLength(long textLength, long documents) => PackedLength(textLength + 1, CountWidth(documents));

    /// <summary>The blocks of <c>DOCBITS</c>: the positions 0 to n + 1 in blocks of 512 bits.</summary>
    internal static long BitsBlocks(long textLength) => (textLength + 2 + BlockBits - 1) / BlockBits;

    /// <summary>Bytes of <c>DOCBITS</c>: the blocks and one count of 4 bytes before each of them and one after the last.</summary>
    internal static long BitsLength(long textLength)
    {
        long blocks = BitsBlocks(textLength);
        return (BlockBytes * blocks) + (4 * (blocks + 1));
    }

    /// <summary>The name of a derived section in a message.</summary>
    internal static string NameOf(int kind) => kind switch
    {
        SesaFormat.KindDocArray => "DOCARRAY",
        SesaFormat.KindDocCount => "DOCCOUNT",
        SesaFormat.KindDocBits => "DOCBITS",
        _ => "kind " + kind,
    };

    /// <summary>The kinds of the sections of <paramref name="sections"/>, ascending.</summary>
    internal static IEnumerable<int> KindsOf(CollectionSections sections)
    {
        if ((sections & CollectionSections.DocArray) != 0) yield return SesaFormat.KindDocArray;
        if ((sections & CollectionSections.DocCount) != 0) yield return SesaFormat.KindDocCount;
        if ((sections & CollectionSections.DocBits) != 0) yield return SesaFormat.KindDocBits;
    }

    /// <summary>The flag of a kind.</summary>
    internal static CollectionSections FlagOf(int kind) => kind switch
    {
        SesaFormat.KindDocArray => CollectionSections.DocArray,
        SesaFormat.KindDocCount => CollectionSections.DocCount,
        SesaFormat.KindDocBits => CollectionSections.DocBits,
        _ => CollectionSections.None,
    };
}
