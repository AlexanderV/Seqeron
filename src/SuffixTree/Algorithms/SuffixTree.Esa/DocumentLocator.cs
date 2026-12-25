using System.Globalization;

namespace SuffixTree.Esa;

/// <summary>
/// The map from a text position to its document for a collection of at most 4,194,304 documents, kept for the life of a <see cref="CollectionIndex"/> (work package S3.7): the starts as an array and a bucket table of about two entries a document, so that a lookup is one read of the table
/// and a search over the few starts of its bucket (a binary search over all the starts costs 17 dependent reads at 10^5 documents, 85 ns; this costs 15). The table is a function of the starts alone, <c>8 r + 8 r</c> bytes at most: it grows with the number of documents, not with the text.
/// A bucket holds the document of its first position and the document of the first position of the next bucket, so the answer lies between them whatever the lengths of the documents are; a bucket that holds many documents costs a longer search, never a wrong answer.
/// </summary>
internal sealed class DocumentLocator
{
    private readonly long[] _starts;
    private readonly uint[] _buckets;
    private readonly int _shift;
    private readonly long _textLength;
    private readonly long _separatorWidth;

    /// <summary>The locator of <paramref name="map"/>: the starts are read once.</summary>
    internal DocumentLocator(DocumentMap map, long textLength, long separatorWidth)
    {
        long r = map.Count;
        _textLength = textLength;
        _separatorWidth = separatorWidth;
        _starts = new long[r];
        for (long k = 0; k < r; k++) _starts[k] = map.Start(k);
        int shift = 0;
        while (((textLength >> shift) + 1) > 2 * r) shift++;
        _shift = shift;
        _buckets = new uint[(textLength >> shift) + 3];
        long document = 0;
        for (long b = 0; b < _buckets.Length; b++)
        {
            long position = b << shift;
            while (document + 1 < r && _starts[document + 1] <= position) document++;
            _buckets[b] = (uint)document;
        }
    }

    /// <summary>The number of documents.</summary>
    internal long Count => _starts.Length;

    /// <summary>The document of a position and the offset and the length: the last document that starts at or before the position (a position that the index produced is a letter of it).</summary>
    internal long DocumentOf(long position, out long offset, out long length)
    {
        long bucket = position >> _shift;
        int low = (int)_buckets[bucket], high = (int)_buckets[bucket + 1];
        while (low < high)
        {
            int middle = (low + high + 1) >> 1;
            if (_starts[middle] <= position) low = middle;
            else high = middle - 1;
        }

        offset = position - _starts[low];
        long end = _textLength;
        if (low + 1 < _starts.Length) end = _starts[low + 1] - _separatorWidth;
        length = end - _starts[low];
        if ((ulong)offset >= (ulong)length) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the text position {position} is not a letter of a document of this collection (document {low}, offset {offset}, length {length}): the file is damaged"));
        return low;
    }
}
