using System.Globalization;
using SuffixTree.Indexing;

namespace SuffixTree.Esa;

/// <summary>
/// The k-common substrings of the documents of a separated collection (work package S3.7, ADR-006 section 6, Gusfield 1997 section 7.6): for every <c>q</c> from 1 to the number of documents, <see cref="Length"/> is <c>l(q)</c>, the length of the longest
/// non-empty string that is a substring of at least <c>q</c> distinct documents (0 when there is none: an empty document holds no non-empty string), and <see cref="Substrings"/> is the set of all distinct strings of that length with that support, sorted
/// ordinally. The longest common substring of all the documents is the answer at <c>q</c> equal to <see cref="Documents"/>. The strings are read from the text of the tree when asked for; they are not kept.
/// </summary>
public sealed class KCommonSubstrings
{
    private readonly EsaSuffixTree _tree;
    private readonly long[] _lengths;
    private readonly long[] _longestDocuments;
    private readonly long[] _candidateCounts;
    private readonly long[] _candidateDepths;
    private readonly long[] _candidatePositions;
    private readonly DocumentMap _map;

    internal KCommonSubstrings(EsaSuffixTree tree, DocumentMap map, long[] lengths, long[] longestDocuments, long[] candidateCounts, long[] candidateDepths, long[] candidatePositions)
    {
        _tree = tree;
        _map = map;
        _lengths = lengths;
        _longestDocuments = longestDocuments;
        _candidateCounts = candidateCounts;
        _candidateDepths = candidateDepths;
        _candidatePositions = candidatePositions;
    }

    /// <summary>The number of documents, which is the largest <c>q</c>.</summary>
    public long Documents => _lengths.Length - 1;

    /// <summary><c>l(q)</c>: the length of the longest non-empty string that occurs in at least <paramref name="q"/> documents, 0 when there is none; it does not increase with <paramref name="q"/>.</summary>
    /// <param name="q">The number of documents, 1 to <see cref="Documents"/>.</param>
    /// <returns>The length.</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="q"/> is outside 1 to <see cref="Documents"/>.</exception>
    public long Length(long q)
    {
        CheckQ(q);
        return _lengths[q];
    }

    /// <summary>All distinct strings of length <see cref="Length"/> that occur in at least <paramref name="q"/> documents, sorted ordinally (empty when the length is 0).</summary>
    /// <param name="q">The number of documents, 1 to <see cref="Documents"/>.</param>
    /// <returns>The strings.</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="q"/> is outside 1 to <see cref="Documents"/>.</exception>
    /// <exception cref="NotSupportedException">A string is longer than a managed string can be.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public IReadOnlyList<string> Substrings(long q)
    {
        CheckQ(q);
        long length = _lengths[q];
        if (length == 0) return [];
        if (length > Array.MaxLength / 2) throw new NotSupportedException(string.Create(CultureInfo.InvariantCulture, $"the common substrings of {q} documents have {length} letters, more than a managed string holds: the lengths are available, the strings are not"));
        using EsaSuffixTree.WideReadScope scope = _tree.EnterReaders();
        IIndexText text = ((ISuffixIndex)_tree).Text;
        var set = new SortedSet<string>(StringComparer.Ordinal);
        if (q == 1)
        {
            foreach (long document in _longestDocuments) set.Add(Read(text, _map.Start(document), length));
        }
        else
        {
            for (int i = 0; i < _candidateCounts.Length; i++)
            {
                if (_candidateCounts[i] >= q && _candidateDepths[i] == length) set.Add(Read(text, _candidatePositions[i], length));
            }
        }

        return [.. set];
    }

    private static string Read(IIndexText text, long start, long length)
    {
        var buffer = new char[length];
        int got = text.CopyTo(start, buffer);
        return got == length ? new string(buffer) : throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the text holds {got} letters at {start}, {length} were needed: the file is damaged"));
    }

    private void CheckQ(long q)
    {
        if ((ulong)(q - 1) >= (ulong)Documents) throw new ArgumentOutOfRangeException(nameof(q), q, string.Create(CultureInfo.InvariantCulture, $"q is the number of documents that must hold the string: 1 to {Documents}"));
    }
}
