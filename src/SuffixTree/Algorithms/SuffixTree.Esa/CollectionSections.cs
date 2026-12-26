namespace SuffixTree.Esa;

/// <summary>
/// The derived document sections of a collection container (work package S3.8, ADR-006 section 6, decision O-S3-8): optional sections that persist what <see cref="CollectionIndex"/> would otherwise compute on demand, written by the builder when asked
/// (<see cref="EsaBuildOptions.IncludeDocArray"/>, <see cref="EsaBuildOptions.IncludeDocCount"/>, <see cref="EsaBuildOptions.IncludeDocBits"/>) or added to a finished container (<see cref="EsaDerivedSections"/>) and read in place from the mapped file.
/// A container that has none of them is the container that it was before this package.
/// </summary>
[Flags]
public enum CollectionSections
{
    /// <summary>No derived section.</summary>
    None = 0,

    /// <summary><c>DOCARRAY</c> (section kind 17): the document of the suffix at every rank of the suffix array, <c>ceil(log2 r)</c> bits a rank: <see cref="CollectionIndex.ListDocuments"/> reads a slice of it instead of the suffix array and the starts.</summary>
    DocArray = 1,

    /// <summary><c>DOCCOUNT</c> (section kind 18): the number of distinct documents of every lcp-interval at its first l-index, <c>ceil(log2 (r + 1))</c> bits a rank: <see cref="CollectionIndex.CountDocuments"/> reads it in place and runs no pass.</summary>
    DocCount = 2,

    /// <summary><c>DOCBITS</c> (section kind 19): the rank bit vector of the document starts, 0.133 bytes a position: <see cref="DocumentMap.DocumentOf(long)"/> is one rank instead of a binary search.</summary>
    DocBits = 4,
}
