namespace SuffixTree.Esa;

/// <summary>The strand of a hit or of a match (work package S3.2, ADR-006 section 2): the text as it is, or its reverse complement.</summary>
public enum Strand
{
    /// <summary>The text as it is: the pattern or the query was found as itself.</summary>
    Forward = 0,

    /// <summary>The reverse complement of the text: the reverse complement of the pattern or of the query was found in the text.</summary>
    Reverse = 1,
}

/// <summary>The strands that a search covers (work package S3.2): the pattern as itself, as its reverse complement, or both.</summary>
public enum StrandMode
{
    /// <summary>The pattern or the query as it is. The complement is not needed, so a letter without one is searched as it is.</summary>
    Forward = 0,

    /// <summary>The reverse complement of the pattern or of the query only. A letter without a complement is refused by name before any hit is computed.</summary>
    Reverse = 1,

    /// <summary>Both: every forward hit, then every reverse hit. A pattern that is its own reverse complement is counted twice, once per strand: the count is <c>count(p) + count(rc p)</c>, always.</summary>
    Both = 2,
}
