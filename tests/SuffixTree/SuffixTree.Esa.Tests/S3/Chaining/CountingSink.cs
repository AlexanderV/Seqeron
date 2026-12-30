namespace SuffixTree.Esa.Tests.S3.Chaining;

/// <summary>A struct sink that keeps nothing but the counts (the A1 form).</summary>
internal struct CountingSink : IChainSink
{
    internal long Clusters;
    internal long Matches;
    internal long Checksum;

    public void Add(long documentId, Strand strand, ReadOnlySpan<ChainMatch> matches)
    {
        Clusters++;
        Matches += matches.Length;
        Checksum = unchecked((Checksum * 31) + documentId + (long)strand + matches[0].ReferenceOffset + matches[^1].QueryOffset);
    }
}
