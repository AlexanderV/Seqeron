namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    /// <summary>
    /// Ordinal equality of k-mers held as slices of the sequences that contain them: a k-mer dictionary needs no string per position. Lookup by
    /// <see cref="ReadOnlySpan{T}"/> (alternate lookup) is supported. Enumeration order of the dictionaries does not depend on the hash codes.
    /// </summary>
    private sealed class SpadesKmerSliceComparer : IEqualityComparer<ReadOnlyMemory<char>>, IAlternateEqualityComparer<ReadOnlySpan<char>, ReadOnlyMemory<char>>
    {
        public static readonly SpadesKmerSliceComparer Instance = new();

        public bool Equals(ReadOnlyMemory<char> x, ReadOnlyMemory<char> y) => x.Span.SequenceEqual(y.Span);
        public int GetHashCode(ReadOnlyMemory<char> kmer) => string.GetHashCode(kmer.Span);
        public bool Equals(ReadOnlySpan<char> alternate, ReadOnlyMemory<char> other) => alternate.SequenceEqual(other.Span);
        public int GetHashCode(ReadOnlySpan<char> alternate) => string.GetHashCode(alternate);
        public ReadOnlyMemory<char> Create(ReadOnlySpan<char> alternate) => alternate.ToString().AsMemory();
    }
}
