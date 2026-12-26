using SuffixTree.Esa.Tests.External;
using System.Security.Cryptography;
using SuffixTree.Esa.Tests.S3.CollectionQueries;
using SuffixTree.Esa.Tests.S3.Collections;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.DerivedSections;

/// <summary>
/// The 1,000 generated builds of the registered comparison with the S3.7 head (work package S3.8, row R5 (a)): the case with the index <c>i</c> is a collection of the stream of S3.1 (the separator rotating through the letters of the complement table, the alphabet rotating, with
/// and without a separator, with and without the record table, with and without PSI), built by the builder of the tree that this file is compiled in, and its container is hashed. This file uses nothing that the S3.8 package added, so it compiles at the S3.7 head too: the hashes
/// of that head (written by <c>analysis/s3/s38/compare_s37_head.sh</c> in a second worktree) are kept in <c>analysis/s3/s38/results/s37_head_hashes.tsv</c>, and the test of the package builds the same cases without the options and compares the hashes.
/// </summary>
internal static class HeadHashCases
{
    internal const int Count = 1000;

    private static readonly Lazy<CollectionCase[]> Cases = new(() => [.. S3Cases.CollectionCases(S3Seeds.Default + 77, Count, 40)]);

    /// <summary>The sha256 (hex) of the container of case <paramref name="index"/>.</summary>
    internal static string Hash(TempDir dir, int index)
    {
        CollectionCase c = Cases.Value[index];
        int kind = index % CollectionAlphabets.Kinds;
        char sep = CollectionStreams.SeparatorOf(index);
        string[] docs = CollectionStreams.Sanitize(CollectionAlphabets.Convert(c.Documents, kind, index), sep);
        (char? separator, bool table, bool psi) = (index % 4) switch
        {
            0 => ((char?)sep, true, true),
            1 => (null, true, true),
            2 => (null, false, true),
            _ => (sep, true, false),
        };
        byte[] container = CollectionSupport.Build(dir, docs, separator, table, psi, v: index, tag: "h" + index).Container;
        return Convert.ToHexString(SHA256.HashData(container));
    }
}
