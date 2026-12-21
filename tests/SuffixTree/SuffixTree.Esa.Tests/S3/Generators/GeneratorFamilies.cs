using System.Security.Cryptography;
using System.Text;

namespace SuffixTree.Esa.Tests.S3;

/// <summary>
/// The registry of the generator families (R5 of the package): each family is a pure function of (seed, index) that returns the canonical text of its case; the SHA-256 of the first 100 cases of each family
/// at the pinned seed is pinned in <c>GeneratorTests</c>.
/// </summary>
public static class GeneratorFamilies
{
    /// <summary>The names of all the families: 9 text families, 7 query kinds, 5 collection families, 6 strand families, the larger family.</summary>
    public static IReadOnlyList<string> Names { get; } =
    [
        .. Enum.GetValues<TextFamily>().Select(f => $"text/{f}"),
        .. Enum.GetValues<QueryKind>().Select(k => $"query/{k}"),
        .. S3Cases.CollectionFamilies,
        .. S3Cases.StrandFamilies,
        "larger/text",
    ];

    /// <summary>The canonical text of case <paramref name="index"/> of <paramref name="family"/>.</summary>
    public static string Canonical(string family, ulong seed, long index)
    {
        if (family.StartsWith("text/", StringComparison.Ordinal))
            return S3Cases.TextOf(Enum.Parse<TextFamily>(family[5..]), seed, index);
        if (family.StartsWith("query/", StringComparison.Ordinal))
        {
            QueryCase c = S3Cases.QueryCaseOf(Enum.Parse<QueryKind>(family[6..]), (TextFamily)(index % 9), seed, index);
            return $"{c.Text}\n{c.Query}\n{c.MinLength}";
        }

        if (family.StartsWith("collection/", StringComparison.Ordinal))
        {
            CollectionCase c = S3Cases.CollectionCaseOf(family, seed, index);
            return $"{string.Join('|', c.Documents)}\n{string.Join('|', c.Patterns)}\n{string.Join('|', c.KCommonDocuments)}";
        }

        if (family.StartsWith("strand/", StringComparison.Ordinal))
        {
            StrandCase c = S3Cases.StrandCaseOf(family, seed, index);
            return $"{c.Alphabet.Name}\n{c.Text}\n{c.Pattern}\n{c.Query}\n{c.MinLength}";
        }

        QueryCase l = S3Cases.LargerCaseOf(seed, index);
        return $"{l.Text}\n{l.Query}\n{l.MinLength}";
    }

    /// <summary>The SHA-256 (lower-case hex) of the canonical texts of the first <paramref name="count"/> cases, each followed by a line feed and a separator line.</summary>
    public static string Hash(string family, ulong seed, int count)
    {
        var sb = new StringBuilder();
        for (int i = 0; i < count; i++) sb.Append(Canonical(family, seed, i)).Append("\n--\n");
        return Convert.ToHexStringLower(SHA256.HashData(Encoding.UTF8.GetBytes(sb.ToString())));
    }
}
