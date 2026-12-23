using System.Globalization;
using System.Security.Cryptography;
using System.Text;

namespace SuffixTree.Esa.Tests.S3.Seeds;

/// <summary>
/// The outputs of the production <c>FindMaximalExactMatches</c> and <c>FindExactMatchAnchors</c> over the nine text families of M1 (row R6 of work package S3.5, G4 of the plan of S3.1) as one SHA-256 per family: the cases are a pure function of
/// (seed, family, index), the numbers were pinned on the head that the package started from, before any file of the package existed.
/// </summary>
internal static class ProductionHashes
{
    /// <summary>The number of texts per family; each is searched with one query of each of the seven kinds.</summary>
    internal const int TextsPerFamily = 12;

    /// <summary>The hash of the matches of the family: every list of both members, in order.</summary>
    internal static string Of(TextFamily family)
    {
        var sb = new StringBuilder();
        for (int i = 0; i < TextsPerFamily; i++)
        {
            foreach (QueryKind kind in Enum.GetValues<QueryKind>())
            {
                QueryCase c = S3Cases.QueryCaseOf(kind, family, S3Seeds.Default, i, maxText: 200, maxQuery: 120);
                using EsaSuffixTree tree = EsaSuffixTreeFactory.CreateEsa(c.Text);
                Append(sb, "mem", tree.FindMaximalExactMatches(c.Query, c.MinLength));
                Append(sb, "anchors", tree.FindExactMatchAnchors(c.Query, c.MinLength));
            }
        }

        return Convert.ToHexString(SHA256.HashData(Encoding.ASCII.GetBytes(sb.ToString())));
    }

    private static void Append(StringBuilder sb, string tag, IReadOnlyList<(int PositionInText, int PositionInQuery, int Length)> matches)
    {
        sb.Append(tag).Append(':');
        foreach ((int text, int query, int length) in matches)
        {
            sb.Append(text.ToString(CultureInfo.InvariantCulture)).Append(',').Append(query.ToString(CultureInfo.InvariantCulture)).Append(',').Append(length.ToString(CultureInfo.InvariantCulture)).Append(';');
        }

        sb.Append('\n');
    }
}
