using Seqeron.Genomics.Infrastructure;
namespace Seqeron.Genomics.Alignment;

/// <summary>The BLOSUM62 table of <c>dash_client.go</c> (<c>BLOSUM62</c>, the 20 amino acids and B, Z; a letter outside the table scores 0 like a missing key of the Go map) and its maximum 11.0 (<c>BLOSUM62Max</c>).</summary>
internal static class MafftDashBlosum
{
    internal const double Max = 11.0;

    private const string Order = "ARNDCQEGHILKMFPSTWYVBZ";

    // The dash_client.go table is the canonical BLOSUM62 restricted to these 22 letters (cell-for-cell pinned by Blosum62_CopiesInventory_WP97_Tests).
    private static readonly int[][] Table = [.. Order.Select(a => Order.Select(b => SubstitutionMatrix.Blosum62.GetScore(a, b)).ToArray())];

    internal static double Score(char a, char b)
    {
        int i = a < 128 ? Order.IndexOf(a, StringComparison.Ordinal) : -1;
        int j = b < 128 ? Order.IndexOf(b, StringComparison.Ordinal) : -1;
        return i < 0 || j < 0 ? 0 : Table[i][j];
    }
}
