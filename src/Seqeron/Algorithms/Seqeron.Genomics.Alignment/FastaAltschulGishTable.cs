using System.Globalization;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The Altschul/Gish parameter response of <c>ssearch36</c> 36.3.8i (<c>proc_hist_a</c>: Lambda, K, H of the matrix and gap pair, used when fewer than 10 scores are available, by <c>-z 3</c>, and when the shuffled scores have no variance).
/// The numbers are MEASURED, not copied: <c>scripts/alignment/extract_fasta_ag_parameters.py</c> runs the installed program for every built-in matrix and every open penalty <c>f</c> = 0..40, extension <c>g</c> = 0..20 and reads the parameters
/// from the printed line, refining the digits the line hides (K below 0.01, a fourth decimal) against Z-scores, bit scores and E-values of 150 random pairs per parameter triple; <c>emit_fasta_ag_table.py</c> writes
/// <c>FastaAltschulGishTable.Data.cs</c>. A gap pair outside the measured grid answers like the nearest edge of the grid (an open penalty above 40 and an extension above 20 select the same parameters as 40 and 20). The pairs for which the
/// program answers 0.000 / 0.000 / 0.000 and then scores with uninitialised memory (valgrind: <c>Conditional jump or move depends on uninitialised value</c>) have no parameters: <see cref="TryGet"/> returns false and the callers refuse.
/// Since WP114e2 (row R15-14d2) the table also holds the four nucleotide classes of <c>ssearch36 -n</c> (<c>NT54</c>, <c>NT32</c>, <c>NT13</c>, <c>NTX</c>; <c>extract_fasta_nt_ag_parameters.py</c>, <c>DataNucleotide</c>): the answer of the program for the
/// matrix class that its name and extreme scores select, including the cells where the table of the class has no entry and the program falls back to the BLOSUM62 table.
/// </summary>
internal static partial class FastaAltschulGishTable
{
    internal readonly record struct Parameters(double Lambda, double K, double H);

    private const int MaxOpen = 40;
    private const int MaxExtension = 20;

    private sealed record Matrix(Parameters[] Triples, int[][] Rows);

    private static readonly Lazy<Dictionary<string, Matrix>> Parsed = new(() =>
    {
        var map = new Dictionary<string, Matrix>(StringComparer.Ordinal);
        foreach (var (name, triples, rows) in Data.Concat(DataNucleotide))
        {
            var list = new List<Parameters>();
            foreach (string t in triples.Split(';', StringSplitOptions.RemoveEmptyEntries))
            {
                string[] p = t.Split(' ');
                list.Add(new Parameters(Float(p[0]), Float(p[1]), Float(p[2])));
            }

            var table = new int[rows.Length][];
            for (int g = 0; g < rows.Length; g++)
            {
                var row = new int[MaxOpen + 1];
                string[] runs = rows[g].Split(',');
                for (int r = 0; r < runs.Length; r++)
                {
                    string[] fi = runs[r].Split(':');
                    int from = int.Parse(fi[0], CultureInfo.InvariantCulture);
                    int idx = int.Parse(fi[1], CultureInfo.InvariantCulture);
                    int to = r + 1 < runs.Length ? int.Parse(runs[r + 1].Split(':')[0], CultureInfo.InvariantCulture) : MaxOpen + 1;
                    for (int f = from; f < to; f++)
                        row[f] = idx;
                }

                table[g] = row;
            }

            map[name] = new Matrix([.. list], table);
        }

        return map;
    });

    // the program stores the parameters as C float and widens them to double
    private static double Float(string text) => (double)float.Parse(text, CultureInfo.InvariantCulture);

    /// <summary>The parameters for a built-in matrix (<see cref="FastaBuiltInMatrices.Names"/>) and the gap pair <c>-f</c> / <c>-g</c> (positive numbers).</summary>
    internal static bool TryGet(string matrix, int gapOpen, int gapExtend, out Parameters parameters)
    {
        parameters = default;
        if (gapOpen < 0 || gapExtend < 0 || !Parsed.Value.TryGetValue(matrix.ToUpperInvariant(), out var m))
            return false;
        int idx = m.Rows[Math.Min(gapExtend, MaxExtension)][Math.Min(gapOpen, MaxOpen)];
        if (idx < 0)
            return false;
        parameters = m.Triples[idx];
        return true;
    }
}
