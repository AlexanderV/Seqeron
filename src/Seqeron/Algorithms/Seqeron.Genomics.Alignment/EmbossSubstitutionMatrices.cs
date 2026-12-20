using System.Globalization;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The EMBOSS nucleotide substitution matrix data files usable with EMBOSS <c>merger -datafile</c>
/// (<c>emboss/data/EDNAFULL</c>, <c>EDNAMAT</c>, <c>EDNASIMPLE</c>; EMBOSS master, fetched as text from
/// raw.githubusercontent.com/kimrutherford/EMBOSS/master/emboss/data/) and a parser for EMBOSS matrix text.
/// </summary>
/// <remarks>
/// <c>EDNAFULL</c> (default of <c>merger</c>/<c>water</c>/<c>needle</c> for nucleotides, = NCBI NUC.4.4: IUPAC-aware scores 5 … −4) is the table of
/// <see cref="OverlapAlignment"/>. <c>EDNAMAT</c> is +5 for identical symbols (T = U) and −4 otherwise; <c>EDNASIMPLE</c> is +1 / −1 on the same
/// pattern. A symbol outside a matrix's labels scores the matrix minimum (−4 / −4 / −1). Residues are compared case-insensitively.
/// </remarks>
public static class EmbossSubstitutionMatrices
{
    /// <summary>Names of the bundled nucleotide matrices.</summary>
    public static IReadOnlyList<string> Names { get; } = ["EDNAFULL", "EDNAMAT", "EDNASIMPLE"];

    // EMBOSS data files EDNAMAT / EDNASIMPLE (header comments omitted): labels and the dense symmetric rows.
    private const string EdnaMatText = @"
   A   B   C   D   G   H   K   M   N   R   S   T   U   V   W   X   Y
A  5  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4
B -4   5  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4
C -4  -4   5  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4
D -4  -4  -4   5  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4
G -4  -4  -4  -4   5  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4
H -4  -4  -4  -4  -4   5  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4
K -4  -4  -4  -4  -4  -4   5  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4
M -4  -4  -4  -4  -4  -4  -4   5  -4  -4  -4  -4  -4  -4  -4  -4  -4
N -4  -4  -4  -4  -4  -4  -4  -4   5  -4  -4  -4  -4  -4  -4  -4  -4
R -4  -4  -4  -4  -4  -4  -4  -4  -4   5  -4  -4  -4  -4  -4  -4  -4
S -4  -4  -4  -4  -4  -4  -4  -4  -4  -4   5  -4  -4  -4  -4  -4  -4
T -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4   5   5  -4  -4  -4  -4
U -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4   5   5  -4  -4  -4  -4
V -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4   5  -4  -4  -4
W -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4   5  -4  -4
X -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4   5  -4
Y -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4  -4   5
";

    private const string EdnaSimpleText = @"
   A   B   C   D   G   H   K   M   N   R   S   T   U   V   W   X   Y
A  1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1
B -1   1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1
C -1  -1   1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1
D -1  -1  -1   1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1
G -1  -1  -1  -1   1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1
H -1  -1  -1  -1  -1   1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1
K -1  -1  -1  -1  -1  -1   1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1
M -1  -1  -1  -1  -1  -1  -1   1  -1  -1  -1  -1  -1  -1  -1  -1  -1
N -1  -1  -1  -1  -1  -1  -1  -1   1  -1  -1  -1  -1  -1  -1  -1  -1
R -1  -1  -1  -1  -1  -1  -1  -1  -1   1  -1  -1  -1  -1  -1  -1  -1
S -1  -1  -1  -1  -1  -1  -1  -1  -1  -1   1  -1  -1  -1  -1  -1  -1
T -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1   1   1  -1  -1  -1  -1
U -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1   1   1  -1  -1  -1  -1
V -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1   1  -1  -1  -1
W -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1   1  -1  -1
X -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1   1  -1
Y -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1   1
";

    private static readonly Func<char, char, double> EdnaMat = Parse(EdnaMatText);
    private static readonly Func<char, char, double> EdnaSimple = Parse(EdnaSimpleText);

    /// <summary>Substitution score function of a bundled matrix (case-insensitive name).</summary>
    /// <exception cref="ArgumentException">Unknown matrix name.</exception>
    public static Func<char, char, double> Get(string name)
    {
        ArgumentNullException.ThrowIfNull(name);
        return SequenceCase.ToUpperAscii(name.Trim()) switch
        {
            "EDNAFULL" => OverlapAlignment.EdnaFullScore,
            "EDNAMAT" => EdnaMat,
            "EDNASIMPLE" => EdnaSimple,
            _ => throw new ArgumentException($"Unknown matrix '{name}'. Available: {string.Join(", ", Names)}.", nameof(name)),
        };
    }

    /// <summary>
    /// Parses EMBOSS matrix text (<c>#</c> comment lines skipped, a header line of residue labels, then one row per label starting with its
    /// label): returns the score function (case-insensitive; a symbol without a label scores the matrix minimum).
    /// </summary>
    /// <exception cref="FormatException">Malformed matrix.</exception>
    public static Func<char, char, double> Parse(string text)
    {
        ArgumentNullException.ThrowIfNull(text);
        var lines = text.Split('\n').Select(l => l.Trim()).Where(l => l.Length > 0 && l[0] != '#').ToList();
        if (lines.Count < 2) throw new FormatException("An EMBOSS matrix needs a label line and rows.");
        var labels = lines[0].Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
        if (labels.Length != lines.Count - 1 || labels.Any(l => l.Length != 1))
            throw new FormatException("The matrix must be square with single-character labels.");
        var index = new Dictionary<char, int>();
        for (int i = 0; i < labels.Length; i++) index[SequenceCase.ToUpperAscii(labels[i][0])] = i;
        var table = new double[labels.Length, labels.Length];
        double min = double.PositiveInfinity;
        for (int i = 0; i < labels.Length; i++)
        {
            var f = lines[i + 1].Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
            if (f.Length != labels.Length + 1 || SequenceCase.ToUpperAscii(f[0][0]) != SequenceCase.ToUpperAscii(labels[i][0]))
                throw new FormatException($"Row {i + 1} does not match its label.");
            for (int j = 0; j < labels.Length; j++)
            {
                table[i, j] = double.Parse(f[j + 1], CultureInfo.InvariantCulture);
                min = Math.Min(min, table[i, j]);
            }
        }

        return (x, y) =>
            index.TryGetValue(SequenceCase.ToUpperAscii(x), out int i) && index.TryGetValue(SequenceCase.ToUpperAscii(y), out int j) ? table[i, j] : min;
    }
}
