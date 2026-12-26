using System.Globalization;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The EMBOSS substitution matrix data files: the nucleotide ones usable with EMBOSS <c>merger -datafile</c>
/// (<c>emboss/data/EDNAFULL</c>, <c>EDNAMAT</c>, <c>EDNASIMPLE</c>; EMBOSS master, fetched as text from
/// raw.githubusercontent.com/kimrutherford/EMBOSS/master/emboss/data/) and a parser for EMBOSS matrix text.
/// </summary>
/// <remarks>
/// <c>EDNAFULL</c> (default of <c>merger</c>/<c>water</c>/<c>needle</c> for nucleotides, = NCBI NUC.4.4: IUPAC-aware scores 5 … −4) is the table of
/// <see cref="OverlapAlignment"/>. <c>EDNAMAT</c> is +5 for identical symbols (T = U) and −4 otherwise; <c>EDNASIMPLE</c> is +1 / −1 on the same
/// pattern. A symbol outside a nucleotide matrix's labels scores the matrix minimum (−4 / −4 / −1). Residues are compared case-insensitively.
/// <para>Protein matrices (<see cref="ProteinNames"/>: every <c>EBLOSUM*</c> and <c>EPAM*</c> file of EMBOSS 6.6.0, the data files of the installed
/// distribution package): <c>EBLOSUM62</c> (default of <c>merger</c> for proteins) is <see cref="ProteinAligner.Score"/>'s table, the others are
/// embedded. As in EMBOSS, a symbol without a label (e.g. J, O, U) scores 0.</para>
/// </remarks>
public static class EmbossSubstitutionMatrices
{
    /// <summary>Names of the bundled nucleotide matrices.</summary>
    public static IReadOnlyList<string> Names { get; } = ["EDNAFULL", "EDNAMAT", "EDNASIMPLE"];

    /// <summary>Names of the protein matrices (BLOSUM, then PAM).</summary>
    public static IReadOnlyList<string> ProteinNames => Protein.Value.Names;

    private static readonly Lazy<(IReadOnlyList<string> Names, Dictionary<string, Func<char, char, double>> Scores)> Protein = new(LoadProtein);

    private static (IReadOnlyList<string>, Dictionary<string, Func<char, char, double>>) LoadProtein()
    {
        const string resource = "Seqeron.Genomics.Alignment.Data.emboss_protein_matrices.txt.gz";
        using var stream = typeof(EmbossSubstitutionMatrices).Assembly.GetManifestResourceStream(resource)
            ?? throw new InvalidOperationException($"Embedded resource '{resource}' not found.");
        using var reader = new StreamReader(new System.IO.Compression.GZipStream(stream, System.IO.Compression.CompressionMode.Decompress));
        var scores = new Dictionary<string, Func<char, char, double>>(StringComparer.Ordinal);
        var names = new List<string>();
        foreach (string block in reader.ReadToEnd().Split('@', StringSplitOptions.RemoveEmptyEntries))
        {
            int eol = block.IndexOf('\n');
            string name = block[..eol].Trim();
            var score = Parse(block[(eol + 1)..], unlabelled: 0);
            names.Add(name);
            scores.Add(name, score);
        }

        const string blosum62 = "EBLOSUM62";
        scores.Add(blosum62, static (x, y) => IsBlosumLabel(x) && IsBlosumLabel(y) ? ProteinAligner.Score(x, y) : 0);
        names.Insert(names.IndexOf("EBLOSUM62-12"), blosum62);
        return (names, scores);

        static bool IsBlosumLabel(char c) => ProteinAligner.Labels.Contains(SequenceCase.ToUpperAscii(c));
    }

    private static readonly System.Buffers.SearchValues<char> ProteinOnlySymbols = System.Buffers.SearchValues.Create("EFIJLOPQZefijlopqz*");

    /// <summary>
    /// EMBOSS sequence typing as <c>merger</c> applies it (probed on 6.6.0): a sequence is a protein when it has a letter outside the nucleotide
    /// alphabet (E, F, I, J, L, O, P, Q, Z) or a stop <c>*</c>.
    /// </summary>
    internal static bool IsProtein(string sequence) => sequence.AsSpan().IndexOfAny(ProteinOnlySymbols) >= 0;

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

    /// <summary>Substitution score function of a bundled matrix (case-insensitive name; <see cref="Names"/> or <see cref="ProteinNames"/>).</summary>
    /// <exception cref="ArgumentException">Unknown matrix name.</exception>
    public static Func<char, char, double> Get(string name)
    {
        ArgumentNullException.ThrowIfNull(name);
        string key = SequenceCase.ToUpperAscii(name.Trim());
        return key switch
        {
            "EDNAFULL" => OverlapAlignment.EdnaFullScore,
            "EDNAMAT" => EdnaMat,
            "EDNASIMPLE" => EdnaSimple,
            _ when Protein.Value.Scores.TryGetValue(key, out var score) => score,
            _ => throw new ArgumentException($"Unknown matrix '{name}'. Available: {string.Join(", ", Names.Concat(ProteinNames))}.", nameof(name)),
        };
    }

    /// <summary>
    /// Parses EMBOSS matrix text (<c>#</c> comment lines skipped, a header line of residue labels, then one row per label starting with its
    /// label): returns the score function (case-insensitive; a symbol without a label scores the matrix minimum).
    /// </summary>
    /// <exception cref="FormatException">Malformed matrix.</exception>
    public static Func<char, char, double> Parse(string text) => Parse(text, unlabelled: null);

    // unlabelled: score of a symbol without a label; null = the matrix minimum.
    private static Func<char, char, double> Parse(string text, double? unlabelled)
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

        double other = unlabelled ?? min;
        return (x, y) =>
            index.TryGetValue(SequenceCase.ToUpperAscii(x), out int i) && index.TryGetValue(SequenceCase.ToUpperAscii(y), out int j) ? table[i, j] : other;
    }
}
