namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The protein substitution matrices that <c>blastp -matrix</c> of NCBI BLAST+ 2.12 accepts together with the data the composition-based statistics
/// of those matrices need: BLOSUM45, BLOSUM50, BLOSUM62, BLOSUM80, BLOSUM90, PAM30, PAM70 and PAM250. The integer scores of all eight matrices
/// (BLOSUM62 included: the NCBI data file differs from the canonical EMBOSS table in the B, Z and X rows) are MEASURED from the program (<c>scripts/alignment/measure_blast_matrices.py</c>: every cell is the raw score of
/// <c>blastp -ungapped</c> for a one-residue substitution inside a tryptophan flank), the joint probabilities, background frequencies and frequency
/// ratios are the underlying tables of the matrices (<c>matrix_frequency_data.c</c>, <c>matrix_freq_ratios.c</c>, public domain; those of BLOSUM62 are in
/// <see cref="BlastCompositionData"/>). The default neighbourhood threshold and two-hit window follow <c>BLAST_GetSuggestedThreshold</c> /
/// <c>BLAST_GetSuggestedWindowSize</c> of <c>blast_options.c</c>.
/// </summary>
public sealed class BlastScoringMatrix
{
    /// <summary>The matrix <c>blastp</c> uses by default.</summary>
    public const string DefaultName = "BLOSUM62";

    private static readonly Dictionary<string, BlastScoringMatrix> Cache = new(StringComparer.OrdinalIgnoreCase);

    private BlastScoringMatrix(string name, int[,] scores, int[,] extendedScores, double[] joint, double[] background, double[] freqRatios, int threshold, int window)
    {
        Name = name;
        Scores = scores;
        ExtendedScores = extendedScores;
        JointProbabilities = joint;
        Background = background;
        FrequencyRatios = freqRatios;
        SuggestedThreshold = threshold;
        SuggestedWindow = window;
    }

    /// <summary>Upper-case matrix name.</summary>
    public string Name { get; }

    /// <summary>The 24 x 24 scores in the order of <see cref="ProteinAligner.Labels"/> (ARNDCQEGHILKMFPSTWYVBZX*).</summary>
    internal int[,] Scores { get; }

    /// <summary>The 27 x 27 scores of the engine: the order of <see cref="Scores"/> followed by U (selenocysteine, scored as C), O (pyrrolysine, scored as X) and J (leucine or isoleucine, measured).</summary>
    internal int[,] ExtendedScores { get; }

    /// <summary>20 x 20 joint probabilities of the 20 standard amino acids (order ARNDCQEGHILKMFPSTWYV), row-major.</summary>
    internal double[] JointProbabilities { get; }

    /// <summary>The 20 background frequencies (order ARNDCQEGHILKMFPSTWYV).</summary>
    internal double[] Background { get; }

    /// <summary>The 28 x 28 frequency ratios in NCBIstdaa order, row-major.</summary>
    internal double[] FrequencyRatios { get; }

    /// <summary><c>BLAST_GetSuggestedThreshold</c> for <c>blastp</c>: the default <c>-threshold</c> of the matrix.</summary>
    public int SuggestedThreshold { get; }

    /// <summary><c>BLAST_GetSuggestedWindowSize</c>: the default <c>-window_size</c> of the matrix.</summary>
    public int SuggestedWindow { get; }

    /// <summary>
    /// The gap costs <c>blastp</c> uses with this matrix when <c>-gapopen</c> / <c>-gapextend</c> are not given but <c>-matrix</c> is
    /// (<c>BLAST_GetProteinGapExistenceExtendParams</c>: the row of the table of the matrix flagged <c>BLAST_MATRIX_BEST</c>).
    /// </summary>
    public (int Open, int Extend) DefaultGapCosts => Name switch
    {
        "BLOSUM45" => (14, 2),
        "BLOSUM50" => (13, 2),
        "BLOSUM80" => (10, 1),
        "BLOSUM90" => (10, 1),
        "PAM30" => (9, 1),
        "PAM70" => (10, 1),
        "PAM250" => (14, 2),
        _ => (11, 1),
    };

    /// <summary>The names of all supported matrices.</summary>
    public static IReadOnlyList<string> Names { get; } = ["BLOSUM45", "BLOSUM50", "BLOSUM62", "BLOSUM80", "BLOSUM90", "PAM30", "PAM70", "PAM250"];

    /// <summary>Score of two residues (unknown letters read as X).</summary>
    public int Score(char a, char b) => Scores[Code(a), Code(b)];

    /// <summary>Index of a residue in <see cref="ProteinAligner.Labels"/> (anything else is X).</summary>
    internal static int Code(char c)
    {
        int k = ProteinAligner.Labels.IndexOf(SequenceCase.ToUpperAscii(c));
        return k < 0 ? 22 : k;
    }

    /// <summary>The matrix of the given name (case-insensitive).</summary>
    /// <exception cref="ArgumentException">The name is not one of <see cref="Names"/>.</exception>
    public static BlastScoringMatrix Get(string? name)
    {
        string key = string.IsNullOrWhiteSpace(name) ? DefaultName : name.Trim().ToUpperInvariant();
        lock (Cache)
        {
            if (Cache.TryGetValue(key, out var m))
                return m;
            m = key switch
            {
                "BLOSUM62" => Create(key, BlastMatrixTables.ScoresBLOSUM62, BlastCompositionData.Blosum62JointProbs, BlastCompositionData.Blosum62Background, BlastCompositionData.Blosum62FreqRatios, 11, 40),
                "BLOSUM45" => Create(key, BlastMatrixTables.ScoresBLOSUM45, BlastMatrixTables.JointBLOSUM45, BlastMatrixTables.BackgroundBLOSUM45, BlastMatrixTables.FreqRatiosBLOSUM45, 14, 60),
                "BLOSUM50" => Create(key, BlastMatrixTables.ScoresBLOSUM50, BlastMatrixTables.JointBLOSUM50, BlastMatrixTables.BackgroundBLOSUM50, BlastMatrixTables.FreqRatiosBLOSUM50, 11, 40),
                "BLOSUM80" => Create(key, BlastMatrixTables.ScoresBLOSUM80, BlastMatrixTables.JointBLOSUM80, BlastMatrixTables.BackgroundBLOSUM80, BlastMatrixTables.FreqRatiosBLOSUM80, 12, 25),
                "BLOSUM90" => Create(key, BlastMatrixTables.ScoresBLOSUM90, BlastMatrixTables.JointBLOSUM90, BlastMatrixTables.BackgroundBLOSUM90, BlastMatrixTables.FreqRatiosBLOSUM90, 11, 40),
                "PAM30" => Create(key, BlastMatrixTables.ScoresPAM30, BlastMatrixTables.JointPAM30, BlastMatrixTables.BackgroundPAM30, BlastMatrixTables.FreqRatiosPAM30, 16, 15),
                "PAM70" => Create(key, BlastMatrixTables.ScoresPAM70, BlastMatrixTables.JointPAM70, BlastMatrixTables.BackgroundPAM70, BlastMatrixTables.FreqRatiosPAM70, 14, 20),
                "PAM250" => Create(key, BlastMatrixTables.ScoresPAM250, BlastMatrixTables.JointPAM250, BlastMatrixTables.BackgroundPAM250, BlastMatrixTables.FreqRatiosPAM250, 11, 40),
                _ => throw new ArgumentException($"Unknown BLAST matrix '{name}'; supported: {string.Join(", ", Names)}.", nameof(name)),
            };
            Cache[key] = m;
            return m;
        }
    }

    private static BlastScoringMatrix Create(string name, int[] flat, double[] joint, double[] background, double[] freqRatios, int threshold, int window)
    {
        const int extended = 27;
        int n = ProteinAligner.Labels.Length;
        var scores = new int[n, n];
        var all = new int[extended, extended];
        for (int i = 0; i < extended; i++)
            for (int j = 0; j < extended; j++)
            {
                all[i, j] = flat[(i * extended) + j];
                if (i < n && j < n)
                    scores[i, j] = all[i, j];
            }
        return new BlastScoringMatrix(name, scores, all, joint, background, freqRatios, threshold, window);
    }
}
