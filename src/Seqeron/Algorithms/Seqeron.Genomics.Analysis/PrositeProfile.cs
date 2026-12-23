namespace Seqeron.Genomics.Analysis;

/// <summary>Function that turns a raw profile score into a normalized score (<c>NORMALIZATION</c>, Appendix B).</summary>
public enum PrositeProfileNormalizationFunction
{
    /// <summary><c>LINEAR</c>: R1 + R2·X.</summary>
    Linear,

    /// <summary><c>GLE_ZSCORE</c> (Gribskov, Luethy &amp; Eisenberg 1990): (X / (R1·(1 − e^(R2·L − R3))) − R4) / R5,
    /// L = sequence length.</summary>
    GleZScore,
}

/// <summary>A <c>NORMALIZATION</c> data block.</summary>
/// <param name="Mode">Number by which cut-offs refer to it.</param>
/// <param name="Function">Normalization function.</param>
/// <param name="Coefficients">R1, R2, … of the function.</param>
/// <param name="Priority">The lower the number, the higher the priority. Without <c>PRIORITY</c> it is the position among the
/// <c>NORMALIZATION</c> blocks, as in pfscan (the syntax document says the mode number; all PROSITE profiles agree in both).</param>
/// <param name="Text">Name of the normalized score, e.g. <c>-LogE</c>.</param>
public sealed record PrositeProfileNormalization(
    int Mode, PrositeProfileNormalizationFunction Function, IReadOnlyList<double> Coefficients, int Priority, string Text)
{
    /// <summary>The normalized score of <paramref name="rawScore"/> in a sequence of <paramref name="sequenceLength"/> residues.</summary>
    /// <remarks>Computed in single precision, as by pfscan; near a cut-off this decides on the level.</remarks>
    public double Normalize(int rawScore, int sequenceLength)
    {
        (float intercept, float slope) = Line(sequenceLength);
        return intercept + slope * rawScore;
    }

    /// <summary>The raw score from which on pfscan accepts a match under the normalized cut-off <paramref name="score"/>.</summary>
    internal int SmallestRawScore(double score, int sequenceLength)
    {
        (float intercept, float slope) = Line(sequenceLength);
        return (int)Math.Ceiling(((float)score - intercept) / slope);
    }

    /// <summary>Both functions are linear in the raw score for a given sequence.</summary>
    private (float Intercept, float Slope) Line(int sequenceLength)
    {
        IReadOnlyList<double> r = Coefficients;
        return Function == PrositeProfileNormalizationFunction.Linear
            ? ((float)r[0], (float)r[1])
            : ((float)(-r[3] / r[4]), (float)(1.0 / (r[0] * (1.0 - Math.Exp(r[1] * sequenceLength - r[2])) * r[4])));
    }
}

/// <summary>A <c>CUT_OFF</c> data block.</summary>
/// <param name="Level">Level; 0 is the default one, negative levels are weaker.</param>
/// <param name="Score">Cut-off in raw score units.</param>
/// <param name="NormalizedScores">Cut-off in normalized units by normalization mode; may be empty.</param>
/// <param name="Text">Label of the matches at this level, e.g. <c>!</c> or <c>?</c>.</param>
public sealed record PrositeProfileCutOff(int Level, int Score, IReadOnlyDictionary<int, double> NormalizedScores, string Text);

/// <summary>
/// A PROSITE generalized profile (<c>MATRIX</c> entry, <c>MA</c> lines).
/// </summary>
public sealed partial class PrositeProfile
{
    /// <summary>Low-value (<c>*</c>): behaves like minus infinity.</summary>
    private const int Forbidden = -(1 << 29);

    private const int MaxScore = 1 << 24;

    private readonly InsertScores[] _inserts;
    private readonly MatchScores[] _matches;
    private readonly int[] _transitions;
    private readonly Column[] _columns;
    private readonly bool _unique;
    private readonly int _protectedFirst;
    private readonly int _protectedLast;

    private PrositeProfile(
        string alphabet, bool circular, (bool Unique, int First, int Last) disjoint,
        List<PrositeProfileNormalization> normalizations, List<PrositeProfileCutOff> cutOffs,
        List<InsertScores> inserts, List<MatchScores> matches)
    {
        Alphabet = alphabet;
        IsCircular = circular;
        (_unique, _protectedFirst, _protectedLast) = disjoint;
        Normalizations = normalizations.AsReadOnly();
        CutOffs = cutOffs.OrderByDescending(c => c.Level).ToList().AsReadOnly();
        _inserts = [.. inserts];
        _matches = [.. matches];
        _transitions = inserts.SelectMany(i => i.Transitions).ToArray();
        _columns = LayOutColumns();
    }

    /// <summary>Residues with a score of their own.</summary>
    public string Alphabet { get; }

    /// <summary>Number of match positions.</summary>
    public int Length => _matches.Length;

    /// <summary><c>TOPOLOGY=CIRCULAR</c>: one match may run through the profile several times (tandem repeats).</summary>
    public bool IsCircular { get; }

    /// <summary>Score normalizations, in file order.</summary>
    public IReadOnlyList<PrositeProfileNormalization> Normalizations { get; }

    /// <summary>Cut-off levels, highest level first.</summary>
    public IReadOnlyList<PrositeProfileCutOff> CutOffs { get; }

    /// <summary>Reads a profile from the content of its <c>MA</c> lines (without the line code).</summary>
    public static PrositeProfile Parse(string matrix)
    {
        ArgumentNullException.ThrowIfNull(matrix);
        return new ProfileReader(matrix).Parse();
    }
}
