using System.Globalization;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Oncology;

// Allele table, allele-name / peptide normalisation, from_ic50 and the presentation combiner.
// Research-grade, alpha, not for clinical or diagnostic use.
public static partial class MhcflurryWeightPack
{
    /// <summary>
    /// The logistic regression weights of MHCflurry's presentation predictor (<c>weights.csv</c> of
    /// <c>models_class1_presentation</c>): <c>score = sigmoid(Intercept + AffinityScore·from_ic50(affinity) + ProcessingScore·processing)</c>
    /// (<c>class1_presentation_predictor.py</c>).
    /// </summary>
    /// <param name="Intercept">The intercept.</param>
    /// <param name="AffinityScore">The coefficient of the affinity score <c>from_ic50(IC50)</c>.</param>
    /// <param name="ProcessingScore">The coefficient of the antigen-processing score.</param>
    public sealed record PresentationWeights(double Intercept, double AffinityScore, double ProcessingScore);

    private const string ResidueAlphabet = MhcflurryAffinityPredictor.AminoAcidOrder;
    private const string StandardResidues = "ACDEFGHIKLMNPQRSTVWY";

    #region allele_sequences.csv

    /// <summary>
    /// Reads <c>allele_sequences.csv</c> (<c>allele,sequence</c>): the 37-residue MHCflurry pseudosequence of every
    /// allele (S4: <c>HLA-A*02:01 → YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWYA</c>). A 39-residue row belongs to the 2.3.0
    /// release and is rejected here (<c>pack v2</c>); duplicates and residues outside <c>ACDEFGHIKLMNPQRSTVWYX</c> are rejected.
    /// </summary>
    /// <param name="csv">The file text.</param>
    /// <returns>Allele → pseudosequence.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="csv"/> is null.</exception>
    /// <exception cref="InvalidDataException">Wrong header, no row, a wrong-length or invalid sequence, or a duplicate allele.</exception>
    public static IReadOnlyDictionary<string, string> ReadAlleleSequences(TextReader csv)
    {
        ArgumentNullException.ThrowIfNull(csv);
        var reader = new CsvRecordReader(csv);
        string[] header = reader.ReadNonBlankRecord() ?? throw new InvalidDataException("allele_sequences.csv is empty.");
        if (header.Length != 2 || header[0].Trim() != "allele" || header[1].Trim() != "sequence")
        {
            throw new InvalidDataException("allele_sequences.csv must start with the header 'allele,sequence'.");
        }
        var sequences = new Dictionary<string, string>(StringComparer.Ordinal);
        string[]? row;
        while ((row = reader.ReadNonBlankRecord()) is not null)
        {
            if (row.Length != 2)
            {
                throw new InvalidDataException($"allele_sequences.csv row {sequences.Count + 1} does not have two fields.");
            }
            string allele = row[0].Trim();
            string sequence = row[1].Trim();
            if (allele.Length == 0 || !IsPseudosequence(sequence))
            {
                throw new InvalidDataException(
                    $"allele_sequences.csv: '{allele}' must have a {MhcflurryAffinityPredictor.PseudosequenceLength}-residue sequence over {ResidueAlphabet} (got {sequence.Length} characters).");
            }
            if (!sequences.TryAdd(allele, sequence))
            {
                throw new InvalidDataException($"allele_sequences.csv lists allele '{allele}' more than once.");
            }
        }
        if (sequences.Count == 0)
        {
            throw new InvalidDataException("allele_sequences.csv lists no allele.");
        }
        return sequences;
    }

    private static bool IsPseudosequence(string sequence)
    {
        if (sequence.Length != MhcflurryAffinityPredictor.PseudosequenceLength)
        {
            return false;
        }
        foreach (char residue in sequence)
        {
            if (ResidueAlphabet.IndexOf(residue, StringComparison.Ordinal) < 0)
            {
                return false;
            }
        }
        return true;
    }

    #endregion

    #region Allele-name and peptide normalisation

    /// <summary>
    /// Normalises an HLA class-I allele name to MHCflurry's spelling (<c>HLA-A*02:01</c>): trims, accepts a missing
    /// <c>HLA-</c> prefix, a missing <c>*</c>/<c>:</c> (<c>A0201</c>), lower case, the <c>Cw</c> spelling of HLA-C, and
    /// truncates three- and four-field names to two fields (<c>HLA-A*02:01:01 → HLA-A*02:01</c>); a gene-only
    /// two-digit name stays one field (<c>HLA-A*02</c>). Syntax only: no catalogue-membership check, and the IMGT alias
    /// table of <c>mhcgnomes</c> is not applied (ASM-4), so <c>HLA-C*01:01</c> stays <c>HLA-C*01:01</c>. Only HLA genes
    /// A, B, C, E, F, G are handled (ASM-3); mouse, class II and unparsable names return <see langword="null"/>.
    /// Source: MHCflurry <c>common.normalize_allele_name</c> (<c>use_allele_aliases=False</c>), oracle in the TestSpec.
    /// </summary>
    /// <param name="raw">The allele name as written by the user.</param>
    /// <returns>The normalised name, or <see langword="null"/> when it cannot be parsed as an HLA class-I allele.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="raw"/> is null.</exception>
    public static string? NormalizeAlleleName(string raw)
    {
        ArgumentNullException.ThrowIfNull(raw);
        Match match = HlaNameRegex().Match(raw.Trim());
        if (!match.Success)
        {
            return null;
        }
        string gene = match.Groups["gene"].Value.ToUpperInvariant();
        gene = gene == "CW" ? "C" : gene;
        string name = $"HLA-{gene}*{match.Groups["f1"].Value}";
        return match.Groups["f2"].Success ? $"{name}:{match.Groups["f2"].Value}" : name;
    }

    [GeneratedRegex(
        @"\A(?:HLA-)?(?<gene>CW|[ABCEFG])\*?(?<f1>[0-9]{2})(?::?(?<f2>[0-9]{2,3}))?(?::[0-9]{2,3})?(?::[0-9]{2,3})?\z",
        RegexOptions.IgnoreCase | RegexOptions.CultureInvariant,
        matchTimeoutMilliseconds: 1000)]
    private static partial Regex HlaNameRegex();

    /// <summary>
    /// The peptide contract of MHCflurry's <c>predict_to_dataframe</c>: the peptide is upper-cased, then must have 5 to 15
    /// residues all in <c>[ACDEFGHIKLMNPQRSTVWY]</c> (the reference returns NaN / raises otherwise). Unlike
    /// <see cref="MhcflurryAffinityPredictor.EncodePeptide(string)"/> it does not map unknown residues to <c>X</c>.
    /// </summary>
    /// <param name="peptide">The peptide.</param>
    /// <param name="normalized">The upper-cased peptide, or the empty string when rejected.</param>
    /// <returns><see langword="true"/> when the predictor would accept the peptide.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="peptide"/> is null.</exception>
    public static bool TryNormalizePeptide(string peptide, out string normalized)
    {
        ArgumentNullException.ThrowIfNull(peptide);
        normalized = string.Empty;
        if (peptide.Length < MhcflurryAffinityPredictor.PeptideMinLength || peptide.Length > MhcflurryAffinityPredictor.PeptideMaxLength)
        {
            return false;
        }
        string upper = peptide.ToUpperInvariant();
        foreach (char residue in upper)
        {
            if (StandardResidues.IndexOf(residue, StringComparison.Ordinal) < 0)
            {
                return false;
            }
        }
        normalized = upper;
        return true;
    }

    #endregion

    #region from_ic50 and the presentation combiner

    /// <summary>
    /// MHCflurry's regression target: <c>from_ic50(x) = clip(1 − ln(max(x, 1e-12)) / ln(50000), 0, 1)</c>, the inverse of
    /// <see cref="MhcflurryAffinityPredictor.ToIc50(double)"/> inside [1, 50000] nM (<c>regression_target.py</c>).
    /// </summary>
    /// <param name="ic50Nm">An IC50 in nM.</param>
    /// <returns>The score in [0, 1]; NaN stays NaN.</returns>
    public static double FromIc50(double ic50Nm)
    {
        double score = 1.0 - (Math.Log(Math.Max(ic50Nm, 1e-12)) / Math.Log(MhcflurryAffinityPredictor.MaxIc50Nm));
        return Math.Min(1.0, Math.Max(0.0, score));
    }

    /// <summary>
    /// The presentation combiner of MHCflurry's presentation predictor:
    /// <c>sigmoid(intercept + affinity_score·from_ic50(affinity) + processing_score·processing)</c>
    /// (<c>class1_presentation_predictor.py</c>). Only the logistic combination is implemented; the antigen-processing
    /// network itself (Conv1D, pack v2) is out of this unit.
    /// </summary>
    /// <param name="affinityIc50Nm">The predicted affinity (nM).</param>
    /// <param name="processingScore">The antigen-processing score in [0, 1] supplied by the caller.</param>
    /// <param name="weights">The weights row (see <see cref="ReadPresentationWeights"/>).</param>
    /// <returns>The presentation score in (0, 1).</returns>
    /// <exception cref="ArgumentNullException"><paramref name="weights"/> is null.</exception>
    public static double PresentationScore(double affinityIc50Nm, double processingScore, PresentationWeights weights)
    {
        ArgumentNullException.ThrowIfNull(weights);
        double z = weights.Intercept
            + (weights.AffinityScore * FromIc50(affinityIc50Nm))
            + (weights.ProcessingScore * processingScore);
        return 1.0 / (1.0 + Math.Exp(-z));
    }

    /// <summary>
    /// Reads the <c>weights.csv</c> of a presentation release (pandas <c>index_col=0</c>: the first header cell names no
    /// column) and returns the row <c>with_flanks</c> or <c>without_flanks</c>
    /// (<c>class1_presentation_predictor.py</c>: flanks supplied → <c>with_flanks</c>).
    /// </summary>
    /// <param name="weightsCsv">The file text.</param>
    /// <param name="withFlanks">Select the <c>with_flanks</c> row instead of <c>without_flanks</c>.</param>
    /// <returns>The coefficients.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="weightsCsv"/> is null.</exception>
    /// <exception cref="InvalidDataException">A column or the requested row is missing, or a value is not a number.</exception>
    public static PresentationWeights ReadPresentationWeights(TextReader weightsCsv, bool withFlanks)
    {
        ArgumentNullException.ThrowIfNull(weightsCsv);
        var reader = new CsvRecordReader(weightsCsv);
        string[] header = reader.ReadNonBlankRecord() ?? throw new InvalidDataException("weights.csv is empty.");
        int intercept = RequiredColumn(header, "intercept", "weights.csv");
        int affinity = RequiredColumn(header, "affinity_score", "weights.csv");
        int processing = RequiredColumn(header, "processing_score", "weights.csv");
        string wanted = withFlanks ? "with_flanks" : "without_flanks";

        string[]? row;
        while ((row = reader.ReadNonBlankRecord()) is not null)
        {
            if (row[0].Trim() == wanted && row.Length >= header.Length)
            {
                return new PresentationWeights(
                    ParseWeight(row[intercept], "intercept"),
                    ParseWeight(row[affinity], "affinity_score"),
                    ParseWeight(row[processing], "processing_score"));
            }
        }
        throw new InvalidDataException($"weights.csv has no '{wanted}' row.");
    }

    private static double ParseWeight(string text, string column)
    {
        if (!double.TryParse(text, NumberStyles.Float, CultureInfo.InvariantCulture, out double value) || !double.IsFinite(value))
        {
            throw new InvalidDataException($"weights.csv column '{column}' holds '{text}', which is not a finite number.");
        }
        return value;
    }

    #endregion
}
