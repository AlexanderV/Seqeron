using System.Text;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.IO;

/// <summary>
/// Provides quality score analysis for sequencing data (FASTQ format).
/// Supports Phred+33 (Sanger/Illumina 1.8+), Phred+64 (Illumina 1.3-1.7) and Solexa+64
/// (Illumina pre-1.3) encodings.
/// </summary>
public static class QualityScoreAnalyzer
{
    /// <summary>
    /// Confidence of a file-level <see cref="DetectEncoding(IEnumerable{string})"/> result.
    /// </summary>
    public enum EncodingConfidence
    {
        /// <summary>
        /// Proven from the data: at least one quality character is below ASCII 64, which is outside the
        /// Phred+64 range (ASCII 64-126), so of the two Phred encodings it can only be Phred+33 (Cock et al., 2010).
        /// </summary>
        Definitive,

        /// <summary>
        /// Inferred heuristically: no character below ASCII 64, and at least one character above ASCII 74
        /// (Phred 41, the Illumina 1.8+ Phred+33 ceiling), which is implausible under Phred+33, so the
        /// encoding is taken to be Phred+64. Phred+64 can never be <i>proven</i>, only inferred, because
        /// every Phred+64 quality string is also a syntactically valid Phred+33 string.
        /// </summary>
        Inferred,

        /// <summary>
        /// Undeterminable: every quality character lies in the Phred+33/Phred+64 overlap range
        /// (ASCII 64-74). The encoding is genuinely ambiguous and the result defaults to Phred+33.
        /// </summary>
        Ambiguous
    }

    /// <summary>
    /// Quality statistics for a sequence or dataset.
    /// </summary>
    public readonly record struct QualityStatistics(
        double MeanQuality,
        double MedianQuality,
        int MinQuality,
        int MaxQuality,
        double StandardDeviation,
        int TotalBases,
        int BasesAboveQ20,
        int BasesAboveQ30,
        double PercentAboveQ20,
        double PercentAboveQ30,
        IReadOnlyList<double> PerPositionMeanQuality);

    /// <summary>
    /// Trimming result with statistics.
    /// </summary>
    public readonly record struct TrimResult(
        string Sequence,
        string QualityString,
        int TrimmedFromStart,
        int TrimmedFromEnd,
        int OriginalLength,
        int FinalLength);

    /// <summary>
    /// Quality distribution of one read position, with the statistics of FastQC's "Per base sequence quality"
    /// module (mean, median, quartiles, 10th and 90th percentiles of the Phred scores).
    /// </summary>
    public readonly record struct PositionQualityDistribution(
        int Position,
        int Count,
        double Mean,
        int Median,
        int LowerQuartile,
        int UpperQuartile,
        int Percentile10,
        int Percentile90);

    /// <summary>
    /// Result of file-level quality-encoding detection: the chosen <see cref="QualityEncoding"/>, how
    /// firmly it is established, and the ASCII span and character count the decision was based on.
    /// </summary>
    public readonly record struct EncodingDetectionResult(
        QualityEncoding Encoding,
        EncodingConfidence Confidence,
        int MinAscii,
        int MaxAscii,
        long CharactersExamined);

    // FASTQ encoding offsets and valid Phred score ranges per Cock et al. (2010),
    // Nucleic Acids Research 38(6):1767-1771, https://doi.org/10.1093/nar/gkp1137
    // Sanger/Phred+33: ASCII 33-126 -> Phred 0-93 (offset 33).
    // Illumina 1.3+/Phred+64: ASCII 64-126 -> Phred 0-62 (offset 64).
    private const int Phred33Offset = 33;
    private const int Phred64Offset = 64;
    private const int Phred33MaxScore = 93;
    private const int Phred64MaxScore = 62;
    private const int PhredMinScore = 0;

    // Solexa/fastq-solexa: offset 64, Solexa scores -5..62 -> ASCII 59-126 (Cock et al., 2010).
    private const int SolexaOffset = 64;
    private const int SolexaMinScore = -5;
    private const int SolexaMaxScore = 62;

    // Highest quality character plausible under Phred+33: ASCII 74 ('J') = Phred 41, the Illumina 1.8+
    // ceiling (Cock et al., 2010). With no character below ASCII 64, a character ABOVE this indicates
    // Phred+64. Mirrors the single-string DetectEncoding threshold so per-read results are unchanged.
    private const int Phred33PlausibleMaxChar = 74;

    // Q20/Q30 quality thresholds (inclusive). Q30 = 99.9% base-call accuracy (1-in-1000 error)
    // and is the NGS run-quality benchmark; Q20 = 99% (1-in-100). Per Illumina, "Sequencing
    // Quality Scores" (Q = -10 log10 e), and Ewing & Green (1998) Genome Research 8(3):186-194.
    // A base whose Phred score is >= the threshold is counted (inclusive comparison).
    internal const int Q20Threshold = 20;
    internal const int Q30Threshold = 30;
    private const double PercentScale = 100.0;

    private static (int Offset, int MaxScore) GetEncodingParameters(QualityEncoding encoding)
    {
        return encoding switch
        {
            QualityEncoding.Phred64 => (Phred64Offset, Phred64MaxScore),
            QualityEncoding.Solexa64 => (SolexaOffset, SolexaMaxScore),
            _ => (Phred33Offset, Phred33MaxScore)
        };
    }

    /// <summary>
    /// Parses a FASTQ quality string into an array of Phred quality scores using the
    /// specified encoding. Decodes each character as Q = ord(char) - offset, where the
    /// offset is 33 for Phred+33 and 64 for Phred+64.
    /// Per Cock et al. (2010), Phred+33 holds scores 0-93 and Phred+64 holds scores 0-62;
    /// a character that decodes outside the encoding's valid range is rejected as malformed.
    /// </summary>
    /// <param name="qualityString">FASTQ quality line (ASCII-encoded Phred scores).</param>
    /// <param name="encoding">Phred+33 (Sanger/Illumina 1.8+), Phred+64 (Illumina 1.3-1.7) or Solexa+64 (Solexa
    /// scores are converted to rounded Phred scores). Auto is resolved by <see cref="DetectEncoding(string)"/>.</param>
    /// <returns>Array of Phred scores; empty for an empty input.</returns>
    /// <exception cref="ArgumentNullException">Thrown when <paramref name="qualityString"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Thrown when a character decodes to a Phred score outside the encoding's valid range.</exception>
    public static int[] ParseQualityString(string qualityString, QualityEncoding encoding = QualityEncoding.Phred33)
    {
        ArgumentNullException.ThrowIfNull(qualityString);
        if (qualityString.Length == 0)
            return Array.Empty<int>();

        var actualEncoding = encoding == QualityEncoding.Auto
            ? DetectEncoding(qualityString)
            : encoding;
        if (actualEncoding == QualityEncoding.Solexa64)
        {
            var solexa = ParseSolexaQualityString(qualityString);
            for (int i = 0; i < solexa.Length; i++)
                solexa[i] = RoundedPhredFromSolexa(solexa[i]);
            return solexa;
        }

        var (offset, maxScore) = GetEncodingParameters(actualEncoding);

        var scores = new int[qualityString.Length];
        for (int i = 0; i < qualityString.Length; i++)
        {
            int score = qualityString[i] - offset;
            if (score < PhredMinScore || score > maxScore)
                throw new ArgumentOutOfRangeException(
                    nameof(qualityString),
                    $"Character '{qualityString[i]}' (ASCII {(int)qualityString[i]}) at index {i} decodes to Phred score {score}, " +
                    $"outside the valid range [{PhredMinScore}, {maxScore}] for {actualEncoding}.");
            scores[i] = score;
        }

        return scores;
    }

    /// <summary>
    /// Encodes an array of Phred quality scores into a FASTQ quality string using the
    /// specified encoding. Encodes each score as char = chr(Q + offset), where the offset
    /// is 33 for Phred+33 and 64 for Phred+64 (Cock et al., 2010).
    /// </summary>
    /// <param name="scores">Phred quality scores.</param>
    /// <param name="encoding">Phred+33, Phred+64 or Solexa+64 (Phred scores 0-62 are converted to rounded Solexa
    /// scores). Auto is treated as Phred+33 for encoding, the modern default.</param>
    /// <returns>ASCII quality string; empty for an empty input.</returns>
    /// <exception cref="ArgumentNullException">Thrown when <paramref name="scores"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Thrown when a score is outside the encoding's valid range.</exception>
    public static string ToQualityString(IReadOnlyList<int> scores, QualityEncoding encoding = QualityEncoding.Phred33)
    {
        ArgumentNullException.ThrowIfNull(scores);
        if (scores.Count == 0)
            return string.Empty;

        if (encoding == QualityEncoding.Solexa64)
        {
            var solexa = new int[scores.Count];
            for (int i = 0; i < solexa.Length; i++)
            {
                int score = scores[i];
                if (score < PhredMinScore || score > SolexaMaxScore)
                    throw new ArgumentOutOfRangeException(
                        nameof(scores),
                        $"Phred score {score} at index {i} is outside the valid range [{PhredMinScore}, {SolexaMaxScore}] for {encoding}.");
                solexa[i] = (int)Math.Round(PhredToSolexa(score));
            }

            return ToSolexaQualityString(solexa);
        }

        var encodeAs = encoding == QualityEncoding.Phred64 ? QualityEncoding.Phred64 : QualityEncoding.Phred33;
        var (offset, maxScore) = GetEncodingParameters(encodeAs);

        var chars = new char[scores.Count];
        for (int i = 0; i < scores.Count; i++)
        {
            int score = scores[i];
            if (score < PhredMinScore || score > maxScore)
                throw new ArgumentOutOfRangeException(
                    nameof(scores),
                    $"Phred score {score} at index {i} is outside the valid range [{PhredMinScore}, {maxScore}] for {encodeAs}.");
            chars[i] = (char)(score + offset);
        }

        return new string(chars);
    }

    /// <summary>
    /// Converts a FASTQ quality string from one encoding to another. Between the Sanger (Phred+33) and
    /// Illumina 1.3+ (Phred+64) variants the Phred score is invariant, so conversion is a pure re-offset
    /// (Cock et al., 2010). Conversion from or to <see cref="QualityEncoding.Solexa64"/> maps each score through
    /// <see cref="SolexaToPhred"/> / <see cref="PhredToSolexa"/> and rounds (as Biopython <c>SeqIO.convert</c>);
    /// it is lossy for low scores. Solexa to Solexa keeps the Solexa scores unchanged.
    /// </summary>
    /// <param name="qualityString">Source FASTQ quality string.</param>
    /// <param name="fromEncoding">Encoding of the input string.</param>
    /// <param name="toEncoding">Target encoding.</param>
    /// <returns>Quality string re-encoded under <paramref name="toEncoding"/>.</returns>
    /// <exception cref="ArgumentNullException">Thrown when <paramref name="qualityString"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Thrown when a decoded score is invalid for the source encoding, or not representable in the target encoding (e.g. a Phred+33 score &gt; 62 has no Phred+64 representation).</exception>
    public static string ConvertEncoding(string qualityString, QualityEncoding fromEncoding, QualityEncoding toEncoding)
    {
        ArgumentNullException.ThrowIfNull(qualityString);

        if (fromEncoding == QualityEncoding.Solexa64 && toEncoding == QualityEncoding.Solexa64)
        {
            ParseSolexaQualityString(qualityString); // validate; the Solexa scores must not round-trip through Phred
            return qualityString;
        }

        var scores = ParseQualityString(qualityString, fromEncoding);
        return ToQualityString(scores, toEncoding);
    }

    /// <summary>
    /// Converts a Solexa score, -10 log10(p/(1-p)), to a Phred score, -10 log10 p:
    /// Q_phred = 10 log10(10^(Q_solexa/10) + 1) (Cock et al., 2010; Biopython <c>phred_quality_from_solexa</c>).
    /// Not rounded.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="solexaScore"/> is NaN.</exception>
    public static double SolexaToPhred(double solexaScore)
    {
        if (double.IsNaN(solexaScore))
            throw new ArgumentOutOfRangeException(nameof(solexaScore), solexaScore, "Solexa score must be a number.");
        return 10 * Math.Log10(Math.Pow(10, solexaScore / 10.0) + 1);
    }

    /// <summary>
    /// Converts a Phred score to a Solexa score, Q_solexa = max(-5, 10 log10(10^(Q_phred/10) - 1)), with
    /// Q_phred = 0 mapped to -5 (Cock et al., 2010; Biopython <c>solexa_quality_from_phred</c>). Not rounded.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="phredScore"/> is NaN or negative.</exception>
    public static double PhredToSolexa(double phredScore)
    {
        if (double.IsNaN(phredScore) || phredScore < 0)
            throw new ArgumentOutOfRangeException(nameof(phredScore), phredScore, "Phred score must be zero or positive.");
        if (phredScore == 0)
            return SolexaMinScore;
        return Math.Max(SolexaMinScore, 10 * Math.Log10(Math.Pow(10, phredScore / 10.0) - 1));
    }

    private static int RoundedPhredFromSolexa(int solexaScore) => (int)Math.Round(SolexaToPhred(solexaScore));

    /// <summary>
    /// Decodes a <c>fastq-solexa</c> quality string to its raw Solexa scores, Q = ord(c) - 64, range -5..62
    /// (ASCII 59-126; Cock et al., 2010). Use <see cref="ParseQualityString"/> with
    /// <see cref="QualityEncoding.Solexa64"/> for Phred scores.
    /// </summary>
    /// <exception cref="ArgumentNullException">Thrown when <paramref name="qualityString"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A character is outside ASCII 59-126.</exception>
    public static int[] ParseSolexaQualityString(string qualityString)
    {
        ArgumentNullException.ThrowIfNull(qualityString);
        var scores = new int[qualityString.Length];
        for (int i = 0; i < scores.Length; i++)
        {
            int score = qualityString[i] - SolexaOffset;
            if (score < SolexaMinScore || score > SolexaMaxScore)
                throw new ArgumentOutOfRangeException(
                    nameof(qualityString),
                    $"Character '{qualityString[i]}' (ASCII {(int)qualityString[i]}) at index {i} decodes to Solexa score {score}, " +
                    $"outside the valid range [{SolexaMinScore}, {SolexaMaxScore}].");
            scores[i] = score;
        }

        return scores;
    }

    /// <summary>
    /// Encodes raw Solexa scores (-5..62) as a <c>fastq-solexa</c> quality string, char = chr(Q + 64).
    /// </summary>
    /// <exception cref="ArgumentNullException">Thrown when <paramref name="solexaScores"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A score is outside [-5, 62].</exception>
    public static string ToSolexaQualityString(IReadOnlyList<int> solexaScores)
    {
        ArgumentNullException.ThrowIfNull(solexaScores);
        var chars = new char[solexaScores.Count];
        for (int i = 0; i < chars.Length; i++)
        {
            int score = solexaScores[i];
            if (score < SolexaMinScore || score > SolexaMaxScore)
                throw new ArgumentOutOfRangeException(
                    nameof(solexaScores),
                    $"Solexa score {score} at index {i} is outside the valid range [{SolexaMinScore}, {SolexaMaxScore}].");
            chars[i] = (char)(score + SolexaOffset);
        }

        return new string(chars);
    }

    /// <summary>
    /// Converts one quality character to its Phred score, Q = ord(c) - offset (Cock et al., 2010);
    /// for Solexa+64 the Solexa score ord(c) - 64 is converted to a rounded Phred score.
    /// Strict: same validity rule as <see cref="ParseQualityString"/>. <see cref="QualityEncoding.Auto"/>
    /// cannot be resolved from a single character and is read as Phred+33.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">The character decodes outside the encoding's valid range.</exception>
    public static int CharToPhred(char qualityChar, QualityEncoding encoding = QualityEncoding.Phred33)
        => ParseQualityString(qualityChar.ToString(), encoding == QualityEncoding.Auto ? QualityEncoding.Phred33 : encoding)[0];

    /// <summary>
    /// Converts a Phred score to its quality character, c = chr(Q + offset). Strict: same validity rule as
    /// <see cref="ToQualityString"/>. Auto is written as Phred+33.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">The score is outside the encoding's valid range.</exception>
    public static char PhredToChar(int phredScore, QualityEncoding encoding = QualityEncoding.Phred33)
        => ToQualityString(new[] { phredScore }, encoding)[0];

    /// <summary>
    /// Converts a quality string to Phred scores. Alias of <see cref="ParseQualityString"/> (strict
    /// canonical decoder): a null or empty string yields no scores, Auto is detected from the string.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">A character decodes outside the encoding's valid range.</exception>
    public static int[] QualityStringToPhred(string qualityString, QualityEncoding encoding = QualityEncoding.Phred33)
        => string.IsNullOrEmpty(qualityString) ? Array.Empty<int>() : ParseQualityString(qualityString, encoding);

    /// <summary>
    /// Converts Phred scores to a quality string. Alias of <see cref="ToQualityString"/> (strict canonical encoder).
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">A score is outside the encoding's valid range.</exception>
    public static string PhredToQualityString(IEnumerable<int> phredScores, QualityEncoding encoding = QualityEncoding.Phred33)
    {
        ArgumentNullException.ThrowIfNull(phredScores);
        return ToQualityString(phredScores as IReadOnlyList<int> ?? phredScores.ToArray(), encoding);
    }

    /// <summary>
    /// Lenient decoding, used only by <see cref="CalculateStatistics(string, QualityEncoding)"/> and its
    /// multi-read overload. This is a named behaviour, not a decoder of valid FASTQ: each character is mapped
    /// by plain offset arithmetic, Q = ord(c) - offset, with NO validity check, so a character outside the
    /// encoding's range yields a negative score or one above the cap (e.g. NUL gives -33). It exists so that
    /// summary statistics of arbitrary text stay total (finite, never throwing); the statistics of such
    /// input describe the arithmetic offsets, not Phred qualities. To validate input use
    /// <see cref="ParseQualityString"/>. A null or empty string yields no scores; Auto is detected from the string.
    /// </summary>
    public static int[] DecodeQualityStringLenient(string qualityString, QualityEncoding encoding = QualityEncoding.Phred33)
    {
        if (string.IsNullOrEmpty(qualityString))
            return Array.Empty<int>();

        var actual = encoding == QualityEncoding.Auto ? DetectEncoding(qualityString) : encoding;
        var (offset, _) = GetEncodingParameters(actual);
        var scores = new int[qualityString.Length];
        for (int i = 0; i < scores.Length; i++)
        {
            scores[i] = qualityString[i] - offset;
            if (actual == QualityEncoding.Solexa64)
                scores[i] = RoundedPhredFromSolexa(scores[i]);
        }

        return scores;
    }

    /// <summary>
    /// Detects the Phred offset from a quality string: a character below ASCII 59 gives Phred+33; no character
    /// below ASCII 64 and one above 74 gives Phred+64; anything else is Phred+33. Solexa+64 is never returned
    /// (pass <see cref="QualityEncoding.Solexa64"/> explicitly).
    /// </summary>
    public static QualityEncoding DetectEncoding(string qualityString)
    {
        if (string.IsNullOrEmpty(qualityString))
            return QualityEncoding.Phred33;

        int minChar = qualityString.Min();
        int maxChar = qualityString.Max();

        // Phred+33: ASCII 33-73 typically (! to I)
        // Phred+64: ASCII 64-104 typically (@ to h)
        if (minChar < 59) // Characters below ';' strongly suggest Phred+33
            return QualityEncoding.Phred33;
        if (minChar >= 64 && maxChar > 74) // High range suggests Phred+64
            return QualityEncoding.Phred64;

        // minChar >= 64 here (and maxChar <= 74): every character is in the Phred+33/Phred+64 overlap
        // range, so the encoding is genuinely ambiguous. Strict mode throws rather than defaulting.
        if (minChar >= 64)
            LimitationPolicy.Enforce("PARSE-FASTQ-001");

        return QualityEncoding.Phred33; // Default to modern format
    }

    /// <summary>
    /// Detects the quality encoding across a whole set of reads (the FASTQ file as a unit), which
    /// disambiguates the case the single-string <see cref="DetectEncoding(string)"/> cannot: a read
    /// confined to the Phred+33/Phred+64 overlap range (ASCII 64-74) is resolved by the rest of the
    /// file. The global minimum and maximum ASCII over every character of every quality string are
    /// scanned in one pass and the Cock et al. (2010) ranges applied:
    /// <list type="bullet">
    /// <item>any character &lt; ASCII 64 ⇒ Phred+33 (<see cref="EncodingConfidence.Definitive"/>; that
    /// character is outside the Phred+64 range);</item>
    /// <item>otherwise a character &gt; ASCII 74 ⇒ Phred+64 (<see cref="EncodingConfidence.Inferred"/>;
    /// above the Phred+33 ceiling with no low character);</item>
    /// <item>otherwise every character lies in the overlap range ⇒ Phred+33 default
    /// (<see cref="EncodingConfidence.Ambiguous"/>).</item>
    /// </list>
    /// Null and empty quality strings are skipped; an input with no characters yields Phred+33 /
    /// <see cref="EncodingConfidence.Ambiguous"/> with <c>CharactersExamined = 0</c>. For a single read
    /// the chosen encoding is identical to <see cref="DetectEncoding(string)"/> — only the file-level
    /// aggregation and the confidence signal are new.
    /// </summary>
    /// <param name="qualityStrings">The quality lines of the reads to consider together.</param>
    /// <returns>The detected encoding with its confidence and the ASCII span examined.</returns>
    /// <exception cref="ArgumentNullException">Thrown when <paramref name="qualityStrings"/> is null.</exception>
    public static EncodingDetectionResult DetectEncoding(IEnumerable<string> qualityStrings)
    {
        ArgumentNullException.ThrowIfNull(qualityStrings);

        int min = int.MaxValue;
        int max = int.MinValue;
        long count = 0;

        foreach (var qualityString in qualityStrings)
        {
            if (string.IsNullOrEmpty(qualityString))
                continue;
            foreach (char c in qualityString)
            {
                if (c < min) min = c;
                if (c > max) max = c;
                count++;
            }
        }

        if (count == 0)
            return new EncodingDetectionResult(QualityEncoding.Phred33, EncodingConfidence.Ambiguous, 0, 0, 0);

        QualityEncoding encoding;
        EncodingConfidence confidence;
        if (min < Phred64Offset)
        {
            // A character below ASCII 64 cannot occur in Phred+64 (range 64-126) -> proven Phred+33.
            encoding = QualityEncoding.Phred33;
            confidence = EncodingConfidence.Definitive;
        }
        else if (max > Phred33PlausibleMaxChar)
        {
            // No sub-64 character and a character above the Phred+33 ceiling -> inferred Phred+64.
            encoding = QualityEncoding.Phred64;
            confidence = EncodingConfidence.Inferred;
        }
        else
        {
            // Every character is in the overlap range (ASCII 64-74) -> genuinely ambiguous.
            // Strict mode throws rather than handing back a defaulted Phred+33 guess.
            LimitationPolicy.Enforce("PARSE-FASTQ-001");
            encoding = QualityEncoding.Phred33;
            confidence = EncodingConfidence.Ambiguous;
        }

        return new EncodingDetectionResult(encoding, confidence, min, max, count);
    }

    /// <summary>
    /// Converts a Phred score to its error probability, p = 10^(-Q/10).
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="phredScore"/> is negative: Phred scores are
    /// zero or positive (a negative value would give p &gt; 1). A Solexa score is converted with
    /// <see cref="SolexaToPhred"/> first.</exception>
    public static double PhredToErrorProbability(int phredScore)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(phredScore);
        return Math.Pow(10, -phredScore / 10.0);
    }

    /// <summary>
    /// Converts error probability to Phred score: Q = round(-10 log10 p), capped at Q93 (Phred+33 maximum, Cock et al. 2010;
    /// p = 0 gives 93, like Biopython). Delegates to <see cref="FastqParser.ErrorProbabilityToPhred"/>.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">Thrown when the probability is NaN or outside [0, 1].</exception>
    public static int ErrorProbabilityToPhred(double errorProbability)
        => FastqParser.ErrorProbabilityToPhred(errorProbability);

    /// <summary>
    /// Calculates comprehensive quality statistics for a quality string.
    /// </summary>
    public static QualityStatistics CalculateStatistics(
        string qualityString,
        QualityEncoding encoding = QualityEncoding.Phred33)
    {
        if (string.IsNullOrEmpty(qualityString))
        {
            return new QualityStatistics(
                MeanQuality: 0,
                MedianQuality: 0,
                MinQuality: 0,
                MaxQuality: 0,
                StandardDeviation: 0,
                TotalBases: 0,
                BasesAboveQ20: 0,
                BasesAboveQ30: 0,
                PercentAboveQ20: 0,
                PercentAboveQ30: 0,
                PerPositionMeanQuality: Array.Empty<double>());
        }

        var phredScores = DecodeQualityStringLenient(qualityString, encoding);
        return CalculateStatisticsFromPhred(phredScores);
    }

    /// <summary>
    /// Calculates quality statistics over all bases of multiple reads; <c>PerPositionMeanQuality[i]</c> is the
    /// mean score of the reads that are long enough to cover position i. With <see cref="QualityEncoding.Auto"/>
    /// the encoding is detected once over all reads (<see cref="DetectEncoding(IEnumerable{string})"/>).
    /// </summary>
    /// <exception cref="ArgumentNullException">Thrown when <paramref name="qualityStrings"/> is null.</exception>
    public static QualityStatistics CalculateStatistics(
        IEnumerable<string> qualityStrings,
        QualityEncoding encoding = QualityEncoding.Phred33)
    {
        ArgumentNullException.ThrowIfNull(qualityStrings);
        var (reads, actual) = ResolveFileEncoding(qualityStrings, encoding);

        var allScores = new List<int>();
        var byPosition = new List<List<int>>();
        foreach (var qualityString in reads)
        {
            var phred = DecodeQualityStringLenient(qualityString, actual);
            allScores.AddRange(phred);
            AddByPosition(byPosition, phred);
        }

        var perPositionMean = byPosition.Select(scores => scores.Average()).ToList();
        return CalculateStatisticsFromPhred(allScores.ToArray(), perPositionMean);
    }

    /// <summary>
    /// Per-position quality distribution of a set of reads, as FastQC's "Per base sequence quality" module
    /// computes it with <c>--nogroup</c>: the mean of the scores at the position and, for percentile P, the lowest
    /// score whose cumulative count reaches floor(N·P/100) (N reads cover the position; FastQC
    /// <c>QualityCount.getPercentile</c>). FastQC reports percentiles only where N &gt; 100; here they are returned
    /// for every N, with a rank of at least 1 so that they are always observed scores.
    /// With <see cref="QualityEncoding.Auto"/> the encoding is detected once over all reads.
    /// </summary>
    /// <returns>One entry per position (1-based), up to the longest read.</returns>
    /// <exception cref="ArgumentNullException">Thrown when <paramref name="qualityStrings"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A character decodes outside the encoding's valid range.</exception>
    public static IReadOnlyList<PositionQualityDistribution> CalculatePerPositionQualityDistribution(
        IEnumerable<string> qualityStrings,
        QualityEncoding encoding = QualityEncoding.Phred33)
    {
        ArgumentNullException.ThrowIfNull(qualityStrings);
        var (reads, actual) = ResolveFileEncoding(qualityStrings, encoding);

        var byPosition = new List<List<int>>();
        foreach (var qualityString in reads)
            AddByPosition(byPosition, QualityStringToPhred(qualityString, actual));

        var result = new List<PositionQualityDistribution>(byPosition.Count);
        for (int i = 0; i < byPosition.Count; i++)
        {
            var scores = byPosition[i];
            double mean = scores.Average();
            scores.Sort();
            int Percentile(int p) => scores[(int)Math.Max(1L, (long)scores.Count * p / 100) - 1];
            result.Add(new PositionQualityDistribution(
                i + 1, scores.Count, mean,
                Percentile(50), Percentile(25), Percentile(75), Percentile(10), Percentile(90)));
        }

        return result;
    }

    /// <summary>Appends the score at each index i of a read to the i-th position bucket.</summary>
    internal static void AddByPosition(List<List<int>> byPosition, IReadOnlyList<int> scores)
    {
        for (int i = 0; i < scores.Count; i++)
        {
            if (i == byPosition.Count)
                byPosition.Add(new List<int>());
            byPosition[i].Add(scores[i]);
        }
    }

    /// <summary>
    /// For <see cref="QualityEncoding.Auto"/>, buffers the reads and detects one encoding for all of them;
    /// otherwise returns the input unchanged (streamed).
    /// </summary>
    private static (IEnumerable<string> Reads, QualityEncoding Encoding) ResolveFileEncoding(
        IEnumerable<string> qualityStrings,
        QualityEncoding encoding)
    {
        if (encoding != QualityEncoding.Auto)
            return (qualityStrings, encoding);

        var buffered = qualityStrings.ToList();
        return (buffered, DetectEncoding(buffered).Encoding);
    }

    private static QualityStatistics CalculateStatisticsFromPhred(
        int[] phredScores,
        IReadOnlyList<double>? perPositionMean = null)
    {
        if (phredScores.Length == 0)
        {
            return new QualityStatistics(
                MeanQuality: 0, MedianQuality: 0, MinQuality: 0, MaxQuality: 0,
                StandardDeviation: 0, TotalBases: 0, BasesAboveQ20: 0, BasesAboveQ30: 0,
                PercentAboveQ20: 0, PercentAboveQ30: 0,
                PerPositionMeanQuality: Array.Empty<double>());
        }

        var values = Array.ConvertAll(phredScores, q => (double)q);

        int aboveQ20 = CountAtLeast(phredScores, Q20Threshold);
        int aboveQ30 = CountAtLeast(phredScores, Q30Threshold);

        return new QualityStatistics(
            MeanQuality: values.Average(),
            MedianQuality: StatisticsHelper.Median(values),
            MinQuality: phredScores.Min(),
            MaxQuality: phredScores.Max(),
            StandardDeviation: Math.Sqrt(StatisticsHelper.PopulationVariance(values)),
            TotalBases: phredScores.Length,
            BasesAboveQ20: aboveQ20,
            BasesAboveQ30: aboveQ30,
            PercentAboveQ20: PercentScale * aboveQ20 / phredScores.Length,
            PercentAboveQ30: PercentScale * aboveQ30 / phredScores.Length,
            PerPositionMeanQuality: perPositionMean ?? values);
    }

    /// <summary>Number of scores greater than or equal to <paramref name="threshold"/> (inclusive).</summary>
    internal static int CountAtLeast(IReadOnlyList<int> scores, int threshold)
    {
        int count = 0;
        for (int i = 0; i < scores.Count; i++)
        {
            if (scores[i] >= threshold)
                count++;
        }

        return count;
    }

    /// <summary>
    /// Calculates the Q30 percentage: the percentage of bases in the quality string whose
    /// decoded Phred score is greater than or equal to 30 (the NGS run-quality benchmark; a
    /// Q30 base has an estimated 1-in-1000 error, i.e. 99.9% accuracy). The threshold is
    /// inclusive — a base at exactly Q30 is counted. Equivalent to
    /// <see cref="CalculateStatistics(string, QualityEncoding)"/>.<see cref="QualityStatistics.PercentAboveQ30"/>.
    /// </summary>
    /// <param name="qualityString">FASTQ quality line. Null or empty yields 0.</param>
    /// <param name="encoding">Phred+33 (default), Phred+64, or Auto.</param>
    /// <returns>Percentage of bases with Phred score &gt;= 30, in [0, 100]; 0 for empty/null input.</returns>
    public static double CalculateQ30Percentage(
        string qualityString,
        QualityEncoding encoding = QualityEncoding.Phred33)
    {
        if (string.IsNullOrEmpty(qualityString))
            return 0.0;

        var phred = QualityStringToPhred(qualityString, encoding);
        if (phred.Length == 0)
            return 0.0;

        return PercentScale * CountAtLeast(phred, Q30Threshold) / phred.Length;
    }

    /// <summary>
    /// Leading/trailing threshold trim bounds (Trimmomatic LEADING:q + TRAILING:q): skips bases with
    /// quality &lt; <paramref name="minQuality"/> from the 5' end, then from the 3' end. As in Trimmomatic
    /// (<c>getQualityAsInteger(zeroNs: true)</c>) an 'N' base counts as quality 0. Shared by
    /// <see cref="QualityTrim"/> and <see cref="FastqParser.TrimByQuality"/>. Unlike Trimmomatic's
    /// <c>TrailingTrimmer</c> (whose loop stops before index 0) a read whose only passing base is the first
    /// one keeps that base.
    /// </summary>
    /// <param name="sequence">Read bases, at least <paramref name="length"/> long.</param>
    /// <param name="phred">Decoded Phred scores.</param>
    /// <param name="length">Number of leading positions to consider.</param>
    /// <param name="minQuality">Minimum Phred score a retained end base must reach.</param>
    /// <returns>Half-open kept interval [Start, End); <c>Start &gt;= End</c> when every base is trimmed.</returns>
    internal static (int Start, int End) FindQualityTrimBounds(
        string sequence, IReadOnlyList<int> phred, int length, int minQuality)
    {
        int start = 0;
        while (start < length && TrimmingQuality(sequence, phred, start) < minQuality)
            start++;

        int end = length;
        while (end > start && TrimmingQuality(sequence, phred, end - 1) < minQuality)
            end--;

        return (start, end);
    }

    // Trimmomatic FastqRecord.getQualityAsInteger(zeroNs: true): an uncalled base has quality 0.
    private static int TrimmingQuality(string sequence, IReadOnlyList<int> phred, int i)
        => sequence[i] == 'N' ? 0 : phred[i];

    // A FASTQ read has exactly one quality symbol per base (Cock et al., 2010; Biopython rejects other input).
    private static void RequireEqualLengths(string? sequence, string? qualityString)
    {
        int bases = sequence?.Length ?? 0;
        int qualities = qualityString?.Length ?? 0;
        if (bases != qualities)
            throw new ArgumentException(
                $"Sequence and quality string must have the same length ({bases} and {qualities}).",
                nameof(qualityString));
    }

    /// <summary>
    /// Trims low-quality bases from both ends of a read (Trimmomatic LEADING:q + TRAILING:q; 'N' counts as
    /// quality 0). For the BWA/cutadapt running-sum algorithm (<c>cutadapt -q</c>) use
    /// <c>SequenceAssembler.QualityTrimIndex</c> / <c>TrimFastqPhred</c> (Alignment).
    /// </summary>
    /// <exception cref="ArgumentException">Sequence and quality string differ in length.</exception>
    public static TrimResult QualityTrim(
        string sequence,
        string qualityString,
        int minQuality = 20,
        QualityEncoding encoding = QualityEncoding.Phred33)
    {
        RequireEqualLengths(sequence, qualityString);
        if (string.IsNullOrEmpty(sequence))
            return new TrimResult("", "", 0, 0, 0, 0);

        var phred = QualityStringToPhred(qualityString, encoding);
        int len = sequence.Length;

        var (start, end) = FindQualityTrimBounds(sequence, phred, len, minQuality);
        if (start >= end)
            return new TrimResult("", "", len, 0, len, 0);

        return new TrimResult(
            Sequence: sequence[start..end],
            QualityString: qualityString[start..end],
            TrimmedFromStart: start,
            TrimmedFromEnd: len - end,
            OriginalLength: len,
            FinalLength: end - start);
    }

    /// <summary>
    /// Sliding-window quality trimming with the semantics of Trimmomatic <c>SLIDINGWINDOW:windowSize:quality</c>
    /// (<c>SlidingWindowTrimmer</c>): windows are scanned from the 5' end; at the first window whose mean quality
    /// is below <paramref name="minAverageQuality"/> the read is cut just before that window's last base, then
    /// trailing bases below the threshold are removed. A read shorter than the window, or whose first window
    /// already fails, is dropped (empty result). As in Trimmomatic an 'N' base counts as quality 0.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="windowSize"/> is less than 1.</exception>
    /// <exception cref="ArgumentException">Sequence and quality string differ in length.</exception>
    public static TrimResult SlidingWindowTrim(
        string sequence,
        string qualityString,
        int windowSize = 4,
        int minAverageQuality = 20,
        QualityEncoding encoding = QualityEncoding.Phred33)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(windowSize, 1);
        RequireEqualLengths(sequence, qualityString);
        if (string.IsNullOrEmpty(sequence))
            return new TrimResult("", "", 0, 0, 0, 0);

        var phred = QualityStringToPhred(qualityString, encoding);
        int len = sequence.Length;
        var dropped = new TrimResult("", "", len, 0, len, 0);
        if (len < windowSize)
            return dropped;

        long required = (long)minAverageQuality * windowSize;
        long total = 0;
        for (int i = 0; i < windowSize; i++)
            total += TrimmingQuality(sequence, phred, i);
        if (total < required)
            return dropped;

        int keep = len;
        for (int i = 0; i < len - windowSize; i++)
        {
            total += TrimmingQuality(sequence, phred, i + windowSize) - TrimmingQuality(sequence, phred, i);
            if (total < required)
            {
                keep = i + windowSize;
                break;
            }
        }

        while (keep > 1 && TrimmingQuality(sequence, phred, keep - 1) < minAverageQuality)
            keep--;

        return new TrimResult(
            Sequence: sequence[..keep],
            QualityString: qualityString[..keep],
            TrimmedFromStart: 0,
            TrimmedFromEnd: len - keep,
            OriginalLength: len,
            FinalLength: keep);
    }

    /// <summary>
    /// Filters reads by length, mean Phred score (inclusive lower bound) and expected errors (inclusive upper
    /// bound, as USEARCH/VSEARCH <c>--fastq_maxee</c>). An empty read has mean quality 0. With
    /// <see cref="QualityEncoding.Auto"/> the reads are buffered and one encoding is detected for all of them.
    /// </summary>
    public static IEnumerable<FastqRecord> FilterReads(
        IEnumerable<FastqRecord> reads,
        int minLength = 0,
        int maxLength = int.MaxValue,
        double minMeanQuality = 0,
        double maxExpectedErrors = double.MaxValue,
        QualityEncoding encoding = QualityEncoding.Phred33)
    {
        if (encoding == QualityEncoding.Auto)
        {
            var buffered = reads.ToList();
            encoding = DetectEncoding(buffered.Select(r => r.QualityString)).Encoding;
            reads = buffered;
        }

        foreach (var read in reads)
        {
            // Length filter
            if (read.Sequence.Length < minLength || read.Sequence.Length > maxLength)
                continue;

            var phred = QualityStringToPhred(read.QualityString, encoding);

            // Mean quality filter
            if (minMeanQuality > 0 && (phred.Length == 0 || phred.Average() < minMeanQuality))
                continue;

            // Expected errors filter
            if (maxExpectedErrors < double.MaxValue && SumErrorProbabilities(phred) > maxExpectedErrors)
                continue;

            yield return read;
        }
    }

    /// <summary>
    /// Calculates the expected number of errors in a read, E = Σ 10^(-Qᵢ/10) (Edgar &amp; Flyvbjerg, 2015).
    /// </summary>
    public static double CalculateExpectedErrors(
        string qualityString,
        QualityEncoding encoding = QualityEncoding.Phred33)
        => SumErrorProbabilities(QualityStringToPhred(qualityString, encoding));

    private static double SumErrorProbabilities(int[] phred) => phred.Sum(p => PhredToErrorProbability(p));

    /// <summary>
    /// Masks bases whose quality is below <paramref name="minQuality"/> with 'N'.
    /// </summary>
    /// <exception cref="ArgumentException">Sequence and quality string differ in length.</exception>
    public static string MaskLowQualityBases(
        string sequence,
        string qualityString,
        int minQuality = 20,
        QualityEncoding encoding = QualityEncoding.Phred33)
    {
        RequireEqualLengths(sequence, qualityString);
        if (string.IsNullOrEmpty(sequence))
            return "";

        var phred = QualityStringToPhred(qualityString, encoding);
        var sb = new StringBuilder(sequence.Length);

        for (int i = 0; i < sequence.Length; i++)
        {
            sb.Append(phred[i] >= minQuality ? sequence[i] : 'N');
        }

        return sb.ToString();
    }

    /// <summary>
    /// Parses FASTQ format text into records with the strict reader of <see cref="FastqParser"/>.
    /// </summary>
    /// <exception cref="FormatException">Thrown (during enumeration) when a record is malformed.</exception>
    public static IEnumerable<FastqRecord> ParseFastq(IEnumerable<string> lines)
    {
        ArgumentNullException.ThrowIfNull(lines);
        return ParseFastqCore(lines);
    }

    private static IEnumerable<FastqRecord> ParseFastqCore(IEnumerable<string> lines)
    {
        // One FASTQ reader: FastqParser (Biopython FastqGeneralIterator semantics, strict). Phred+33 decoding only
        // validates the quality range; the quality string is returned verbatim.
        return FastqParser.Parse(string.Join('\n', lines), QualityEncoding.Phred33);
    }

    /// <summary>
    /// Formats a FastqRecord as FASTQ text lines.
    /// </summary>
    public static IEnumerable<string> ToFastq(FastqRecord record)
    {
        string header = string.IsNullOrEmpty(record.Description)
            ? $"@{record.Id}"
            : $"@{record.Id} {record.Description}";

        yield return header;
        yield return record.Sequence;
        yield return "+";
        yield return record.QualityString;
    }

    /// <summary>
    /// Formats multiple records as FASTQ text.
    /// </summary>
    public static IEnumerable<string> ToFastq(IEnumerable<FastqRecord> records)
    {
        foreach (var record in records)
        {
            foreach (var line in ToFastq(record))
                yield return line;
        }
    }

    /// <summary>
    /// Calculates per-base quality distribution.
    /// </summary>
    public static IReadOnlyDictionary<int, int> GetQualityDistribution(
        string qualityString,
        QualityEncoding encoding = QualityEncoding.Phred33)
    {
        var phred = QualityStringToPhred(qualityString, encoding);
        return phred.GroupBy(q => q).ToDictionary(g => g.Key, g => g.Count());
    }

    /// <summary>
    /// Identifies low-quality regions: the union of all windows of <paramref name="windowSize"/> bases whose mean
    /// quality is at most <paramref name="maxQuality"/> (overlapping and book-ended windows are merged, as
    /// <c>bedtools merge</c>). <c>start</c>/<c>end</c> are 0-based and inclusive; <c>meanQuality</c> is the mean
    /// of the base qualities inside the region. A read shorter than the window yields no region.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="windowSize"/> is less than 1.</exception>
    public static IEnumerable<(int start, int end, double meanQuality)> FindLowQualityRegions(
        string qualityString,
        int windowSize = 10,
        int maxQuality = 15,
        QualityEncoding encoding = QualityEncoding.Phred33)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(windowSize, 1);
        return FindLowQualityRegionsCore(qualityString, windowSize, maxQuality, encoding);
    }

    private static IEnumerable<(int start, int end, double meanQuality)> FindLowQualityRegionsCore(
        string qualityString,
        int windowSize,
        int maxQuality,
        QualityEncoding encoding)
    {
        var phred = QualityStringToPhred(qualityString, encoding);

        if (phred.Length < windowSize)
            yield break;

        long maxSum = (long)maxQuality * windowSize;
        long windowSum = 0;
        for (int i = 0; i < windowSize; i++)
            windowSum += phred[i];

        int regionStart = -1;
        int regionEnd = -1;

        for (int i = 0; i <= phred.Length - windowSize; i++)
        {
            if (i > 0)
                windowSum += phred[i + windowSize - 1] - phred[i - 1];
            if (windowSum > maxSum)
                continue;

            if (regionStart >= 0 && i > regionEnd + 1)
            {
                yield return Region(regionStart, regionEnd);
                regionStart = -1;
            }

            if (regionStart < 0)
                regionStart = i;
            regionEnd = i + windowSize - 1;
        }

        if (regionStart >= 0)
            yield return Region(regionStart, regionEnd);

        (int, int, double) Region(int start, int end)
            => (start, end, new ArraySegment<int>(phred, start, end - start + 1).Average());
    }

    /// <summary>
    /// Consensus quality of aligned columns in which the reads agree on the base: the highest quality of the column, the
    /// rule of FLASH (Magoč &amp; Salzberg 2011; <c>combine_reads.c</c>: "Same base in both reads. Take the higher quality
    /// value"), applied over all strings that reach the column (strings may differ in length). The winning quality
    /// character is kept unchanged, so there is no re-encoding loss. It does not see the bases, so it is wrong for a column
    /// with disagreeing bases; use <see cref="CombineOverlap"/> when the two sequences are known.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">A character is outside the encoding's valid range.</exception>
    public static string CalculateConsensusQuality(
        IReadOnlyList<string> qualityStrings,
        QualityEncoding encoding = QualityEncoding.Phred33)
    {
        if (qualityStrings.Count == 0)
            return "";

        var consensus = new char[qualityStrings.Max(q => q.Length)];
        var (reads, actual) = ResolveFileEncoding(qualityStrings, encoding);
        foreach (var qualityString in reads)
        {
            QualityStringToPhred(qualityString, actual); // validate
            for (int i = 0; i < qualityString.Length; i++)
            {
                if (qualityString[i] > consensus[i])
                    consensus[i] = qualityString[i];
            }
        }

        return new string(consensus);
    }

    /// <summary>
    /// Combines two already aligned, equally long overlap segments (read 2 already reverse-complemented into the
    /// orientation of read 1) column by column with the FLASH rule (<c>combine_reads.c</c> <c>generate_combined_read</c>,
    /// default <c>cap_mismatch_quals = false</c>): equal bases keep the higher quality; different bases take the base of the
    /// higher quality with quality max(2, |q1 − q2|); at equal quality the base of read 2 is taken unless it is <c>N</c>.
    /// Bases are compared case-sensitively, as FLASH does after its own normalisation.
    /// </summary>
    /// <returns>The combined bases and their quality string in <paramref name="encoding"/> (Auto: detected from both strings).</returns>
    /// <exception cref="ArgumentException">The four strings do not have the same length.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A character is outside the encoding's valid range.</exception>
    public static (string Sequence, string Quality) CombineOverlap(
        string sequence1,
        string quality1,
        string sequence2,
        string quality2,
        QualityEncoding encoding = QualityEncoding.Phred33)
    {
        ArgumentNullException.ThrowIfNull(sequence1);
        ArgumentNullException.ThrowIfNull(quality1);
        ArgumentNullException.ThrowIfNull(sequence2);
        ArgumentNullException.ThrowIfNull(quality2);
        if (quality1.Length != sequence1.Length || sequence2.Length != sequence1.Length || quality2.Length != sequence1.Length)
            throw new ArgumentException("Both sequences and both quality strings must have the same length.");

        var (_, actual) = ResolveFileEncoding(new[] { quality1, quality2 }, encoding);
        var phred1 = QualityStringToPhred(quality1, actual);
        var phred2 = QualityStringToPhred(quality2, actual);
        var sequence = new char[sequence1.Length];
        var quality = new char[sequence1.Length];
        for (int i = 0; i < sequence.Length; i++)
        {
            char base1 = sequence1[i], base2 = sequence2[i];
            if (base1 == base2)
            {
                sequence[i] = base1;
                quality[i] = quality1[i] >= quality2[i] ? quality1[i] : quality2[i];
                continue;
            }

            // The quality characters are monotone in the score for every encoding, so they order the scores.
            bool first = quality1[i] > quality2[i] || (quality1[i] == quality2[i] && base2 == 'N');
            sequence[i] = first ? base1 : base2;
            quality[i] = PhredToChar(Math.Max(2, Math.Abs(phred1[i] - phred2[i])), actual);
        }

        return (new string(sequence), new string(quality));
    }
}
