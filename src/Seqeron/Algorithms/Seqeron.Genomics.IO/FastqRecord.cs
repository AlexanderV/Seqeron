namespace Seqeron.Genomics.IO;

/// <summary>
/// A FASTQ record: title split into identifier and description, the sequence, the quality line verbatim
/// and the decoded Phred scores (one per quality character). The single FASTQ record type of the IO layer,
/// shared by <see cref="FastqParser"/> and <see cref="QualityScoreAnalyzer"/>.
/// </summary>
/// <param name="Id">First whitespace-delimited word of the title line (without '@').</param>
/// <param name="Description">Rest of the title line; empty when there is none.</param>
/// <param name="Sequence">Sequence line.</param>
/// <param name="QualityString">Quality line as written.</param>
/// <param name="QualityScores">Phred scores decoded from <paramref name="QualityString"/>.</param>
public readonly record struct FastqRecord(
    string Id,
    string Description,
    string Sequence,
    string QualityString,
    IReadOnlyList<int> QualityScores)
{
    /// <summary>
    /// Builds a record from its text fields, decoding the scores with the strict canonical decoder
    /// (<see cref="QualityScoreAnalyzer.ParseQualityString"/>).
    /// </summary>
    /// <param name="id">Identifier.</param>
    /// <param name="description">Description; null is stored as empty.</param>
    /// <param name="sequence">Sequence line.</param>
    /// <param name="qualityString">Quality line.</param>
    /// <param name="encoding">Encoding of <paramref name="qualityString"/> (Auto is detected from the string).</param>
    /// <exception cref="ArgumentOutOfRangeException">A quality character is outside the encoding's valid range.</exception>
    public static FastqRecord FromQualityString(
        string id, string? description, string sequence, string qualityString,
        QualityEncoding encoding = QualityEncoding.Phred33)
        => new(id, description ?? "", sequence, qualityString,
            QualityScoreAnalyzer.ParseQualityString(qualityString, encoding));
}
