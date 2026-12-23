namespace Seqeron.Genomics.IO;

/// <summary>
/// FASTQ quality-score encoding: the ASCII offset added to a Phred score Q = -10 log10 P
/// (Cock et al., 2010, Nucleic Acids Research 38(6):1767-1771). The single encoding type of the IO
/// layer, shared by <see cref="FastqParser"/> and <see cref="QualityScoreAnalyzer"/>.
/// </summary>
public enum QualityEncoding
{
    /// <summary>Phred+33 (Sanger, Illumina 1.8+). ASCII 33-126, Phred score 0-93.</summary>
    Phred33,
    /// <summary>Phred+64 (Illumina 1.3-1.7). ASCII 64-126, Phred score 0-62.</summary>
    Phred64,
    /// <summary>
    /// Detect the offset from the data (<see cref="QualityScoreAnalyzer.DetectEncoding(string)"/> for one
    /// string, <see cref="QualityScoreAnalyzer.DetectEncoding(IEnumerable{string})"/> for a whole file).
    /// Where an encoding is needed to <i>write</i> a quality string, Auto means Phred+33.
    /// </summary>
    Auto,
    /// <summary>
    /// Solexa / Illumina pre-1.3 (<c>fastq-solexa</c>): ASCII offset 64, characters 59-126 holding
    /// <i>Solexa</i> scores -5..62, Q_solexa = -10 log10(p/(1-p)) (Cock et al., 2010). Decoding yields
    /// Phred scores, round(10 log10(10^(Q_solexa/10) + 1)) (Biopython <c>phred_quality_from_solexa</c>);
    /// encoding Phred scores applies the inverse mapping. The raw Solexa scores are available from
    /// <see cref="QualityScoreAnalyzer.ParseSolexaQualityString"/>. Never auto-detected: pass it explicitly.
    /// </summary>
    Solexa64
}
