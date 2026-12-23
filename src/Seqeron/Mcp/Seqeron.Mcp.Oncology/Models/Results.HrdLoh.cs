namespace Seqeron.Mcp.Oncology.Tools;

// ================================
// HRD and LOH (ONCO-HRD-001, ONCO-LOH-001)
// ================================

/// <summary>
/// An allele-specific copy-number segment. Mirrors <c>OncologyAnalyzer.AlleleSpecificSegment</c>
/// (scarHRD <c>preprocess.hrd</c>; segments of a chromosome must not overlap).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Chromosome">Chromosome identifier of the segment.</param>
/// <param name="Start">Segment start in base pairs.</param>
/// <param name="End">Segment end in base pairs (length = end - start).</param>
/// <param name="MajorCopyNumber">Copy number of the major allele.</param>
/// <param name="MinorCopyNumber">Copy number of the minor allele.</param>
public record AlleleSpecificSegmentItem(
    string Chromosome,
    long Start,
    long End,
    int MajorCopyNumber,
    int MinorCopyNumber);

/// <summary>
/// The three HRD scar components. Mirrors <c>OncologyAnalyzer.HrdComponents</c> (Telli et al. 2016,
/// Clinical Cancer Research 22(15):3764-3773). Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Loh">HRD-LOH count (Abkevich et al. 2012).</param>
/// <param name="Tai">Telomeric allelic imbalance count (Birkbak et al. 2012).</param>
/// <param name="Lst">Large-scale state transition count (Popova et al. 2012).</param>
public record HrdComponentsItem(int Loh, int Tai, int Lst);

/// <summary>Result of hrd_score. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Score">Unweighted sum LOH + TAI + LST.</param>
public record HrdScoreResult(int Score);

/// <summary>Result of classify_hrd_status. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Status">HRD status name: HrdNegative or HrdHigh.</param>
public record ClassifyHrdStatusResult(string Status);

/// <summary>
/// Result of detect_hrd and of detect_hrd_from_components, which differ only in where the components come
/// from. Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Components">The three scar components behind the score.</param>
/// <param name="Score">Unweighted sum LOH + TAI + LST.</param>
/// <param name="Status">HRD status name: HrdNegative or HrdHigh.</param>
public record DetectHrdResult(HrdComponentsItem Components, int Score, string Status);

/// <summary>
/// A copy-number segment counted as an HRD-LOH region. Mirrors <c>OncologyAnalyzer.LohRegion</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Chromosome">Chromosome of the region.</param>
/// <param name="Start">Region start in base pairs.</param>
/// <param name="End">Region end in base pairs.</param>
/// <param name="Length">Region length in base pairs (end - start).</param>
public record LohRegionItem(string Chromosome, long Start, long End, long Length);

/// <summary>Result of detect_loh. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Regions">The qualifying LOH regions that were counted.</param>
/// <param name="Score">HRD-LOH score: the number of qualifying regions.</param>
public record DetectLohResult(IReadOnlyList<LohRegionItem> Regions, int Score);

/// <summary>Result of hrd_loh_score. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Score">HRD-LOH score: the number of qualifying LOH regions.</param>
public record HrdLohScoreResult(int Score);

/// <summary>Result of loh_fraction. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="LohFraction">Fraction of the chromosome's covered length under LOH, in [0, 1].</param>
public record LohFractionResult(double LohFraction);

/// <summary>Result of hrd_tai_score. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Score">Number of telomeric allelic-imbalance regions.</param>
public record HrdTaiScoreResult(int Score);

/// <summary>Result of hrd_lst_score. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Score">Number of large-scale state transitions.</param>
public record HrdLstScoreResult(int Score);
