using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Oncology;

/// <summary>
/// Neoepitope immunogenicity features (ONCO-IMMUNOGEN-001): differential agretopicity (Duan 2014 DAI, Wells 2020 agretopicity,
/// Luksza 2017 MHC amplitude), foreignness (the TCR-recognition probability R of Luksza 2017 / Wells 2020 from gapless BLOSUM62
/// alignments to known pathogen epitopes), dissimilarity to the self-proteome (Richman 2019), the Luksza anchor rule, the kernel
/// similarity to the wild-type peptide (Bjerregaard 2017, string kernel of Shen 2012) and the published threshold combinations.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <remarks>
/// This unit computes features only: the clone-fitness model of Luksza 2017/2022 belongs to ONCO-NEOFITNESS-001, which reuses
/// <see cref="RecognitionProbability"/>, <see cref="MhcAmplitude"/>, <see cref="BestUngappedAlignment"/> and
/// <see cref="IsAnchorExcluded"/>. The pathogen-epitope set and the self-proteome are caller-supplied, affinities are caller-supplied
/// (the unit predicts no binding) and no immunogenicity probability is produced. Sources: Duan F et al. (2014) J Exp Med 211:2231
/// (https://doi.org/10.1084/jem.20141308); Luksza M et al. (2017) Nature 551:517 (https://doi.org/10.1038/nature24473);
/// Richman LP et al. (2019) Cell Syst 9:375 (https://doi.org/10.1016/j.cels.2019.08.009); Wells DK et al. (2020) Cell 183:818
/// (https://doi.org/10.1016/j.cell.2020.09.015); Bjerregaard AM et al. (2017) Front Immunol 8:1566
/// (https://doi.org/10.3389/fimmu.2017.01566); Shen WJ et al. (2012) arXiv:1205.6031. Reference implementations: NeoPredPipe
/// (<c>NeoAlign.py</c>, <c>NeoClass.py</c>), antigen.garnish 2.3.1. Alignment is the paper's exact gapless best local alignment per
/// subject (not BLAST's seeded heuristic and not a gapped re-alignment); cost is O(|query| x |subject| x min length) per pair, so a
/// full proteome should be pre-filtered by the caller. Thresholds are tied to the predictors of the papers (NetMHC 3.0 / 3.4,
/// NetMHCpan 4.0) and transfer only approximately to other predictors.
/// </remarks>
public static class NeoantigenImmunogenicity
{
    /// <summary>Luksza 2017 / Wells 2020 recognition-model offset a = 26 (BLOSUM62 alignment score at R = 1/2). Research-grade, alpha, not for clinical or diagnostic use.</summary>
    public const double LukszaA = 26.0;

    /// <summary>Recognition-model steepness k = 4.86936 (code default of NeoPredPipe, antigen.garnish and LukszaLab; the paper rounds to 4.87). Research-grade, alpha, not for clinical or diagnostic use.</summary>
    public const double LukszaK = 4.86936;

    /// <summary>Offset a = 32 of the self-proteome dissimilarity (Richman 2019, average alignment score over four datasets; fitted on human data). Research-grade, alpha, not for clinical or diagnostic use.</summary>
    public const double SelfDissimilarityA = 32.0;

    /// <summary>Shortest self-alignment counted for the dissimilarity (Richman 2019: length 6). Research-grade, alpha, not for clinical or diagnostic use.</summary>
    public const int MinSelfAlignmentLength = 6;

    /// <summary>Pseudocount eps/[L] = 0.0003 of the amplitude (Luksza 2017), applied to the wild-type peptide. Research-grade, alpha, not for clinical or diagnostic use.</summary>
    public const double AmplitudePseudocount = 0.0003;

    /// <summary>Hydrophobic residues of the anchor rule, "AILMFWYV" (NeoPredPipe <c>HYDROPHOBIC_RESIDUES</c>; ASSUMPTION A6 of the TestSpec). Research-grade, alpha, not for clinical or diagnostic use.</summary>
    public const string HydrophobicResidues = "AILMFWYV";

    /// <summary>Default kernel exponent beta = 0.11387 (Shen 2012 eq. 10, beta_peptide; Bjerregaard 2017 does not report beta; ASSUMPTION A1). Research-grade, alpha, not for clinical or diagnostic use.</summary>
    public const double ShenPeptideBeta = 0.11387;

    /// <summary>Classical neoantigen (CDN) mutant affinity bound, below 50 nM (Richman 2019). Research-grade, alpha, not for clinical or diagnostic use.</summary>
    public const double ClassicalNeoantigenAffinityNm = 50.0;

    /// <summary>Binder cutoff, below 500 nM (Luksza 2017; Richman 2019 "500 nM for all neoantigens except CDNs"). Research-grade, alpha, not for clinical or diagnostic use.</summary>
    public const double NeoantigenBinderAffinityNm = 500.0;

    /// <summary>Alternatively defined neoantigen (ADN) threshold, DAI above 10 (Richman 2019; Luksza-corrected ratio, ASSUMPTION A4). Research-grade, alpha, not for clinical or diagnostic use.</summary>
    public const double AlternativelyDefinedDai = 10.0;

    /// <summary>"IEDB score" (= R of Luksza) high above 0.9 (Richman 2019). Research-grade, alpha, not for clinical or diagnostic use.</summary>
    public const double IedbHighScore = 0.9;

    /// <summary>Dissimilarity to the self-proteome high above 0.75 (Richman 2019). Research-grade, alpha, not for clinical or diagnostic use.</summary>
    public const double HighDissimilarity = 0.75;

    /// <summary>Wells 2020 (TESLA) recognition: agretopicity below 0.1. Research-grade, alpha, not for clinical or diagnostic use.</summary>
    public const double RecognizedAgretopicityBelow = 0.1;

    /// <summary>Wells 2020 (TESLA) recognition: foreignness above 1e-16. Research-grade, alpha, not for clinical or diagnostic use.</summary>
    public const double RecognizedForeignnessAbove = 1e-16;

    /// <summary>Improved binding (IB): EL%Rank ratio of normal to mutant peptide at least 1.2 (Bjerregaard 2017). Research-grade, alpha, not for clinical or diagnostic use.</summary>
    public const double ImprovedBindingRankRatio = 1.2;

    private const string Canonical = "ACDEFGHIKLMNPQRSTVWY";

    /// <summary>
    /// Best gapless local alignment of two peptides: <see cref="Score"/> (BLOSUM62 sum), <see cref="Length"/> (residues), and the
    /// 0-based start positions in the query and the subject; (0, 0, -1, -1) when no segment scores above zero.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    public readonly record struct UngappedAlignment(int Score, int Length, int QueryStart, int SubjectStart);

    /// <summary>
    /// Immunogenicity features of one mutant / wild-type peptide pair (see <see cref="Evaluate"/>). <c>DissimilarityToSelf</c> is
    /// null when no self sequences were supplied. Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    public readonly record struct NeoepitopeImmunogenicityFeatures(
        string MutantPeptide, string WildTypePeptide,
        double MutantAffinityNm, double WildTypeAffinityNm,
        double Agretopicity, double MhcAmplitude, double DifferentialAgretopicityLog,
        double Foreignness, double? DissimilarityToSelf, double KernelSimilarityToWildType,
        bool AnchorExcluded,
        bool IsClassicalNeoantigen, bool IsAlternativelyDefinedNeoantigen,
        bool IsIedbHigh, bool IsHighDissimilarity, bool IsTeslaRecognized);

    // BLOSUM62-2(x,y) = Q(x,y)/(p(x)p(y)), Shen et al. (2012) arXiv:1205.6031 Table 8 (4 decimals), residue order ARNDCQEGHILKMFPSTWYV.
    private const string ShenOrder = "ARNDCQEGHILKMFPSTWYV";
    private static readonly double[,] ShenBlosum62Squared =
    {
            { 3.9029, 0.6127, 0.5883, 0.5446, 0.868, 0.7568, 0.7413, 1.0569, 0.5694, 0.6325, 0.6019, 0.7754, 0.7232, 0.4649, 0.7541, 1.4721, 0.9844, 0.4165, 0.5426, 0.9365 },
            { 0.6127, 6.6656, 0.8586, 0.5732, 0.3089, 1.4058, 0.9608, 0.45, 0.917, 0.3548, 0.4739, 2.0768, 0.6226, 0.3807, 0.4815, 0.7672, 0.6778, 0.3951, 0.556, 0.4201 },
            { 0.5883, 0.8586, 7.0941, 1.5539, 0.3978, 1.0006, 0.9113, 0.8637, 1.222, 0.3279, 0.31, 0.9398, 0.4745, 0.3543, 0.4999, 1.2315, 0.9842, 0.2778, 0.486, 0.369 },
            { 0.5446, 0.5732, 1.5539, 7.3979, 0.3015, 0.8971, 1.6878, 0.6343, 0.6786, 0.339, 0.2866, 0.7841, 0.3465, 0.299, 0.5987, 0.9135, 0.6948, 0.2321, 0.3457, 0.3365 },
            { 0.868, 0.3089, 0.3978, 0.3015, 19.5766, 0.3658, 0.2859, 0.4204, 0.355, 0.6535, 0.6423, 0.3491, 0.6114, 0.439, 0.3796, 0.7384, 0.7406, 0.45, 0.4342, 0.7558 },
            { 0.7568, 1.4058, 1.0006, 0.8971, 0.3658, 6.2444, 1.9017, 0.5386, 1.168, 0.3829, 0.4773, 1.5543, 0.8643, 0.334, 0.6413, 0.9656, 0.7913, 0.5094, 0.6111, 0.4668 },
            { 0.7413, 0.9608, 0.9113, 1.6878, 0.2859, 1.9017, 5.4695, 0.4813, 0.96, 0.3305, 0.3729, 1.3083, 0.5003, 0.3307, 0.6792, 0.9504, 0.7414, 0.3743, 0.4965, 0.4289 },
            { 1.0569, 0.45, 0.8637, 0.6343, 0.4204, 0.5386, 0.4813, 6.8763, 0.493, 0.275, 0.2845, 0.5889, 0.3955, 0.3406, 0.4774, 0.9036, 0.5793, 0.4217, 0.3487, 0.337 },
            { 0.5694, 0.917, 1.222, 0.6786, 0.355, 1.168, 0.96, 0.493, 13.506, 0.3263, 0.3807, 0.7789, 0.5841, 0.652, 0.4729, 0.7367, 0.5575, 0.4441, 1.7979, 0.3394 },
            { 0.6325, 0.3548, 0.3279, 0.339, 0.6535, 0.3829, 0.3305, 0.275, 0.3263, 3.9979, 1.6944, 0.3964, 1.4777, 0.9458, 0.3847, 0.4432, 0.7798, 0.4089, 0.6304, 2.4175 },
            { 0.6019, 0.4739, 0.31, 0.2866, 0.6423, 0.4773, 0.3729, 0.2845, 0.3807, 1.6944, 3.7966, 0.4283, 1.9943, 1.1546, 0.3711, 0.4289, 0.6603, 0.568, 0.6921, 1.3142 },
            { 0.7754, 2.0768, 0.9398, 0.7841, 0.3491, 1.5543, 1.3083, 0.5889, 0.7789, 0.3964, 0.4283, 4.7643, 0.6253, 0.344, 0.7038, 0.9319, 0.7929, 0.3589, 0.5322, 0.4565 },
            { 0.7232, 0.6226, 0.4745, 0.3465, 0.6114, 0.8643, 0.5003, 0.3955, 0.5841, 1.4777, 1.9943, 0.6253, 6.4815, 1.0044, 0.4239, 0.5986, 0.7938, 0.6103, 0.7084, 1.2689 },
            { 0.4649, 0.3807, 0.3543, 0.299, 0.439, 0.334, 0.3307, 0.3406, 0.652, 0.9458, 1.1546, 0.344, 1.0044, 8.1288, 0.2874, 0.44, 0.4817, 1.3744, 2.7694, 0.7451 },
            { 0.7541, 0.4815, 0.4999, 0.5987, 0.3796, 0.6413, 0.6792, 0.4774, 0.4729, 0.3847, 0.3711, 0.7038, 0.4239, 0.2874, 12.8375, 0.7555, 0.6889, 0.2818, 0.3635, 0.4431 },
            { 1.4721, 0.7672, 1.2315, 0.9135, 0.7384, 0.9656, 0.9504, 0.9036, 0.7367, 0.4432, 0.4289, 0.9319, 0.5986, 0.44, 0.7555, 3.8428, 1.6139, 0.3853, 0.5575, 0.5652 },
            { 0.9844, 0.6778, 0.9842, 0.6948, 0.7406, 0.7913, 0.7414, 0.5793, 0.5575, 0.7798, 0.6603, 0.7929, 0.7938, 0.4817, 0.6889, 1.6139, 4.8321, 0.4309, 0.5732, 0.9809 },
            { 0.4165, 0.3951, 0.2778, 0.2321, 0.45, 0.5094, 0.3743, 0.4217, 0.4441, 0.4089, 0.568, 0.3589, 0.6103, 1.3744, 0.2818, 0.3853, 0.4309, 38.1078, 2.1098, 0.3745 },
            { 0.5426, 0.556, 0.486, 0.3457, 0.4342, 0.6111, 0.4965, 0.3487, 1.7979, 0.6304, 0.6921, 0.5322, 0.7084, 2.7694, 0.3635, 0.5575, 0.5732, 2.1098, 9.8322, 0.658 },
            { 0.9365, 0.4201, 0.369, 0.3365, 0.7558, 0.4668, 0.4289, 0.337, 0.3394, 2.4175, 1.3142, 0.4565, 1.2689, 0.7451, 0.4431, 0.5652, 0.9809, 0.3745, 0.658, 3.6922 },
    };

    private static readonly int[] ShenIndex = BuildShenIndex();

    private static int[] BuildShenIndex()
    {
        var idx = new int[128];
        Array.Fill(idx, -1);
        for (int i = 0; i < ShenOrder.Length; i++) idx[ShenOrder[i]] = i;
        return idx;
    }

    /// <summary>
    /// BLOSUM62 score of two amino acids (20 canonical letters, case-insensitive), the canonical NCBI matrix of
    /// <see cref="ProteinAligner"/>. Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentException">A letter is not one of the 20 canonical amino acids.</exception>
    public static int Blosum62Score(char a, char b)
    {
        char ua = char.ToUpperInvariant(a), ub = char.ToUpperInvariant(b);
        if (Canonical.IndexOf(ua) < 0) throw new ArgumentException($"'{a}' is not one of the 20 canonical amino acids.", nameof(a));
        if (Canonical.IndexOf(ub) < 0) throw new ArgumentException($"'{b}' is not one of the 20 canonical amino acids.", nameof(b));
        return ProteinAligner.Score(ua, ub);
    }

    /// <summary>
    /// Best gapless local alignment of <paramref name="query"/> and <paramref name="subject"/>: the maximum BLOSUM62 sum over every
    /// diagonal segment (the |s,e| of Luksza 2017 / Wells 2020, "gapless"). Ties are broken by the longer segment, then the first
    /// in (query start, subject start) order (ASSUMPTION A2 of the TestSpec). Sequences are upper-cased. O(|query| x |subject| x
    /// min length). Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">A sequence is empty or contains a letter outside the 20 canonical amino acids.</exception>
    public static UngappedAlignment BestUngappedAlignment(string query, string subject)
        => BestUngapped(Normalize(query, nameof(query)), Normalize(subject, nameof(subject)));

    private static UngappedAlignment BestUngapped(string q, string s)
    {
        int bestScore = 0, bestLen = 0, bestQ = -1, bestS = -1;
        for (int qi = 0; qi < q.Length; qi++)
            for (int sj = 0; sj < s.Length; sj++)
            {
                int run = 0, max = Math.Min(q.Length - qi, s.Length - sj);
                for (int l = 1; l <= max; l++)
                {
                    run += ProteinAligner.Score(q[qi + l - 1], s[sj + l - 1]);
                    if (run > bestScore || (run == bestScore && run > 0 && l > bestLen))
                    {
                        bestScore = run; bestLen = l; bestQ = qi; bestS = sj;
                    }
                }
            }
        return new UngappedAlignment(bestScore, bestLen, bestQ, bestS);
    }

    /// <summary>
    /// Recognition probability R = sum_e exp[-k(a - s_e)] / (1 + sum_e exp[-k(a - s_e)]) of Luksza 2017 (Z(k) = 1 + sum), evaluated
    /// by log-sum-exp (no overflow); 0 when no score is supplied (NeoPredPipe <c>getR</c>). Reused by ONCO-NEOFITNESS-001.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="alignmentScores">One best gapless alignment score per epitope.</param>
    /// <param name="a">Offset (default 26).</param>
    /// <param name="k">Steepness (default 4.86936).</param>
    /// <exception cref="ArgumentNullException"><paramref name="alignmentScores"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A score or <paramref name="a"/> is NaN, or <paramref name="k"/> is not positive.</exception>
    public static double RecognitionProbability(IEnumerable<double> alignmentScores, double a = LukszaA, double k = LukszaK)
    {
        ArgumentNullException.ThrowIfNull(alignmentScores);
        ValidateModel(a, k);
        (double logSum, bool any) = LogSumExp(alignmentScores, a, k);
        if (!any) return 0.0;
        return Math.Exp(logSum - Math.Log1P(Math.Exp(logSum)));
    }

    // Returns ln(sum_e exp[-k(a - s_e)]) and whether any score was supplied.
    private static (double LogSum, bool Any) LogSumExp(IEnumerable<double> scores, double a, double k)
    {
        var energies = new List<double>();
        foreach (double s in scores)
        {
            if (double.IsNaN(s)) throw new ArgumentOutOfRangeException(nameof(scores), "Alignment scores must not be NaN.");
            energies.Add(-k * (a - s));
        }
        if (energies.Count == 0) return (double.NegativeInfinity, false);
        double max = energies.Max();
        double sum = 0.0;
        foreach (double e in energies) sum += Math.Exp(e - max);
        return (max + Math.Log(sum), true);
    }

    // exp(-ln Z) with Z = 1 + sum, i.e. 1 - R without cancellation (R close to 1).
    private static double ComplementOfRecognition(IEnumerable<double> scores, double a, double k)
    {
        (double logSum, bool any) = LogSumExp(scores, a, k);
        return any ? 1.0 / (1.0 + Math.Exp(logSum)) : 1.0;
    }

    /// <summary>
    /// Foreignness of a peptide (Wells 2020; the "IEDB score" of Richman 2019): R of Luksza 2017 from the best gapless BLOSUM62
    /// alignment of the peptide to each pathogen epitope (epitopes with no positive alignment contribute nothing).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">A sequence is empty or non-canonical.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="a"/> is NaN or <paramref name="k"/> is not positive.</exception>
    public static double Foreignness(string peptide, IEnumerable<string> pathogenEpitopes, double a = LukszaA, double k = LukszaK)
    {
        ArgumentNullException.ThrowIfNull(pathogenEpitopes);
        ValidateModel(a, k);
        string p = Normalize(peptide, nameof(peptide));
        return RecognitionProbability(PerSubjectScores(p, pathogenEpitopes, 1, nameof(pathogenEpitopes)), a, k);
    }

    /// <summary>
    /// Dissimilarity to the self-proteome (Richman 2019): 1 - R_self with a = 32, R_self from the best gapless alignment to each self
    /// sequence, alignments shorter than <paramref name="minAlignmentLength"/> dropped; 1 (poor alignment) when nothing aligns.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">A sequence is empty or non-canonical.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Invalid <paramref name="a"/>, <paramref name="k"/> or <paramref name="minAlignmentLength"/> below 1.</exception>
    public static double DissimilarityToSelf(string peptide, IEnumerable<string> selfSequences,
        double a = SelfDissimilarityA, double k = LukszaK, int minAlignmentLength = MinSelfAlignmentLength)
    {
        ArgumentNullException.ThrowIfNull(selfSequences);
        ValidateModel(a, k);
        if (minAlignmentLength < 1) throw new ArgumentOutOfRangeException(nameof(minAlignmentLength), "The minimum alignment length must be at least 1.");
        string p = Normalize(peptide, nameof(peptide));
        return ComplementOfRecognition(PerSubjectScores(p, selfSequences, minAlignmentLength, nameof(selfSequences)), a, k);
    }

    private static List<double> PerSubjectScores(string peptide, IEnumerable<string> subjects, int minLength, string paramName)
    {
        var scores = new List<double>();
        foreach (string subject in subjects)
        {
            UngappedAlignment al = BestUngapped(peptide, Normalize(subject, paramName));
            if (al.Score > 0 && al.Length >= minLength) scores.Add(al.Score);
        }
        return scores;
    }

    /// <summary>
    /// Amplitude A = (Kd_wt / Kd_mut) x 1 / (1 + eps Kd_wt) of Luksza 2017 (eps = 0.0003, wild type only); A = Kd_wt / Kd_mut at
    /// eps = 0. Reused by ONCO-NEOFITNESS-001. Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">A Kd is not positive or is NaN, or <paramref name="pseudocount"/> is negative or NaN.</exception>
    public static double MhcAmplitude(double kdMutantNm, double kdWildTypeNm, double pseudocount = AmplitudePseudocount)
    {
        ValidateAffinities(kdMutantNm, kdWildTypeNm);
        if (!(pseudocount >= 0)) throw new ArgumentOutOfRangeException(nameof(pseudocount), "The pseudocount must be non-negative.");
        return kdWildTypeNm / kdMutantNm / (1.0 + pseudocount * kdWildTypeNm);
    }

    /// <summary>
    /// NeoPredPipe form of the amplitude (<c>correctWT</c>, W = 1): A = (1/Kd_mut) x (pru/prb) with prb = 1/(1+Kd_wt) + eps,
    /// pru = Kd_wt/(1+Kd_wt) + eps (Luksza 2017 pseudocount on both states). Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">Invalid Kd or pseudocount, as for <see cref="MhcAmplitude"/>.</exception>
    public static double MhcAmplitudePseudocountExact(double kdMutantNm, double kdWildTypeNm, double pseudocount = AmplitudePseudocount)
    {
        ValidateAffinities(kdMutantNm, kdWildTypeNm);
        if (!(pseudocount >= 0)) throw new ArgumentOutOfRangeException(nameof(pseudocount), "The pseudocount must be non-negative.");
        double prb = 1.0 / (1.0 + kdWildTypeNm) + pseudocount;
        double pru = kdWildTypeNm / (1.0 + kdWildTypeNm) + pseudocount;
        return pru / prb / kdMutantNm;
    }

    /// <summary>
    /// Agretopicity (Wells 2020): mutant binding affinity over wild-type binding affinity (low = the mutant binds much better).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">An affinity is not positive or is NaN.</exception>
    public static double Agretopicity(double ic50MutantNm, double ic50WildTypeNm)
    {
        ValidateAffinities(ic50MutantNm, ic50WildTypeNm);
        return ic50MutantNm / ic50WildTypeNm;
    }

    /// <summary>
    /// Differential agretopicity index of Duan 2014: predictor score of the mutant minus that of the wild type (positive = the
    /// mutant is predicted to bind better; NetMHC 3.0 PWM scores in the paper). Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">A score is NaN.</exception>
    public static double DifferentialAgretopicityIndex(double mutantScore, double wildTypeScore)
    {
        if (double.IsNaN(mutantScore)) throw new ArgumentOutOfRangeException(nameof(mutantScore), "The score must not be NaN.");
        if (double.IsNaN(wildTypeScore)) throw new ArgumentOutOfRangeException(nameof(wildTypeScore), "The score must not be NaN.");
        return mutantScore - wildTypeScore;
    }

    /// <summary>
    /// Binding rank ratio of Bjerregaard 2017: EL%Rank of the normal peptide over EL%Rank of the mutated peptide.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">A rank is not positive or is NaN.</exception>
    public static double BindingRankRatio(double rankWildType, double rankMutant)
    {
        if (!(rankWildType > 0)) throw new ArgumentOutOfRangeException(nameof(rankWildType), "The rank must be positive.");
        if (!(rankMutant > 0)) throw new ArgumentOutOfRangeException(nameof(rankMutant), "The rank must be positive.");
        return rankWildType / rankMutant;
    }

    /// <summary>Improved binding (Bjerregaard 2017): <see cref="BindingRankRatio"/> at least 1.2. Research-grade, alpha, not for clinical or diagnostic use.</summary>
    /// <exception cref="ArgumentOutOfRangeException">A rank is not positive or is NaN.</exception>
    public static bool IsImprovedBinding(double rankWildType, double rankMutant)
        => BindingRankRatio(rankWildType, rankMutant) >= ImprovedBindingRankRatio;

    /// <summary>
    /// Anchor rule of Luksza 2017: a neoantigen whose first mutated position is 2 or 9 (1-based) with a non-hydrophobic wild-type
    /// residue (not in <see cref="HydrophobicResidues"/>) is excluded (NeoPredPipe <c>getWeight</c>; the first mismatch decides,
    /// ASSUMPTION A5). Reused by ONCO-NEOFITNESS-001. Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentNullException">A peptide is null.</exception>
    /// <exception cref="ArgumentException">Empty or non-canonical peptide, different lengths (indels carry no rule) or equal peptides.</exception>
    public static bool IsAnchorExcluded(string wildTypePeptide, string mutantPeptide)
    {
        string wt = Normalize(wildTypePeptide, nameof(wildTypePeptide)), mt = Normalize(mutantPeptide, nameof(mutantPeptide));
        if (wt.Length != mt.Length) throw new ArgumentException("The anchor rule needs peptides of equal length (indels have no position rule).", nameof(mutantPeptide));
        for (int i = 0; i < wt.Length; i++)
        {
            if (wt[i] == mt[i]) continue;
            int position = i + 1;
            return (position == 2 || position == 9) && HydrophobicResidues.IndexOf(wt[i]) < 0;
        }
        throw new ArgumentException("The wild-type and mutant peptides are identical: no mutation.", nameof(mutantPeptide));
    }

    /// <summary>
    /// Correlation-normalised string kernel K^3(f,g) = K3(f,g)/sqrt(K3(f,f) K3(g,g)) of Shen et al. (2012) on BLOSUM62-2 (Table 8)
    /// raised to <paramref name="beta"/>, summing over every k-mer pair of every length k = 1..min(|f|,|g|) with multiplicity;
    /// the "kernel similarity measure" of Bjerregaard 2017 (1 = identical). Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentNullException">A peptide is null.</exception>
    /// <exception cref="ArgumentException">Empty or non-canonical peptide.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="beta"/> is not positive or is NaN.</exception>
    public static double KernelSimilarity(string f, string g, double beta = ShenPeptideBeta)
    {
        string uf = Normalize(f, nameof(f)), ug = Normalize(g, nameof(g));
        if (!(beta > 0) || double.IsInfinity(beta)) throw new ArgumentOutOfRangeException(nameof(beta), "beta must be positive and finite.");
        var k1 = new double[20, 20];
        for (int i = 0; i < 20; i++)
            for (int j = 0; j < 20; j++)
                k1[i, j] = Math.Pow(ShenBlosum62Squared[i, j], beta);
        return KernelSum(uf, ug, k1) / Math.Sqrt(KernelSum(uf, uf, k1) * KernelSum(ug, ug, k1));
    }

    // K3(f,g) = sum_{k>=1} sum_{u in k-mers(f)} sum_{v in k-mers(g)} prod_i K1(u_i,v_i); along a diagonal the products of all runs
    // ending at (i,j) are T(i,j) = K1(f_i,g_j) (1 + T(i-1,j-1)), so K3 = sum of T over all cells (every run length <= min(|f|,|g|)).
    private static double KernelSum(string f, string g, double[,] k1)
    {
        double total = 0.0;
        var previous = new double[g.Length + 1];
        var current = new double[g.Length + 1];
        for (int i = 0; i < f.Length; i++)
        {
            int fi = ShenIndex[f[i]];
            for (int j = 0; j < g.Length; j++)
            {
                double t = k1[fi, ShenIndex[g[j]]] * (1.0 + previous[j]);
                current[j + 1] = t;
                total += t;
            }
            (previous, current) = (current, previous);
        }
        return total;
    }

    /// <summary>
    /// Assembles every feature and threshold flag for one mutant / wild-type pair. Binder-gated flags (<c>IsIedbHigh</c>,
    /// <c>IsAlternativelyDefinedNeoantigen</c>, <c>IsHighDissimilarity</c>) require a mutant affinity below 500 nM (Richman 2019);
    /// CDN = mutant below 50 nM; ADN = amplitude above 10 (ASSUMPTION A4); IEDB high = foreignness above 0.9; high dissimilarity =
    /// above 0.75 (false without self sequences); TESLA recognition (Wells 2020) = agretopicity below 0.1 or foreignness above
    /// 1e-16, not binder-gated. Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentNullException">A required argument is null.</exception>
    /// <exception cref="ArgumentException">Invalid peptides, or identical / different-length peptides (anchor rule input contract).</exception>
    /// <exception cref="ArgumentOutOfRangeException">An affinity is not positive or <paramref name="kernelBeta"/> is invalid.</exception>
    public static NeoepitopeImmunogenicityFeatures Evaluate(string mutantPeptide, string wildTypePeptide,
        double mutantAffinityNm, double wildTypeAffinityNm,
        IReadOnlyCollection<string> pathogenEpitopes, IReadOnlyCollection<string>? selfSequences = null,
        double kernelBeta = ShenPeptideBeta)
    {
        ArgumentNullException.ThrowIfNull(pathogenEpitopes);
        string mt = Normalize(mutantPeptide, nameof(mutantPeptide)), wt = Normalize(wildTypePeptide, nameof(wildTypePeptide));
        ValidateAffinities(mutantAffinityNm, wildTypeAffinityNm);

        double agretopicity = Agretopicity(mutantAffinityNm, wildTypeAffinityNm);
        double amplitude = MhcAmplitude(mutantAffinityNm, wildTypeAffinityNm);
        double foreignness = Foreignness(mt, pathogenEpitopes);
        double? dissimilarity = selfSequences is null ? null : DissimilarityToSelf(mt, selfSequences);
        bool binder = mutantAffinityNm < NeoantigenBinderAffinityNm;

        return new NeoepitopeImmunogenicityFeatures(
            mt, wt, mutantAffinityNm, wildTypeAffinityNm,
            agretopicity, amplitude, Math.Log(wildTypeAffinityNm / mutantAffinityNm),
            foreignness, dissimilarity, KernelSimilarity(mt, wt, kernelBeta),
            IsAnchorExcluded(wt, mt),
            mutantAffinityNm < ClassicalNeoantigenAffinityNm,
            binder && amplitude > AlternativelyDefinedDai,
            binder && foreignness > IedbHighScore,
            binder && dissimilarity.HasValue && dissimilarity.Value > HighDissimilarity,
            agretopicity < RecognizedAgretopicityBelow || foreignness > RecognizedForeignnessAbove);
    }

    private static string Normalize(string? sequence, string paramName)
    {
        ArgumentNullException.ThrowIfNull(sequence, paramName);
        if (sequence.Length == 0) throw new ArgumentException("The sequence must not be empty.", paramName);
        string upper = sequence.ToUpperInvariant();
        foreach (char c in upper)
            if (Canonical.IndexOf(c) < 0)
                throw new ArgumentException($"'{c}' is not one of the 20 canonical amino acids.", paramName);
        return upper;
    }

    private static void ValidateModel(double a, double k)
    {
        if (double.IsNaN(a) || double.IsInfinity(a)) throw new ArgumentOutOfRangeException(nameof(a), "The offset a must be finite.");
        if (!(k > 0) || double.IsInfinity(k)) throw new ArgumentOutOfRangeException(nameof(k), "The steepness k must be positive and finite.");
    }

    private static void ValidateAffinities(double kdMutantNm, double kdWildTypeNm)
    {
        if (!(kdMutantNm > 0) || double.IsInfinity(kdMutantNm)) throw new ArgumentOutOfRangeException(nameof(kdMutantNm), "The mutant affinity must be positive and finite.");
        if (!(kdWildTypeNm > 0) || double.IsInfinity(kdWildTypeNm)) throw new ArgumentOutOfRangeException(nameof(kdWildTypeNm), "The wild-type affinity must be positive and finite.");
    }
}
