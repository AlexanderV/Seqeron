using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// Karlin-Altschul statistics of gapped nucleotide local alignments as NCBI BLAST+ <c>blastn</c> reports
/// them: bit score S' = (λS − ln K) / ln 2 and E-value E = K·m'·n'·e^(−λS) with the effective lengths
/// m' = m − ℓ, n' = n − N·ℓ of BLAST's length adjustment ℓ.
/// </summary>
/// <remarks>
/// <para><b>Sources.</b> Karlin &amp; Altschul 1990 PNAS 87:2264 (E = K·m·n·e^(−λS)); Altschul et al. 1997
/// NAR 25:3389 (gapped parameters, edge-effect length adjustment); the parameter table is the NCBI
/// C++ toolkit <c>src/algo/blast/core/blast_stat.c</c> <c>blastn_values_*</c> (columns gap existence,
/// gap extension, λ, K, H, α, β, θ), and <c>BLAST_ComputeLengthAdjustment</c> / <c>Blast_GetNuclAlphaBeta</c>
/// (same file) are ported verbatim in <see cref="ComputeLengthAdjustment"/>. A gap of length k costs
/// existence + k·extension, i.e. <see cref="ScoringMatrix.GapOpen"/> + k·<see cref="ScoringMatrix.GapExtend"/>
/// with both negated.</para>
/// <para><b>Odd scores.</b> For the 2/−3, 2/−5, 2/−7 and 3/−4 systems NCBI notes the parameters "can only be
/// applied to even scores"; the E-value of an odd raw score is that of the next lower even score
/// (confirmed against BLAST+ 2.12 <c>blastn -task blastn</c>: raw 25 reports the E-value of 24). The bit score
/// uses the raw score.</para>
/// <para><b>Scope.</b> Only scoring systems tabulated by NCBI are supported (no λ/K are solved here);
/// a scoring system outside the table throws <see cref="ArgumentException"/>.
/// The gcd rescaling NCBI applies to e.g. 2/−4 is not applied (such systems are rejected).</para>
/// </remarks>
public static class BlastStatistics
{
    /// <summary>One row of the NCBI blastn parameter table.</summary>
    /// <param name="Reward">Match reward (positive).</param>
    /// <param name="Penalty">Mismatch penalty (negative).</param>
    /// <param name="GapOpen">Gap existence cost (positive, BLAST sign).</param>
    /// <param name="GapExtend">Gap extension cost per gap position (positive, BLAST sign).</param>
    /// <param name="Lambda">Karlin-Altschul λ.</param>
    /// <param name="K">Karlin-Altschul K.</param>
    /// <param name="H">Relative entropy H (nats per aligned pair).</param>
    /// <param name="Alpha">Length-adjustment α.</param>
    /// <param name="Beta">Length-adjustment β.</param>
    /// <param name="RoundDown">True when only even scores may be used (odd raw scores are rounded down).</param>
    public readonly record struct Parameters(
        int Reward, int Penalty, int GapOpen, int GapExtend,
        double Lambda, double K, double H, double Alpha, double Beta, bool RoundDown);

    private static readonly Parameters[] Table =
    [
        new(1, -5, 0, 0, 1.39, 0.747, 1.38, 1.00, 0, false),
        new(1, -5, 3, 3, 1.39, 0.747, 1.38, 1.00, 0, false),
        new(1, -4, 0, 0, 1.383, 0.738, 1.36, 1.02, 0, false),
        new(1, -4, 1, 2, 1.36, 0.67, 1.2, 1.1, 0, false),
        new(1, -4, 0, 2, 1.26, 0.43, 0.90, 1.4, -1, false),
        new(1, -4, 2, 1, 1.35, 0.61, 1.1, 1.2, -1, false),
        new(1, -4, 1, 1, 1.22, 0.35, 0.72, 1.7, -3, false),
        new(2, -7, 0, 0, 0.69, 0.73, 1.34, 0.515, 0, true),
        new(2, -7, 2, 4, 0.68, 0.67, 1.2, 0.55, 0, true),
        new(2, -7, 0, 4, 0.63, 0.43, 0.90, 0.7, -1, true),
        new(2, -7, 4, 2, 0.675, 0.62, 1.1, 0.6, -1, true),
        new(2, -7, 2, 2, 0.61, 0.35, 0.72, 1.7, -3, true),
        new(1, -3, 0, 0, 1.374, 0.711, 1.31, 1.05, 0, false),
        new(1, -3, 2, 2, 1.37, 0.70, 1.2, 1.1, 0, false),
        new(1, -3, 1, 2, 1.35, 0.64, 1.1, 1.2, -1, false),
        new(1, -3, 0, 2, 1.25, 0.42, 0.83, 1.5, -2, false),
        new(1, -3, 2, 1, 1.34, 0.60, 1.1, 1.2, -1, false),
        new(1, -3, 1, 1, 1.21, 0.34, 0.71, 1.7, -2, false),
        new(2, -5, 0, 0, 0.675, 0.65, 1.1, 0.6, -1, true),
        new(2, -5, 2, 4, 0.67, 0.59, 1.1, 0.6, -1, true),
        new(2, -5, 0, 4, 0.62, 0.39, 0.78, 0.8, -2, true),
        new(2, -5, 4, 2, 0.67, 0.61, 1.0, 0.65, -2, true),
        new(2, -5, 2, 2, 0.56, 0.32, 0.59, 0.95, -4, true),
        new(1, -2, 0, 0, 1.28, 0.46, 0.85, 1.5, -2, false),
        new(1, -2, 2, 2, 1.33, 0.62, 1.1, 1.2, 0, false),
        new(1, -2, 1, 2, 1.30, 0.52, 0.93, 1.4, -2, false),
        new(1, -2, 0, 2, 1.19, 0.34, 0.66, 1.8, -3, false),
        new(1, -2, 3, 1, 1.32, 0.57, 1.0, 1.3, -1, false),
        new(1, -2, 2, 1, 1.29, 0.49, 0.92, 1.4, -1, false),
        new(1, -2, 1, 1, 1.14, 0.26, 0.52, 2.2, -5, false),
        new(2, -3, 0, 0, 0.55, 0.21, 0.46, 1.2, -5, true),
        new(2, -3, 4, 4, 0.63, 0.42, 0.84, 0.75, -2, true),
        new(2, -3, 2, 4, 0.615, 0.37, 0.72, 0.85, -3, true),
        new(2, -3, 0, 4, 0.55, 0.21, 0.46, 1.2, -5, true),
        new(2, -3, 3, 3, 0.615, 0.37, 0.68, 0.9, -3, true),
        new(2, -3, 6, 2, 0.63, 0.42, 0.84, 0.75, -2, true),
        new(2, -3, 5, 2, 0.625, 0.41, 0.78, 0.8, -2, true),
        new(2, -3, 4, 2, 0.61, 0.35, 0.68, 0.9, -3, true),
        new(2, -3, 2, 2, 0.515, 0.14, 0.33, 1.55, -9, true),
        new(3, -4, 6, 3, 0.389, 0.25, 0.56, 0.7, -5, true),
        new(3, -4, 5, 3, 0.375, 0.21, 0.47, 0.8, -6, true),
        new(3, -4, 4, 3, 0.351, 0.14, 0.35, 1.0, -9, true),
        new(3, -4, 6, 2, 0.362, 0.16, 0.45, 0.8, -4, true),
        new(3, -4, 5, 2, 0.330, 0.092, 0.28, 1.2, -13, true),
        new(3, -4, 4, 2, 0.281, 0.046, 0.16, 1.8, -23, true),
        new(4, -5, 0, 0, 0.22, 0.061, 0.22, 1.0, -15, false),
        new(4, -5, 6, 5, 0.28, 0.21, 0.47, 0.6, -7, false),
        new(4, -5, 5, 5, 0.27, 0.17, 0.39, 0.7, -9, false),
        new(4, -5, 4, 5, 0.25, 0.10, 0.31, 0.8, -10, false),
        new(4, -5, 3, 5, 0.23, 0.065, 0.25, 0.9, -11, false),
        new(1, -1, 3, 2, 1.09, 0.31, 0.55, 2.0, -2, false),
        new(1, -1, 2, 2, 1.07, 0.27, 0.49, 2.2, -3, false),
        new(1, -1, 1, 2, 1.02, 0.21, 0.36, 2.8, -6, false),
        new(1, -1, 0, 2, 0.80, 0.064, 0.17, 4.8, -16, false),
        new(1, -1, 4, 1, 1.08, 0.28, 0.54, 2.0, -2, false),
        new(1, -1, 3, 1, 1.06, 0.25, 0.46, 2.3, -4, false),
        new(1, -1, 2, 1, 0.99, 0.17, 0.30, 3.3, -10, false),
        new(3, -2, 5, 5, 0.208, 0.030, 0.072, 2.9, -47, false),
        new(5, -4, 10, 6, 0.163, 0.068, 0.16, 1.0, -19, false),
        new(5, -4, 8, 6, 0.146, 0.039, 0.11, 1.3, -29, false),
    ];

    /// <summary>
    /// Looks up the NCBI gapped Karlin-Altschul parameters of a blastn scoring system.
    /// </summary>
    /// <param name="scoring">Scoring (Match = reward, Mismatch = penalty, GapOpen/GapExtend are negative costs).</param>
    /// <exception cref="ArgumentNullException"><paramref name="scoring"/> is null.</exception>
    /// <exception cref="ArgumentException">The reward/penalty/gap combination is not in the NCBI table.</exception>
    public static Parameters GetBlastnGappedParameters(ScoringMatrix scoring)
    {
        ArgumentNullException.ThrowIfNull(scoring);
        foreach (var row in Table)
        {
            if (row.Reward == scoring.Match && row.Penalty == scoring.Mismatch
                && row.GapOpen == -scoring.GapOpen && row.GapExtend == -scoring.GapExtend)
                return row;
        }
        throw new ArgumentException(
            $"No NCBI blastn Karlin-Altschul parameters for reward {scoring.Match}, penalty {scoring.Mismatch}, "
            + $"gap existence {-scoring.GapOpen}, gap extension {-scoring.GapExtend}.", nameof(scoring));
    }

    /// <summary>Bit score (λ·S − ln K) / ln 2 of a raw alignment score (uses the raw, unrounded score).</summary>
    public static double BitScore(double rawScore, Parameters p)
        => (p.Lambda * rawScore - Math.Log(p.K)) / Math.Log(2);

    /// <summary>
    /// BLAST's expected-HSP-length edge correction ℓ: the integer fixed point of
    /// ℓ = (α/λ)·(ln K + ln((m − ℓ)(n − Nℓ))) + β (port of <c>BLAST_ComputeLengthAdjustment</c>).
    /// </summary>
    /// <param name="queryLength">m, query length (≥ 1).</param>
    /// <param name="databaseLength">n, total subject length.</param>
    /// <param name="databaseSequences">N, number of subject sequences.</param>
    public static int ComputeLengthAdjustment(Parameters p, long queryLength, long databaseLength, long databaseSequences)
    {
        double logK = Math.Log(p.K);
        double alphaDLambda = p.Alpha / p.Lambda;
        double m = queryLength, n = databaseLength, N = databaseSequences;

        double c = n * m - Math.Max(m, n) / p.K;
        if (c < 0)
            return 0;
        double mb = m * N + n;
        double ellMax = 2 * c / (mb + Math.Sqrt(mb * mb - 4 * N * c));
        double ellMin = 0, ellNext = 0;
        bool converged = false;
        for (int i = 1; i <= 20; i++)
        {
            double ell = ellNext;
            double ss = (m - ell) * (n - N * ell);
            double ellBar = alphaDLambda * (logK + Math.Log(ss)) + p.Beta;
            if (ellBar >= ell)
            {
                ellMin = ell;
                if (ellBar - ellMin <= 1.0)
                {
                    converged = true;
                    break;
                }
                if (ellMin == ellMax)
                    break;
            }
            else
            {
                ellMax = ell;
            }
            if (ellMin <= ellBar && ellBar <= ellMax)
                ellNext = ellBar;
            else if (i == 1)
                ellNext = ellMax;
            else
                ellNext = (ellMin + ellMax) / 2;
        }

        int result = (int)ellMin;
        if (converged)
        {
            double ell = Math.Ceiling(ellMin);
            if (ell <= ellMax)
            {
                double ss = (m - ell) * (n - N * ell);
                if (alphaDLambda * (logK + Math.Log(ss)) + p.Beta >= ell)
                    result = (int)ell;
            }
        }
        return result;
    }

    /// <summary>
    /// E-value K·m'·n'·e^(−λS) of a raw alignment score against a database of <paramref name="databaseSequences"/>
    /// sequences with <paramref name="databaseLength"/> letters in total, for a query of <paramref name="queryLength"/>
    /// letters (effective lengths as BLAST+: m' = m − ℓ, n' = max(n − N·ℓ, 1)).
    /// </summary>
    public static double EValue(double rawScore, Parameters p, long queryLength, long databaseLength, long databaseSequences)
    {
        if (queryLength < 1)
            throw new ArgumentOutOfRangeException(nameof(queryLength), "Query length must be at least 1.");
        if (databaseLength < 1)
            throw new ArgumentOutOfRangeException(nameof(databaseLength), "Database length must be at least 1.");
        if (databaseSequences < 1)
            throw new ArgumentOutOfRangeException(nameof(databaseSequences), "Database must have at least one sequence.");

        double score = p.RoundDown ? rawScore - rawScore % 2 : rawScore;
        int ell = ComputeLengthAdjustment(p, queryLength, databaseLength, databaseSequences);
        double mEff = queryLength - ell;
        double nEff = Math.Max(databaseLength - databaseSequences * (double)ell, 1);
        return p.K * mEff * nEff * Math.Exp(-p.Lambda * score);
    }
}
