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

    // blast_stat.c `blosum62_values` (columns: gap existence, gap extension, decline_align, lambda, K, H, alpha, beta, ...);
    // the first row (INT2_MAX gaps) is the ungapped system and is not listed here.
    private static readonly Parameters[] Blosum62Table =
    [
        new(0, 0, 11, 2, 0.297, 0.082, 0.27, 1.1, -10, false),
        new(0, 0, 10, 2, 0.291, 0.075, 0.23, 1.3, -15, false),
        new(0, 0, 9, 2, 0.279, 0.058, 0.19, 1.5, -19, false),
        new(0, 0, 8, 2, 0.264, 0.045, 0.15, 1.8, -26, false),
        new(0, 0, 7, 2, 0.239, 0.027, 0.10, 2.5, -46, false),
        new(0, 0, 6, 2, 0.201, 0.012, 0.061, 3.3, -58, false),
        new(0, 0, 13, 1, 0.292, 0.071, 0.23, 1.2, -11, false),
        new(0, 0, 12, 1, 0.283, 0.059, 0.19, 1.5, -19, false),
        new(0, 0, 11, 1, 0.267, 0.041, 0.14, 1.9, -30, false),
        new(0, 0, 10, 1, 0.243, 0.024, 0.10, 2.5, -44, false),
        new(0, 0, 9, 1, 0.206, 0.010, 0.052, 4.0, -87, false),
    ];

    /// <summary>Ungapped BLOSUM62 system (first row of <c>blosum62_values</c>): λ 0.3176, K 0.134, H 0.4012, α 0.7916, β −3.2.</summary>
    public static readonly Parameters Blosum62Ungapped = new(0, 0, int.MaxValue, int.MaxValue, 0.3176, 0.134, 0.4012, 0.7916, -3.2, false);

    /// <summary>
    /// Looks up the NCBI gapped Karlin-Altschul parameters of the BLOSUM62 protein scoring system
    /// (blast_stat.c <c>blosum62_values</c>); <c>Reward</c>/<c>Penalty</c> are 0 (matrix scoring).
    /// BLAST+ default 11/1: λ 0.267, K 0.041, H 0.14, α 1.9, β −30.
    /// </summary>
    /// <param name="gapOpen">Gap existence cost (positive, BLAST sign).</param>
    /// <param name="gapExtend">Gap extension cost per gap position (positive).</param>
    /// <exception cref="ArgumentException">The gap combination is not in the NCBI BLOSUM62 table.</exception>
    public static Parameters GetBlosum62GappedParameters(int gapOpen = 11, int gapExtend = 1)
    {
        foreach (var row in Blosum62Table)
        {
            if (row.GapOpen == gapOpen && row.GapExtend == gapExtend)
                return row;
        }
        throw new ArgumentException(
            $"No NCBI BLOSUM62 Karlin-Altschul parameters for gap existence {gapOpen}, gap extension {gapExtend}.", nameof(gapOpen));
    }

    // blast_stat.c blosum62_values columns 9 (alpha_v) and 10 (sigma) of the same rows (Spouge finite-size correction).
    private static readonly (int Open, int Extend, double AlphaV, double Sigma)[] Blosum62Fsc =
    [
        (11, 2, 12.6738, 12.7576), (10, 2, 16.474, 16.6026), (9, 2, 22.7519, 22.95), (8, 2, 35.4838, 35.8213),
        (7, 2, 61.2383, 61.886), (6, 2, 140.417, 141.882), (13, 1, 19.5063, 19.8931), (12, 1, 27.8562, 28.4699),
        (11, 1, 42.6028, 43.6362), (10, 1, 83.1787, 85.0656), (9, 1, 210.333, 214.842),
    ];

    /// <summary>
    /// Spouge finite-size-correction parameters of a gapped BLOSUM62 system (<c>Blast_GumbelBlkLoadFromTables</c>):
    /// a = α, b = 2G(α_un − α), α_v, β_v = 2G(α_v,un − α_v), σ, τ = 2G(α_v,un − σ) with G = gap existence + extension
    /// and the ungapped row α_un = 0.7916, α_v,un = 4.96466.
    /// </summary>
    public readonly record struct SpougeParameters(
        double Lambda, double K, double A, double B, double AlphaV, double BetaV, double Sigma, double Tau);

    /// <summary>Looks up <see cref="SpougeParameters"/> of the BLOSUM62 system (e.g. 11/1: a 1.9, b −2·12·1.1084, α_v 42.6028, σ 43.6362).</summary>
    /// <exception cref="ArgumentException">The gap combination is not in the NCBI table.</exception>
    public static SpougeParameters GetBlosum62SpougeParameters(int gapOpen = 11, int gapExtend = 1)
    {
        var p = GetBlosum62GappedParameters(gapOpen, gapExtend);
        foreach (var row in Blosum62Fsc)
        {
            if (row.Open != gapOpen || row.Extend != gapExtend)
                continue;
            const double aUn = 0.7916, alphaVUn = 4.964660;
            double g = gapOpen + gapExtend;
            return new SpougeParameters(p.Lambda, p.K, p.Alpha, 2.0 * g * (aUn - p.Alpha),
                row.AlphaV, 2.0 * g * (alphaVUn - row.AlphaV), row.Sigma, 2.0 * g * (alphaVUn - row.Sigma));
        }
        throw new ArgumentException("No Spouge parameters for this gap combination.", nameof(gapOpen));
    }

    /// <summary>
    /// E-value of a gapped protein alignment as BLAST+ 2.x reports it when Gumbel parameters exist
    /// (<c>BLAST_SpougeStoE</c>, Spouge's finite-size correction: E = area·K·e^(−λy) scaled from the pair
    /// (query length m, subject length n) to the whole database by <c>db_length/n</c>); for translated subjects
    /// <paramref name="databaseLength"/> is the nucleotide total / 3 and n the length of the translated frame.
    /// </summary>
    public static double SpougeEValue(int score, SpougeParameters p, long queryLength, long subjectLength, long databaseLength)
    {
        double dbScale = databaseLength > 0 ? databaseLength / (double)subjectLength : 1.0;
        const double invSqrt2Pi = 0.39894228040143267793994605993438;
        double mLiY = queryLength - (p.A * score + p.B);
        double viY = Math.Max(2.0 * p.AlphaV / p.Lambda, p.AlphaV * score + p.BetaV);
        double sqrtVi = Math.Sqrt(viY);
        double mF = mLiY / sqrtVi;
        double pmF = ErfC(-mF / Math.Sqrt(2.0)) / 2.0;
        double p1 = mLiY * pmF + sqrtVi * invSqrt2Pi * Math.Exp(-0.5 * mF * mF);

        double nLjY = subjectLength - (p.A * score + p.B);
        double vjY = Math.Max(2.0 * p.AlphaV / p.Lambda, p.AlphaV * score + p.BetaV);
        double sqrtVj = Math.Sqrt(vjY);
        double nF = nLjY / sqrtVj;
        double pnF = ErfC(-nF / Math.Sqrt(2.0)) / 2.0;
        double p2 = nLjY * pnF + sqrtVj * invSqrt2Pi * Math.Exp(-0.5 * nF * nF);

        double cY = Math.Max(2.0 * p.Sigma / p.Lambda, p.Sigma * score + p.Tau);
        double area = p1 * p2 + cY * pmF * pnF;
        return area * p.K * Math.Exp(-p.Lambda * score) * dbScale;
    }

    // Complementary error function to double precision: Maclaurin series for |x| <= 2.5, Lentz continued fraction beyond.
    private static double ErfC(double x)
    {
        if (x < 0)
            return 2.0 - ErfC(-x);
        if (x <= 2.5)
        {
            double term = x, sum = x, x2 = x * x;
            for (int n = 1; n < 200; n++)
            {
                term *= -x2 / n;
                double add = term / (2 * n + 1);
                sum += add;
                if (Math.Abs(add) < 1e-18 * Math.Abs(sum))
                    break;
            }
            return 1.0 - 2.0 / Math.Sqrt(Math.PI) * sum;
        }
        // erfc(x) = exp(-x²)/(x·√π) · 1/(1 + 1/(2x²)/(1 + 2/(2x²)/(1 + ...))) via the standard CF
        // erfc(x) = exp(-x²)/√π · 1/(x + (1/2)/(x + 1/(x + (3/2)/(x + 2/(x + ...)))))
        double f = x;
        for (int k = 60; k >= 1; k--)
            f = x + (k / 2.0) / f;
        return Math.Exp(-x * x) / (Math.Sqrt(Math.PI) * f);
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
