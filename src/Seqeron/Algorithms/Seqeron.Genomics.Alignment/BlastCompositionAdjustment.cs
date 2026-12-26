namespace Seqeron.Genomics.Alignment;

/// <summary>
/// Composition-based score matrix adjustment of NCBI BLAST+ (<c>-comp_based_stats</c>): a port of the C library
/// <c>composition_adjustment.c</c> (<c>Blast_ReadAaComposition</c>, <c>Blast_GetCompositionRange</c>, <c>Blast_CompositionBasedStats</c>,
/// <c>Blast_CompositionMatrixAdj</c>, <c>Blast_AdjustScores</c>, <c>s_ScaleSquareMatrix</c>, <c>s_ScoresStdAlphabet</c>, ...),
/// <c>compo_mode_condition.c</c> (<c>Blast_ChooseMatrixAdjustRule</c>), <c>optimize_target_freq.c</c> (<c>Blast_OptimizeTargetFrequencies</c>)
/// and <c>nlm_linear_algebra.c</c> (Cholesky factor/solve, <c>Nlm_EuclideanNorm</c>, <c>Nlm_StepBound</c>) for every matrix of <see cref="BlastScoringMatrix"/> (BLOSUM45 / 50 / 62 / 80 / 90, PAM30 / 70 / 250: scores, joint probabilities, background and frequency ratios of the NCBI tables, WP114c).
/// All residues use the NCBIstdaa alphabet (28 letters; <see cref="FromLabel"/> converts from <see cref="ProteinAligner.Labels"/>).
/// </summary>
public static class BlastCompositionAdjustment
{
    /// <summary><c>COMPO_LARGEST_ALPHABET</c> = <c>BLASTAA_SIZE</c>.</summary>
    public const int AlphabetSize = 28;

    /// <summary><c>COMPO_NUM_TRUE_AA</c>.</summary>
    public const int TrueAa = 20;

    /// <summary><c>COMPO_SCORE_MIN</c> (INT2_MIN).</summary>
    public const int ScoreMin = -32768;

    /// <summary>NCBIstdaa letters: gap, A, B, C, D, E, F, G, H, I, K, L, M, N, P, Q, R, S, T, V, W, X, Y, Z, U, *, O, J.</summary>
    public const string StdAaLetters = "-ABCDEFGHIKLMNPQRSTVWXYZU*OJ";

    internal const int BChar = 2, CChar = 3, DChar = 4, EChar = 5, IChar = 9, LChar = 11, NChar = 13, QChar = 15;
    internal const int XChar = 21, ZChar = 23, Selenocysteine = 24, StopChar = 25, OChar = 26, JChar = 27;

    private static readonly int[] TrueCharPositions = [1, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 22];

    // NCBIstdaa letter -> index 0..19 of the ARNDCQEGHILKMFPSTWYV order (-1: not a true amino acid)
    private static readonly int[] AlphaConvert =
        [-1, 0, -1, 4, 3, 6, 13, 7, 8, 9, 11, 10, 12, 2, 14, 5, 1, 15, 16, 19, 17, -1, 18, -1, -1, -1, -1, -1];

    internal const double LambdaErrorTolerance = 0.0000001;
    internal const double LambdaFunctionTolerance = 0.00001;
    internal const int LambdaIterationLimit = 100;
    private const double CompoAdjustErrTolerance = 0.00000001;
    private const int CompoAdjustIterationLimit = 2000;
    private const double MaximumXScore = -1.0;
    private const int CompositionMargin = 20;
    private const double LambdaRatioLowerBound = 0.5;

    /// <summary><c>kFixedReBlosum62</c>: the relative entropy of the unconditional matrix adjustment.</summary>
    public const double FixedReBlosum62 = 0.44;

    /// <summary><c>kReMatrixAdjustmentPseudocounts</c>.</summary>
    public const int ReMatrixAdjustmentPseudocounts = 20;

    /// <summary><c>ECompoAdjustModes</c> (tblastn <c>-comp_based_stats</c>).</summary>
    public enum Mode { None = 0, ScaleMatrix = 1, Conditional = 2, Unconditional = 3 }

    /// <summary><c>EMatrixAdjustRule</c>.</summary>
    public enum Rule
    {
        DontAdjust = -1,
        ScaleOldMatrix = 0,
        UnconstrainedRelEntropy = 1,
        RelEntropyOldMatrixNewContext = 2,
        RelEntropyOldMatrixOldContext = 3,
        UserSpecifiedRelEntropy = 4,
    }

    /// <summary>Amino-acid composition (<c>Blast_AminoAcidComposition</c>): relative frequencies per NCBIstdaa letter.</summary>
    public sealed class Composition
    {
        public double[] Prob { get; } = new double[AlphabetSize];
        public int NumTrueAminoAcids { get; set; }
    }

    /// <summary><c>Blast_MatrixInfo</c> of a square matrix: the scaled start matrix, its frequency ratios and the scaled ungapped λ.</summary>
    public sealed class MatrixInfo
    {
        public int[,] StartMatrix { get; } = new int[AlphabetSize, AlphabetSize];
        public double[,] StartFreqRatios { get; } = new double[AlphabetSize, AlphabetSize];
        public double UngappedLambda { get; set; }

        /// <summary>The matrix the adjustment starts from (null = BLOSUM62).</summary>
        public BlastScoringMatrix? Matrix { get; set; }
    }

    /// <summary><c>Blast_CompositionWorkspace</c>: BLOSUM62 joint probabilities and their marginals.</summary>
    public sealed class Workspace
    {
        public double[,] MatB { get; } = new double[TrueAa, TrueAa];
        public double[] FirstStandardFreq { get; } = new double[TrueAa];
        public double[] SecondStandardFreq { get; } = new double[TrueAa];
        public double[,] MatFinal { get; } = new double[TrueAa, TrueAa];

        /// <summary><c>Blast_CompositionWorkspaceInit</c> for BLOSUM62 (<c>Blast_GetJointProbsForMatrix</c>).</summary>
        public Workspace() : this(null) { }

        /// <summary><c>Blast_CompositionWorkspaceInit</c> for any matrix with frequency data (null = BLOSUM62).</summary>
        public Workspace(BlastScoringMatrix? matrix)
        {
            var joint = matrix?.JointProbabilities ?? BlastCompositionData.Blosum62JointProbs;
            for (int i = 0; i < TrueAa; i++)
                for (int j = 0; j < TrueAa; j++)
                {
                    double p = joint[i * TrueAa + j];
                    MatB[i, j] = p;
                    FirstStandardFreq[i] += p;
                    SecondStandardFreq[j] += p;
                }
        }
    }

    /// <summary>NCBIstdaa code of a <see cref="ProteinAligner.Labels"/> letter (unknown letters = X).</summary>
    public static int FromLabel(char c)
    {
        int k = StdAaLetters.IndexOf(SequenceCase.ToUpperAscii(c));
        return k < 0 ? XChar : k;
    }

    /// <summary>The 28 x 28 score matrix of <c>sbp-&gt;matrix</c> in NCBIstdaa order (null = BLOSUM62); the gap character scores are never used.</summary>
    public static int[,] StdAaMatrix(BlastScoringMatrix? matrix)
    {
        var source = (matrix ?? BlastScoringMatrix.Get(null)).ExtendedScores;
        var index = new int[AlphabetSize];
        for (int i = 0; i < AlphabetSize; i++)
        {
            char c = StdAaLetters[i];
            int k = ProteinAligner.Labels.IndexOf(c);
            index[i] = k >= 0 ? k : c switch { 'U' => 24, 'O' => 25, 'J' => 26, _ => -1 };
        }

        var result = new int[AlphabetSize, AlphabetSize];
        for (int i = 0; i < AlphabetSize; i++)
            for (int j = 0; j < AlphabetSize; j++)
                result[i, j] = index[i] < 0 || index[j] < 0 ? -16384 : source[index[i], index[j]];
        return result;
    }

    /// <summary>NCBIstdaa codes of a protein string.</summary>
    public static byte[] Encode(string protein)
    {
        var r = new byte[protein.Length];
        for (int i = 0; i < r.Length; i++) r[i] = (byte)FromLabel(protein[i]);
        return r;
    }

    private static long Nint(double x)
    {
        x += x >= 0.0 ? 0.5 : -0.5;
        return (long)x;
    }

    // ------------------------------------------------------------------ compositions

    /// <summary><c>Blast_ReadAaComposition</c> (selenocysteine is counted as cysteine).</summary>
    public static Composition ReadComposition(ReadOnlySpan<byte> sequence)
    {
        var c = new Composition();
        var prob = c.Prob;
        int n = 0;
        foreach (byte b in sequence)
        {
            if (AlphaConvert[b] >= 0 || b == Selenocysteine)
            {
                prob[b]++;
                n++;
            }
        }
        if (prob[Selenocysteine] > 0.0)
        {
            prob[CChar] += prob[Selenocysteine];
            prob[Selenocysteine] = 0.0;
        }
        c.NumTrueAminoAcids = n;
        if (n > 0)
            for (int i = 0; i < AlphabetSize; i++) prob[i] /= n;
        return c;
    }

    /// <summary><c>Blast_GetCompositionRange</c>: the part of a subject window used for the composition ([left, right)).</summary>
    public static (int Left, int Right) GetCompositionRange(ReadOnlySpan<byte> subject, int length, int start, int finish)
    {
        int left = start;
        int i;
        for (i = left; i > 0; i--)
        {
            if (subject[i - 1] == StopChar)
            {
                if (i + CompositionMargin < left) left = i + CompositionMargin;
                break;
            }
        }
        if (i == 0) left = 0;
        int right = finish;
        for (i = right; i < length; i++)
        {
            if (subject[i] == StopChar)
            {
                if (i - CompositionMargin > right) right = i - CompositionMargin;
                break;
            }
        }
        if (i == length) right = length;
        return (left, right);
    }

    // ------------------------------------------------------------------ statistics helpers

    /// <summary><c>Blast_GetRelativeEntropy</c> (symmetrised Jensen-Shannon distance, square-rooted).</summary>
    public static double GetRelativeEntropy(ReadOnlySpan<double> a, ReadOnlySpan<double> b)
    {
        double value = 0.0;
        for (int i = 0; i < TrueAa; i++)
        {
            double temp = (a[i] + b[i]) / 2;
            if (temp > 0)
            {
                if (a[i] > 0) value += a[i] * Math.Log(a[i] / temp) / 2;
                if (b[i] > 0) value += b[i] * Math.Log(b[i] / temp) / 2;
            }
        }
        if (value < 0) value = 0;
        return Math.Sqrt(value);
    }

    /// <summary><c>Blast_ApplyPseudocounts</c>.</summary>
    public static void ApplyPseudocounts(double[] probs20, int numberOfObservations, double[] background20, int pseudocounts)
    {
        double sum = 0.0;
        for (int i = 0; i < TrueAa; i++) sum += probs20[i];
        if (sum == 0.0) sum = 1.0;
        double dp = pseudocounts;
        double weight = dp / (numberOfObservations + dp);
        for (int i = 0; i < TrueAa; i++)
            probs20[i] = (1.0 - weight) * probs20[i] / sum + weight * background20[i];
    }

    /// <summary><c>Blast_CalcLambdaFullPrecision</c>: λ of a score matrix for the given row and column probabilities (-1 if none).</summary>
    public static double CalcLambdaFullPrecision(double[,] score, int alphsize, double[] rowProb, double[] colProb,
        double lambdaTolerance, double functionTolerance, int maxIterations, out int iterations)
    {
        double f = 4;
        double left = 0, right = 1;
        double x = 0.367879441171;
        bool isNewton = false;
        double maxScore = ScoreMin;
        double avgScore = 0.0;
        for (int i = 0; i < alphsize; i++)
        {
            if (rowProb[i] == 0.0) continue;
            for (int j = 0; j < alphsize; j++)
            {
                if (colProb[j] == 0.0) continue;
                if (maxScore < score[i, j]) maxScore = score[i, j];
                avgScore += rowProb[i] * colProb[j] * score[i, j];
            }
        }
        if (maxScore <= 0.0 || avgScore >= 0)
        {
            iterations = maxIterations;
            return -1.0;
        }
        int k;
        for (k = 0; k < maxIterations; k++)
        {
            double fold = f;
            double lambda = -Math.Log(x);
            bool wasNewton = isNewton;
            double xPowMax = Math.Exp(-maxScore * lambda);
            f = -xPowMax;
            double slope = maxScore * f / x;
            for (int i = 0; i < alphsize; i++)
            {
                if (rowProb[i] == 0.0) continue;
                for (int j = 0; j < alphsize; j++)
                {
                    if (colProb[j] == 0.0) continue;
                    double ff;
                    if (maxScore != score[i, j])
                    {
                        double diff = maxScore - score[i, j];
                        ff = rowProb[i] * colProb[j] * Math.Exp(-lambda * diff);
                        slope += diff * ff / x;
                    }
                    else ff = rowProb[i] * colProb[j];
                    f += ff;
                }
            }
            if (f > 0) left = x;
            else if (f < 0) right = x;
            else break;
            if (right - left <= 2 * left * (1 - right) * lambdaTolerance && Math.Abs(f / xPowMax) <= functionTolerance)
            {
                x = (left + right) / 2;
                break;
            }
            if ((wasNewton && Math.Abs(f) > .9 * Math.Abs(fold)) || slope >= 0)
                x = (left + right) / 2;
            else
            {
                double p = -f / slope;
                double y = x + p;
                if (y <= left || y >= right) x = (left + right) / 2;
                else
                {
                    isNewton = true;
                    x = y;
                    if (Math.Abs(p) <= lambdaTolerance * x * (1 - x) && Math.Abs(f / xPowMax) <= functionTolerance) break;
                }
            }
        }
        iterations = k;
        return k < maxIterations ? -Math.Log(x) : -1.0;
    }

    /// <summary><c>Blast_MatrixEntropy</c>.</summary>
    public static double MatrixEntropy(double[,] matrix, int alphsize, double[] rowProb, double[] colProb, double lambda)
    {
        double entropy = 0.0;
        for (int i = 0; i < alphsize; i++)
            for (int j = 0; j < alphsize; j++)
            {
                double nat = lambda * matrix[i, j];
                entropy += nat * Math.Exp(nat) * rowProb[i] * colProb[j];
            }
        return entropy;
    }

    /// <summary><c>Blast_TargetFreqEntropy</c>.</summary>
    public static double TargetFreqEntropy(double[,] targetFreq)
    {
        var row = new double[TrueAa];
        var col = new double[TrueAa];
        for (int i = 0; i < TrueAa; i++)
            for (int j = 0; j < TrueAa; j++) { row[i] += targetFreq[i, j]; col[j] += targetFreq[i, j]; }
        double entropy = 0.0;
        for (int i = 0; i < TrueAa; i++)
            for (int j = 0; j < TrueAa; j++)
            {
                double freq = targetFreq[i, j];
                entropy += freq * Math.Log(freq / row[i] / col[j]);
            }
        return entropy;
    }

    private static void CalcFreqRatios(double[,] ratios, int alphsize, double[] rowProb, double[] colProb)
    {
        for (int i = 0; i < alphsize; i++)
        {
            if (rowProb[i] > 0)
                for (int j = 0; j < alphsize; j++)
                    if (colProb[j] > 0) ratios[i, j] /= rowProb[i] * colProb[j];
        }
    }

    private static void FreqRatioToScore(double[,] matrix, int rows, int cols, double lambda)
    {
        for (int i = 0; i < rows; i++)
            for (int j = 0; j < cols; j++)
                matrix[i, j] = matrix[i, j] == 0.0 ? ScoreMin : Math.Log(matrix[i, j]) / lambda;
    }

    /// <summary><c>Blast_EntropyOldFreqNewContext</c>: status 0 on success.</summary>
    public static int EntropyOldFreqNewContext(out double entropy, out double lambda, out int iterations, double[,] targetFreq,
        double[] rowProb, double[] colProb)
    {
        entropy = 0;
        var scores = new double[TrueAa, TrueAa];
        var oldRow = new double[TrueAa];
        var oldCol = new double[TrueAa];
        for (int i = 0; i < TrueAa; i++)
            for (int j = 0; j < TrueAa; j++) { oldRow[i] += targetFreq[i, j]; oldCol[j] += targetFreq[i, j]; scores[i, j] = targetFreq[i, j]; }
        CalcFreqRatios(scores, TrueAa, oldRow, oldCol);
        FreqRatioToScore(scores, TrueAa, TrueAa, 1.0);
        lambda = CalcLambdaFullPrecision(scores, TrueAa, rowProb, colProb, LambdaErrorTolerance, LambdaFunctionTolerance,
            LambdaIterationLimit, out iterations);
        if (iterations < LambdaIterationLimit)
        {
            entropy = MatrixEntropy(scores, TrueAa, rowProb, colProb, lambda);
            return 0;
        }
        return 1;
    }

    // ------------------------------------------------------------------ matrix construction

    private static void GatherLetterProbs(double[] output, ReadOnlySpan<double> input)
    {
        for (int c = 0; c < AlphabetSize; c++)
            if (AlphaConvert[c] != -1) output[AlphaConvert[c]] = input[c];
    }

    private static double[] UnpackLetterProbs(ReadOnlySpan<double> probs)
    {
        var std = new double[AlphabetSize];
        for (int c = 0; c < AlphabetSize; c++)
            std[c] = AlphaConvert[c] != -1 ? probs[AlphaConvert[c]] : 0.0;
        return std;
    }

    private static void SetPairAmbigProbsToSum(double[] probs)
    {
        probs[BChar] = probs[DChar] + probs[NChar];
        probs[ZChar] = probs[EChar] + probs[QChar];
        probs[JChar] = probs[IChar] + probs[LChar];
    }

    /// <summary><c>Blast_TrueAaToStdTargetFreqs</c>.</summary>
    public static double[,] TrueAaToStdTargetFreqs(double[,] freq)
    {
        var std = new double[AlphabetSize, AlphabetSize];
        double sum = 0.0;
        for (int a = 0; a < TrueAa; a++)
            for (int b = 0; b < TrueAa; b++) sum += freq[a, b];
        for (int A = 0; A < AlphabetSize; A++)
        {
            if (AlphaConvert[A] < 0)
            {
                for (int B = 0; B < AlphabetSize; B++) std[A, B] = 0.0;
            }
            else
            {
                int a = AlphaConvert[A];
                for (int B = 0; B < AlphabetSize; B++)
                    std[A, B] = AlphaConvert[B] < 0 ? 0.0 : freq[a, AlphaConvert[B]] / sum;
                std[A, BChar] = std[A, DChar] + std[A, NChar];
                std[A, ZChar] = std[A, EChar] + std[A, QChar];
                std[A, JChar] = std[A, IChar] + std[A, LChar];
            }
        }
        for (int B = 0; B < AlphabetSize; B++) std[BChar, B] = std[DChar, B] + std[NChar, B];
        for (int B = 0; B < AlphabetSize; B++) std[ZChar, B] = std[EChar, B] + std[QChar, B];
        for (int B = 0; B < AlphabetSize; B++) std[JChar, B] = std[IChar, B] + std[LChar, B];
        return std;
    }

    private static double CalcAvgScore(double[,] m, int fixedIndex, bool rowFixed, double[] probs)
    {
        double s = 0.0;
        for (int j = 0; j < AlphabetSize; j++)
            if (AlphaConvert[j] >= 0) s += (rowFixed ? m[fixedIndex, j] : m[j, fixedIndex]) * probs[j];
        return s;
    }

    private static double CalcXScore(double[,] m, int fixedIndex, bool rowFixed, double[] probs)
        => Math.Min(CalcAvgScore(m, fixedIndex, rowFixed, probs), MaximumXScore);

    private static void SetXuoScores(double[,] M, double[] rowProbs, double[] colProbs)
    {
        double scoreXX = 0.0;
        for (int i = 0; i < AlphabetSize; i++)
        {
            if (AlphaConvert[i] >= 0)
            {
                double avgIX = CalcAvgScore(M, i, true, colProbs);
                M[i, XChar] = Math.Min(avgIX, MaximumXScore);
                scoreXX += avgIX * rowProbs[i];
                M[XChar, i] = CalcXScore(M, i, false, rowProbs);
            }
        }
        M[XChar, XChar] = Math.Min(scoreXX, MaximumXScore);

        M[BChar, XChar] = CalcXScore(M, BChar, true, colProbs);
        M[XChar, BChar] = CalcXScore(M, BChar, false, rowProbs);
        M[ZChar, XChar] = CalcXScore(M, ZChar, true, colProbs);
        M[XChar, ZChar] = CalcXScore(M, ZChar, false, rowProbs);
        M[JChar, XChar] = CalcXScore(M, JChar, true, colProbs);
        M[XChar, JChar] = CalcXScore(M, JChar, false, rowProbs);

        for (int j = 0; j < AlphabetSize; j++) M[Selenocysteine, j] = M[CChar, j];
        for (int i = 0; i < AlphabetSize; i++) M[i, Selenocysteine] = M[i, CChar];

        for (int j = 0; j < AlphabetSize; j++) M[OChar, j] = M[XChar, j];
        for (int i = 0; i < AlphabetSize; i++) M[i, OChar] = M[i, XChar];
    }

    private static void RoundScoreMatrix(int[,] matrix, double[,] floatMatrix)
    {
        for (int p = 0; p < AlphabetSize; p++)
            for (int c = 0; c < AlphabetSize; c++)
                matrix[p, c] = floatMatrix[p, c] < int.MinValue ? int.MinValue : (int)Nint(floatMatrix[p, c]);
    }

    private static void ScoresStdAlphabet(int[,] matrix, double[,] targetFreq, int[,] startMatrix, double[] rowProb20, double[] colProb20,
        double lambda)
    {
        double[] rowProb = UnpackLetterProbs(rowProb20);
        SetPairAmbigProbsToSum(rowProb);
        double[] colProb = UnpackLetterProbs(colProb20);
        SetPairAmbigProbsToSum(colProb);

        var scores = TrueAaToStdTargetFreqs(targetFreq);
        CalcFreqRatios(scores, AlphabetSize, rowProb, colProb);
        FreqRatioToScore(scores, AlphabetSize, AlphabetSize, lambda);
        SetXuoScores(scores, rowProb, colProb);
        RoundScoreMatrix(matrix, scores);
        for (int i = 0; i < AlphabetSize; i++)
        {
            matrix[i, StopChar] = startMatrix[i, StopChar];
            matrix[StopChar, i] = startMatrix[StopChar, i];
        }
    }

    /// <summary><c>s_ScaleSquareMatrix</c>.</summary>
    private static void ScaleSquareMatrix(int[,] matrix, double[,] freqRatios, int[,] startMatrix, double[] rowProb, double[] colProb, double lambda)
    {
        var scores = (double[,])freqRatios.Clone();
        FreqRatioToScore(scores, AlphabetSize, AlphabetSize, lambda);
        SetXuoScores(scores, rowProb, colProb);
        RoundScoreMatrix(matrix, scores);
        for (int i = 0; i < AlphabetSize; i++)
        {
            matrix[i, StopChar] = startMatrix[i, StopChar];
            matrix[StopChar, i] = startMatrix[StopChar, i];
        }
    }

    /// <summary><c>Blast_Int4MatrixFromFreq</c>: integer scores log(ratio)/λ, rounded.</summary>
    public static void Int4MatrixFromFreq(int[,] matrix, double[,] freq, double lambda)
    {
        var row = new double[1, AlphabetSize];
        for (int i = 0; i < AlphabetSize; i++)
        {
            for (int j = 0; j < AlphabetSize; j++) row[0, j] = freq[i, j];
            FreqRatioToScore(row, 1, AlphabetSize, lambda);
            for (int j = 0; j < AlphabetSize; j++)
                matrix[i, j] = row[0, j] < int.MinValue ? int.MinValue : (int)Nint(row[0, j]);
        }
    }

    /// <summary>
    /// <c>s_MatrixInfoInit</c> (matrix based): BLOSUM62 frequency ratios, λ_ideal / scale factor and the start matrix
    /// <c>Blast_Int4MatrixFromFreq(freqRatios, λ_ideal / scale)</c>.
    /// </summary>
    public static MatrixInfo CreateMatrixInfo(double scaleFactor) => CreateMatrixInfo(scaleFactor, null);

    /// <summary><see cref="CreateMatrixInfo(double)"/> for any matrix with frequency data (null = BLOSUM62).</summary>
    public static MatrixInfo CreateMatrixInfo(double scaleFactor, BlastScoringMatrix? matrix)
    {
        var info = new MatrixInfo { UngappedLambda = IdealUngappedLambda(matrix) / scaleFactor, Matrix = matrix };
        var ratios = matrix?.FrequencyRatios ?? BlastCompositionData.Blosum62FreqRatios;
        for (int i = 0; i < AlphabetSize; i++)
            for (int j = 0; j < AlphabetSize; j++)
                info.StartFreqRatios[i, j] = ratios[i * AlphabetSize + j];
        Int4MatrixFromFreq(info.StartMatrix, info.StartFreqRatios, info.UngappedLambda);
        return info;
    }

    private static readonly Dictionary<string, double> IdealLambdas = new(StringComparer.OrdinalIgnoreCase);

    /// <summary><c>kbp_ideal->Lambda</c>: ungapped BLOSUM62 λ for the Robinson background against itself (<c>Blast_ScoreBlkKbpIdealCalc</c>).</summary>
    public static double IdealUngappedLambda() => IdealUngappedLambda(null);

    /// <summary><see cref="IdealUngappedLambda()"/> of any matrix (null = BLOSUM62).</summary>
    public static double IdealUngappedLambda(BlastScoringMatrix? matrix)
    {
        string key = matrix?.Name ?? BlastScoringMatrix.DefaultName;
        lock (IdealLambdas)
        {
            if (IdealLambdas.TryGetValue(key, out double v)) return v;
        }
        var bg = BlastUngappedKarlin.Background;
        var (lo, hi) = BlastUngappedKarlin.ScoreRange(matrix);
        var sprob = new double[hi - lo + 1];
        for (int a = 0; a < 20; a++)
            for (int b = 0; b < 20; b++)
                sprob[BlastUngappedKarlin.Score(matrix, a, b) - lo] += bg[a] * bg[b];
        double sum = 0;
        int obsMin = int.MinValue, obsMax = int.MinValue;
        for (int s = lo; s <= hi; s++)
            if (sprob[s - lo] > 0) { sum += sprob[s - lo]; obsMax = s; if (obsMin == int.MinValue) obsMin = s; }
        for (int s = obsMin; s <= obsMax; s++) sprob[s - lo] /= sum;
        double lambda = BlastUngappedKarlin.LambdaNR(s => sprob[s - lo], obsMin, obsMax);
        lock (IdealLambdas) IdealLambdas[key] = lambda;
        return lambda;
    }

    // ------------------------------------------------------------------ Blast_CompositionBasedStats (mode 1 / scaled old matrix)

    /// <summary><c>s_CalcLambda</c> = <c>Blast_KarlinLambdaNR</c> on an integer score distribution (-1 on failure).</summary>
    public static double CalcLambda(double[] probs, int minScore, int maxScore, double lambda0)
    {
        int range = maxScore - minScore + 1;
        double avg = 0.0;
        for (int i = 0; i < range; i++) avg += (minScore + i) * probs[i];
        if (avg >= 0.0) return -1.0;
        if (minScore >= 0 || maxScore <= 0) return -1.0;
        int d = -minScore;
        for (int i = 1; i <= maxScore - minScore && d > 1; i++)
            if (probs[i] != 0.0) d = BlastUngappedKarlin.Gcd(d, i);
        return BlastUngappedKarlin.LambdaNR(s => s >= minScore && s <= maxScore ? probs[s - minScore] : 0.0, minScore, maxScore, lambda0);
    }

    /// <summary><c>Blast_CompositionBasedStats</c> (square matrix): rescales the start frequency ratios by the observed λ ratio.</summary>
    public static double CompositionBasedStats(int[,] matrix, MatrixInfo ss, double[] queryProb, double[] resProb, int pValueAdjustment = 0)
    {
        // s_GetMatrixScoreProbs
        int minScore = 0, maxScore = 0;
        for (int irow = 0; irow < AlphabetSize; irow++)
            for (int aa = 0; aa < TrueAa; aa++)
            {
                int v = ss.StartMatrix[irow, TrueCharPositions[aa]];
                if (v < minScore && v > ScoreMin) minScore = v;
                if (v > maxScore) maxScore = v;
            }
        var scoreArray = new double[maxScore - minScore + 1];
        for (int irow = 0; irow < AlphabetSize; irow++)
            for (int aa = 0; aa < TrueAa; aa++)
            {
                int jcol = TrueCharPositions[aa];
                int v = ss.StartMatrix[irow, jcol];
                if (v >= minScore) scoreArray[v - minScore] += queryProb[irow] * resProb[jcol];
            }
        double correctUngappedLambda = CalcLambda(scoreArray, minScore, maxScore, ss.UngappedLambda);
        double ratio = correctUngappedLambda / ss.UngappedLambda;
        if (pValueAdjustment == 0) ratio = Math.Min(1, ratio);
        ratio = Math.Max(ratio, LambdaRatioLowerBound);
        if (ratio > 0)
        {
            double scaledLambda = ss.UngappedLambda / ratio;
            ScaleSquareMatrix(matrix, ss.StartFreqRatios, ss.StartMatrix, queryProb, resProb, scaledLambda);
        }
        return ratio;
    }

    // ------------------------------------------------------------------ Blast_ChooseMatrixAdjustRule (compo_mode_condition.c)

    private const double QueryMatchDistanceThreshold = 0.16, LengthRatioThreshold = 3.0, AngleDegreeThreshold = 70.0, HighPairThreshold = 0.4;
    private const int LengthLowerThreshold = 50;

    private static bool HighPairFrequencies(double[] letterProbs, int length)
    {
        if (length <= LengthLowerThreshold) return false;
        double max = 0, second = 0;
        for (int i = 0; i < TrueAa; i++)
        {
            if (letterProbs[i] > second)
            {
                second = letterProbs[i];
                if (letterProbs[i] > max) { second = max; max = letterProbs[i]; }
            }
        }
        return max + second > HighPairThreshold;
    }

    /// <summary><c>Blast_ChooseMatrixAdjustRule</c> (BLOSUM62).</summary>
    public static Rule ChooseMatrixAdjustRule(int lengthQuery, int lengthMatch, double[] pQuery, double[] pMatch, Mode mode)
        => ChooseMatrixAdjustRule(lengthQuery, lengthMatch, pQuery, pMatch, mode, null);

    /// <summary><see cref="ChooseMatrixAdjustRule(int, int, double[], double[], Mode)"/> with the background frequencies of any matrix (null = BLOSUM62).</summary>
    public static Rule ChooseMatrixAdjustRule(int lengthQuery, int lengthMatch, double[] pQuery, double[] pMatch, Mode mode, BlastScoringMatrix? matrix)
    {
        switch (mode)
        {
            case Mode.None: return Rule.DontAdjust;
            case Mode.ScaleMatrix: return Rule.ScaleOldMatrix;
            case Mode.Unconditional: return Rule.UserSpecifiedRelEntropy;
        }
        var pMatrix = matrix?.Background ?? BlastCompositionData.Blosum62Background;
        double dMq = GetRelativeEntropy(pMatch, pQuery);
        double dMmat = GetRelativeEntropy(pMatch, pMatrix);
        double dQmat = GetRelativeEntropy(pQuery, pMatrix);
        double angle = Math.Acos((dMmat * dMmat + dQmat * dQmat - dMq * dMq) / 2.0 / dMmat / dQmat);
        angle = angle * 180 / 3.1415926543;
        double lq = lengthQuery, lm = lengthMatch;
        double large = Math.Max(lq, lm), small = Math.Min(lq, lm);
        if (HighPairFrequencies(pQuery, lengthQuery) || HighPairFrequencies(pMatch, lengthMatch))
            return Rule.UserSpecifiedRelEntropy;
        if (dMq > QueryMatchDistanceThreshold && large / small > LengthRatioThreshold && angle > AngleDegreeThreshold)
            return Rule.ScaleOldMatrix;
        return Rule.UserSpecifiedRelEntropy;
    }

    // ------------------------------------------------------------------ Blast_CompositionMatrixAdj / Blast_AdjustScores

    /// <summary><c>Blast_CompositionMatrixAdj</c>: returns 0 on success, 1 if the optimisation did not converge, &lt;0 on error.</summary>
    public static int CompositionMatrixAdj(int[,] matrix, Rule rule, int length1, int length2, double[] stdaaRowProbs, double[] stdaaColProbs,
        int pseudocounts, double specifiedRe, Workspace nr, MatrixInfo matrixInfo)
    {
        var rowProbs = new double[TrueAa];
        var colProbs = new double[TrueAa];
        GatherLetterProbs(rowProbs, stdaaRowProbs);
        GatherLetterProbs(colProbs, stdaaColProbs);
        double desiredRe = 0.0;
        switch (rule)
        {
            case Rule.UnconstrainedRelEntropy: desiredRe = 0.0; break;
            case Rule.RelEntropyOldMatrixNewContext:
                {
                    int st = EntropyOldFreqNewContext(out desiredRe, out _, out _, nr.MatB, rowProbs, colProbs);
                    if (st < 0) return st;
                    if (st > 0) desiredRe = 0.0;
                    break;
                }
            case Rule.RelEntropyOldMatrixOldContext: desiredRe = TargetFreqEntropy(nr.MatB); break;
            case Rule.UserSpecifiedRelEntropy: desiredRe = specifiedRe; break;
            default: throw new ArgumentException("Unknown flag for setting relative entropy in composition matrix adjustment", nameof(rule));
        }
        ApplyPseudocounts(rowProbs, length1, nr.FirstStandardFreq, pseudocounts);
        ApplyPseudocounts(colProbs, length2, nr.SecondStandardFreq, pseudocounts);

        int status = OptimizeTargetFrequencies(nr.MatFinal, TrueAa, out _, nr.MatB, rowProbs, colProbs, desiredRe > 0.0, desiredRe,
            CompoAdjustErrTolerance, CompoAdjustIterationLimit);
        if (status != 0) return status;
        ScoresStdAlphabet(matrix, nr.MatFinal, matrixInfo.StartMatrix, rowProbs, colProbs, matrixInfo.UngappedLambda);
        return 0;
    }

    /// <summary>
    /// <c>Blast_AdjustScores</c> without unified p-values (<c>compositionTestIndex</c> 0, as tblastn): chooses the rule and fills
    /// <paramref name="matrix"/>. Returns 0 on success, 1 if either sequence has no standard residue, &lt; 0 on error.
    /// </summary>
    public static int AdjustScores(int[,] matrix, Composition query, int queryLength, Composition subject, int subjectLength,
        MatrixInfo matrixInfo, Mode mode, int rePseudocounts, Workspace nr, out Rule rule, out double lambdaRatio)
    {
        double pValue = -1;
        return AdjustScores(matrix, query, queryLength, subject, subjectLength, matrixInfo, mode, rePseudocounts, nr, false, ref pValue, out rule, out lambdaRatio);
    }

    /// <summary>
    /// <c>Blast_AdjustScores</c> with the unified p-value switch of <c>blastp -comp_based_stats &lt;n&gt;u</c> (<c>compositionTestIndex</c> &gt; 0): the λ of the pair of compositions
    /// under BLOSUM62 gives the composition p-value (<paramref name="compositionPValue"/>, left untouched when either sequence has no standard residue, as the program leaves
    /// <c>pvalueForThisPair</c>), and the λ ratio of the scaling fall-back is no longer capped at 1.
    /// </summary>
    public static int AdjustScores(int[,] matrix, Composition query, int queryLength, Composition subject, int subjectLength,
        MatrixInfo matrixInfo, Mode mode, int rePseudocounts, Workspace nr, bool unifiedP, ref double compositionPValue, out Rule rule, out double lambdaRatio)
    {
        rule = Rule.DontAdjust;
        lambdaRatio = 1.0;
        if (query.NumTrueAminoAcids == 0 || subject.NumTrueAminoAcids == 0) return 1;
        var permutedQuery = new double[TrueAa];
        var permutedMatch = new double[TrueAa];
        if (unifiedP || mode != Mode.ScaleMatrix)
        {
            GatherLetterProbs(permutedQuery, query.Prob);
            GatherLetterProbs(permutedMatch, subject.Prob);
        }
        if (unifiedP)
            compositionPValue = BlastUnifiedPValues.CompositionPValue(BlastUnifiedPValues.PairLambda(permutedQuery, permutedMatch));
        rule = mode == Mode.ScaleMatrix
            ? Rule.ScaleOldMatrix
            : ChooseMatrixAdjustRule(queryLength, subjectLength, permutedQuery, permutedMatch, mode, matrixInfo.Matrix);

        if (rule != Rule.ScaleOldMatrix)
        {
            int status = CompositionMatrixAdj(matrix, rule, query.NumTrueAminoAcids, subject.NumTrueAminoAcids, query.Prob, subject.Prob,
                rePseudocounts, FixedReBlosum62, nr, matrixInfo);
            lambdaRatio = 1.0;
            if (status <= 0) return status;
        }
        rule = Rule.ScaleOldMatrix;
        lambdaRatio = CompositionBasedStats(matrix, matrixInfo, query.Prob, subject.Prob, unifiedP ? 1 : 0);
        return 0;
    }

    /// <summary>
    /// The scaled (x32) composition-adjusted 28 x 28 score matrix tblastn uses for one query/subject pair (no SEG filter, whole sequences):
    /// <c>Blast_AdjustScores</c> with the BLOSUM62 start matrix. Returns null when either sequence has no standard residue.
    /// </summary>
    public static (int[,] Matrix, Rule Rule, double LambdaRatio)? ComputeAdjustedMatrix(string query, string subject, Mode mode, int scaleFactor = 32, BlastScoringMatrix? scoringMatrix = null)
    {
        ArgumentNullException.ThrowIfNull(query);
        ArgumentNullException.ThrowIfNull(subject);
        if (mode == Mode.None) throw new ArgumentOutOfRangeException(nameof(mode), mode, "A composition-adjusted matrix needs mode 1, 2 or 3.");
        var info = CreateMatrixInfo(scaleFactor, scoringMatrix);
        var matrix = new int[AlphabetSize, AlphabetSize];
        var q = ReadComposition(Encode(query));
        var s = ReadComposition(Encode(subject));
        int status = AdjustScores(matrix, q, query.Length, s, subject.Length, info, mode, ReMatrixAdjustmentPseudocounts, new Workspace(scoringMatrix), out var rule, out double ratio);
        return status == 0 ? (matrix, rule, ratio) : null;
    }

    // ------------------------------------------------------------------ optimize_target_freq.c + nlm_linear_algebra.c

    private static double EuclideanNorm(ReadOnlySpan<double> v, int n)
    {
        double sum = 1.0, scale = 0.0;
        for (int i = 0; i < n; i++)
        {
            if (v[i] != 0.0)
            {
                double a = Math.Abs(v[i]);
                if (scale < a) { sum = 1.0 + sum * (scale / a) * (scale / a); scale = a; }
                else sum += (a / scale) * (a / scale);
            }
        }
        return scale * Math.Sqrt(sum);
    }

    private static void AddVectors(double[] y, int n, double alpha, double[] x)
    {
        for (int i = 0; i < n; i++) y[i] += alpha * x[i];
    }

    private static double StepBound(double[] x, int n, double[] step, double max)
    {
        double alpha = max;
        for (int i = 0; i < n; i++)
        {
            double a = -x[i] / step[i];
            if (a >= 0 && a < alpha) alpha = a;
        }
        return alpha;
    }

    private static void FactorLtriangPosDef(double[][] A, int n)
    {
        for (int i = 0; i < n; i++)
        {
            for (int j = 0; j < i; j++)
            {
                double temp = A[i][j];
                for (int k = 0; k < j; k++) temp -= A[i][k] * A[j][k];
                A[i][j] = temp / A[j][j];
            }
            double t = A[i][i];
            for (int k = 0; k < i; k++) t -= A[i][k] * A[i][k];
            A[i][i] = Math.Sqrt(t);
        }
    }

    private static void SolveLtriangPosDef(double[] x, int n, double[][] L)
    {
        for (int i = 0; i < n; i++)
        {
            double temp = x[i];
            for (int j = 0; j < i; j++) temp -= L[i][j] * x[j];
            x[i] = temp / L[i][i];
        }
        for (int j = n - 1; j >= 0; j--)
        {
            x[j] /= L[j][j];
            for (int i = 0; i < j; i++) x[i] -= L[j][i] * x[j];
        }
    }

    private static void ScaledSymmetricProductA(double[][] W, double[] diagonal, int alphsize)
    {
        int m = 2 * alphsize - 1;
        for (int r = 0; r < m; r++)
            for (int c = 0; c <= r; c++) W[r][c] = 0.0;
        for (int i = 0; i < alphsize; i++)
            for (int j = 0; j < alphsize; j++)
            {
                double dd = diagonal[i * alphsize + j];
                W[j][j] += dd;
                if (i > 0)
                {
                    W[i + alphsize - 1][j] += dd;
                    W[i + alphsize - 1][i + alphsize - 1] += dd;
                }
            }
    }

    private static void MultiplyByA(double beta, double[] y, int alphsize, double alpha, double[] x)
    {
        if (beta == 0.0) for (int i = 0; i < 2 * alphsize - 1; i++) y[i] = 0.0;
        else if (beta != 1.0) for (int i = 0; i < 2 * alphsize - 1; i++) y[i] *= beta;
        for (int i = 0; i < alphsize; i++)
            for (int j = 0; j < alphsize; j++) y[j] += alpha * x[i * alphsize + j];
        for (int i = 1; i < alphsize; i++)
            for (int j = 0; j < alphsize; j++) y[i + alphsize - 1] += alpha * x[i * alphsize + j];
    }

    private static void MultiplyByAtranspose(double beta, double[] y, int alphsize, double alpha, double[] x)
    {
        if (beta == 0.0) for (int k = 0; k < alphsize * alphsize; k++) y[k] = 0.0;
        else if (beta != 1.0) for (int k = 0; k < alphsize * alphsize; k++) y[k] *= beta;
        for (int i = 0; i < alphsize; i++)
            for (int j = 0; j < alphsize; j++)
            {
                int k = i * alphsize + j;
                y[k] += alpha * x[j];
                if (i > 0) y[k] += alpha * x[i + alphsize - 1];
            }
    }

    /// <summary>
    /// <c>Blast_OptimizeTargetFrequencies</c>: the target frequencies x (row-major alphsize²) closest to q in relative entropy with the
    /// given marginals (and, when <paramref name="constrainRelEntropy"/>, the given relative entropy), by Newton's method on the
    /// Lagrangian system. Returns 0 if converged, 1 otherwise.
    /// </summary>
    public static int OptimizeTargetFrequencies(double[,] xOut, int alphsize, out int iterations, double[,] qMatrix, double[] rowSums,
        double[] colSums, bool constrainRelEntropy, double relativeEntropy, double tol, int maxits)
    {
        int n = alphsize * alphsize;
        int mA = 2 * alphsize - 1;
        int m = constrainRelEntropy ? mA + 1 : mA;
        var q = new double[n];
        for (int i = 0; i < alphsize; i++)
            for (int j = 0; j < alphsize; j++) q[i * alphsize + j] = qMatrix[i, j];

        var W = new double[2 * alphsize][];
        for (int i = 0; i < W.Length; i++) W[i] = new double[i + 1];
        var dinv = new double[n];
        var gradRe = new double[n];
        var residsX = new double[n];
        var residsZ = new double[mA + 1];
        var z = new double[mA + 1];
        var oldScores = new double[n];
        var workspace = new double[n];
        var grads = new[] { new double[n], new double[n] };
        var values = new double[2];
        var x = new double[n];

        for (int i = 0; i < alphsize; i++)
            for (int j = 0; j < alphsize; j++)
            {
                int k = i * alphsize + j;
                oldScores[k] = Math.Log(q[k] / (rowSums[i] * colSums[j]));
            }
        Array.Copy(q, x, n);
        int its = 0;
        double rnorm = 0;
        bool constrainedNewton = false;
        while (its <= maxits)
        {
            // EvaluateReFunctions
            values[0] = 0.0; values[1] = 0.0;
            for (int k = 0; k < n; k++)
            {
                double temp = Math.Log(x[k] / q[k]);
                values[0] += x[k] * temp;
                grads[0][k] = temp + 1;
                if (constrainRelEntropy)
                {
                    temp += oldScores[k];
                    values[1] += x[k] * temp;
                    grads[1][k] = temp + 1;
                }
            }
            // CalculateResiduals
            if (constrainRelEntropy)
            {
                double eta = z[2 * alphsize - 1];
                for (int i = 0; i < n; i++) residsX[i] = -grads[0][i] + eta * grads[1][i];
            }
            else
                for (int i = 0; i < n; i++) residsX[i] = -grads[0][i];
            MultiplyByAtranspose(1.0, residsX, alphsize, 1.0, z);
            double normX = EuclideanNorm(residsX, n);
            for (int i = 0; i < alphsize; i++) residsZ[i] = colSums[i];
            for (int i = 1; i < alphsize; i++) residsZ[i + alphsize - 1] = rowSums[i];
            MultiplyByA(1.0, residsZ, alphsize, -1.0, x);
            double normZ;
            if (constrainRelEntropy)
            {
                residsZ[2 * alphsize - 1] = relativeEntropy - values[1];
                normZ = EuclideanNorm(residsZ, 2 * alphsize);
            }
            else normZ = EuclideanNorm(residsZ, 2 * alphsize - 1);
            rnorm = Math.Sqrt(normX * normX + normZ * normZ);

            if (!(rnorm > tol)) break;
            if (++its <= maxits)
            {
                // FactorReNewtonSystem
                constrainedNewton = constrainRelEntropy;
                if (constrainRelEntropy)
                {
                    double eta = z[m - 1];
                    for (int i = 0; i < n; i++) dinv[i] = x[i] / (1 - eta);
                }
                else Array.Copy(x, dinv, n);
                ScaledSymmetricProductA(W, dinv, alphsize);
                if (constrainRelEntropy)
                {
                    Array.Copy(grads[1], gradRe, n);
                    W[m - 1][m - 1] = 0.0;
                    for (int i = 0; i < n; i++)
                    {
                        workspace[i] = dinv[i] * gradRe[i];
                        W[m - 1][m - 1] += gradRe[i] * workspace[i];
                    }
                    MultiplyByA(0.0, W[m - 1], alphsize, 1.0, workspace);
                }
                FactorLtriangPosDef(W, m);

                // SolveReNewtonSystem(residsX, residsZ)
                for (int i = 0; i < n; i++) workspace[i] = residsX[i] * dinv[i];
                MultiplyByA(1.0, residsZ, alphsize, -1.0, workspace);
                if (constrainedNewton)
                    for (int i = 0; i < n; i++) residsZ[m - 1] -= gradRe[i] * workspace[i];
                SolveLtriangPosDef(residsZ, m, W);
                if (constrainedNewton)
                    for (int i = 0; i < n; i++) residsX[i] += gradRe[i] * residsZ[m - 1];
                MultiplyByAtranspose(1.0, residsX, alphsize, 1.0, residsZ);
                for (int i = 0; i < n; i++) residsX[i] *= dinv[i];

                double alpha = StepBound(x, n, residsX, 1.0 / .95);
                alpha *= 0.95;
                AddVectors(x, n, alpha, residsX);
                AddVectors(z, m, alpha, residsZ);
            }
        }
        bool converged = its <= maxits && rnorm <= tol && (!constrainRelEntropy || z[m - 1] < 1);
        iterations = its;
        for (int i = 0; i < alphsize; i++)
            for (int j = 0; j < alphsize; j++) xOut[i, j] = x[i * alphsize + j];
        return converged ? 0 : 1;
    }
}
