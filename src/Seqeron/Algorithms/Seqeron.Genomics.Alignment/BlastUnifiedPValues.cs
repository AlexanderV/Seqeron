namespace Seqeron.Genomics.Alignment;

/// <summary>
/// Unified p-values of <c>blastp -comp_based_stats &lt;n&gt;u</c> (<c>SetUnifiedP(1)</c>, <c>unified_pvalues.c</c> of the composition-adjustment library): the p-value of the
/// composition of the pair (the empirical distribution of the λ of unrelated BLOSUM62-scored sequences, <see cref="CompositionPValue"/>, measured table
/// <c>BlastUnifiedPValueTable.Generated.cs</c>) and the p-value of the alignment score are combined into one (<see cref="OverallPValue"/>), and the E-values of
/// the realigned HSPs of the subject are recomputed from it (<see cref="AdjustEValues"/>, <c>s_AdjustEvaluesForComposition</c> of <c>blast_kappa.c</c>).
/// </summary>
internal static partial class BlastUnifiedPValues
{
    /// <summary><c>COMPO_MIN_LAMBDA</c>.</summary>
    public const double MinLambda = 0.034;

    private const double LambdaBinSize = 0.001;
    private const int LambdaBinTotal = 565;
    private const int LowLambdaBinCut = 35;

    private const string AlphabetArnd = "ARNDCQEGHILKMFPSTWYV";

    private static readonly Lazy<double[,]> Blosum62Arnd = new(() =>
    {
        var matrix = BlastScoringMatrix.Get("BLOSUM62");
        var scores = new double[BlastCompositionAdjustment.TrueAa, BlastCompositionAdjustment.TrueAa];
        for (int i = 0; i < BlastCompositionAdjustment.TrueAa; i++)
            for (int j = 0; j < BlastCompositionAdjustment.TrueAa; j++)
                scores[i, j] = matrix.Score(AlphabetArnd[i], AlphabetArnd[j]);
        return scores;
    });

    /// <summary><c>Blast_CompositionPvalue</c>: the p-value of a composition from its λ (linear interpolation of the measured table).</summary>
    public static double CompositionPValue(double lambda)
    {
        double initialUScore = (lambda - MinLambda) / LambdaBinSize;
        if (initialUScore < LowLambdaBinCut)
            return PLambdaTable[LowLambdaBinCut];
        if (initialUScore > LambdaBinTotal - 1)
            return 1.0;
        int bin = (int)initialUScore;
        if (bin == LambdaBinTotal - 1)
            return PLambdaTable[LambdaBinTotal - 1];
        double delta = initialUScore - bin;
        return ((1.0 - delta) * PLambdaTable[bin]) + (delta * PLambdaTable[bin + 1]);
    }

    /// <summary><c>Blast_Overall_P_Value</c>: p = x (1 - ln x) of the product x of the two p-values (the product itself when it is not positive).</summary>
    public static double OverallPValue(double compositionPValue, double alignmentPValue)
    {
        double product = compositionPValue * alignmentPValue;
        return product > 0 ? product * (1.0 - Math.Log(product)) : product;
    }

    /// <summary>
    /// The λ of the BLOSUM62 matrix for the two compositions (<c>Blast_AdjustScores</c> with <c>compositionTestIndex</c> &gt; 0): the unique positive solution of
    /// Σ P1(i) P2(j) e^(λ s(i,j)) = 1, or <see cref="MinLambda"/> when it does not exist or the iteration does not converge.
    /// </summary>
    /// <param name="queryProbabilities">The 20 letter probabilities of the query composition in the ARND order.</param>
    /// <param name="subjectProbabilities">The same for the subject.</param>
    public static double PairLambda(double[] queryProbabilities, double[] subjectProbabilities)
    {
        double lambda = BlastCompositionAdjustment.CalcLambdaFullPrecision(Blosum62Arnd.Value, BlastCompositionAdjustment.TrueAa, queryProbabilities, subjectProbabilities,
            BlastCompositionAdjustment.LambdaErrorTolerance, BlastCompositionAdjustment.LambdaFunctionTolerance, BlastCompositionAdjustment.LambdaIterationLimit,
            out int iterations);
        return iterations >= BlastCompositionAdjustment.LambdaIterationLimit ? MinLambda : lambda;
    }

    /// <summary>
    /// <c>s_AdjustEvaluesForComposition</c>: the E-values (of the whole database) of the HSPs of one subject are scaled to the subject, turned into p-values, combined with the
    /// composition p-value and scaled back.
    /// </summary>
    /// <param name="eValues">The E-values of the HSPs from the scaled scores (changed in place).</param>
    /// <param name="compositionPValue">The p-value of the pair; used only when it lies in 0 .. 1 (as the program does).</param>
    /// <param name="queryLength">The query length of the context.</param>
    /// <param name="subjectLength">The subject length.</param>
    /// <param name="lengthAdjustment">The length adjustment of the query context.</param>
    /// <param name="effectiveSearchSpace">The effective search space of the query context.</param>
    public static void AdjustEValues(double[] eValues, double compositionPValue, int queryLength, int subjectLength, int lengthAdjustment, long effectiveSearchSpace)
    {
        if (!(compositionPValue >= 0 && compositionPValue <= 1))
            return;
        double queryEff = Math.Max(queryLength - lengthAdjustment, 1);
        double subjectEff = Math.Max(subjectLength - lengthAdjustment, 1.0);
        double dbLengthEff = (double)effectiveSearchSpace / queryEff;
        double dbToSequenceScale = subjectEff / dbLengthEff;
        for (int i = 0; i < eValues.Length; i++)
        {
            double e = eValues[i] * dbToSequenceScale;
            double alignmentP = BlastSumStatistics.KarlinEtoP(e);
            double combined = OverallPValue(compositionPValue, alignmentP);
            e = BlastSumStatistics.KarlinPtoE(combined);
            eValues[i] = e / dbToSequenceScale;
        }
    }
}
