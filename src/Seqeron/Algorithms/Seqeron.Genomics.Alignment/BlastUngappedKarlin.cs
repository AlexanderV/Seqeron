namespace Seqeron.Genomics.Alignment;

/// <summary>
/// Query-specific ungapped Karlin-Altschul parameters of BLAST+ (<c>blast_stat.c</c>
/// <c>Blast_ScoreBlkKbpUngappedCalc</c> → <c>Blast_ResFreqString</c>, <c>BlastScoreFreqCalc</c>, <c>Blast_KarlinBlkUngappedCalc</c>:
/// <c>Blast_KarlinLambdaNR</c>, <c>BlastKarlinLtoH</c>, <c>BlastKarlinLHtoK</c>). tblastn (a protein query, no
/// <c>check_ideal</c>) takes λ, K of every query from the score distribution of ITS OWN residue composition against the
/// Robinson-Robinson background, so a composition-biased marker has λ_u ≠ 0.3176; these values set the ungapped X-drop
/// (<c>ceil(7·ln2/λ_u)</c>) and the gap trigger (<c>(22·ln2 + ln K_u)/λ_u</c>).
/// </summary>
public static class BlastUngappedKarlin
{
    /// <summary>λ, K, H of one query.</summary>
    public readonly record struct Block(double Lambda, double K, double H)
    {
        /// <summary>ln K.</summary>
        public double LogK => Math.Log(K);
    }

    /// <summary>Robinson and Robinson background (<c>Robinson_prob</c>, per-mille) in the order <see cref="ProteinAligner.Labels"/>[0..19].</summary>
    internal static readonly double[] Background = BuildBackground();

    private static double[] BuildBackground()
    {
        var freq = new Dictionary<char, double>
        {
            ['A'] = 78.05, ['C'] = 19.25, ['D'] = 53.64, ['E'] = 62.95, ['F'] = 38.56, ['G'] = 73.77, ['H'] = 21.99, ['I'] = 51.42,
            ['K'] = 57.44, ['L'] = 90.19, ['M'] = 22.43, ['N'] = 44.87, ['P'] = 52.03, ['Q'] = 42.64, ['R'] = 51.29, ['S'] = 71.20,
            ['T'] = 58.41, ['V'] = 64.41, ['W'] = 13.30, ['Y'] = 32.16,
        };
        var p = new double[20];
        double sum = 0;
        for (int i = 0; i < 20; i++) { p[i] = freq[ProteinAligner.Labels[i]]; sum += p[i]; }
        for (int i = 0; i < 20; i++) p[i] /= sum; // Blast_ResFreqNormalize(…, 1.0)
        return p;
    }

    /// <summary>The ungapped BLOSUM62 block of the standard composition (λ 0.3176, K 0.134, H 0.401): the fallback / reference.</summary>
    public static readonly Block Standard = new(0.3176, 0.134, 0.401);

    /// <summary>
    /// <c>Blast_ScoreBlkKbpUngappedCalc</c> for one protein query. Residues other than the 20 standard letters are ambiguous
    /// (<c>sbp->ambiguous_res</c>) and are not counted. Returns <see cref="Standard"/> when the parameters cannot be computed
    /// (empty query or non-negative expected score).
    /// </summary>
    public static Block Compute(string query) => Compute(query, null);

    /// <summary>The ungapped block of the standard composition of a matrix: the first row of its NCBI table (BLOSUM62: λ 0.3176, K 0.134, H 0.4012).</summary>
    public static Block StandardFor(BlastScoringMatrix? matrix)
    {
        if (matrix is null || matrix.Name == BlastScoringMatrix.DefaultName)
            return Standard;
        var p = BlastStatistics.GetProteinUngappedParameters(matrix.Name);
        return new Block(p.Lambda, p.K, p.H);
    }

    /// <summary><see cref="Compute(string)"/> for any <see cref="BlastScoringMatrix"/> (null = BLOSUM62).</summary>
    public static Block Compute(string query, BlastScoringMatrix? matrix)
    {
        ArgumentNullException.ThrowIfNull(query);
        var standard = StandardFor(matrix);
        // BlastResCompStr: every residue is counted except the ambiguous X (protein: BLAST_ScoreSetAmbigRes(sbp, 'X')), so B, Z, U, O, J and the stop symbol
        // take part in the composition of the query; the standard composition of the other side has the 20 standard letters only
        var comp = new double[27];
        double total = 0;
        foreach (char ch in query)
        {
            int i = ExtendedLetters.IndexOf(SequenceCase.ToUpperAscii(ch));
            if (i >= 0 && i != XLetter) { comp[i]++; total++; }
        }
        if (total == 0) return standard;

        // BlastScoreFreqCalc: score distribution of (query residue, background residue).
        var (lo, hi) = ScoreRange(matrix);
        var sprob = new double[hi - lo + 1];
        var extended = (matrix ?? BlastScoringMatrix.Get(null)).ExtendedScores;
        for (int a = 0; a < 27; a++)
        {
            if (comp[a] == 0) continue;
            for (int b = 0; b < 20; b++)
                sprob[extended[a, b] - lo] += comp[a] / total * Background[b];
        }
        double scoreSum = 0;
        int obsMin = int.MinValue, obsMax = int.MinValue;
        for (int s = lo; s <= hi; s++)
            if (sprob[s - lo] > 0)
            {
                scoreSum += sprob[s - lo];
                obsMax = s;
                if (obsMin == int.MinValue) obsMin = s;
            }
        double avg = 0;
        for (int s = obsMin; s <= obsMax; s++)
        {
            sprob[s - lo] /= scoreSum;
            avg += s * sprob[s - lo];
        }
        if (avg >= 0 || obsMin >= 0 || obsMax <= 0) return standard;

        double P(int s) => sprob[s - lo];
        double lambda = LambdaNR(P, obsMin, obsMax);
        if (lambda < 0) return standard;
        double h = LtoH(P, obsMin, obsMax, lambda);
        if (h < 0) return standard;
        double k = LHtoK(P, obsMin, obsMax, avg, lambda, h);
        return k < 0 ? standard : new Block(lambda, k, h);
    }

    /// <summary>Score of the i-th and j-th standard amino acid (order of <see cref="ProteinAligner.Labels"/>) in a matrix (null = BLOSUM62).</summary>
    internal static int Score(BlastScoringMatrix? matrix, int a, int b)
        => (matrix ?? BlastScoringMatrix.Get(null)).Scores[a, b];

    private const string ExtendedLetters = "ARNDCQEGHILKMFPSTWYVBZX*UOJ";
    private const int XLetter = 22;

    /// <summary>The smallest and largest score of the whole matrix (<c>BlastScoreBlkMaxScoreSet</c>; BLOSUM62: -4 and 11).</summary>
    internal static (int Lo, int Hi) ScoreRange(BlastScoringMatrix? matrix)
    {
        int lo = int.MaxValue, hi = int.MinValue;
        var scores = (matrix ?? BlastScoringMatrix.Get(null)).ExtendedScores;
        foreach (int s in scores)
        {
            if (s < lo) lo = s;
            if (s > hi) hi = s;
        }
        return (lo, hi);
    }

    /// <summary>Greatest common divisor (non-negative; Gcd(0, 0) = 0) via the BCL <see cref="System.Numerics.BigInteger.GreatestCommonDivisor"/>.</summary>
    internal static int Gcd(int a, int b) => (int)System.Numerics.BigInteger.GreatestCommonDivisor(a, b);

    internal static double LambdaNR(Func<int, double> probs, int low, int high, double lambda0 = 0.5)
    {
        int d = -low;
        for (int i = 1; i <= high - low && d > 1; i++)
            if (probs(i + low) != 0.0) d = Gcd(d, i);
        const double tolx = 1e-5;
        const int itmax = 20, maxNewton = 20 + 17;
        double x0 = Math.Exp(-lambda0);
        double x = x0 > 0 && x0 < 1 ? x0 : 0.5;
        double a = 0, b = 1, f = 4;
        bool isNewton = false;
        for (int k = 0; k < itmax; k++)
        {
            double fold = f;
            bool wasNewton = isNewton;
            isNewton = false;
            double g = 0;
            f = probs(low);
            int i;
            for (i = low + d; i < 0; i += d) { g = x * g + f; f = f * x + probs(i); }
            g = x * g + f;
            f = f * x + probs(0) - 1;
            for (i = d; i <= high; i += d) { g = x * g + f; f = f * x + probs(i); }

            if (f > 0) a = x;
            else if (f < 0) b = x;
            else break;
            if (b - a < 2 * a * (1 - b) * tolx) { x = (a + b) / 2; break; }

            if (k >= maxNewton || (wasNewton && Math.Abs(f) > .9 * Math.Abs(fold)) || g >= 0)
                x = (a + b) / 2;
            else
            {
                double p = -f / g;
                double y = x + p;
                if (y <= a || y >= b) x = (a + b) / 2;
                else
                {
                    isNewton = true;
                    x = y;
                    if (Math.Abs(p) < tolx * x * (1 - x)) break;
                }
            }
        }
        return -Math.Log(x) / d;
    }

    private static double LtoH(Func<int, double> probs, int low, int high, double lambda)
    {
        double etonlam = Math.Exp(-lambda);
        double sum = low * probs(low);
        for (int score = low + 1; score <= high; score++)
            sum = score * probs(score) + etonlam * sum;
        double scale = Math.Pow(etonlam, high);
        return scale > 0.0 ? lambda * sum / scale : lambda * Math.Exp(lambda * high + Math.Log(sum));
    }

    private static double LHtoK(Func<int, double> sprob, int obsMin, int obsMax, double scoreAvg, double lambda, double h)
    {
        const double sumlimit = 0.0001;
        const int iterlimit = 100;
        if (lambda <= 0 || h <= 0) return -1;
        if (scoreAvg >= 0) return -1;
        int low = obsMin, high = obsMax, range = high - low;
        int divisor = -low;
        for (int i = 1; i <= range && divisor > 1; i++)
            if (sprob(low + i) != 0.0) divisor = Gcd(divisor, i);
        high /= divisor;
        low /= divisor;
        lambda *= divisor;
        range = high - low;
        double firstTerm = h / lambda;
        double expMinusLambda = Math.Exp(-lambda);
        if (low == -1 && high == 1)
            return (sprob(low * divisor) - sprob(high * divisor)) * (sprob(low * divisor) - sprob(high * divisor)) / sprob(low * divisor);
        if (low == -1 || high == 1)
        {
            if (high != 1)
            {
                double avg = scoreAvg / divisor;
                firstTerm = avg * avg / firstTerm;
            }
            return firstTerm * (1.0 - expMinusLambda);
        }

        // probArrayStartLow[i] = sprob[obsMin + i]
        double Pl(int i) => sprob(obsMin + i);
        var prob = new double[iterlimit * range + 1];
        double outerSum = 0, innerSum = 1;
        int lowScore = 0, highScore = 0;
        prob[0] = 1;
        int iterCounter = 0;
        while (iterCounter < iterlimit && innerSum > sumlimit)
        {
            int first = range, last = range;
            lowScore += low;
            highScore += high;
            int ptrP = highScore - lowScore;
            for (; ptrP >= 0; ptrP--)
            {
                int ptr1 = ptrP - first, ptr1e = ptrP - last, ptr2 = first;
                innerSum = 0;
                for (; ptr1 >= ptr1e; ptr1--, ptr2++)
                    innerSum += prob[ptr1] * Pl(ptr2);
                if (first != 0) first--;
                if (ptrP <= range) last--;
                prob[ptrP] = innerSum;
            }
            // ptrP is now -1; the C code leaves it one before the array and pre-increments.
            int idx = 0;
            innerSum = prob[idx];
            int i;
            for (i = lowScore + 1; i < 0; i++)
            {
                idx++;
                innerSum = prob[idx] + innerSum * expMinusLambda;
            }
            innerSum *= expMinusLambda;
            for (; i <= highScore; ++i)
            {
                idx++;
                innerSum += prob[idx];
            }
            iterCounter++;
            innerSum /= iterCounter;
            outerSum += innerSum;
        }
        return -Math.Exp(-2.0 * outerSum) / (firstTerm * double.ExpM1(-lambda));
    }
}
