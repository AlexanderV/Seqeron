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
    public static Block Compute(string query) => Compute(query, onlyStandardResidues: true);

    // NCBI blast_setup.c declares only X ambiguous for protein queries, so B, Z and the stop '*' take part in the query
    // composition with their matrix rows (blastp, onlyStandardResidues = false; verified against BLAST+ 2.12.0).
    internal static Block Compute(string query, bool onlyStandardResidues)
    {
        ArgumentNullException.ThrowIfNull(query);
        int rows = onlyStandardResidues ? 20 : ProteinAligner.Labels.Length;
        int ambiguous = ProteinAligner.Labels.IndexOf('X');
        var comp = new double[rows];
        double total = 0;
        foreach (char ch in query)
        {
            int i = ProteinAligner.Labels.IndexOf(SequenceCase.ToUpperAscii(ch));
            if (i >= 0 && i < rows && i != ambiguous) { comp[i]++; total++; }
        }
        if (total == 0) return Standard;

        // BlastScoreFreqCalc: score distribution of (query residue, background residue).
        const int lo = -4, hi = 11;
        var sprob = new double[hi - lo + 1];
        for (int a = 0; a < rows; a++)
            for (int b = 0; b < 20; b++)
            {
                int s = BlastProteinExtension.Matrix[a, b];
                sprob[s - lo] += comp[a] / total * Background[b];
            }
        return ComputeFromScoreProbabilities(sprob, lo) ?? Standard;
    }

    /// <summary>
    /// <c>Blast_KarlinBlkUngappedCalc</c> on a score distribution: λ, K, H of the scores <paramref name="lowestScore"/> + i with
    /// the (unnormalised) probabilities <paramref name="probabilities"/>[i], normalised over the observed score range as
    /// <c>BlastScoreFreqCalc</c> does. Null when the parameters cannot be computed (no positive or no negative score, or a
    /// non-negative expected score).
    /// </summary>
    /// <exception cref="ArgumentNullException">If <paramref name="probabilities"/> is null.</exception>
    /// <exception cref="ArgumentException">If a probability is negative or not finite.</exception>
    public static Block? ComputeFromScoreProbabilities(IReadOnlyList<double> probabilities, int lowestScore)
    {
        ArgumentNullException.ThrowIfNull(probabilities);
        double scoreSum = 0;
        int first = -1, last = -1;
        for (int i = 0; i < probabilities.Count; i++)
        {
            double probability = probabilities[i];
            if (!(probability >= 0) || double.IsInfinity(probability))
                throw new ArgumentException("Probabilities must be finite and not negative.", nameof(probabilities));
            if (probability > 0)
            {
                scoreSum += probability;
                last = i;
                if (first < 0) first = i;
            }
        }

        if (first < 0) return null;
        int obsMin = lowestScore + first, obsMax = lowestScore + last;
        var sprob = new double[last - first + 1];
        double avg = 0;
        for (int s = obsMin; s <= obsMax; s++)
        {
            sprob[s - obsMin] = probabilities[s - lowestScore] / scoreSum;
            avg += s * sprob[s - obsMin];
        }
        if (avg >= 0 || obsMin >= 0 || obsMax <= 0) return null;

        double P(int s) => sprob[s - obsMin];
        double lambda = LambdaNR(P, obsMin, obsMax);
        if (lambda < 0) return null;
        double h = LtoH(P, obsMin, obsMax, lambda);
        if (h < 0) return null;
        double k = LHtoK(P, obsMin, obsMax, avg, lambda, h);
        return k < 0 ? null : new Block(lambda, k, h);
    }

    /// <summary>
    /// The ungapped block of a <b>nucleotide</b> query under <c>blastn</c> match/mismatch scoring
    /// (<c>Blast_ScoreBlkKbpUngappedCalc</c>): the query composition (A, C, G, T and the IUPAC ambiguity codes other than N;
    /// N, gaps and other characters are not counted, U reads as T) against 25 % of each base, with the ambiguity rows of
    /// <c>BlastScoreBlkNuclMatrixCreate</c> (a code of d bases scores the rounded ((d−1)·penalty + reward)/d against each of
    /// them). Null when the parameters cannot be computed (no counted letter, or a non-negative expected score).
    /// </summary>
    /// <param name="query">Query nucleotide sequence (case-insensitive).</param>
    /// <param name="reward">Match reward (positive).</param>
    /// <param name="penalty">Mismatch penalty (negative).</param>
    /// <exception cref="ArgumentNullException">If <paramref name="query"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">If the reward is not positive or the penalty not negative.</exception>
    public static Block? ComputeNucleotide(string query, int reward, int penalty)
    {
        ArgumentNullException.ThrowIfNull(query);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(reward);
        ArgumentOutOfRangeException.ThrowIfGreaterThanOrEqual(penalty, 0);

        // Base sets A=1, C=2, G=4, T=8 of the letters counted (all IUPAC codes but N).
        var composition = new double[16];
        double total = 0;
        foreach (char ch in query)
        {
            int set = SequenceCase.ToUpperAscii(ch) switch
            {
                'A' => 1, 'C' => 2, 'G' => 4, 'T' or 'U' => 8, 'R' => 5, 'Y' => 10, 'M' => 3, 'K' => 12, 'S' => 6,
                'W' => 9, 'B' => 14, 'D' => 13, 'H' => 11, 'V' => 7, _ => 0,
            };
            if (set == 0) continue;
            composition[set]++;
            total++;
        }

        if (total == 0) return null;

        var probabilities = new double[reward - penalty + 1];
        for (int set = 1; set < 16; set++)
        {
            if (composition[set] == 0) continue;
            int degeneracy = System.Numerics.BitOperations.PopCount((uint)set);
            // BLAST_Nint rounds halves away from zero
            int shared = (int)Math.Round(((degeneracy - 1) * (double)penalty + reward) / degeneracy, MidpointRounding.AwayFromZero);
            for (int b = 0; b < 4; b++)
            {
                int score = (set & (1 << b)) != 0 ? shared : penalty;
                probabilities[score - penalty] += composition[set] / total * 0.25;
            }
        }

        return ComputeFromScoreProbabilities(probabilities, penalty);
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
