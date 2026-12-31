using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Analysis;

// A profile from one query sequence: p7_SingleBuilder of HMMER 3 as SPAdes 3.15.5 bundles it (read as text) - p7_builder.c (p7_builder_LoadScoreSystem),
// seqmodel.c p7_Seqmodel, p7_hmm.c p7_hmm_SetComposition, evalues.c p7_Calibrate (p7_Lambda, p7_MSVMu, p7_ViterbiMu, p7_Tau) - with easel's
// esl_scorematrix_ProbifyGivenBG, esl_root_NewtonRaphson and esl_gumbel_FitComplete(Loc).
public sealed partial class Plan7ProfileHmm
{
    // p7_builder_Create / p7_Calibrate defaults: --seed 42, --EmL/--EmN 200, --EvL/--EvN 200, --EfL 100, --EfN 200, --Eft 0.04
    private const int CalibrationLength = 200, CalibrationCount = 200, TauLength = 100;
    private const double TauTailMass = 0.04;

    // easel esl_scorematrix.c "DNA1", canonical order ACGT
    private static readonly int[][] Dna1 = [[41, -32, -26, -26], [-32, 39, -38, -17], [-26, -38, 46, -31], [-26, -17, -31, 39]];

    // hmm->mat / hmm->t of a built profile: the float values themselves, which the ln tables cannot hold to the last bit
    private float[][]? _matchProbabilities, _transitionProbabilities;

    /// <summary>
    /// Builds a calibrated profile from one sequence as HMMER's <c>p7_SingleBuilder</c> does (<c>phmmer</c>, <c>hmmbuild --singlemx</c>, the query files of
    /// <c>spades.py --custom-hmms</c>): match emissions are the conditional probabilities of the score matrix (BLOSUM62 for proteins, DNA1 for
    /// nucleotides) given the query residue, every node has the same gap probabilities, and the E-value parameters are simulated with seed 42.
    /// </summary>
    /// <param name="name">The model name (the query name).</param>
    /// <param name="sequence">The query: letters of the alphabet (degenerate letters allowed), no gaps, no <c>*</c>.</param>
    /// <param name="nucleotide">A DNA query (DNA1); otherwise a protein query (BLOSUM62).</param>
    /// <param name="gapOpen">Gap-open probability; <c>null</c> = <c>hmmbuild</c>'s 0.02 (protein) / 0.031 (DNA). SPAdes uses 0.1.</param>
    /// <param name="gapExtend">Gap-extend probability; <c>null</c> = <c>hmmbuild</c>'s 0.4 (protein) / 0.75 (DNA). SPAdes uses 0.4.</param>
    /// <exception cref="ArgumentException">The sequence is empty or holds a character outside the alphabet (HMMER aborts on such a query).</exception>
    /// <exception cref="ArgumentOutOfRangeException">A gap probability outside [0, 0.5) (open) or [0, 1) (extend).</exception>
    public static Plan7ProfileHmm BuildFromSequence(string name, string sequence, bool nucleotide = false, double? gapOpen = null, double? gapExtend = null)
    {
        ArgumentException.ThrowIfNullOrEmpty(name);
        ArgumentException.ThrowIfNullOrEmpty(sequence);
        double popen = gapOpen ?? (nucleotide ? 0.031 : 0.02), pextend = gapExtend ?? (nucleotide ? 0.75 : 0.4);
        if (!(popen >= 0 && popen < 0.5)) throw new ArgumentOutOfRangeException(nameof(gapOpen), popen, "The gap-open probability lies in [0, 0.5).");
        if (!(pextend >= 0 && pextend < 1)) throw new ArgumentOutOfRangeException(nameof(gapExtend), pextend, "The gap-extend probability lies in [0, 1).");

        var abc = nucleotide ? HmmerAlphabet.Dna : HmmerAlphabet.Amino;
        var conditional = ConditionalProbabilities(abc);
        var background = Array.ConvertAll(abc.Background, v => (float)v);
        int m = sequence.Length, k0 = abc.K;

        var match = new float[m + 1][];
        var transition = new float[m + 1][];
        match[0] = new float[k0];
        match[0][0] = 1f; // p7_hmm_Create: node 0 has no match state
        for (int k = 0; k <= m; k++)
        {
            if (k > 0)
            {
                int code = abc.SseCode(sequence[k - 1]);
                if (code < 0)
                    throw new ArgumentException($"'{sequence[k - 1]}' (position {k}) is not a residue of the {abc.Name} alphabet.", nameof(sequence));
                match[k] = conditional[code];
            }

            var t = transition[k] = new float[TransitionsPerNode];
            t[TMM] = (float)(1.0 - 2 * popen);
            t[TMI] = (float)popen;
            t[TMD] = (float)popen;
            t[TIM] = (float)(1.0 - pextend);
            t[TII] = (float)pextend;
            t[TDM] = (float)(1.0 - pextend);
            t[TDD] = (float)pextend;
        }

        transition[m][TMM] = (float)(1.0 - popen);
        transition[m][TMD] = 0f;
        transition[m][TDM] = 1f;
        transition[m][TDD] = 0f;

        static double[] Ln(float[] p) => Array.ConvertAll(p, v => Math.Log(v));
        var matchLn = new double[m + 1][];
        for (int k = 1; k <= m; k++) matchLn[k] = Ln(match[k]);
        var insertLn = new double[m + 1][];
        for (int k = 0; k <= m; k++) insertLn[k] = Ln(background);
        matchLn[0] = Ln(match[0]);

        var hmm = new Plan7ProfileHmm(name, string.Empty, string.Empty, m, null, null, matchLn, insertLn, Array.ConvertAll(transition, Ln),
            abc.BackgroundLn, null, abc)
        {
            _matchProbabilities = match,
            _transitionProbabilities = transition,
        };
        hmm.SetComposition(match, background, transition);
        hmm.Statistics = hmm.Calibrate(match, background);
        return hmm;
    }

    // p7_builder_LoadScoreSystem: lambda of the matrix on the background (esl_scorematrix_ProbifyGivenBG), joint probabilities, degenerate rows
    // (set_degenerate_probs) and esl_scorematrix_JointToConditionalOnQuery. Row = SseCode of the query residue.
    private static float[][] ConditionalProbabilities(HmmerAlphabet abc)
    {
        int n = abc.K;
        var score = new int[n][];
        for (int i = 0; i < n; i++)
        {
            score[i] = abc.IsAmino ? new int[n] : Dna1[i];
            if (abc.IsAmino)
                for (int j = 0; j < n; j++) score[i][j] = ProteinAligner.Score(abc.Canonical[i], abc.Canonical[j]);
        }

        var f = Array.ConvertAll(abc.Background, v => (double)(float)v);
        double lambda = SolveLambda(score, f);

        var joint = new double[n][];
        for (int i = 0; i < n; i++)
        {
            joint[i] = new double[n];
            for (int j = 0; j < n; j++) joint[i][j] = f[i] * f[j] * Math.Exp(lambda * score[i][j]);
        }

        var rows = new float[n + abc.SseDegenMembers.Length][];
        for (int a = 0; a < rows.Length; a++)
        {
            int[] members = a < n ? [a] : abc.SseDegenMembers[a - n];
            var row = new double[n];
            double total = 0;
            for (int j = 0; j < n; j++)
            {
                foreach (int i in members) row[j] += joint[i][j];
                total += row[j];
            }

            rows[a] = Array.ConvertAll(row, v => (float)(v / total));
        }

        return rows;
    }

    // Bracket from 1 / max score by doubling, then esl_root_NewtonRaphson (tolerances 1e-15, at most 100 iterations) of sum f_i f_j exp(lambda s_ij) = 1.
    private static double SolveLambda(int[][] score, double[] f)
    {
        (double F, double Df) Evaluate(double x)
        {
            double fx = 0, dfx = 0;
            for (int i = 0; i < f.Length; i++)
                for (int j = 0; j < f.Length; j++)
                {
                    double term = f[i] * f[j] * Math.Exp(x * score[i][j]);
                    fx += term;
                    dfx += term * score[i][j];
                }

            return (fx - 1.0, dfx);
        }

        double guess = 1.0 / score.Max(r => r.Max());
        while (Evaluate(guess).F <= 0 && guess < 50) guess *= 2.0;

        double root = guess;
        var (value, slope) = Evaluate(root);
        for (int iteration = 1; iteration <= 100; iteration++)
        {
            double previous = root;
            root -= value / slope;
            (value, slope) = Evaluate(root);
            if (value == 0 || Math.Abs(root - previous) < 1e-15 + 1e-15 * root) return root;
        }

        throw new InvalidOperationException("Newton/Raphson did not converge on the score-matrix lambda.");
    }

    // p7_hmm_SetComposition (single precision, p7_hmm_CalculateOccupancy)
    private void SetComposition(float[][] match, float[] insert, float[][] t)
    {
        int m = Length;
        var mocc = new float[m + 1];
        var iocc = new float[m + 1];
        mocc[1] = t[0][TMI] + t[0][TMM];
        for (int k = 2; k <= m; k++)
        {
            float stay = mocc[k - 1] * (t[k - 1][TMM] + t[k - 1][TMI]);
            mocc[k] = (float)(stay + (1.0 - mocc[k - 1]) * t[k - 1][TDM]);
        }

        iocc[0] = t[0][TMI] / t[0][TIM];
        for (int k = 1; k <= m; k++) iocc[k] = mocc[k] * t[k][TMI] / t[k][TIM];

        var compo = new float[insert.Length];
        void AddScaled(float[] v, float a)
        {
            for (int x = 0; x < compo.Length; x++) compo[x] += v[x] * a;
        }

        AddScaled(insert, iocc[0]);
        for (int k = 1; k <= m; k++)
        {
            AddScaled(match[k], mocc[k]);
            AddScaled(insert, iocc[k]);
        }

        float sum = FSum(compo);
        for (int x = 0; x < compo.Length; x++) compo[x] = sum != 0f ? compo[x] / sum : 1f / compo.Length;
        _compoProb = compo;
    }

    // p7_Calibrate: lambda from the mean match relative entropy; Gumbel mu of the MSV and Viterbi filter scores and the exponential tail tau of the Forward
    // scores of random sequences drawn from the background with one LCG generator (seed 42) across the three simulations.
    private ScoreStatistics Calibrate(float[][] match, float[] background)
    {
        int m = Length;
        double entropy = 0;
        for (int k = 1; k <= m; k++)
        {
            float kl = 0f;
            for (int x = 0; x < background.Length; x++)
                if (match[k][x] > 0f) kl = (float)(kl + match[k][x] * Math.Log(match[k][x] / background[x]));
            entropy += (float)(1.44269504 * kl);
        }

        entropy /= m;
        double lambda = Ln2 + 1.44 / (m * entropy);

        var rng = new EslLcgRandom(EnsembleSeed);
        double norm = 0;
        foreach (float p in background) norm += p;
        string canonical = _abc.Canonical;
        var buffer = new char[Math.Max(CalibrationLength, TauLength)];
        string Draw(int length)
        {
            for (int i = 0; i < length; i++)
            {
                double roll = rng.NextDouble(), sum = background[0];
                int x = 0;
                while (x < background.Length - 1 && roll >= sum / norm) sum += background[++x];
                buffer[i] = canonical[x];
            }

            return new string(buffer, 0, length);
        }

        double Mu(Func<string, double> filter, float overflow)
        {
            float nullsc = FloatNullOneScore(CalibrationLength);
            double sum = 0;
            for (int i = 0; i < CalibrationCount; i++)
            {
                float sc = (float)filter(Draw(CalibrationLength));
                if (float.IsPositiveInfinity(sc)) sc = overflow;
                double bits = (sc - nullsc) / Ln2;
                sum += Math.Exp(-lambda * bits);
            }

            return -Math.Log(sum / CalibrationCount) / lambda; // esl_gumbel_FitCompleteLoc
        }

        double mmu = Mu(MsvFilterScore, (255 - 190) / (float)(3.0 / Ln2));
        double vmu = Mu(ViterbiFilterScore, (32767.0f - 12000) / (float)(500.0 / Ln2));

        var forward = new double[CalibrationCount];
        float tauNull = FloatNullOneScore(TauLength);
        var matrix = Sse.NewMatrix(TauLength, full: false);
        var model = SseLengthModel.For(TauLength, multihit: true);
        for (int i = 0; i < forward.Length; i++)
        {
            float sc = Sse.Forward(SseDigitize(Draw(TauLength)), 1, model, matrix);
            forward[i] = (sc - tauNull) / Ln2;
        }

        var (gmu, glambda) = FitGumbel(forward);
        double tau = gmu - Math.Log(-1.0 * Math.Log(1.0 - TauTailMass)) / glambda + Math.Log(TauTailMass) / lambda;
        return new ScoreStatistics((float)mmu, (float)lambda, (float)vmu, (float)lambda, (float)tau, (float)lambda);
    }

    // esl_gumbel_FitComplete: maximum likelihood (Lawless 4.1.6) by Newton/Raphson, bisection when it does not converge
    private static (double Mu, double Lambda) FitGumbel(double[] x)
    {
        int n = x.Length;
        double sum = 0, square = 0;
        foreach (double v in x)
        {
            sum += v;
            square += v * v;
        }

        double variance = (square - sum * sum / n) / ((double)n - 1);

        (double F, double Df) Lawless(double l)
        {
            double esum = 0, xesum = 0, xxesum = 0, xsum = 0;
            for (int i = 0; i < n; i++)
            {
                xsum += x[i];
                xesum += x[i] * Math.Exp(-1.0 * l * x[i]);
                xxesum += x[i] * x[i] * Math.Exp(-1.0 * l * x[i]);
                esum += Math.Exp(-1.0 * l * x[i]);
            }

            return (1.0 / l - xsum / n + xesum / esum, xesum / esum * (xesum / esum) - xxesum / esum - 1.0 / (l * l));
        }

        double lambda = Math.PI / Math.Sqrt(6.0 * variance);
        bool converged = false;
        for (int i = 0; i < 100 && !converged; i++)
        {
            var (fx, dfx) = Lawless(lambda);
            if (Math.Abs(fx) < 1e-5) converged = true;
            else
            {
                lambda -= fx / dfx;
                if (lambda <= 0) lambda = 0.001;
            }
        }

        if (!converged)
        {
            double left = 0, right = Math.PI / Math.Sqrt(6.0 * variance);
            double fx = Lawless(lambda).F;
            while (fx > 0)
            {
                right *= 2;
                if (right > 1000) throw new InvalidOperationException("The Gumbel fit could not bracket lambda.");
                fx = Lawless(right).F;
            }

            for (int i = 0; i < 100 && !converged; i++)
            {
                lambda = (left + right) / 2;
                fx = Lawless(lambda).F;
                if (Math.Abs(fx) < 1e-5) converged = true;
                else if (fx > 0) left = lambda;
                else right = lambda;
            }

            if (!converged) throw new InvalidOperationException("The Gumbel fit did not converge.");
        }

        double e = 0;
        foreach (double v in x) e += Math.Exp(-lambda * v);
        return (-Math.Log(e / n) / lambda, lambda);
    }
}
