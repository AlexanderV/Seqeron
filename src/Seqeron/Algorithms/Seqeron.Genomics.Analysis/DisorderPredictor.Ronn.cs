using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Analysis;

// RONN (Yang, Thomson, McNeil & Esnouf 2005 Bioinformatics 21:3369-3376 "RONN: the bio-basis function neural network technique applied to the
// detection of natively disordered regions in proteins", doi:10.1093/bioinformatics/bti534). Ten bio-basis-function networks, each defined by a
// prototype database of ~330 ordered / disordered sequence fragments with one weight each (model0..9.rec). For every 19-residue window of the query
// and every prototype the bio-basis similarity is exp((rho_max - rho_self) / rho_self), where rho_max is the best BLOSUM62 score of the window
// against any 19-mer of the prototype and rho_self the prototype 19-mer's score against itself; the network output is the weighted sum of these
// similarities, converted to the posterior probability of disorder with two Gaussians (the order / disorder mu and sigma of the model) and the
// prior of disorder (default 0.53). A residue's model score is the mean over all windows covering it, the RONN score the mean over the ten models.
// Reference: BioJava biojava-protein-disorder (JRONN 3.1, ORonnModel / ORonn / ModelLoader / RonnConstraint; "uses the same model data, therefore
// gives the same predictions"), reproduced including its single-precision (float) arithmetic. The model files are the BioJava resources, unchanged
// (Resources/Ronn/model0.rec .. model9.rec; see Resources/Ronn/NOTICE.md); the oracle is the BioJava source compiled and run with javac
// (tools/review/oracles/B15/ronn/gen_ronn.py, ronn_oracle.tsv).
public static partial class DisorderPredictor
{
    /// <summary>The default prior probability of disorder of RONN / JRONN (<c>RonnConstraint.DEFAULT_DISORDER</c>).</summary>
    public const float RonnDefaultDisorderPrior = 0.53f;

    /// <summary>The shortest sequence JRONN accepts (<c>validateSequenceForRonn</c>: longer than 19 residues).</summary>
    public const int RonnMinimumLength = 20;

    private const int RonnWindow = 19;
    private const int RonnModelCount = 10;

    /// <summary>RONN output: the per-residue probability of disorder (single-precision values, as the reference), the call (rounded score above 0.5) and the disordered regions.</summary>
    /// <param name="Scores">Mean RONN disorder probability of every residue.</param>
    /// <param name="Disordered">The residue is disordered: the score rounded to two decimals is above 0.5 (JRONN <c>scoresToRanges</c> rule: Java <c>Math.round</c>, half up).</param>
    /// <param name="Regions">Maximal runs of disordered residues, 0-based half-open.</param>
    public sealed record RonnResult(double[] Scores, bool[] Disordered, IReadOnlyList<DomainInterval> Regions);

    private sealed class RonnModel(short[][] prototypes, float[] weights)
    {
        public short[][] Prototypes { get; } = prototypes;
        public float[] Weights { get; } = weights;
    }

    // RonnConstraint.THRESHOLD0..9: mu(order), mu(disorder), sigma(order), sigma(disorder) as Java floats.
    internal static readonly float[][] RonnThresholds =
    [
        [0.09847548204866169f, 0.5537946867723033f, 0.052493213903229766f, 0.07714031903493762f],
        [0.09032956077766974f, 0.5167594539472075f, 0.04596823441915963f, 0.06455503987769765f],
        [0.09266796710382286f, 0.5127732233896729f, 0.04963484289158484f, 0.061048745226114226f],
        [0.10562230953899814f, 0.4488757690530404f, 0.04922765471815812f, 0.0824807293665649f],
        [0.1163716006651586f, 0.5315238539228951f, 0.0556565226094971f, 0.0714892726762588f],
        [0.09358976618303182f, 0.49296410198137725f, 0.054219917228374236f, 0.06593535778132877f],
        [0.10526844980518248f, 0.4842710501752991f, 0.05215080306266067f, 0.06518758643119664f],
        [0.08434396215650031f, 0.6007148113473553f, 0.05107636795876212f, 0.10341362611675203f],
        [0.1309148603226209f, 0.5122245658772394f, 0.06436561753520677f, 0.06639259175313134f],
        [0.18610705811017647f, 0.5279244438321989f, 0.0721466513318003f, 0.07983168408322228f],
    ];

    // RonnConstraint.INDEX: 'A'..'Y' -> residue index 0..19 of "ACDEFGHIKLMNPQRSTVWY"; the ambiguity codes B, J, O, U and X read as index 0 (alanine) as in the reference.
    internal static readonly short[] RonnIndex = [0, 0, 1, 2, 3, 4, 5, 6, 7, 0, 8, 9, 10, 11, 0, 12, 13, 14, 15, 16, 0, 17, 18, 0, 19];

    // RonnConstraint.Blosum62, rows = query residue, columns = prototype residue, both in the order ACDEFGHIKLMNPQRSTVWY. This is RONN's own table, NOT the canonical
    // BLOSUM62: 38 of the 400 cells differ (the T row / column and the V column among them) and it is not symmetric (26 cells), so ProteinAligner.Score
    // cannot replace it; the predictions of the reference depend on these exact values (tools/review/oracles/B15/ronn/gen_ronn.py codegen prints this block).
    internal static readonly int[] RonnBlosum =
    [
        4, 0, -2, -1, -2, 0, -2, -1, -1, -1, -1, -1, -1, -1, -1, 1, -1, -2, -3, -2,
        0, 9, -3, -4, -2, -3, -3, -1, -3, -1, -1, -3, -3, -3, -3, -1, -1, -1, -2, -2,
        -2, -3, 6, 2, -3, -1, -1, -3, -1, -4, -3, 1, -1, 0, -2, 0, 1, -3, -4, -3,
        -1, -4, 2, 5, -3, -2, 0, -3, 1, -3, -2, 0, -1, 2, 0, 0, 0, -3, -3, -2,
        -2, -2, -3, -3, 6, -3, -1, 0, -3, 0, 0, -3, -4, -3, -3, -2, -2, -1, 1, 3,
        0, -3, -1, -2, -3, 6, -2, -4, -2, -4, -3, -2, -2, -2, -2, 0, 1, 0, -2, -3,
        -2, -3, 1, 0, -1, -2, 8, -3, -1, -3, -2, 1, -2, 0, 0, -1, 0, -2, -2, 2,
        -1, -1, -3, -3, 0, -4, -3, 4, -3, 2, 1, -3, -3, -3, -3, -2, -2, 1, -3, -1,
        -1, -3, -1, 1, -3, -2, -1, -3, 5, -2, -1, 0, -1, 1, 2, 0, 0, -3, -3, -2,
        -1, -1, -4, -3, 0, -4, -3, 2, -2, 4, 2, -3, -3, -2, -2, -2, -2, 3, -2, -1,
        -1, -1, -3, -2, 0, -3, -2, 1, -1, 2, 5, -2, -2, 0, -1, -1, -1, -2, -1, -1,
        -2, -3, 1, 0, -3, 0, -1, -3, 0, -3, -2, 6, -2, 0, 0, 1, 0, -3, -4, -2,
        -1, -3, -1, -1, -4, -2, -2, -3, -1, -3, -2, -1, 7, -1, -2, -1, 1, -2, -4, -3,
        -1, -3, 0, 2, -3, -2, 0, -3, 1, -2, 0, 0, -1, 5, 1, 0, 0, -2, -2, -1,
        -1, -3, -2, 0, -3, -2, 0, -3, 2, -2, -1, 0, -2, 1, 5, -1, -1, -3, -3, -2,
        1, -1, 0, 0, -2, 0, -1, -2, 0, -2, -1, 1, -1, 0, -1, 4, 1, -2, -3, -2,
        -1, -1, 1, 0, -2, 1, 0, -2, 0, -2, -1, 0, 1, 0, -1, 1, 4, -2, -3, -2,
        0, -1, -3, -2, -1, -3, -3, 3, -2, 1, 1, -3, -2, -2, -3, -2, -2, 4, -3, -1,
        -3, -2, -4, -3, 1, -2, -2, -3, -3, -2, -1, -4, -4, -2, -3, -3, -3, -3, 11, 2,
        -2, -2, -3, -2, 3, -3, 2, -1, -2, -1, -1, -2, -3, -1, -2, -2, -2, -1, 2, 7,
    ];

    private static readonly Lazy<RonnModel[]> RonnModels = new(LoadRonnModels);

    private static RonnModel[] LoadRonnModels()
    {
        var asm = typeof(DisorderPredictor).Assembly;
        var models = new RonnModel[RonnModelCount];
        for (int m = 0; m < RonnModelCount; m++)
        {
            string name = asm.GetManifestResourceNames().Single(n => n.EndsWith($".model{m}.rec", StringComparison.Ordinal));
            using var reader = new StreamReader(asm.GetManifestResourceStream(name)!, Encoding.Latin1);
            int count = int.Parse(reader.ReadLine()!.Trim(), CultureInfo.InvariantCulture);
            reader.ReadLine(); // the window size, always 19
            var prototypes = new short[count][];
            var weights = new float[count];
            for (int j = 0; j < count; j++)
            {
                string seq = reader.ReadLine()!.Trim();
                prototypes[j] = seq.Select(c => RonnIndex[c - 'A']).ToArray();
                weights[j] = float.Parse(reader.ReadLine()!.Trim(), CultureInfo.InvariantCulture);
            }
            models[m] = new RonnModel(prototypes, weights);
        }
        return models;
    }

    /// <summary>
    /// RONN: probability that each residue is natively disordered, from the sequence alone (ten bio-basis-function networks, BLOSUM62 similarity to
    /// ~330 prototype fragments each; JRONN / BioJava numerics in single precision).
    /// </summary>
    /// <param name="sequence">Protein sequence of at least <see cref="RonnMinimumLength"/> residues; whitespace is skipped, letters are upper-cased; the letters A-Y are accepted
    /// (B, J, O, U, X read as alanine, as in the reference); Z and non-letters are rejected (the reference fails on them).</param>
    /// <param name="disorderPrior">Prior probability of disorder, strictly between 0 and 1 (default 0.53 as JRONN; the original RONN program documents 0.5).</param>
    /// <exception cref="ArgumentException">The sequence is shorter than <see cref="RonnMinimumLength"/> or contains a character RONN cannot read.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="disorderPrior"/> is not strictly between 0 and 1.</exception>
    public static RonnResult PredictRonn(string sequence, float disorderPrior = RonnDefaultDisorderPrior)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        if (!(disorderPrior > 0f && disorderPrior < 1f))
            throw new ArgumentOutOfRangeException(nameof(disorderPrior), disorderPrior, "The prior of disorder must lie strictly between 0 and 1.");
        var residues = sequence.Where(c => c > ' ').Select(char.ToUpperInvariant).ToArray();
        if (residues.Length < RonnMinimumLength)
            throw new ArgumentException($"RONN needs at least {RonnMinimumLength} residues.", nameof(sequence));
        var query = new short[residues.Length];
        for (int i = 0; i < query.Length; i++)
        {
            char c = residues[i];
            if (c < 'A' || c > 'Y') throw new ArgumentException($"RONN cannot read the character '{c}' at position {i}.", nameof(sequence));
            query[i] = RonnIndex[c - 'A'];
        }

        var perModel = new float[RonnModelCount][];
        Parallel.For(0, RonnModelCount, m => perModel[m] = RonnModelScores(query, RonnModels.Value[m], RonnThresholds[m], disorderPrior));

        // ORonn.addScore / getMeanScores: ten float arrays summed in model order, divided by 10 in float.
        var sum = perModel[0];
        for (int m = 1; m < RonnModelCount; m++)
            for (int i = 0; i < sum.Length; i++) sum[i] += perModel[m][i];
        var scores = new double[sum.Length];
        var disordered = new bool[sum.Length];
        var regions = new List<DomainInterval>();
        int runStart = -1;
        for (int i = 0; i < sum.Length; i++)
        {
            float mean = sum[i] / RonnModelCount;
            scores[i] = mean;
            disordered[i] = (float)(Math.Floor(mean * 100.0 + 0.5) / 100.0) > 0.5f;
            if (disordered[i] && runStart < 0) runStart = i;
            else if (!disordered[i] && runStart >= 0) { regions.Add(new DomainInterval(runStart, i)); runStart = -1; }
        }
        if (runStart >= 0) regions.Add(new DomainInterval(runStart, sum.Length));
        return new RonnResult(scores, disordered, regions);
    }

    // ORonnModel.detect(): window scores in float, the posterior of disorder of each window spread over its 19 residues and averaged.
    private static float[] RonnModelScores(short[] query, RonnModel model, float[] threshold, float disorder)
    {
        int n = query.Length;
        float mu0 = threshold[0], mu1 = threshold[1], sigma0 = threshold[2], sigma1 = threshold[3];
        var z = new float[n][];
        var q = new int[n];
        for (int i = 0; i < n; i++) z[i] = new float[RonnWindow];
        // At most 19 windows cover one residue (the reference allocates maxR = 110 columns).
        var rho = RonnBlosum;
        for (int s = 0; s <= n - RonnWindow; s++)
        {
            float est = 0f;
            for (int d = 0; d < model.Prototypes.Length; d++)
            {
                var db = model.Prototypes[d];
                int maxScore = -1000000, maxIdx = 0;
                for (int dr = 0; dr <= db.Length - RonnWindow; dr++)
                {
                    int rho1 = 0;
                    for (int r = 0; r < RonnWindow; r++) rho1 += rho[query[s + r] * 20 + db[dr + r]];
                    if (rho1 > maxScore) { maxScore = rho1; maxIdx = dr; }
                }
                int rho0 = 0;
                for (int r = 0; r < RonnWindow; r++) rho0 += rho[db[maxIdx + r] * 20 + db[maxIdx + r]];
                float ratio = ((float)maxScore - (float)rho0) / (float)rho0;
                est = (float)(est + model.Weights[d] * Math.Exp(ratio));
            }

            float dOrder = est - mu0, dDisorder = est - mu1;
            float fOrder = (float)(Math.Exp(-0.5 * ((double)dOrder * dOrder) / sigma0) / (Math.Sqrt(6.28) * sigma0));
            float fDisorder = (float)(Math.Exp(-0.5 * ((double)dDisorder * dDisorder) / sigma1) / (Math.Sqrt(6.28) * sigma1));
            float pDisorder = (float)(disorder * fDisorder / ((1.0 - disorder) * fOrder + disorder * fDisorder));
            for (int r = s; r < s + RonnWindow; r++) z[r][q[r]++] = pDisorder;
        }

        var scores = new float[n];
        for (int i = 0; i < n; i++)
        {
            float est = 0f;
            for (int r = 0; r < q[i]; r++) est += z[i][r];
            scores[i] = est / q[i];
        }
        return scores;
    }
}
