using System.Globalization;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Analysis;

// PSIPRED 4.1 single-sequence secondary-structure prediction (Jones 1999 J Mol Biol 292:195-202; Buchan & Jones 2019 Nucleic Acids Res 47:W402), the
// secondary-structure input of DisoMine. Port of the three programs the b2bTools DisoMine runs (runpsipred_single): seq2mtx (pseudo-PSSM of one
// sequence: BLOSUM62 x 100), psipred (sspred_avpred.c: three trained networks, outputs averaged with the confidence weights of the first pass)
// and psipass2 (sspred_hmulti.c: the second, filtering network, then the singleton filters). The source is the public repository
// https://github.com/psipred/psipred (GPL-3); the weight files (weights.dat, weights.dat2, weights.dat3, weights_p2.dat of its data/ directory,
// plain text, 6 MB each) are not bundled: the caller supplies them (PsipredNetworks.LoadFromDirectory), as for ESpritz.
//
// The arithmetic is the C program's: single-precision activations and accumulations in the same order, expf, the first-pass output written with
// "%6.3f" and read back (so the second network sees three-decimal values), the confidence weights in double as `2.0 * MAX(...)` is. The result
// equals the programs compiled from the repository source (TestData/Disorder/psipred_oracle.tsv).
public static partial class DisorderPredictor
{
    /// <summary>Per-residue output of PSIPRED: the state string and the three class probabilities as the program prints them (three decimals).</summary>
    /// <param name="Sequence">The upper-case sequence that was predicted.</param>
    /// <param name="States">One of <c>C</c> (coil), <c>H</c> (helix), <c>E</c> (strand) per residue.</param>
    /// <param name="Coil">Probability of coil.</param>
    /// <param name="Helix">Probability of helix.</param>
    /// <param name="Strand">Probability of strand.</param>
    public sealed record PsipredResult(string Sequence, string States, double[] Coil, double[] Helix, double[] Strand);

    /// <summary>
    /// The trained PSIPRED networks: three first-pass networks (<c>weights.dat</c>, <c>.dat2</c>, <c>.dat3</c>) and the second-pass network
    /// (<c>weights_p2.dat</c>), read from the caller's copy of the PSIPRED <c>data/</c> directory.
    /// </summary>
    public sealed class PsipredNetworks
    {
        internal const int Window = 17;
        internal const int PerResidue = 41;
        internal const int ConvWidth = 9;
        internal const int ConvDepth = 45;
        internal const int InputCount = (2 * Window + 1) * PerResidue;                       // 1435
        internal const int ConvCount = ConvDepth * ((2 * Window + 1) - ConvWidth + 1);       // 1215
        internal const int HiddenCount = 40;
        internal const int OutputCount = 3;
        internal const int Total = InputCount + ConvCount + HiddenCount + OutputCount;       // 2693
        internal const int ConvFanIn = ConvWidth * PerResidue;                               // 369

        internal const int Window2 = 7;
        internal const int PerResidue2 = 4;
        internal const int Inputs2 = (2 * Window2 + 1) * PerResidue2 + 3 + 1;                // 64
        internal const int Hidden2 = 25;

        internal sealed class FirstPassNetwork
        {
            internal float[] Conv = new float[ConvCount * ConvFanIn];
            internal float[] Hidden = new float[HiddenCount * ConvCount];
            internal float[] Output = new float[OutputCount * HiddenCount];
            internal float[] Bias = new float[ConvCount + HiddenCount + OutputCount];
        }

        internal sealed class SecondPassNetwork
        {
            internal float[] Hidden = new float[Hidden2 * Inputs2];
            internal float[] Output = new float[OutputCount * Hidden2];
            internal float[] Bias = new float[Hidden2 + OutputCount];
        }

        internal FirstPassNetwork[] FirstPass { get; }
        internal SecondPassNetwork SecondPass { get; }

        private PsipredNetworks(FirstPassNetwork[] first, SecondPassNetwork second)
        {
            FirstPass = first;
            SecondPass = second;
        }

        /// <summary>Reads the four weight files.</summary>
        /// <param name="firstPassFiles">The first-pass files in the order given to <c>psipred</c> (<c>weights.dat</c>, <c>weights.dat2</c>, <c>weights.dat3</c>); at least one.</param>
        /// <param name="secondPassFile"><c>weights_p2.dat</c>.</param>
        /// <exception cref="ArgumentException">No first-pass file.</exception>
        /// <exception cref="FormatException">A file has too few or too many numbers.</exception>
        public static PsipredNetworks Load(IReadOnlyList<string> firstPassFiles, string secondPassFile)
        {
            ArgumentNullException.ThrowIfNull(firstPassFiles);
            ArgumentException.ThrowIfNullOrEmpty(secondPassFile);
            if (firstPassFiles.Count == 0) throw new ArgumentException("At least one first-pass weight file is required.", nameof(firstPassFiles));
            var first = firstPassFiles.Select(ReadFirstPass).ToArray();
            return new PsipredNetworks(first, ReadSecondPass(secondPassFile));
        }

        /// <summary>Reads <c>weights.dat</c>, <c>weights.dat2</c>, <c>weights.dat3</c> and <c>weights_p2.dat</c> from a PSIPRED <c>data/</c> directory.</summary>
        /// <exception cref="ArgumentException"><paramref name="directory"/> is null or empty.</exception>
        /// <exception cref="FileNotFoundException">A file is missing.</exception>
        public static PsipredNetworks LoadFromDirectory(string directory)
        {
            ArgumentException.ThrowIfNullOrEmpty(directory);
            return Load(new[] { "weights.dat", "weights.dat2", "weights.dat3" }.Select(f => Path.Combine(directory, f)).ToArray(),
                Path.Combine(directory, "weights_p2.dat"));
        }

        private static FirstPassNetwork ReadFirstPass(string path)
        {
            var values = new WeightReader(path);
            var net = new FirstPassNetwork();
            values.Fill(net.Conv);
            values.Fill(net.Hidden);
            values.Fill(net.Output);
            values.Fill(net.Bias);
            values.ExpectEnd();
            return net;
        }

        private static SecondPassNetwork ReadSecondPass(string path)
        {
            var values = new WeightReader(path);
            var net = new SecondPassNetwork();
            values.Fill(net.Hidden);
            values.Fill(net.Output);
            values.Fill(net.Bias);
            values.ExpectEnd();
            return net;
        }

        // Whitespace-separated decimal numbers; each is parsed as a double and stored as a float (`weight[i][j] = read_wt(ifp)`).
        private sealed class WeightReader
        {
            private readonly string _path;
            private readonly string _text;
            private int _pos;

            internal WeightReader(string path)
            {
                _path = path;
                _text = File.ReadAllText(path);
            }

            internal void Fill(float[] target)
            {
                for (int i = 0; i < target.Length; i++)
                {
                    while (_pos < _text.Length && char.IsWhiteSpace(_text[_pos])) _pos++;
                    int start = _pos;
                    while (_pos < _text.Length && !char.IsWhiteSpace(_text[_pos])) _pos++;
                    if (start == _pos) throw new FormatException($"'{_path}': truncated weight file (expected more numbers).");
                    if (!double.TryParse(_text.AsSpan(start, _pos - start), NumberStyles.Float, CultureInfo.InvariantCulture, out double v))
                        throw new FormatException($"'{_path}': '{_text.AsSpan(start, _pos - start)}' is not a number.");
                    target[i] = (float)v;
                }
            }

            internal void ExpectEnd()
            {
                while (_pos < _text.Length && char.IsWhiteSpace(_text[_pos])) _pos++;
                if (_pos < _text.Length) throw new FormatException($"'{_path}': more numbers than the network has weights.");
            }
        }
    }

    // seq2mtx: rescodes = "ARNDCQEGHILKMFPSTWYVBZX" (ProteinAligner.Labels without the stop column) and its own BLOSUM62 copy, which is the canonical
    // matrix except two cells: C-C is 10 (canonical 9) and X-X is 4 (canonical -1) (checked cell by cell against seq2mtx.c, 529 cells).
    private const string Seq2MtxResidues = "ARNDCQEGHILKMFPSTWYVBZX";
    // ncbicodes = "XAXCDEFGHIKLMNPQRSTVWXYXXX": the profile columns, in the order the programs read them (X = -32768 filler).
    private const string Seq2MtxColumns = "ACDEFGHIKLMNPQRSTVWY";
    // psipred's one-letter -> network residue code (ALA..VAL = 0..19, other = 20): "ARNDCQEGHILKMFPSTWYV" order of the enum aacodes.
    private const string PsipredResidueCodes = "ARNDCQEGHILKMFPSTWYV";

    private static int Seq2MtxScore(char a, char b)
    {
        if (a == 'C' && b == 'C') return 10;
        if (a == 'X' && b == 'X') return 4;
        return ProteinAligner.Score(a, b);
    }

    // seq2mtx's aanum: B -> row 20, Z -> 21, everything else that is not one of the 20 residues or B, Z -> X (22); the 20 follow Seq2MtxResidues.
    private static char Seq2MtxResidue(char c) => c == 'B' || c == 'Z' || Seq2MtxResidues.Contains(c) && c != 'X' ? c : 'X';

    /// <summary>
    /// PSIPRED first pass (<c>seq2mtx</c> + <c>psipred weights.dat weights.dat2 weights.dat3</c>): the probabilities of coil, helix and strand averaged over
    /// the networks with the weights <c>2 max + min - sum</c> of each network's outputs, printed with three decimals; the states are the argmax (ties to coil).
    /// </summary>
    /// <param name="sequence">Protein sequence of 5 to 9999 letters (case-insensitive; whitespace is skipped). Letters outside the 20 amino acids read as the
    /// matrix row of <c>B</c>, <c>Z</c> or <c>X</c> exactly as <c>seq2mtx</c> does.</param>
    /// <param name="networks">The weight files (<see cref="PsipredNetworks.LoadFromDirectory"/>).</param>
    /// <exception cref="ArgumentException">The sequence is shorter than 5 or not shorter than 10000 letters, or contains a character that is not a letter.</exception>
    public static PsipredResult PredictPsipredFirstPass(string sequence, PsipredNetworks networks)
    {
        ArgumentNullException.ThrowIfNull(networks);
        string seq = CleanPsipredSequence(sequence);
        var pass1 = RunPsipredFirstPass(seq, networks);
        return new PsipredResult(seq, pass1.States, pass1.Scores[0], pass1.Scores[1], pass1.Scores[2]);
    }

    /// <summary>
    /// PSIPRED single-sequence prediction (<c>runpsipred_single</c>): <see cref="PredictPsipredFirstPass"/> followed by <c>psipass2 weights_p2.dat iterations dca dcb</c>.
    /// The returned probabilities are the three columns of the <c>.ss2</c> file (three decimals) - the values DisoMine reads.
    /// </summary>
    /// <param name="sequence">See <see cref="PredictPsipredFirstPass"/>.</param>
    /// <param name="networks">The weight files.</param>
    /// <param name="iterations"><c>psipass2</c> iteration count (the script uses 1); the loop stops early when the states no longer change.</param>
    /// <param name="coilHelixBias"><c>DCA</c> of psipass2 (the script uses 1.0), single precision as in the program.</param>
    /// <param name="coilStrandBias"><c>DCB</c> of psipass2 (the script uses 1.0).</param>
    /// <exception cref="ArgumentException">See <see cref="PredictPsipredFirstPass"/>.</exception>
    public static PsipredResult PredictPsipred(string sequence, PsipredNetworks networks, int iterations = 1, double coilHelixBias = 1.0, double coilStrandBias = 1.0)
    {
        ArgumentNullException.ThrowIfNull(networks);
        ArgumentGuard.ThrowIfNotFinite(coilHelixBias);
        ArgumentGuard.ThrowIfNotFinite(coilStrandBias);
        string seq = CleanPsipredSequence(sequence);
        var pass1 = RunPsipredFirstPass(seq, networks);
        var (states, scores) = RunPsipredSecondPass(seq, pass1.Scores, networks.SecondPass, iterations, (float)coilHelixBias, (float)coilStrandBias);
        return new PsipredResult(seq, states, scores[0], scores[1], scores[2]);
    }

    private static string CleanPsipredSequence(string sequence)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        var letters = new List<char>(sequence.Length);
        foreach (char c in sequence)
        {
            if (char.IsWhiteSpace(c)) continue;
            char up = SequenceCase.ToUpperAscii(c);
            if (up is < 'A' or > 'Z') throw new ArgumentException($"PSIPRED accepts letters only; found '{c}'.", nameof(sequence));
            letters.Add(up);
        }
        if (letters.Count < 5) throw new ArgumentException("PSIPRED (seq2mtx) needs at least 5 residues.", nameof(sequence));
        if (letters.Count >= 10000) throw new ArgumentException("PSIPRED handles fewer than 10000 residues.", nameof(sequence));
        return new string(letters.ToArray());
    }

    // The profile of seq2mtx: BLOSUM62 row of the residue x 100 for the 20 columns the programs read (ints).
    private static int[][] Seq2MtxProfile(string seq)
    {
        var profile = new int[seq.Length][];
        for (int i = 0; i < seq.Length; i++)
        {
            char row = Seq2MtxResidue(seq[i]);
            profile[i] = new int[20];
            for (int a = 0; a < 20; a++) profile[i][a] = Seq2MtxScore(row, Seq2MtxColumns[a]) * 100;
        }
        return profile;
    }

    // printf("%6.3f"): the exact value of the float, rounded half to even at three decimals (m / 1000 is the double nearest to the printed decimal).
    private static double PrintedThreeDecimals(float value) => Math.Round((double)value, 3, MidpointRounding.ToEven);

    private static (string States, double[][] Scores) RunPsipredFirstPass(string seq, PsipredNetworks networks)
    {
        int n = seq.Length;
        // Column order of the program's `profile[j][...]`: ALA, ARG, ... = the enum order of "ARNDCQEGHILKMFPSTWYV"; the matrix text is read in
        // the ncbi order and mapped by the sscanf of getmtx, so a profile row is indexed by the enum code.
        var mtx = Seq2MtxProfile(seq);
        var profile = new int[n][];
        for (int i = 0; i < n; i++)
        {
            profile[i] = new int[20];
            for (int a = 0; a < 20; a++) profile[i][PsipredResidueCodes.IndexOf(Seq2MtxColumns[a])] = mtx[i][a];
        }
        var codes = new int[n];
        for (int i = 0; i < n; i++) codes[i] = PsipredResidueCodes.IndexOf(seq[i]) is var c && c >= 0 ? c : 20;

        var avout = new float[n][];
        var confsum = new float[n];
        for (int i = 0; i < n; i++) avout[i] = new float[3];
        var activation = new float[PsipredNetworks.Total];

        foreach (var net in networks.FirstPass)
        {
            for (int pos = 0; pos < n; pos++)
            {
                Array.Clear(activation, 0, PsipredNetworks.InputCount);
                for (int j = -PsipredNetworks.Window; j <= PsipredNetworks.Window; j++)
                {
                    int slot = (j + PsipredNetworks.Window) * PsipredNetworks.PerResidue;
                    if (j + pos >= 0 && j + pos < n)
                    {
                        for (int aa = 0; aa < 20; aa++) activation[slot + aa] = (float)(profile[j + pos][aa] / 1000.0);
                        int code = codes[j + pos];
                        if (code < 20) activation[slot + 20 + code] = 1.0f;
                        else activation[slot + 40] = 1.0f;
                    }
                    else activation[slot + 40] = 1.0f;
                }
                ComputeFirstPass(net, activation);
                float c0 = activation[PsipredNetworks.Total - 3], c1 = activation[PsipredNetworks.Total - 2], c2 = activation[PsipredNetworks.Total - 1];
                float conf = (float)(2.0 * Math.Max(Math.Max(c0, c1), c2) + Math.Min(Math.Min(c0, c1), c2) - c0 - c1 - c2);
                avout[pos][0] += conf * c0;
                avout[pos][1] += conf * c1;
                avout[pos][2] += conf * c2;
                confsum[pos] += conf;
            }
        }

        var states = new char[n];
        var scores = new[] { new double[n], new double[n], new double[n] };
        for (int pos = 0; pos < n; pos++)
        {
            for (int k = 0; k < 3; k++)
            {
                avout[pos][k] /= confsum[pos];
                scores[k][pos] = PrintedThreeDecimals(avout[pos][k]);
            }
            if (avout[pos][1] > Math.Max(avout[pos][0], avout[pos][2])) states[pos] = 'H';
            else if (avout[pos][2] > Math.Max(avout[pos][0], avout[pos][1])) states[pos] = 'E';
            else states[pos] = 'C';
        }
        return (new string(states), scores);
    }

    private static void ComputeFirstPass(PsipredNetworks.FirstPassNetwork net, float[] activation)
    {
        const int InputCount = PsipredNetworks.InputCount;
        for (int k = 0; k < PsipredNetworks.ConvCount; k++)
        {
            float acc = net.Bias[k];
            int start = k * PsipredNetworks.PerResidue / PsipredNetworks.ConvDepth;
            int w = k * PsipredNetworks.ConvFanIn;
            for (int j = 0; j < PsipredNetworks.ConvFanIn; j++) acc += activation[start + j] * net.Conv[w + j];
            activation[InputCount + k] = acc < 0.0f ? 0.0f : acc;
        }
        for (int h = 0; h < PsipredNetworks.HiddenCount; h++)
        {
            float acc = net.Bias[PsipredNetworks.ConvCount + h];
            int w = h * PsipredNetworks.ConvCount;
            for (int j = 0; j < PsipredNetworks.ConvCount; j++) acc += activation[InputCount + j] * net.Hidden[w + j];
            activation[InputCount + PsipredNetworks.ConvCount + h] = acc < 0.0f ? 0.0f : acc;
        }
        int hiddenStart = InputCount + PsipredNetworks.ConvCount;
        for (int o = 0; o < PsipredNetworks.OutputCount; o++)
        {
            float acc = net.Bias[PsipredNetworks.ConvCount + PsipredNetworks.HiddenCount + o];
            int w = o * PsipredNetworks.HiddenCount;
            for (int j = 0; j < PsipredNetworks.HiddenCount; j++) acc += activation[hiddenStart + j] * net.Output[w + j];
            activation[hiddenStart + PsipredNetworks.HiddenCount + o] = 1.0f / (1.0f + MathF.Exp(-acc));
        }
    }

    private static (string States, double[][] Scores) RunPsipredSecondPass(string seq, double[][] firstPass, PsipredNetworks.SecondPassNetwork net,
        int iterations, float dca, float dcb)
    {
        int n = seq.Length;
        // getss reads the three-decimal text of the .ss file as floats: the value is the nearest float of the decimal.
        // `sscanf("%f")` of "0.388" is the float nearest to the decimal, not the float of the nearest double: parse the printed text.
        var profile = new float[n][];
        for (int i = 0; i < n; i++)
        {
            profile[i] = new float[3];
            for (int k = 0; k < 3; k++)
                profile[i][k] = float.Parse(firstPass[k][i].ToString("R", CultureInfo.InvariantCulture), NumberStyles.Float, CultureInfo.InvariantCulture);
        }

        var activation = new float[PsipredNetworks.Inputs2 + PsipredNetworks.Hidden2 + PsipredNetworks.OutputCount];
        const int perRes = PsipredNetworks.PerResidue2;
        const int win = PsipredNetworks.Window2;
        int niters = Math.Max(iterations, 1);
        var predsst = new char[n];
        var lastpreds = new char[n];
        var scoreC = new float[n];
        var scoreH = new float[n];
        var scoreE = new float[n];
        do
        {
            Array.Copy(predsst, lastpreds, n);
            float avC = 0, avH = 0, avE = 0;
            for (int i = 0; i < n; i++)
            {
                avC += profile[i][0];
                avH += profile[i][1];
                avE += profile[i][2];
            }
            avC /= n;
            avH /= n;
            avE /= n;
            for (int pos = 0; pos < n; pos++)
            {
                Array.Clear(activation, 0, PsipredNetworks.Inputs2);
                activation[(2 * win + 1) * perRes] = avC;
                activation[(2 * win + 1) * perRes + 1] = avH;
                activation[(2 * win + 1) * perRes + 2] = avE;
                activation[(2 * win + 1) * perRes + 3] = (float)Math.Log((double)n);
                for (int j = -win; j <= win; j++)
                {
                    int slot = (j + win) * perRes;
                    if (j + pos >= 0 && j + pos < n)
                        for (int aa = 0; aa < 3; aa++) activation[slot + aa] = profile[j + pos][aa];
                    else activation[slot + 3] = 1.0f;
                }
                ComputeSecondPass(net, activation);
                float c = activation[activation.Length - 3], h = activation[activation.Length - 2], e = activation[activation.Length - 1];
                char pred;
                if (c > dca * h && c > dcb * e) pred = 'C';
                else if (dca * h > c && dca * h > dcb * e) pred = 'H';
                else pred = 'E';
                predsst[pos] = pred;
                scoreC[pos] = c;
                scoreH[pos] = h;
                scoreE[pos] = e;
            }
            for (int pos = 0; pos < n; pos++)
            {
                profile[pos][0] = scoreC[pos];
                profile[pos][1] = scoreH[pos];
                profile[pos][2] = scoreE[pos];
            }
        } while (!predsst.AsSpan().SequenceEqual(lastpreds) && --niters > 0);

        var conf = new float[n];
        for (int pos = 0; pos < n; pos++)
            conf[pos] = 2 * Math.Max(Math.Max(scoreC[pos], scoreH[pos]), scoreE[pos]) - (scoreC[pos] + scoreH[pos] + scoreE[pos])
                + Math.Min(Math.Min(scoreC[pos], scoreH[pos]), scoreE[pos]);

        // Filter remaining singleton helix/strand assignments (in place, in order, as the program does).
        for (int pos = 0; pos < n; pos++)
            if (pos > 0 && pos < n - 1 && predsst[pos] != 'C' && predsst[pos - 1] == predsst[pos + 1] && conf[pos] < 0.5 * (conf[pos - 1] + conf[pos + 1]))
                predsst[pos] = predsst[pos - 1];
        for (int pos = 0; pos < n; pos++)
        {
            if (pos > 0 && pos < n - 1 && predsst[pos - 1] == 'C' && predsst[pos] != predsst[pos + 1]) predsst[pos] = 'C';
            if (pos > 0 && pos < n - 1 && predsst[pos + 1] == 'C' && predsst[pos] != predsst[pos - 1]) predsst[pos] = 'C';
        }

        var scores = new[] { new double[n], new double[n], new double[n] };
        for (int pos = 0; pos < n; pos++)
        {
            scores[0][pos] = PrintedThreeDecimals(scoreC[pos]);
            scores[1][pos] = PrintedThreeDecimals(scoreH[pos]);
            scores[2][pos] = PrintedThreeDecimals(scoreE[pos]);
        }
        return (new string(predsst), scores);
    }

    private static void ComputeSecondPass(PsipredNetworks.SecondPassNetwork net, float[] activation)
    {
        const int inputs = PsipredNetworks.Inputs2;
        for (int h = 0; h < PsipredNetworks.Hidden2; h++)
        {
            float acc = net.Bias[h];
            int w = h * inputs;
            for (int j = 0; j < inputs; j++) acc += activation[j] * net.Hidden[w + j];
            activation[inputs + h] = acc < 0.0f ? 0.0f : acc;
        }
        for (int o = 0; o < PsipredNetworks.OutputCount; o++)
        {
            float acc = net.Bias[PsipredNetworks.Hidden2 + o];
            int w = o * PsipredNetworks.Hidden2;
            for (int j = 0; j < PsipredNetworks.Hidden2; j++) acc += activation[inputs + j] * net.Output[w + j];
            activation[inputs + PsipredNetworks.Hidden2 + o] = 1.0f / (1.0f + MathF.Exp(-acc));
        }
    }
}
