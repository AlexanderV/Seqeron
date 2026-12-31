using System.Globalization;
using System.Numerics;

namespace Seqeron.Genomics.Analysis;

// The programs of DISOPRED 3.1 and the Perl glue of run_disopred.pl; see DisorderPredictor.Disopred3.cs.
public static partial class DisorderPredictor
{
    /// <summary>The nine trained-data files of the DISOPRED 3.1 <c>data/</c> directory and the nearest-neighbour library (<c>dso_lib</c>), loaded.</summary>
    public sealed class Disopred3Data
    {
        internal float Nbias, Mbias, Cbias, FilterBias;
        internal double[] Nweights = [], Mweights = [], Cweights = [], FilterWeights = [], Gain = [], Offset = [], Thresholds = [];
        internal D3Net Neural = null!, Combination = null!;
        internal LibSvmClassifier ProteinBinding = null!;
        internal D3Entry[] Library = [];

        /// <summary>Number of usable entries of the nearest-neighbour library.</summary>
        public int LibraryEntries => Library.Length;

        /// <summary>
        /// Reads <c>Nweights.dat</c>, <c>Mweights.dat</c>, <c>Cweights.dat</c>, <c>2weights.dat</c>, <c>linScale.dat</c>, <c>weights.dat.nmr_nonpdb</c>,
        /// <c>weights_comb.dat</c>, <c>ProtBind_IDR_Model.dat</c> and <c>dso.lst</c> from <paramref name="dataDirectory"/> and the <c>.dso</c> files it lists from
        /// <paramref name="libraryDirectory"/> (the <c>DSO_LIB_PATH</c> of the programs).
        /// </summary>
        /// <param name="dataDirectory">The <c>data/</c> directory of the DISOPRED distribution.</param>
        /// <param name="libraryDirectory">The directory with the <c>.dso</c> files.</param>
        /// <param name="libraryList">The library list (default <c>dso.lst</c> in <paramref name="dataDirectory"/>).</param>
        /// <exception cref="FileNotFoundException">A data file or a listed library file is missing.</exception>
        /// <exception cref="FormatException">A file is malformed or has fewer numbers than the network needs.</exception>
        public static Disopred3Data Load(string dataDirectory, string libraryDirectory, string? libraryList = null)
        {
            ArgumentException.ThrowIfNullOrWhiteSpace(dataDirectory);
            ArgumentException.ThrowIfNullOrWhiteSpace(libraryDirectory);
            string F(string name) => Path.Combine(dataDirectory, name);
            var d = new Disopred3Data();
            (d.Nbias, d.Nweights) = ReadLinearWeights(F("Nweights.dat"), 315);
            (d.Mbias, d.Mweights) = ReadLinearWeights(F("Mweights.dat"), 300);
            (d.Cbias, d.Cweights) = ReadLinearWeights(F("Cweights.dat"), 315);
            (d.FilterBias, d.FilterWeights) = ReadLinearWeights(F("2weights.dat"), 15);
            var scale = ReadNumbers(F("linScale.dat"), 50);
            d.Gain = scale[..20];
            d.Offset = scale[20..40];
            d.Thresholds = scale[40..50];
            d.Neural = D3Net.Load(F("weights.dat.nmr_nonpdb"), 15 * 21 + 22, 55);
            d.Combination = D3Net.Load(F("weights_comb.dat"), 15 * 4, 15);
            using (var reader = new StreamReader(F("ProtBind_IDR_Model.dat")))
                d.ProteinBinding = LibSvmClassifier.Parse(reader, "ProtBind_IDR_Model.dat");
            d.Library = ReadLibrary(libraryList ?? F("dso.lst"), libraryDirectory);
            return d;
        }
    }

    private static double[] ReadNumbers(string path, int count)
    {
        var tokens = File.ReadAllText(path).Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
        if (tokens.Length < count) throw new FormatException($"'{path}': {count} numbers expected, found {tokens.Length}.");
        var values = new double[count];
        for (int i = 0; i < count; i++)
            if (!double.TryParse(tokens[i], NumberStyles.Float, CultureInfo.InvariantCulture, out values[i]))
                throw new FormatException($"'{path}': '{tokens[i]}' is not a number.");
        return values;
    }

    // read_weight(file, bias, size) of weights.cpp: the bias (a float) then the weights.
    private static (float Bias, double[] Weights) ReadLinearWeights(string path, int size)
    {
        var values = ReadNumbers(path, size + 1);
        return (float.Parse(File.ReadAllText(path).Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries)[0], NumberStyles.Float, CultureInfo.InvariantCulture), values[1..]);
    }

    /// <summary>The two-output feed-forward network of diso_neu_net and combine (float arithmetic, logistic units, one hidden layer).</summary>
    internal sealed class D3Net
    {
        private readonly int _in, _hid;
        private readonly float[] _w1, _w2, _bias;

        private D3Net(int input, int hidden, float[] w1, float[] w2, float[] bias)
        {
            (_in, _hid, _w1, _w2, _bias) = (input, hidden, w1, w2, bias);
        }

        // load_wts: hidden-unit weights (all inputs, unit by unit), output-unit weights, then the hidden and output biases; "%lf" stored as float.
        internal static D3Net Load(string path, int input, int hidden)
        {
            var v = ReadNumbers(path, hidden * input + 2 * hidden + hidden + 2);
            var f = v.Select(x => (float)x).ToArray();
            int end1 = hidden * input;
            int end2 = end1 + 2 * hidden;
            return new D3Net(input, hidden, f[..end1], f[end1..end2], f[end2..(end2 + hidden + 2)]);
        }

        internal float[] Run(float[] x)
        {
            var act = new float[_hid];
            for (int h = 0; h < _hid; h++)
            {
                float net = _bias[h];
                for (int j = 0; j < _in; j++) net += x[j] * _w1[h * _in + j];
                act[h] = Logistic(net);
            }
            var output = new float[2];
            for (int o = 0; o < 2; o++)
            {
                float net = _bias[_hid + o];
                for (int j = 0; j < _hid; j++) net += act[j] * _w2[o * _hid + j];
                output[o] = Logistic(net);
            }
            return output;
        }

        private static float Logistic(float x) => 1.0f / (1.0f + (float)Math.Exp(-x));
    }

    internal sealed record D3Entry(string Id, int[] Residue, bool[] Disordered, int[][] Profile);

    // diso_neighb aanum: A..Z -> network residue code (ARNDCQEGHILKMFPSTWYV = 0..19, other 20)
    private static readonly int[] D3Aanum = [20, 0, 20, 4, 3, 6, 13, 7, 8, 9, 20, 11, 10, 12, 2, 20, 14, 5, 1, 15, 16, 20, 19, 17, 20, 18, 20];

    private static int AanumOf(char c)
    {
        if (c is >= 'A' and <= 'Z') return D3Aanum[c - 'A' + 1];
        if (c is >= 'a' and <= 'z') return D3Aanum[c - 'a' + 1];
        return 20;
    }

    // read_dat of diso_neighb.c: dso.lst names (a token starting with '#' is skipped), <library>/<name>.dso, header "id len N", one line per residue
    // (residue at column 5 ('-' = gap), disorder flag at column 7 ('.' = ordered), 20 integers from column 15). Files with a different residue count are dropped.
    private static D3Entry[] ReadLibrary(string listPath, string libraryDirectory)
    {
        var entries = new List<D3Entry>();
        foreach (string id in File.ReadAllText(listPath).Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries))
        {
            if (id[0] == '#') continue;
            string path = Path.Combine(libraryDirectory, id + ".dso");
            if (!File.Exists(path)) throw new FileNotFoundException($"Cannot open DSO file '{path}'.", path);
            var lines = File.ReadAllLines(path);
            var head = lines.Length > 0 ? lines[0].Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries) : [];
            if (head.Length < 3 || !int.TryParse(head[2], NumberStyles.Integer, CultureInfo.InvariantCulture, out int count) || count < 0)
                throw new FormatException($"'{path}': the header must read 'id length N'.");
            int rows = lines.Length - 1;
            var residue = new int[rows];
            var disordered = new bool[rows];
            var profile = new int[rows][];
            for (int i = 0; i < rows; i++)
            {
                string line = lines[i + 1];
                var consensus = line.Length > 15 ? line[15..].Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries) : [];
                if (consensus.Length < D3Aa || line.Length < 8) throw new FormatException($"'{path}': bad consensus record at line {i + 2}.");
                profile[i] = new int[D3Aa];
                for (int a = 0; a < D3Aa; a++)
                    if (!int.TryParse(consensus[a], NumberStyles.Integer, CultureInfo.InvariantCulture, out profile[i][a]))
                        throw new FormatException($"'{path}': bad consensus record at line {i + 2}.");
                if (line[5] == '-') { residue[i] = 20; disordered[i] = false; }
                else { residue[i] = AanumOf(line[5]); disordered[i] = line[7] != '.'; }
            }
            if (rows == count) entries.Add(new D3Entry(id, residue, disordered, profile));
        }
        return entries.ToArray();
    }

    // printf("%.<decimals>f") of a double: the exact binary value rounded half to even (what glibc prints); the text read back is m / 10^decimals.
    private static (BigInteger Scaled, bool Negative) FixedScaled(double x, int decimals)
    {
        long bits = BitConverter.DoubleToInt64Bits(x);
        bool negative = bits < 0;
        int exponent = (int)((bits >> 52) & 0x7FF);
        long mantissa = bits & 0xFFFFFFFFFFFFFL;
        if (exponent == 0) exponent++; else mantissa |= 1L << 52;
        exponent -= 1075;
        var scaled = new BigInteger(mantissa) * BigInteger.Pow(10, decimals);
        BigInteger n;
        if (exponent >= 0) n = scaled << exponent;
        else
        {
            var divisor = BigInteger.One << -exponent;
            n = BigInteger.DivRem(scaled, divisor, out var remainder);
            int cmp = (remainder << 1).CompareTo(divisor);
            if (cmp > 0 || (cmp == 0 && !n.IsEven)) n += 1;
        }
        return (n, negative);
    }

    // The number a program reads back from the text it printed with "%.<decimals>f": the double nearest to that decimal.
    private static double PrintedValue(double x, int decimals)
    {
        var (n, negative) = FixedScaled(x, decimals);
        double v = (double)n / Math.Pow(10, decimals);
        return negative ? -v : v;
    }

    // The same text read as a float (scanf "%f"): the float nearest to the decimal.
    private static float PrintedFloat(double x, int decimals)
    {
        var (n, negative) = FixedScaled(x, decimals);
        string digits = n.ToString(CultureInfo.InvariantCulture).PadLeft(decimals + 1, '0');
        string text = digits[..^decimals] + "." + digits[^decimals..];
        float v = float.Parse(text, CultureInfo.InvariantCulture);
        return negative ? -v : v;
    }

    /// <summary>The components and final predictions of DISOPRED 3.1, per residue (values as the programs print them).</summary>
    /// <param name="Sequence">The query sequence.</param>
    /// <param name="Disopred2Score">DISOPRED2 raw logistic score (three decimals): the column the combination network reads.</param>
    /// <param name="Disopred2SmoothedScore">DISOPRED2 score after the 15-wide smoothing filter (three decimals).</param>
    /// <param name="Disopred2Disordered">DISOPRED2 call at the requested false-positive rate (smoothed score at or above the threshold of <c>linScale.dat</c>).</param>
    /// <param name="NeuralNetworkScore">Window neural network: the output difference (two decimals), negative where the network calls the residue ordered.</param>
    /// <param name="NearestNeighbourScore">Nearest-neighbour similarity (integer, the program's units), negative where the nearest ordered window is better; the combination network reads it times 0.001.</param>
    /// <param name="DisorderScore">Combined DISOPRED3 disorder score in [0, 1] (two decimals).</param>
    /// <param name="Disordered">The program's call: score not below 0.5 (compare with <paramref name="ProteinBindingStates"/>, which uses the printed score).</param>
    /// <param name="ProteinBindingScore">Probability of protein binding for the residues whose printed disorder score is at least 0.5, otherwise <c>null</c> (two decimals).</param>
    /// <param name="ProteinBindingStates">One character per residue: <c>^</c> disordered and protein binding, <c>-</c> disordered, <c>.</c> ordered; empty when the protein-binding step was not requested.</param>
    public sealed record Disopred3Result(string Sequence, double[] Disopred2Score, double[] Disopred2SmoothedScore, bool[] Disopred2Disordered, double[] NeuralNetworkScore,
        int[] NearestNeighbourScore, double[] DisorderScore, bool[] Disordered, double?[] ProteinBindingScore, string ProteinBindingStates);

    /// <summary>
    /// DISOPRED 3.1: disorder (DISOPRED2 linear classifiers + window neural network + nearest-neighbour library, combined by a second network) and, optionally,
    /// protein-binding disordered residues (LIBSVM probability model on the profile window, region length and position, and composition).
    /// </summary>
    /// <param name="profile">The PSSM (<see cref="Disopred3Profile.Parse"/> of a PSI-BLAST <c>makemat</c> file, or <see cref="Disopred3Profile.FromSequence"/>).</param>
    /// <param name="data">The data directory and library (<see cref="Disopred3Data.Load"/>).</param>
    /// <param name="falsePositiveRate">Rate 1 to 10 (percent) of the DISOPRED2 call; the combined score does not depend on it (the default of run_disopred.pl is 5).</param>
    /// <param name="proteinBinding">Whether to run the protein-binding step.</param>
    /// <exception cref="ArgumentOutOfRangeException">The rate is outside 1 to 10.</exception>
    /// <exception cref="InvalidOperationException">The library has no usable entry.</exception>
    /// <remarks>
    /// Behaviours of the reference programs that the port keeps because the published weights were trained with them: (1) pred_dis.cpp reads one line too early
    /// (it skips twelve lines after the sequence, but the header has thirteen), so the first residue is scored on the last header line (all zeros for a
    /// <c>seq2mtx</c> profile) and every other residue on the profile row of the residue before it; the last row is never read; (2) the amino-acid composition
    /// inputs of the neural network are always zero (<c>seq[winpos] &lt; 20</c> compares an ASCII letter with 20); (3) the combination network reads the
    /// unsmoothed DISOPRED2 score (fourth column) and the nearest-neighbour score times 0.001, signed by the call; (4) the Perl feature builder takes the
    /// profile columns 1, 3-19, 21, 22 (the tryptophan column 20 is replaced by column 21) and puts the lysine entry before isoleucine in the composition;
    /// (5) a residue counts as disordered in the protein-binding step when the two-decimal printed score is at least 0.5, which can differ from the program's call
    /// for scores in [0.495, 0.5). The arithmetic of the DISOPRED2 step is C <c>long double</c> in the reference and <c>double</c> here (about 1e-16 relative).
    /// </remarks>
    public static Disopred3Result PredictDisopred3(Disopred3Profile profile, Disopred3Data data, int falsePositiveRate = 5, bool proteinBinding = true)
    {
        ArgumentNullException.ThrowIfNull(profile);
        ArgumentNullException.ThrowIfNull(data);
        ArgumentOutOfRangeException.ThrowIfLessThan(falsePositiveRate, 1);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(falsePositiveRate, 10);
        if (data.Library.Length == 0) throw new InvalidOperationException("The nearest-neighbour library has no usable entry.");
        int n = profile.Length;

        var (raw, smooth) = RunDisopred2(profile, data);
        var diso2 = raw.Select(v => PrintedValue(v, 3)).ToArray();
        var diso2Smooth = smooth.Select(v => PrintedValue(v, 3)).ToArray();
        bool[] diso2Call = smooth.Select(v => v >= data.Thresholds[falsePositiveRate - 1]).ToArray();

        var rows = profile.ReadProgramRows();
        var (nn, nnPrinted) = RunNeuralNetwork(rows, n, data);
        var neighbour = RunNeighbours(profile.Sequence, rows, data);

        // combine: the three text columns are read back (float), the nearest-neighbour score times 0.001, signed by the call
        var combined = new float[n][];
        for (int i = 0; i < n; i++)
        {
            float p2 = nnPrinted[i];
            float p3 = (float)((double)neighbour[i] * 0.001);        // the printed score times 0.001, sign included (the call flips it, which is odd-symmetric)
            combined[i] = [PrintedFloat(raw[i], 3), p2, p3];
        }
        var scoreText = new double[n];
        var call = new bool[n];
        var input = new float[15 * 4];
        for (int i = 0; i < n; i++)
        {
            Array.Clear(input);
            for (int j = -7; j <= 7; j++)
            {
                int o = (j + 7) * 4;
                if (j + i >= 0 && j + i < n)
                {
                    input[o] = combined[i + j][0];
                    input[o + 1] = combined[i + j][1];
                    input[o + 2] = combined[i + j][2];
                }
                else input[o + 3] = 1.0f;
            }
            var output = data.Combination.Run(input);
            float prec = (float)(0.5 + 0.5 * (output[1] - output[0]));
            call[i] = !(prec < 0.5);
            scoreText[i] = PrintedValue(prec, 2);
        }

        var pbScore = new double?[n];
        string states = "";
        if (proteinBinding)
        {
            var probabilities = RunProteinBinding(profile, scoreText, data);
            var sb = new System.Text.StringBuilder(n);
            for (int i = 0; i < n; i++)
            {
                if (scoreText[i] >= 0.5)
                {
                    pbScore[i] = PrintedValue(probabilities[i], 2);
                    sb.Append(probabilities[i] >= 0.5 ? '^' : '-');
                }
                else sb.Append('.');
            }
            states = sb.ToString();
        }
        return new Disopred3Result(profile.Sequence, diso2, diso2Smooth, diso2Call, nn, neighbour, scoreText, call, pbScore, states);
    }

    // ---- disopred2 (pred_dis.cpp) ----

    private static (double[] Raw, double[] Smoothed) RunDisopred2(Disopred3Profile profile, Disopred3Data w)
    {
        const double A = -2.01f, B = 1.63f, B2 = 2.1535f, M2 = 0.0783f, C2 = 0.104f;
        int plen = profile.Length;
        // row positions of the C++ reader: 12 getline calls after the sequence characters leave the stream on header line 13 (0-based) of the file.
        int[] unarrOf = [0, 14, 11, 2, 1, 13, 3, 5, 6, 7, 9, 8, 10, 4, 12, 15, 16, 18, 19, 17];   // darr row (ala, arg, asn ...) -> index among the 20 kept columns
        var darr = new float[D3Aa][];
        for (int k = 0; k < D3Aa; k++) darr[k] = new float[plen];
        float temp = 0;
        var kept = new float[D3Aa];
        for (int i = 0; i < plen; i++)
        {
            var tokens = profile.Lines[13 + i].Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
            bool failed = false;
            int t = 0, count = 0;
            for (int j = 0; j < 26; j++)
            {
                if (!failed)
                {
                    if (t < tokens.Length && float.TryParse(tokens[t], NumberStyles.Float, CultureInfo.InvariantCulture, out float v)) { temp = v; t++; }
                    else
                    {
                        if (t < tokens.Length) temp = 0;
                        failed = true;
                    }
                }
                if (!(j == 0 || j == 2 || j == 21 || j > 22)) kept[count++] = temp;
            }
            for (int k = 0; k < D3Aa; k++) darr[k][i] = (float)(w.Gain[k] * kept[unarrOf[k]] + w.Offset[k]);
        }

        var pred = new double[plen];
        int pos = 0;
        for (int i = 0; i < 7; i++)
            pred[pos++] = LinearWindow(darr, plen, i, 315, w.Nbias, w.Nweights, padBefore: true);
        for (int i = 7; i < plen - 7; i++)
            pred[pos++] = LinearWindow(darr, plen, i, 300, w.Mbias, w.Mweights, padBefore: false);
        for (int i = plen - 7; i < plen; i++)
            pred[pos++] = LinearWindow(darr, plen, i, 315, w.Cbias, w.Cweights, padBefore: false);

        for (int i = 0; i < plen; i++) pred[i] = 1 / (1 + Math.Exp(A * pred[i] + B));
        var pred2 = new double[plen];
        for (int i = 0; i < 7; i++) pred2[i] = pred[i];
        for (int i = 7; i < plen - 7; i++)
        {
            double p = w.FilterBias;
            for (int k = 0; k < 15; k++) p += (double)(float)pred[i - 7 + k] * w.FilterWeights[k];
            pred2[i] = p > 0 ? 1 / (1 + Math.Exp(A * p + B2)) : M2 * p + C2;
        }
        for (int i = plen - 7; i < plen; i++) pred2[i] = pred[i];
        return (pred, pred2);
    }

    // One window of the N-terminal (padBefore), middle (size 300, no padding) or C-terminal classifier: 15 positions of 20 profile values (+ a padding flag in the 21-value
    // blocks of the terminal classifiers).
    private static double LinearWindow(float[][] darr, int plen, int i, int size, float bias, double[] weights, bool padBefore)
    {
        var fvec = new float[size];
        int feat = 0;
        for (int j = i - 7; j < i + 8; j++)
        {
            if (size == 300)
            {
                for (int k = 0; k < D3Aa; k++) fvec[feat++] = darr[k][j];
            }
            else
            {
                bool outside = padBefore ? j < 0 : j >= plen;
                if (!outside)
                {
                    for (int k = 0; k < D3Aa; k++) fvec[feat++] = darr[k][j];
                    fvec[feat++] = 0;
                }
                else
                {
                    feat += D3Aa;
                    fvec[feat++] = 1;
                }
            }
        }
        double p = bias;
        for (int j = 0; j < size; j++) p += (double)fvec[j] * weights[j];
        return p;
    }

    // ---- diso_neu_net (disord_pred.c) ----

    private static (double[] Signed, float[] SignedText) RunNeuralNetwork(int[][] rows, int n, Disopred3Data data)
    {
        var signed = new double[n];
        var text = new float[n];
        var act = new float[15 * 21 + 22];
        for (int pos = 0; pos < n; pos++)
        {
            Array.Clear(act);
            for (int j = -7; j <= 7; j++)
            {
                if (j + pos >= 0 && j + pos < n)
                    for (int aa = 0; aa < D3Aa; aa++) act[(j + 7) * 21 + aa] = (float)(rows[j + pos][aa] / 1000.0);
                else act[(j + 7) * 21 + 20] = 1.0f;
            }
            // the 20 amino-acid composition inputs stay 0 (see the remarks of PredictDisopred3)
            act[15 * 21 + 20] = (float)Math.Log(1.0 + pos);
            act[15 * 21 + 21] = (float)Math.Log(n - pos);
            var o = data.Neural.Run(act);
            float diff = Math.Abs(o[0] - o[1]);
            bool ordered = o[0] > o[1];
            float printed = PrintedFloat(diff, 2);
            text[pos] = ordered ? -printed : printed;
            double magnitude = PrintedValue(diff, 2);
            signed[pos] = ordered ? -magnitude : magnitude;
        }
        return (signed, text);
    }

    // ---- diso_neighb (diso_neighb.c) ----

    private static int[] RunNeighbours(string sequence, int[][] rows, Disopred3Data data)
    {
        const int WLen = 7, Big = 999999;
        int n = sequence.Length;
        var seq = sequence.Select(AanumOf).ToArray();
        var db = data.Library;
        var scoreDisordered = new int[n];
        var scoreOrdered = new int[n];
        Array.Fill(scoreDisordered, -Big);
        Array.Fill(scoreOrdered, -Big);
        int bestN = 0, bestJ = 0;
        for (int i = 0; i <= n - WLen; i++)
        {
            int maxSim = -Big;
            for (int e = 0; e < db.Length; e++)
            {
                var entry = db[e];
                for (int j = 0; j <= entry.Residue.Length - WLen; j++)
                {
                    if (i < 10 && j > 10) continue;
                    if (i > n - WLen - 10 && j < entry.Residue.Length - WLen - 10) continue;
                    int sim = 0;
                    for (int k = 0; k < WLen; k++)
                    {
                        if (seq[i + k] < 20) sim += entry.Profile[j + k][seq[i + k]];
                        if (entry.Residue[j + k] < 20) sim += rows[i + k][entry.Residue[j + k]];
                    }
                    sim /= 2 * WLen;
                    if (sim > maxSim)
                    {
                        maxSim = sim;
                        bestN = e;
                        bestJ = j;
                    }
                }
            }
            var best = db[bestN];
            for (int k = 0; k < WLen; k++)
            {
                if (best.Disordered[bestJ + k] && maxSim > scoreDisordered[i + k]) scoreDisordered[i + k] = maxSim;
                if (!best.Disordered[bestJ + k] && maxSim > scoreOrdered[i + k]) scoreOrdered[i + k] = maxSim;
            }
        }
        var result = new int[n];
        for (int i = 0; i < n; i++)
        {
            int value = Math.Max(scoreDisordered[i], scoreOrdered[i]);
            result[i] = scoreDisordered[i] > scoreOrdered[i] ? value : -value;
        }
        return result;
    }

    // ---- protein binding (run_disopred.pl make_vectors + svm-predict -b 1) ----

    // get_linear_scaling_params of run_disopred.pl, indexed by the profile column.
    private static readonly Dictionary<int, (int Min, int Max)> D3Scaling = new()
    {
        [1] = (-956, 734), [3] = (-1021, 1353), [4] = (-1120, 899), [5] = (-1063, 827), [6] = (-1002, 1071), [7] = (-1005, 808),
        [8] = (-995, 1287), [9] = (-1047, 866), [10] = (-1001, 858), [11] = (-1006, 719), [12] = (-954, 1204), [13] = (-1070, 922),
        [14] = (-1081, 909), [15] = (-986, 967), [16] = (-1039, 936), [17] = (-975, 779), [18] = (-945, 827), [19] = (-998, 780),
        [21] = (-100, -100), [22] = (-995, 1107),
    };

    private static readonly int[] D3ProfileColumns = [1, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 21, 22];

    private static double[] RunProteinBinding(Disopred3Profile profile, double[] scoreText, Disopred3Data data)
    {
        const int Win = 15, Half = 7;
        int n = profile.Length;
        string seq = profile.Sequence;

        // parse_disopred3_file: regions of consecutive residues with printed score >= 0.5
        var regionId = new int[n];
        var starts = new Dictionary<int, int>();
        var ends = new Dictionary<int, int>();
        var lengths = new Dictionary<int, int>();
        int segment = 0, currentLength = 0, lastPos = -1;
        for (int i = 0; i < n; i++)
        {
            int pos = i + 1;
            if (scoreText[i] >= 0.5)
            {
                if (pos != lastPos + 1)
                {
                    segment++;
                    starts[segment] = pos;
                }
                currentLength++;
                regionId[i] = segment;
                if (i == n - 1)
                {
                    ends[segment] = pos;
                    lengths[segment] = currentLength;
                    currentLength = 0;
                }
                lastPos = pos;
            }
            else
            {
                regionId[i] = 0;
                if (pos == lastPos + 1)
                {
                    ends[segment] = lastPos;
                    lengths[segment] = currentLength;
                    currentLength = 0;
                }
            }
        }
        var region = new double[n][];
        for (int i = 0; i < n; i++)
        {
            int id = regionId[i];
            region[i] = id == 0 ? [0, 0, 0]
                : [PrintedValue(Math.Log(1 + lengths[id]), 6), PrintedValue(starts[id] / (double)n, 6), PrintedValue(ends[id] / (double)n, 6)];
        }

        // get_lines_from_mtx_file: rows at lines[pos + 13] (1-based pos) split on whitespace, scaled with the training range and printed with "%.6f"
        var scaled = new double[n][];
        for (int i = 0; i < n; i++)
        {
            var data1 = System.Text.RegularExpressions.Regex.Split(profile.Lines[14 + i], @"\s+").ToList();
            while (data1.Count > 0 && data1[^1].Length == 0) data1.RemoveAt(data1.Count - 1);
            scaled[i] = new double[D3Aa];
            for (int c = 0; c < D3Aa; c++)
            {
                int col = D3ProfileColumns[c];
                double value = col < data1.Count && int.TryParse(data1[col], NumberStyles.Integer, CultureInfo.InvariantCulture, out int iv) ? iv : 0;
                var (min, max) = D3Scaling[col];
                scaled[i][c] = PrintedValue(col != 21 ? (value - min) / (double)(max - min) : value - min, 6);
            }
        }

        const string alphabet = "ACDEFGHKILMNPQRSTVWY";
        int dimension = D3Aa * Win + 1 + 3 + D3Aa;
        var probabilities = new double[n];
        var x = new double[dimension];
        int positive = Array.IndexOf(data.ProteinBinding.Labels, 1) == 0 ? 0 : 1;
        for (int i = 0; i < n; i++)
        {
            Array.Clear(x);
            int start = i - Half, end = i + Half, firstLabel = 1;
            double flag = 0;
            while (start < 0) { flag = 1; start++; firstLabel += D3Aa; }
            while (end >= n) { flag = 1; end--; }
            int label = firstLabel;
            for (int p = start; p <= end; p++)
                for (int c = 0; c < D3Aa; c++) x[label++ - 1] = scaled[p][c];
            x[D3Aa * Win] = flag;
            x[D3Aa * Win + 1] = region[i][0];
            x[D3Aa * Win + 2] = region[i][1];
            x[D3Aa * Win + 3] = region[i][2];
            int length = end - start + 1;
            for (int a = 0; a < D3Aa; a++)
            {
                int count = 0;
                for (int p = start; p <= end; p++) if (seq[p] == alphabet[a]) count++;
                x[D3Aa * Win + 4 + a] = PrintedValue(count / (double)length, 6);
            }
            for (int k = 0; k < dimension; k++) if (!(x[k] > 0)) x[k] = 0;
            var p2 = data.ProteinBinding.Probabilities(x);
            // svm-predict prints "%g" (six significant digits)
            probabilities[i] = double.Parse(p2[positive].ToString("E5", CultureInfo.InvariantCulture), CultureInfo.InvariantCulture);
        }
        return probabilities;
    }
}
