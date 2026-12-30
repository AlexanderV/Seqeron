using System.Globalization;

namespace Seqeron.Genomics.Analysis;

// ESpritz-D / -N / -X (Walsh, Martin, Di Domenico, Tosatto 2012, Bioinformatics 28:503-509), members 3-5 of the MobiDB-lite
// consensus. The predictor is an ensemble of bidirectional recurrent neural networks written in Pollastri's BRNN 3.01
// library (the public source ships with Porter5, scripts/Predict_BRNN/{BRNN,NN,NNt,Layer,MModel}.cxx; the model files are
// the text files trained-0.model of the ESpritz distribution / MobiDB-lite bin/ESpritz). This file is a port of the forward
// pass of that library: MModel::predict_probs with cycles = 2 (stage 1 BRNN, then the second BRNN on the segment-averaged
// stage-1 outputs). The model files are third-party property (not bundled; MIT-licensed Seqeron loads the caller's copy).
//
// The network arithmetic is locked to the library compiled from source (TestData/Disorder/espritz_driver_oracle.tsv, 1e-9).
// The residue-to-input encoding is NOT stored in the model files; it is documented on EspritzEncoding.
public static partial class DisorderPredictor
{
    /// <summary>The three published ESpritz flavours (training data).</summary>
    public enum EspritzFlavor
    {
        /// <summary>ESpritz-D: DisProt-trained; ensemble of 5 one-hot and 5 Atchley-factor networks; MobiDB-lite threshold 0.5072.</summary>
        D,
        /// <summary>ESpritz-N: NMR-trained; 5 one-hot networks; MobiDB-lite threshold 0.3089.</summary>
        N,
        /// <summary>ESpritz-X: X-ray-trained; 5 Atchley-factor networks; MobiDB-lite threshold 0.1434.</summary>
        X,
    }

    /// <summary>
    /// Input encoding of the ESpritz networks. A network whose first block has 20 inputs gets a one-hot residue vector in the
    /// order <c>ACDEFGHIKLMNPQRSTVWY</c> (the row order of the shipped <c>atchley</c> table, and the order for which the
    /// one-hot and Atchley networks of the DisProt ensemble agree: Pearson r 0.92-0.95 on the test set against 0.59 for the
    /// BLOSUM order and -0.1 for the reversed order). A network with 5 inputs gets the five Atchley factors of the residue
    /// (Atchley et al. 2005, PNAS 102:6395) multiplied by the scale given to <see cref="PredictEspritz"/>. Characters other
    /// than the 20 amino acids (X, U, B, Z, ...) are encoded as the zero vector.
    /// </summary>
    /// <remarks>
    /// The order is established numerically from the models; the Atchley scale (default 1, the published values) and the zero
    /// vector for non-standard letters are conventions that only the original <c>disbinD/N/X</c> programs can confirm
    /// (B15 F118): ESpritz-N (one-hot only) depends on neither the scale nor the Atchley table.
    /// </remarks>
    public const string EspritzResidueOrder = "ACDEFGHIKLMNPQRSTVWY";

    /// <summary>MobiDB-lite state thresholds of the three flavours (<c>consensus.py</c>).</summary>
    public static double EspritzThreshold(EspritzFlavor flavor) => flavor switch
    {
        EspritzFlavor.D => 0.5072,
        EspritzFlavor.N => 0.3089,
        EspritzFlavor.X => 0.1434,
        _ => throw new ArgumentOutOfRangeException(nameof(flavor)),
    };

    /// <summary>
    /// The networks of one ESpritz flavour (an ensemble) plus the Atchley table, loaded from the caller's copy of the ESpritz
    /// files (MobiDB-lite <c>bin/ESpritz</c>).
    /// </summary>
    public sealed class EspritzEnsemble
    {
        internal IReadOnlyList<EspritzNetwork> Networks { get; }
        internal double[][]? Atchley { get; }

        /// <summary>Number of networks averaged.</summary>
        public int NetworkCount => Networks.Count;

        private EspritzEnsemble(IReadOnlyList<EspritzNetwork> networks, double[][]? atchley)
        {
            Networks = networks;
            Atchley = atchley;
        }

        /// <summary>Builds an ensemble from model files (<c>trained-0.model</c>) and the optional <c>atchley</c> table file.</summary>
        /// <param name="modelFiles">Paths of the model files (at least one).</param>
        /// <param name="atchleyFile">Path of the 20 x 5 Atchley table; required when a model has 5 inputs.</param>
        /// <exception cref="ArgumentException">No model file, or a 5-input model without Atchley table.</exception>
        /// <exception cref="FormatException">A file is not in the BRNN 3.01 text format.</exception>
        public static EspritzEnsemble Load(IReadOnlyList<string> modelFiles, string? atchleyFile = null)
        {
            ArgumentNullException.ThrowIfNull(modelFiles);
            if (modelFiles.Count == 0)
                throw new ArgumentException("At least one ESpritz model file is required.", nameof(modelFiles));
            var nets = modelFiles.Select(f => EspritzNetwork.Parse(File.ReadAllText(f), f)).ToArray();
            double[][]? atchley = atchleyFile is null ? null : ParseAtchley(File.ReadAllText(atchleyFile));
            if (atchley is null && nets.Any(n => n.InputSize == 5))
                throw new ArgumentException("A 5-input (Atchley) model needs the 'atchley' table file.", nameof(atchleyFile));
            return new EspritzEnsemble(nets, atchley);
        }

        /// <summary>
        /// Loads a flavour from an ESpritz directory: <c>model_definition/ensembleD|N|X</c> (count and relative model paths) and
        /// <c>atchley</c>.
        /// </summary>
        /// <exception cref="ArgumentException"><paramref name="directory"/> is null or empty.</exception>
        /// <exception cref="FileNotFoundException">A file is missing.</exception>
        public static EspritzEnsemble LoadFromDirectory(string directory, EspritzFlavor flavor)
        {
            ArgumentException.ThrowIfNullOrEmpty(directory);
            string definition = Path.Combine(directory, "model_definition", "ensemble" + flavor);
            var tokens = File.ReadAllText(definition).Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
            if (tokens.Length < 2 || !int.TryParse(tokens[0], NumberStyles.Integer, CultureInfo.InvariantCulture, out int count)
                || count < 1 || tokens.Length < count + 1)
                throw new FormatException($"'{definition}' must start with the model count followed by that many paths.");
            var files = tokens.Skip(1).Take(count).Select(p => Path.GetFullPath(Path.Combine(directory, p))).ToArray();
            string atchley = Path.Combine(directory, "atchley");
            return Load(files, File.Exists(atchley) ? atchley : null);
        }

        private static double[][] ParseAtchley(string text)
        {
            var rows = text.Split('\n').Select(l => l.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries))
                .Where(f => f.Length > 0).ToArray();
            if (rows.Length != 20 || rows.Any(r => r.Length != 5))
                throw new FormatException("The Atchley table must have 20 rows of 5 factors.");
            return rows.Select(r => r.Select(x => double.Parse(x, NumberStyles.Float, CultureInfo.InvariantCulture)).ToArray()).ToArray();
        }
    }

    /// <summary>
    /// ESpritz per-residue disorder score: the mean over the ensemble of the second-stage probability of the disorder class
    /// (class 1 of the 2-class softmax; high for disordered residues). Compare with <see cref="EspritzThreshold"/>.
    /// </summary>
    /// <param name="protein">Protein sequence (case-insensitive); non-standard letters are encoded as zero vectors.</param>
    /// <param name="ensemble">Networks of one flavour (<see cref="EspritzEnsemble.LoadFromDirectory"/>).</param>
    /// <param name="atchleyScale">Multiplier of the Atchley factors fed to 5-input networks (default 1).</param>
    /// <returns>One score in [0, 1] per residue.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="ensemble"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="protein"/> is null or empty.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="atchleyScale"/> is NaN or infinite.</exception>
    public static double[] PredictEspritz(string protein, EspritzEnsemble ensemble, double atchleyScale = 1.0)
    {
        ArgumentGuard.ThrowIfNotFinite(atchleyScale);
        ArgumentNullException.ThrowIfNull(ensemble);
        if (string.IsNullOrEmpty(protein))
            throw new ArgumentException("Protein sequence must be non-empty.", nameof(protein));
        int n = protein.Length;
        var sum = new double[n];
        foreach (var net in ensemble.Networks)
        {
            double[] u = EncodeEspritz(protein, net.InputSize, ensemble.Atchley, atchleyScale);
            double[] p = net.PredictDisorderClass(u, n);
            for (int i = 0; i < n; i++) sum[i] += p[i];
        }
        for (int i = 0; i < n; i++) sum[i] /= ensemble.Networks.Count;
        return sum;
    }

    /// <summary>Per-residue disorder state (score above the MobiDB-lite threshold of the flavour).</summary>
    public static bool[] PredictEspritzStates(string protein, EspritzFlavor flavor, EspritzEnsemble ensemble, double atchleyScale = 1.0)
    {
        double t = EspritzThreshold(flavor);
        return PredictEspritz(protein, ensemble, atchleyScale).Select(s => s > t).ToArray();
    }

    // u: row 0 is the zero row of the library ("u[attributes + i]" offset), residues are rows 1..n.
    private static double[] EncodeEspritz(string protein, int inputSize, double[][]? atchley, double scale)
    {
        var u = new double[(protein.Length + 1) * inputSize];
        for (int t = 1; t <= protein.Length; t++)
        {
            int a = EspritzResidueOrder.IndexOf(SequenceCase.ToUpperAscii(protein[t - 1]));
            if (a < 0) continue;
            if (inputSize == 20) u[t * 20 + a] = 1.0;
            else if (inputSize == 5)
                for (int k = 0; k < 5; k++) u[t * 5 + k] = atchley![a][k] * scale;
            else throw new InvalidOperationException($"ESpritz network with {inputSize} inputs is not supported (20 or 5).");
        }
        return u;
    }

    // ---- BRNN 3.01 forward pass (Layer.cxx / NN.cxx / NNt.cxx / BRNN.cxx / MModel.cxx of the public source) ----

    private sealed class EspritzTokens
    {
        private readonly string[] _t;
        private int _i;
        private readonly string _origin;
        public EspritzTokens(string text, string origin)
        {
            _t = text.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
            _origin = origin;
        }
        public int Int()
        {
            if (_i >= _t.Length || !int.TryParse(_t[_i], NumberStyles.Integer, CultureInfo.InvariantCulture, out int v))
                throw new FormatException($"'{_origin}': integer expected at token {_i}.");
            _i++;
            return v;
        }
        public double Real()
        {
            if (_i >= _t.Length || !double.TryParse(_t[_i], NumberStyles.Float, CultureInfo.InvariantCulture, out double v))
                throw new FormatException($"'{_origin}': number expected at token {_i}.");
            _i++;
            return v;
        }
    }

    private sealed class EspritzLayer
    {
        private const double MinY = 1e-4; // Layer.cxx: #define miny 1e-4
        private readonly int _ny, _nuPlain, _nuRecurrent, _nuTotal;
        private readonly double[] _w, _b;
        private readonly bool _softmax;

        public EspritzLayer(EspritzTokens r, bool softmax)
        {
            _softmax = softmax;
            _ny = r.Int();
            int nu = r.Int();
            _nuRecurrent = r.Int();
            int plain = 0;
            for (int u = 0; u < nu + _nuRecurrent; u++)
            {
                int k = r.Int();
                if (u < nu) plain += k;
            }
            _nuPlain = plain;
            _nuTotal = plain + _nuRecurrent;
            _w = new double[_ny * _nuTotal];
            _b = new double[_ny];
            for (int y = 0; y < _ny; y++)
            {
                for (int u = 0; u < _nuTotal; u++) _w[y * _nuTotal + u] = r.Real();
                _b[y] = r.Real();
            }
        }

        public double[] Forward(ReadOnlySpan<double> plain, ReadOnlySpan<double> recurrent)
        {
            var a = new double[_ny];
            for (int y = 0; y < _ny; y++)
            {
                double s = _b[y];
                for (int u = 0; u < _nuPlain; u++) s += _w[y * _nuTotal + u] * plain[u];
                for (int u = 0; u < _nuRecurrent; u++) s += _w[y * _nuTotal + _nuPlain + u] * recurrent[u];
                a[y] = s;
            }
            return _softmax ? Softmax(a) : a.Select(Math.Tanh).ToArray();
        }

        // Layer::softmax: terms with A > 85 trigger the overflow branch; every output is floored at miny.
        private static double[] Softmax(double[] a)
        {
            int ny = a.Length;
            bool overflow = false;
            double max = a[0], norm = 0;
            int amax = 0;
            for (int y = 0; y < ny; y++)
            {
                if (a[y] > 85) overflow = true;
                else norm += Math.Exp(a[y]);
                if (a[y] > max) { max = a[y]; amax = y; }
            }
            var o = new double[ny];
            if (overflow)
            {
                for (int y = 0; y < ny; y++) o[y] = MinY;
                o[amax] = 1.0 - MinY * (ny - 1);
            }
            else
                for (int y = 0; y < ny; y++) o[y] = Math.Exp(a[y]) / norm;
            for (int y = 0; y < ny; y++) if (o[y] < MinY) o[y] = MinY;
            return o;
        }
    }

    // NN / NNt: header "NO NH NI NIr which outp inp", then the upper layer (softmax for NN, tanh for NNt) and the lower tanh layer.
    private sealed class EspritzNet
    {
        private readonly EspritzLayer _upper, _lower;

        public EspritzNet(EspritzTokens r, bool softmaxOutput)
        {
            for (int i = 0; i < 7; i++) r.Int(); // NO NH NI NIr which outp inp (sizes come from the layers)
            _upper = new EspritzLayer(r, softmaxOutput);
            _lower = new EspritzLayer(r, softmax: false);
        }

        public double[] Forward(ReadOnlySpan<double> plain, ReadOnlySpan<double> recurrent)
        {
            var hidden = _lower.Forward(plain, recurrent);
            return _upper.Forward(hidden, hidden);
        }
    }

    private sealed class EspritzBrnn
    {
        public readonly int NU, NY, Context, Moore, NF, NB, CoF, CoB, Step, Shortcut;
        private readonly EspritzNet _out, _fwd, _bwd;

        public EspritzBrnn(EspritzTokens r)
        {
            NU = r.Int(); NY = r.Int(); r.Int(); Context = r.Int(); Moore = r.Int();
            NF = r.Int(); NB = r.Int(); r.Int(); CoF = r.Int(); CoB = r.Int(); Step = r.Int(); Shortcut = r.Int(); r.Int();
            _out = new EspritzNet(r, softmaxOutput: true);
            _fwd = new EspritzNet(r, softmaxOutput: false);
            _bwd = new EspritzNet(r, softmaxOutput: false);
        }

        // BRNN::propagate + forward: u has stride NU, row 0 unused, residues 1..length; returns Y with stride NY (row 0 unused).
        public double[] Predict(double[] u, int length)
        {
            int inSize = NU * (2 * Context + 1);
            var ff = new double[length + 2][];
            var bb = new double[length + 2][];
            ff[0] = new double[NF];
            bb[length + 1] = new double[NB];
            var input = new double[inSize];

            void SetInput(int t)
            {
                for (int c = -Context; c <= Context; c++)
                    for (int i = 0; i < NU; i++)
                        input[NU * (Context + c) + i] = (t + c <= 0 || t + c > length) ? 0.0 : u[NU * (t + c) + i];
            }

            for (int t = 1; t <= length; t++)
            {
                SetInput(t);
                var x = new double[(1 + Shortcut) * NF];
                for (int f = 0; f < NF; f++) x[f] = ff[t - 1][f];
                for (int s = 2; s <= Shortcut; s++)
                    for (int f = (s - 1) * NF; f < s * NF; f++)
                        x[f] = t - s >= 0 ? ff[t - s][f - (s - 1) * NF] : 0;
                ff[t] = _fwd.Forward(input, x).Take(NF).ToArray();
            }
            for (int t = length; t > 0; t--)
            {
                SetInput(t);
                var x = new double[(1 + Shortcut) * NB];
                for (int b = 0; b < NB; b++) x[b] = bb[t + 1][b];
                for (int s = 2; s <= Shortcut; s++)
                    for (int b = (s - 1) * NB; b < s * NB; b++)
                        x[b] = t + s <= length + 1 ? bb[t + s][b - (s - 1) * NB] : 0;
                bb[t] = _bwd.Forward(input, x).Take(NB).ToArray();
            }

            var y = new double[NY * (length + 1)];
            var hidden = new double[(2 * CoF + 1) * NF + (2 * CoB + 1) * NB];
            for (int t = 1; t <= length; t++)
            {
                if (Moore != 0) SetInput(t);
                for (int v = -CoF; v <= CoF; v++)
                {
                    int p = t + Step * v;
                    for (int f = 0; f < NF; f++)
                        hidden[NF * (CoF + v) + f] = (p < 0 || p > length) ? 0 : ff[p][f];
                }
                for (int v = -CoB; v <= CoB; v++)
                {
                    int p = t + Step * v;
                    for (int b = 0; b < NB; b++)
                        hidden[NF * (2 * CoF + 1) + NB * (CoB + v) + b] = (p < 1 || p > length + 1) ? 0 : bb[p][b];
                }
                var o = _out.Forward(input, hidden);
                for (int c = 0; c < NY; c++) y[NY * t + c] = o[c];
            }
            return y;
        }
    }

    internal sealed class EspritzNetwork
    {
        private readonly int _ny, _cseg, _cwin;
        private readonly EspritzBrnn _stage1, _stage2;

        public int InputSize => _stage1.NU;

        private EspritzNetwork(int ny, int cseg, int cwin, EspritzBrnn s1, EspritzBrnn s2)
        {
            _ny = ny; _cseg = cseg; _cwin = cwin; _stage1 = s1; _stage2 = s2;
        }

        // MModel header: NU NY NH context | NF NB NH2 CoF CoB Cseg Cwin | Step shortcut Moore cycles | NY-1 thresholds,
        // then the two BRNN blocks (Net, NetF). cycles must be 2 (the driver of the original program runs both stages).
        public static EspritzNetwork Parse(string text, string origin)
        {
            var r = new EspritzTokens(text, origin);
            r.Int(); int ny = r.Int(); r.Int(); r.Int();
            r.Int(); r.Int(); r.Int(); r.Int(); r.Int(); int cseg = r.Int(); int cwin = r.Int();
            r.Int(); r.Int(); r.Int(); int cycles = r.Int();
            for (int i = 0; i < ny - 1; i++) r.Real();
            if (cycles != 2)
                throw new FormatException($"'{origin}': only two-stage (cycles = 2) ESpritz models are supported, found {cycles}.");
            var s1 = new EspritzBrnn(r);
            var s2 = new EspritzBrnn(r);
            if (s1.NY != ny || s2.NY != ny)
                throw new FormatException($"'{origin}': inconsistent number of classes.");
            if (s2.NU != ny * (2 * cseg + 2))
                throw new FormatException($"'{origin}': the second stage must have NY*(2*Cseg+2) = {ny * (2 * cseg + 2)} inputs, found {s2.NU}.");
            return new EspritzNetwork(ny, cseg, cwin, s1, s2);
        }

        public double[] PredictDisorderClass(double[] u, int length) =>
            PredictAllClasses(u, length).Select(row => row[1]).ToArray();

        // MModel::predict_probs(seq, 2): stage 1, then the stage-1 outputs and their (2*Cseg+1) window means feed stage 2;
        // returns the second-stage class probabilities (length rows, NY columns).
        internal double[][] PredictAllClasses(double[] u, int length)
        {
            var app = _stage1.Predict(u, length);
            int stride = _ny * (2 * _cseg + 2);
            var input2 = new double[stride * (length + 1)];
            int w = 2 * _cwin + 1;
            for (int t = 1; t <= length; t++)
            {
                for (int c = 0; c < _ny; c++) input2[stride * t + c] = app[_ny * t + c];
                for (int cs = -_cseg; cs <= _cseg; cs++)
                    for (int tcs = t + cs * w - _cwin; tcs <= t + cs * w + _cwin; tcs++)
                        if (tcs > 0 && tcs <= length)
                            for (int c = 0; c < _ny; c++)
                                input2[stride * t + _ny + _ny * (_cseg + cs) + c] += app[_ny * tcs + c] / w;
            }
            var final = _stage2.Predict(input2, length);
            return Enumerable.Range(1, length).Select(t => Enumerable.Range(0, _ny).Select(c => final[_ny * t + c]).ToArray()).ToArray();
        }
    }
}
