using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Analysis;

// metapredict (Emenecker, Griffith & Holehouse 2021 Biophys J 120:4312-4319, doi:10.1016/j.bpj.2021.08.039; V2 bioRxiv
// 10.1101/2022.06.06.494887; V3 2024): idptools/metapredict (MIT), metapredict/backend/{encode_sequence,architectures,predictor}.py.
// A one-hot encoded sequence (20 columns, order ACDEFGHIKLMNPQRSTVWY) runs through a bidirectional LSTM stack and a linear read-out;
// the output is clipped to [0, 1] (predictor.py: np.clip(outputs, 0, 1)) -- there is no sigmoid.
//   V1 / V2  BRNN_MtM:           torch.nn.LSTM(20, hidden, layers, bidirectional) -> Linear(2*hidden, 1)      (V1: 5 x 1, V2: 10 x 2)
//   V3       BRNN_MtM_lightning: torch.nn.LSTM(20, 52, 2, bidirectional) -> LayerNorm(104) -> Linear(104, 1)
// The weights are NOT bundled: the package is MIT-licensed, but the networks were trained on consensus / pLDDT labels derived from
// third-party predictors (IUPred, PONDR, ESpritz, ... and AlphaFold) whose output terms the MIT notice does not address, so the
// caller supplies the network files from their own metapredict installation (PyPI sdist/wheel: metapredict/backend/networks/).
// The package also ships the two pLDDT regressors of predict_pLDDT (backend/ppLDDT/networks/; V1 'alphaPredict' 100 x 2 state dict, V2
// lightning checkpoint 29 x 1 + LayerNorm, trained on AlphaFold2 pLDDT): the same loader reads them (PlddtVersion), PredictPlddt applies
// the reference post-processing. The domain decomposition of predict_disorder_domains is in DisorderPredictor.Metapredict.Domains.cs.
public static partial class DisorderPredictor
{
    /// <summary>The metapredict network generations.</summary>
    public enum MetapredictVersion
    {
        /// <summary>V1 (legacy; Emenecker 2021): hidden 5, one LSTM layer; threshold 0.42.</summary>
        V1,
        /// <summary>V2 (2022): hidden 10, two LSTM layers; threshold 0.5.</summary>
        V2,
        /// <summary>V3 (default of metapredict 3; real AlphaFold pLDDT labels, smoothed): hidden 52, two layers, LayerNorm; threshold 0.5.</summary>
        V3,
    }

    /// <summary>The pLDDT regressors of <c>metapredict.predict_pLDDT</c> (<c>backend/ppLDDT/networks/</c>).</summary>
    public enum PlddtVersion
    {
        /// <summary>V1 ("alphaPredict", legacy): hidden 100, two LSTM layers, no LayerNorm; the raw output is already on the 0-100 pLDDT scale.</summary>
        V1,
        /// <summary>V2 (default of <c>predict_pLDDT</c>; AlphaFold2 V4 SwissProt pLDDT, 2024): hidden 29, one LSTM layer, LayerNorm; the raw output is 0-1 (x100 = pLDDT).</summary>
        V2,
    }

    /// <summary>
    /// A loaded metapredict network. Architecture is read from the tensor shapes of the caller's file (PyTorch state dictionary of V1/V2,
    /// or pytorch-lightning checkpoint of V3; zip or legacy torch serialisation).
    /// </summary>
    public sealed class MetapredictNetwork
    {
        private const string AminoAcids = "ACDEFGHIKLMNPQRSTVWY";

        private sealed record LstmDirection(float[] Wih, float[] Whh, double[] Bias);

        private readonly LstmDirection[][] _layers;      // [layer][0 = forward, 1 = reverse]
        private readonly float[]? _normWeight, _normBias;
        private readonly float[] _fcWeight;
        private readonly float _fcBias;

        /// <summary>The network generation this file was loaded as (for a pLDDT network: the architecture family, V2 = plain LSTM + linear, V3 = with LayerNorm; see <see cref="PlddtGeneration"/>).</summary>
        public MetapredictVersion Version { get; }

        /// <summary>LSTM hidden size per direction.</summary>
        public int HiddenSize { get; }

        /// <summary>Number of stacked bidirectional LSTM layers.</summary>
        public int LayerCount => _layers.Length;

        /// <summary>The published default disorder threshold of this generation (0.42 for V1, 0.5 for V2/V3; metapredict parameters.py).</summary>
        /// <exception cref="InvalidOperationException">The network is a pLDDT regressor (no disorder threshold).</exception>
        public double DefaultThreshold
        {
            get
            {
                if (PlddtGeneration != null) throw new InvalidOperationException("A pLDDT network has no disorder threshold.");
                return Version == MetapredictVersion.V1 ? 0.42 : 0.5;
            }
        }

        /// <summary>The pLDDT generation when this network was loaded as a pLDDT regressor (<see cref="PredictPlddt"/>); null for a disorder network.</summary>
        public PlddtVersion? PlddtGeneration { get; }

        private MetapredictNetwork(MetapredictVersion version, PlddtVersion? plddt, int hidden, LstmDirection[][] layers, float[]? nw, float[]? nb, float[] fcW, float fcB)
        {
            Version = version;
            PlddtGeneration = plddt;
            HiddenSize = hidden;
            _layers = layers;
            _normWeight = nw;
            _normBias = nb;
            _fcWeight = fcW;
            _fcBias = fcB;
        }

        /// <summary>The file name of each generation in <c>metapredict/backend/networks/</c> of the PyPI package.</summary>
        public static string DefaultFileName(MetapredictVersion version) => version switch
        {
            MetapredictVersion.V1 => "meta_predict_disorder_100e_v1.pt",
            MetapredictVersion.V2 => "metameta_2_7_22_nl2_hs20_b32_V3.pt",
            MetapredictVersion.V3 => "epoch099_val_loss1107.08.ckpt",
            _ => throw new ArgumentOutOfRangeException(nameof(version)),
        };

        /// <summary>The file name of each pLDDT generation in <c>metapredict/backend/ppLDDT/networks/</c> of the PyPI package.</summary>
        public static string DefaultFileName(PlddtVersion version) => version switch
        {
            PlddtVersion.V1 => "alpha_fold_networkV7_hs100_nL2_200e_all_prot.pt",
            PlddtVersion.V2 => "epoch019_val_loss1477.45.ckpt",
            _ => throw new ArgumentOutOfRangeException(nameof(version)),
        };

        /// <summary>Loads a network from <paramref name="path"/>; a directory is searched for the generation's <see cref="DefaultFileName(MetapredictVersion)"/> (also under <c>metapredict/backend/networks</c>).</summary>
        /// <exception cref="ArgumentException">The path is null or empty.</exception>
        /// <exception cref="FileNotFoundException">The file is missing.</exception>
        /// <exception cref="FormatException">The file is not a readable network of this generation.</exception>
        public static MetapredictNetwork LoadFromPath(string path, MetapredictVersion version)
        {
            using var stream = File.OpenRead(ResolveFile(path, DefaultFileName(version), "networks"));
            return Load(stream, version);
        }

        /// <summary>Loads a pLDDT regressor from <paramref name="path"/>; a directory is searched for <see cref="DefaultFileName(PlddtVersion)"/> (also under <c>metapredict/backend/ppLDDT/networks</c>).</summary>
        /// <exception cref="ArgumentException">The path is null or empty.</exception>
        /// <exception cref="FileNotFoundException">The file is missing.</exception>
        /// <exception cref="FormatException">The file is not a readable pLDDT network of this generation.</exception>
        public static MetapredictNetwork LoadFromPath(string path, PlddtVersion version)
        {
            using var stream = File.OpenRead(ResolveFile(path, DefaultFileName(version), Path.Combine("ppLDDT", "networks")));
            return Load(stream, version);
        }

        private static string ResolveFile(string path, string name, string networks)
        {
            ArgumentException.ThrowIfNullOrEmpty(path);
            if (!Directory.Exists(path)) return path;
            string[] candidates = { Path.Combine(path, name), Path.Combine(path, "metapredict", "backend", networks, name), Path.Combine(path, "backend", networks, name) };
            return candidates.FirstOrDefault(File.Exists) ?? throw new FileNotFoundException($"{name} not found under '{path}'.", name);
        }

        /// <summary>Loads a network from a PyTorch file stream.</summary>
        /// <exception cref="ArgumentNullException"><paramref name="stream"/> is null.</exception>
        /// <exception cref="FormatException">The stream is not a readable network of this generation.</exception>
        public static MetapredictNetwork Load(Stream stream, MetapredictVersion version) => LoadCore(stream, version, null);

        /// <summary>Loads a pLDDT regressor (<see cref="PlddtVersion"/>) from a PyTorch file stream.</summary>
        /// <exception cref="ArgumentNullException"><paramref name="stream"/> is null.</exception>
        /// <exception cref="FormatException">The stream is not a readable pLDDT network of this generation.</exception>
        public static MetapredictNetwork Load(Stream stream, PlddtVersion version) =>
            LoadCore(stream, version == PlddtVersion.V1 ? MetapredictVersion.V2 : MetapredictVersion.V3, version);

        private static MetapredictNetwork LoadCore(Stream stream, MetapredictVersion version, PlddtVersion? plddt)
        {
            ArgumentNullException.ThrowIfNull(stream);
            var t = TorchCheckpoint.Read(stream);

            float[] Get(string name, params int[] shape)
            {
                if (!t.TryGetValue(name, out var tensor)) throw new FormatException($"Tensor '{name}' missing.");
                if (!tensor.Shape.SequenceEqual(shape)) throw new FormatException($"Tensor '{name}' has shape [{string.Join(",", tensor.Shape)}], expected [{string.Join(",", shape)}].");
                return tensor.Data;
            }

            if (!t.TryGetValue("lstm.weight_hh_l0", out var hh) || hh.Shape.Length != 2) throw new FormatException("Tensor 'lstm.weight_hh_l0' missing.");
            int hidden = hh.Shape[1];
            int layers = 0;
            while (t.ContainsKey($"lstm.weight_ih_l{layers}")) layers++;
            if (layers == 0) throw new FormatException("No LSTM layers found.");

            var stack = new LstmDirection[layers][];
            for (int l = 0; l < layers; l++)
            {
                int inSize = l == 0 ? 20 : 2 * hidden;
                stack[l] = new LstmDirection[2];
                for (int d = 0; d < 2; d++)
                {
                    string sfx = $"_l{l}" + (d == 1 ? "_reverse" : "");
                    var wih = Get("lstm.weight_ih" + sfx, 4 * hidden, inSize);
                    var whh = Get("lstm.weight_hh" + sfx, 4 * hidden, hidden);
                    var bih = Get("lstm.bias_ih" + sfx, 4 * hidden);
                    var bhh = Get("lstm.bias_hh" + sfx, 4 * hidden);
                    var bias = new double[4 * hidden];
                    for (int i = 0; i < bias.Length; i++) bias[i] = bih[i] + bhh[i];   // torch adds both biases to the gate pre-activations
                    stack[l][d] = new LstmDirection(wih, whh, bias);
                }
            }

            if (version == MetapredictVersion.V3)
            {
                if (t.ContainsKey("linear_layers.1.weight"))
                    throw new FormatException("Only single-linear-layer pytorch-lightning networks (num_linear_layers = 1, as released V3) are supported.");
                return new MetapredictNetwork(version, plddt, hidden, stack,
                    Get("layer_norm.weight", 2 * hidden), Get("layer_norm.bias", 2 * hidden),
                    Get("linear_layers.0.weight", 1, 2 * hidden), Get("linear_layers.0.bias", 1)[0]);
            }
            if (t.ContainsKey("layer_norm.weight"))
                throw new FormatException($"{(plddt != null ? $"pLDDT {plddt}" : version.ToString())} has no LayerNorm; the file looks like a LayerNorm (V3 / pLDDT V2) network.");
            return new MetapredictNetwork(version, plddt, hidden, stack, null, null, Get("fc.weight", 1, 2 * hidden), Get("fc.bias", 1)[0]);
        }

        internal double[] Run(string sequence)
        {
            int n = sequence.Length, h = HiddenSize;
            var aa = new int[n];
            for (int i = 0; i < n; i++)
            {
                int k = AminoAcids.IndexOf(char.ToUpperInvariant(sequence[i]));
                aa[i] = k >= 0 ? k : throw new ArgumentException($"Invalid amino acid detected: {char.ToUpperInvariant(sequence[i])}", nameof(sequence));
            }

            double[][]? input = null;                              // null: layer 0 reads the one-hot columns directly
            for (int l = 0; l < _layers.Length; l++)
            {
                var output = new double[n][];
                for (int t = 0; t < n; t++) output[t] = new double[2 * h];
                for (int d = 0; d < 2; d++)
                    RunDirection(_layers[l][d], input, aa, output, d == 1, l == 0 ? 20 : 2 * h, h);
                input = output;
            }

            var result = new double[n];
            for (int t = 0; t < n; t++)
            {
                var o = input![t];
                if (_normWeight != null)
                {
                    // LayerNorm over the 2*hidden features, biased variance, eps 1e-5 (torch default)
                    double mean = 0;
                    for (int i = 0; i < o.Length; i++) mean += o[i];
                    mean /= o.Length;
                    double var = 0;
                    for (int i = 0; i < o.Length; i++) var += (o[i] - mean) * (o[i] - mean);
                    var /= o.Length;
                    double inv = 1.0 / Math.Sqrt(var + 1e-5);
                    for (int i = 0; i < o.Length; i++) o[i] = (o[i] - mean) * inv * _normWeight[i] + _normBias![i];
                }
                double sum = _fcBias;
                for (int i = 0; i < o.Length; i++) sum += _fcWeight[i] * o[i];
                result[t] = sum;
            }
            return result;
        }

        // One direction of one LSTM layer (torch gate order i, f, g, o): c = f*c + i*g; h = o*tanh(c).
        private static void RunDirection(LstmDirection w, double[][]? input, int[] aa, double[][] output, bool reverse, int inSize, int h)
        {
            int n = aa.Length;
            var hPrev = new double[h];
            var cPrev = new double[h];
            var gates = new double[4 * h];
            for (int step = 0; step < n; step++)
            {
                int t = reverse ? n - 1 - step : step;
                for (int g = 0; g < 4 * h; g++)
                {
                    double sum = w.Bias[g];
                    int row = g * inSize;
                    if (input == null) sum += w.Wih[row + aa[t]];      // one-hot input: the single non-zero column
                    else
                    {
                        var x = input[t];
                        for (int j = 0; j < inSize; j++) sum += w.Wih[row + j] * x[j];
                    }
                    int hrow = g * h;
                    for (int j = 0; j < h; j++) sum += w.Whh[hrow + j] * hPrev[j];
                    gates[g] = sum;
                }
                int offset = reverse ? h : 0;
                for (int j = 0; j < h; j++)
                {
                    double i = StatisticsHelper.Sigmoid(gates[j]), f = StatisticsHelper.Sigmoid(gates[h + j]), gg = Math.Tanh(gates[2 * h + j]), o = StatisticsHelper.Sigmoid(gates[3 * h + j]);
                    double c = f * cPrev[j] + i * gg;
                    cPrev[j] = c;
                    hPrev[j] = o * Math.Tanh(c);
                    output[t][offset + j] = hPrev[j];
                }
            }
        }

    }

    /// <summary>
    /// Per-residue metapredict disorder score (consensus-disorder / inverse-pLDDT regression; higher = more disordered), evaluated
    /// with float32 weights and double-precision arithmetic (closer to the exact value than the float32 PyTorch reference of
    /// <c>metapredict.backend.predictor.predict</c>, whose own rounding error is about 1e-6; parity measured in the Evidence).
    /// </summary>
    /// <param name="sequence">Protein sequence of the 20 standard amino acids (case-insensitive), as metapredict requires.</param>
    /// <param name="network">The caller's network (<see cref="MetapredictNetwork.LoadFromPath"/>).</param>
    /// <param name="normalized">Clip to [0, 1] as metapredict does by default; false returns the raw regression output.</param>
    /// <returns>One score per residue; apply <see cref="MetapredictNetwork.DefaultThreshold"/> for the disordered/ordered call. The scores are not rounded (metapredict rounds to 4 decimals).</returns>
    /// <exception cref="ArgumentException">The sequence is null/empty or contains a non-standard residue.</exception>
    public static double[] PredictMetapredict(string sequence, MetapredictNetwork network, bool normalized = true)
    {
        ArgumentException.ThrowIfNullOrEmpty(sequence);
        ArgumentNullException.ThrowIfNull(network);
        if (network.PlddtGeneration != null) throw new ArgumentException("A pLDDT network predicts pLDDT, not disorder: use PredictPlddt.", nameof(network));
        var scores = network.Run(sequence);
        if (normalized)
            for (int i = 0; i < scores.Length; i++) scores[i] = Math.Clamp(scores[i], 0.0, 1.0);
        return scores;
    }

    /// <summary>
    /// Per-residue predicted pLDDT (<c>metapredict.predict_pLDDT</c>; AlphaFold2 confidence regressed from sequence), post-processed as the
    /// reference: raw output x multiplier (V1: 1, or 0.01 with <paramref name="returnDecimals"/>; V2: 100, or 1), optional conversion to a
    /// disorder score, clip to [0, 100] (or [0, 1] for decimals / disorder score), optional rounding to 4 decimals.
    /// </summary>
    /// <param name="sequence">Protein sequence of the 20 standard amino acids (case-insensitive).</param>
    /// <param name="network">A pLDDT network loaded with <see cref="MetapredictNetwork.LoadFromPath(string, PlddtVersion)"/>.</param>
    /// <param name="returnDecimals">Return the 0-1 fraction instead of the 0-100 pLDDT scale (metapredict <c>return_decimals</c>).</param>
    /// <param name="asDisorderScore">Return <c>1 - (pLDDT/100 - base) / (top - base)</c> clipped to [0, 1] (metapredict <c>return_as_disorder_score</c>; implies <paramref name="returnDecimals"/>).</param>
    /// <param name="plddtBase">pLDDT fraction mapped to disorder 1 (metapredict default 0.35).</param>
    /// <param name="plddtTop">pLDDT fraction mapped to disorder 0 (metapredict default 0.95).</param>
    /// <param name="normalized">Clip to the valid range as metapredict does (default); false returns the unclipped values.</param>
    /// <param name="roundValues">Round to 4 decimals in single precision as metapredict's default <c>round_values=True</c> (<c>np.round</c> on the float32 array); default false (full precision).</param>
    /// <exception cref="ArgumentException">The sequence is null/empty or has a non-standard residue, or the network is not a pLDDT network.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="plddtTop"/> is not greater than <paramref name="plddtBase"/>, or a bound is not finite.</exception>
    public static double[] PredictPlddt(string sequence, MetapredictNetwork network, bool returnDecimals = false, bool asDisorderScore = false,
        double plddtBase = 0.35, double plddtTop = 0.95, bool normalized = true, bool roundValues = false)
    {
        ArgumentException.ThrowIfNullOrEmpty(sequence);
        ArgumentNullException.ThrowIfNull(network);
        if (network.PlddtGeneration is not { } generation)
            throw new ArgumentException("Not a pLDDT network: load it with MetapredictNetwork.LoadFromPath(path, PlddtVersion).", nameof(network));
        ArgumentGuard.ThrowIfNotFinite(plddtBase);
        ArgumentGuard.ThrowIfNotFinite(plddtTop);
        if (asDisorderScore && plddtTop <= plddtBase)
            throw new ArgumentOutOfRangeException(nameof(plddtTop), plddtTop, "plddtTop must be greater than plddtBase.");

        if (asDisorderScore) returnDecimals = true;                                   // predictor.py: return_as_disorder_score forces return_decimals
        double multiplier = generation == PlddtVersion.V1 ? 1.0 : 100.0;             // raw output: V1 already 0-100, V2 0-1
        if (returnDecimals) multiplier = generation == PlddtVersion.V1 ? 0.01 : 1.0;
        double max = returnDecimals ? 1.0 : 100.0;
        var values = network.Run(sequence);
        for (int i = 0; i < values.Length; i++)
        {
            double v = values[i] * multiplier;
            if (asDisorderScore) v = 1 - (v - plddtBase) * (1 / (plddtTop - plddtBase));
            if (normalized) v = Math.Clamp(v, 0.0, max);
            values[i] = roundValues ? RoundToFourDecimalsSingle(v) : v;
        }
        return values;
    }

    // numpy.round(float32_array, 4): multiply by 10^4, round half to even, divide, all in float32 (predictor.py round_values=True).
    internal static double RoundToFourDecimalsSingle(double value)
    {
        float f = (float)value;
        return MathF.Round(f * 10000f, MidpointRounding.ToEven) / 10000f;
    }
}
