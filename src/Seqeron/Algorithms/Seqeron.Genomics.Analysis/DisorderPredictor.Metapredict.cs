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

        /// <summary>The network generation this file was loaded as.</summary>
        public MetapredictVersion Version { get; }

        /// <summary>LSTM hidden size per direction.</summary>
        public int HiddenSize { get; }

        /// <summary>Number of stacked bidirectional LSTM layers.</summary>
        public int LayerCount => _layers.Length;

        /// <summary>The published default disorder threshold of this generation (0.42 for V1, 0.5 for V2/V3; metapredict parameters.py).</summary>
        public double DefaultThreshold => Version == MetapredictVersion.V1 ? 0.42 : 0.5;

        private MetapredictNetwork(MetapredictVersion version, int hidden, LstmDirection[][] layers, float[]? nw, float[]? nb, float[] fcW, float fcB)
        {
            Version = version;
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

        /// <summary>Loads a network from <paramref name="path"/>; a directory is searched for the generation's <see cref="DefaultFileName"/> (also under <c>metapredict/backend/networks</c>).</summary>
        /// <exception cref="ArgumentException">The path is null or empty.</exception>
        /// <exception cref="FileNotFoundException">The file is missing.</exception>
        /// <exception cref="FormatException">The file is not a readable network of this generation.</exception>
        public static MetapredictNetwork LoadFromPath(string path, MetapredictVersion version)
        {
            ArgumentException.ThrowIfNullOrEmpty(path);
            if (Directory.Exists(path))
            {
                string name = DefaultFileName(version);
                string[] candidates = { Path.Combine(path, name), Path.Combine(path, "metapredict", "backend", "networks", name), Path.Combine(path, "backend", "networks", name) };
                path = candidates.FirstOrDefault(File.Exists) ?? throw new FileNotFoundException($"{name} not found under '{path}'.", name);
            }
            using var stream = File.OpenRead(path);
            return Load(stream, version);
        }

        /// <summary>Loads a network from a PyTorch file stream.</summary>
        /// <exception cref="ArgumentNullException"><paramref name="stream"/> is null.</exception>
        /// <exception cref="FormatException">The stream is not a readable network of this generation.</exception>
        public static MetapredictNetwork Load(Stream stream, MetapredictVersion version)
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
                return new MetapredictNetwork(version, hidden, stack,
                    Get("layer_norm.weight", 2 * hidden), Get("layer_norm.bias", 2 * hidden),
                    Get("linear_layers.0.weight", 1, 2 * hidden), Get("linear_layers.0.bias", 1)[0]);
            }
            if (t.ContainsKey("layer_norm.weight"))
                throw new FormatException($"{version} has no LayerNorm; the file looks like a V3 network.");
            return new MetapredictNetwork(version, hidden, stack, null, null, Get("fc.weight", 1, 2 * hidden), Get("fc.bias", 1)[0]);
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
        var scores = network.Run(sequence);
        if (normalized)
            for (int i = 0; i < scores.Length; i++) scores[i] = Math.Clamp(scores[i], 0.0, 1.0);
        return scores;
    }
}
