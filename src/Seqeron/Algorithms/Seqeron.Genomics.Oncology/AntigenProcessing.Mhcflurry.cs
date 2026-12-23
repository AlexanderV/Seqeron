using System.Text;
using System.Text.Json;

namespace Seqeron.Genomics.Oncology;

/// <summary>A float32 array of a processing network in Keras weight order (<c>Shape</c>, C-order <c>Data</c>).</summary>
/// <param name="Shape">The array shape.</param>
/// <param name="Data">The values in row-major order.</param>
public sealed record ProcessingArray(int[] Shape, float[] Data);

/// <summary>Convolutional activation of an MHCflurry processing network.</summary>
public enum ProcessingActivation
{
    /// <summary>Rectified linear unit.</summary>
    Relu,

    /// <summary>Hyperbolic tangent.</summary>
    Tanh,
}

/// <summary>Hyperparameters of one MHCflurry processing network that the forward pass needs.</summary>
/// <param name="NFlankLength">Residues of the N-terminal flank used (0 for the without-flanks networks).</param>
/// <param name="CFlankLength">Residues of the C-terminal flank used.</param>
/// <param name="PeptideMaxLength">Longest peptide (15 for the released networks).</param>
/// <param name="FlankingAverages">Whether the flank-average branches exist.</param>
/// <param name="Activation">The convolutional activation.</param>
public sealed record ProcessingNetworkConfig(int NFlankLength, int CFlankLength, int PeptideMaxLength, bool FlankingAverages, ProcessingActivation Activation);

/// <summary>
/// One network of the MHCflurry 2.0 antigen-processing predictor (O'Donnell, Rubinsteyn, Laserson 2020, Cell Syst
/// 11:42, doi:10.1016/j.cels.2020.06.010; mhcflurry 2.5.45 <c>class1_processing_neural_network.py</c>, Apache-2.0): a BLOSUM62-encoded
/// N-flank + peptide + C-flank layout, a Conv1D layer, two stacked kernel-1 convolutions that predict an N-terminal and a
/// C-terminal cut score per position, optional flank-average branches and a sigmoid output. Weights are caller-supplied in
/// Keras order (NEO-PROCESS-001 Evidence S9 point 3). Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
public sealed class MhcflurryProcessingNetwork
{
    private const string AminoAcidOrder = "ACDEFGHIKLMNPQRSTVWYX";
    private const int Width = 21;

    private static readonly int[] ResidueIndex = BuildResidueIndex();
    private static readonly int[][] Blosum = BuildBlosum();

    private readonly int _nl;
    private readonly int _cl;
    private readonly int _pmax;
    private readonly bool _nAvg;
    private readonly bool _cAvg;
    private readonly bool _relu;
    private readonly int _kernel;
    private readonly int _filters;
    private readonly int _dense;
    private readonly double[] _conv;
    private readonly double[] _convBias;
    private readonly double[] _nPost0;
    private readonly double[] _nPost0Bias;
    private readonly double[] _cPost0;
    private readonly double[] _cPost0Bias;
    private readonly double[] _nPost1;
    private readonly double _nPost1Bias;
    private readonly double[] _cPost1;
    private readonly double _cPost1Bias;
    private readonly double[] _nAvgKernel = [];
    private readonly double _nAvgBias;
    private readonly double[] _cAvgKernel = [];
    private readonly double _cAvgBias;
    private readonly double[] _output;
    private readonly double _outputBias;

    private MhcflurryProcessingNetwork(ProcessingNetworkConfig config, IReadOnlyList<ProcessingArray> w)
    {
        _nl = config.NFlankLength;
        _cl = config.CFlankLength;
        _pmax = config.PeptideMaxLength;
        _nAvg = config.FlankingAverages && _nl > 0;
        _cAvg = config.FlankingAverages && _cl > 0;
        _relu = config.Activation == ProcessingActivation.Relu;

        // conv (2) + n/c post-0 and post-1 (8) + optional average pairs (2 each) + output (2).
        int expected = 10 + (_nAvg ? 2 : 0) + (_cAvg ? 2 : 0) + 2;
        if (w.Count != expected)
        {
            throw new ArgumentException($"Expected {expected} weight arrays in Keras order for this configuration, got {w.Count}.", nameof(w));
        }
        for (int i = 0; i < w.Count; i++)
        {
            ArgumentNullException.ThrowIfNull(w[i], $"weights[{i}]");
            ArgumentNullException.ThrowIfNull(w[i].Shape, $"weights[{i}].Shape");
            ArgumentNullException.ThrowIfNull(w[i].Data, $"weights[{i}].Data");
            long product = 1;
            foreach (int d in w[i].Shape)
            {
                if (d <= 0)
                {
                    throw new ArgumentException($"weights[{i}] has a non-positive dimension.", nameof(w));
                }
                product *= d;
            }
            if (product != w[i].Data.Length)
            {
                throw new ArgumentException($"weights[{i}] has {w[i].Data.Length} values but shape {string.Join("x", w[i].Shape)}.", nameof(w));
            }
        }

        int[] convShape = w[0].Shape;
        if (convShape.Length != 3 || convShape[1] != Width)
        {
            throw new ArgumentException($"weights[0] must be the convolution kernel (K, {Width}, F), got shape {string.Join("x", convShape)}.", nameof(w));
        }
        _kernel = convShape[0];
        _filters = convShape[2];
        if (w[2].Shape.Length != 3)
        {
            throw new ArgumentException("weights[2] must be the n_post_0 kernel (1, F, d).", nameof(w));
        }
        _dense = w[2].Shape[2];
        Expect(w, 1, _filters);
        Expect(w, 2, 1, _filters, _dense);
        Expect(w, 3, _dense);
        Expect(w, 4, 1, _filters, _dense);
        Expect(w, 5, _dense);
        Expect(w, 6, 1, _dense, 1);
        Expect(w, 7, 1);
        Expect(w, 8, 1, _dense, 1);
        Expect(w, 9, 1);
        int next = 10;
        if (_nAvg)
        {
            Expect(w, next, _filters, 1);
            Expect(w, next + 1, 1);
            next += 2;
        }
        if (_cAvg)
        {
            Expect(w, next, _filters, 1);
            Expect(w, next + 1, 1);
            next += 2;
        }
        int features = 4 + (_nAvg ? 1 : 0) + (_cAvg ? 1 : 0);
        Expect(w, next, features, 1);
        Expect(w, next + 1, 1);

        if (_kernel % 2 == 0)
        {
            throw new NotSupportedException($"Even convolution kernels (K = {_kernel}) are not supported: TensorFlow and PyTorch 'same' padding place the extra pad on different sides.");
        }

        _conv = ToDouble(w[0]);
        _convBias = ToDouble(w[1]);
        _nPost0 = ToDouble(w[2]);
        _nPost0Bias = ToDouble(w[3]);
        _cPost0 = ToDouble(w[4]);
        _cPost0Bias = ToDouble(w[5]);
        _nPost1 = ToDouble(w[6]);
        _nPost1Bias = w[7].Data[0];
        _cPost1 = ToDouble(w[8]);
        _cPost1Bias = w[9].Data[0];
        next = 10;
        if (_nAvg)
        {
            _nAvgKernel = ToDouble(w[next]);
            _nAvgBias = w[next + 1].Data[0];
            next += 2;
        }
        if (_cAvg)
        {
            _cAvgKernel = ToDouble(w[next]);
            _cAvgBias = w[next + 1].Data[0];
            next += 2;
        }
        _output = ToDouble(w[next]);
        _outputBias = w[next + 1].Data[0];
    }

    /// <summary>Total layout length <c>nFlankLength + peptideMaxLength + cFlankLength</c>.</summary>
    public int LayoutLength => _nl + _pmax + _cl;

    /// <summary>Longest accepted peptide.</summary>
    public int PeptideMaxLength => _pmax;

    /// <summary>
    /// Creates a network from its configuration and weights in Keras order: conv1 (K,21,F), bias; n_post_0 (1,F,d), bias;
    /// c_post_0, bias; n_post_1 (1,d,1), bias; c_post_1, bias; [n_avg (F,1), bias; c_avg (F,1), bias]; output (nfeat,1), bias
    /// (the average pairs exist only with flanking averages and a non-empty flank). Kernel size and filter count come from
    /// the shapes. Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="config">The hyperparameters.</param>
    /// <param name="kerasOrderWeights">The weight arrays.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">Wrong array count or shape, or a negative flank length.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A flank length is negative or the peptide maximum is below 1.</exception>
    /// <exception cref="NotSupportedException">Even kernel size or an undefined activation.</exception>
    public static MhcflurryProcessingNetwork Create(ProcessingNetworkConfig config, IReadOnlyList<ProcessingArray> kerasOrderWeights)
    {
        ArgumentNullException.ThrowIfNull(config);
        ArgumentNullException.ThrowIfNull(kerasOrderWeights);
        ArgumentOutOfRangeException.ThrowIfNegative(config.NFlankLength);
        ArgumentOutOfRangeException.ThrowIfNegative(config.CFlankLength);
        ArgumentOutOfRangeException.ThrowIfLessThan(config.PeptideMaxLength, 1);
        if (config.Activation is not (ProcessingActivation.Relu or ProcessingActivation.Tanh))
        {
            throw new NotSupportedException($"Unknown convolutional activation {config.Activation}.");
        }
        return new MhcflurryProcessingNetwork(config, kerasOrderWeights);
    }

    /// <summary>
    /// The fixed-length layout (MHCflurry <c>FlankingEncoding</c>): the N flank right-aligned (left-padded with X, only the
    /// last <paramref name="nFlankLength"/> residues kept), the peptide, the C flank (only the first
    /// <paramref name="cFlankLength"/> residues kept), right-padded with X to <c>nFlankLength + peptideMaxLength + cFlankLength</c>.
    /// Letters are kept as given. Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="peptide">Peptide of 1..peptideMaxLength letters.</param>
    /// <param name="nFlank">N-terminal flank (may be empty).</param>
    /// <param name="cFlank">C-terminal flank (may be empty).</param>
    /// <param name="nFlankLength">N-flank slots.</param>
    /// <param name="cFlankLength">C-flank slots.</param>
    /// <param name="peptideMaxLength">Peptide slots.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Peptide length outside 1..peptideMaxLength or a negative length.</exception>
    public static string EncodeLayout(string peptide, string nFlank, string cFlank, int nFlankLength, int cFlankLength, int peptideMaxLength)
    {
        ArgumentNullException.ThrowIfNull(peptide);
        ArgumentNullException.ThrowIfNull(nFlank);
        ArgumentNullException.ThrowIfNull(cFlank);
        ArgumentOutOfRangeException.ThrowIfNegative(nFlankLength);
        ArgumentOutOfRangeException.ThrowIfNegative(cFlankLength);
        ArgumentOutOfRangeException.ThrowIfLessThan(peptideMaxLength, 1);
        if (peptide.Length < 1 || peptide.Length > peptideMaxLength)
        {
            throw new ArgumentOutOfRangeException(nameof(peptide), peptide.Length, $"Peptide length must be 1..{peptideMaxLength}.");
        }
        var sb = new StringBuilder(nFlankLength + peptideMaxLength + cFlankLength);
        if (nFlankLength > 0)
        {
            sb.Append(nFlank.Length >= nFlankLength ? nFlank[^nFlankLength..] : new string('X', nFlankLength - nFlank.Length) + nFlank);
        }
        sb.Append(peptide);
        if (cFlankLength > 0)
        {
            sb.Append(cFlank.Length >= cFlankLength ? cFlank[..cFlankLength] : cFlank);
        }
        sb.Append('X', nFlankLength + peptideMaxLength + cFlankLength - sb.Length);
        return sb.ToString();
    }

    /// <summary>
    /// The BLOSUM62 encoding score used by the network: the standard BLOSUM62 for two of the 20 amino acids, 0 against X,
    /// X versus X = 1 (mhcflurry <c>amino_acid.py</c>, order <c>ACDEFGHIKLMNPQRSTVWYX</c>). Any other letter reads as X.
    /// </summary>
    /// <param name="a">Row residue.</param>
    /// <param name="b">Column residue.</param>
    public static int EncodingScore(char a, char b) => Blosum[ResidueIndex[Clamp(a)]][ResidueIndex[Clamp(b)]];

    /// <summary>
    /// Processing score of a peptide in its flanks: sigmoid output in (0, 1) (probability-like, higher = more favourable
    /// processing). Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="peptide">Peptide of 1..peptideMaxLength letters (lower case and non-standard letters are read as in MHCflurry: upper-cased, unknown = X).</param>
    /// <param name="nFlank">N-terminal flank in the source protein (may be empty).</param>
    /// <param name="cFlank">C-terminal flank in the source protein (may be empty).</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Peptide length outside 1..peptideMaxLength.</exception>
    public double Predict(string peptide, string nFlank = "", string cFlank = "")
    {
        string layout = EncodeLayout(peptide, nFlank, cFlank, _nl, _cl, _pmax);
        int len = layout.Length;
        int l = peptide.Length;
        int f = _filters;

        // conv = act(Conv1D_same(x)), x[pos] = BLOSUM62 row of the residue at pos.
        var conv = new double[len * f];
        int pad = (_kernel - 1) / 2;
        for (int pos = 0; pos < len; pos++)
        {
            Span<double> row = conv.AsSpan(pos * f, f);
            _convBias.CopyTo(row);
            for (int k = 0; k < _kernel; k++)
            {
                int src = pos + k - pad;
                if (src < 0 || src >= len)
                {
                    continue;
                }
                int[] x = Blosum[ResidueIndex[Clamp(layout[src])]];
                for (int c = 0; c < Width; c++)
                {
                    int xc = x[c];
                    if (xc == 0)
                    {
                        continue;
                    }
                    ReadOnlySpan<double> kernel = _conv.AsSpan((k * Width + c) * f, f);
                    for (int j = 0; j < f; j++)
                    {
                        row[j] += xc * kernel[j];
                    }
                }
            }
            for (int j = 0; j < f; j++)
            {
                row[j] = Activate(row[j]);
            }
        }

        double[] n = CutScores(conv, len, _nPost0, _nPost0Bias, _nPost1, _nPost1Bias);
        double[] c2 = CutScores(conv, len, _cPost0, _cPost0Bias, _cPost1, _cPost1Bias);

        var features = new List<double>(6)
        {
            n[_nl],
            -MaskedMax(n, _nl + 1, _nl + l),
        };
        if (_nAvg)
        {
            features.Add(FlankAverage(conv, len, 0, _nl, _nAvgKernel, _nAvgBias));
        }
        features.Add(c2[_nl + l - 1]);
        features.Add(-MaskedMax(c2, _nl, _nl + l - 1));
        if (_cAvg)
        {
            features.Add(FlankAverage(conv, len, _nl + l, _nl + l + _cl, _cAvgKernel, _cAvgBias));
        }

        double z = _outputBias;
        for (int i = 0; i < features.Count; i++)
        {
            z += features[i] * _output[i];
        }
        return 1.0 / (1.0 + Math.Exp(-z));
    }

    /// <summary>Scores several peptides (same semantics as <see cref="Predict"/> for each).</summary>
    /// <param name="inputs">Peptide with its flanks.</param>
    /// <exception cref="ArgumentNullException"><paramref name="inputs"/> is null.</exception>
    public double[] PredictBatch(IReadOnlyList<(string Peptide, string NFlank, string CFlank)> inputs)
    {
        ArgumentNullException.ThrowIfNull(inputs);
        var result = new double[inputs.Count];
        for (int i = 0; i < result.Length; i++)
        {
            result[i] = Predict(inputs[i].Peptide, inputs[i].NFlank, inputs[i].CFlank);
        }
        return result;
    }

    // tanh(Conv1D_k1(act(Conv1D_k1(conv)))): one scalar per position.
    private double[] CutScores(double[] conv, int len, double[] post0, double[] post0Bias, double[] post1, double post1Bias)
    {
        var result = new double[len];
        var hidden = new double[_dense];
        for (int pos = 0; pos < len; pos++)
        {
            post0Bias.CopyTo(hidden, 0);
            int baseIndex = pos * _filters;
            for (int j = 0; j < _filters; j++)
            {
                double v = conv[baseIndex + j];
                for (int d = 0; d < _dense; d++)
                {
                    hidden[d] += v * post0[j * _dense + d];
                }
            }
            double z = post1Bias;
            for (int d = 0; d < _dense; d++)
            {
                z += Activate(hidden[d]) * post1[d];
            }
            result[pos] = Math.Tanh(z);
        }
        return result;
    }

    // tanh(dense(sum_{pos in [lo,hi)} (conv+1) / seq_len - 1)): the division by the FULL sequence length reproduces the TensorFlow masking quirk of the tool.
    private double FlankAverage(double[] conv, int len, int lo, int hi, double[] kernel, double bias)
    {
        double z = bias;
        for (int j = 0; j < _filters; j++)
        {
            double sum = 0;
            for (int pos = lo; pos < hi; pos++)
            {
                sum += conv[pos * _filters + j] + 1.0;
            }
            z += (sum / len - 1.0) * kernel[j];
        }
        return Math.Tanh(z);
    }

    // max over v[lo..hi) of the masked value, -1 when the range is empty (the tool's (v+1)*mask max minus 1).
    private static double MaskedMax(double[] v, int lo, int hi)
    {
        double max = -1.0;
        bool any = false;
        for (int i = lo; i < hi; i++)
        {
            if (!any || v[i] > max)
            {
                max = v[i];
                any = true;
            }
        }
        return any ? max : -1.0;
    }

    private double Activate(double v) => _relu ? Math.Max(v, 0.0) : Math.Tanh(v);

    private static char Clamp(char c) => c < 128 ? char.ToUpperInvariant(c) : 'X';

    private static double[] ToDouble(ProcessingArray a)
    {
        var d = new double[a.Data.Length];
        for (int i = 0; i < d.Length; i++)
        {
            d[i] = a.Data[i];
        }
        return d;
    }

    private static void Expect(IReadOnlyList<ProcessingArray> w, int index, params int[] shape)
    {
        if (!w[index].Shape.AsSpan().SequenceEqual(shape))
        {
            throw new ArgumentException($"weights[{index}] must have shape {string.Join("x", shape)}, got {string.Join("x", w[index].Shape)}.", nameof(w));
        }
    }

    private static int[] BuildResidueIndex()
    {
        var map = new int[128];
        Array.Fill(map, AminoAcidOrder.Length - 1);
        for (int i = 0; i < AminoAcidOrder.Length; i++)
        {
            map[AminoAcidOrder[i]] = i;
        }
        return map;
    }

    // mhcflurry amino_acid.py BLOSUM62_MATRIX: standard BLOSUM62 for the 20 amino acids (canonical copy of ProteinAligner), X row/column 0, X,X = 1.
    private static int[][] BuildBlosum()
    {
        int n = AminoAcidOrder.Length;
        var matrix = new int[n][];
        for (int i = 0; i < n; i++)
        {
            matrix[i] = new int[n];
            for (int j = 0; j < n - 1; j++)
            {
                matrix[i][j] = i == n - 1 ? 0 : Seqeron.Genomics.Alignment.ProteinAligner.Score(AminoAcidOrder[i], AminoAcidOrder[j]);
            }
        }
        matrix[n - 1][n - 1] = 1;
        return matrix;
    }
}

/// <summary>
/// The MHCflurry 2.0 antigen-processing predictor: the arithmetic mean of an ensemble of
/// <see cref="MhcflurryProcessingNetwork"/> outputs (mhcflurry <c>Class1ProcessingPredictor.predict</c>). Hyperparameters
/// are per network (the released ensemble is heterogeneous). Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
public sealed class MhcflurryProcessingPredictor
{
    private readonly IReadOnlyList<MhcflurryProcessingNetwork> _networks;

    /// <summary>Creates an ensemble.</summary>
    /// <param name="networks">At least one network.</param>
    /// <exception cref="ArgumentNullException"><paramref name="networks"/> or an element is null.</exception>
    /// <exception cref="ArgumentException">The list is empty.</exception>
    public MhcflurryProcessingPredictor(IReadOnlyList<MhcflurryProcessingNetwork> networks)
    {
        ArgumentNullException.ThrowIfNull(networks);
        if (networks.Count == 0)
        {
            throw new ArgumentException("An ensemble needs at least one network.", nameof(networks));
        }
        foreach (MhcflurryProcessingNetwork network in networks)
        {
            ArgumentNullException.ThrowIfNull(network, nameof(networks));
        }
        _networks = [.. networks];
    }

    /// <summary>Number of networks.</summary>
    public int NetworkCount => _networks.Count;

    /// <summary>Mean of the network outputs (see <see cref="MhcflurryProcessingNetwork.Predict"/>).</summary>
    /// <param name="peptide">Peptide of 1..15 letters.</param>
    /// <param name="nFlank">N-terminal flank.</param>
    /// <param name="cFlank">C-terminal flank.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Peptide length out of range.</exception>
    public double Predict(string peptide, string nFlank = "", string cFlank = "")
    {
        double sum = 0;
        foreach (MhcflurryProcessingNetwork network in _networks)
        {
            sum += network.Predict(peptide, nFlank, cFlank);
        }
        return sum / _networks.Count;
    }

    /// <summary>
    /// Loads a released MHCflurry processing model directory (<c>processing_predictor_with_flanks</c> or
    /// <c>..._without_flanks</c> of <c>models_class1_presentation</c>): <c>manifest.csv</c> (columns <c>model_name</c>,
    /// <c>config_json</c>) gives each network's hyperparameters, <c>weights_&lt;model_name&gt;.npz</c> its arrays (read with
    /// <see cref="MhcflurryWeightPack.ReadNpz"/>). The weights are Apache-2.0 and not shipped with the library.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="modelDirectory">The directory.</param>
    /// <exception cref="ArgumentNullException"><paramref name="modelDirectory"/> is null.</exception>
    /// <exception cref="DirectoryNotFoundException">The directory does not exist.</exception>
    /// <exception cref="InvalidDataException">Malformed manifest, config or weights.</exception>
    /// <exception cref="NotSupportedException">An unsupported activation or an even kernel.</exception>
    public static MhcflurryProcessingPredictor Load(string modelDirectory)
    {
        ArgumentNullException.ThrowIfNull(modelDirectory);
        if (!Directory.Exists(modelDirectory))
        {
            throw new DirectoryNotFoundException($"Model directory '{modelDirectory}' does not exist.");
        }
        string manifestPath = Path.Combine(modelDirectory, "manifest.csv");
        if (!File.Exists(manifestPath))
        {
            throw new InvalidDataException($"'{manifestPath}' not found.");
        }
        List<string[]> records = ReadCsv(File.ReadAllText(manifestPath));
        if (records.Count < 2)
        {
            throw new InvalidDataException("manifest.csv lists no model.");
        }
        int nameColumn = Array.IndexOf(records[0], "model_name");
        int configColumn = Array.IndexOf(records[0], "config_json");
        if (nameColumn < 0 || configColumn < 0)
        {
            throw new InvalidDataException("manifest.csv needs the columns model_name and config_json.");
        }
        var networks = new List<MhcflurryProcessingNetwork>();
        for (int r = 1; r < records.Count; r++)
        {
            string[] row = records[r];
            if (row.Length <= Math.Max(nameColumn, configColumn))
            {
                throw new InvalidDataException($"manifest.csv row {r} is short.");
            }
            string name = row[nameColumn].Trim();
            if (name.Length == 0 || Path.GetFileName(name) != name)
            {
                throw new InvalidDataException($"manifest.csv model_name '{name}' is blank or not a plain file name.");
            }
            ProcessingNetworkConfig config = ParseConfig(row[configColumn], name);
            string weightsPath = Path.Combine(modelDirectory, $"weights_{name}.npz");
            if (!File.Exists(weightsPath))
            {
                throw new InvalidDataException($"'{weightsPath}' not found.");
            }
            using FileStream stream = File.OpenRead(weightsPath);
            var arrays = MhcflurryWeightPack.ReadNpz(stream).Select(a => new ProcessingArray(a.Shape, a.Data)).ToList();
            try
            {
                networks.Add(MhcflurryProcessingNetwork.Create(config, arrays));
            }
            catch (ArgumentException e)
            {
                throw new InvalidDataException($"Model '{name}': {e.Message}", e);
            }
        }
        return new MhcflurryProcessingPredictor(networks);
    }

    private static ProcessingNetworkConfig ParseConfig(string configJson, string name)
    {
        try
        {
            using JsonDocument document = JsonDocument.Parse(configJson);
            if (!document.RootElement.TryGetProperty("hyperparameters", out JsonElement h) || h.ValueKind != JsonValueKind.Object)
            {
                throw new InvalidDataException($"Model '{name}': config_json has no 'hyperparameters' object.");
            }
            int nl = RequiredInt(h, "n_flank_length", name);
            int cl = RequiredInt(h, "c_flank_length", name);
            int pmax = RequiredInt(h, "peptide_max_length", name);
            bool avg = h.TryGetProperty("flanking_averages", out JsonElement a) && a.ValueKind == JsonValueKind.True;
            string activation = h.TryGetProperty("convolutional_activation", out JsonElement act) && act.ValueKind == JsonValueKind.String
                ? act.GetString()!
                : throw new InvalidDataException($"Model '{name}': hyperparameters lack convolutional_activation.");
            ProcessingActivation parsed = activation switch
            {
                "relu" => ProcessingActivation.Relu,
                "tanh" => ProcessingActivation.Tanh,
                _ => throw new NotSupportedException($"Model '{name}': activation '{activation}' is not supported (relu, tanh)."),
            };
            return new ProcessingNetworkConfig(nl, cl, pmax, avg, parsed);
        }
        catch (JsonException e)
        {
            throw new InvalidDataException($"Model '{name}': config_json is not valid JSON.", e);
        }
    }

    private static int RequiredInt(JsonElement h, string key, string name) =>
        h.TryGetProperty(key, out JsonElement v) && v.ValueKind == JsonValueKind.Number && v.TryGetInt32(out int value)
            ? value
            : throw new InvalidDataException($"Model '{name}': hyperparameters lack the integer '{key}'.");

    // RFC 4180 reader (quoted fields, doubled quotes, embedded newlines); blank records skipped.
    private static List<string[]> ReadCsv(string text)
    {
        var records = new List<string[]>();
        var fields = new List<string>();
        var field = new StringBuilder();
        bool quoted = false;
        bool any = false;
        for (int i = 0; i < text.Length; i++)
        {
            char c = text[i];
            if (quoted)
            {
                if (c == '"' && i + 1 < text.Length && text[i + 1] == '"')
                {
                    field.Append('"');
                    i++;
                }
                else if (c == '"')
                {
                    quoted = false;
                }
                else
                {
                    field.Append(c);
                }
                continue;
            }
            switch (c)
            {
                case '"':
                    quoted = true;
                    any = true;
                    break;
                case ',':
                    fields.Add(field.ToString());
                    field.Clear();
                    any = true;
                    break;
                case '\r':
                    break;
                case '\n':
                    if (any || field.Length > 0)
                    {
                        fields.Add(field.ToString());
                        records.Add([.. fields]);
                    }
                    fields.Clear();
                    field.Clear();
                    any = false;
                    break;
                default:
                    field.Append(c);
                    any = true;
                    break;
            }
        }
        if (quoted)
        {
            throw new InvalidDataException("manifest.csv has an unterminated quoted field.");
        }
        if (any || field.Length > 0)
        {
            fields.Add(field.ToString());
            records.Add([.. fields]);
        }
        return records;
    }
}
