using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Analysis;

// DynaMine (Cilia, Pancsa, Tompa, Lenaerts, Vranken 2013 Nat Commun 4:2741 "From protein sequence to dynamics and disorder with DynaMine";
// Cilia et al. 2014 NAR 42:W264 "The DynaMine webserver: predicting protein dynamics from sequence"). A linear additive window model: the value of a
// residue is a bias plus, for every residue j of the window centred on it, a correction that depends only on the offset j and on the amino acid at j
// (the trained SVM-regression weights, one table per window size and prediction type). The tables are those of the b2bTools 3.0.9 wheel
// (DynaMine/Predictor.py + models/<type>/read<W>.model[_new].pkl.bz2, plain pickled dictionaries; GPL-3): the per-position residue-set corrections are
// summed per amino acid, the unknown-residue '-' (sequence padding) column is the median of the outlier-filtered column, and the window follows
// the reference rule (> 51 residues: 51; 25..51: 25; 19..24: 19; 5..18: the largest odd window <= length; < 5: no prediction).
// The model table is generated from the reference object by tools/review/oracles/B15/dynamine/gen_dynamine.py (no hand copying).
public static partial class DisorderPredictor
{
    /// <summary>The six DynaMine predictions: backbone and side-chain order parameters (RCI-S2) and the secondary-structure propensities.</summary>
    public enum DynaMineType
    {
        /// <summary>Backbone N-H S2 order parameter (rigid &gt; 0.8; context-dependent 0.69-0.8; flexible &lt; 0.69).</summary>
        Backbone,
        /// <summary>Side-chain S2 order parameter.</summary>
        Sidechain,
        /// <summary>Polyproline II propensity.</summary>
        PPII,
        /// <summary>Random-coil propensity.</summary>
        Coil,
        /// <summary>Beta-sheet propensity.</summary>
        Sheet,
        /// <summary>Alpha-helix propensity.</summary>
        Helix,
    }

    /// <summary>One DynaMine prediction: the window used and one value per residue.</summary>
    public sealed record DynaMineResult(DynaMineType Type, int Window, double[] Values);

    private sealed class DynaMineModel(double bias, double[][] positions)
    {
        public double Bias { get; } = bias;
        // positions[offset][aa column], columns in DynaMineColumns order.
        public double[][] Positions { get; } = positions;
    }

    // Column order of the model table (the reference's `aas`): '-' = padding, X = unknown.
    private const string DynaMineColumns = "-ACDEFGHIKLMNPQRSTVWYX";
    private static readonly Lazy<Dictionary<(DynaMineType, int), DynaMineModel>> DynaMineModels = new(LoadDynaMineModels);

    private static Dictionary<(DynaMineType, int), DynaMineModel> LoadDynaMineModels()
    {
        var asm = typeof(DisorderPredictor).Assembly;
        string name = asm.GetManifestResourceNames().Single(n => n.EndsWith("dynamine_models.txt", StringComparison.Ordinal));
        using var reader = new StreamReader(asm.GetManifestResourceStream(name)!, Encoding.UTF8);
        var models = new Dictionary<(DynaMineType, int), DynaMineModel>();
        (DynaMineType, int) key = default;
        double bias = 0;
        var rows = new List<double[]>();
        void Flush()
        {
            if (rows.Count > 0) models[key] = new DynaMineModel(bias, rows.ToArray());
            rows.Clear();
        }
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
        {
            if (line.Length == 0 || line[0] == '#') continue;
            var f = line.Split(' ');
            if (f[0] == "M")
            {
                Flush();
                key = (Enum.Parse<DynaMineType>(f[1], ignoreCase: true), int.Parse(f[2], CultureInfo.InvariantCulture));
                bias = double.Parse(f[3], CultureInfo.InvariantCulture);
            }
            else
            {
                var row = new double[DynaMineColumns.Length];
                for (int i = 0; i < row.Length; i++) row[i] = double.Parse(f[i + 1], CultureInfo.InvariantCulture);
                rows.Add(row);
            }
        }
        Flush();
        return models;
    }

    /// <summary>The window sizes of the model table of a prediction type (the reference loads every size it finds).</summary>
    public static IReadOnlyList<int> DynaMineWindows(DynaMineType type)
    {
        if (!Enum.IsDefined(type)) throw new ArgumentOutOfRangeException(nameof(type), type, "Unknown DynaMine prediction type.");
        return DynaMineModels.Value.Keys.Where(k => k.Item1 == type).Select(k => k.Item2).OrderBy(w => w).ToArray();
    }

    /// <summary>The window DynaMine selects for a sequence length (<c>predictSeqs</c>): 51 above 51 residues, 25 from 25, 19 from 19, otherwise the length (minus one when even); 5 for 5.</summary>
    /// <exception cref="ArgumentOutOfRangeException">The length is below 5 (the reference makes no prediction).</exception>
    public static int DynaMineAutomaticWindow(int length)
    {
        if (length < 5) throw new ArgumentOutOfRangeException(nameof(length), length, "DynaMine predicts nothing for fewer than 5 residues.");
        if (length > 51) return 51;
        if (length >= 25) return 25;
        if (length >= 19) return 19;
        return length % 2 == 0 ? length - 1 : length;
    }

    /// <summary>
    /// DynaMine prediction of one type: backbone / side-chain S2 order parameters or the PPII, coil, sheet and helix propensities of every residue,
    /// from the sequence alone (additive window model; values are the model's, they are not clipped).
    /// </summary>
    /// <param name="sequence">Protein sequence; whitespace is skipped, letters are upper-cased (as the b2bTools reader); every character other than the 20 amino acids and '-' is the unknown residue X (the reference's <c>correctFragment</c>).</param>
    /// <param name="type">The prediction type.</param>
    /// <param name="forceWindow">Window size instead of the automatic one (the reference's <c>force_windowsize</c>); must be a size of the model table (<see cref="DynaMineWindows"/>).</param>
    /// <exception cref="ArgumentException">The sequence has fewer than 5 residues, or the forced window has no model.</exception>
    public static DynaMineResult PredictDynaMine(string sequence, DynaMineType type = DynaMineType.Backbone, int? forceWindow = null)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        if (!Enum.IsDefined(type)) throw new ArgumentOutOfRangeException(nameof(type), type, "Unknown DynaMine prediction type.");
        var residues = sequence.Where(c => c > ' ').Select(char.ToUpperInvariant).ToArray();
        if (residues.Length < 5) throw new ArgumentException("DynaMine predicts nothing for fewer than 5 residues.", nameof(sequence));

        int window = forceWindow ?? DynaMineAutomaticWindow(residues.Length);
        if (!DynaMineModels.Value.TryGetValue((type, window), out var model))
            throw new ArgumentException($"DynaMine has no {type} model for window {window}; sizes: {string.Join(", ", DynaMineWindows(type))}.", nameof(forceWindow));

        int tail = (window - 1) / 2;
        int length = residues.Length + 2 * tail;
        var columns = new int[length];
        for (int i = 0; i < length; i++)
        {
            int k = i - tail;
            char c = k < 0 || k >= residues.Length ? '-' : residues[k];
            int col = DynaMineColumns.IndexOf(c);
            columns[i] = col >= 0 ? col : DynaMineColumns.IndexOf('X');
        }

        // Same loop order as Predictor.computePredictions so that the additions happen in the same order.
        var preds = new double[length];
        Array.Fill(preds, model.Bias);
        for (int seqPos = 0; seqPos < length; seqPos++)
        {
            int predPosBase = tail + seqPos;
            int col = columns[seqPos];
            for (int other = Math.Max(0, seqPos - tail); other < Math.Min(length, seqPos + tail + 1); other++)
                preds[other] += model.Positions[predPosBase - other][col];
        }
        return new DynaMineResult(type, window, preds[tail..^tail]);
    }

    /// <summary>All six DynaMine predictions of one sequence (the b2bTools default: backbone, sidechain, ppII, coil, sheet, helix).</summary>
    public static IReadOnlyDictionary<DynaMineType, DynaMineResult> PredictDynaMineAll(string sequence, int? forceWindow = null) =>
        Enum.GetValues<DynaMineType>().ToDictionary(t => t, t => PredictDynaMine(sequence, t, forceWindow));
}
