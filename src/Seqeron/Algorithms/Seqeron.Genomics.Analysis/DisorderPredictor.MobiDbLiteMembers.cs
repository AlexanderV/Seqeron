using System.Globalization;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Analysis;

// Consensus members of MobiDB-lite (Necci 2021, Bioinformatics 36:5533; Mehdiabadi 2025, Bioinformatics 41:btaf297) that are
// implemented here from their open algorithms: IUPred 1.0 long/short (C program iupred_string), GlobPlot (Linding 2003) and
// DisEMBL 1.4 hot loops / REM465 (Linding 2003, C program disembl.c), each followed by the TISEAN sav_gol filter exactly as
// MobiDB-lite's wrappers (iupred.py, globplot.py, disembl.py, tisean.py) call it. Their parameter files are third-party property
// (IUPred: ELTE academic licence; DisEMBL: GPL-2.0 source headers; MIT-licensed Seqeron does not bundle either) and are loaded
// from the caller's own copy of MobiDB-lite / the original programs.
public static partial class DisorderPredictor
{
    #region TISEAN sav_gol

    /// <summary>
    /// TISEAN 2.1 <c>sav_gol -D deriv -n nb,nf</c> (polynomial power 2): Savitzky–Golay filter / derivative by least squares
    /// over the window [i − nb, i + nf]; the first <paramref name="before"/> and last <paramref name="after"/> values are copied
    /// unchanged for deriv = 0 and set to 0 for deriv &gt; 0 (<c>sav_gol.c</c>).
    /// </summary>
    private static double[] TiseanSavGol(double[] series, int before, int after, int derivative, int power = 2)
    {
        int length = series.Length;
        int width = before + after + 1;

        // mat[i][j] = Σ_k k^(i+j), k = −nb..nf; coefficients = inverse(mat) · (j − nb)^k.
        var mat = new double[power + 1, power + 1];
        for (int i = 0; i <= power; i++)
            for (int j = 0; j <= power; j++)
            {
                double sum = 0;
                for (int k = -before; k <= after; k++)
                    sum += Math.Pow(k, i + j);
                mat[i, j] = sum;
            }
        var inverse = InvertMatrix(mat, power + 1);
        var coefficient = new double[width];
        for (int j = 0; j < width; j++)
        {
            double sum = 0;
            for (int k = 0; k <= power; k++)
                sum += inverse[derivative, k] * Math.Pow(j - before, k);
            coefficient[j] = sum;
        }
        double norm = 1.0;
        for (int i = 2; i <= derivative; i++) norm *= i;
        norm = 1.0 / norm;

        var result = new double[length];
        for (int i = 0; i < before && i < length; i++)
            result[i] = derivative == 0 ? series[i] : 0.0;
        for (int i = before; i < length - after; i++)
        {
            double help = 0;
            for (int j = -before; j <= after; j++)
                help += coefficient[j + before] * series[i + j];
            result[i] = help * norm;
        }
        for (int i = Math.Max(length - after, 0); i < length; i++)
            result[i] = derivative == 0 ? series[i] : 0.0;
        return result;
    }

    /// <summary>
    /// MobiDB-lite <c>tisean.smooth(bindir, derivative, smooth_frame, scores)</c>: frame reduced to ⌊n/2⌋ when n &lt; 2·frame
    /// (frame 0 → 1 only when n ≥ 2·frame), <c>sav_gol</c> run, <c>%e</c> text round trip of the output; null when sav_gol exits
    /// with an error (window too small for the degree-2 polynomial, i.e. n &lt; 2).
    /// </summary>
    private static double[]? MobiDbLiteSmooth(double[] scores, int derivative, int frame)
    {
        int n = scores.Length;
        if (n < 2 * frame)
            frame = n / 2;
        else if (frame == 0)
            frame = 1;
        if (2 >= 2 * frame + 1)
            return null; // power 2 >= nb + nf + 1: "the system is underdetermined"
        var filtered = TiseanSavGol(scores, frame, frame, derivative);
        return filtered.Select(PrintfExp6).ToArray();
    }

    /// <summary>Value after C <c>printf("%e")</c> and reading back (7 significant digits).</summary>
    private static double PrintfExp6(double value) =>
        double.Parse(value.ToString("E6", CultureInfo.InvariantCulture), CultureInfo.InvariantCulture);

    /// <summary>Value after C <c>printf("%.<paramref name="decimals"/>f")</c> and reading back.</summary>
    private static double PrintfFixed(double value, int decimals) =>
        double.Parse(value.ToString("F" + decimals.ToString(CultureInfo.InvariantCulture), CultureInfo.InvariantCulture), CultureInfo.InvariantCulture);

    private static double[,] InvertMatrix(double[,] matrix, int size)
    {
        var a = (double[,])matrix.Clone();
        var inverse = new double[size, size];
        for (int i = 0; i < size; i++) inverse[i, i] = 1;
        for (int col = 0; col < size; col++)
        {
            int pivot = col;
            for (int r = col + 1; r < size; r++)
                if (Math.Abs(a[r, col]) > Math.Abs(a[pivot, col])) pivot = r;
            if (a[pivot, col] == 0)
                throw new InvalidOperationException("Singular Savitzky–Golay normal matrix.");
            if (pivot != col)
                for (int c = 0; c < size; c++)
                {
                    (a[col, c], a[pivot, c]) = (a[pivot, c], a[col, c]);
                    (inverse[col, c], inverse[pivot, c]) = (inverse[pivot, c], inverse[col, c]);
                }
            double diagonal = a[col, col];
            for (int c = 0; c < size; c++)
            {
                a[col, c] /= diagonal;
                inverse[col, c] /= diagonal;
            }
            for (int r = 0; r < size; r++)
            {
                if (r == col) continue;
                double factor = a[r, col];
                if (factor == 0) continue;
                for (int c = 0; c < size; c++)
                {
                    a[r, c] -= factor * a[col, c];
                    inverse[r, c] -= factor * inverse[col, c];
                }
            }
        }
        return inverse;
    }

    #endregion

    #region GlobPlot

    // Russell/Linding propensity scale (globplot.py RUSSEL_LINDING; Linding et al. 2003, Nucleic Acids Res 31:3701).
    private static readonly Dictionary<char, double> RussellLinding = new()
    {
        ['A'] = -0.261538461538462, ['C'] = -0.0151515151515152, ['D'] = 0.227629796839729, ['E'] = -0.204684629516228,
        ['F'] = -0.225572305974316, ['G'] = 0.433225711769886, ['H'] = -0.00121743364986608, ['I'] = -0.422234699606962,
        ['K'] = -0.100092289621613, ['L'] = -0.337933495925287, ['M'] = -0.225903614457831, ['N'] = 0.229885057471264,
        ['P'] = 0.552316012226663, ['Q'] = -0.187676577424997, ['R'] = -0.176592654077609, ['S'] = 0.142883029808825,
        ['T'] = 0.00887797506611258, ['V'] = -0.386174834235195, ['W'] = -0.243375458622095, ['Y'] = -0.20750516775322
    };

    private const int GlobPlotSmoothFrame = 10;

    /// <summary>
    /// GlobPlot disorder score as used by MobiDB-lite (<c>globplot.py:run</c>): the running sum of the Russell/Linding
    /// propensity of the residues is differentiated with a degree-2 Savitzky–Golay filter over ±10 residues; the first and last
    /// ten values are replaced by central differences (one-sided at the ends of those blocks). Positive values mean disorder
    /// (MobiDB-lite threshold 0). Residues outside the 20 amino acids contribute 0 to the sum.
    /// </summary>
    /// <param name="sequence">Protein sequence (case-insensitive).</param>
    /// <returns>Per-residue score; null for a 1-residue sequence (<c>sav_gol</c> fails, the predictor is excluded).</returns>
    /// <exception cref="ArgumentException"><paramref name="sequence"/> is null or empty.</exception>
    public static double[]? PredictGlobPlot(string sequence)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence must be non-empty.", nameof(sequence));
        string seq = SequenceCase.ToUpperAscii(sequence);
        var scores = new double[seq.Length];
        double running = 0;
        for (int i = 0; i < seq.Length; i++)
        {
            if (RussellLinding.TryGetValue(seq[i], out double value)) running += value;
            scores[i] = running;
        }

        var smoothed = MobiDbLiteSmooth(scores, derivative: 1, GlobPlotSmoothFrame);
        if (smoothed is null)
            return null;

        int n = scores.Length;
        int block = Math.Min(GlobPlotSmoothFrame, n);
        var head = scores.Take(block).ToArray();
        var tail = scores.Skip(n - block).ToArray();
        var headDiff = new double[block];
        var tailDiff = new double[block];
        for (int i = 0; i < block; i++)
        {
            // Python: x = (head[i + 1] - h) / 2, or on IndexError (h - head[i - 1]) / 2 (index -1 wraps for a 1-element block).
            headDiff[i] = i + 1 < block ? (head[i + 1] - head[i]) / 2 : (head[i] - head[(i - 1 + block) % block]) / 2;
            tailDiff[i] = i + 1 < block ? (tail[i + 1] - tail[i]) / 2 : (tail[i] - tail[(i - 1 + block) % block]) / 2;
        }
        for (int i = 0; i < block; i++) smoothed[i] = headDiff[i];
        for (int i = 0; i < block; i++) smoothed[n - block + i] = tailDiff[i];
        return smoothed;
    }

    #endregion

    #region IUPred 1.0 (MobiDB-lite members iupred-l / iupred-s)

    private const string IupredOneAlphabet = "GAVLIFPSTCMWYNQDEKRH";

    /// <summary>
    /// Parameter files of the IUPred 1.0 program (<c>ss</c>, <c>histo</c> for long; <c>ss_casp</c>, <c>histo_casp</c> for short),
    /// as shipped in MobiDB-lite's <c>bin/IUPred</c> and in the IUPred 1.0 distribution. They are distributed under the IUPred
    /// academic licence (no redistribution), so they are not bundled; the caller loads their own copy.
    /// </summary>
    public sealed class Iupred1Parameters
    {
        internal sealed class Table
        {
            internal readonly double[,] Matrix;
            internal readonly double[] Distribution;
            internal readonly double Min, Max, Step;

            internal Table(double[,] matrix, double[] distribution, double min, double max)
            {
                Matrix = matrix;
                Distribution = distribution;
                Min = min;
                Max = max;
                Step = (max - min) / distribution.Length;
            }
        }

        internal readonly Table Long;
        internal readonly Table Short;

        private Iupred1Parameters(Table longTable, Table shortTable)
        {
            Long = longTable;
            Short = shortTable;
        }

        /// <summary>Loads the four IUPred 1.0 files from readers.</summary>
        /// <exception cref="ArgumentNullException">A reader is null.</exception>
        /// <exception cref="FormatException">A file is malformed.</exception>
        public static Iupred1Parameters Load(
            TextReader longEnergyMatrix, TextReader longHistogram, TextReader shortEnergyMatrix, TextReader shortHistogram)
        {
            ArgumentNullException.ThrowIfNull(longEnergyMatrix);
            ArgumentNullException.ThrowIfNull(longHistogram);
            ArgumentNullException.ThrowIfNull(shortEnergyMatrix);
            ArgumentNullException.ThrowIfNull(shortHistogram);
            return new Iupred1Parameters(
                BuildTable(longEnergyMatrix, longHistogram), BuildTable(shortEnergyMatrix, shortHistogram));
        }

        /// <summary>Loads <c>ss</c>, <c>histo</c>, <c>ss_casp</c>, <c>histo_casp</c> from a directory (e.g. MobiDB-lite <c>bin/IUPred</c>).</summary>
        /// <exception cref="ArgumentException"><paramref name="directory"/> is null or empty.</exception>
        /// <exception cref="FileNotFoundException">A file is missing.</exception>
        public static Iupred1Parameters LoadFromDirectory(string directory)
        {
            ArgumentException.ThrowIfNullOrEmpty(directory);
            using var ss = new StreamReader(Path.Combine(directory, "ss"));
            using var histo = new StreamReader(Path.Combine(directory, "histo"));
            using var ssCasp = new StreamReader(Path.Combine(directory, "ss_casp"));
            using var histoCasp = new StreamReader(Path.Combine(directory, "histo_casp"));
            return Load(ss, histo, ssCasp, histoCasp);
        }

        private static Table BuildTable(TextReader matrixReader, TextReader histogramReader)
        {
            // read_ref: "<p1> <AA> <p2> <AA> <value>", indices into "GAVLIFPSTCMWYNQDEKRH"; all signs flipped when REF[9][9] < 0.
            var matrix = new double[20, 20];
            for (string? line = matrixReader.ReadLine(); line != null; line = matrixReader.ReadLine())
            {
                var f = line.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
                if (f.Length == 0) continue;
                if (f.Length < 5 || !int.TryParse(f[0], NumberStyles.Integer, CultureInfo.InvariantCulture, out int p1) ||
                    !int.TryParse(f[2], NumberStyles.Integer, CultureInfo.InvariantCulture, out int p2) ||
                    p1 is < 0 or >= 20 || p2 is < 0 or >= 20)
                    throw new FormatException("IUPred energy-matrix line must be '<i> <AA> <j> <AA> <value>' with indices 0-19.");
                matrix[p1, p2] = double.Parse(f[4], NumberStyles.Float, CultureInfo.InvariantCulture);
            }
            if (matrix[9, 9] < 0)
                for (int i = 0; i < 20; i++)
                    for (int j = 0; j < 20; j++)
                        matrix[i, j] *= -1;

            // Get_Histo: header '# min max nb'; the loop counter also advances over '#' comment lines (they occupy distro slots).
            string? header = histogramReader.ReadLine();
            var h = header?.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
            if (h is null || h.Length < 4)
                throw new FormatException("IUPred histogram needs a '# min max bins' header line.");
            double min = double.Parse(h[1], NumberStyles.Float, CultureInfo.InvariantCulture);
            double max = double.Parse(h[2], NumberStyles.Float, CultureInfo.InvariantCulture);
            int bins = int.Parse(h[3], NumberStyles.Integer, CultureInfo.InvariantCulture);
            if (bins < 1)
                throw new FormatException("IUPred histogram bin count must be positive.");
            var distribution = new double[bins];
            for (int i = 0; i < bins; i++)
            {
                string? line = histogramReader.ReadLine();
                if (line is null) break;
                if (line.TrimStart().StartsWith('#')) continue;
                var f = line.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
                if (f.Length < 5)
                    throw new FormatException("IUPred histogram line needs five columns.");
                distribution[i] = double.Parse(f[4], NumberStyles.Float, CultureInfo.InvariantCulture);
            }
            return new Table(matrix, distribution, min, max);
        }
    }

    /// <summary>
    /// IUPred 1.0 per-residue disorder probability as run by MobiDB-lite (<c>iupred_string seq long|short</c>): the
    /// energy-estimation predictor of Dosztányi et al. 2005 (J Mol Biol 347:827) with the program's own conventions — the
    /// original matrices, neighbours 2..99 (long, UC 100) or 2..24 (short, UC 25) residues away counting only the 20 standard
    /// amino acids, a ±10 window (long; the program also counts one element past the end) or the short window of 20 positions
    /// padded with −1.26 energy, and the histogram offset that results from the program's loop over the file's '#' lines.
    /// </summary>
    /// <remarks>
    /// This is <b>not</b> IUPred2 (<see cref="PredictIupred2Long"/>): IUPred2A uses different tables, composition-based
    /// neighbourhood and an exact histogram reading. Residues without a matrix entry get energy 0 and no neighbours.
    /// Values are rounded to the program's four printed decimals when <paramref name="printedPrecision"/> is true (the values
    /// MobiDB-lite thresholds). Port of <c>iupred_string.c</c> (the element at index n read by the C smoothing loop is taken as 0).
    /// </remarks>
    /// <param name="sequence">Protein sequence (case-insensitive).</param>
    /// <param name="parameters">IUPred 1.0 tables.</param>
    /// <param name="shortMode">True for the "short" variant (<c>iupred-s</c>), false for "long" (<c>iupred-l</c>).</param>
    /// <param name="printedPrecision">Round to the four decimals the program prints (default).</param>
    /// <exception cref="ArgumentNullException"><paramref name="parameters"/> is null.</exception>
    public static double[] PredictIupred1(
        string sequence, Iupred1Parameters parameters, bool shortMode = false, bool printedPrecision = true)
    {
        ArgumentNullException.ThrowIfNull(parameters);
        if (string.IsNullOrEmpty(sequence))
            return Array.Empty<double>();
        string seq = SequenceCase.ToUpperAscii(sequence);
        int n = seq.Length;
        var table = shortMode ? parameters.Short : parameters.Long;
        int upper = shortMode ? 25 : 100;
        const int lower = 1, window = 10;

        var index = new int[n];
        for (int i = 0; i < n; i++)
            index[i] = IupredOneAlphabet.IndexOf(seq[i]);

        var profile = new double[n];
        for (int i = 0; i < n; i++)
        {
            if (index[i] < 0) continue;
            double count = 0, sum = 0;
            for (int j = 0; j < n; j++)
            {
                int d = Math.Abs(i - j);
                if (d > lower && d < upper && index[j] >= 0)
                {
                    sum += table.Matrix[index[i], index[j]];
                    count++;
                }
            }
            profile[i] = sum / count; // 0/0 = NaN when no standard neighbour exists, as in the program
        }

        var smoothed = new double[n];
        for (int i = 0; i < n; i++)
        {
            double sum = 0, count = 0;
            if (!shortMode)
            {
                for (int j = Math.Max(0, i - window); j <= Math.Min(n, i + window + 1); j++)
                {
                    sum += j < n ? profile[j] : 0.0; // the C loop reads eprof[n] (one element past the allocation)
                    count++;
                }
            }
            else
            {
                for (int j = i - window; j < i + window; j++)
                {
                    sum += (j < 0 || j >= n) ? -1.26 : profile[j];
                    count++;
                }
            }
            smoothed[i] = sum / count;
        }

        var scores = new double[n];
        double invStep = 1.0 / table.Step;
        for (int i = 0; i < n; i++)
        {
            double v = smoothed[i];
            double score = 0; // NaN fails every comparison and leaves the initial 0
            if (v <= table.Min + 2 * table.Step) score = 1;
            if (v >= table.Max - 2 * table.Step) score = 0;
            if (v > table.Min + 2 * table.Step && v < table.Max - 2 * table.Step)
                score = table.Distribution[(int)((v - table.Min) * invStep)];
            scores[i] = printedPrecision ? PrintfFixed(score, 4) : score;
        }
        return scores;
    }

    #endregion

    #region DisEMBL 1.4 (MobiDB-lite members disembl-hl / disembl-rem465)

    private const string DisEmblAlphabet = "FIVWMLCHYAGNRTPDEQSK";
    private const int DisEmblSymbols = 21;      // na: 20 amino acids + padding
    private const int DisEmblMaxWindow = 41;    // mw
    private const int DisEmblSmoothFrame = 8;

    /// <summary>
    /// Weight arrays of the DisEMBL 1.4 neural networks (<c>r19_1..5</c>, <c>b41_1..5</c>, <c>m9_1..5</c>, <c>m21_1..5</c> of
    /// <c>russel.h</c>, <c>bfactor.h</c>, <c>missing.h</c>; Linding et al. 2003, Protein Eng 16:529), parsed from the C headers of the
    /// original program (GPL-2.0 source, not bundled with MIT-licensed Seqeron): the caller points to the directory with the three headers.
    /// </summary>
    public sealed class DisEmblParameters
    {
        private static readonly (string Name, int Window, int Hidden)[] Networks =
            new[] { "r19_", "b41_", "m9_", "m21_" }
                .SelectMany(prefix => Enumerable.Range(1, 5).Select(k => (prefix + k, prefix switch { "r19_" => 19, "b41_" => 41, "m9_" => 9, _ => 21 }, prefix == "b41_" ? 5 : 30)))
                .ToArray();

        internal readonly Dictionary<string, float[]> Weights;

        private DisEmblParameters(Dictionary<string, float[]> weights) => Weights = weights;

        /// <summary>Parses the three C headers (any of them may contain any of the arrays).</summary>
        /// <exception cref="ArgumentNullException">A text is null.</exception>
        /// <exception cref="FormatException">An array is missing or has the wrong number of weights.</exception>
        public static DisEmblParameters Load(params string[] headerTexts)
        {
            ArgumentNullException.ThrowIfNull(headerTexts);
            var weights = new Dictionary<string, float[]>();
            var pattern = new Regex(@"float\s+const\s+(\w+)\s*\[[^\]]*\]\s*=\s*\{([^}]*)\}", RegexOptions.Singleline);
            foreach (string text in headerTexts)
            {
                ArgumentNullException.ThrowIfNull(text);
                foreach (Match m in pattern.Matches(text))
                {
                    var values = m.Groups[2].Value
                        .Split(new[] { ',', ' ', '\t', '\r', '\n' }, StringSplitOptions.RemoveEmptyEntries)
                        .Select(s => float.Parse(s, NumberStyles.Float, CultureInfo.InvariantCulture))
                        .ToArray();
                    weights[m.Groups[1].Value] = values;
                }
            }
            foreach (var (name, window, hidden) in Networks)
            {
                if (!weights.TryGetValue(name, out var w))
                    throw new FormatException($"DisEMBL weight array '{name}' not found.");
                int expected = (DisEmblSymbols * window + 1) * hidden + (hidden + 1) * 2;
                if (w.Length != expected)
                    throw new FormatException($"DisEMBL array '{name}' has {w.Length} weights, expected {expected}.");
            }
            return new DisEmblParameters(weights);
        }

        /// <summary>Loads <c>russel.h</c>, <c>bfactor.h</c> and <c>missing.h</c> from the DisEMBL source directory.</summary>
        /// <exception cref="ArgumentException"><paramref name="directory"/> is null or empty.</exception>
        /// <exception cref="FileNotFoundException">A header is missing.</exception>
        public static DisEmblParameters LoadFromDirectory(string directory)
        {
            ArgumentException.ThrowIfNullOrEmpty(directory);
            return Load(
                File.ReadAllText(Path.Combine(directory, "russel.h")),
                File.ReadAllText(Path.Combine(directory, "bfactor.h")),
                File.ReadAllText(Path.Combine(directory, "missing.h")));
        }
    }

    // disembl.c sigmoid[256]: the logistic function 1/(1+e^(−(k−128)/8)) sampled at 256 points, rounded to six decimals.
    private static readonly float[] DisEmblSigmoid =
        Enumerable.Range(0, 256).Select(k => (float)Math.Round(1.0 / (1.0 + Math.Exp(-(k - 128) / 8.0)), 6)).ToArray();

    /// <summary>
    /// DisEMBL 1.4 scores as used by MobiDB-lite (<c>disembl.py:run</c>): the "hot loops" (<c>sr·sb</c>, column 2 of the program) and
    /// "REM465" (<c>sm</c>, column 3) network outputs, each smoothed with <c>sav_gol -D0 -n8,8</c> (degree-2 Savitzky–Golay, first and
    /// last 8 values unchanged) and clipped at 0. Characters outside the 20 amino acids are skipped by the C program (they get
    /// score 0 and are not part of the windows).
    /// </summary>
    /// <param name="sequence">Protein sequence (case-insensitive).</param>
    /// <param name="parameters">DisEMBL weights (<see cref="DisEmblParameters"/>).</param>
    /// <returns>(hot loops, REM465) per-residue scores; (null, null) for sequences with fewer than 2 standard residues.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="parameters"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="sequence"/> is null or empty.</exception>
    public static (double[]? HotLoops, double[]? Remark465) PredictDisEmbl(string sequence, DisEmblParameters parameters)
    {
        ArgumentNullException.ThrowIfNull(parameters);
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence must be non-empty.", nameof(sequence));
        string seq = SequenceCase.ToUpperAscii(sequence);

        var codes = new List<int>();
        var positions = new List<int>();
        for (int i = 0; i < seq.Length; i++)
        {
            int code = DisEmblAlphabet.IndexOf(seq[i]);
            if (code >= 0)
            {
                codes.Add(code);
                positions.Add(i);
            }
        }

        var hotLoop = new double[seq.Length];
        var remark = new double[seq.Length];
        var window = new int[DisEmblMaxWindow];
        for (int k = 0; k < codes.Count; k++)
        {
            // s[j] = residue (k + 20 − j) of the compressed sequence, padding symbol outside it (disembl.c shift register).
            for (int j = 0; j < DisEmblMaxWindow; j++)
            {
                int idx = k + 20 - j;
                window[j] = idx >= 0 && idx < codes.Count ? codes[idx] : DisEmblSymbols - 1;
            }
            DisEmblPredict(window, parameters, out float hot, out float rem);
            hotLoop[positions[k]] = PrintfFixed(hot, 6);
            remark[positions[k]] = PrintfFixed(rem, 6);
        }

        return (MobiDbLiteDisEmblSmooth(hotLoop), MobiDbLiteDisEmblSmooth(remark));
    }

    private static double[]? MobiDbLiteDisEmblSmooth(double[] scores)
    {
        var smoothed = MobiDbLiteSmooth(scores, derivative: 0, DisEmblSmoothFrame);
        return smoothed?.Select(v => Math.Max(v, 0)).ToArray();
    }

    private static void DisEmblPredict(int[] s, DisEmblParameters p, out float hotLoop, out float remark465)
    {
        float sr = 0;
        for (int k = 1; k <= 5; k++) sr += DisEmblFeedForward(s, p.Weights["r19_" + k], 19, 30);
        sr /= 5;
        sr = (float)(0.07387214 + 0.8020778 * sr);

        float sb = 0;
        for (int k = 1; k <= 5; k++) sb += DisEmblFeedForward(s, p.Weights["b41_" + k], 41, 5);
        sb /= 5;
        sb = (float)(0.08016882 + 0.6282424 * sb);

        float sm = 0;
        for (int k = 1; k <= 5; k++) sm += DisEmblFeedForward(s, p.Weights["m9_" + k], 9, 30);
        for (int k = 1; k <= 5; k++) sm += DisEmblFeedForward(s, p.Weights["m21_" + k], 21, 30);
        sm /= 10;

        hotLoop = sr * sb;
        remark465 = sm;
    }

    private static float DisEmblFeedForward(int[] s, float[] w, int inputs, int hidden)
    {
        int shift = (DisEmblMaxWindow - inputs) / 2;
        Span<float> h = stackalloc float[30];
        for (int i = 0; i < hidden; i++)
        {
            float x = w[(DisEmblSymbols * inputs + 1) * (i + 1) - 1];
            for (int j = 0; j < inputs; j++)
                x += w[(DisEmblSymbols * inputs + 1) * i + DisEmblSymbols * j + s[shift + j]];
            h[i] = DisEmblSquash(x);
        }

        Span<float> o = stackalloc float[2];
        for (int i = 0; i <= 1; i++)
        {
            float x = w[(DisEmblSymbols * inputs + 1) * hidden + (hidden + 1) * (i + 1) - 1];
            for (int j = 0; j < hidden; j++)
                x += w[(DisEmblSymbols * inputs + 1) * hidden + (hidden + 1) * i + j] * h[j];
            o[i] = DisEmblSquash(x);
        }
        return (o[0] + 1 - o[1]) / 2;
    }

    private static float DisEmblSquash(float x)
    {
        if (x <= -16) return 0;
        if (x >= 16) return 1;
        return DisEmblSigmoid[(int)(8 * x + 128)];
    }

    #endregion
}
