using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Analysis;

// Coiled-coil prediction (COILS).
// Method:    Lupas A, Van Dyke M, Stock J (1991) Science 252:1162-1164; Lupas A (1996) Methods Enzymol 266:513-525.
// Reference: ncoils 2002 (Russell RB & Lupas AN), the program this code is checked against; the matrices and the score
//            distributions are those of its data files old.mat (MTK, "as for SCIENCE paper") and new.mat (MTIDK).
public static partial class ProteinMotifFinder
{
    #region Coiled-Coil Prediction (COILS)

    /// <summary>Residue-frequency matrix of the COILS method.</summary>
    public enum CoiledCoilMatrix
    {
        /// <summary>The later matrix, the default of ncoils (<c>new.mat</c>).</summary>
        Mtidk = 0,

        /// <summary>The matrix of the 1991 Science paper (ncoils <c>old.mat</c>; also used by EMBOSS pepcoil).</summary>
        Mtk = 1,
    }

    /// <summary>Parameters of the COILS coiled-coil prediction.</summary>
    public sealed record CoiledCoilOptions
    {
        /// <summary>MTIDK matrix, 28-residue window, equal position weights, probability cutoff 0.5.</summary>
        public static CoiledCoilOptions Default { get; } = new();

        /// <summary>Residue-frequency matrix (ncoils <c>-m</c>).</summary>
        public CoiledCoilMatrix Matrix { get; init; } = CoiledCoilMatrix.Mtidk;

        /// <summary>
        /// Window length (ncoils <c>-win</c>): 14, 21 or 28, the lengths with published score distributions.
        /// ncoils itself defaults to 21; the 1991 paper and EMBOSS pepcoil use 28.
        /// </summary>
        public int WindowSize { get; init; } = DefaultCoiledCoilWindow;

        /// <summary>
        /// True: the core positions a and d get weight 2.5, i.e. together the same weight as b, c, e, f and g
        /// (ncoils <c>-w</c>). Highly charged or Gln-rich sequences without a hydrophobic core score high without this
        /// weighting and low with it, so a region predicted only without it is suspect.
        /// </summary>
        public bool WeightCorePositions { get; init; }

        /// <summary>
        /// False (default, as ncoils): a window is scored in the register that puts its first residue at position a.
        /// The published score distributions agree with this rule. True: every window is scored in all seven
        /// registers (196 scores per residue with a 28-residue window; EMBOSS pepcoil), which raises the scores and so
        /// predicts more and longer regions.
        /// </summary>
        public bool ScoreAllRegisters { get; init; }

        /// <summary>Lowest probability of a coiled-coil residue (ncoils <c>-min_P</c>, 0.5).</summary>
        public double Threshold { get; init; } = DefaultCoiledCoilThreshold;
    }

    /// <summary>COILS prediction for one residue.</summary>
    /// <param name="Position">0-based residue index.</param>
    /// <param name="HeptadPosition">Position 'a'..'g' in the best-scoring window, or 'x' when no window scores the residue.</param>
    /// <param name="Score">
    /// Highest score of the windows that contain the residue: the (weighted) geometric mean of the relative
    /// frequencies of the window's residues at their heptad positions. 0 when no window scores the residue.
    /// </param>
    /// <param name="Probability">Probability that a residue with this score is in a coiled coil.</param>
    public readonly record struct CoiledCoilResidue(int Position, char HeptadPosition, double Score, double Probability);

    /// <summary>Score distributions of coiled-coil and globular proteins and the globular : coiled-coil residue ratio.</summary>
    private readonly record struct CoiledCoilCalibration(
        double CoilMean, double CoilSd, double GlobularMean, double GlobularSd, double GlobularRatio)
    {
        /// <summary>P = G_cc / (ratio · G_g + G_cc), G = normal density.</summary>
        public double Probability(double score)
        {
            double coil = StatisticsHelper.NormalPDF(score, CoilMean, CoilSd);
            double globular = StatisticsHelper.NormalPDF(score, GlobularMean, GlobularSd);
            return coil / (GlobularRatio * globular + coil);
        }
    }

    private const int HeptadLength = 7;
    private const int HeptadPositionA = 0;
    private const int HeptadPositionD = 3;

    private const int DefaultCoiledCoilWindow = 28;
    private const double DefaultCoiledCoilThreshold = 0.5;

    // Weight of a and d relative to the other five positions: 2 · 2.5 = 5 · 1.
    private const double CoiledCoilCoreWeight = 2.5;

    private const char UnassignedHeptadPosition = 'x';

    private static readonly Dictionary<(CoiledCoilMatrix Matrix, int Window, bool Weighted), CoiledCoilCalibration>
        CoiledCoilCalibrations = new()
        {
            [(CoiledCoilMatrix.Mtidk, 14, true)] = new(1.89, 0.30, 1.04, 0.27, 20),
            [(CoiledCoilMatrix.Mtidk, 21, true)] = new(1.79, 0.24, 0.92, 0.22, 25),
            [(CoiledCoilMatrix.Mtidk, 28, true)] = new(1.74, 0.20, 0.86, 0.18, 30),
            [(CoiledCoilMatrix.Mtidk, 14, false)] = new(1.82, 0.28, 0.95, 0.26, 20),
            [(CoiledCoilMatrix.Mtidk, 21, false)] = new(1.74, 0.23, 0.86, 0.21, 25),
            [(CoiledCoilMatrix.Mtidk, 28, false)] = new(1.69, 0.18, 0.80, 0.18, 30),
            [(CoiledCoilMatrix.Mtk, 14, true)] = new(1.88, 0.34, 1.00, 0.33, 20),
            [(CoiledCoilMatrix.Mtk, 21, true)] = new(1.76, 0.28, 0.86, 0.26, 25),
            [(CoiledCoilMatrix.Mtk, 28, true)] = new(1.70, 0.24, 0.79, 0.23, 30),
            [(CoiledCoilMatrix.Mtk, 14, false)] = new(1.79, 0.30, 0.94, 0.29, 20),
            [(CoiledCoilMatrix.Mtk, 21, false)] = new(1.70, 0.25, 0.83, 0.24, 25),
            [(CoiledCoilMatrix.Mtk, 28, false)] = new(1.63, 0.22, 0.77, 0.20, 30),
        };

    // Relative residue frequencies at heptad positions a..g (occurrence at the position / occurrence in GenBank).
    private static readonly Dictionary<char, double[]> MtidkLogFrequencies = ToLogFrequencies(new()
    {
        ['L'] = [2.998, 0.269, 0.367, 3.852, 0.510, 0.514, 0.562],
        ['I'] = [2.408, 0.261, 0.345, 0.931, 0.402, 0.440, 0.289],
        ['V'] = [1.525, 0.479, 0.350, 0.887, 0.286, 0.350, 0.362],
        ['M'] = [2.161, 0.605, 0.442, 1.441, 0.607, 0.457, 0.570],
        ['F'] = [0.490, 0.075, 0.391, 0.639, 0.125, 0.081, 0.038],
        ['Y'] = [1.319, 0.064, 0.081, 1.526, 0.204, 0.118, 0.096],
        ['G'] = [0.084, 0.215, 0.432, 0.111, 0.153, 0.367, 0.125],
        ['A'] = [1.283, 1.364, 1.077, 2.219, 0.490, 1.265, 0.903],
        ['K'] = [1.233, 2.194, 1.817, 0.611, 2.095, 1.686, 2.027],
        ['R'] = [1.014, 1.476, 1.771, 0.114, 1.667, 2.006, 1.844],
        ['H'] = [0.590, 0.646, 0.584, 0.842, 0.307, 0.611, 0.396],
        ['E'] = [0.281, 3.351, 2.998, 0.789, 4.868, 2.735, 3.812],
        ['D'] = [0.068, 2.103, 1.646, 0.182, 0.664, 1.581, 1.401],
        ['Q'] = [0.311, 2.290, 2.330, 0.811, 2.596, 2.155, 2.585],
        ['N'] = [1.231, 1.683, 2.157, 0.197, 1.653, 2.430, 2.065],
        ['S'] = [0.332, 0.753, 0.930, 0.424, 0.734, 0.801, 0.518],
        ['T'] = [0.197, 0.543, 0.647, 0.680, 0.905, 0.643, 0.808],
        ['C'] = [0.918, 0.002, 0.385, 0.440, 0.138, 0.432, 0.079],
        ['W'] = [0.066, 0.064, 0.065, 0.747, 0.006, 0.115, 0.014],
        ['P'] = [0.004, 0.108, 0.018, 0.006, 0.010, 0.004, 0.007],
    });

    private static readonly Dictionary<char, double[]> MtkLogFrequencies = ToLogFrequencies(new()
    {
        ['L'] = [3.167, 0.297, 0.398, 3.902, 0.585, 0.501, 0.483],
        ['I'] = [2.597, 0.098, 0.345, 0.894, 0.514, 0.471, 0.431],
        ['V'] = [1.665, 0.403, 0.386, 0.949, 0.211, 0.342, 0.360],
        ['M'] = [2.240, 0.370, 0.480, 1.409, 0.541, 0.772, 0.663],
        ['F'] = [0.531, 0.076, 0.403, 0.662, 0.189, 0.106, 0.013],
        ['Y'] = [1.417, 0.090, 0.122, 1.659, 0.190, 0.130, 0.155],
        ['G'] = [0.045, 0.275, 0.578, 0.216, 0.211, 0.426, 0.156],
        ['A'] = [1.297, 1.551, 1.084, 2.612, 0.377, 1.248, 0.877],
        ['K'] = [1.375, 2.639, 1.763, 0.191, 1.815, 1.961, 2.795],
        ['R'] = [0.659, 1.163, 1.210, 0.031, 1.358, 1.937, 1.798],
        ['H'] = [0.347, 0.275, 0.679, 0.395, 0.294, 0.579, 0.213],
        ['E'] = [0.262, 3.496, 3.108, 0.998, 5.685, 2.494, 3.048],
        ['D'] = [0.030, 2.352, 2.268, 0.237, 0.663, 1.620, 1.448],
        ['Q'] = [0.179, 2.114, 1.778, 0.631, 2.550, 1.578, 2.526],
        ['N'] = [0.835, 1.475, 1.534, 0.039, 1.722, 2.456, 2.280],
        ['S'] = [0.382, 0.583, 1.052, 0.419, 0.525, 0.916, 0.628],
        ['T'] = [0.169, 0.702, 0.955, 0.654, 0.791, 0.843, 0.647],
        ['C'] = [0.824, 0.022, 0.308, 0.152, 0.180, 0.156, 0.044],
        ['W'] = [0.240, 0.0, 0.0, 0.456, 0.019, 0.0, 0.0],
        ['P'] = [0.0, 0.008, 0.0, 0.013, 0.0, 0.0, 0.0],
    });

    /// <summary>
    /// Predicts coiled-coil regions with the COILS method (Lupas et al. 1991) and the MTIDK matrix, as
    /// <c>ncoils -win 28</c>. See <see cref="PredictCoiledCoilProfile"/> for the score and
    /// <see cref="CoiledCoilOptions"/> for the other settings.
    /// </summary>
    /// <param name="proteinSequence">Amino-acid sequence (case-insensitive).</param>
    /// <param name="windowSize">Window length: 14, 21 or 28 (default).</param>
    /// <param name="threshold">Lowest coiled-coil probability of a region's residues (default 0.5).</param>
    /// <returns>Disjoint regions in sequence order: 0-based inclusive Start and End; Score = highest probability in the region.</returns>
    /// <exception cref="ArgumentOutOfRangeException">The window length is not 14, 21 or 28, or the threshold is NaN.</exception>
    public static IEnumerable<(int Start, int End, double Score)> PredictCoiledCoils(
        string proteinSequence,
        int windowSize = DefaultCoiledCoilWindow,
        double threshold = DefaultCoiledCoilThreshold) =>
        PredictCoiledCoils(proteinSequence, new CoiledCoilOptions { WindowSize = windowSize, Threshold = threshold });

    /// <summary>
    /// Predicts coiled-coil regions with the COILS method: maximal runs of residues whose probability
    /// (<see cref="PredictCoiledCoilProfile"/>) is at least <see cref="CoiledCoilOptions.Threshold"/>. A residue that is
    /// not one of the 20 standard amino acids has no score and ends a run.
    /// </summary>
    /// <param name="proteinSequence">Amino-acid sequence (case-insensitive).</param>
    /// <param name="options">Matrix, window, weighting, register rule and probability cutoff.</param>
    /// <returns>Disjoint regions in sequence order: 0-based inclusive Start and End; Score = highest probability in the region.</returns>
    /// <exception cref="ArgumentOutOfRangeException">The window length is not 14, 21 or 28, the matrix is unknown, or the threshold is NaN.</exception>
    public static IEnumerable<(int Start, int End, double Score)> PredictCoiledCoils(
        string proteinSequence,
        CoiledCoilOptions options)
    {
        ArgumentNullException.ThrowIfNull(options);
        if (double.IsNaN(options.Threshold))
            throw new ArgumentOutOfRangeException(nameof(options), "The probability threshold must be a number.");

        var profile = PredictCoiledCoilProfile(proteinSequence, options);
        var regions = new List<(int Start, int End, double Score)>();
        bool inRegion = false;
        foreach (var residue in profile)
        {
            bool isCoil = residue.HeptadPosition != UnassignedHeptadPosition && residue.Probability >= options.Threshold;
            if (isCoil && inRegion)
            {
                var (start, _, peak) = regions[^1];
                regions[^1] = (start, residue.Position, Math.Max(peak, residue.Probability));
            }
            else if (isCoil)
            {
                regions.Add((residue.Position, residue.Position, residue.Probability));
            }

            inRegion = isCoil;
        }

        return regions;
    }

    /// <summary>
    /// COILS score, coiled-coil probability and heptad position of every residue (the per-residue output of ncoils).
    /// </summary>
    /// <remarks>
    /// Window score = geometric mean of the relative frequencies of the residues at their heptad positions; residue
    /// score S = highest score of the windows containing it; P(S) = G_cc(S) / (r·G_g(S) + G_cc(S)), where G_cc and G_g
    /// are the normal score distributions of coiled-coil and globular proteins and r = 20, 25 or 30 (window 14, 21, 28)
    /// is the assumed ratio of globular to coiled-coil residues. Letters other than the 20 standard amino acids are left
    /// out of the mean and get no score. A zero frequency (MTK only) counts as the smallest non-zero frequency of the
    /// matrix, as in ncoils. In a sequence shorter than the window no residue has a score.
    /// </remarks>
    /// <param name="proteinSequence">Amino-acid sequence (case-insensitive); null or empty gives an empty profile.</param>
    /// <param name="options">Settings; null = <see cref="CoiledCoilOptions.Default"/>. The threshold is not used.</param>
    /// <exception cref="ArgumentOutOfRangeException">The window length is not 14, 21 or 28, or the matrix is unknown.</exception>
    public static IReadOnlyList<CoiledCoilResidue> PredictCoiledCoilProfile(
        string proteinSequence,
        CoiledCoilOptions? options = null)
    {
        options ??= CoiledCoilOptions.Default;
        int window = options.WindowSize;
        if (!CoiledCoilCalibrations.TryGetValue(
                (options.Matrix, window, options.WeightCorePositions), out var calibration))
        {
            throw new ArgumentOutOfRangeException(
                nameof(options), "COILS score distributions exist only for the MTIDK and MTK matrices and windows of 14, 21 or 28 residues.");
        }

        if (string.IsNullOrEmpty(proteinSequence))
            return [];

        var frequencies = options.Matrix == CoiledCoilMatrix.Mtk ? MtkLogFrequencies : MtidkLogFrequencies;
        double coreWeight = options.WeightCorePositions ? CoiledCoilCoreWeight : 1.0;
        int registers = options.ScoreAllRegisters ? HeptadLength : 1;

        var rows = new double[]?[proteinSequence.Length];
        for (int i = 0; i < rows.Length; i++)
            rows[i] = frequencies.GetValueOrDefault(SequenceCase.ToUpperAscii(proteinSequence[i]));

        var scores = new double[rows.Length];
        var heptadPositions = new char[rows.Length];
        Array.Fill(heptadPositions, UnassignedHeptadPosition);

        for (int start = 0; start + window <= rows.Length; start++)
        {
            for (int register = 0; register < registers; register++)
            {
                double score = ScoreCoiledCoilWindow(rows.AsSpan(start, window), register, coreWeight);
                for (int j = 0; j < window; j++)
                {
                    int i = start + j;
                    if (rows[i] is not null && score > scores[i])
                    {
                        scores[i] = score;
                        heptadPositions[i] = (char)('a' + (j + register) % HeptadLength);
                    }
                }
            }
        }

        var profile = new CoiledCoilResidue[rows.Length];
        for (int i = 0; i < profile.Length; i++)
            profile[i] = new(i, heptadPositions[i], scores[i], calibration.Probability(scores[i]));
        return profile;
    }

    /// <summary>
    /// Weighted geometric mean of a window's residue frequencies when its first residue is at heptad position
    /// <paramref name="register"/>; 0 for a window without a standard residue.
    /// </summary>
    private static double ScoreCoiledCoilWindow(ReadOnlySpan<double[]?> window, int register, double coreWeight)
    {
        double logSum = 0;
        double weightSum = 0;
        for (int j = 0; j < window.Length; j++)
        {
            if (window[j] is not { } logFrequencies)
                continue;

            int position = (j + register) % HeptadLength;
            double weight = position is HeptadPositionA or HeptadPositionD ? coreWeight : 1.0;
            logSum += weight * logFrequencies[position];
            weightSum += weight;
        }

        return weightSum > 0 ? Math.Exp(logSum / weightSum) : 0;
    }

    /// <summary>Natural logarithms of a frequency matrix, zeros replaced by its smallest non-zero entry.</summary>
    private static Dictionary<char, double[]> ToLogFrequencies(Dictionary<char, double[]> frequencies)
    {
        double smallest = frequencies.Values.SelectMany(row => row).Where(value => value > 0).Min();
        return frequencies.ToDictionary(
            entry => entry.Key,
            entry => entry.Value.Select(value => Math.Log(value > 0 ? value : smallest)).ToArray());
    }

    #endregion
}
