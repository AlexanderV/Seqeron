using Seqeron.Genomics.Analysis;

namespace Seqeron.Genomics.MolTools;

/// <summary>
/// Per-nucleotide DegScore 2.1 degradation score of an mRNA with its estimated in-solution half-life.
/// <c>PerPosition</c> has one value per nucleotide; <c>Score</c> sums it over the requested range only.
/// <c>EstimatedKDegPerHour</c> and <c>EstimatedHalfLifeHours</c> are the calibrated in-solution values of the DegScore model
/// (unmodified RNA, not an in-cell half-life). Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
public sealed record DegScoreResult(
    string Sequence,
    string Structure,
    string LoopTypes,
    IReadOnlyList<double> PerPosition,
    double Score,
    double EstimatedKDegPerHour,
    double EstimatedHalfLifeHours,
    bool UridinesMasked);

/// <summary>
/// Equilibrium unpaired probabilities of an RNA (McCaskill ensemble, Turner 2004 model of <see cref="RnaSecondaryStructure"/>):
/// <c>Sup</c> = sum of <c>PUnpaired</c>, <c>Aup</c> = <c>Sup</c> / N (Wayment-Steele 2021, eq. 4-6).
/// </summary>
public sealed record UnpairedProfile(
    IReadOnlyList<double> PUnpaired,
    double Sup,
    double Aup,
    double EnsembleFreeEnergy,
    string MfeStructure,
    double MfeFreeEnergy);

/// <summary>
/// One in-solution hydrolysis condition of Wayment-Steele 2021 Table 1 with the per-nucleotide unpaired cleavage constant
/// <c>KUnpairedPerNtPerMin</c> derived from the printed row as k_deg / (N x AUP).
/// </summary>
public sealed record CleavageCondition(string Name, double TemperatureC, double Ph, double MgMilliMolar, double KUnpairedPerNtPerMin);

/// <summary>
/// Translation-efficiency descriptors of a coding sequence: CAI, AUP_init,14 and GC fraction. They are reported
/// separately; no composite score or threshold exists in the sources.
/// </summary>
public sealed record TranslationDescriptors(double Cai, double AupInit14, double GcFraction, int CodonCount);

/// <summary>Composite stability assessment of a construct (see <see cref="MrnaStability.AssessStability"/>).</summary>
public sealed record StabilityReport(
    DegScoreResult DegScoreCds,
    UnpairedProfile Unpaired,
    TranslationDescriptors Translation,
    IReadOnlyList<string> Limitations);

/// <summary>
/// Structure-based mRNA stability and translation-efficiency descriptors: the DegScore 2.1 per-nucleotide degradation score and
/// estimated in-solution half-life (Leppek 2022), SUP / AUP of the McCaskill ensemble and the first-order cleavage-rate model
/// (Wayment-Steele 2021), AUP_init,14 and CAI. Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <remarks>
/// <para>
/// Sources: Leppek K et al. (2022) Nat Commun 13:1536 (doi:10.1038/s41467-022-28776-w); Wayment-Steele HK et al. (2021)
/// Nucleic Acids Res 49:10604 (doi:10.1093/nar/gkab764); eternagame/DegScore (DegScore.py, assign_loop_type.py, MIT licence,
/// doi:10.5281/zenodo.7130659) from which the coefficient table and the loop-type rules are transcribed.
/// </para>
/// <para>
/// Scope: the half-life is the in-solution (accelerated hydrolysis) half-life of unmodified RNA. It is not an in-cell half-life
/// (no nuclease, deadenylation or translation-coupled decay), the pseudouridine option is only the published all-uridine zero
/// mask, and DegScore, SUP and dG(MFE) are not validated single-construct predictors (their published correlations do not differ
/// significantly). A 5'UTR ribosome-load model is not implemented (no open parameter set). The structures come from the
/// Turner 2004 (NNDB) engine of <see cref="RnaSecondaryStructure"/>, not from EternaFold (the DegScore default) or from the
/// ViennaRNA default parameter file, so ensemble quantities differ slightly from those tools (see <c>docs/algorithms/MolTools/MRNA_Stability.md</c>).
/// </para>
/// <para>
/// Conventions: RNA or DNA coding strand (T = U), case-insensitive; characters other than A, C, G, U, T throw
/// <see cref="ArgumentException"/> (the reference silently scores them zero); structures use only <c>( ) .</c>;
/// coordinates are 0-based and an end index is exclusive.
/// </para>
/// </remarks>
public static class MrnaStability
{
    private const int HalfWindow = 12;
    private const int FeaturesPerOffset = 10;
    private const string NucleotideOrder = "AUGC";
    private const string LoopOrder = "HEIMBS";
    private const int DefaultAupWindow = 14;

    /// <summary>DegScore 2.1 intercept added at every position (DegScore.py <c>intercept_</c>).</summary>
    public const double DegScoreIntercept = 1.122;

    /// <summary>Slope m of est_k_deg = m x DegScore + b (hours^-1; DegScore.py <c>k_deg_m</c>, fitted to 233 mRNAs and the RYOS data).</summary>
    public const double KDegSlope = 0.002170959651184987;

    /// <summary>Intercept b of est_k_deg = m x DegScore + b (hours^-1; DegScore.py <c>k_deg_b</c>).</summary>
    public const double KDegIntercept = 0.05220886935630193;

    private static readonly double[] Coefficients =
    {
        -0.02, -0.027, -0.026, -0.017, 0.005, 0.0, 0.005, -0.006, -0.011, 0.006,  // offset -12
        0.031, 0.021, 0.036, 0.034, 0.026, -0.024, -0.005, 0.028, -0.022, -0.015,  // offset -11
        -0.043, -0.043, -0.029, -0.026, 0.016, -0.077, -0.001, -0.016, 0.031, -0.001,  // offset -10
        0.064, 0.065, 0.064, 0.069, 0.029, 0.044, -0.003, 0.012, -0.006, -0.004,  // offset -9
        -0.072, -0.066, -0.061, -0.065, 0.014, 0.037, 0.051, 0.017, 0.054, 0.037,  // offset -8
        -0.065, -0.068, -0.058, -0.041, -0.014, 0.075, -0.007, 0.005, -0.01, -0.006,  // offset -7
        0.009, 0.014, 0.019, 0.037, 0.005, -0.097, 0.013, -0.005, 0.001, 0.002,  // offset -6
        -0.026, -0.026, -0.036, -0.008, 0.041, 0.067, 0.017, 0.007, 0.034, 0.028,  // offset -5
        -0.077, -0.079, -0.092, -0.064, 0.012, 0.022, 0.041, 0.041, 0.057, 0.038,  // offset -4
        0.01, 0.017, -0.004, 0.05, -0.018, -0.144, -0.001, 0.009, 0.013, -0.017,  // offset -3
        -0.012, -0.019, -0.047, -0.032, 0.124, 0.164, 0.089, 0.063, 0.076, 0.055,  // offset -2
        0.012, 0.021, -0.038, -0.05, 0.014, -0.044, -0.023, -0.015, -0.037, -0.059,  // offset -1
        -0.027, 0.042, 0.003, -0.017, -0.09, -0.057, -0.14, -0.005, -0.031, -0.256,  // offset +0
        -0.353, -0.178, -0.503, -0.506, -0.09, -0.058, -0.032, -0.035, 0.015, -0.07,  // offset +1
        0.048, 0.002, -0.071, 0.005, -0.002, 0.024, 0.0, -0.007, -0.014, -0.029,  // offset +2
        0.033, 0.011, 0.006, -0.039, -0.023, 0.046, 0.009, 0.009, 0.003, -0.002,  // offset +3
        0.015, 0.022, 0.007, 0.015, -0.003, -0.121, -0.014, -0.021, -0.016, -0.01,  // offset +4
        -0.046, -0.059, -0.031, -0.013, 0.005, 0.051, -0.006, 0.003, 0.009, -0.006,  // offset +5
        0.001, 0.021, 0.025, 0.017, 0.012, 0.033, -0.003, -0.03, 0.002, 0.008,  // offset +6
        -0.003, -0.001, 0.003, 0.007, 0.004, -0.099, -0.003, 0.006, -0.018, -0.002,  // offset +7
        -0.018, -0.023, -0.016, -0.008, -0.013, -0.027, -0.006, 0.005, 0.011, -0.001,  // offset +8
        0.035, 0.024, 0.042, 0.04, -0.01, 0.27, 0.006, -0.04, -0.001, -0.012,  // offset +9
        -0.042, -0.04, -0.015, -0.021, 0.008, -0.294, -0.005, -0.008, 0.001, -0.014,  // offset +10
        -0.037, -0.047, -0.034, -0.028, 0.025, 0.144, 0.016, 0.023, 0.026, 0.015,  // offset +11
        0.014, 0.009, 0.02, 0.031, 0.026, -0.096, 0.002, -0.012, 0.03, 0.0,  // offset +12
    };

    /// <summary>
    /// The 250 DegScore 2.1 ridge-regression coefficients (DegScore.py <c>coeffs_2_1</c>): index = (offset + 12) x 10 + f for the window
    /// offsets -12..+12 and the features f = A, U, G, C, H, E, I, M, B, S (nucleotide one-hot, then loop-type one-hot).
    /// </summary>
    public static IReadOnlyList<double> DegScoreCoefficients { get; } = Array.AsReadOnly(Coefficients);

    #region Loop types

    /// <summary>
    /// bpRNA-style loop assignment of a nested dot-bracket structure, a faithful port of <c>assign_loop_type.write_loop_assignments</c>
    /// of eternagame/DegScore: <c>S</c> paired, <c>E</c> exterior, <c>H</c> hairpin, <c>B</c> bulge, <c>M</c> multiloop, <c>I</c> internal loop
    /// (both strands). Unpaired runs are decided left to right by the enclosing pair(s), in the order of the reference.
    /// </summary>
    /// <param name="structure">Dot-bracket over <c>( ) .</c> only, balanced.</param>
    /// <returns>A string of the same length over <c>E H I B M S</c>.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="structure"/> is null.</exception>
    /// <exception cref="ArgumentException">A character other than <c>( ) .</c>, or the brackets are not balanced.</exception>
    public static string AssignLoopTypes(string structure)
    {
        ArgumentNullException.ThrowIfNull(structure);
        int n = structure.Length;
        int[] partner = PartnerArray(structure);

        var loops = new char[n];
        for (int i = 0; i < n; i++) loops[i] = structure[i] != '.' ? 'S' : 'u';

        // Running count of ')' minus '(' before each position (the reference's n_open_hps, zero outside every pair).
        var balance = new int[n + 1];
        for (int i = 0; i < n; i++)
        {
            int step = 0;
            if (structure[i] == ')') step = 1;
            else if (structure[i] == '(') step = -1;
            balance[i + 1] = balance[i] + step;
        }

        while (true)
        {
            int start = Array.IndexOf(loops, 'u');
            if (start < 0) break;
            int end = start;
            while (end < n && loops[end] == 'u') end++;

            if (balance[start] == 0)
            {
                Fill(loops, start, end, 'E');
                continue;
            }

            int last = partner[start - 1];
            int next = partner[end];
            if (last == end)
                Fill(loops, start, end, 'H');
            else if (last - 1 == next)
                Fill(loops, start, end, 'B');
            else if (structure[start - 1] == ')' && structure[end] == '(')
                Fill(loops, start, end, 'M');
            else if (AllUnpaired(structure, next + 1, last))
            {
                Fill(loops, start, end, 'I');
                Fill(loops, next + 1, last, 'I');
            }
            else
                Fill(loops, start, end, 'M');
        }

        return new string(loops);
    }

    private static void Fill(char[] a, int from, int to, char c)
    {
        for (int i = from; i < to; i++) a[i] = c;
    }

    // dbn[from:to] == '.' * (to - from) of the reference: an empty or inverted range is trivially all unpaired.
    private static bool AllUnpaired(string structure, int from, int to)
    {
        for (int i = from; i < to; i++)
            if (structure[i] != '.') return false;
        return true;
    }

    private static int[] PartnerArray(string structure)
    {
        var partner = new int[structure.Length];
        Array.Fill(partner, -1);
        var open = new Stack<int>();
        for (int i = 0; i < structure.Length; i++)
        {
            switch (structure[i])
            {
                case '.':
                    break;
                case '(':
                    open.Push(i);
                    break;
                case ')':
                    if (open.Count == 0)
                        throw new ArgumentException($"Unbalanced structure: ')' at position {i} has no partner.", nameof(structure));
                    int j = open.Pop();
                    partner[i] = j;
                    partner[j] = i;
                    break;
                default:
                    throw new ArgumentException(
                        $"Structure character '{structure[i]}' at position {i} is not allowed: only '(', ')' and '.' (pseudoknot-free).", nameof(structure));
            }
        }
        if (open.Count != 0)
            throw new ArgumentException($"Unbalanced structure: '(' at position {open.Peek()} has no partner.", nameof(structure));
        return partner;
    }

    #endregion

    #region DegScore

    /// <summary>
    /// DegScore 2.1 (Leppek 2022) of <paramref name="sequence"/> in the given secondary structure: per nucleotide
    /// <c>intercept + sum over the window -12..+12 of coefficient[nucleotide] + coefficient[loop type]</c> (zero padding beyond the ends,
    /// no wrap-around), summed over <c>[startIndex, endIndex)</c>; <c>est_k_deg = m x Score + b</c> and
    /// <c>est_half_life = ln 2 / est_k_deg</c> hours (+infinity if the rate is not positive, no source behaviour).
    /// </summary>
    /// <remarks>
    /// With <paramref name="maskUridines"/> every U position (T read as U) scores zero, intercept included: the published
    /// pseudouridine mimic (Leppek 2022 Methods); it is not a model of N1-methylpseudouridine or other modifications.
    /// The range restricts the summed positions only; the window features still see the whole sequence (the reference's
    /// <c>start_ind/end_ind</c>). The estimate is an in-solution value for unmodified RNA. Research-grade, alpha, not for clinical or diagnostic use.
    /// </remarks>
    /// <param name="sequence">RNA or DNA coding strand, case-insensitive.</param>
    /// <param name="structure">Dot-bracket over <c>( ) .</c> of the same length.</param>
    /// <param name="maskUridines">Zero the score at every U.</param>
    /// <param name="startIndex">First summed position (0-based).</param>
    /// <param name="endIndex">End of the summed range (exclusive); null = the sequence length.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">A symbol outside A, C, G, U, T; a structure of another length, with another character or unbalanced.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The range is not within <c>0 &lt;= start &lt;= end &lt;= N</c>.</exception>
    public static DegScoreResult CalculateDegScore(
        string sequence, string structure, bool maskUridines = false, int startIndex = 0, int? endIndex = null)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        ArgumentNullException.ThrowIfNull(structure);
        string rna = Normalize(sequence, nameof(sequence));
        return ScoreNormalized(rna, structure, maskUridines, startIndex, endIndex);
    }

    /// <summary>
    /// DegScore 2.1 of <paramref name="sequence"/> with the structure predicted by the repository's Turner 2004 minimum-free-energy
    /// folder (<see cref="RnaSecondaryStructure.CalculateMfeStructure"/>); see <see cref="CalculateDegScore(string, string, bool, int, int?)"/>.
    /// The reference tool's default folder is EternaFold, which is not reproduced here. Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="sequence"/> is null.</exception>
    /// <exception cref="ArgumentException">A symbol outside A, C, G, U, T.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The range is not within <c>0 &lt;= start &lt;= end &lt;= N</c>.</exception>
    public static DegScoreResult CalculateDegScore(
        string sequence, bool maskUridines = false, int startIndex = 0, int? endIndex = null)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        string rna = Normalize(sequence, nameof(sequence));
        string structure = rna.Length == 0 ? string.Empty : RnaSecondaryStructure.CalculateMfeStructure(rna).DotBracket;
        return ScoreNormalized(rna, structure, maskUridines, startIndex, endIndex);
    }

    private static DegScoreResult ScoreNormalized(string rna, string structure, bool maskUridines, int startIndex, int? endIndex)
    {
        int n = rna.Length;
        if (structure.Length != n)
            throw new ArgumentException($"The structure has {structure.Length} characters but the sequence {n}.", nameof(structure));
        string loops = AssignLoopTypes(structure);
        int end = endIndex ?? n;
        if (startIndex < 0 || startIndex > n)
            throw new ArgumentOutOfRangeException(nameof(startIndex), startIndex, $"Must be within [0, {n}].");
        if (end < 0 || end > n)
            throw new ArgumentOutOfRangeException(nameof(endIndex), endIndex, $"Must be within [0, {n}].");
        if (startIndex > end)
            throw new ArgumentOutOfRangeException(nameof(startIndex), startIndex, $"Must not exceed the end index {end}.");

        var nt = new int[n];
        var loop = new int[n];
        for (int i = 0; i < n; i++)
        {
            nt[i] = NucleotideOrder.IndexOf(rna[i]);
            loop[i] = LoopOrder.IndexOf(loops[i]);
        }

        var perPosition = new double[n];
        double score = 0;
        for (int i = 0; i < n; i++)
        {
            double v = 0;
            if (!(maskUridines && rna[i] == 'U'))
            {
                v = DegScoreIntercept;
                for (int o = -HalfWindow; o <= HalfWindow; o++)
                {
                    int j = i + o;
                    if (j < 0 || j >= n) continue;
                    int row = (o + HalfWindow) * FeaturesPerOffset;
                    v += Coefficients[row + nt[j]] + Coefficients[row + 4 + loop[j]];
                }
            }
            perPosition[i] = v;
            if (i >= startIndex && i < end) score += v;
        }

        double kDeg = KDegSlope * score + KDegIntercept;
        double halfLife = kDeg > 0 ? Math.Log(2) / kDeg : double.PositiveInfinity;
        return new DegScoreResult(rna, structure, loops, Array.AsReadOnly(perPosition), score, kDeg, halfLife, maskUridines);
    }

    #endregion

    #region SUP / AUP

    /// <summary>
    /// Equilibrium unpaired probabilities p_unpaired(i) = 1 - sum_j p(i:j) of the McCaskill ensemble
    /// (<see cref="RnaSecondaryStructure.CalculatePartitionFunction"/>, Turner 2004, 37 C), their sum SUP and the mean AUP = SUP / N
    /// (Wayment-Steele 2021, eq. 4-6). An empty sequence gives an empty profile with AUP 0. Cost O(N^3) time.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="sequence"/> is null.</exception>
    /// <exception cref="ArgumentException">A symbol outside A, C, G, U, T, or a sequence the engine rejects (longer than 46 340 nt).</exception>
    public static UnpairedProfile CalculateUnpairedProfile(string sequence)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        string rna = Normalize(sequence, nameof(sequence));
        if (rna.Length == 0)
            return new UnpairedProfile(Array.Empty<double>(), 0.0, 0.0, 0.0, string.Empty, 0.0);

        var pf = RnaSecondaryStructure.CalculatePartitionFunction(rna);
        double[] p = pf.UnpairedProbabilities.ToArray();
        double sup = 0;
        foreach (double x in p) sup += x;
        return new UnpairedProfile(Array.AsReadOnly(p), sup, sup / p.Length, pf.EnsembleFreeEnergy, pf.MfeStructure, pf.MfeFreeEnergy);
    }

    /// <summary>
    /// AUP_init,14 (Wayment-Steele 2021): the mean unpaired probability of the first <paramref name="window"/> nucleotides of the coding
    /// sequence, evaluated in the ensemble of the whole construct (the UTRs shape it). A higher value means a more exposed initiation site.
    /// The window must lie inside the construct (no clipping). Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="construct">The folded RNA, for example 5'UTR + CDS (+ 3'UTR).</param>
    /// <param name="cdsStart">0-based index of the first CDS nucleotide.</param>
    /// <param name="window">Window length, 14 in the publication.</param>
    /// <exception cref="ArgumentNullException"><paramref name="construct"/> is null.</exception>
    /// <exception cref="ArgumentException">A symbol outside A, C, G, U, T.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The window is not within the construct, or shorter than 1.</exception>
    public static double CalculateAupInit(string construct, int cdsStart, int window = DefaultAupWindow)
    {
        ArgumentNullException.ThrowIfNull(construct);
        string rna = Normalize(construct, nameof(construct));
        if (window < 1)
            throw new ArgumentOutOfRangeException(nameof(window), window, "Must be at least 1.");
        if (cdsStart < 0 || cdsStart > rna.Length - window)
            throw new ArgumentOutOfRangeException(nameof(cdsStart), cdsStart,
                $"The window [{cdsStart}, {cdsStart + (long)window}) must lie inside the {rna.Length}-nt construct.");

        var profile = CalculateUnpairedProfile(rna);
        double sum = 0;
        for (int i = cdsStart; i < cdsStart + window; i++) sum += profile.PUnpaired[i];
        return sum / window;
    }

    #endregion

    #region Cleavage-rate model

    // Wayment-Steele 2021 Table 1 (0.14 M K+): condition, T (C), pH, Mg2+ (mM), N, AUP, printed k_deg (1e-7 min^-1).
    private static readonly (string Name, double T, double Ph, double Mg, int N, double Aup, double K7)[] TableOne =
    {
        ("cold chain", 5, 7.4, 0, 4000, 0.4, 5.1),
        ("cold chain, SAM RNA", 5, 7.4, 0, 12000, 0.4, 15.3),
        ("cold chain, pKa shifted", 5, 9.4, 0, 4000, 0.4, 470),
        ("temperature excursion", 37, 7.4, 0, 4000, 0.4, 890),
        ("manufacturing (IVT)", 37, 7.6, 14, 4000, 0.4, 57000),
        ("physiological", 37, 7.4, 1, 4000, 0.4, 2000),
    };

    /// <summary>
    /// The six in-solution conditions of Wayment-Steele 2021 Table 1. The cleavage constant of an unpaired nucleotide is DERIVED from each
    /// printed row by inverting eq. 7, k_unpaired = k_deg / (N x AUP) (for example 5.1e-7 / (4000 x 0.4) = 3.1875e-10 min^-1 nt^-1); the
    /// 12 000-nt SAM row gives the same constant, which confirms the length scaling of eq. 7. No other temperature, pH or Mg2+ is offered
    /// (the underlying kinetics paper was not opened).
    /// </summary>
    public static IReadOnlyList<CleavageCondition> PublishedConditions { get; } = Array.AsReadOnly(
        TableOne.Select(r => new CleavageCondition(r.Name, r.T, r.Ph, r.Mg, r.K7 * 1e-7 / (r.N * r.Aup))).ToArray());

    /// <summary>
    /// First-order overall cleavage rate of an RNA, k = k_unpaired x N x AUP (Wayment-Steele 2021, eq. 7): longer RNAs degrade faster in
    /// proportion to their length, and more structure (smaller AUP) slows hydrolysis. Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="length">Number of nucleotides, at least 0.</param>
    /// <param name="aup">Average unpaired probability in [0, 1].</param>
    /// <param name="kUnpairedPerNtPerMin">Cleavage constant of an unpaired nucleotide (per nt per minute), at least 0; see <see cref="PublishedConditions"/>.</param>
    /// <exception cref="ArgumentOutOfRangeException">An argument is outside its range.</exception>
    public static double EstimateCleavageRatePerMinute(int length, double aup, double kUnpairedPerNtPerMin)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(length);
        if (!(aup >= 0.0 && aup <= 1.0))
            throw new ArgumentOutOfRangeException(nameof(aup), aup, "AUP is a probability in [0, 1].");
        if (!(kUnpairedPerNtPerMin >= 0.0) || double.IsInfinity(kUnpairedPerNtPerMin))
            throw new ArgumentOutOfRangeException(nameof(kUnpairedPerNtPerMin), kUnpairedPerNtPerMin, "Must be a finite value of at least 0.");
        return kUnpairedPerNtPerMin * length * aup;
    }

    /// <summary>
    /// Half-life ln 2 / k of a first-order process with rate constant <paramref name="kPerTimeUnit"/> (in the unit of the result).
    /// A rate that is not positive has no finite half-life: +infinity (no source behaviour for a negative rate).
    /// </summary>
    public static double HalfLifeFromRate(double kPerTimeUnit) =>
        kPerTimeUnit > 0 ? Math.Log(2) / kPerTimeUnit : double.PositiveInfinity;

    #endregion

    #region Translation descriptors and composite report

    /// <summary>
    /// Translation-efficiency DESCRIPTORS of a coding sequence: <c>Cai</c> = <see cref="CodonOptimizer.CalculateCAI"/> (geometric mean of the
    /// relative codon usage, Wayment-Steele 2021 eq. 3), <c>AupInit14</c> = <see cref="CalculateAupInit"/> of 5'UTR + CDS + 3'UTR at the CDS start
    /// (the authors evaluate AUP_init,14 "in the presence of the UTRs", so the fold is the whole construct),
    /// the GC fraction and the codon count. They are reported separately; no composite score or threshold is defined in the sources and
    /// no 5'UTR ribosome-load model (random forest / CNN) is implemented because no open parameter set exists.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="utr5">5'UTR (null or empty = none).</param>
    /// <param name="cds">Coding sequence, at least 14 nt (the AUP_init,14 window lies inside it).</param>
    /// <param name="table">Codon usage table of the host.</param>
    /// <param name="utr3">3'UTR (null or empty = none); part of the folded construct.</param>
    /// <exception cref="ArgumentNullException"><paramref name="cds"/> is null.</exception>
    /// <exception cref="ArgumentException">A symbol outside A, C, G, U, T.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The CDS is shorter than the 14-nt window.</exception>
    public static TranslationDescriptors EstimateTranslationDescriptors(
        string? utr5, string cds, CodonOptimizer.CodonUsageTable table, string? utr3 = null)
    {
        ArgumentNullException.ThrowIfNull(cds);
        string cdsRna = Normalize(cds, nameof(cds));
        string utr5Rna = utr5 is null ? string.Empty : Normalize(utr5, nameof(utr5));
        string utr3Rna = utr3 is null ? string.Empty : Normalize(utr3, nameof(utr3));
        RequireWindowInsideCds(cdsRna, nameof(cds));

        double aupInit = CalculateAupInit(utr5Rna + cdsRna + utr3Rna, utr5Rna.Length);
        return DescribeTranslation(cdsRna, aupInit, table);
    }

    private static void RequireWindowInsideCds(string cdsRna, string parameterName)
    {
        if (cdsRna.Length < DefaultAupWindow)
            throw new ArgumentOutOfRangeException(parameterName, cdsRna.Length,
                $"The first {DefaultAupWindow} coding nucleotides must exist: the CDS has {cdsRna.Length} nt.");
    }

    private static TranslationDescriptors DescribeTranslation(string cdsRna, double aupInit14, CodonOptimizer.CodonUsageTable table)
    {
        double cai = CodonOptimizer.CalculateCAI(cdsRna, table);
        int gc = 0;
        foreach (char c in cdsRna)
            if (c == 'G' || c == 'C') gc++;
        double gcFraction = cdsRna.Length == 0 ? 0.0 : (double)gc / cdsRna.Length;
        return new TranslationDescriptors(cai, aupInit14, gcFraction, cdsRna.Length / 3);
    }

    /// <summary>
    /// Composite assessment of a construct 5'UTR + CDS + 3'UTR: the DegScore of the whole construct summed over the CDS range (the UTRs
    /// shape the window features, the reference's <c>start_ind/end_ind</c> use), the unpaired profile of the construct, and the
    /// translation descriptors (CAI, GC, and AUP_init,14 read from the same construct profile, so it equals
    /// <see cref="CalculateAupInit"/> of the whole construct); <c>Limitations</c> states what the numbers are not. The structure for DegScore is the
    /// MFE structure of the construct fold (one fold serves all three parts). Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="cds"/> is null.</exception>
    /// <exception cref="ArgumentException">A symbol outside A, C, G, U, T.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The CDS is shorter than the 14-nt AUP_init window.</exception>
    public static StabilityReport AssessStability(
        string cds, string? utr5, string? utr3, CodonOptimizer.CodonUsageTable table, bool maskUridines = false)
    {
        ArgumentNullException.ThrowIfNull(cds);
        string cdsRna = Normalize(cds, nameof(cds));
        string utr5Rna = utr5 is null ? string.Empty : Normalize(utr5, nameof(utr5));
        string utr3Rna = utr3 is null ? string.Empty : Normalize(utr3, nameof(utr3));
        RequireWindowInsideCds(cdsRna, nameof(cds));
        string construct = utr5Rna + cdsRna + utr3Rna;

        var profile = CalculateUnpairedProfile(construct);
        double sum = 0;
        for (int i = utr5Rna.Length; i < utr5Rna.Length + DefaultAupWindow; i++) sum += profile.PUnpaired[i];
        var translation = DescribeTranslation(cdsRna, sum / DefaultAupWindow, table);
        var degScore = ScoreNormalized(construct, profile.MfeStructure, maskUridines, utr5Rna.Length, utr5Rna.Length + cdsRna.Length);
        return new StabilityReport(degScore, profile, translation, Limitations);
    }

    private static readonly string[] Limitations =
    {
        "Research-grade, alpha, not for clinical or diagnostic use.",
        "The estimated half-life is an in-solution (accelerated hydrolysis) half-life, not an in-cell or in-vivo half-life: nucleases, deadenylation and translation-coupled decay are not modelled.",
        "DegScore was trained on unmodified RNA; pseudouridine is represented only by the published all-uridine zero mask, other modifications (for example N1-methylpseudouridine) are not modelled.",
        "No 5'UTR ribosome-load or translation-efficiency model is implemented (no open parameter set): CAI, AUP_init,14 and GC are descriptors, not a score or a prediction.",
        "DegScore, SUP and dG(MFE) are research descriptors, not validated single-construct predictors (their published correlations with half-life do not differ significantly).",
        "Structures and ensembles come from the Turner 2004 (NNDB) engine of this library, not from EternaFold (the DegScore default) or the ViennaRNA default parameter file; values differ slightly from those tools.",
    };

    #endregion

    // Upper-case RNA; T read as U; anything else outside A, C, G, U throws (the reference silently zero-scores unknown symbols).
    private static string Normalize(string sequence, string parameterName)
    {
        var chars = new char[sequence.Length];
        for (int i = 0; i < sequence.Length; i++)
        {
            char c = char.ToUpperInvariant(sequence[i]);
            if (c == 'T') c = 'U';
            if (c != 'A' && c != 'C' && c != 'G' && c != 'U')
                throw new ArgumentException($"Symbol '{sequence[i]}' at position {i} is not one of A, C, G, U, T.", parameterName);
            chars[i] = c;
        }
        return new string(chars);
    }
}
