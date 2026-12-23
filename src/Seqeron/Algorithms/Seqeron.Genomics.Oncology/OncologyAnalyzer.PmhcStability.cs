using System.Globalization;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region pMHC-I complex stability (NetMHCstabpan conventions, NEO-STABILITY-001)

    // Research-grade, alpha, not for clinical or diagnostic use.
    //
    // Scope (docs/Evidence/NEO-STABILITY-001-Evidence.md section 0): the NetMHCstab / NetMHCstabpan networks are proprietary (DTU academic
    // licence: no redistribution, no derivative works, no commercial use) and are neither embedded nor re-derived here. This unit provides
    // (a) the published arithmetic of the method, (b) an adapter for a caller-installed netMHCstabpan executable (the caller's runner executes
    // the tool; this unit contains no process code), (c) a reader of the published training table (Stability.txt). BIMAS half-time stays in
    // PredictBindingHalfLifeBimas and is not wrapped.

    /// <summary>
    /// Global rescaling threshold t0 = 1 h of the NetMHCstabpan target transform s = 2^(-t0/th) ("selected the global rescaling threshold with
    /// the highest performance (t0=1h, PCC=0.676)"). Source: Rasmussen M et al. (2016) J Immunol 197(4):1517-1524,
    /// https://doi.org/10.4049/jimmunol.1600582. Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    public const double StabilityRescalingThresholdHours = 1.0;

    /// <summary>
    /// Stable / unstable half-life threshold of 2 h (37 degC) used by the paper for ligand and epitope analyses. Source: Rasmussen et al. (2016).
    /// The paper does not state the boundary; this library applies it inclusively (ASSUMPTION A9, Evidence).
    /// </summary>
    public const double StableHalfLifeThresholdHours = 2.0;

    /// <summary>Half-life threshold of 1 h used by the paper for balanced binder / non-binder sets. Source: Rasmussen et al. (2016).</summary>
    public const double BinderHalfLifeThresholdHours = 1.0;

    /// <summary>
    /// Default strong %Rank threshold of netMHCstabpan (0.5 %, lower rank = more stable). Source: mhctools 4.38.1 output header
    /// ("Rank Threshold for Strong binding peptides 0.500"), pVACtools netmhc_stab.py (thrs=0.5).
    /// </summary>
    public const double StrongStabilityRankThresholdPercent = 0.5;

    /// <summary>
    /// Default weak %Rank threshold of netMHCstabpan (2 %). Source: mhctools 4.38.1 output header, pVACtools netmhc_stab.py (thrw=2).
    /// </summary>
    public const double WeakStabilityRankThresholdPercent = 2.0;

    /// <summary>Default weight of the affinity prediction in the affinity/stability weighted average (server default 0.8:0.2). Source: Rasmussen et al. (2016).</summary>
    public const double DefaultAffinityWeight = 0.8;

    /// <summary>Shortest peptide NetMHCstabpan predicts (8-14-mers; non-9-mers are approximations). Source: DTU NetMHCstabpan 1.0 documentation.</summary>
    public const int MinStabilityPeptideLength = 8;

    /// <summary>Longest peptide NetMHCstabpan predicts. Source: DTU NetMHCstabpan 1.0 documentation.</summary>
    public const int MaxStabilityPeptideLength = 14;

    /// <summary>Stable / unstable call from a half-life and a caller-chosen threshold (ASSUMPTION A1, Evidence).</summary>
    public enum StabilityClass
    {
        /// <summary>Half-life below the threshold.</summary>
        Unstable,

        /// <summary>Half-life at or above the threshold (inclusive, ASSUMPTION A9).</summary>
        Stable
    }

    /// <summary>Strong / weak level of a stability %Rank (lower rank = more stable). Source: netMHCstabpan thresholds 0.5 / 2.</summary>
    public enum StabilityRankLevel
    {
        /// <summary>%Rank above the weak threshold.</summary>
        None,

        /// <summary>%Rank at or below the weak threshold but above the strong threshold.</summary>
        Weak,

        /// <summary>%Rank at or below the strong threshold.</summary>
        Strong
    }

    /// <summary>
    /// One row of a netMHCstabpan run. <see cref="HalfLifeHours"/> is a duration in hours (never an IC50); 0 is a real reading.
    /// <see cref="Offset"/> is the tool's 0-based <c>pos</c>. <see cref="StabilityScore"/> is the printed Prediction (the network output in [0,1]).
    /// <see cref="DistanceToTrainingData"/> and <see cref="NearestTrainingAllele"/> are null when the output has no such line; a nonzero distance
    /// means the tool substituted the nearest training allele. Research-grade, alpha, not for clinical or diagnostic use.
    /// Sources: Rasmussen et al. (2016); mhctools 4.38.1 parse_netmhcstabpan; pVACtools netmhc_stab.py.
    /// </summary>
    public readonly record struct PmhcStabilityPrediction(
        string Peptide, string Allele, int Offset, string Identity,
        double StabilityScore, double HalfLifeHours, double PercentRank, StabilityRankLevel RankLevel,
        string? NearestTrainingAllele, double? DistanceToTrainingData);

    /// <summary>One measurement of the published training table (<c>HLA Pep Thalf</c>, half-life in hours). Source: Stability.txt, Rasmussen et al. (2016).</summary>
    public readonly record struct StabilityMeasurement(string Allele, string Peptide, double HalfLifeHours);

    /// <summary>
    /// One run the caller's runner must execute with the caller-installed netMHCstabpan: write <see cref="Peptides"/> one per line to a file,
    /// call <see cref="ArgumentsForInputFile"/> with that path to obtain the command-line arguments, run the executable and return its stdout.
    /// The NetMHCstabpan licence (DTU, academic) is the caller's.
    /// </summary>
    public readonly record struct NetMhcStabPanRequest(
        string Allele, int PeptideLength, IReadOnlyList<string> Peptides, Func<string, IReadOnlyList<string>> ArgumentsForInputFile);

    private static void ValidateRescalingThreshold(double t0, string paramName)
    {
        if (double.IsNaN(t0) || double.IsInfinity(t0) || t0 <= 0)
            throw new ArgumentOutOfRangeException(paramName, t0, "The rescaling threshold t0 must be a positive finite number of hours.");
    }

    /// <summary>
    /// Target transform of NetMHCstabpan: s = 2^(-t0/th) with th the pMHC-I half-life in hours and t0 the rescaling threshold (1 h by default).
    /// A zero half-life (decoy / non-binder) gives 0; an infinite half-life gives 1. The result is strictly increasing in <paramref name="halfLifeHours"/>
    /// and equals 0.5 at th = t0. Source: Rasmussen et al. (2016) J Immunol 197:1517, https://doi.org/10.4049/jimmunol.1600582; verified against the
    /// (Prediction, Thalf) pairs printed by NetMHCstabpan 1.0. Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="halfLifeHours">Half-life in hours (>= 0).</param>
    /// <param name="rescalingThresholdHours">t0 in hours (> 0, finite).</param>
    /// <exception cref="ArgumentOutOfRangeException">Negative / NaN half-life or an invalid t0.</exception>
    public static double HalfLifeToStabilityScore(double halfLifeHours, double rescalingThresholdHours = StabilityRescalingThresholdHours)
    {
        if (double.IsNaN(halfLifeHours) || halfLifeHours < 0)
            throw new ArgumentOutOfRangeException(nameof(halfLifeHours), halfLifeHours, "A half-life is a non-negative number of hours.");
        ValidateRescalingThreshold(rescalingThresholdHours, nameof(rescalingThresholdHours));
        if (halfLifeHours == 0) return 0.0;
        if (double.IsPositiveInfinity(halfLifeHours)) return 1.0;
        return Math.Pow(2.0, -rescalingThresholdHours / halfLifeHours);
    }

    /// <summary>
    /// Inverse of <see cref="HalfLifeToStabilityScore"/>: th = -t0 / log2(s); score 0 gives 0 h and score 1 gives +infinity.
    /// Source: Rasmussen et al. (2016). Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">Score outside [0,1] (or NaN) or an invalid t0.</exception>
    public static double StabilityScoreToHalfLife(double score, double rescalingThresholdHours = StabilityRescalingThresholdHours)
    {
        if (double.IsNaN(score) || score < 0 || score > 1)
            throw new ArgumentOutOfRangeException(nameof(score), score, "A stability score lies in [0,1].");
        ValidateRescalingThreshold(rescalingThresholdHours, nameof(rescalingThresholdHours));
        if (score == 0) return 0.0;
        if (score == 1) return double.PositiveInfinity;
        return -rescalingThresholdHours / Math.Log2(score);
    }

    /// <summary>
    /// Stability %Rank of a half-life against a caller-supplied background (netMHCstabpan uses 200 000 random natural peptides): the upper-tail
    /// percentage 100 * #{b >= q} / N, so a lower rank means more stable. Ties count as "at least as stable" (ASSUMPTION A4: the DTU tool
    /// interpolates stored percentile thresholds, so values are the published concept, not bit-identical to DTU ranks). Non-increasing in
    /// <paramref name="halfLifeHours"/>; 100 at or below the background minimum. Source: DTU NetMHCstabpan 1.0 documentation. Research-grade,
    /// alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentNullException">Null background.</exception>
    /// <exception cref="ArgumentException">Empty background or a NaN / negative background value.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Negative or NaN query half-life.</exception>
    public static double CalculateStabilityPercentRank(double halfLifeHours, IReadOnlyList<double> backgroundHalfLivesHours)
    {
        ArgumentNullException.ThrowIfNull(backgroundHalfLivesHours);
        if (backgroundHalfLivesHours.Count == 0)
            throw new ArgumentException("The background must contain at least one half-life.", nameof(backgroundHalfLivesHours));
        if (double.IsNaN(halfLifeHours) || halfLifeHours < 0)
            throw new ArgumentOutOfRangeException(nameof(halfLifeHours), halfLifeHours, "A half-life is a non-negative number of hours.");

        int atLeast = 0;
        for (int i = 0; i < backgroundHalfLivesHours.Count; i++)
        {
            double b = backgroundHalfLivesHours[i];
            if (double.IsNaN(b) || b < 0)
                throw new ArgumentException($"Background half-life at index {i} is not a non-negative number.", nameof(backgroundHalfLivesHours));
            if (b >= halfLifeHours) atLeast++;
        }
        return 100.0 * atLeast / backgroundHalfLivesHours.Count;
    }

    /// <summary>
    /// Strong / weak level of a stability %Rank (inclusive upper bounds; default thresholds 0.5 % / 2 %). Monotone: a lower rank is never weaker.
    /// Source: mhctools 4.38.1 header, pVACtools netmhc_stab.py. Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">NaN or negative rank, NaN / negative thresholds, or weak threshold below strong threshold.</exception>
    public static StabilityRankLevel ClassifyStabilityRank(double percentRank,
        double strongThreshold = StrongStabilityRankThresholdPercent, double weakThreshold = WeakStabilityRankThresholdPercent)
    {
        if (double.IsNaN(percentRank) || percentRank < 0)
            throw new ArgumentOutOfRangeException(nameof(percentRank), percentRank, "A %Rank is a non-negative number.");
        if (double.IsNaN(strongThreshold) || strongThreshold < 0)
            throw new ArgumentOutOfRangeException(nameof(strongThreshold), strongThreshold, "The strong threshold is a non-negative number.");
        if (double.IsNaN(weakThreshold) || weakThreshold < strongThreshold)
            throw new ArgumentOutOfRangeException(nameof(weakThreshold), weakThreshold, "The weak threshold must not be below the strong threshold.");

        if (percentRank <= strongThreshold) return StabilityRankLevel.Strong;
        return percentRank <= weakThreshold ? StabilityRankLevel.Weak : StabilityRankLevel.None;
    }

    /// <summary>
    /// Stable (half-life at or above <paramref name="thresholdHours"/>, inclusive - ASSUMPTION A9) or unstable. The paper uses 2 h
    /// (<see cref="StableHalfLifeThresholdHours"/>) and 1 h (<see cref="BinderHalfLifeThresholdHours"/>) for different purposes, so the
    /// threshold is an explicit argument (ASSUMPTION A1). Source: Rasmussen et al. (2016). Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">Negative / NaN half-life or negative / NaN threshold.</exception>
    public static StabilityClass ClassifyStability(double halfLifeHours, double thresholdHours)
    {
        if (double.IsNaN(halfLifeHours) || halfLifeHours < 0)
            throw new ArgumentOutOfRangeException(nameof(halfLifeHours), halfLifeHours, "A half-life is a non-negative number of hours.");
        if (double.IsNaN(thresholdHours) || thresholdHours < 0)
            throw new ArgumentOutOfRangeException(nameof(thresholdHours), thresholdHours, "The threshold is a non-negative number of hours.");
        return halfLifeHours >= thresholdHours ? StabilityClass.Stable : StabilityClass.Unstable;
    }

    /// <summary>
    /// Weighted average of the affinity and stability network scores (both in [0,1]); the server default weight is 0.8:0.2
    /// (<see cref="DefaultAffinityWeight"/>). Which quantities the paper averages is not fully specified (ASSUMPTION A5). Source: Rasmussen et al.
    /// (2016). Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">A score or the weight outside [0,1] (or NaN).</exception>
    public static double CombineAffinityAndStabilityScores(double affinityScore, double stabilityScore, double affinityWeight = DefaultAffinityWeight)
    {
        RequireUnitInterval(affinityScore, nameof(affinityScore));
        RequireUnitInterval(stabilityScore, nameof(stabilityScore));
        RequireUnitInterval(affinityWeight, nameof(affinityWeight));
        return affinityWeight * affinityScore + (1.0 - affinityWeight) * stabilityScore;
    }

    /// <summary>
    /// Combined percentile rank as the two-term harmonic mean 2ab/(a+b) of the affinity and stability ranks (ASSUMPTION A6); 0 if either rank is 0.
    /// Source: Rasmussen et al. (2016) ("estimated from the harmonic mean of the stability and affinity rank values"). Research-grade, alpha,
    /// not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">A negative or NaN rank.</exception>
    public static double CombineRanksHarmonic(double affinityRank, double stabilityRank)
    {
        if (double.IsNaN(affinityRank) || affinityRank < 0)
            throw new ArgumentOutOfRangeException(nameof(affinityRank), affinityRank, "A rank is a non-negative number.");
        if (double.IsNaN(stabilityRank) || stabilityRank < 0)
            throw new ArgumentOutOfRangeException(nameof(stabilityRank), stabilityRank, "A rank is a non-negative number.");
        if (affinityRank == 0 || stabilityRank == 0) return 0.0;
        return 2.0 * affinityRank * stabilityRank / (affinityRank + stabilityRank);
    }

    private static void RequireUnitInterval(double value, string paramName)
    {
        if (double.IsNaN(value) || value < 0 || value > 1)
            throw new ArgumentOutOfRangeException(paramName, value, "The value must lie in [0,1].");
    }

    /// <summary>
    /// Allele spelling of the standalone netMHCstabpan <c>-a</c> option: the asterisk is dropped (<c>HLA-A*02:01</c> -> <c>HLA-A02:01</c>);
    /// idempotent (ASSUMPTION A7). Source: pVACtools netmhc_stab.py, mhctools 4.38.1. Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    public static string ToNetMhcStabPanAlleleName(string allele)
    {
        ArgumentNullException.ThrowIfNull(allele);
        return allele.Replace("*", string.Empty, StringComparison.Ordinal);
    }

    /// <summary>
    /// Command-line arguments (without the program name) for one peptide-list run: <c>-p -a HLA-A02:01 -l 9 -f file</c>. One length per run.
    /// Source: mhctools 4.38.1 NetMHCstabpan wrapper. Research-grade, alpha, not for clinical or diagnostic use. The tool and its licence are the caller's.
    /// </summary>
    /// <exception cref="ArgumentException">Blank allele or input path.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Length outside 8-14.</exception>
    public static IReadOnlyList<string> BuildNetMhcStabPanArguments(string allele, int peptideLength, string inputFilePath)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(allele);
        ArgumentException.ThrowIfNullOrWhiteSpace(inputFilePath);
        if (peptideLength < MinStabilityPeptideLength || peptideLength > MaxStabilityPeptideLength)
            throw new ArgumentOutOfRangeException(nameof(peptideLength), peptideLength,
                $"netMHCstabpan predicts {MinStabilityPeptideLength}-{MaxStabilityPeptideLength}-mers.");
        return new[] { "-p", "-a", ToNetMhcStabPanAlleleName(allele), "-l", peptideLength.ToString(CultureInfo.InvariantCulture), "-f", inputFilePath };
    }

    private static readonly Regex StabDistanceLine = new(
        @"^\s*(?<allele>\S+)\s*:\s*Distance to tra\S*ning data\s+(?<d>\S+)(?:\s*\(using nearest neighbor\s+(?<nn>[^)\s]+)\s*\))?",
        RegexOptions.Compiled | RegexOptions.CultureInvariant);

    private static readonly Regex StabThresholdLine = new(
        @"Rank Threshold for (?<kind>Strong|Weak) binding peptides\s+(?<v>\S+)",
        RegexOptions.Compiled | RegexOptions.CultureInvariant | RegexOptions.IgnoreCase);

    private static readonly string[] StabErrorMarkers = { "cannot be found in hla_pseudo", "Failed run", "Problematic input:", "Configuration error", "Cannot open file" };

    private static string StabAlleleKey(string allele) => allele.Replace("*", string.Empty, StringComparison.Ordinal);

    /// <summary>
    /// Parses the stdout of <c>netMHCstabpan</c> 1.0. Data rows are lines of <c>pos HLA peptide Identity Prediction Thalf(h) %Rank_Stab [BindLevel]</c>
    /// with an integer 0-based <c>pos</c>; the Strong / Weak thresholds and each allele block's "Distance to training data" line are read from the
    /// header (defaults 0.5 / 2.0), the level is derived from %Rank (the literal of the BindLevel marker is unknown and ignored, ASSUMPTION A2).
    /// A zero half-life is kept. Source: mhctools 4.38.1 parse_netmhcstabpan (Apache-2.0), pVACtools netmhc_stab.py. Research-grade, alpha, not for
    /// clinical or diagnostic use.
    /// </summary>
    /// <exception cref="InvalidOperationException">The output contains a tool error (e.g. unknown allele: "cannot be found in hla_pseudo list").</exception>
    public static IReadOnlyList<PmhcStabilityPrediction> ParseNetMhcStabPanOutput(string stdout)
    {
        ArgumentNullException.ThrowIfNull(stdout);

        double strong = StrongStabilityRankThresholdPercent, weak = WeakStabilityRankThresholdPercent;
        var distances = new Dictionary<string, (double Distance, string? Nearest)>(StringComparer.Ordinal);
        (double Distance, string? Nearest)? lastDistance = null;
        var rows = new List<(string[] Tokens, (double Distance, string? Nearest)? Dist)>();

        foreach (string raw in stdout.Split('\n'))
        {
            string line = raw.Trim();
            if (line.Length == 0) continue;

            foreach (string marker in StabErrorMarkers)
                if (line.Contains(marker, StringComparison.Ordinal))
                    throw new InvalidOperationException("NetMHCstabpan failed - " + line);
            if (line.StartsWith("Error", StringComparison.Ordinal))
                throw new InvalidOperationException("NetMHCstabpan failed - " + line);

            var thr = StabThresholdLine.Match(line);
            if (thr.Success)
            {
                if (double.TryParse(thr.Groups["v"].Value, NumberStyles.Float, CultureInfo.InvariantCulture, out double v))
                {
                    if (thr.Groups["kind"].Value.Equals("Strong", StringComparison.OrdinalIgnoreCase)) strong = v; else weak = v;
                }
                continue;
            }

            if (line[0] == '#') continue;

            var dist = StabDistanceLine.Match(line);
            if (dist.Success)
            {
                if (double.TryParse(dist.Groups["d"].Value, NumberStyles.Float, CultureInfo.InvariantCulture, out double d))
                {
                    var entry = (d, dist.Groups["nn"].Success ? dist.Groups["nn"].Value : null);
                    distances[StabAlleleKey(dist.Groups["allele"].Value)] = entry;
                    lastDistance = entry;
                }
                continue;
            }

            string[] t = line.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
            if (t.Length >= 7 && int.TryParse(t[0], NumberStyles.None, CultureInfo.InvariantCulture, out _)
                && double.TryParse(t[4], NumberStyles.Float, CultureInfo.InvariantCulture, out _)
                && double.TryParse(t[5], NumberStyles.Float, CultureInfo.InvariantCulture, out _)
                && double.TryParse(t[6], NumberStyles.Float, CultureInfo.InvariantCulture, out _))
            {
                (double Distance, string? Nearest)? own = distances.TryGetValue(StabAlleleKey(t[1]), out var e) ? e : null;
                rows.Add((t, own));
            }
        }

        _ = lastDistance;
        var result = new List<PmhcStabilityPrediction>(rows.Count);
        foreach (var (t, dist) in rows)
        {
            double rank = double.Parse(t[6], CultureInfo.InvariantCulture);
            result.Add(new PmhcStabilityPrediction(
                Peptide: t[2], Allele: t[1], Offset: int.Parse(t[0], CultureInfo.InvariantCulture), Identity: t[3],
                StabilityScore: double.Parse(t[4], CultureInfo.InvariantCulture), HalfLifeHours: double.Parse(t[5], CultureInfo.InvariantCulture),
                PercentRank: rank, RankLevel: ClassifyStabilityRank(rank, strong, Math.Max(strong, weak)),
                NearestTrainingAllele: dist?.Nearest, DistanceToTrainingData: dist?.Distance));
        }
        return result;
    }

    private const string StabPeptideAlphabet = "ACDEFGHIKLMNPQRSTVWYX";

    /// <summary>
    /// Predicts pMHC-I stability with a caller-installed <c>netMHCstabpan</c> (DTU academic licence, the caller's): peptides are validated
    /// (8-14-mers over <c>ACDEFGHIKLMNPQRSTVWYX</c>, lower case accepted), grouped by length in order of first appearance (the tool takes one
    /// <c>-l</c> per run), each group is executed by <paramref name="runner"/> (which writes the input file, runs the tool and returns stdout),
    /// and one result per input peptide is returned in input order. A peptide the tool did not report raises an error naming it; duplicated
    /// peptides consume the tool's rows in order, the last row serving any remaining duplicates (ASSUMPTION A10). The library embeds no model and
    /// starts no process. Sources: mhctools 4.38.1, pVACtools netmhc_stab.py, Rasmussen et al. (2016). Research-grade, alpha, not for clinical or
    /// diagnostic use.
    /// </summary>
    /// <exception cref="InvalidOperationException">A requested peptide is missing from the tool output, or the tool reported an error.</exception>
    public static IReadOnlyList<PmhcStabilityPrediction> PredictStabilityWithNetMhcStabPan(
        IReadOnlyList<string> peptides, string allele, Func<NetMhcStabPanRequest, string> runner)
    {
        ArgumentNullException.ThrowIfNull(peptides);
        ArgumentNullException.ThrowIfNull(allele);
        ArgumentNullException.ThrowIfNull(runner);
        if (peptides.Count == 0) throw new ArgumentException("At least one peptide is required.", nameof(peptides));
        ArgumentException.ThrowIfNullOrWhiteSpace(allele);

        var normalized = new string[peptides.Count];
        for (int i = 0; i < peptides.Count; i++)
        {
            string? p = peptides[i];
            if (p is null) throw new ArgumentNullException(nameof(peptides), $"Peptide at index {i} is null.");
            string u = p.Trim().ToUpperInvariant();
            if (u.Length < MinStabilityPeptideLength || u.Length > MaxStabilityPeptideLength)
                throw new ArgumentOutOfRangeException(nameof(peptides), p, $"netMHCstabpan predicts {MinStabilityPeptideLength}-{MaxStabilityPeptideLength}-mers.");
            foreach (char c in u)
                if (StabPeptideAlphabet.IndexOf(c, StringComparison.Ordinal) < 0)
                    throw new ArgumentException($"Peptide '{p}' contains '{c}', outside the tool alphabet {StabPeptideAlphabet}.", nameof(peptides));
            normalized[i] = u;
        }

        var lengths = new List<int>();
        foreach (string p in normalized) if (!lengths.Contains(p.Length)) lengths.Add(p.Length);

        var results = new PmhcStabilityPrediction[normalized.Length];
        foreach (int len in lengths)
        {
            var indices = Enumerable.Range(0, normalized.Length).Where(i => normalized[i].Length == len).ToList();
            var group = indices.Select(i => normalized[i]).ToList();
            var request = new NetMhcStabPanRequest(allele, len, group, path => BuildNetMhcStabPanArguments(allele, len, path));
            var parsed = ParseNetMhcStabPanOutput(runner(request) ?? string.Empty);

            var byPeptide = new Dictionary<string, List<PmhcStabilityPrediction>>(StringComparer.Ordinal);
            foreach (var row in parsed)
            {
                if (!byPeptide.TryGetValue(row.Peptide, out var list)) byPeptide[row.Peptide] = list = new List<PmhcStabilityPrediction>();
                list.Add(row);
            }
            var used = new Dictionary<string, int>(StringComparer.Ordinal);
            foreach (int i in indices)
            {
                string pep = normalized[i];
                if (!byPeptide.TryGetValue(pep, out var rows))
                    throw new InvalidOperationException($"netMHCstabpan returned no row for peptide '{pep}' (allele {allele}, length {len}).");
                int k = used.GetValueOrDefault(pep);
                results[i] = rows[Math.Min(k, rows.Count - 1)];
                used[pep] = k + 1;
            }
        }
        return results;
    }

    /// <summary>
    /// Reads the published NetMHCstabpan training table (<c>HLA Pep Thalf</c>, whitespace separated, half-life in hours; optional header line;
    /// blank lines skipped; 0.00 kept). Source: Stability.txt, Rasmussen et al. (2016) - the file is not redistributed here. Research-grade, alpha,
    /// not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="FormatException">A row with fewer than three columns or a non-numeric / negative half-life (the 1-based line number is named).</exception>
    public static IReadOnlyList<StabilityMeasurement> ParseStabilityTrainingTable(IEnumerable<string> lines)
    {
        ArgumentNullException.ThrowIfNull(lines);
        var result = new List<StabilityMeasurement>();
        int lineNo = 0;
        bool first = true;
        foreach (string line in lines)
        {
            lineNo++;
            if (string.IsNullOrWhiteSpace(line)) continue;
            string[] t = line.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
            bool isFirst = first;
            first = false;
            if (isFirst && t.Length >= 3 && t[0].Equals("HLA", StringComparison.OrdinalIgnoreCase) && t[2].Equals("Thalf", StringComparison.OrdinalIgnoreCase))
                continue;
            if (t.Length < 3)
                throw new FormatException($"Line {lineNo}: expected 'HLA Pep Thalf' (3 columns), found {t.Length}.");
            if (!double.TryParse(t[2], NumberStyles.Float, CultureInfo.InvariantCulture, out double h) || double.IsNaN(h) || double.IsInfinity(h) || h < 0)
                throw new FormatException($"Line {lineNo}: half-life '{t[2]}' is not a non-negative number of hours.");
            result.Add(new StabilityMeasurement(t[0], t[1], h));
        }
        return result;
    }

    #endregion
}
