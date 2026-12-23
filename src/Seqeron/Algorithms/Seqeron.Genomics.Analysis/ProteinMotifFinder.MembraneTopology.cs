using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Analysis;

// Membrane topology by hydrophobicity analysis and the positive-inside rule (TopPred).
// Method:    von Heijne G (1992) J Mol Biol 225:487-494; Claros MG, von Heijne G (1994) CABIOS 10:685-686 (TopPred II).
// Reference: TopPred 1.10 (Deveaud & Schuerer, Institut Pasteur), the program this code is checked against.
public static partial class ProteinMotifFinder
{
    #region Membrane topology (TopPred)

    /// <summary>Side of the membrane on which a loop (or the N-terminus) lies.</summary>
    public enum MembraneSide
    {
        /// <summary>The Lys+Arg bias is zero, so the positive-inside rule gives no orientation.</summary>
        Undecided = 0,

        /// <summary>Cytoplasmic (inside; TopPred CYT_LOOP / N-in).</summary>
        Cytoplasmic = 1,

        /// <summary>Extracytoplasmic (outside; TopPred EXT_LOOP / N-out).</summary>
        Extracytoplasmic = 2,
    }

    /// <summary>Parameters of <see cref="PredictMembraneTopology"/>; the defaults are those of TopPred 1.10.</summary>
    public sealed record MembraneTopologyOptions
    {
        /// <summary>TopPred 1.10 defaults (prokaryotic protein, GES scale).</summary>
        public static MembraneTopologyOptions Default { get; } = new();

        /// <summary>Length of the fully weighted window core (TopPred <c>-n</c>, 11).</summary>
        public int CoreWindow { get; init; } = 11;

        /// <summary>Length of each triangular window flank (TopPred <c>-q</c>, 5); 0 gives a rectangular window.</summary>
        public int WedgeWindow { get; init; } = 5;

        /// <summary>Score from which a segment is certain (TopPred <c>-c</c>, 1.0).</summary>
        public double CertainCutoff { get; init; } = 1.0;

        /// <summary>Score above which a segment is a candidate (TopPred <c>-p</c>, 0.6).</summary>
        public double PutativeCutoff { get; init; } = 0.6;

        /// <summary>Fewest residues between two segments; of two closer peaks the higher is kept (TopPred <c>-d</c>, 2).</summary>
        public int MinSegmentSpacing { get; init; } = 2;

        /// <summary>Longest loop whose Lys+Arg content counts for the orientation (TopPred <c>-s</c>, 60).</summary>
        public int CriticalLoopLength { get; init; } = 60;

        /// <summary>
        /// False (default): the N-terminal amino group counts as a positive charge only when the initiator Met is
        /// expected to be cleaved (residue 2 is not K, R, L, F or I). True: it always counts (TopPred <c>-e</c>).
        /// </summary>
        public bool Eukaryote { get; init; }

        /// <summary>Hydrophobicity scale; null = <see cref="ProteinScales.GoldmanEngelmanSteitz"/> (TopPred <c>-H</c>).</summary>
        public IReadOnlyDictionary<char, double>? Scale { get; init; }
    }

    /// <summary>A candidate membrane-spanning segment.</summary>
    /// <param name="Start">0-based first residue.</param>
    /// <param name="End">0-based last residue (inclusive); the segment is one full window long.</param>
    /// <param name="Score">Trapezoid-window mean hydrophobicity.</param>
    /// <param name="IsCertain">True when <paramref name="Score"/> reaches the certain cutoff.</param>
    /// <param name="Probability">1 for a certain segment, else (score − putative) / (certain − putative).</param>
    public readonly record struct MembraneSegment(int Start, int End, double Score, bool IsCertain, double Probability);

    /// <summary>A loop between membrane segments, or a non-empty terminal tail.</summary>
    /// <param name="Start">0-based first residue.</param>
    /// <param name="End">0-based last residue (inclusive).</param>
    /// <param name="LysArgCount">Lys+Arg in the loop and in the window flanks of the segments next to it.</param>
    /// <param name="CytExtDistance">
    /// Distance of the loop composition to the mean cytoplasmic composition minus its distance to the mean
    /// extracytoplasmic one, in standard deviations (Nakashima &amp; Nishikawa 1992, FEBS Lett 303:141-146);
    /// negative = cytoplasmic. Meaningful for long loops only.
    /// </param>
    /// <param name="Side">Side given by the positive-inside rule.</param>
    public readonly record struct MembraneLoop(int Start, int End, int LysArgCount, double CytExtDistance, MembraneSide Side);

    /// <summary>One topology: a choice of segments with its orientation evidence.</summary>
    /// <param name="Segments">Segments in the membrane, in sequence order.</param>
    /// <param name="Loops">Loops in sequence order (empty tails are left out).</param>
    /// <param name="ChargeBias">
    /// Lys+Arg of the loops on the N-terminal side of the membrane minus those on the other side, over loops not
    /// longer than <see cref="MembraneTopologyOptions.CriticalLoopLength"/>, with the N-terminal charge
    /// (TopPred DARGLYS). Topologies are ranked by its absolute value.
    /// </param>
    /// <param name="NTerminus">Positive-inside rule: cytoplasmic if the bias is positive, extracytoplasmic if negative.</param>
    /// <param name="CytExtDifference">Alternating sum of <see cref="MembraneLoop.CytExtDistance"/> over the loops longer than the
    /// critical length (TopPred DCYTEXT); negative suggests a cytoplasmic N-terminus.</param>
    /// <param name="NTerminalChargeDifference">Net charge before minus after the first segment, 15 residues plus the window flank
    /// on each side (Hartmann, Rapoport &amp; Lodish 1989, PNAS 86:5786-5790); positive suggests a cytoplasmic N-terminus.</param>
    /// <param name="Probability">Lowest <see cref="MembraneSegment.Probability"/> of the segments.</param>
    public sealed record MembraneTopology(
        IReadOnlyList<MembraneSegment> Segments,
        IReadOnlyList<MembraneLoop> Loops,
        int ChargeBias,
        MembraneSide NTerminus,
        double CytExtDifference,
        int NTerminalChargeDifference,
        double Probability);

    /// <summary>Result of <see cref="PredictMembraneTopology"/>.</summary>
    /// <param name="CandidateSegments">All certain and putative segments, in sequence order.</param>
    /// <param name="Topologies">Topologies, best first. Empty when there is no candidate segment or more than
    /// <see cref="MaxPutativeMembraneSegments"/> putative ones.</param>
    public sealed record MembraneTopologyPrediction(
        IReadOnlyList<MembraneSegment> CandidateSegments,
        IReadOnlyList<MembraneTopology> Topologies);

    /// <summary>Largest number of putative segments whose 2^n topologies are enumerated (TopPred 1.10 limit).</summary>
    public const int MaxPutativeMembraneSegments = 10;

    // Residues on each side of the first segment in the Hartmann et al. (1989) charge difference.
    private const int ChargeDifferenceFlank = 15;

    // Mean composition (%) of cytoplasmic and extracytoplasmic domains and its standard deviation:
    // Nakashima & Nishikawa (1992) FEBS Lett 303:141-146, file CYTEXT-scale of TopPred 1.10.
    private static readonly (char Residue, double Cyt, double Ext, double Sd)[] CytExtComposition =
    [
        ('A', 8.387, 8.097, 3.7),
        ('C', 3.226, 0.0, 2.3),
        ('D', 7.419, 6.005, 2.2),
        ('E', 7.742, 5.533, 3.0),
        ('F', 2.581, 3.171, 1.9),
        ('G', 7.419, 8.907, 3.4),
        ('H', 0.968, 1.417, 1.6),
        ('I', 5.484, 4.926, 2.5),
        ('K', 5.484, 5.533, 3.4),
        ('L', 9.032, 7.422, 3.4),
        ('M', 3.226, 3.171, 1.4),
        ('N', 3.871, 4.858, 2.3),
        ('P', 4.194, 6.545, 3.2),
        ('Q', 3.548, 3.306, 2.4),
        ('R', 9.032, 5.938, 3.3),
        ('S', 4.516, 6.883, 2.8),
        ('T', 6.129, 5.263, 2.6),
        ('V', 4.516, 8.165, 2.5),
        ('W', 0.968, 1.282, 1.2),
        ('Y', 2.258, 3.576, 1.8),
    ];

    /// <summary>
    /// Predicts transmembrane segments and membrane topology (which loops are cytoplasmic) by the TopPred method of
    /// von Heijne (1992): hydrophobicity peaks of a trapezoid window give certain and putative segments; every
    /// topology with all certain and any subset of the putative segments is built and ranked by its Lys+Arg bias,
    /// and the more positive side is cytoplasmic (positive-inside rule).
    /// </summary>
    /// <remarks>
    /// <para>Reproduces TopPred 1.10 except where that program contradicts its own definitions: all topologies are
    /// ranked (TopPred keeps 16 and may drop a better one for the last one enumerated); the orientation is the sign of
    /// <see cref="MembraneTopology.ChargeBias"/> (its report adds the N-terminal charge a second time);
    /// a skipped segment at a chain end contributes the Lys+Arg of its outer window flank too; and the window of
    /// <see cref="MembraneTopology.NTerminalChargeDifference"/> after the first segment is not shifted by one residue.</para>
    /// <para>Letters absent from the scale (B, Z, X, U, *) score 0 and keep their weight in the divisor, so coordinates
    /// refer to the input (TopPred deletes such letters before scoring). Hydrophobicity methods do not
    /// tell a cleaved signal peptide from a membrane segment.</para>
    /// </remarks>
    /// <param name="proteinSequence">One-letter amino-acid sequence (ASCII case-insensitive).</param>
    /// <param name="options">Parameters; null = <see cref="MembraneTopologyOptions.Default"/>.</param>
    /// <exception cref="ArgumentOutOfRangeException">A parameter outside the range TopPred accepts.</exception>
    public static MembraneTopologyPrediction PredictMembraneTopology(
        string proteinSequence,
        MembraneTopologyOptions? options = null)
    {
        options ??= MembraneTopologyOptions.Default;
        Validate(options);

        long fullWindow = options.CoreWindow + 2L * options.WedgeWindow; // long: both options may be up to int.MaxValue
        if (string.IsNullOrEmpty(proteinSequence) || proteinSequence.Length < fullWindow)
            return new MembraneTopologyPrediction([], []);

        int windowLength = (int)fullWindow;

        string sequence = SequenceCase.ToUpperAscii(proteinSequence);
        double[] profile = TrapezoidProfile(sequence, options);
        List<MembraneSegment> candidates = SelectSegments(profile, windowLength, options);
        return new MembraneTopologyPrediction(candidates, RankTopologies(sequence, candidates, options));
    }

    private static void Validate(MembraneTopologyOptions options)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(options.CoreWindow);
        ArgumentOutOfRangeException.ThrowIfNegative(options.WedgeWindow);
        if (options.CoreWindow == 0 && options.WedgeWindow == 0)
            throw new ArgumentOutOfRangeException(nameof(options), "The core and wedge windows cannot both be empty.");
        if (!(options.CertainCutoff >= options.PutativeCutoff))
            throw new ArgumentOutOfRangeException(nameof(options), "The certain cutoff must not be below the putative cutoff.");
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(options.MinSegmentSpacing);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(options.CriticalLoopLength);
    }

    // von Heijne (1992): weights rise 1..q over the first flank, are q + 1 over the core and fall q..1 over the
    // second flank, divided by their sum (q + 1)(n + q). Summation order follows TopPred so that ties agree.
    private static double[] TrapezoidProfile(string sequence, MembraneTopologyOptions options)
    {
        IReadOnlyDictionary<char, double> scale = options.Scale ?? ProteinScales.GoldmanEngelmanSteitz;
        int wedge = options.WedgeWindow;
        double[] values = sequence.Select(c => scale.GetValueOrDefault(c)).ToArray();

        double[] weights = new double[options.CoreWindow + 2 * wedge];
        double weightSum = (wedge + 1.0) * (options.CoreWindow + wedge); // the product can exceed int.MaxValue
        for (int j = 0; j < weights.Length; j++)
            weights[j] = Math.Min(Math.Min(j + 1, weights.Length - j), wedge + 1) / weightSum;

        double[] profile = new double[sequence.Length - weights.Length + 1];
        for (int i = 0; i < profile.Length; i++)
        {
            double sum = 0;
            for (int j = 0; j < weights.Length; j++)
                sum += values[i + j] * weights[j];
            profile[i] = sum;
        }

        return profile;
    }

    // Local maxima above the putative cutoff; the highest is kept first and removes every peak whose window is
    // closer than the minimum spacing.
    private static List<MembraneSegment> SelectSegments(double[] profile, int windowLength, MembraneTopologyOptions options)
    {
        var peaks = new List<int>();
        for (int i = 0; i < profile.Length; i++)
        {
            bool risesTo = i == 0 || profile[i - 1] <= profile[i];
            bool fallsFrom = i == profile.Length - 1 || profile[i + 1] <= profile[i];
            if (profile[i] > options.PutativeCutoff && risesTo && fallsFrom)
                peaks.Add(i);
        }

        long minDistance = (long)windowLength + options.MinSegmentSpacing;
        var kept = new List<int>();
        foreach (int peak in peaks.OrderByDescending(i => profile[i]))
        {
            if (kept.TrueForAll(k => Math.Abs(k - peak) >= minDistance))
                kept.Add(peak);
        }

        kept.Sort();
        return kept.ConvertAll(start =>
        {
            double score = profile[start];
            bool certain = score >= options.CertainCutoff;
            double probability = certain
                ? 1.0
                : (score - options.PutativeCutoff) / (options.CertainCutoff - options.PutativeCutoff);
            return new MembraneSegment(start, start + windowLength - 1, score, certain, probability);
        });
    }

    private static List<MembraneTopology> RankTopologies(
        string sequence, List<MembraneSegment> candidates, MembraneTopologyOptions options)
    {
        int putativeCount = candidates.Count(s => !s.IsCertain);
        if (candidates.Count == 0 || putativeCount > MaxPutativeMembraneSegments)
            return [];

        var ranked = new List<(MembraneTopology Topology, double JointProbability)>();
        for (int subset = 0; subset < 1 << putativeCount; subset++)
        {
            int remaining = subset;
            var segments = new List<MembraneSegment>();
            foreach (MembraneSegment segment in candidates)
            {
                if (segment.IsCertain)
                {
                    segments.Add(segment);
                    continue;
                }

                if ((remaining & 1) != 0)
                    segments.Add(segment);
                remaining >>= 1;
            }

            if (segments.Count > 0)
            {
                ranked.Add((BuildTopology(sequence, segments, options),
                    segments.Aggregate(1.0, (product, s) => product * s.Probability)));
            }
        }

        // TopPred order: largest bias first, then the more probable set of segments.
        return ranked
            .OrderByDescending(t => Math.Abs(t.Topology.ChargeBias))
            .ThenByDescending(t => t.JointProbability)
            .Select(t => t.Topology)
            .ToList();
    }

    private static MembraneTopology BuildTopology(
        string sequence, List<MembraneSegment> segments, MembraneTopologyOptions options)
    {
        int wedge = options.WedgeWindow;
        var loops = new List<(int Start, int Stop, int LysArg, double CytExt, int Sign)>();
        int bias = 0;
        double cytExtDifference = 0;

        for (int i = 0; i <= segments.Count; i++)
        {
            int start = i == 0 ? 0 : segments[i - 1].End + 1;
            int stop = i == segments.Count ? sequence.Length : segments[i].Start; // exclusive
            if (start == stop)
                continue;

            int sign = i % 2 == 0 ? 1 : -1;
            int lysArg = Slice(sequence, start - wedge, stop + wedge).Count(IsLysOrArg);
            double cytExt = CytExtDistance(sequence.AsSpan(start, stop - start));
            loops.Add((start, stop, lysArg, cytExt, sign));

            if (stop - start > options.CriticalLoopLength)
            {
                cytExtDifference += sign * cytExt;
                continue;
            }

            bias += sign * lysArg;
            if (i == 0 && HasFreeNTerminalCharge(sequence, options.Eukaryote))
                bias++;
        }

        return new MembraneTopology(
            segments,
            loops.ConvertAll(l => new MembraneLoop(l.Start, l.Stop - 1, l.LysArg, l.CytExt, SideOf(l.Sign * bias))),
            bias,
            SideOf(bias),
            cytExtDifference,
            NTerminalChargeDifference(sequence, segments[0], wedge),
            segments.Min(s => s.Probability));
    }

    private static MembraneSide SideOf(int bias) => bias switch
    {
        > 0 => MembraneSide.Cytoplasmic,
        < 0 => MembraneSide.Extracytoplasmic,
        _ => MembraneSide.Undecided,
    };

    private static bool IsLysOrArg(char residue) => residue is 'K' or 'R';

    private static string Slice(string sequence, int start, int stop) =>
        sequence[Math.Max(start, 0)..Math.Min(stop, sequence.Length)];

    private static bool HasFreeNTerminalCharge(string sequence, bool eukaryote) =>
        eukaryote || (sequence.Length > 2 && !"KRLFI".Contains(sequence[1]));

    private static double CytExtDistance(ReadOnlySpan<char> loop)
    {
        double cytoplasmic = 0, extracytoplasmic = 0;
        foreach (var (residue, cyt, ext, sd) in CytExtComposition)
        {
            double percent = loop.Count(residue) * 100.0 / loop.Length;
            cytoplasmic += Math.Pow((cyt - percent) / sd, 2);
            extracytoplasmic += Math.Pow((ext - percent) / sd, 2);
        }

        return Math.Sqrt(cytoplasmic) - Math.Sqrt(extracytoplasmic);
    }

    private static int NTerminalChargeDifference(string sequence, MembraneSegment first, int wedge)
    {
        string before = Slice(sequence, first.Start - ChargeDifferenceFlank, first.Start + wedge);
        string after = Slice(sequence, first.End + 1 - wedge, first.End + 1 + ChargeDifferenceFlank);
        return FormalCharge(before) - FormalCharge(after);
    }

    private static int FormalCharge(string residues) =>
        residues.Count(IsLysOrArg) - residues.Count(c => c is 'D' or 'E');

    #endregion
}
