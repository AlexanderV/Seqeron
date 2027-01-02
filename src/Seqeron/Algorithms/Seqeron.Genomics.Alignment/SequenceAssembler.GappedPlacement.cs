using System.Text;
using Seqeron.Genomics.Core;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// Read placement for <see cref="CalculateCoverage(string, IReadOnlyList{string}, int, bool, bool, int, IReadOnlyList{string}?, int, int, ReadPlacementOptions?)"/>:
/// Bowtie 2 gapped end-to-end / local alignment (affine gaps, quality-aware mismatches, gap barrier, <c>--score-min</c>)
/// and the seed index that prunes the exhaustive scan without changing its result.
/// </summary>
public static partial class SequenceAssembler
{
    /// <summary>Bowtie 2 alignment mode: <c>--end-to-end</c> (default, the whole read aligns) or <c>--local</c> (soft clipping).</summary>
    public enum PlacementMode
    {
        /// <summary>Whole read aligned, no clipping; match bonus 0 (<c>--ma</c> is forced to 0 in this mode by <c>bt2_search.cpp</c>).</summary>
        EndToEnd,

        /// <summary>Best local alignment with soft clipping; match bonus <c>--ma 2</c>, <c>--score-min G,20,8</c>.</summary>
        Local,

        /// <summary>
        /// Exact-length ungapped placement at the window of minimum Hamming distance (<see cref="ApproximateMatcher.FindBestMatch(string, string)"/>),
        /// valid only for <c>CalculateCoverage</c> (explicit opt-out of the gapped Bowtie 2 default; all gap/score options are ignored).
        /// </summary>
        Ungapped,
    }

    /// <summary>
    /// A Bowtie 2 <c>SimpleFunc</c> (<c>simple_func.h</c>): <c>f(x) = Constant + Coefficient · g(x)</c> with g = 1 (<c>C</c>),
    /// x (<c>L</c>), √x (<c>S</c>) or ln x (<c>G</c>); the result is truncated toward zero (<c>(T)ret</c>), as for
    /// <c>--score-min</c>, e.g. <c>L,-0.6,-0.6</c> or <c>G,20,8</c>.
    /// </summary>
    public readonly record struct BowtieFunction(char Type, double Constant, double Coefficient)
    {
        /// <summary>End-to-end default <c>--score-min L,-0.6,-0.6</c> (the float constants widened to double, as in <c>scoring.h</c>).</summary>
        public static BowtieFunction EndToEndScoreMin { get; } = new('L', (double)-0.6f, (double)-0.6f);

        /// <summary>Local default <c>--score-min G,20,8</c>.</summary>
        public static BowtieFunction LocalScoreMin { get; } = new('G', 20.0, 8.0);

        /// <summary>The function value at <paramref name="x"/> (the read length) truncated toward zero.</summary>
        public long Truncate(double x)
        {
            double g = Type switch
            {
                'C' => 0.0,
                'L' => x,
                'S' => Math.Sqrt(x),
                'G' => Math.Log(x),
                _ => throw new ArgumentException($"Function type '{Type}' must be C, L, S or G.", nameof(Type)),
            };
            return (long)(Constant + Coefficient * g);
        }

        /// <summary>The untruncated function value <c>c + k·g(x)</c> (<c>SimpleFunc::f&lt;double&gt;</c>, used by <c>-i</c>).</summary>
        public double Evaluate(double x)
        {
            double g = Type switch
            {
                'C' => 0.0,
                'L' => x,
                'S' => Math.Sqrt(x),
                'G' => Math.Log(x),
                _ => throw new ArgumentException($"Function type '{Type}' must be C, L, S or G.", nameof(Type)),
            };
            return Constant + Coefficient * g;
        }

        /// <summary><c>SimpleFunc::f&lt;int&gt;</c> of <c>--n-ceil</c>: <c>(int) max(0, c + k·g(x))</c> (an unbounded result gives <see cref="int.MaxValue"/>).</summary>
        public int NCeilValue(double x)
        {
            double g = Type switch
            {
                'C' => 0.0,
                'L' => x,
                'S' => Math.Sqrt(x),
                'G' => Math.Log(x),
                _ => throw new ArgumentException($"Function type '{Type}' must be C, L, S or G.", nameof(Type)),
            };
            double ret = Math.Max(0.0, Math.Min(double.MaxValue, Constant + Coefficient * g));
            if (ret >= int.MaxValue || double.IsNaN(ret)) return int.MaxValue;
            return (int)ret;
        }

        /// <summary>
        /// <c>--n-ceil</c> argument exactly as <c>bt2_search.cpp</c> (<c>ARG_N_CEIL</c>) and <c>PARSE_FUNC(nCeil)</c> read it: at most three comma-separated tokens; with one or two tokens the string
        /// <c>L,</c> is ALWAYS prepended (<c>polstr += "L," + args[0]</c>), so <c>3</c> = <c>L,3,0.15</c>, <c>0,0.15</c> = <c>L,0,0.15</c> and <c>C,5</c> = <c>L,C,5</c> = type L, constant 0
        /// (the token <c>C</c> is not a number: <c>istringstream &gt;&gt; double</c> fails and yields 0), coefficient 5; only a three-token argument selects another function type
        /// (F1350: the real binary aligns the reads a <c>C,1</c> ceiling of one N column would reject, because it is the linear function 0 + 1·length). A token that is not a number reads as 0;
        /// unspecified parts keep the defaults (type L, constant 0, coefficient 0.15).
        /// </summary>
        public static BowtieFunction ParseNCeil(string text)
        {
            ArgumentNullException.ThrowIfNull(text);
            var tokens = text.Split(',').ToList();
            if (tokens.Count > 3) throw new ArgumentException($"'{text}': expected 3 or fewer comma-separated arguments to --n-ceil, got {tokens.Count}.", nameof(text));
            if (tokens.Count == 0 || tokens[0].Length == 0) throw new ArgumentException("--n-ceil: expected at least one argument.", nameof(text));
            if (tokens.Count < 3) tokens.Insert(0, "L");
            char type = ParseType(tokens[0], text);
            double c = 0.0, k = (double)0.15f;
            if (tokens.Count >= 2) c = ReadStreamDouble(tokens[1]);
            if (tokens.Count >= 3) k = ReadStreamDouble(tokens[2]);
            return new BowtieFunction(type, c, k);
        }

        /// <summary><c>istringstream tmp(token); tmp &gt;&gt; d</c>: the longest numeric prefix after leading white space, 0 when the token does not start with a number (C++11 failed extraction).</summary>
        internal static double ReadStreamDouble(string token)
        {
            var m = System.Text.RegularExpressions.Regex.Match(token, @"^\s*[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?");
            return m.Success && double.TryParse(m.Value, System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out double v) ? v : 0.0;
        }

        /// <summary>
        /// The <c>--score-min</c> argument as <c>bowtie2-align</c> reads it (2.5.2, <c>bt2_search.cpp</c> <c>ARG_SCORE_MIN</c> and <c>PARSE_FUNC(costMin)</c>): one to three
        /// comma-separated tokens in the order type (C, L, S, G), constant, coefficient; repeated and trailing commas count as one separator (<c>L,,-0.2</c> = <c>L,-0.2</c>).
        /// A part that is not given keeps the mode default (<c>L,-0.6,-0.6</c> end-to-end, <c>G,20,8</c> local), so <c>C</c> is the constant −0.6 end-to-end and <c>C,-20</c> the
        /// constant −20; a token that is not a number reads as 0. Unlike <see cref="ParseNCeil"/> no type is implied: <c>-0.6</c> alone is an error.
        /// With a match bonus (<c>--local</c>) the binary also refuses a function that is not always positive (value at length 1 ≤ 0 or negative coefficient).
        /// This is a rule of the argument: a <see cref="ReadPlacementOptions"/> object built directly may carry any function.
        /// </summary>
        /// <param name="text">The argument.</param>
        /// <param name="local">Take the defaults of <c>--local</c>.</param>
        /// <param name="matchBonus"><c>--ma</c> of local mode (null = 2; ignored end-to-end).</param>
        /// <exception cref="ArgumentException">No token, more than three, an empty first token (leading comma), an unknown type, or a not always positive function with a match bonus.</exception>
        public static BowtieFunction ParseScoreMin(string text, bool local = false, int? matchBonus = null)
        {
            ArgumentNullException.ThrowIfNull(text);
            var tokens = text.Split(',').ToList();
            for (int i = tokens.Count - 1; i > 0; i--)
                if (tokens[i].Length == 0) tokens.RemoveAt(i);
            if (tokens.Count > 3) throw new ArgumentException($"'{text}': expected 3 or fewer comma-separated arguments to --score-min, got {tokens.Count}.", nameof(text));
            if (tokens[0].Length == 0) throw new ArgumentException($"'{text}': --score-min needs a function type first.", nameof(text));
            var defaults = local ? LocalScoreMin : EndToEndScoreMin;
            char type = ParseType(tokens[0], text);
            double c = tokens.Count >= 2 ? ReadStreamDouble(tokens[1]) : defaults.Constant;
            double k = tokens.Count >= 3 ? ReadStreamDouble(tokens[2]) : defaults.Coefficient;
            var function = new BowtieFunction(type, c, k);
            if (local && (matchBonus ?? 2) > 0 && !(function.Evaluate(1) > 0 && function.Coefficient >= 0)) // bt2_search.cpp, SimpleFunc::alwaysPositive
                throw new ArgumentException($"'{text}': with a match bonus the --score-min function must always be positive.", nameof(text));
            return function;
        }

        private static char ParseType(string token, string text) => token.Trim() switch
        {
            "C" or "Constant" => 'C',
            "L" or "Linear" => 'L',
            "S" or "Sqrt" => 'S',
            "G" or "Log" => 'G',
            _ => throw new ArgumentException($"Function type '{token}' must be C, L, S or G.", nameof(text)),
        };

        /// <summary>Parses a Bowtie 2 function string <c>T,constant,coefficient</c> (T = C/L/S/G or Constant/Linear/Sqrt/Log).</summary>
        public static BowtieFunction Parse(string text)
        {
            ArgumentNullException.ThrowIfNull(text);
            string[] tokens = text.Split(',');
            if (tokens.Length != 3)
                throw new ArgumentException($"'{text}' is not of the form T,constant,coefficient (e.g. L,-0.6,-0.6).", nameof(text));
            char type = ParseType(tokens[0], text);
            if (!double.TryParse(tokens[1], System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out double c)
                || !double.TryParse(tokens[2], System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out double k))
                throw new ArgumentException($"'{text}' has a non-numeric constant or coefficient.", nameof(text));
            return new BowtieFunction(type, c, k);
        }
    }

    /// <summary>
    /// Gapped placement model (the default since R3-WP2; searched with the Bowtie 2 heuristic since R21b, see <see cref="ExhaustiveSearch"/>) of <see cref="CalculateCoverage(string, IReadOnlyList{string}, int, bool, bool, int, IReadOnlyList{string}?, int, int, ReadPlacementOptions?)"/>,
    /// following Bowtie 2 (<c>scoring.h</c>, <c>bt2_search.cpp</c>, <c>aligner_seed_policy.cpp</c>, <c>aligner_swsse_ee_u8.cpp</c>):
    /// <c>--rdg 5,3</c> / <c>--rfg 5,3</c> (a gap of length n costs open + n·extend), <c>--mp 6,2</c> (quality-aware mismatch),
    /// <c>--np 1</c>, <c>--n-ceil L,0,0.15</c>, <c>--gbar 4</c>, <c>--score-min</c>, and in local mode <c>--ma 2</c>.
    /// </summary>
    public sealed record ReadPlacementOptions
    {
        /// <summary>End-to-end (default) or local alignment.</summary>
        public PlacementMode Mode { get; init; } = PlacementMode.EndToEnd;

        /// <summary>Largest accepted penalty / bonus: larger values overflow the <c>int</c> scores.</summary>
        private const int MaxPlacementPenalty = short.MaxValue;

        /// <summary><c>--rdg</c> constant: read gap = a gap in the read (a reference base the read lacks, SAM <c>D</c>).</summary>
        public int ReadGapOpen { get; init; } = 5;

        /// <summary><c>--rdg</c> linear term per gap position.</summary>
        public int ReadGapExtend { get; init; } = 3;

        /// <summary><c>--rfg</c> constant: reference gap = a gap in the reference (an extra read base, SAM <c>I</c>).</summary>
        public int RefGapOpen { get; init; } = 5;

        /// <summary><c>--rfg</c> linear term per gap position.</summary>
        public int RefGapExtend { get; init; } = 3;

        /// <summary><c>--mp</c> maximum mismatch penalty (Phred ≥ 40).</summary>
        public int MaxMismatchPenalty { get; init; } = BowtieMaxMismatchPenalty;

        /// <summary><c>--mp</c> minimum mismatch penalty (Phred 0).</summary>
        public int MinMismatchPenalty { get; init; } = BowtieMinMismatchPenalty;

        /// <summary><c>--np</c>: penalty for a column where the read or the reference is not A/C/G/T.</summary>
        public int NPenalty { get; init; } = BowtieNPenalty;

        /// <summary><c>--ma</c>: match bonus; null = 0 end-to-end, 2 local. Ignored (0) in end-to-end mode, as Bowtie 2 does.</summary>
        public int? MatchBonus { get; init; }

        /// <summary><c>--gbar</c> (≥ 1): no gap within this many read positions of either end of the read.</summary>
        public int GapBarrier { get; init; } = 4;

        /// <summary><c>--score-min</c>; null = <see cref="BowtieFunction.EndToEndScoreMin"/> or <see cref="BowtieFunction.LocalScoreMin"/>.</summary>
        public BowtieFunction? ScoreMin { get; init; }

        /// <summary><c>--n-ceil</c> fraction of the read length (constant 0): maximum number of N columns, default 0.15.</summary>
        public double NCeilFraction { get; init; } = 0.15f;

        /// <summary>
        /// <c>--n-ceil</c> as a Bowtie 2 <c>SimpleFunc</c> (<c>L,0,0.15</c> forms; <see cref="BowtieFunction.ParseNCeil"/>): the maximum number of N columns of a read of length x is
        /// <c>min(trunc(max(0, c + k·g(x))), x)</c> (<c>nCeil.f&lt;int&gt;</c> with the minimum 0 of <c>SeedAlignmentPolicy::parseString</c>, then <c>min(nceil, rdlen)</c> of
        /// <c>bt2_search.cpp</c>). null = <c>L,0,</c><see cref="NCeilFraction"/>.
        /// </summary>
        public BowtieFunction? NCeil { get; init; }

        /// <summary>
        /// <c>--ignore-quals</c>: every mismatch costs the maximum mismatch penalty (<c>penMmcType = COST_MODEL_CONSTANT</c>) whatever the base quality; the qualities still
        /// feed the read seed of the random generator (<c>genRandSeed</c> reads them at parse time).
        /// </summary>
        public bool IgnoreQualities { get; init; }

        /// <summary>Maximum N columns of a read of <paramref name="readLength"/> (<c>nceil[mate]</c> of <c>bt2_search.cpp</c>).</summary>
        internal int NCeilFor(int readLength)
        {
            if (NCeil is null) return (int)Math.Min(NCeilFraction * readLength, readLength);
            return Math.Min(NCeil.Value.NCeilValue(readLength), readLength);
        }

        /// <summary>samtools depth <c>-J</c>: count the reference positions of deletions (CIGAR D). Default false (not counted).</summary>
        public bool IncludeDeletions { get; init; }

        /// <summary>
        /// Bowtie 2 heuristic search parameters (<see cref="Bowtie2SearchOptions"/>: exact / 1-mismatch end-to-end hits, <c>-L 22 -i S,1,1.15 -N 0</c> seeds,
        /// <c>-D 15 -R 2</c> extension, deterministic <c>RandomSource</c> prioritisation, <c>AlnSetSumm</c> second best). The heuristic is the default placement model
        /// (R21b, F1520: verified equal to the real bowtie2 2.5.2 on every compared axis); <c>null</c> = the <c>--sensitive</c> defaults of <c>new Bowtie2SearchOptions()</c>.
        /// Set to override the search parameters (<c>-L</c>, <c>-i</c>, <c>-D</c>, <c>-R</c>, <c>-N</c>, <c>-k</c>, presets). End-to-end and <see cref="PlacementMode.Local"/>
        /// (single reads; the paired-end heuristic is end-to-end only). Ignored (and rejected by <see cref="Validate"/> when set) with <see cref="ExhaustiveSearch"/>.
        /// </summary>
        public Bowtie2SearchOptions? Heuristic { get; init; }

        /// <summary>
        /// Explicit exhaustive model (the placement default before R21b): the best alignment under the score model inside the pigeonhole seed windows, without the Bowtie 2
        /// seed rounds, <c>-D</c>/<c>-R</c> limits or random tie order. It aligns reads real bowtie2 leaves unaligned (F864: 23/52 end-to-end, 13/22 local) and has no pair model, presets,
        /// <c>-k/-a</c> or <c>-N 1</c>. <see cref="Ungapped"/> and <see cref="Bowtie1Exact"/> (SSPACE's Bowtie 1 <c>-v 0</c> model) are exhaustive by construction.
        /// </summary>
        public bool ExhaustiveSearch { get; init; }

        /// <summary>The heuristic search in effect (<see cref="Heuristic"/> or the Bowtie 2 defaults), or null when the exhaustive model places reads.</summary>
        internal Bowtie2SearchOptions? EffectiveHeuristic =>
            ExhaustiveSearch || Mode == PlacementMode.Ungapped ? null : Heuristic ?? DefaultHeuristic;

        private static readonly Bowtie2SearchOptions DefaultHeuristic = new();

        /// <summary>Bowtie 2 <c>--end-to-end</c> defaults with the Bowtie 2 heuristic search (also the default placement of <c>CalculateCoverage</c> and <c>PlaceReadPairs</c>; <c>BuildScaffoldLinksFromPairs</c> maps as SSPACE does unless this model is passed).</summary>
        public static ReadPlacementOptions EndToEnd { get; } = new();

        /// <summary>The exhaustive end-to-end model (the default before R21b): the best score-model alignment inside the pigeonhole windows; see <see cref="ExhaustiveSearch"/>.</summary>
        public static ReadPlacementOptions Exhaustive { get; } = new() { ExhaustiveSearch = true };

        /// <summary>The exhaustive <c>--local</c> model (<c>--ma 2</c>, <c>--score-min G,20,8</c>); see <see cref="ExhaustiveSearch"/>.</summary>
        public static ReadPlacementOptions ExhaustiveLocal { get; } = new() { Mode = PlacementMode.Local, ExhaustiveSearch = true };

        /// <summary>
        /// Explicit ungapped / Hamming placement for <c>CalculateCoverage</c> (the behaviour before R3-WP2): each read at the window of minimum Hamming
        /// distance, at least <c>minOverlap</c> matching characters; Bowtie 2's gapped end-to-end model is the default. Not accepted by
        /// <see cref="AlignRead"/> / <see cref="PlaceReadPairs"/>.
        /// </summary>
        public static ReadPlacementOptions Ungapped { get; } = new() { Mode = PlacementMode.Ungapped };

        /// <summary>
        /// Whole-read exact placement (minimum alignment score 0), the model of Bowtie 1 <c>-v 0</c> that SSPACE-Basic maps with by default (<c>bowtie -v $gaps -m 1</c>, <c>-g 0</c>); pair it
        /// with <c>uniqueOnly</c> (<c>-m 1</c>) in <see cref="PlaceReadPairs"/> / <see cref="BuildScaffoldLinksFromPairs"/>. Against the real sspace 2.1.1 it gives the same links and gaps on
        /// every frozen run (R16-WP8); the Bowtie 2 end-to-end model also places reads with mismatches and so counts pairs SSPACE does not.
        /// </summary>
        public static ReadPlacementOptions Bowtie1Exact { get; } = new() { ScoreMin = new BowtieFunction('C', 0, 0), ExhaustiveSearch = true };

        /// <summary>Bowtie 2 <c>--local</c> defaults (<c>--ma 2</c>, <c>--score-min G,20,8</c>).</summary>
        public static ReadPlacementOptions Local { get; } = new() { Mode = PlacementMode.Local };

        internal bool IsLocal => Mode == PlacementMode.Local;

        internal int EffectiveMatchBonus => IsLocal ? MatchBonus ?? 2 : 0;

        internal BowtieFunction EffectiveScoreMin => ScoreMin ?? (IsLocal ? BowtieFunction.LocalScoreMin : BowtieFunction.EndToEndScoreMin);

        internal long PerfectScore(int readLength) => (long)readLength * EffectiveMatchBonus;

        /// <summary>Minimum valid alignment score for a read of <paramref name="readLength"/> (<c>setupMinScores</c>: clamped to ≥ 0 locally, ≤ 0 end-to-end).</summary>
        internal int MinScore(int readLength)
        {
            long raw = EffectiveScoreMin.Truncate(readLength);
            long clamped = IsLocal ? Math.Max(raw, 0) : Math.Min(raw, 0);
            return (int)Math.Clamp(clamped, int.MinValue / 8, int.MaxValue / 8);
        }

        internal void Validate(bool allowUngapped = false)
        {
            if (!Enum.IsDefined(Mode)) throw new ArgumentException("Unknown placement mode.");
            if (Heuristic is not null)
            {
                if (ExhaustiveSearch) throw new ArgumentException("Heuristic: ExhaustiveSearch and the Bowtie 2 heuristic parameters are mutually exclusive.");
                Heuristic.Validate();
                if (Mode == PlacementMode.Ungapped) throw new ArgumentException("Heuristic: the Bowtie 2 heuristic search runs in end-to-end or local mode.");
            }

            if (Mode == PlacementMode.Ungapped && !allowUngapped)
                throw new ArgumentException("Mode: the ungapped placement is available only for CalculateCoverage.");
            if (ReadGapOpen < 0 || RefGapOpen < 0) throw new ArgumentException("ReadGapOpen: Gap open penalties must be >= 0.");
            if (ReadGapExtend < 1 || RefGapExtend < 1) throw new ArgumentException("ReadGapExtend: Gap extension penalties must be >= 1.");
            if (MinMismatchPenalty < 1 || MaxMismatchPenalty < MinMismatchPenalty)
                throw new ArgumentException("MaxMismatchPenalty: Mismatch penalties must satisfy 1 <= min <= max.");
            if (NPenalty < 0) throw new ArgumentException("NPenalty: The N penalty must be >= 0.");
            if (ReadGapOpen > MaxPlacementPenalty || ReadGapExtend > MaxPlacementPenalty || RefGapOpen > MaxPlacementPenalty
                || RefGapExtend > MaxPlacementPenalty || MaxMismatchPenalty > MaxPlacementPenalty || NPenalty > MaxPlacementPenalty || MatchBonus > MaxPlacementPenalty)
                throw new ArgumentException($"ReadGapOpen: Penalties and the match bonus must be <= {MaxPlacementPenalty} (int score arithmetic).");
            if (MatchBonus is < 0) throw new ArgumentException("MatchBonus: The match bonus must be >= 0.");
            if (GapBarrier < 1) throw new ArgumentException("GapBarrier: The gap barrier must be >= 1.");
            if (double.IsNaN(NCeilFraction) || NCeilFraction < 0) throw new ArgumentException("NCeilFraction: The N ceiling fraction must be >= 0.");
            if (NCeil is { } nc && (double.IsNaN(nc.Constant) || double.IsNaN(nc.Coefficient) || nc.Type is not ('C' or 'L' or 'S' or 'G')))
                throw new ArgumentException("NCeil: The N ceiling function must be of type C, L, S or G with numeric constant and coefficient.");
        }
    }

    /// <summary>
    /// Primary alignment of a read produced by <see cref="AlignRead"/>.
    /// </summary>
    /// <param name="Position">0-based reference position of the first aligned (non-clipped) base.</param>
    /// <param name="ReferenceEnd">0-based exclusive reference end of the aligned span (M and D columns).</param>
    /// <param name="Reverse">The read aligned as its reverse complement (SAM flag 16); the CIGAR is in reference orientation.</param>
    /// <param name="Cigar">SAM CIGAR with <c>S</c> (local mode), <c>M</c>, <c>I</c> (reference gap), <c>D</c> (read gap).</param>
    /// <param name="Score">Bowtie 2 alignment score (≤ 0 end-to-end).</param>
    /// <param name="SecondBestScore">Score of the best alignment sharing no cell with it, or null.</param>
    /// <param name="Mapq">Bowtie 2 <c>BowtieMapq2</c> mapping quality.</param>
    /// <param name="Matches">Columns with two equal unambiguous bases.</param>
    public readonly record struct ReadAlignment(
        int Position, int ReferenceEnd, bool Reverse, string Cigar, int Score, int? SecondBestScore, int Mapq, int Matches);

    /// <summary>
    /// Places one read with the gapped Bowtie 2 model of <see cref="ReadPlacementOptions"/> (primary alignment, second-best score and
    /// MAPQ). The search is Bowtie 2's own seed-extension heuristic by default (R21b, F1520); with <see cref="ReadPlacementOptions.ExhaustiveSearch"/> it is exhaustive within the pigeonhole seed windows
    /// (see <see cref="CalculateCoverage(string, IReadOnlyList{string}, int, bool, bool, int, IReadOnlyList{string}?, int, int, ReadPlacementOptions?)"/>); null when no valid alignment exists
    /// (the heuristic leaves a read unaligned when no exact seed or 1-mismatch end-to-end hit exists, as real bowtie2 does).
    /// </summary>
    /// <param name="reference">Reference (case-insensitive).</param>
    /// <param name="read">Read.</param>
    /// <param name="options">Placement model.</param>
    /// <param name="includeReverseComplement">Also align the reverse complement.</param>
    /// <param name="quality">Optional FASTQ quality string of the read (sets the mismatch penalty).</param>
    /// <param name="phredOffset">ASCII offset of <paramref name="quality"/>.</param>
    /// <param name="readName">Read name (part of the per-read random seed); null or empty = <c>"0"</c>, the ordinal Bowtie 2 gives an unnamed first read.</param>
    public static ReadAlignment? AlignRead(
        string reference, string read, ReadPlacementOptions options, bool includeReverseComplement = true,
        string? quality = null, int phredOffset = PhredAsciiOffset, string? readName = null) =>
        AlignReadCore(reference, read, options, includeReverseComplement, quality, phredOffset, useSeedIndex: true, readName);

    internal static ReadAlignment? AlignReadCore(
        string reference, string read, ReadPlacementOptions options, bool includeReverseComplement,
        string? quality, int phredOffset, bool useSeedIndex, string? readName = null)
    {
        ArgumentNullException.ThrowIfNull(reference);
        ArgumentNullException.ThrowIfNull(read);
        ArgumentNullException.ThrowIfNull(options);
        options.Validate();
        return AlignReadOn(new PlacementContext(reference, useSeedIndex), read, options, includeReverseComplement, quality, phredOffset, readName);
    }

    private static ReadAlignment? AlignReadOn(
        PlacementContext ctx, string read, ReadPlacementOptions options, bool includeReverseComplement, string? quality, int phredOffset, string? readName)
    {
        IReadOnlyList<byte>? phred = quality is null ? null : new QualitySequence(read, quality, phredOffset).Qualities;
        var hit = PlaceReadGapped(ctx, read, phred, 1, includeReverseComplement, false, 0, options, out int? second, out int mapq, alwaysSecond: true, Bowtie2ReadName(readName));
        return hit is null ? null : new ReadAlignment(hit.RefStart, hit.RefEnd, hit.Reverse, hit.Cigar, hit.Score, second, mapq, hit.Matches);
    }

    /// <summary>
    /// <see cref="BowtieMapq2(int, int?, int)"/> for a read aligned under <paramref name="options"/>: perfect score = length × match bonus
    /// (0 end-to-end), minimum score = the unclamped <c>--score-min</c> value (<c>unique.h</c> uses <c>scoreMin_</c> directly), and in
    /// local mode the separate local table of <c>unique.h</c> (44/42/41/36/28/24/22 without a second-best alignment, …).
    /// </summary>
    public static int BowtieMapq2(int bestScore, int? secondBestScore, int readLength, ReadPlacementOptions options)
    {
        ArgumentNullException.ThrowIfNull(options);
        long scMin = options.EffectiveScoreMin.Truncate(readLength);
        long diff = Math.Max(1L, options.PerfectScore(readLength) - scMin);
        long bestOver = bestScore - scMin;
        bool AtLeast(long value, double fraction) => value >= diff * fraction;

        if (!options.IsLocal)
            return BowtieMapq2EndToEnd(bestScore, secondBestScore, scMin, diff);

        if (secondBestScore is not { } second)
        {
            if (AtLeast(bestOver, 0.8f)) return 44;
            if (AtLeast(bestOver, 0.7f)) return 42;
            if (AtLeast(bestOver, 0.6f)) return 41;
            if (AtLeast(bestOver, 0.5f)) return 36;
            if (AtLeast(bestOver, 0.4f)) return 28;
            if (AtLeast(bestOver, 0.3f)) return 24;
            return 22;
        }

        long bestDiff = Math.Abs(Math.Abs((long)bestScore) - Math.Abs((long)second));
        if (AtLeast(bestDiff, 0.9f)) return 40;
        if (AtLeast(bestDiff, 0.8f)) return 39;
        if (AtLeast(bestDiff, 0.7f)) return 38;
        if (AtLeast(bestDiff, 0.6f)) return 37;
        int Tier(int perfect, int high, int low)
        {
            if (bestOver == diff) return perfect;
            return AtLeast(bestOver, 0.5f) ? high : low;
        }

        if (AtLeast(bestDiff, 0.5f)) return Tier(35, 25, 20);
        if (AtLeast(bestDiff, 0.4f)) return Tier(34, 21, 19);
        if (AtLeast(bestDiff, 0.3f)) return Tier(33, 18, 16);
        if (AtLeast(bestDiff, 0.2f)) return Tier(32, 17, 12);
        if (AtLeast(bestDiff, 0.1f)) return Tier(31, 14, 9);
        if (bestDiff > 0) return AtLeast(bestOver, 0.5f) ? 11 : 2;
        return AtLeast(bestOver, 0.5f) ? 1 : 0;
    }

    // ------------------------------------------------------------------------------------------------------------------
    // Placement context and seed index (A6-5)
    // ------------------------------------------------------------------------------------------------------------------

    /// <summary>Number of placements decided through the seed index (test hook: the differential tests assert the index path ran).</summary>
    private static long _seedIndexedPlacements;

    /// <summary>Test hook: placements decided through the seed index so far.</summary>
    internal static long SeedIndexedPlacementCount => Interlocked.Read(ref _seedIndexedPlacements);

    /// <summary>Longest seed (2 bits per base in a <see cref="ulong"/>) and the shortest seed worth indexing.</summary>
    private const int MaxSeedLength = 32, MinUsefulSeedLength = 5, MaxSeedBudget = 5000;

    /// <summary>Reference shared by all reads of one coverage call: upper-cased text and the lazily built k-mer seed indices.</summary>
    private sealed class PlacementContext
    {
        private readonly System.Collections.Concurrent.ConcurrentDictionary<int, Dictionary<ulong, List<int>>> _indices = new();

        public PlacementContext(string reference, bool useSeedIndex)
        {
            Reference = reference;
            Upper = SequenceExtensions.ToUpperAscii(reference);
            RefHasNonAcgt = false;
            bool ascii = true;
            foreach (char c in Upper)
            {
                if (c > 127) ascii = false;
                if (!IsUnambiguousBase(c)) RefHasNonAcgt = true;
            }

            // Non-ASCII text is never an IUPAC symbol (ASCII-only folds): keep the exhaustive scan for it.
            UseSeedIndex = useSeedIndex && ascii;
        }

        private readonly System.Collections.Concurrent.ConcurrentDictionary<(long, int, long, long, long, long, long, long), long> _broken = new();

        /// <summary>Memoised <see cref="MaxBrokenSegments"/> (reads of one length and penalty profile share the bound).</summary>
        public long MaxBroken(long budget, int seedLength, long mismatchCost, long nPenalty, long nBudget, long deletionCost, long insertionOpen, long insertionExtend)
        {
            var key = (budget, seedLength, mismatchCost, nPenalty, nBudget, deletionCost, insertionOpen, insertionExtend);
            if (!_broken.TryGetValue(key, out long value))
                _broken[key] = value = MaxBrokenSegments(budget, seedLength, mismatchCost, nPenalty, nBudget, deletionCost, insertionOpen, insertionExtend);
            return value;
        }

        public string Reference { get; }
        public string Upper { get; }

        /// <summary>Start offsets (ascending, the first 0 or larger) and lengths of the sequences when <see cref="Upper"/> joins several reference sequences with <c>N</c>
        /// (a Bowtie 2 index of several sequences); null for one sequence.</summary>
        public (int[] Starts, int[] Lengths)? Sequences { get; init; }

        /// <summary>The half-open range of the sequence that holds offset <paramref name="position"/> (the whole text for one sequence), and <c>Key</c>, which is added to a
        /// diagonal of that sequence so that equal joined offsets of two sequences differ (<c>Coord</c> = sequence and offset).</summary>
        public (int Start, int End, long Key) SequenceBounds(int position)
        {
            if (Sequences is not { } s) return (0, Upper.Length, 0);
            int i = Array.BinarySearch(s.Starts, position);
            if (i < 0) i = Math.Max(0, ~i - 1);
            return (s.Starts[i], s.Starts[i] + s.Lengths[i], (long)i << 40);
        }
        public bool RefHasNonAcgt { get; }
        public bool UseSeedIndex { get; }

        private Dictionary<ulong, List<int>> Index(int k)
        {
            if (_indices.TryGetValue(k, out var index)) return index;
            index = [];
            ulong mask = k == 32 ? ulong.MaxValue : (1UL << (2 * k)) - 1, key = 0;
            int run = 0;
            for (int i = 0; i < Upper.Length; i++)
            {
                int code = BaseCode(Upper[i]);
                if (code < 0) { run = 0; key = 0; continue; }
                key = ((key << 2) | (uint)code) & mask;
                if (++run < k) continue;
                if (!index.TryGetValue(key, out var list)) index[key] = list = [];
                list.Add(i - k + 1);
            }

            return _indices[k] = index;
        }

        private static int BaseCode(char c) => c switch { 'A' => 0, 'C' => 1, 'G' => 2, 'T' => 3, _ => -1 };

        /// <summary>
        /// Diagonals (reference position − read offset of the segment, may fall outside [0, R − L]) of every exact occurrence of
        /// one of B + 1 disjoint read segments of the longest seed length k for which <paramref name="maxBrokenForSeed"/>(k) = B (pigeonhole: an
        /// alignment that breaks at most B segments keeps at least one exact), sorted and distinct;
        /// null when the read cannot be seeded usefully (seed shorter than <see cref="MinUsefulSeedLength"/>), the index is off, or the
        /// read has characters outside A/C/G/T/non-ASCII (the caller then scans exhaustively).
        /// </summary>
        public int[]? SeedDiagonals(string readUpper, Func<int, long> maxBrokenForSeed)
        {
            if (!UseSeedIndex) return null;
            int length = readUpper.Length, k = 0, segments = 0;
            for (int candidate = Math.Min(length, MaxSeedLength); candidate >= MinUsefulSeedLength; candidate--)
            {
                long broken = maxBrokenForSeed(candidate);
                if (broken < 0 || broken >= length || (broken + 1) * candidate > length) continue; // not enough disjoint segments of this length
                k = candidate; segments = (int)broken + 1;
                break;
            }

            if (k == 0) return null;
            int segmentLength = length / segments;
            var index = Index(k);
            var diagonals = new SortedSet<int>();
            for (int s = 0; s < segments; s++)
            {
                int offset = s * segmentLength;
                ulong key = 0;
                bool ok = true;
                for (int i = 0; i < k; i++)
                {
                    int code = BaseCode(readUpper[offset + i]);
                    if (code < 0) { ok = false; break; }
                    key = (key << 2) | (uint)code;
                }

                if (!ok || !index.TryGetValue(key, out var positions)) continue; // a segment holding a non-ACGT base is never exact
                foreach (int p in positions) diagonals.Add(p - offset);
            }

            return diagonals.ToArray();
        }
    }

    /// <summary>
    /// Largest number of disjoint seed segments (length <paramref name="seedLength"/>) an alignment within the score budget can break:
    /// each mismatch (cost ≥ <paramref name="mismatchCost"/>) and each read-gap event (cost ≥ <paramref name="deletionCost"/>) breaks one segment,
    /// an N column (<paramref name="nPenalty"/>, at most <paramref name="nBudget"/> of them) one, and a reference-gap run of n inserted bases
    /// (cost <paramref name="insertionOpen"/> + n·<paramref name="insertionExtend"/>) at most ⌈n/k⌉ + 1. An unbounded knapsack over the budget;
    /// gaps are excluded by passing <see cref="long.MaxValue"/> costs.
    /// </summary>
    private static long MaxBrokenSegments(
        long budget, int seedLength, long mismatchCost, long nPenalty, long nBudget, long deletionCost, long insertionOpen, long insertionExtend)
    {
        if (budget > MaxSeedBudget) return int.MaxValue; // a budget this large breaks every segment of any read
        long best = 0;
        long maxN = nPenalty > 0 ? Math.Min(nBudget, budget / nPenalty) : nBudget;
        for (long n = 0; n <= maxN; n++)
        {
            long remaining = budget - n * nPenalty;
            var dp = new long[remaining + 1];
            for (long c = 1; c <= remaining; c++)
            {
                dp[c] = dp[c - 1];
                if (mismatchCost <= c) dp[c] = Math.Max(dp[c], dp[c - mismatchCost] + 1);
                if (deletionCost <= c) dp[c] = Math.Max(dp[c], dp[c - deletionCost] + 1);
                if (insertionOpen == long.MaxValue) continue;
                for (long run = 1; insertionOpen + run * insertionExtend <= c; run++)
                    dp[c] = Math.Max(dp[c], dp[c - insertionOpen - run * insertionExtend] + (run + seedLength - 1) / seedLength + 1);
            }

            best = Math.Max(best, n + dp[remaining]);
        }

        return best;
    }

    // ------------------------------------------------------------------------------------------------------------------
    // Gapped placement (A6-3)
    // ------------------------------------------------------------------------------------------------------------------

    /// <summary>One alignment: strand, reference span, operations (in reference orientation) and score.</summary>
    /// <summary>
    /// Out-parameter of the Bowtie 2 DP enumerators: <see cref="Found"/> is the return value of <c>SwAligner::align()</c> (a candidate cell with score at least the minimum exists),
    /// which <c>extendSeeds</c> counts as a DP success (<c>nDpFail = 0</c>) even when every backtrace from the candidates is then rejected (core diagonals, redundant start cell, N ceiling).
    /// Set before the first alignment is yielded.
    /// </summary>
    private sealed class DpProbe
    {
        public bool Found;
    }

    private sealed class GappedHit
    {
        public bool Reverse;
        public int RefStart, RefEnd, Score, Matches, NColumns;
        public int ReadStart;                       // first aligned base (index in the oriented read)
        public int? EditGapOpens;                    // gap runs before NormalizeGapsLeft (XO counts the edits, not the left-aligned columns)
        public int FirstMismatchRow = int.MaxValue; // first mismatch or N column of a Bowtie 2 local DP alignment (oriented read index); read by RedundancyKeys
        public List<(char Op, int Length)> Ops = [];
        public List<(int Row, int Col)> Cells = []; // diagonal (M) cells: oriented read index, reference position

        public string Cigar
        {
            get
            {
                var sb = new StringBuilder();
                foreach (var (op, length) in Ops) sb.Append(length).Append(op);
                return sb.ToString();
            }
        }
    }

    private const int Unreachable = int.MinValue / 4;

    /// <summary>Full-matrix Gotoh DP of an oriented read against the reference window [<c>ws</c>, <c>we</c>).</summary>
    private sealed class GappedWindow
    {
        private readonly string _read, _ref;
        private readonly int[] _pen;
        private readonly ReadPlacementOptions _o;
        private readonly int _l, _w, _ws, _stride, _bonus;
        private readonly bool _local;
        private readonly int[] _m, _e, _f, _h;

        public int BestScore = int.MinValue, BestRow, BestCol;

        public GappedWindow(string read, int[] penalties, string reference, int ws, int we, ReadPlacementOptions options,
            int minScore, HashSet<long>? forbidden, int forbidMin, int forbidMax)
        {
            _read = read; _ref = reference; _pen = penalties; _o = options; _ws = ws;
            _l = read.Length; _w = we - ws; _stride = _w + 1;
            _local = options.IsLocal; _bonus = options.EffectiveMatchBonus;
            int size = (_l + 1) * _stride;
            _m = new int[size]; _e = new int[size]; _f = new int[size]; _h = new int[size];
            Array.Fill(_m, Unreachable); Array.Fill(_e, Unreachable); Array.Fill(_f, Unreachable); Array.Fill(_h, Unreachable);
            Fill(minScore, forbidden, forbidMin, forbidMax);
        }

        private int SubstitutionScore(bool readAcgt, char rc, char fc, int pen, int nPen)
        {
            if (!readAcgt || !IsUnambiguousBase(fc)) return -nPen;
            return rc == fc ? _bonus : -pen;
        }

        /// <summary>The state (M, E or F) whose score equals H at the cell; ties M, then E.</summary>
        private char StateOf(int idx, bool bowtieTies = false)
        {
            if (_m[idx] == _h[idx]) return 'M';
            if (bowtieTies) return _f[idx] == _h[idx] ? 'F' : 'E'; // reference gap (H-up open / F-up extend) before read gap
            return _e[idx] == _h[idx] ? 'E' : 'F';
        }

        private void Fill(int minScore, HashSet<long>? forbidden, int forbidMin, int forbidMax)
        {
            int gbar = _o.GapBarrier, rdgO = _o.ReadGapOpen + _o.ReadGapExtend, rdgE = _o.ReadGapExtend;
            int rfgO = _o.RefGapOpen + _o.RefGapExtend, rfgE = _o.RefGapExtend, nPen = _o.NPenalty;
            for (int i = 1; i <= _l; i++)
            {
                int r = i - 1, row = i * _stride, up = row - _stride, pen = _pen[r];
                char rc = _read[r];
                bool readAcgt = IsUnambiguousBase(rc);
                bool gapOk = r >= gbar && r <= _l - 1 - gbar; // Bowtie 2 --gbar: rows within gbar of either end are entered only diagonally
                for (int j = 1; j <= _w; j++)
                {
                    int refPos = _ws + j - 1;
                    char fc = _ref[refPos];
                    int s = SubstitutionScore(readAcgt, rc, fc, pen, nPen);
                    int prev = i == 1 ? 0 : _h[up + j - 1];
                    if (_local && prev < 0) prev = 0;
                    int m = prev <= Unreachable / 2 ? Unreachable : prev + s;
                    if (forbidden is not null && refPos >= forbidMin && refPos <= forbidMax && forbidden.Contains(CellKey(r, refPos)))
                        m = Unreachable;
                    int e = Unreachable, f = Unreachable;
                    if (gapOk)
                    {
                        int eLeft = _e[row + j - 1], hLeft = _h[row + j - 1];
                        if (eLeft > Unreachable / 2) e = eLeft - rdgE;
                        if (hLeft > Unreachable / 2) e = Math.Max(e, hLeft - rdgO);
                        if (i > 1)
                        {
                            int fUp = _f[up + j], hUp = _h[up + j];
                            if (fUp > Unreachable / 2) f = fUp - rfgE;
                            if (hUp > Unreachable / 2) f = Math.Max(f, hUp - rfgO);
                        }
                    }

                    int idx = row + j;
                    _m[idx] = m; _e[idx] = e; _f[idx] = f;
                    _h[idx] = Math.Max(m, Math.Max(e, f));
                    if ((_local || i == _l) && m >= minScore && (m > BestScore || (m == BestScore && j < BestCol)))
                    {
                        BestScore = m; BestRow = i; BestCol = j;
                    }
                }
            }
        }

        /// <summary>
        /// <c>SwAligner::nextAlignment</c> (end-to-end, monotone) on this window as a lazy sequence; see <see cref="NextAlignments"/>. The window is filled once
        /// (no excluded cells): candidates are the last-row cells with score &gt;= <paramref name="minsc"/>, sorted by <c>DpBtCandidate::operator&lt;</c> (score,
        /// row, column all descending); a candidate whose start cell was passed by an earlier backtrace is skipped without a draw, any other draws
        /// <c>reseed</c> from <paramref name="rnd"/> and walks ONE deterministic path (<c>backtraceNucleotidesEnd2EndSseU8</c>: diagonal, H-up open, F-up
        /// extend, H-left open, E-left extend; open before extend inside the E and F states); every visited cell is marked reported-through at once and
        /// reaching a marked cell fails the attempt (a popped branch cell is marked too, so the branch stack never helps); a path touching no core diagonal
        /// (<paramref name="corel"/>..<paramref name="corer"/> of <c>col - row + triml</c>) or with more than <paramref name="nCeil"/> N columns is rejected.
        /// </summary>
        public IEnumerable<GappedHit> BowtieAlignments(bool reverse, int minsc, Func<int> minscNow, int nCeil, int cap, int triml, int corel, int corer, Bowtie2RandomSource rnd, DpProbe? probe = null)
        {
            int gbar = _o.GapBarrier, rdgO = _o.ReadGapOpen + _o.ReadGapExtend, rdgE = _o.ReadGapExtend;
            int rfgO = _o.RefGapOpen + _o.RefGapExtend, rfgE = _o.RefGapExtend, nPen = _o.NPenalty;
            var cands = new List<(int Score, int Col)>();
            for (int j = 1; j <= _w; j++)
            {
                int sc = _h[_l * _stride + j];
                if (sc > Unreachable / 2 && sc >= minsc) cands.Add((sc, j));
            }

            if (probe is not null) probe.Found = cands.Count > 0; // SwAligner::align() = !btncand_.empty(): a candidate cell >= minsc exists, whether or not a backtrace later succeeds
            cands.Sort((a, b) => a.Score != b.Score ? b.Score.CompareTo(a.Score) : b.Col.CompareTo(a.Col));
            var reported = new HashSet<long>();
            int n = 0;
            foreach (var (sc, j0) in cands)
            {
                if (sc < minscNow()) continue;
                if (reported.Contains((long)_l * _stride + j0)) continue;
                unchecked
                {
                    uint reseed = rnd.NextU32() + 1;
                    rnd.Init(minsc >= -254 ? reseed + 1 : reseed);
                }

                int i = _l, jj = j0;
                char ct = 'H';
                var ops = new List<char>();
                var cells = new List<(int Row, int Col)>();
                bool ok = true, core = false;
                while (true)
                {
                    long key = (long)i * _stride + jj;
                    if (!reported.Add(key)) { ok = false; break; }
                    if (jj - i + triml >= corel && jj - i + triml <= corer) core = true;
                    int r = i - 1, idx = i * _stride + jj;
                    if (i == 1)
                    {
                        ops.Add('M'); cells.Add((r, _ws + jj - 1));
                        break;
                    }

                    if (ct == 'E')
                    {
                        bool open = _h[idx - 1] > Unreachable / 2 && _h[idx - 1] - rdgO == _e[idx];
                        ops.Add('D'); jj--; ct = open ? 'H' : 'E';
                    }
                    else if (ct == 'F')
                    {
                        bool open = _h[idx - _stride] > Unreachable / 2 && _h[idx - _stride] - rfgO == _f[idx];
                        ops.Add('I'); i--; ct = open ? 'H' : 'F';
                    }
                    else
                    {
                        int cur = _h[idx], mask = 0;
                        if (r >= gbar && r <= _l - 1 - gbar)
                        {
                            if (_h[idx - _stride] > Unreachable / 2 && cur == _h[idx - _stride] - rfgO) mask |= 1;
                            if (_h[idx - 1] > Unreachable / 2 && cur == _h[idx - 1] - rdgO) mask |= 2;
                            if (_f[idx - _stride] > Unreachable / 2 && cur == _f[idx - _stride] - rfgE) mask |= 4;
                            if (_e[idx - 1] > Unreachable / 2 && cur == _e[idx - 1] - rdgE) mask |= 8;
                        }

                        int prev = _h[idx - _stride - 1];
                        char rc = _read[r], fc = _ref[_ws + jj - 1];
                        if (prev > Unreachable / 2 && cur == prev + SubstitutionScore(IsUnambiguousBase(rc), rc, fc, _pen[r], nPen)) mask |= 16;
                        if ((mask & 16) != 0) { ops.Add('M'); cells.Add((r, _ws + jj - 1)); i--; jj--; }
                        else if ((mask & 1) != 0) { ops.Add('I'); i--; }
                        else if ((mask & 4) != 0) { ops.Add('I'); i--; ct = 'F'; }
                        else if ((mask & 2) != 0) { ops.Add('D'); jj--; }
                        else if ((mask & 8) != 0) { ops.Add('D'); jj--; ct = 'E'; }
                        else { ok = false; break; }
                    }
                }

                if (!ok || !core) continue;
                var hit = new GappedHit { Reverse = reverse, Score = sc, RefEnd = _ws + j0 };
                ops.Reverse(); cells.Reverse();
                foreach (char op in ops)
                {
                    if (hit.Ops.Count > 0 && hit.Ops[^1].Op == op) hit.Ops[^1] = (op, hit.Ops[^1].Length + 1);
                    else hit.Ops.Add((op, 1));
                }

                foreach (var (r, refPos) in cells)
                {
                    hit.Cells.Add((r, refPos));
                    char rc = _read[r], fc = _ref[refPos];
                    if (!IsUnambiguousBase(rc) || !IsUnambiguousBase(fc)) hit.NColumns++;
                    else if (rc == fc) hit.Matches++;
                }

                if (hit.NColumns > nCeil) continue;
                hit.ReadStart = cells[0].Row;
                hit.RefStart = cells[0].Col;
                n++;
                yield return hit;
                if (n > cap) yield break;
            }
        }

        /// <summary>
        /// Traceback from the best cell. Default tie rule: diagonal, then read gap, then reference gap; gap extension before opening. With
        /// <paramref name="bowtieTies"/> the rule of <c>SwAligner::backtraceNucleotidesEnd2EndSseU8</c> (the random choice is compiled out there, <c>#if 1</c>):
        /// diagonal, then reference gap (open from H above before extend of F), then read gap (open from H left before extend of E); inside a gap state the
        /// opening is preferred to the extension.
        /// </summary>
        public GappedHit Traceback(bool reverse, bool bowtieTies = false)
        {
            var hit = new GappedHit { Reverse = reverse, Score = BestScore, RefEnd = _ws + BestCol };
            int i = BestRow, j = BestCol;
            char state = 'M';
            var ops = new List<char>();
            int firstRow = i - 1, firstCol = j;
            int rdgE = _o.ReadGapExtend, rfgE = _o.RefGapExtend;
            while (true)
            {
                int idx = i * _stride + j;
                if (state == 'M')
                {
                    ops.Add('M');
                    int r = i - 1, refPos = _ws + j - 1;
                    hit.Cells.Add((r, refPos));
                    char rc = _read[r], fc = _ref[refPos];
                    if (!IsUnambiguousBase(rc) || !IsUnambiguousBase(fc)) hit.NColumns++;
                    else if (rc == fc) hit.Matches++;
                    firstRow = r; firstCol = j;
                    if (i == 1) break;
                    int prev = _h[idx - _stride - 1];
                    if (_local && prev <= 0) break; // the local alignment starts here
                    state = StateOf(idx - _stride - 1, bowtieTies);
                    i--; j--;
                }
                else if (state == 'E')
                {
                    ops.Add('D');
                    int left = idx - 1;
                    if (bowtieTies)
                        state = _h[left] > Unreachable / 2 && _h[left] - _o.ReadGapOpen - _o.ReadGapExtend == _e[idx] ? StateOf(left, true) : 'E';
                    else
                        state = _e[left] > Unreachable / 2 && _e[idx] == _e[left] - rdgE ? 'E' : StateOf(left);
                    j--;
                }
                else
                {
                    ops.Add('I');
                    int up = idx - _stride;
                    if (bowtieTies)
                        state = _h[up] > Unreachable / 2 && _h[up] - _o.RefGapOpen - _o.RefGapExtend == _f[idx] ? StateOf(up, true) : 'F';
                    else if (_f[up] > Unreachable / 2 && _f[idx] == _f[up] - rfgE) state = 'F';
                    else state = StateOf(up);
                    i--;
                }
            }

            ops.Reverse();
            hit.Cells.Reverse();
            foreach (char op in ops)
            {
                if (hit.Ops.Count > 0 && hit.Ops[^1].Op == op) hit.Ops[^1] = (op, hit.Ops[^1].Length + 1);
                else hit.Ops.Add((op, 1));
            }

            hit.ReadStart = firstRow;
            hit.RefStart = _ws + firstCol - 1;
            if (_local)
            {
                int lastRow = BestRow - 1;
                if (firstRow > 0) hit.Ops.Insert(0, ('S', firstRow));
                if (lastRow < _l - 1) hit.Ops.Add(('S', _l - 1 - lastRow));
            }

            return hit;
        }
    }

    private static long CellKey(int row, int refPos) => ((long)row << 32) | (uint)refPos;

    /// <summary>Reference ranges to run the DP on: merged seed windows, or the whole reference, cut into overlapping tiles.</summary>
    private static List<(int Start, int End)> PlacementWindows(int[]? diagonals, int readLength, int refLength, int slack, int span)
    {
        var ranges = new List<(int Start, int End)>();
        if (diagonals is null) ranges.Add((0, refLength));
        else
        {
            foreach (int d in diagonals)
            {
                int a = Math.Max(0, d - slack), b = Math.Min(refLength, d + readLength + slack);
                if (a >= b) continue;
                if (ranges.Count > 0 && a <= ranges[^1].End) ranges[^1] = (ranges[^1].Start, Math.Max(ranges[^1].End, b));
                else ranges.Add((a, b));
            }
        }

        var windows = new List<(int Start, int End)>();
        int step = Math.Max(2048, 4 * span);
        foreach (var (a, b) in ranges)
        {
            int s = a, e;
            do
            {
                e = Math.Min(b, s + step + span);
                windows.Add((s, e));
                s += step;
            }
            while (e < b);
        }

        return windows;
    }

    /// <summary>
    /// <c>StackedAln::leftAlign(false)</c> (aligner_result.cpp), which <c>AlnSinkWrap</c> runs on every record before the CIGAR and <c>MD:Z</c> are built: one left-to-right
    /// pass over the aligned columns; every <c>I</c>/<c>D</c> run slides left while the column before it is a match and its unchanged character (the read for <c>I</c>,
    /// the reference for <c>D</c>) equals that of the run's last column, never onto the first aligned column. A run that reaches an earlier run of the same kind keeps
    /// sliding with its own length. The move keeps score and spans and does not change the edits <c>XM</c>/<c>XO</c>/<c>XG</c>/<c>NM</c> are counted from
    /// (<see cref="GappedHit.EditGapOpens"/> keeps the gap count of the search).
    /// </summary>
    private static void NormalizeGapsLeft(GappedHit hit, string orientedRead, string reference)
    {
        if (hit.EditGapOpens is not null) return; // already a reported record
        hit.EditGapOpens = hit.Ops.Count(o => o.Op is 'I' or 'D');
        if (hit.EditGapOpens == 0) return;
        var rel = new List<char>();          // stackRel_: 'M' (=), 'X', 'I', 'D'
        var read = new List<char>();         // stackRead_
        var refs = new List<char>();         // stackRef_
        int ri = 0, fi = hit.RefStart, lead = 0, trail = 0;
        foreach (var (op, len) in hit.Ops)
        {
            if (op == 'S')
            {
                if (rel.Count == 0) lead = len; else trail = len;
                ri += len;
                continue;
            }

            for (int i = 0; i < len; i++)
            {
                char r = op == 'D' ? '-' : orientedRead[ri++];
                char f = op == 'I' ? '-' : reference[fi++];
                bool mismatch = op == 'M' && (r != f || !IsUnambiguousBase(r));
                rel.Add(mismatch ? 'X' : op);
                read.Add(r);
                refs.Add(f);
            }
        }

        int length;
        for (int i = 0; i < rel.Count; i += length)
        {
            length = 1;
            char kind = rel[i];
            if (kind is not ('I' or 'D')) continue;
            while (i + length < rel.Count && rel[i + length] == kind) length++;
            var gapped = kind == 'I' ? refs : read;
            var other = kind == 'I' ? read : refs;
            for (int l = i - 1, r = i - 1 + length; l > 0 && other[l] == other[r] && rel[l] != 'X'; l--, r--)
            {
                (gapped[l], gapped[r]) = (gapped[r], gapped[l]);
                (rel[l], rel[r]) = (rel[r], rel[l]);
            }
        }

        hit.Ops.Clear();
        if (lead > 0) hit.Ops.Add(('S', lead));
        foreach (char c in rel)
        {
            char op = c == 'X' ? 'M' : c;
            if (hit.Ops.Count > 0 && hit.Ops[^1].Op == op) hit.Ops[^1] = (op, hit.Ops[^1].Length + 1);
            else hit.Ops.Add((op, 1));
        }

        if (trail > 0) hit.Ops.Add(('S', trail));
    }

    private static int[] OrientedPenalties(int[] penalties, bool reverse) => reverse ? penalties.Reverse().ToArray() : penalties;

    private static GappedHit? PlaceReadGapped(
        PlacementContext ctx, string read, IReadOnlyList<byte>? phred, int minOverlap, bool bothStrands,
        bool excludeMultiMapped, int minMapq, ReadPlacementOptions o, out int? secondBest, out int mapq, bool alwaysSecond = false,
        string? readName = null)
    {
        secondBest = null; mapq = 0;
        int length = read.Length;
        if (length == 0 || ctx.Upper.Length == 0) return null;
        o.Validate();
        if (o.EffectiveHeuristic is not null)
            return PlaceReadHeuristic(ctx, read, phred, readName, minOverlap, bothStrands, excludeMultiMapped, minMapq, o, out secondBest, out mapq);

        string fwd = SequenceExtensions.ToUpperAscii(read);
        var penalty = new int[length];
        for (int i = 0; i < length; i++)
            penalty[i] = BowtieMismatchPenalty(phred is null || o.IgnoreQualities ? BowtieConstantQuality : phred[i], o.MaxMismatchPenalty, o.MinMismatchPenalty);
        var strands = new List<(bool Reverse, string Bases, int[] Pen)> { (false, fwd, penalty) };
        if (bothStrands) strands.Add((true, ReverseComplement(fwd), OrientedPenalties(penalty, true)));

        int minScore = o.MinScore(length);
        int nCeil = o.NCeilFor(length);
        long budget = o.IsLocal ? o.PerfectScore(length) - minScore : -(long)minScore;
        if (budget < 0) return null; // no alignment can reach the minimum score
        int readNs = fwd.Count(c => !IsUnambiguousBase(c));
        // Gap columns an alignment can afford: a gap run of n columns costs open + n·extend.
        long gapColumns = Math.Max(0, Math.Min(length, Math.Max((budget - o.ReadGapOpen) / o.ReadGapExtend, (budget - o.RefGapOpen) / o.RefGapExtend)));
        int slack = (int)gapColumns, span = length + slack;

        // End-to-end alignments can be pruned by the pigeonhole bound; a local alignment may clip any part of the read, so it scans everything.
        long mismatchCost = penalty.Min();
        int nBudget = ctx.RefHasNonAcgt ? nCeil : Math.Min(nCeil, readNs);
        Func<int, long>? maxBroken = o.IsLocal ? null
            : k => ctx.MaxBroken(budget, k, mismatchCost, o.NPenalty, nBudget, o.ReadGapOpen + o.ReadGapExtend, o.RefGapOpen, o.RefGapExtend);
        var windowsPerStrand = new List<List<(int Start, int End)>>();
        bool seeded = false;
        foreach (var strand in strands)
        {
            int[]? diagonals = maxBroken is null ? null : ctx.SeedDiagonals(strand.Bases, maxBroken);
            seeded |= diagonals is not null;
            windowsPerStrand.Add(PlacementWindows(diagonals, length, ctx.Upper.Length, slack, span));
        }

        if (seeded) Interlocked.Increment(ref _seedIndexedPlacements);

        bool needSecond = alwaysSecond || excludeMultiMapped || minMapq > 0;
        var forbidden = new HashSet<long>();
        GappedHit? best = null;
        for (int attempt = 0; attempt <= length * 4 + 8; attempt++)
        {
            var hit = SearchBest(ctx, strands, windowsPerStrand, o, minScore, forbidden);
            if (hit is null) return null;
            if (hit.NColumns > nCeil) { foreach (var (r, c) in hit.Cells) forbidden.Add(CellKey(r, c)); continue; } // too many N columns: not a valid alignment
            best = hit;
            break;
        }

        if (best is null || best.Matches < minOverlap) return null;

        if (needSecond)
        {
            foreach (var (r, c) in best.Cells) forbidden.Add(CellKey(r, c));
            for (int attempt = 0; attempt <= length * 4 + 8; attempt++)
            {
                var hit = SearchBest(ctx, strands, windowsPerStrand, o, minScore, forbidden);
                if (hit is null) break;
                if (hit.NColumns > nCeil) { foreach (var (r, c) in hit.Cells) forbidden.Add(CellKey(r, c)); continue; }
                secondBest = hit.Score;
                break;
            }
        }

        mapq = BowtieMapq2(best.Score, secondBest, length, o);
        if (excludeMultiMapped && secondBest == best.Score) return null;
        if (mapq < minMapq) return null;
        NormalizeGapsLeft(best, best.Reverse ? strands[1].Bases : fwd, ctx.Upper);
        return best;
    }

    private static GappedHit? SearchBest(
        PlacementContext ctx, List<(bool Reverse, string Bases, int[] Pen)> strands,
        List<List<(int Start, int End)>> windowsPerStrand, ReadPlacementOptions o, int minScore, HashSet<long> forbidden)
    {
        int forbidMin = int.MaxValue, forbidMax = int.MinValue;
        foreach (long key in forbidden)
        {
            int refPos = (int)(key & 0xFFFFFFFFL);
            forbidMin = Math.Min(forbidMin, refPos); forbidMax = Math.Max(forbidMax, refPos);
        }

        GappedWindow? bestWindow = null;
        bool bestReverse = false;
        for (int s = 0; s < strands.Count; s++)
        {
            var (reverse, bases, pen) = strands[s];
            foreach (var (start, end) in windowsPerStrand[s])
            {
                var window = new GappedWindow(bases, pen, ctx.Upper, start, end, o, minScore,
                    forbidden.Count == 0 ? null : forbidden, forbidMin, forbidMax);
                if (window.BestScore < minScore) continue;
                if (bestWindow is null || window.BestScore > bestWindow.BestScore) { bestWindow = window; bestReverse = reverse; }
            }
        }

        return bestWindow?.Traceback(bestReverse);
    }
}
