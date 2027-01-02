using Seqeron.Genomics.Core;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// Bowtie 2's heuristic read search (<c>bt2_search.cpp</c> <c>multiseedSearchWorker</c>, <c>aligner_sw_driver.cpp</c> <c>extendSeeds</c>,
/// <c>aln_sink.cpp</c> <c>finishRead</c>) as the default placement model (since R21b, F1520; <see cref="ReadPlacementOptions.Heuristic"/> sets its parameters, <see cref="ReadPlacementOptions.ExhaustiveSearch"/> opts out), end-to-end and <c>--local</c>
/// (R5-WP1: <see cref="PlacementMode.Local"/> uses the local SSE DP of <c>aligner_swsse_loc_u8.cpp</c> / <c>aligner_swsse_loc_i16.cpp</c>, see
/// <c>SequenceAssembler.Bowtie2Local.cs</c>): exact and
/// 1-mismatch end-to-end hits up front, multiseed rounds with <c>-L 22 -i S,1,1.15 -N 0</c> (<c>-L 20 -i S,1,0.75</c> in local mode; <c>SeedAligner::instantiateSeeds</c>),
/// seed hit ranking (<c>SeedResults::rankSeedHits</c>), the skip of seed hits covered by the extended boundaries of an earlier hit (<c>prioritizeSATups</c>,
/// <c>seedExRangeFw_/Rc_</c>; R10-WP18, F862), range prioritisation and weighted sampling (<c>prioritizeSATupsRands</c>,
/// <c>RowSampler</c>, <c>Random1toN</c>), the extend loop with the <c>-D</c> failure streak, diagonal and cell redundancy, <c>-M</c>
/// score tightening, and the <c>selectByScore</c> / <c>AlnSetSumm</c> / <c>BowtieMapq2</c> report. The random stream is
/// <c>RandomSource</c> (<c>random_source.h</c>) seeded per read by <c>genRandSeed</c> (<c>pat.cpp</c>), so the result is deterministic
/// for a read name, sequence and qualities exactly as the real tool is. R19b (F1356-F1358, F1600-F1601): <c>-k</c> / <c>-a</c> reporting (<see cref="Bowtie2SearchOptions.ReportLimit"/>,
/// <see cref="Bowtie2SearchOptions.ReportAll"/>, <see cref="SequenceAssembler.AlignReadMulti"/>), <c>-N 1</c> seed mismatches, <c>--no-exact-upfront</c> / <c>--no-1mm-upfront</c>.
/// </summary>
public static partial class SequenceAssembler
{
    #region Bowtie 2 heuristic search (R4-WP10)

    /// <summary>
    /// Parameters of the Bowtie 2 heuristic search. Defaults are the <c>--sensitive</c> end-to-end preset of <c>bt2_search.cpp</c>:
    /// <c>-D 15 -R 2 -N 0 -L 22 -i S,1,1.15</c> (<c>--sensitive-local</c>: <c>-L 20 -i S,1,0.75</c>, chosen when <see cref="SeedLength"/> /
    /// <see cref="IntervalCoefficient"/> are null and the placement mode is local), <c>-M</c> 50 (<c>mhits</c>), 400 extend iterations, 300 DPs, <c>--dpad 15</c>,
    /// <c>-M</c> tightening mode 3, <c>seedBoostThresh</c> 300.
    /// </summary>
    public sealed record Bowtie2SearchOptions
    {
        /// <summary><c>-L</c>: seed length, 1..32; null = the mode's preset (<c>--sensitive</c> 22, <c>--sensitive-local</c> 20).</summary>
        public int? SeedLength { get; init; }

        /// <summary><c>-i S,C,L</c> constant (default 1): interval = C + L·√readLength, truncated, at least 1.</summary>
        public double IntervalConstant { get; init; } = 1.0;

        /// <summary><c>-i S,C,L</c> coefficient; null = the mode's preset (<c>--sensitive</c> 1.15, <c>--sensitive-local</c> 0.75).</summary>
        public double? IntervalCoefficient { get; init; }

        /// <summary>
        /// <c>-i</c> as a general Bowtie 2 <c>SimpleFunc</c> (<c>C</c>, <c>L</c>, <c>S</c> or <c>G</c> type, e.g. <c>-i C,6</c>, <c>-i L,3,0.1</c>, <c>-i G,5,2</c>; <see cref="BowtieFunction.Parse(string)"/> /
        /// <see cref="ParseInterval(string, bool)"/>): when set it replaces <see cref="IntervalConstant"/> / <see cref="IntervalCoefficient"/> (the <c>S,C,L</c> form). The value is
        /// truncated to an integer and raised to at least 1 (<c>interval[mate] = msIval.f&lt;double&gt;(len)</c>, <c>max(interval, 1)</c> of <c>bt2_search.cpp</c>).
        /// </summary>
        public BowtieFunction? IntervalFunction { get; init; }

        /// <summary>
        /// <c>-i</c> argument as <c>PARSE_FUNC(msIval)</c> reads it on top of the mode's preset (<c>S,1,1.15</c> end-to-end, <c>S,1,0.75</c> local): the first token is the type, the
        /// second the constant, the third the coefficient; missing tokens keep the preset's values.
        /// </summary>
        public static BowtieFunction ParseInterval(string text, bool local)
        {
            ArgumentNullException.ThrowIfNull(text);
            var tokens = text.Split(',');
            if (tokens.Length is < 1 or > 3) throw new ArgumentException($"'{text}': -i expects 1 to 3 comma-separated tokens.", nameof(text));
            char type = tokens[0].Trim() switch
            {
                "C" or "Constant" => 'C',
                "L" or "Linear" => 'L',
                "S" or "Sqrt" => 'S',
                "G" or "Log" => 'G',
                _ => throw new ArgumentException($"Function type '{tokens[0]}' must be C, L, S or G.", nameof(text)),
            };
            double c = 1.0, k = local ? 0.75 : 1.15;
            if (tokens.Length >= 2 && !double.TryParse(tokens[1], System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out c))
                throw new ArgumentException($"'{text}' has a non-numeric constant.", nameof(text));
            if (tokens.Length >= 3 && !double.TryParse(tokens[2], System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out k))
                throw new ArgumentException($"'{text}' has a non-numeric coefficient.", nameof(text));
            return new BowtieFunction(type, c, k);
        }

        /// <summary>
        /// The Bowtie 2 presets (<c>presets.cpp</c> <c>PresetsV0::apply</c>): <c>very-fast</c> (<c>-D 5 -R 1 -L 22 -i S,0,2.50</c>), <c>fast</c> (<c>-D 10 -R 2 -L 22 -i S,0,2.50</c>),
        /// <c>sensitive</c> (default, <c>-D 15 -R 2 -L 22 -i S,1,1.15</c>), <c>very-sensitive</c> (<c>-D 20 -R 3 -L 20 -i S,1,0.50</c>) and, with <paramref name="local"/> or a <c>-local</c> suffix,
        /// <c>very-fast-local</c> (<c>-D 5 -R 1 -L 25 -i S,1,2.00</c>), <c>fast-local</c> (<c>-D 10 -R 2 -L 22 -i S,1,1.75</c>), <c>sensitive-local</c> (<c>-D 15 -R 2 -L 20 -i S,1,0.75</c>) and
        /// <c>very-sensitive-local</c> (<c>-D 20 -R 3 -L 20 -i S,1,0.50</c>); <c>-N 0</c> in all. Use the result with a <see cref="ReadPlacementOptions"/> whose <see cref="ReadPlacementOptions.Mode"/>
        /// matches (<c>--very-fast</c> together with <c>--local</c> selects <c>very-fast-local</c>).
        /// </summary>
        public static Bowtie2SearchOptions Preset(string name, bool local = false)
        {
            ArgumentNullException.ThrowIfNull(name);
            string n = name.Trim().TrimStart('-').ToLowerInvariant();
            if (n.EndsWith("-local", StringComparison.Ordinal)) { local = true; n = n[..^6]; }
            return (n, local) switch
            {
                ("very-fast", false) => new Bowtie2SearchOptions { FailStreak = 5, Rounds = 1, SeedLength = 22, IntervalConstant = 0, IntervalCoefficient = 2.5 },
                ("fast", false) => new Bowtie2SearchOptions { FailStreak = 10, Rounds = 2, SeedLength = 22, IntervalConstant = 0, IntervalCoefficient = 2.5 },
                ("sensitive", false) => new Bowtie2SearchOptions { FailStreak = 15, Rounds = 2, SeedLength = 22, IntervalConstant = 1, IntervalCoefficient = 1.15 },
                ("very-sensitive", false) => new Bowtie2SearchOptions { FailStreak = 20, Rounds = 3, SeedLength = 20, IntervalConstant = 1, IntervalCoefficient = 0.5 },
                ("very-fast", true) => new Bowtie2SearchOptions { FailStreak = 5, Rounds = 1, SeedLength = 25, IntervalConstant = 1, IntervalCoefficient = 2.0 },
                ("fast", true) => new Bowtie2SearchOptions { FailStreak = 10, Rounds = 2, SeedLength = 22, IntervalConstant = 1, IntervalCoefficient = 1.75 },
                ("sensitive", true) => new Bowtie2SearchOptions { FailStreak = 15, Rounds = 2, SeedLength = 20, IntervalConstant = 1, IntervalCoefficient = 0.75 },
                ("very-sensitive", true) => new Bowtie2SearchOptions { FailStreak = 20, Rounds = 3, SeedLength = 20, IntervalConstant = 1, IntervalCoefficient = 0.5 },
                _ => throw new ArgumentException($"Unknown Bowtie 2 preset '{name}' (very-fast, fast, sensitive, very-sensitive, each also with the -local suffix).", nameof(name)),
            };
        }

        /// <summary><c>maxDpStreak</c> of <c>resetOptions</c>: the streak in effect under <c>-D 0</c>.</summary>
        private const int BuiltInFailStreak = 15;

        /// <summary>
        /// <c>-D</c>: give up on a seed-extension pass after this many consecutive failed extensions (default 15). 0 is accepted as by Bowtie 2, whose <c>if(failStreakTmp &gt; 0)</c>
        /// then keeps the built-in 15 (also after a preset with another <c>-D</c>).
        /// </summary>
        public int FailStreak { get; init; } = 15;

        /// <summary><c>-R</c>: re-seed rounds for repetitive reads (default 2; a round runs only while the average seed hit count is ≥ 300). 0 = no multiseed round: only the end-to-end exact and 1-mismatch searches align.</summary>
        public int Rounds { get; init; } = 2;

        /// <summary><c>mhits</c>: more than this many distinct alignments stop the search (default 50).</summary>
        public int MaxAlignments { get; init; } = 50;

        /// <summary><c>maxIters</c>: seed-extend loop iterations per read (default 400).</summary>
        public int MaxIterations { get; init; } = 400;

        /// <summary><c>maxDp</c>: dynamic programming extensions per read (default 300).</summary>
        public int MaxDynamicPrograms { get; init; } = 300;

        /// <summary>
        /// <c>--ungapped</c> / <c>--no-ungapped</c> (default true, <c>bt2_search.cpp</c> <c>doUngapped = true</c>): a seed hit whose read cannot afford a single gap at the
        /// current minimum score (<c>maxReadGaps == 0 &amp;&amp; maxRefGaps == 0</c>, e.g. after <c>--tighten</c>) is extended by <c>SwAligner::ungappedAlign</c> on the seed diagonal instead
        /// of the DP.
        /// </summary>
        public bool Ungapped { get; init; } = true;

        /// <summary><c>maxUg</c>: ungapped extensions per read before the search stops (default 300).</summary>
        public int MaxUngapped { get; init; } = 300;

        /// <summary><c>--dpad</c>: maximum gaps either side of the seed diagonal in the framed DP rectangle (default 15).</summary>
        public int MaxHalf { get; init; } = 15;

        /// <summary>
        /// <c>--nofw</c> (single-end search): do not align the forward strand of the read (only its reverse complement; with <c>includeReverseComplement</c> false of <see cref="AlignRead"/>, which is
        /// <c>--norc</c>, nothing is left to align). Not available for read pairs (the paired-end mate orientation maps <c>--nofw</c> / <c>--norc</c> onto the mates).
        /// </summary>
        public bool NoForward { get; init; }

        /// <summary>
        /// <c>--norc</c> as a search option (R20c, F1905): used by <see cref="SequenceAssembler.AlignReadPair"/> / <see cref="SequenceAssembler.AlignReadPairMulti"/>, where <c>--nofw</c> / <c>--norc</c>
        /// are applied to each mate through its orientation (<c>nofw[0] = mate1fw ? gNofw : gNorc</c>, ...). Single-end calls use the <c>includeReverseComplement</c> argument.
        /// </summary>
        public bool NoReverse { get; init; }

        /// <summary>
        /// <c>-k</c> (R19b-WP, F1356): report up to this many distinct alignments per read (<c>ReportingParams::khits</c>, <c>mhits = 0</c>: the <c>-M</c> mode is off, so no <c>--tighten</c>
        /// score raising and no 50-alignment stop; the search ends as soon as <c>k</c> alignments are found). Per-read limits grow by <c>(k-1)·{10 (-D streak), 20 (-extends, DPs, ungapped)}</c>
        /// (<c>maxStreakIncr</c>, <c>maxItersIncr</c> of <c>bt2_search.cpp</c>). null = the default <c>-M 50</c> mode. Mutually exclusive with <see cref="ReportAll"/> (<c>-a</c> overrides, as in the real tool).
        /// Use <see cref="SequenceAssembler.AlignReadMulti"/> to obtain all reported alignments; <c>AlignRead</c> returns the primary one.
        /// </summary>
        public int? ReportLimit { get; init; }

        /// <summary>
        /// <c>-a</c> (F1356): report all alignments found (<c>khits = max</c>, <c>mhits = 0</c>); the effort limits (<c>-D</c> streak, <c>--extends</c>, DPs, ungapped extensions) are removed,
        /// <c>Random1toN</c> draws without replacement and <c>rankSeedHits</c> is deterministic (<c>all = true</c>).
        /// </summary>
        public bool ReportAll { get; init; }

        /// <summary>
        /// <c>-N</c> (F1357): mismatches permitted in a multiseed seed, 0 (default) or 1. <c>1</c> uses <c>Seed::oneMmSeeds</c>: a left-to-right seed (first <c>ceil(L/2)</c> bases exact, at most one mismatch in the rest)
        /// and a right-to-left seed (last <c>floor(L/2)</c> bases exact, exactly one mismatch in the rest); all hit ranges of one seed position / strand form one <c>QVal</c>.
        /// </summary>
        public int SeedMismatches { get; init; }

        /// <summary><c>--no-exact-upfront</c> (<c>doExactUpFront</c>, default true): false skips the exact end-to-end sweep, so exact hits are only found through the seeds (F1358).</summary>
        public bool ExactUpFront { get; init; } = true;

        /// <summary><c>--no-1mm-upfront</c> (<c>do1mmUpFront</c>, default true): false skips the one-mismatch end-to-end search (F1358). Real <c>bowtie2</c> keeps <c>do1mmMinLen</c> = 60 unused.</summary>
        public bool OneMismatchUpFront { get; init; } = true;

        internal bool KMode => ReportAll || ReportLimit is not null;

        /// <summary>Effort limits of <c>multiseedSearchWorker</c> for <c>-k</c> / <c>-a</c> (<c>streak</c>, <c>mxIter</c>, <c>mxDp</c>, <c>mxUg</c>).</summary>
        internal int EffIterations => ReportAll ? int.MaxValue : (int)Math.Min(int.MaxValue, MaxIterations + (long)((ReportLimit ?? 1) - 1) * 20);
        internal int EffDynamicPrograms => ReportAll ? int.MaxValue : (int)Math.Min(int.MaxValue, MaxDynamicPrograms + (long)((ReportLimit ?? 1) - 1) * 20);
        internal int EffUngapped => ReportAll ? int.MaxValue : (int)Math.Min(int.MaxValue, MaxUngapped + (long)((ReportLimit ?? 1) - 1) * 20);
        internal int EffMateStreak => ReportAll ? int.MaxValue : (int)Math.Min(int.MaxValue, 10 + (long)((ReportLimit ?? 1) - 1) * 10);
        internal int EffFailStreak => ReportAll ? int.MaxValue : (int)Math.Min(int.MaxValue, BaseFailStreak + (long)((ReportLimit ?? 1) - 1) * 10);

        private int BaseFailStreak => FailStreak > 0 ? FailStreak : BuiltInFailStreak;

        /// <summary><c>--tighten</c>: 0 off, 1, 2 or 3 (default 3) raise the minimum score after each alignment found.</summary>
        public int Tighten { get; init; } = 3;

        /// <summary><c>seedBoostThresh</c> (-R rounds continue only while the mean hits per seed ≥ this; default 300).</summary>
        public int SeedBoostThreshold { get; init; } = 300;

        /// <summary><c>--seed</c>: global random seed mixed into every read's seed (default 0).</summary>
        public uint GlobalSeed { get; init; }

        /// <summary>
        /// <c>--cp-min</c> (<c>cminlen</c>, default 2000): reads of at least this many bases use the checkpointed fill and the mini-fill tracer
        /// (<c>aligner_bt.cpp</c>) instead of the full-matrix backtrace. Set to <see cref="int.MaxValue"/> to disable.
        /// </summary>
        public int CheckpointMinLength { get; init; } = 2000;

        /// <summary><c>--cp-ival</c> (<c>cpow2</c>, default 4): a checkpoint every 1 &lt;&lt; this many diagonals / rows / columns (1..16).</summary>
        public int CheckpointPow2 { get; init; } = 4;

        /// <summary><c>--tri</c> (<c>doTri</c>, default false): triangular mini-fills instead of squares.</summary>
        public bool CheckpointTriangles { get; init; }

        internal void Validate()
        {
            if (SeedLength is < 1 or > 32) throw new ArgumentException("SeedLength: -L must be within [1, 32].");
            if (IntervalFunction is { } iv && (double.IsNaN(iv.Constant) || double.IsNaN(iv.Coefficient) || iv.Type is not ('C' or 'L' or 'S' or 'G')))
                throw new ArgumentException("IntervalFunction: the interval function must be of type C, L, S or G with numeric constant and coefficient.");
            if (double.IsNaN(IntervalConstant) || double.IsNaN(IntervalCoefficient ?? 0) || IntervalConstant < 0 || IntervalCoefficient < 0)
                throw new ArgumentException("IntervalConstant: the seed interval function must be non-negative.");
            if (FailStreak < 0) throw new ArgumentException("FailStreak: -D must be >= 0.");
            if (Rounds < 0) throw new ArgumentException("Rounds: -R must be >= 0.");
            if (MaxAlignments < 1) throw new ArgumentException("MaxAlignments: must be >= 1.");
            if (MaxIterations < 1 || MaxDynamicPrograms < 1 || MaxUngapped < 1) throw new ArgumentException("MaxIterations: limits must be >= 1.");
            if (MaxHalf < 0) throw new ArgumentException("MaxHalf: --dpad must be >= 0.");
            if (Tighten is < 0 or > 3) throw new ArgumentException("Tighten: must be within [0, 3].");
            if (ReportLimit is < 1) throw new ArgumentException("ReportLimit: -k must be at least 1.");
            if (SeedMismatches is < 0 or > 1) throw new ArgumentException("SeedMismatches: -N must be within [0, 1].");
            if (SeedBoostThreshold < 0) throw new ArgumentException("SeedBoostThreshold: must be >= 0.");
            if (CheckpointMinLength < 1) throw new ArgumentException("CheckpointMinLength: cminlen must be >= 1.");
            if (CheckpointPow2 is < 1 or > 16) throw new ArgumentException("CheckpointPow2: cpow2 must be within [1, 16].");
        }

        /// <summary><c>-L</c> in effect: the explicit value or the preset of the mode (<c>--sensitive-local</c> 20, <c>--sensitive</c> 22).</summary>
        internal int EffectiveSeedLength(bool local) => SeedLength ?? (local ? 20 : 22);

        /// <summary><c>-i S,C,L</c> coefficient in effect (<c>--sensitive-local</c> 0.75, <c>--sensitive</c> 1.15).</summary>
        internal double EffectiveIntervalCoefficient(bool local) => IntervalCoefficient ?? (local ? 0.75 : 1.15);

        internal int Interval(int readLength, bool local)
        {
            double v = IntervalFunction is { } f ? f.Evaluate(readLength) : IntervalConstant + EffectiveIntervalCoefficient(local) * Math.Sqrt(readLength);
            if (double.IsNaN(v) || v < 1.0) return 1;
            return v >= int.MaxValue ? int.MaxValue : (int)v;
        }
    }

    /// <summary>
    /// Bowtie 2 <c>RandomSource</c> (<c>random_source.h</c>): the Numerical-Recipes linear congruential generator
    /// <c>last = 1664525·last + 1013904223</c>; <c>nextU32</c> = <c>(last &gt;&gt; 16) ^ next last</c>.
    /// </summary>
    public sealed class Bowtie2RandomSource
    {
        private const uint A = 1664525, C = 1013904223;
        private uint _last;
        private uint _lastOff = 30;

        /// <summary>Creates a generator initialised with <paramref name="seed"/> (<c>init(seed)</c>).</summary>
        public Bowtie2RandomSource(uint seed = 0) => Init(seed);

        /// <summary>Re-initialises the stream (<c>init</c>).</summary>
        public void Init(uint seed)
        {
            _last = seed;
            _lastOff = 30;
        }

        /// <summary><c>nextU32</c>.</summary>
        public uint NextU32()
        {
            unchecked
            {
                _last = A * _last + C;
                uint ret = _last >> 16;
                _last = A * _last + C;
                ret ^= _last;
                _lastOff = 0;
                return ret;
            }
        }

        /// <summary><c>nextU64</c> (first draw in the high half).</summary>
        public ulong NextU64()
        {
            ulong first = NextU32();
            ulong second = NextU32();
            return (first << 32) | second;
        }

        /// <summary><c>nextFloat</c>: <c>(float)nextU32() / (float)0xffffffff</c> in single precision.</summary>
        public float NextFloat() => (float)NextU32() / (float)0xffffffffu;

        /// <summary><c>nextBool</c> (reads bit <c>lastOff</c> of the last state, refilling after bit 31).</summary>
        public bool NextBool()
        {
            if (_lastOff > 31) NextU32();
            uint ret = (_last >> (int)_lastOff) & 1;
            _lastOff++;
            return ret == 1;
        }
    }

    /// <summary>
    /// Per-read random seed of <c>genRandSeed</c> (<c>pat.cpp</c>): <c>(seed + 101) · 59·61·67·71·73·79·83</c>, then every base code
    /// (A0 C1 G2 T3 N4) xored at bit <c>2·(i &amp; 15)</c>, every quality character at bit <c>8·(i &amp; 3)</c>, and the read name up to the
    /// first '/' at bit <c>8·(i &amp; 3)</c>.
    /// </summary>
    /// <param name="name">Read name (the part before the first '/').</param>
    /// <param name="sequence">Read bases as sequenced.</param>
    /// <param name="qualityPhred33">Quality characters (Phred+33); null = 'I' for every base (the value Bowtie 2 assigns to FASTA reads).</param>
    /// <param name="globalSeed"><c>--seed</c>.</param>
    public static uint Bowtie2ReadSeed(string name, string sequence, string? qualityPhred33 = null, uint globalSeed = 0)
    {
        ArgumentNullException.ThrowIfNull(name);
        ArgumentNullException.ThrowIfNull(sequence);
        if (qualityPhred33 is not null && qualityPhred33.Length != sequence.Length)
            throw new ArgumentException("qualityPhred33: Quality length must equal the sequence length.");
        int slash = name.IndexOf('/');
        return BowtieReadSeed(slash < 0 ? name : name[..slash], BowtieCodes(sequence), qualityPhred33, globalSeed);
    }

    /// <summary>
    /// The name Bowtie 2 hashes into the read seed: a read without a name gets its 0-based ordinal in the input (<c>pat.cpp</c>, <c>finalize</c>:
    /// <c>if(name.empty()) name = itoa(rdid)</c>; both mates of pair <c>i</c> get <c>i</c>).
    /// </summary>
    private static string Bowtie2ReadName(string? name, int ordinal = 0) =>
        string.IsNullOrEmpty(name) ? ordinal.ToString(System.Globalization.CultureInfo.InvariantCulture) : name;

    /// <summary><c>genRandSeed</c> as Bowtie 1 applies it: the whole name (header line).</summary>
    private static uint BowtieReadSeed(string name, byte[] codes, string? qualityPhred33, uint globalSeed)
    {
        unchecked
        {
            uint rseed = (globalSeed + 101u) * 59u * 61u * 67u * 71u * 73u * 79u * 83u;
            for (int i = 0; i < codes.Length; i++)
                rseed ^= (uint)codes[i] << ((i & 15) << 1);
            for (int i = 0; i < codes.Length; i++)
            {
                uint q = qualityPhred33 is null ? (uint)'I' : qualityPhred33[i];
                rseed ^= q << ((i & 3) << 3);
            }

            for (int i = 0; i < name.Length; i++)
                rseed ^= (uint)name[i] << ((i & 3) << 3);
            return rseed;
        }
    }

    /// <summary><c>Random1toN</c> (<c>random_util.h</c>): random elements of [0, n) without replacement.</summary>
    private sealed class Bowtie2Random1toN
    {
        private const int SwaplistThresh = 128, ConversionThresh = 16;
        private const float ConversionFrac = 0.10f;
        private int _n, _cur, _thresh;
        private bool _swaplist, _converted;
        private List<int> _list = [];
        private List<int> _seen = [];

        public void Init(int n, bool withoutReplacement)
        {
            _n = n; _converted = false;
            _swaplist = n < SwaplistThresh || withoutReplacement;
            _cur = 0; _list = []; _seen = [];
            _thresh = Math.Max(ConversionThresh, (int)(ConversionFrac * n));
        }

        public void SetDone() => _cur = _n;
        public bool Inited => _n > 0;
        public bool Done => Inited && _cur >= _n;

        public int Next(Bowtie2RandomSource rnd)
        {
            if (_cur == 0 && !_converted)
            {
                if (_n == 1) { _cur = 1; return 0; }
                if (_swaplist)
                {
                    _list = new List<int>(_n);
                    for (int i = 0; i < _n; i++) _list.Add(i);
                }
            }

            if (_swaplist)
            {
                int r = _cur + (int)(rnd.NextU32() % (uint)(_n - _cur));
                if (r != _cur) (_list[_cur], _list[r]) = (_list[r], _list[_cur]);
                return _list[_cur++];
            }

            int rn;
            int seenSz = _seen.Count;
            bool again = true;
            rn = 0;
            while (again)
            {
                rn = (int)(rnd.NextU32() % (uint)_n);
                again = _seen.Contains(rn);
            }

            _seen.Add(rn);
            _cur++;
            if (_seen.Count >= _thresh && _cur < _n)
            {
                _seen.Sort();
                var list = new List<int>();
                int prev = 0;
                for (int i = 0; i <= seenSz; i++)
                {
                    for (int j = prev; j < _seen[i]; j++) list.Add(j);
                    prev = _seen[i] + 1;
                }

                for (int j = prev; j < _n; j++) list.Add(j);
                _seen = [];
                _cur = 0;
                _n = list.Count;
                _list = list;
                _converted = true;
                _swaplist = true;
            }

            return rn;
        }
    }

    /// <summary><c>EList::shufflePortion</c> (<c>nextSizeT</c> = <c>nextU64</c> on 64-bit builds).</summary>
    private static void Bowtie2ShufflePortion<T>(List<T> list, int begin, int num, Bowtie2RandomSource rnd)
    {
        if (num < 2) return;
        int left = num;
        for (int i = begin; i < begin + num - 1; i++)
        {
            int rndi = (int)(rnd.NextU64() % (ulong)left);
            if (rndi > 0) (list[i], list[i + rndi]) = (list[i + rndi], list[i]);
            left--;
        }
    }

    /// <summary>The streak loop of <c>selectByScore</c> / <c>sort1mmEe</c>: shuffles every run of equal keys of a descending list.</summary>
    private static void Bowtie2ShuffleTies<T>(List<T> buf, Func<T, long> key, Bowtie2RandomSource rnd)
    {
        int streak = 0;
        for (int i = 1; i < buf.Count; i++)
        {
            if (key(buf[i]) == key(buf[i - 1]))
            {
                if (streak == 0) streak = 1;
                streak++;
            }
            else
            {
                if (streak > 1) Bowtie2ShufflePortion(buf, i - streak, streak, rnd);
                streak = 0;
            }
        }

        if (streak > 1) Bowtie2ShufflePortion(buf, buf.Count - streak, streak, rnd);
    }

    /// <summary>
    /// Suffix array of the reference (the BWT row order of the Bowtie index; shorter-is-smaller on equal prefixes). As in <c>bowtie2-build</c>, the indexed text is the JOINED text of the
    /// reference fragments: every run of non-ACGT characters (N, IUPAC codes) is removed, so a seed can match across the removed stretch (F1913). <see cref="RefOffset"/> is
    /// <c>Ebwt::joinedToTextOff</c>: the reference offset of a joined-text offset from the fragment that holds its first character, and whether the hit straddles a fragment end.
    /// </summary>
    internal sealed class Bowtie2Index
    {
        private readonly int[] _joinedStart;
        private readonly int[] _refStart;

        public Bowtie2Index(string textUpper)
        {
            bool clean = true;
            foreach (char ch in textUpper) if (!IsUnambiguousBase(ch)) { clean = false; break; }
            if (clean)
            {
                Text = textUpper;
                _joinedStart = [0];
                _refStart = [0];
            }
            else
            {
                var sb = new System.Text.StringBuilder(textUpper.Length);
                var js = new List<int>();
                var rs = new List<int>();
                for (int i = 0; i < textUpper.Length;)
                {
                    if (!IsUnambiguousBase(textUpper[i])) { i++; continue; }
                    int start = i;
                    while (i < textUpper.Length && IsUnambiguousBase(textUpper[i])) i++;
                    js.Add(sb.Length);
                    rs.Add(start);
                    sb.Append(textUpper, start, i - start);
                }

                Text = sb.ToString();
                _joinedStart = [.. js];
                _refStart = [.. rs];
            }

            Sa = BuildSuffixArray(Text);
        }

        public string Text { get; }
        public int[] Sa { get; }

        /// <summary>The bounds [start, end) in the joined text of the unambiguous stretches.</summary>
        public IEnumerable<(int Start, int End)> Fragments =>
            _joinedStart.Select((start, i) => (start, i + 1 < _joinedStart.Length ? _joinedStart[i + 1] : Text.Length));

        /// <summary>
        /// <c>Ebwt::joinedToTextOff</c> for the hit of <paramref name="qlen"/> characters at joined-text offset <paramref name="joinedPos"/>: the reference offset of its first character.
        /// <paramref name="straddled"/> is set when the hit runs past the end of its fragment; with <paramref name="rejectStraddle"/> (the end-to-end modes) such a hit is rejected (-1).
        /// </summary>
        public int RefOffset(int joinedPos, int qlen, bool rejectStraddle, out bool straddled)
        {
            int lo = 0, hi = _joinedStart.Length - 1;
            while (lo < hi)
            {
                int mid = (lo + hi + 1) >> 1;
                if (_joinedStart[mid] <= joinedPos) lo = mid; else hi = mid - 1;
            }

            int upper = lo == _joinedStart.Length - 1 ? Text.Length : _joinedStart[lo + 1];
            straddled = joinedPos + qlen > upper;
            return straddled && rejectStraddle ? -1 : _refStart[lo] + (joinedPos - _joinedStart[lo]);
        }

        /// <summary>The suffix array of the joined text, with the end of the text ordering after every base (R29a, checked against bowtie2 2.5.2: the order decides which of
        /// equally good hits the seeded row sampling picks).</summary>
        private static int[] BuildSuffixArray(string s)
        {
            int n = s.Length;
            if (n == 0) return [];
            var sa = new int[n];
            var rank = new int[n];
            var tmp = new int[n];
            for (int i = 0; i < n; i++) { sa[i] = i; rank[i] = s[i]; }
            for (int k = 1; k < 2 * n + 2; k <<= 1)
            {
                int kk = k;
                int Second(int i) => i + kk < n ? rank[i + kk] : int.MaxValue;
                Array.Sort(sa, (a, b) =>
                {
                    int c = rank[a].CompareTo(rank[b]);
                    return c != 0 ? c : Second(a).CompareTo(Second(b));
                });
                tmp[sa[0]] = 0;
                for (int i = 1; i < n; i++)
                    tmp[sa[i]] = tmp[sa[i - 1]] + (rank[sa[i]] != rank[sa[i - 1]] || Second(sa[i]) != Second(sa[i - 1]) ? 1 : 0);
                Array.Copy(tmp, rank, n);
                if (n == 0 || rank[sa[n - 1]] == n - 1) break;
            }

            return sa;
        }

        /// <summary>Rows [lo, hi) whose suffixes start with <paramref name="pattern"/>.</summary>
        public (int Lo, int Hi) Range(ReadOnlySpan<char> pattern)
        {
            int m = pattern.Length;
            int a = 0, b = Sa.Length;
            while (a < b)
            {
                int mid = (a + b) / 2;
                if (CompareSuffix(Sa[mid], pattern) < 0) a = mid + 1; else b = mid;
            }

            int lo = a;
            b = Sa.Length;
            while (a < b)
            {
                int mid = (a + b) / 2;
                if (CompareSuffix(Sa[mid], pattern) <= 0) a = mid + 1; else b = mid;
            }

            return (lo, a);

            int CompareSuffix(int start, ReadOnlySpan<char> p)
            {
                int available = Math.Min(m, Text.Length - start);
                int c = Text.AsSpan(start, available).SequenceCompareTo(p[..available]);
                return c != 0 || available == m ? c : 1; // a suffix that ends inside the pattern orders after its extensions
            }
        }
    }

    private static bool AllAcgt(ReadOnlySpan<char> s)
    {
        foreach (char c in s) if (!IsUnambiguousBase(c)) return false;
        return true;
    }

    private sealed class HeuristicSeedHit
    {
        public bool Fw;
        public int OffIdx, ReadOffset, SeedLen, Lo, Hi, Left, Right;
        /// <summary>Elements of all ranges of this seed position / strand (<c>QVal::numElts</c>); equals <see cref="Size"/> with <c>-N 0</c>, where a seed has one range.</summary>
        public int QSize;
        public int Size => Hi - Lo;
    }

    private sealed class HeuristicSatPos
    {
        public HeuristicSeedHit Hit = null!;
        public int Row0;
        public int Count;
        public readonly Bowtie2Random1toN Rand = new();
    }

    private sealed class HeuristicEeHit
    {
        public bool Fw;
        public int Top, Width, Score;
        public readonly Bowtie2Random1toN Rand = new();
    }

    private enum ExtendResult { Exhausted, PolicyFulfilled, PerfectScore, SoftLimit, HardLimit }

    /// <summary>State of one read's search (the per-read part of <c>SwDriver</c>, <c>AlnSinkWrap</c> and <c>PerReadMetrics</c>).</summary>
    /// <summary>The <c>PerReadMetrics</c> counters the hard limits read (<c>prm.reset()</c> once per read or read pair): seed-extension loop iterations, extension and mate-rescue DPs, ungapped extensions.</summary>
    private sealed class HeuristicEffort
    {
        public int ExIters, ExDps, MateDps, ExUgs;
    }

    private sealed class HeuristicRead
    {
        public required string Read, Rc;
        public required int[] PenFw, PenRc;
        public required int L;
        public int MinSc, MinScOrig;
        public int Perfect;
        /// <summary><c>--ma</c> in effect (0 end-to-end, 2 local) and whether the search is local.</summary>
        public int Bonus;
        public bool Local;
        /// <summary><c>--nofw</c>: the forward strand of the read is not aligned (single-end search).</summary>
        public bool NoFw;
        /// <summary><c>--norc</c> for one mate of a pair (<c>norc[mate]</c> of <c>bt2_search.cpp</c>); the single-end path uses the <c>bothStrands</c> argument instead.</summary>
        public bool NoRc;
        public int FailStreak;
        public HeuristicPair? Pair;
        public int Mate;
        public uint Seed;
        public required Bowtie2RandomSource Rnd;
        public readonly List<GappedHit> Alns = [];
        public int? Best, Best2;
        public readonly List<(bool Fw, long Lo, long Hi)> Seen = [];
        /// <summary><c>SwDriver::redAnchor_</c>: cells of the anchor alignments; one set for both mates of a pair.</summary>
        public HashSet<long> RedCells = [];
        /// <summary>The effort counters; one object for both mates of a pair.</summary>
        public HeuristicEffort Effort = new();
        public int NSeeds;
        /// <summary><c>SwDriver::seedExRangeFw_/Rc_</c> of this read (cleared by <c>nextRead</c>, kept across the re-seed rounds): extended boundaries (5' offset, length, range size) of the seed hits already processed.</summary>
        public readonly List<(int Off, int Len, int Sz)> ExRangeFw = [], ExRangeRc = [];
    }

    private static readonly System.Runtime.CompilerServices.ConditionalWeakTable<PlacementContext, Bowtie2Index> HeuristicIndices = new();

    private static GappedHit? PlaceReadHeuristic(
        PlacementContext ctx, string read, IReadOnlyList<byte>? phred, string? readName, int minOverlap, bool bothStrands,
        bool excludeMultiMapped, int minMapq, ReadPlacementOptions o, out int? secondBest, out int mapq)
    {
        secondBest = null; mapq = 0;
        var outcome = PlaceReadHeuristicAll(ctx, read, phred, readName, bothStrands, o);
        if (outcome is null) return null;
        var best = outcome.Selected[0];
        secondBest = outcome.SecondBest;
        mapq = outcome.Mapq;
        if (best.Matches < minOverlap) return null;
        if (excludeMultiMapped && secondBest == best.Score) return null;
        if (mapq < minMapq) return null;
        return best;
    }

    /// <summary>Result of one read's heuristic search: the alignments reported in SAM order (first = primary), the second-best score (<c>XS:i</c>) and the primary's MAPQ.</summary>
    private sealed record HeuristicOutcome(List<GappedHit> Selected, int? SecondBest, int Mapq, uint Seed, string Read, string Rc, int TotalFound);

    /// <summary>
    /// <c>ReportingState::done</c> for the single-end read: <c>-k</c> stops at the k-th alignment, <c>-a</c> never, the default <c>-M 50</c> mode when more than <c>mhits</c> alignments were found.
    /// </summary>
    private static bool PolicyDone(HeuristicRead st, Bowtie2SearchOptions h)
    {
        if (h.ReportAll) return false;
        if (h.ReportLimit is { } k) return st.Alns.Count >= k;
        return st.Alns.Count > h.MaxAlignments;
    }

    private static HeuristicOutcome? PlaceReadHeuristicAll(
        PlacementContext ctx, string read, IReadOnlyList<byte>? phred, string? readName, bool bothStrands, ReadPlacementOptions o)
    {
        var h = o.EffectiveHeuristic!;
        h.Validate();
        bool local = o.IsLocal;
        int bonus = o.EffectiveMatchBonus;
        int L = read.Length;
        if (L == 0 || ctx.Upper.Length == 0) return null;
        string fwd = SequenceExtensions.ToUpperAscii(read);
        var index = HeuristicIndices.GetValue(ctx, c => new Bowtie2Index(c.Upper));
        var penFw = new int[L];
        for (int i = 0; i < L; i++)
            penFw[i] = BowtieMismatchPenalty(phred is null || o.IgnoreQualities ? BowtieConstantQuality : phred[i], o.MaxMismatchPenalty, o.MinMismatchPenalty);
        int minsc = o.MinScore(L);
        int nCeil = o.NCeilFor(L);
        int ns = fwd.Count(c => !IsUnambiguousBase(c));
        long perfectScore = o.PerfectScore(L);
        if (L < 2 || ns > nCeil || perfectScore < minsc) return null; // Scoring::scoreFilter: rdlen * match(30) >= minsc (always true end-to-end)

        string quality33 = phred is null ? new string('I', L) : new string(phred.Select(q => (char)(q + 33)).ToArray());
        uint seed = Bowtie2ReadSeed(readName ?? "", fwd, quality33, h.GlobalSeed);
        var st = new HeuristicRead
        {
            Read = fwd, Rc = ReverseComplement(fwd), PenFw = penFw, PenRc = penFw.Reverse().ToArray(), L = L, MinSc = minsc, MinScOrig = minsc, Perfect = (int)perfectScore,
            Rnd = new Bowtie2RandomSource(seed), FailStreak = h.EffFailStreak, Bonus = bonus, Local = local, NoFw = h.NoForward,
        };
        int interval = h.Interval(L, local);
        int nrounds = Math.Min(h.Rounds, interval);
        bool done = false;
        bool acgt = AllAcgt(fwd);

        // exact end-to-end sweep
        var fwr = h.ExactUpFront && acgt && !h.NoForward ? index.Range(fwd) : (0, 0);
        var rcr = h.ExactUpFront && acgt && bothStrands ? index.Range(st.Rc) : (0, 0);
        if (fwr.Item2 - fwr.Item1 + (rcr.Item2 - rcr.Item1) > 0)
        {
            var ret = ExtendEndToEnd(index, st, o, h, ctx, [(true, fwr), (false, rcr)], []);
            done = ret is ExtendResult.PerfectScore or ExtendResult.HardLimit || (ret == ExtendResult.PolicyFulfilled && PolicyDone(st, h));
        }

        if (!done && st.MinSc == st.Perfect) done = true;

        // 1-mismatch end-to-end
        if (!done && h.OneMismatchUpFront)
        {
            var mm1 = OneMismatchHits(index, st, bothStrands, o.NPenalty);
            if (mm1.Count > 0)
            {
                var ret = ExtendEndToEnd(index, st, o, h, ctx, [], mm1);
                done = ret is ExtendResult.PerfectScore or ExtendResult.HardLimit || (ret == ExtendResult.PolicyFulfilled && PolicyDone(st, h));
                if (!done && st.MinSc == st.Perfect) done = true;
            }
        }

        // multiseed rounds
        for (int roundi = 0; roundi < nrounds && !done; roundi++) // nrounds = min(-R, interval): later rounds do nothing
        {
            if (interval <= roundi) continue;
            int offset = interval * roundi / nrounds;
            if (offset > 0 && h.EffectiveSeedLength(local) + offset > L) continue;
            var hits = SeedHits(index, st, h, offset, interval, bothStrands);
            if (hits.Count == 0) break;
            RankSeedHits(hits, st, h.ReportAll);
            var ret = ExtendSeeds(index, st, o, h, ctx, hits);
            if (ret is ExtendResult.PerfectScore or ExtendResult.HardLimit) done = true;
            else if (ret == ExtendResult.PolicyFulfilled && PolicyDone(st, h)) done = true;
            if (!done)
            {
                long tot = 0;
                var groupsSeen = new HashSet<(bool, int)>();
                foreach (var hit in hits) { tot += hit.Size; groupsSeen.Add((hit.Fw, hit.OffIdx)); }
                if ((ulong)(tot / groupsSeen.Count) < (ulong)h.SeedBoostThreshold) done = true; // numElts_ / nonzTot_: one QVal per seed position and strand
            }
        }

        if (st.Alns.Count == 0) return null;

        // AlnSinkWrap::finishRead -> selectByScore (descending (score, index), equal-score streaks shuffled)
        var buf = Enumerable.Range(0, st.Alns.Count).OrderByDescending(i => st.Alns[i].Score).ThenByDescending(i => i).ToList();
        Bowtie2ShuffleTies(buf, i => st.Alns[i].Score, st.Rnd);
        int num = 1;
        if (h.ReportAll) num = buf.Count;                                  // ReportingState::getReport: min(nunpair, khits)
        else if (h.ReportLimit is { } kk) num = Math.Min(buf.Count, kk);
        var selected = new List<GappedHit>(num);
        for (int si = 0; si < num; si++)
        {
            var hit = st.Alns[buf[si]];
            NormalizeGapsLeft(hit, hit.Reverse ? st.Rc : st.Read, ctx.Upper);
            selected.Add(hit);
        }

        var best = selected[0];
        int? secondBest = buf.Count > 1 ? st.Alns[buf[1]].Score : null;
        // BowtieMapq2: a non-primary record and (when -M is off, `!flags.canMax()`) a primary one without a second-best alignment and not exhaustively searched get 255.
        int mapq = h.KMode && secondBest is null ? 255 : BowtieMapq2(best.Score, secondBest, L, o);
        return new HeuristicOutcome(selected, secondBest, mapq, seed, st.Read, st.Rc, buf.Count);
    }

    private static GappedHit UngappedHit(string oriented, bool fw, int[] pen, string reference, int start, int penaltyN, int bonus)
    {
        var hit = new GappedHit { Reverse = !fw, RefStart = start, RefEnd = start + oriented.Length };
        int s = 0;
        for (int r = 0; r < oriented.Length; r++)
        {
            char a = oriented[r], b = reference[start + r];
            hit.Cells.Add((r, start + r));
            if (!IsUnambiguousBase(a) || !IsUnambiguousBase(b)) { s -= penaltyN; hit.NColumns++; }
            else if (a != b) s -= pen[r];
            else { hit.Matches++; s += bonus; }
        }

        hit.Score = s;
        hit.Ops.Add(('M', oriented.Length));
        return hit;
    }

    /// <summary>
    /// <c>SeedAligner::oneMmSearch</c> (aligner_seed.cpp, 1-mismatch end-to-end hits, <c>rep1mm</c> only): the Hamming-1 neighbours of the read in the order of
    /// <c>hits.add1mmEe</c>. Per strand (forward read, then reverse complement) the BWT is walked twice: the forward index right to left, where the near half
    /// (the last <c>len/2</c> bases) must match exactly and the mismatch is in the far half, i.e. positions <c>ceil(len/2)-1 ... 0</c> in descending order;
    /// then the mirror index left to right (near half = the first <c>ceil(len/2)</c> bases), positions <c>ceil(len/2) ... len-1</c> ascending. At a position the
    /// substituted base runs A, C, G, T. A read with exactly one N has the N as its mismatch (an N in the near half skips the pass); more Ns give no hit.
    /// The result feeds <c>sort1mmEe</c> (<c>std::stable_sort</c> by score, then the tie shuffle), so this order is the order of the shuffled ties.
    /// </summary>
    private static List<(bool Fw, int Lo, int Hi, int Score)> OneMismatchHits(Bowtie2Index index, HeuristicRead st, bool bothStrands, int nPenalty)
    {
        var res = new List<(bool, int, int, int)>();
        int ns = st.Read.Count(c => !IsUnambiguousBase(c));
        if (ns > 1) return res;
        int half = (st.L + 1) / 2; // ceil(len / 2)
        for (int strand = 0; strand < (bothStrands ? 2 : 1); strand++)
        {
            bool fw = strand == 0;
            if (fw && st.NoFw || !fw && st.NoRc) continue;
            char[] q = (fw ? st.Read : st.Rc).ToCharArray();
            var pens = fw ? st.PenFw : st.PenRc;
            for (int pass = 0; pass < 2; pass++)
            {
                // pass 0: positions half-1 .. 0 (forward index, the near half is the last len/2 bases); pass 1: positions half .. len-1
                if (pass == 0 && q.AsSpan(half).ToArray().Any(c => !IsUnambiguousBase(c))) continue;
                if (pass == 1 && q.AsSpan(0, half).ToArray().Any(c => !IsUnambiguousBase(c))) continue;
                for (int k = 0; k < (pass == 0 ? half : st.L - half); k++)
                {
                    int i = pass == 0 ? half - 1 - k : half + k;
                    bool isN = !IsUnambiguousBase(q[i]);
                    if (ns == 1 && !isN) continue; // the single N is the mismatch
                    int pen = isN ? -nPenalty : -pens[i];
                    int sc = (st.L - 1) * st.Bonus + pen; // (len - 1) * match + sc.score(rdc, 1 << j, q)
                    // --local: the end-to-end alignment must stay above 0 on both flanks of the mismatch (locscore_fw / locscore_bw of oneMmSearch)
                    if (st.Local && !(i * st.Bonus + pen > 0 && (st.L - 1 - i) * st.Bonus + pen > 0)) continue;
                    if (sc < st.MinSc) continue;
                    char orig = q[i];
                    foreach (char b in "ACGT")
                    {
                        if (b == orig) continue;
                        q[i] = b;
                        var (lo, hi) = index.Range(q);
                        if (hi > lo) res.Add((fw, lo, hi, sc));
                    }

                    q[i] = orig;
                }
            }
        }

        return res;
    }

    private static bool DiagSeen(HeuristicRead st, bool fw, long d)
    {
        foreach (var (f, lo, hi) in st.Seen)
            if (f == fw && lo <= d && d < hi) return true;
        return false;
    }

    /// <summary><c>AlnSinkWrap::report</c> + <c>ReportingState</c> + the <c>--tighten</c> block of <c>extendSeeds</c>; true = policy fulfilled.</summary>
    private static bool ReportAlignment(HeuristicRead st, Bowtie2SearchOptions h, GappedHit aln)
    {
        st.Alns.Add(aln);
        foreach (long key in RedundancyKeys(aln)) st.RedCells.Add(key);
        int sc = aln.Score;
        if (st.Best is null || sc > st.Best) { st.Best2 = st.Best; st.Best = sc; }
        else if (st.Best2 is null || sc > st.Best2) st.Best2 = sc;
        bool done = PolicyDone(st, h);
        if (!h.KMode && h.Tighten > 0 && st.Best2 is { } b2) // msink->Mmode(): -k / -a switch the -M score tightening off
        {
            int b = st.Best!.Value, minsc = st.MinSc;
            if (h.Tighten == 1)
            {
                if (b >= minsc)
                {
                    minsc = b;
                    if (minsc < st.Perfect && b == b2) minsc++;
                }
            }
            else if (h.Tighten == 2)
            {
                if (b2 >= minsc)
                {
                    minsc = b2;
                    if (minsc < st.Perfect) minsc++;
                }
            }
            else
            {
                int diff = b - b2;
                int bot = b2 + diff * 3 / 4;
                if (bot >= minsc)
                {
                    minsc = bot;
                    if (minsc < st.Perfect) minsc++;
                }
            }

            st.MinSc = minsc;
        }

        return done;
    }

    private static bool RedundantAln(HeuristicRead st, GappedHit aln)
    {
        foreach (long key in RedundancyKeys(aln))
            if (st.RedCells.Contains(key)) return true;
        return false;
    }

    /// <summary><c>eeSaTups</c> + the end-to-end pass of <c>extendSeeds</c> (exact hits first in random strand order, then 1-mismatch hits).</summary>
    private static ExtendResult ExtendEndToEnd(
        Bowtie2Index index, HeuristicRead st, ReadPlacementOptions o, Bowtie2SearchOptions h, PlacementContext ctx,
        (bool Fw, (int Lo, int Hi) Range)[] exact, List<(bool Fw, int Lo, int Hi, int Score)> mm1)
    {
        var rnd = st.Rnd;
        st.Pair?.EntryTighten(st, h);
        int maxelt = h.EffIterations;
        var sats = new List<HeuristicEeHit>();
        int nelt = 0;
        bool done = false;
        long tot = 0;
        foreach (var e in exact) tot += e.Range.Hi - e.Range.Lo;
        if (tot > 0)
        {
            long rn = rnd.NextU32() % (uint)tot;
            bool fwFirst = rn < exact[0].Range.Hi - exact[0].Range.Lo;
            for (int fwi = 0; fwi < 2 && !done; fwi++)
            {
                bool fw = (fwi == 0) == fwFirst;
                var hit = fw ? exact[0].Range : exact[1].Range;
                if (hit.Hi <= hit.Lo) continue;
                AddEeRanges(sats, fw, hit.Lo, hit.Hi, st.Perfect, ref nelt, maxelt, rnd, ref done, h.ReportAll); // exact hit score = len * match bonus
            }
        }

        if (!done && mm1.Count > 0)
        {
            var list = mm1.OrderByDescending(x => x.Score).ToList();
            Bowtie2ShuffleTies(list, x => x.Score, rnd);
            foreach (var hit in list)
            {
                if (done) break;
                AddEeRanges(sats, hit.Fw, hit.Lo, hit.Hi, hit.Score, ref nelt, maxelt, rnd, ref done, h.ReportAll);
            }
        }

        int eeFail = 0;
        var mateStreaks = new int[sats.Count];
        for (int si = 0; si < sats.Count; si++)
        {
            var sp = sats[si];
            if (sp.Score < st.MinSc) return ExtendResult.PerfectScore;
            while (!sp.Rand.Done)
            {
                if (st.MinSc == st.Perfect)
                {
                    if (sp.Score < st.Perfect) return ExtendResult.PerfectScore;
                }
                else if (sp.Score < st.MinSc) break;
                if (st.Effort.ExDps >= h.EffDynamicPrograms || st.Effort.MateDps >= h.EffDynamicPrograms || st.Effort.ExIters >= h.EffIterations || st.Effort.ExUgs >= h.EffUngapped) return ExtendResult.HardLimit;
                if (st.Pair is not null)
                {
                    if (eeFail >= st.FailStreak) return ExtendResult.SoftLimit; // eeMode && prm.nEeFail >= maxEeStreak
                    if (mateStreaks[si] >= h.EffMateStreak) { sp.Rand.SetDone(); break; }      // mateStreaks_[i] >= maxMateStreak: this range is done
                }

                st.Effort.ExIters++;
                int elt = sp.Rand.Next(rnd);
                int toff = index.RefOffset(index.Sa[sp.Top + elt], st.L, true, out _);
                if (toff < 0) continue; // joinedToTextOff(eeMode = true): a hit straddling a fragment end (a removed N stretch) is rejected
                long diagonal = toff + ctx.SequenceBounds(toff).Key;
                if (DiagSeen(st, sp.Fw, diagonal)) continue;
                st.Seen.Add((sp.Fw, diagonal, diagonal + 1));
                if (toff + st.L > ctx.Upper.Length) continue;
                var aln = UngappedHit(sp.Fw ? st.Read : st.Rc, sp.Fw, sp.Fw ? st.PenFw : st.PenRc, ctx.Upper, toff, o.NPenalty, st.Bonus);
                if (st.Pair is not null) eeFail++; // nEeFail++: failed until proven successful
                if (RedundantAln(st, aln))
                {
                    if (st.Pair is not null) mateStreaks[si]++;
                    continue;
                }

                if (st.Pair is { } pairEe)
                {
                    if (pairEe.Anchor(st, aln, o, h, ctx) == AnchorResult.Policy) return ExtendResult.PolicyFulfilled;
                    if (pairEe.LastConcordant) { eeFail = 0; mateStreaks[si] = 0; }
                    else mateStreaks[si]++;
                    continue;
                }

                if (ReportAlignment(st, h, aln)) return ExtendResult.PolicyFulfilled;
            }
        }

        return ExtendResult.Exhausted;
    }

    private static void AddEeRanges(
        List<HeuristicEeHit> sats, bool fw, int lo, int hi, int score, ref int nelt, int maxelt, Bowtie2RandomSource rnd, ref bool done, bool all)
    {
        int[] tops = [lo, 0], bots = [hi, 0];
        int width = hi - lo;
        if ((long)nelt + width > maxelt)
        {
            int trim = (int)((long)nelt + width - maxelt);
            int rn = (int)(rnd.NextU32() % (uint)width);
            int newwidth = width - trim;
            if (lo + rn + newwidth > hi)
            {
                tops[0] = lo + rn; bots[0] = hi;
                tops[1] = lo; bots[1] = lo + newwidth - (bots[0] - tops[0]);
            }
            else
            {
                tops[0] = lo + rn; bots[0] = tops[0] + newwidth;
            }
        }

        for (int k = 0; k < 2 && !done; k++)
        {
            if (bots[k] <= tops[k]) break;
            int w = bots[k] - tops[k];
            var e = new HeuristicEeHit { Fw = fw, Top = tops[k], Width = w, Score = score };
            e.Rand.Init(w, all);
            sats.Add(e);
            nelt += w;
            if (nelt >= maxelt) done = true;
        }
    }

    /// <summary>
    /// <c>SeedAligner::instantiateSeeds</c> + <c>searchAllSeeds</c>: exact seed search (<c>-N 0</c>, <c>Seed::zeroMmSeeds</c>) or, with <see cref="Bowtie2SearchOptions.SeedMismatches"/> = 1,
    /// the half-and-half one-mismatch search (<c>Seed::oneMmSeeds</c>, <see cref="OneMismatchSeedRanges"/>). Every non-empty range of a seed position and strand is returned as one entry;
    /// <see cref="HeuristicSeedHit.QSize"/> is the element total of the position / strand (the <c>QVal</c>).
    /// </summary>
    private static List<HeuristicSeedHit> SeedHits(
        Bowtie2Index index, HeuristicRead st, Bowtie2SearchOptions h, int off, int per, bool bothStrands)
    {
        int L = st.L, sl = h.EffectiveSeedLength(st.Local);
        int nseeds = 1;
        if (L - off > sl) nseeds += (L - off - sl) / per;
        st.NSeeds = nseeds;
        int n = Math.Min(sl, L);
        var res = new List<HeuristicSeedHit>();
        for (int fwi = 0; fwi < (bothStrands ? 2 : 1); fwi++)
        {
            bool fw = fwi == 0;
            if (fw && st.NoFw || !fw && st.NoRc) continue;
            for (int i = 0; i < nseeds; i++)
            {
                int depth = i * per + off;
                if (depth + n > L) continue;
                string w = st.Read.Substring(depth, n);
                string seq = fw ? w : ReverseComplement(w);
                int first = res.Count;
                if (h.SeedMismatches == 0)
                {
                    if (!AllAcgt(seq)) continue;
                    var (lo, hi) = index.Range(seq);
                    if (hi > lo) res.Add(new HeuristicSeedHit { Fw = fw, OffIdx = i, ReadOffset = depth, SeedLen = n, Lo = lo, Hi = hi });
                }
                else
                {
                    foreach (var (lo, hi) in OneMismatchSeedRanges(index, seq))
                        res.Add(new HeuristicSeedHit { Fw = fw, OffIdx = i, ReadOffset = depth, SeedLen = n, Lo = lo, Hi = hi });
                }

                int total = 0;
                for (int k = first; k < res.Count; k++) total += res[k].Size;
                for (int k = first; k < res.Count; k++) res[k].QSize = total;
            }
        }

        return res;
    }

    /// <summary>
    /// The suffix-array ranges <c>SeedAligner::searchSeedBi</c> finds for the two <c>Seed::oneMmSeeds</c> strategies of one seed sequence (<paramref name="seq"/> as it aligns to the Watson strand;
    /// <c>Seed::instantiate</c>, <c>aligner_seed.cpp</c>): <b>left-to-right</b> (zone 0 = first <c>ceil(n/2)</c> positions exact, zone 1 = the rest with <c>mmBased(1)</c>, i.e. exact or one mismatch) and
    /// <b>right-to-left</b> (zone 0 = last <c>floor(n/2)</c> positions exact, zone 1 = the rest with <c>mmBased(1)</c> and <c>mmsCeil = 0</c>, i.e. exactly one mismatch). An <c>N</c> in the seed is
    /// charged to the zone's single mismatch at instantiation (<c>Constraint::chargeN</c>): in zone 0 the strategy does not instantiate, a second <c>N</c> disqualifies it, and an <c>N</c> in zone 1 is
    /// the mismatch (all four bases tried, everything else exact). A mismatch tries the three other bases (<c>j != c</c>) whose range is non-empty. The two strategies find disjoint strings.
    /// </summary>
    internal static List<(int Lo, int Hi)> OneMismatchSeedRanges(Bowtie2Index index, string seq)
    {
        var res = new List<(int, int)>();
        int n = seq.Length;
        int ns = 0;
        for (int i = 0; i < n; i++) if (!IsUnambiguousBase(seq[i])) ns++;
        if (ns > 1) return res;
        var q = seq.ToCharArray();
        for (int strategy = 0; strategy < 2; strategy++)
        {
            bool ltr = strategy == 0;
            int zone0 = ltr ? (n + 1) / 2 : n / 2;                       // positions in zone 0 (exact)
            bool InZone0(int pos) => ltr ? pos < zone0 : pos >= n - zone0;
            int nPos = -1;
            for (int i = 0; i < n; i++) if (!IsUnambiguousBase(q[i])) nPos = i;
            if (nPos >= 0 && InZone0(nPos)) continue;                    // N cannot be charged in an exact zone: the seed is not instantiated
            if (nPos >= 0)
            {
                // the N is the zone's mismatch: all four bases at that position, everything else exact
                foreach (char b in "ACGT")
                {
                    q[nPos] = b;
                    var (lo, hi) = index.Range(q);
                    if (hi > lo) res.Add((lo, hi));
                }

                q[nPos] = 'N';
                continue;
            }

            if (ltr)
            {
                var (elo, ehi) = index.Range(q);
                if (ehi > elo && !LostAtTextEnd(index, q, elo)) res.Add((elo, ehi)); // zero mismatches: reported at the end of zone 1 (acceptable: mms <= MAX)
            }

            for (int pos = 0; pos < n; pos++)
            {
                if (InZone0(pos)) continue;
                char orig = q[pos];
                foreach (char b in "ACGT")
                {
                    if (b == orig) continue;
                    q[pos] = b;
                    var (lo, hi) = index.Range(q);
                    if (hi > lo) res.Add((lo, hi));
                }

                q[pos] = orig;
            }
        }

        return res;
    }

    /// <summary>
    /// <c>searchSeedBi</c> in single-row mode inside a zone with an unused mismatch (F6210): <c>mapLF1(ntop, tloc)</c> takes the row by reference and moves it, and the exact
    /// extension that follows, <c>mapLF1(ntop, tloc, c)</c>, rejects <c>ntop == _zOff</c>. Left to right, the last step lands on the mirror-index row of position 0 when the
    /// match ends the joined text, so that exact hit is lost whenever only one row matches the seed without its last base.
    /// </summary>
    private static bool LostAtTextEnd(Bowtie2Index index, char[] seed, int lo)
    {
        if (seed.Length < 2 || index.Sa[lo] + seed.Length != index.Text.Length) return false;
        var (plo, phi) = index.Range(seed.AsSpan(0, seed.Length - 1).ToArray());
        return phi - plo == 1;
    }

    /// <summary>
    /// <c>SeedResults::rankSeedHits</c> (the draws matter only for the random stream; the order is re-sorted by <c>prioritizeSATups</c>). The ranking is over seed positions / strands
    /// (<c>QVal</c>, element total <see cref="HeuristicSeedHit.QSize"/>); the ranges of a position follow its rank. With <paramref name="all"/> (<c>-a</c>, <c>msinkwrap.allHits()</c>) no random number is drawn:
    /// offsets 1 .. n-1 (forward then reverse complement each), then offset 0 forward, then offset 0 reverse complement.
    /// </summary>
    private static void RankSeedHits(List<HeuristicSeedHit> hits, HeuristicRead st, bool all = false)
    {
        var groups = new Dictionary<(bool, int), List<HeuristicSeedHit>>();
        foreach (var hit in hits)
        {
            if (!groups.TryGetValue((hit.Fw, hit.OffIdx), out var g)) groups[(hit.Fw, hit.OffIdx)] = g = [];
            g.Add(hit);
        }

        int nonz = groups.Count, numOffs = st.NSeeds;
        var ranked = new List<HeuristicSeedHit>();
        if (all)
        {
            for (int i = 1; i < numOffs; i++)
                for (int fwi = 0; fwi < 2; fwi++)
                    if (groups.TryGetValue((fwi == 0, i), out var g)) ranked.AddRange(g);
            if (groups.TryGetValue((true, 0), out var g0)) ranked.AddRange(g0);
            if (groups.TryGetValue((false, 0), out var g1)) ranked.AddRange(g1);
        }
        else
        {
            var sorted = new HashSet<(bool, int)>();
            int rankedGroups = 0;
            while (rankedGroups < nonz)
            {
                long minsz = long.MaxValue;
                int minidx = 0;
                bool minfw = true;
                bool rb = st.Rnd.NextBool();
                for (int fwi = 0; fwi < 2; fwi++)
                {
                    bool fw = fwi == (rb ? 1 : 0);
                    int i = (int)(st.Rnd.NextU32() % (uint)numOffs);
                    for (int ii = 0; ii < numOffs; ii++)
                    {
                        if (groups.TryGetValue((fw, i), out var g) && !sorted.Contains((fw, i)) && g[0].QSize < minsz)
                        {
                            minsz = g[0].QSize; minidx = i; minfw = fw;
                        }

                        if (++i == numOffs) i = 0;
                    }
                }

                sorted.Add((minfw, minidx));
                ranked.AddRange(groups[(minfw, minidx)]);
                rankedGroups++;
            }
        }

        hits.Clear();
        hits.AddRange(ranked);
    }

    /// <summary>
    /// Character every row of the range must show for <c>SwDriver::extend</c> to continue: the read's own base, or, for a read <c>N</c> (<c>rdc = 4</c>), the one character all rows agree on
    /// (<c>(nonz != rdc &amp;&amp; rdc &lt;= 3)</c> never breaks for an <c>N</c>; only a split or a shrinking range does).
    /// </summary>
    private static char RefCharToMatch(char readChar, char firstRowChar) => IsUnambiguousBase(readChar) ? readChar : firstRowChar;

    /// <summary><c>SwDriver::extend</c>: exact extension of the whole SA range on both sides while every row keeps the read's base.</summary>
    private static void ExtensionLengths(Bowtie2Index index, HeuristicRead st, HeuristicSeedHit hit, bool rightExtension = true)
    {
        string read = hit.Fw ? st.Read : st.Rc;
        int L = st.L;
        int off = hit.Fw ? hit.ReadOffset : L - hit.ReadOffset - hit.SeedLen;
        string t = index.Text;
        int nl = 0, left = off;
        while (left > 0 && nl < 255)
        {
            char c = read[off - 1 - nl];
            bool ok = true;
            for (int r = hit.Lo; r < hit.Hi && ok; r++)
            {
                int q = index.Sa[r] - 1 - nl;
                ok = q >= 0 && IsUnambiguousBase(t[q]) && t[q] == RefCharToMatch(c, t[index.Sa[hit.Lo] - 1 - nl]);
            }

            if (!ok) break;
            nl++; left--;
        }

        int nr = 0, right = L - hit.SeedLen - off;
        while (rightExtension && right > 0 && nr < 255) // `lim > 0 && ebwtBw != NULL`: the mirror index is loaded only when -N > 0 or the 1-mismatch up-front search is on
        {
            char c = read[off + hit.SeedLen + nr];
            bool ok = true;
            for (int r = hit.Lo; r < hit.Hi && ok; r++)
            {
                int q = index.Sa[r] + hit.SeedLen + nr;
                ok = q < t.Length && IsUnambiguousBase(t[q]) && t[q] == RefCharToMatch(c, t[index.Sa[hit.Lo] + hit.SeedLen + nr]);
            }

            if (!ok) break;
            nr++; right--;
        }

        hit.Left = nl; hit.Right = nr;
    }

    /// <summary><c>prioritizeSATupsRands</c> + the seed branch of <c>SwDriver::extendSeeds</c>.</summary>
    private static ExtendResult ExtendSeeds(
        Bowtie2Index index, HeuristicRead st, ReadPlacementOptions o, Bowtie2SearchOptions h, PlacementContext ctx, List<HeuristicSeedHit> hits)
    {
        const int nsm = 5;
        var rnd = st.Rnd;
        st.Pair?.EntryTighten(st, h);
        // `minsc == perfectScore` (paired: under msink->Mmode()) returns before prioritizeSATups, which draws random numbers (F6207)
        if (st.MinSc == st.Perfect && (st.Pair is null || !h.KMode)) return ExtendResult.PerfectScore;
        int L = st.L, maxelt = h.EffIterations;
        long neltTotal = 0;
        // prioritizeSATups (seedmms == 0): a seed hit lying inside the extended boundaries of a hit already processed for this read (rank order, same strand),
        // whose range is at least as large, is skipped (nrange--, nelt -= sz); every kept hit records its own extended boundaries.
        var kept = new List<HeuristicSeedHit>(hits.Count);
        foreach (var hit in hits)
        {
            var ranges = hit.Fw ? st.ExRangeFw : st.ExRangeRc;
            bool coverSkip = h.SeedMismatches == 0; // `if(seedmms == 0)` of prioritizeSATups: with -N 1 neither the skip nor the recording of extended boundaries happens
            bool skip = false;
            if (coverSkip)
                foreach (var (off, len, sz) in ranges)
                {
                    if (off <= hit.ReadOffset && off + len >= hit.ReadOffset + hit.SeedLen && hit.Size <= sz) { skip = true; break; }
                }

            if (skip) continue;
            ExtensionLengths(index, st, hit, h.SeedMismatches > 0 || h.OneMismatchUpFront);
            if (coverSkip && (hit.Left > 0 || hit.Right > 0))
                ranges.Add((hit.ReadOffset - (hit.Fw ? hit.Left : hit.Right), hit.SeedLen + hit.Left + hit.Right, hit.Size));
            neltTotal += hit.Size;
            kept.Add(hit);
        }

        hits = kept;

        var sat = hits.OrderBy(s => s.Size).ThenBy(s => s.Lo).ThenBy(s => s.OffIdx).ThenBy(s => s.ReadOffset).ThenBy(s => s.SeedLen)
            .ThenBy(s => s.Fw ? 0 : 1).ToList();
        int nsmall = sat.Count(s => s.Size <= nsm);
        var satpos = new List<HeuristicSatPos>();
        long nadded = 0;
        for (int j = 0; j < nsmall && nadded < maxelt; j++)
        {
            var sp = new HeuristicSatPos { Hit = sat[j], Row0 = 0, Count = sat[j].Size };
            sp.Rand.Init(sat[j].Size, h.ReportAll);
            satpos.Add(sp);
            nadded += sat[j].Size;
        }

        if (!(nadded >= maxelt || nsmall == sat.Count))
        {
            int m = sat.Count - nsmall;
            var masses = new double[m];
            double mass = 0.0;
            for (int i = 0; i < m; i++)
            {
                double num = sat[nsmall + i].Left + sat[nsmall + i].Right + 1;
                num *= num;
                double den = sat[nsmall + i].Size;
                den *= den;
                masses[i] = num / den;
                mass += masses[i];
            }

            var elim = new bool[m];
            var rands2 = new Bowtie2Random1toN[sat.Count];
            for (int i = 0; i < rands2.Length; i++) rands2[i] = new Bowtie2Random1toN();
            while (nadded < maxelt && nadded < neltTotal)
            {
                double rd = (double)rnd.NextFloat() * mass;
                double sofar = 0.0;
                int last = -1, ri = -1;
                for (int i = 0; i < m; i++)
                {
                    if (elim[i]) continue;
                    last = i;
                    sofar += masses[i];
                    if (rd < sofar) { ri = i; break; }
                }

                if (ri < 0) ri = last;
                int ri2 = ri + nsmall;
                if (!rands2[ri2].Inited) rands2[ri2].Init(sat[ri2].Size, h.ReportAll);
                int r = rands2[ri2].Next(rnd);
                if (rands2[ri2].Done)
                {
                    elim[ri] = true;
                    mass -= masses[ri];
                }

                var sp = new HeuristicSatPos { Hit = sat[ri2], Row0 = r, Count = 1 };
                sp.Rand.Init(1, h.ReportAll);
                satpos.Add(sp);
                nadded++;
            }
        }

        long neltLeft = nadded;
        int dpFail = 0, ugFail = 0;
        var mateStreaks = new int[satpos.Count];
        while (true)
        {
            if (neltLeft == 0) break;
            if (st.MinSc == st.Perfect) return ExtendResult.PerfectScore;
            for (int spi = 0; spi < satpos.Count; spi++)
            {
                var sp = satpos[spi];
                bool isSmall = sp.Count < nsm;
                bool first = true;
                while (!sp.Rand.Done && (first || isSmall))
                {
                    if (st.MinSc == st.Perfect) return ExtendResult.PerfectScore;
                    if (st.Effort.ExDps >= h.EffDynamicPrograms || st.Effort.MateDps >= h.EffDynamicPrograms) return ExtendResult.HardLimit;
                    if (st.Effort.ExUgs >= h.EffUngapped) return ExtendResult.HardLimit;
                    if (st.Effort.ExIters >= h.EffIterations) return ExtendResult.HardLimit;
                    if (st.Pair is not null)
                    {
                        // extendSeedsPaired: perfect score and hard limits first, then the streak limits, then the per-range mate streak
                        if (dpFail >= st.FailStreak) return ExtendResult.SoftLimit;
                        if (ugFail >= st.FailStreak) return ExtendResult.SoftLimit;
                        if (mateStreaks[spi] >= h.EffMateStreak) { sp.Rand.SetDone(); break; }
                    }

                    st.Effort.ExIters++;
                    first = false;
                    int elt = sp.Rand.Next(rnd);
                    neltLeft--;
                    var hit = sp.Hit;
                    int toff = index.RefOffset(index.Sa[hit.Lo + sp.Row0 + elt], hit.SeedLen, false, out _); // a straddling seed hit is kept (eeMode = false): the DP frames the diagonal of its first fragment
                    bool fw = hit.Fw;
                    // the DP is framed on the reference sequence of the hit's first base: its ends trim the window
                    var (refStart, refEnd, key) = ctx.SequenceBounds(toff);
                    int rdoff = fw ? hit.ReadOffset : L - hit.ReadOffset - hit.SeedLen;
                    long refoff = (long)toff - rdoff;
                    if (DiagSeen(st, fw, refoff + key)) continue;
                    int minsc = st.MinSc;
                    int gaps = MaxGapsFor(o, minsc, L);
                    int maxgap = Math.Min(gaps, h.MaxHalf);
                    GappedHit? ungappedHit = null;
                    if (h.Ungapped && gaps == 0)
                    {
                        // doUngapped && (maxReadGaps == 0 && maxRefGaps == 0): SwAligner::ungappedAlign on the seed diagonal instead of the DP
                        GappedHit? ug = null;
                        int code = 0; // the whole read must lie on the sequence
                        if (refoff >= refStart && refoff + L <= refEnd)
                            code = UngappedAlign(fw ? st.Read : st.Rc, fw ? st.PenFw : st.PenRc, ctx.Upper, refoff, o, minsc, o.NCeilFor(L), !fw, out ug);
                        st.Seen.Add((fw, refoff + key, refoff + key + 1));
                        st.Effort.ExUgs++;
                        if (st.Pair is not null) ugFail++; // failed until proven successful
                        if (code == 0)
                        {
                            if (st.Pair is null && ++ugFail >= st.FailStreak) return ExtendResult.SoftLimit;
                            continue;
                        }

                        if (code < 0)
                        {
                            if (st.Pair is null && ++ugFail >= st.FailStreak) return ExtendResult.SoftLimit;
                        }
                        else
                        {
                            if (st.Pair is null) ugFail = 0;
                            ungappedHit = ug;
                        }
                    }

                    long refl = refoff - 2L * maxgap, refr = refoff + (L - 1) + 2L * maxgap;
                    long triml = Math.Max(0, refStart - refl), trimr = Math.Max(0, refr - (refEnd - 1));
                    long rl = refl + triml, rr = refr - trimr;
                    IEnumerator<GappedHit> results;
                    bool any;
                    if (ungappedHit is null)
                    {
                        st.Seen.Add((fw, refoff + key, refoff + key + 1));
                        if (rr < rl) continue;
                        st.Seen.Add((fw, refoff + key - maxgap, refoff + key + maxgap + 1));
                        string oriented = fw ? st.Read : st.Rc;
                        int[] pens = fw ? st.PenFw : st.PenRc;
                        st.Effort.ExDps++;
                        if (st.Pair is not null) dpFail++;
                        var probe = new DpProbe();
                        results = NextAlignments(oriented, pens, ctx.Upper, (int)rl, (int)rr + 1, o, h, minsc, fw,
                            o.NCeilFor(L), 8 * L + 8, (int)triml, maxgap, 3 * maxgap, () => st.MinSc, rnd, probe).GetEnumerator();
                        any = results.MoveNext();
                        if (st.Pair is null)
                        {
                            // `found = swa.align(bestCell)`: a DP whose candidate cells are all rejected later (core diagonals, covered start cell) still resets the failure streak
                            if (!probe.Found)
                            {
                                dpFail++;
                                if (dpFail >= st.FailStreak) return ExtendResult.SoftLimit;
                                continue;
                            }

                            dpFail = 0;
                        }
                        // swa.align() found no candidate cell: next anchor. A DP with candidates but no alignment still ends in mateStreaks_[i]++ (F6206)
                        else if (!probe.Found) continue;
                    }
                    else
                    {
                        results = new List<GappedHit> { ungappedHit }.GetEnumerator();
                        any = results.MoveNext();
                    }

                    using var resultsDisposer = results;

                    bool foundConcordant = false;
                    for (bool has = any; has; has = results.MoveNext())
                    {
                        var res = results.Current;
                        if (RedundantAln(st, res)) continue;
                        if (st.Pair is { } pair)
                        {
                            var r = pair.Anchor(st, res, o, h, ctx);
                            foundConcordant |= pair.LastConcordant;
                            if (r == AnchorResult.Break) break;
                            if (r == AnchorResult.Policy) return ExtendResult.PolicyFulfilled;
                        }
                        else if (ReportAlignment(st, h, res)) return ExtendResult.PolicyFulfilled;
                    }

                    if (st.Pair is not null)
                    {
                        if (foundConcordant)
                        {
                            if (ungappedHit is not null) ugFail = 0; else dpFail = 0;
                            mateStreaks[spi] = 0;
                        }
                        else mateStreaks[spi]++;
                    }
                }
            }

            if (satpos.All(s => s.Rand.Done)) break;
        }

        return ExtendResult.Exhausted;
    }

    /// <summary>
    /// <c>SwAligner::nextAlignment</c> (end-to-end, monotone) as a lazy sequence over one framed rectangle: the window is filled once and
    /// <see cref="GappedWindow.BowtieAlignments"/> walks the sorted candidates. Every backtrace attempt (also a failed or core-diagonal-rejected one) starts with
    /// <c>uint32_t reseed = rnd.nextU32() + 1; rnd.init(reseed);</c> and, in a release build, ends with <c>rnd.init(reseed+1)</c> (8-bit SSE, used while
    /// <c>minsc &gt;= -254</c>) or <c>rnd.init(reseed)</c> (16-bit), so the read's random stream afterwards depends on the number of attempts only.
    /// </summary>
    private static IEnumerable<GappedHit> NextAlignments(
        string oriented, int[] pens, string reference, int ws, int we, ReadPlacementOptions o, Bowtie2SearchOptions h, int minsc, bool fw, int nCeil, int cap,
        int triml, int corel, int corer, Func<int> minscNow, Bowtie2RandomSource rnd, DpProbe? probe = null)
    {
        if (oriented.Length >= h.CheckpointMinLength)
        {
            // SwAligner::align / nextAlignment `checkpointed = rdlen >= cperMinlen_`: gather fill + mini-fill tracer (aligner_bt.cpp)
            var ck = new BowtieCheckpointDp(oriented, pens, reference, ws, we, o, h, nCeil, triml, corel, corer);
            foreach (var hit in ck.Alignments(!fw, minsc, minscNow, cap, rnd, probe))
                yield return hit;
            yield break;
        }

        if (o.IsLocal)
        {
            var local = new BowtieLocalDp(oriented, pens, reference, ws, we, o);
            foreach (var hit in local.Alignments(!fw, minsc, minscNow, nCeil, cap, triml, corel, corer, rnd, probe))
                yield return hit;
            yield break;
        }

        var win = new GappedWindow(oriented, pens, reference, ws, we, o, minsc, null, 0, 0);
        foreach (var hit in win.BowtieAlignments(!fw, minsc, minscNow, nCeil, cap, triml, corel, corer, rnd, probe))
            yield return hit;
    }

    /// <summary>
    /// <c>max(Scoring::maxReadGaps, Scoring::maxRefGaps)</c> (scoring.cpp) for the current minimum score: the all-match score <c>rdlen·ma</c> is turned into gaps until it falls
    /// below <paramref name="minsc"/>; a reference gap also gives up the match bonus of the read character it replaces.
    /// </summary>
    internal static int MaxGapsFor(ReadPlacementOptions o, int minsc, int readLength)
    {
        int ma = o.EffectiveMatchBonus;
        long perfect = (long)readLength * ma;
        int rd = GapsFor(perfect, minsc, o.ReadGapOpen + o.ReadGapExtend, o.ReadGapExtend, 0);
        int rf = GapsFor(perfect, minsc, o.RefGapOpen + o.RefGapExtend, o.RefGapExtend, ma);
        return Math.Max(rd, rf);
    }

    private static int GapsFor(long sc, int minsc, int open, int extend, int perGap)
    {
        bool first = true;
        int num = 0;
        while (sc >= minsc)
        {
            sc -= perGap;
            sc -= first ? open : extend;
            first = false;
            num++;
        }

        return num - 1;
    }

    #endregion
}
