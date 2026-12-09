using System.Diagnostics;

namespace SuffixTree.Esa.External;

/// <summary>
/// Explicit values for the sizes that the rule would otherwise derive (null = derive). The tests set every one of them to tiny values (K = 3..50, F = 2..4, X = 7..64, windows of a few bytes) so that every multi-bucket,
/// multi-level, spill and window path runs on texts of 10^1-10^4 symbols; the output never depends on any of them (ADR-004 section 5, "Oracles per stage").
/// </summary>
internal sealed record SaBuildTuning
{
    /// <summary>PH1: records per sample bucket (K_s).</summary>
    internal long? DcsBucketCapacity { get; init; }

    /// <summary>PH1: reduced strings of at most this many symbols are sorted by SA-IS in RAM (N_base).</summary>
    internal long? DcsBaseCase { get; init; }

    /// <summary>PH1: slots per merge window and per inversion chunk (R of PH1).</summary>
    internal long? DcsChunkSlots { get; init; }

    /// <summary>PH1: K of the suffix sort of a reduced string.</summary>
    internal long? DcsSortCapacity { get; init; }

    /// <summary>PH1: a bucket run of at most this many bytes stays in memory.</summary>
    internal int? DcsRunSpillBytes { get; init; }

    /// <summary>PH1: fan-out of a split of the sample buckets.</summary>
    internal int? DcsFanOut { get; init; }

    /// <summary>PH1: reservoir of a split.</summary>
    internal int? DcsReservoir { get; init; }

    /// <summary>PH1: size of a read or write buffer of the merge and of the tuple files.</summary>
    internal int? DcsIoBytes { get; init; }

    /// <summary>PH1: total of the read buffers of the merge.</summary>
    internal long? DcsMergeBudget { get; init; }

    /// <summary>PH2 / PH3: records per leaf bucket (K).</summary>
    internal long? BucketCapacity { get; init; }

    /// <summary>PH2: fan-out of one partition step (F).</summary>
    internal int? FanOut { get; init; }

    /// <summary>PH2: random sample positions per child when splitters are chosen.</summary>
    internal int? Oversample { get; init; }

    /// <summary>PH2: write buffer per child bucket.</summary>
    internal int? SpillBytes { get; init; }

    /// <summary>PH1 / PH3: size of a sliding window of the mapped writers (the suffix array, the rank file).</summary>
    internal int? WindowBytes { get; init; }
}

/// <summary>What <see cref="SaBuilder.Build(MappedTextReader, string, SaBuildOptions)"/> needs besides the files.</summary>
internal sealed record SaBuildOptions
{
    /// <summary>The scratch directory (created when missing; <c>ph1</c> and <c>ph3</c> inside it and the rank file are created and removed by the build, the directory itself is removed when this build created it and it is empty).</summary>
    internal required string ScratchDir { get; init; }

    /// <summary>Worker threads of the bucket tasks of PH1 and of PH3 (the calling thread is one of them).</summary>
    internal int Threads { get; init; } = 4;

    /// <summary>X of the difference cover (nominal; a Singer period nearby is used unless <see cref="ExactPeriod"/>: 993 for the default 1024).</summary>
    internal int Period { get; init; } = 1024;

    /// <summary>Use <see cref="Period"/> itself (the pruned cover where it is not a Singer period).</summary>
    internal bool ExactPeriod { get; init; }

    /// <summary>
    /// The scale-down emulation of ADR-004 section 5 (E3, E3b, E6): when set (3,000,000,000 for the 100 Mbp runs), every size that decides the number of buckets, levels or chunks is its reference value for 3x10^9 symbols multiplied by
    /// n / ScaleN; 0 = the reference values themselves.
    /// </summary>
    internal long ScaleN { get; init; }

    /// <summary>E7 series A: the n at which the scale-down rule is evaluated (0 = the text length). Ignored when <see cref="ScaleN"/> is 0.</summary>
    internal long RuleN { get; init; }

    /// <summary>Cap of the native buffers of each of PH1 and PH2 / PH3 (the two phases run one after the other; owner decision: 160 MiB).</summary>
    internal long ArenaCapBytes { get; init; } = 160L << 20;

    internal SaBuildTuning Tuning { get; init; } = new();

    /// <summary>Seed of the sampling; the output does not depend on it.</summary>
    internal ulong Seed { get; init; } = 1;

    /// <summary>The counters of the build (a private instance when null; the result carries a snapshot either way).</summary>
    internal IoCounters? Counters { get; init; }

    /// <summary>How the output file, the rank file and the scratch files are created (reservation of the disk space); null = <see cref="ReservationMode.Auto"/>.</summary>
    internal MappedFileOptions? Files { get; init; }

    /// <summary>Test hook: options of the arenas (guard bands, poison pattern); null = production arenas.</summary>
    internal ArenaOptions? ArenaGuards { get; init; }

    /// <summary>fsync the suffix array when the build is done (not part of the stage time of the prototype).</summary>
    internal bool SyncOutput { get; init; }

    /// <summary>Read every slot of the rank file once between PH1 and PH2 / PH3 and check it (distinct ranks, the unused slots zero): an O(S) pass that the prototype does not make.</summary>
    internal bool VerifyRanks { get; init; }

    /// <summary>The rank file (scratch: created by PH1, consumed by PH3, deleted when PH3 is done); null = <c>ranks.bin</c> in the scratch directory.</summary>
    internal string? RankPath { get; init; }

    /// <summary>Sample RssAnon while the build runs (the figure of the gate); unavailable where there is no <c>/proc</c>.</summary>
    internal bool MeasureRss { get; init; } = true;

    /// <summary>Where the kernel's text files come from (null = the real <c>/proc</c>); a test passes a source that fails like a platform without one.</summary>
    internal IProcSource? ProcSource { get; init; }

    /// <summary>The gate of the owner decision of 2026-11-18: RssAnon of the process at most 320 MB (10^6 bytes) at every n with the default parameters and four threads.</summary>
    internal double RssAnonCapMb { get; init; } = 320;

    /// <summary>
    /// Test hook, called with <c>"ph1"</c> and <c>"ph23"</c> when a phase begins, <c>"verify"</c> before the rank file check, and <c>"naming"</c>, <c>"merge"</c>, <c>"rank-written"</c>, <c>"partition"</c>, <c>"scan"</c>, <c>"handover"</c> and <c>"leaf"</c> from the workers; an exception thrown
    /// here fails the build like a failing step.
    /// </summary>
    internal Action<string>? Trace { get; init; }

    /// <summary>The container build's resume (null: none).</summary>
    internal ISaCheckpoint? Checkpoint { get; init; }

    /// <summary>The caller's token (work package S2.12), handed to every stage of PH1 and PH2 / PH3; a request ends the build with <see cref="OperationCanceledException"/>, and the files of the build are removed as for any failure.</summary>
    internal CancellationToken Cancellation { get; init; }

    /// <summary>Called, on the calling thread, with the phase that begins (fraction 0) and the phase that ends (fraction 1): <see cref="EsaBuildPhase.SampleRanks"/> (PH1) and <see cref="EsaBuildPhase.SuffixArray"/> (PH2 / PH3). The caller's token is looked at right before each.</summary>
    internal Action<EsaBuildPhase, double>? Progress { get; init; }
}

/// <summary>
/// What the container build (work package 1b.9e) lets PH1-PH3 record and reuse: the rank file of the difference-cover sample is complete after PH1 and the suffix array is complete after PH3. <see cref="SaBuildOptions.Checkpoint"/> is
/// null in every build that does not resume, and nothing below changes then.
/// </summary>
internal interface ISaCheckpoint
{
    /// <summary>The difference cover of this run when the build made it already (making it takes a quarter of a second: it is made once, not once to look at the state and once to build); null = make it.</summary>
    DifferenceCover? Cover { get; }

    /// <summary>True when a rank file of an earlier run is in place (verified, for this cover): PH1 is not run.</summary>
    bool TryReuseRanks(DifferenceCover cover);

    /// <summary>PH1 has written the rank file: record it.</summary>
    void RanksBuilt(DifferenceCover cover);

    /// <summary>PH3 has written the suffix array and every writer is closed: record it.</summary>
    void SaWritten();

    /// <summary>The rank file is vouched for by the state: a failure must leave it.</summary>
    bool KeepRanks { get; }

    /// <summary>Seconds that recording has taken (not part of the seconds of the phases).</summary>
    double CheckpointSeconds { get; }
}

/// <summary>Every size of one run, resolved from <see cref="SaBuildOptions"/> and the text length (what the report prints, and what the tests pin).</summary>
internal sealed record SaBuildParameters
{
    internal long N { get; init; }

    /// <summary>n / ScaleN (or RuleN / ScaleN), or 1 when unscaled.</summary>
    internal double Factor { get; init; }

    internal bool Scaled { get; init; }

    // PH1
    internal long DcsBucketCapacity { get; init; }

    internal long DcsBaseCase { get; init; }

    internal long DcsChunkSlots { get; init; }

    internal long DcsSortCapacity { get; init; }

    internal int DcsRunSpillBytes { get; init; }

    internal int DcsFanOut { get; init; }

    internal int DcsReservoir { get; init; }

    internal int DcsIoBytes { get; init; }

    internal long DcsMergeBudget { get; init; }

    // PH2 / PH3
    internal long BucketCapacity { get; init; }

    internal int FanOut { get; init; }

    internal int Oversample { get; init; }

    internal int SpillBytes { get; init; }

    /// <summary>The worker threads of PH1 (the sample buckets and the sort of the reduced strings): the smaller of <see cref="SaBuildOptions.Threads"/> and what the arena cap allows.</summary>
    internal int DcsWorkers { get; init; }

    /// <summary>The worker threads of PH2 / PH3: the smaller of <see cref="SaBuildOptions.Threads"/> and what the arena cap allows.</summary>
    internal int SortWorkers { get; init; }

    // shared
    internal int WindowBytes { get; init; }

    public override string ToString() => string.Create(System.Globalization.CultureInfo.InvariantCulture,
        $"n={N} f={Factor:E3} scaled={Scaled}: PH1 K_s={DcsBucketCapacity} N_base={DcsBaseCase} R={DcsChunkSlots} K_sort={DcsSortCapacity} run-spill={DcsRunSpillBytes}; PH3 K={BucketCapacity} F={FanOut} window={WindowBytes}");
}

/// <summary>
/// The scale-down rule of E3, E3b and E6 for PH1 and PH2 / PH3 (read from the prototype's <c>ScaleRules</c>, not invented): with <c>f = n / ScaleN</c> PH1 takes K_s, N_base, R and K_sort as their 3x10^9 reference values times f
/// (<c>Math.Round</c>, floors 3 / 4 / 16 / 3) and the run-spill bytes as 64 KiB x f (E3b); PH3 takes K = n x 10^6 / ScaleN, because the reference K is 10^6 records (E3: n / 3000 for ScaleN = 3x10^9). Unscaled, every stage uses
/// its reference value (PH3: 2^20; N_base: 16 Mi symbols, the owner's decision of 2026-11-18). An explicit value of <see cref="SaBuildOptions.Tuning"/> wins.
/// </summary>
internal static class SaBuildRules
{
    /// <summary>The reference text length of the sizes: 3x10^9 symbols.</summary>
    internal const long ReferenceN = 3_000_000_000;

    /// <summary>The reference K of PH3 at 3x10^9 symbols: 10^6 records (3x10^9 / 3000).</summary>
    internal const long BucketReference = 1_000_000;

    /// <summary>The K of an unscaled run.</summary>
    internal const long BucketUnscaled = 1 << 20;

    /// <summary>The reference K_s of PH1.</summary>
    internal const long DcsBucketReference = 1 << 20;

    /// <summary>The reference N_base of PH1: 16 Mi symbols.</summary>
    internal const long DcsBaseReference = 16 << 20;

    /// <summary>The reference R of PH1.</summary>
    internal const long DcsChunkReference = 4 << 20;

    /// <summary>
    /// Bytes of native buffers that one worker of the bucket stages holds per record of a bucket (work package S2.12b, item 2): the sample buckets of PH1 (<c>bucket.keys</c>, <c>bucket.keys2</c>, <c>bucket.pos</c>, <c>bucket.pos2</c>), the sort of the reduced strings of PH1 and the leaf sorts of PH2 / PH3 (<c>leaf.keys</c>,
    /// <c>leaf.keys2</c>, <c>leaf.pos</c>, <c>leaf.pos2</c>) all hold two arrays of 8-byte keys and two of 4-byte positions of the capacity of a bucket: 8 + 8 + 4 + 4 = 24. At the default sizes (2^20 records) that is 24 MiB per worker, so that the arena cap of 160 MiB holds six workers and not seven.
    /// </summary>
    internal const int BucketBytesPerRecord = 24;

    /// <summary>The workers that a phase runs: the threads that the caller asked for, or fewer when the arena cap does not hold the buffers of that many (<paramref name="bytesPerWorker"/> each); never fewer than one (the calling thread).</summary>
    internal static int WorkersWithin(long capBytes, long bytesPerWorker, int threads)
        => (int)Math.Clamp(capBytes / Math.Max(1, bytesPerWorker), 1, Math.Max(1, threads));

    /// <summary>The reference K of the suffix sort of a reduced string.</summary>
    internal const long DcsSortReference = 1 << 20;

    /// <summary>The reference run-spill bytes of PH1 (E3b <c>--run-spill-kb 64</c>).</summary>
    internal const long RunSpillReference = 64 * 1024;

    /// <summary>The sizes of a run.</summary>
    /// <exception cref="ArgumentOutOfRangeException">A negative n, scale or rule, fewer than one thread, or an explicit value that its stage cannot use.</exception>
    internal static SaBuildParameters Resolve(long n, SaBuildOptions options)
    {
        ArgumentNullException.ThrowIfNull(options);
        ArgumentOutOfRangeException.ThrowIfNegative(n);
        ArgumentOutOfRangeException.ThrowIfNegative(options.ScaleN);
        ArgumentOutOfRangeException.ThrowIfNegative(options.RuleN);
        ArgumentOutOfRangeException.ThrowIfLessThan(options.Threads, 1);
        SaBuildTuning t = options.Tuning;
        bool scaled = options.ScaleN > 0;
        long ruleN = options.RuleN > 0 ? options.RuleN : n;
        double f = scaled ? ruleN / (double)options.ScaleN : 1.0;
        long Scale(long reference, long floor) => scaled ? Math.Max(floor, (long)Math.Round(reference * f)) : reference;
        long dcsBucket = t.DcsBucketCapacity ?? Math.Max(3, Scale(DcsBucketReference, 3));
        long dcsSort = t.DcsSortCapacity ?? Math.Max(3, Scale(DcsSortReference, 3));
        long bucket = t.BucketCapacity ?? Math.Max(2, scaled ? (long)((decimal)ruleN * BucketReference / options.ScaleN) : BucketUnscaled);
        var p = new SaBuildParameters
        {
            N = n,
            Factor = f,
            Scaled = scaled,
            DcsBucketCapacity = dcsBucket,
            DcsBaseCase = t.DcsBaseCase ?? Math.Max(4, Scale(DcsBaseReference, 4)),
            DcsChunkSlots = t.DcsChunkSlots ?? Math.Max(16, Scale(DcsChunkReference, 16)),
            DcsSortCapacity = dcsSort,
            DcsRunSpillBytes = t.DcsRunSpillBytes ?? (int)Scale(RunSpillReference, 0),
            DcsFanOut = t.DcsFanOut ?? 1024,
            DcsReservoir = t.DcsReservoir ?? 16384,
            DcsIoBytes = t.DcsIoBytes ?? 64 * 1024,
            DcsMergeBudget = t.DcsMergeBudget ?? 16L << 20,
            BucketCapacity = bucket,
            FanOut = t.FanOut ?? 64,
            Oversample = t.Oversample ?? 16,
            SpillBytes = t.SpillBytes ?? 64 * 1024,
            WindowBytes = t.WindowBytes ?? MappedWindowWriter.DefaultWindowBytes,
            // S2.12b: a thread count is an upper bound; the memory bound of the arena decides how many workers a phase runs. PH1 holds two kinds of bucket buffers one after the other (the sample buckets, K_s records, and the sort of the reduced strings, K_sort records): the larger decides
            DcsWorkers = WorkersWithin(options.ArenaCapBytes, BucketBytesPerRecord * Math.Max(dcsBucket, dcsSort), options.Threads),
            SortWorkers = WorkersWithin(options.ArenaCapBytes, BucketBytesPerRecord * bucket, options.Threads),
        };
        ArgumentOutOfRangeException.ThrowIfLessThan(p.DcsBucketCapacity, 2);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(p.DcsBucketCapacity, int.MaxValue / 2);
        ArgumentOutOfRangeException.ThrowIfLessThan(p.DcsBaseCase, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(p.DcsChunkSlots, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(p.DcsSortCapacity, 2);
        ArgumentOutOfRangeException.ThrowIfNegative(p.DcsRunSpillBytes);
        ArgumentOutOfRangeException.ThrowIfLessThan(p.DcsFanOut, 2);
        ArgumentOutOfRangeException.ThrowIfLessThan(p.DcsReservoir, 3);
        ArgumentOutOfRangeException.ThrowIfLessThan(p.DcsIoBytes, 16);
        ArgumentOutOfRangeException.ThrowIfLessThan(p.DcsMergeBudget, 8);
        ArgumentOutOfRangeException.ThrowIfLessThan(p.BucketCapacity, 2);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(p.BucketCapacity, int.MaxValue / 2);
        ArgumentOutOfRangeException.ThrowIfLessThan(p.FanOut, 2);
        ArgumentOutOfRangeException.ThrowIfLessThan(p.Oversample, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(p.SpillBytes, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(p.WindowBytes, 1);
        return p;
    }
}

/// <summary>What a finished build knows.</summary>
internal sealed class SaBuildResult
{
    internal required SaBuildParameters Parameters { get; init; }

    internal long N { get; init; }

    /// <summary>The period of the cover that was used, its number of residues and how it was constructed.</summary>
    internal int Period { get; init; }

    internal int CoverResidues { get; init; }

    internal CoverKind CoverKind { get; init; }

    /// <summary>PH1 level by level.</summary>
    internal required ExtDcsStats Dcs { get; init; }

    /// <summary>PH2 / PH3.</summary>
    internal required SortStats Sort { get; init; }

    /// <summary>The counters of the build at its end (the shared counters, whatever they held before included).</summary>
    internal IoSnapshot Io { get; init; }

    /// <summary>The I/O of PH1 and of PH2 / PH3 each (differences of the counters at the phase boundaries).</summary>
    internal IoSnapshot Ph1Io { get; init; }

    internal IoSnapshot Ph23Io { get; init; }

    /// <summary>Wall seconds of PH1 (up to and including the optional check of the rank file) and of PH2 / PH3 (without the optional fsync).</summary>
    internal double Ph1Seconds { get; init; }

    internal double Ph23Seconds { get; init; }

    internal double Seconds => Ph1Seconds + Ph23Seconds;

    /// <summary>Peak of the native buffers of PH1 and of PH2 / PH3.</summary>
    internal long Ph1ArenaPeakBytes { get; init; }

    internal long Ph23ArenaPeakBytes { get; init; }

    /// <summary>Bytes of the rank file (scratch while PH3 reads it).</summary>
    internal long RankFileBytes { get; init; }

    /// <summary>Peak scratch bytes at the end of PH1 (the rank file not yet counted, as in the prototype) and of the whole build (the rank file and the position files of PH3); peaks of the counters, so with a counter that served other stages they include those.</summary>
    internal long Ph1ScratchPeakBytes { get; init; }

    internal long Ph23ScratchPeakBytes { get; init; }

    /// <summary>Peak RssAnon of the whole process in MB (10^6 bytes) while the build ran, in PH1 and in PH2 / PH3, or null where it is unavailable.</summary>
    internal double? RssAnonPeakMb { get; init; }

    internal double? Ph1RssAnonPeakMb { get; init; }

    internal double? Ph23RssAnonPeakMb { get; init; }

    internal RssVerdict RssVerdict { get; init; }

    /// <summary>What the creation of the suffix array file did about the disk space.</summary>
    internal ReservationOutcome Reservation { get; init; }

    /// <summary>Levels of the recursion below the text (0 = the names were unique or the first reduced string fitted the base case).</summary>
    internal int RecursionLevels => Dcs.MaxLevel;

    /// <summary>Worker threads that PH1 started (0 when the rank file of an earlier run was reused and PH1 did not run) and that PH2 / PH3 started (0 when a resumed build found the suffix array done).</summary>
    internal int Ph1Workers { get; init; }

    internal int Ph23Workers { get; init; }
}

/// <summary>
/// PH1 (the difference-cover rank file), PH2 (the partition) and PH3 (the bucket sort) of ADR-004 on a packed text, in one process, as E6 ran them: the suffix array (<c>n + 1</c> little-endian <c>uint</c>, <c>SA[0] = n</c>) is
/// created at its final length through <see cref="MappedOutputFile.Create"/> (a full disk is an <see cref="IOException"/> at creation, found before PH1 starts) and written through bounded mapped windows at the final offsets of
/// the buckets; nothing is built in RAM and written afterwards. The rank file is scratch: PH1 creates it, PH3 reads it through a read-only mapping, and it is deleted as soon as PH3 is done. Every failure ends the build with its own
/// exception type, removes the suffix array, the rank file and the scratch subdirectories (the scratch root only when the build created it and it is empty) and leaves no descriptor or mapping behind. The RssAnon gate is a
/// verdict in the result, never an exception.
/// </summary>
internal static class SaBuilder
{
    /// <summary>Builds the suffix array of <paramref name="text"/> into the file <paramref name="saPath"/>.</summary>
    /// <exception cref="NotSupportedException">The text is longer than <see cref="PackedTextFormat.MaxSymbols"/>.</exception>
    /// <exception cref="IOException">A file cannot be created, written or spilled to (a full disk included); the suffix array and the rank file are removed.</exception>
    /// <exception cref="InvalidDataException">The rank file or a level of it is inconsistent.</exception>
    /// <exception cref="ArenaBudgetExceededException">The native buffers of a phase would exceed <see cref="SaBuildOptions.ArenaCapBytes"/>.</exception>
    internal static SaBuildResult Build(MappedTextReader text, string saPath, SaBuildOptions options)
    {
        ArgumentNullException.ThrowIfNull(text);
        ArgumentNullException.ThrowIfNull(saPath);
        ArgumentNullException.ThrowIfNull(options);
        return BuildCore(text, saPath, null, 0, options);
    }

    /// <summary>The difference cover of a build with the given <paramref name="period"/> (the nearest Singer period unless <paramref name="exact"/>).</summary>
    internal static DifferenceCover CoverFor(int period, bool exact) => DifferenceCover.Create(exact ? period : DifferenceCover.NearestSingerPeriod(period));

    private static SaBuildResult BuildCore(MappedTextReader text, string? saPath, MappedOutputFile? section, long saOffset, SaBuildOptions options)
    {
        ArgumentNullException.ThrowIfNull(options.ScratchDir);
        ArgumentOutOfRangeException.ThrowIfNegative(options.ArenaCapBytes);
        ArgumentOutOfRangeException.ThrowIfNegative(options.RssAnonCapMb);
        long n = text.Length;
        if (n > PackedTextFormat.MaxSymbols) throw new NotSupportedException(IndexLimits.BuilderTooLong(n));
        if (text.Bits > PackedTextFormat.MaxBits) throw new ArgumentException($"a text of {text.Bits} bits per symbol is not a packed text of the file codec", nameof(text));
        if (section is not null)
        {
            ArgumentOutOfRangeException.ThrowIfNegative(saOffset);
            if (saOffset > section.Length - (4 * (n + 1))) throw new ArgumentOutOfRangeException(nameof(saOffset), saOffset, $"the suffix array of {4 * (n + 1)} bytes does not fit the file of {section.Length} bytes at this offset");
        }
        SaBuildParameters p = SaBuildRules.Resolve(n, options);
        DifferenceCover cover = options.Checkpoint?.Cover ?? CoverFor(options.Period, options.ExactPeriod);

        string scratch = Path.GetFullPath(options.ScratchDir);
        bool createdRoot = !Directory.Exists(scratch);
        string ph1 = Path.Combine(scratch, "ph1"), ph3 = Path.Combine(scratch, "ph3");
        string rankPath = options.RankPath ?? Path.Combine(scratch, "ranks.bin");
        IoCounters counters = options.Counters ?? new IoCounters();
        var ph1Budget = new ArenaBudget(options.ArenaCapBytes);
        var ph3Budget = new ArenaBudget(options.ArenaCapBytes);
        var ledger = new ScratchLedger(counters);
        using var whole = options.MeasureRss ? new RssSampler(new RssReader(options.ProcSource), 10) : null;
        bool saCreated = false;
        bool rankTouched = false;
        try
        {
            Directory.CreateDirectory(ph1);
            Directory.CreateDirectory(ph3);
            whole?.Start();
            using MappedOutputFile? owned = section is null ? MappedOutputFile.Create(saPath!, 4 * (n + 1), options.Files) : null;
            saCreated = owned is not null;
            MappedOutputFile saFile = section ?? owned!;

            // ---- PH1
            options.Cancellation.ThrowIfCancellationRequested();
            options.Progress?.Invoke(EsaBuildPhase.SampleRanks, 0);
            options.Trace?.Invoke("ph1");
            IoSnapshot io0 = counters.Snapshot();
            using var rss1 = options.MeasureRss ? new RssSampler(new RssReader(options.ProcSource), 10) : null;
            rss1?.Start();
            long t0 = Stopwatch.GetTimestamp();
            ISaCheckpoint? cp = options.Checkpoint;
            bool reused = cp?.TryReuseRanks(cover) == true;
            rankTouched = !reused;
            ExtDcsStats dcs = reused ? new ExtDcsStats() : ExternalDcs.BuildRankFile(text, cover, rankPath, new ExtDcsOptions
            {
                ScratchDir = ph1,
                BucketCapacity = p.DcsBucketCapacity,
                BaseCase = p.DcsBaseCase,
                ChunkSlots = p.DcsChunkSlots,
                SortLeafCapacity = p.DcsSortCapacity,
                Threads = p.DcsWorkers,
                Seed = options.Seed,
                FanOut = p.DcsFanOut,
                ReservoirSize = p.DcsReservoir,
                RunSpillBytes = p.DcsRunSpillBytes,
                IoBufferBytes = p.DcsIoBytes,
                MergeBufferBudget = p.DcsMergeBudget,
                WindowBytes = p.WindowBytes,
                Budget = ph1Budget,
                ArenaGuards = options.ArenaGuards,
                Counters = counters,
                Files = options.Files,
                Trace = options.Trace,
                Cancellation = options.Cancellation,
            });
            long rankBytes = new FileInfo(rankPath).Length;
            long ph1ScratchPeak = counters.ScratchPeakBytes;
            ledger.Add(rankBytes); // the rank file is scratch of the pipeline from here on
            if (options.VerifyRanks)
            {
                options.Trace?.Invoke("verify");
                using RankTable table = RankTable.Open(rankPath, cover, n);
                table.Verify();
            }
            double ph1Seconds = Seconds(t0);
            RssStats rssPh1 = rss1?.Stop() ?? default;
            IoSnapshot io1 = counters.Snapshot();
            if (cp is not null && !reused)
            {
                double before = cp.CheckpointSeconds;
                cp.RanksBuilt(cover);
                ph1Seconds -= cp.CheckpointSeconds - before;
            }

            // ---- PH2 / PH3
            options.Progress?.Invoke(EsaBuildPhase.SampleRanks, 1);
            options.Cancellation.ThrowIfCancellationRequested();
            options.Progress?.Invoke(EsaBuildPhase.SuffixArray, 0);
            options.Trace?.Invoke("ph23");
            using var rss3 = options.MeasureRss ? new RssSampler(new RssReader(options.ProcSource), 10) : null;
            rss3?.Start();
            t0 = Stopwatch.GetTimestamp();
            SortStats sort;
            using (RankTable ranks = RankTable.Open(rankPath, cover, n))
            {
                sort = BucketSorter.Run(text, new SortOptions
                {
                    LeafCapacity = p.BucketCapacity,
                    FanOut = p.FanOut,
                    Oversample = p.Oversample,
                    Threads = p.SortWorkers,
                    Seed = options.Seed,
                    ScratchDir = ph3,
                    SpillBytes = p.SpillBytes,
                    Ledger = ledger,
                    Budget = ph3Budget,
                    ArenaGuards = options.ArenaGuards,
                    Counters = counters,
                    Trace = options.Trace,
                    Cancellation = options.Cancellation,
                }, section is null ? new MappedSaSliceSink(saFile, p.WindowBytes, counters) : new MappedSaSectionSink(saFile, saOffset, 4 * (n + 1), p.WindowBytes, counters), ranks);
            }
            double checkpointBefore = cp?.CheckpointSeconds ?? 0;
            cp?.SaWritten();
            File.Delete(rankPath); // the rank file has served its only consumer
            ledger.Remove(rankBytes);
            double ph23Seconds = Seconds(t0) - ((cp?.CheckpointSeconds ?? 0) - checkpointBefore);
            options.Progress?.Invoke(EsaBuildPhase.SuffixArray, 1);
            RssStats rssPh3 = rss3?.Stop() ?? default;
            IoSnapshot io2 = counters.Snapshot();
            if (section is null)
            {
                saFile.Complete(options.SyncOutput, counters);
                CheckLength(saPath!, n);
            }
            RssStats all = whole?.Stop() ?? default;
            double? anonMb = all.Available ? all.MaxRssAnonKb * 1024.0 / 1e6 : null;
            RssVerdict verdict = RssVerdict.Unavailable;
            if (anonMb is { } mb) verdict = mb <= options.RssAnonCapMb ? RssVerdict.Within : RssVerdict.Exceeded;
            return new SaBuildResult
            {
                Parameters = p,
                N = n,
                Period = cover.Period,
                CoverResidues = cover.Residues.Length,
                CoverKind = cover.Kind,
                Dcs = dcs,
                Sort = sort,
                Io = io2,
                Ph1Io = io1.Since(io0),
                Ph23Io = io2.Since(io1),
                Ph1Seconds = ph1Seconds,
                Ph23Seconds = ph23Seconds,
                Ph1Workers = reused ? 0 : dcs.Levels.Select(l => l.Workers).DefaultIfEmpty(0).Max(), // what the stages started, not what the rule allowed
                Ph23Workers = sort.Workers,
                Ph1ArenaPeakBytes = ph1Budget.PeakBytes,
                Ph23ArenaPeakBytes = ph3Budget.PeakBytes,
                RankFileBytes = rankBytes,
                Ph1ScratchPeakBytes = ph1ScratchPeak,
                Ph23ScratchPeakBytes = io2.ScratchPeakBytes,
                RssAnonPeakMb = anonMb,
                Ph1RssAnonPeakMb = rssPh1.Available ? rssPh1.MaxRssAnonKb * 1024.0 / 1e6 : null,
                Ph23RssAnonPeakMb = rssPh3.Available ? rssPh3.MaxRssAnonKb * 1024.0 / 1e6 : null,
                RssVerdict = verdict,
                Reservation = saFile.Outcome,
            };
        }
        catch
        {
            ledger.ReleaseAll();
            if (saCreated) DeleteQuietly(saPath!);
            if (rankTouched && !(options.Checkpoint?.KeepRanks ?? false)) DeleteQuietly(rankPath);
            throw;
        }
        finally
        {
            DeleteDirectoryQuietly(ph1);
            DeleteDirectoryQuietly(ph3);
            if (createdRoot) DeleteEmptyDirectoryQuietly(scratch);
        }
    }

    /// <summary>
    /// Builds the suffix array of <paramref name="text"/> into the range <c>[saOffset, saOffset + 4 (n + 1))</c> of <paramref name="file"/> (a section of the container): the file exists at that length already, the stage
    /// writes through windows of it and neither completes nor deletes it (the owner of the file does, also on a failure); everything else is as in <see cref="Build(MappedTextReader, string, SaBuildOptions)"/>.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">The range does not lie inside the file.</exception>
    internal static SaBuildResult Build(MappedTextReader text, MappedOutputFile file, long saOffset, SaBuildOptions options)
    {
        ArgumentNullException.ThrowIfNull(text);
        ArgumentNullException.ThrowIfNull(file);
        ArgumentNullException.ThrowIfNull(options);
        return BuildCore(text, null, file, saOffset, options);
    }

    /// <summary>The suffix array has its final length: <c>4 (n + 1)</c> bytes.</summary>
    internal static void CheckLength(string saPath, long n)
    {
        long got = new FileInfo(saPath).Length;
        if (got != 4 * (n + 1)) throw new InvalidOperationException($"the suffix array has {got} bytes, expected {4 * (n + 1)}");
    }

    private static double Seconds(long t0) => (Stopwatch.GetTimestamp() - t0) / (double)Stopwatch.Frequency;

    private static void DeleteQuietly(string path)
    {
        try
        {
            File.Delete(path);
        }
        catch (Exception e) when (e is IOException or UnauthorizedAccessException)
        {
            // not ours to clean up if it cannot be deleted; the failure of the build is what the caller needs
        }
    }

    private static void DeleteDirectoryQuietly(string path)
    {
        try
        {
            if (Directory.Exists(path)) Directory.Delete(path, true);
        }
        catch (Exception e) when (e is IOException or UnauthorizedAccessException)
        {
            // reported by the files that are left
        }
    }

    private static void DeleteEmptyDirectoryQuietly(string path)
    {
        try
        {
            if (Directory.Exists(path) && !Directory.EnumerateFileSystemEntries(path).Any()) Directory.Delete(path);
        }
        catch (Exception e) when (e is IOException or UnauthorizedAccessException)
        {
            // someone else put a file there between the check and the delete: it is theirs
        }
    }
}
