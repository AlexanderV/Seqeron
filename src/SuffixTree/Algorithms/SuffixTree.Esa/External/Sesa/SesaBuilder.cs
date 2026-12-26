using System.Diagnostics;
using System.Globalization;
using System.Runtime.InteropServices;
using System.Text;

namespace SuffixTree.Esa.External;

/// <summary>The names of the points at which <see cref="SesaBuildOptions.Hook"/> is called, in the order of the build (tests make the build fail, or wait, at each).</summary>
internal static class SesaHooks
{
    internal const string Start = "start";
    internal const string Scanned = "scanned";
    internal const string Created = "created";
    internal const string Packed = "packed";
    internal const string SaBuilt = "sa-built";
    internal const string LcpPlaced = "lcp-placed";
    internal const string LcpChildBuilt = "lcp-child-built";
    internal const string BwtBuilt = "bwt-built";
    internal const string PsiBuilt = "psi-built";
    internal const string InfoWritten = "info-written";
    internal const string Checksummed = "checksummed";
    internal const string HeaderWritten = "header-written";
    internal const string HeaderSynced = "header-synced";
    internal const string MagicWritten = "magic-written";

    /// <summary>Every hook point of a build with PSI, in order (a build without PSI skips <see cref="BwtBuilt"/> and <see cref="PsiBuilt"/>).</summary>
    internal static readonly string[] All =
    [
        Start, Scanned, Created, Packed, SaBuilt, LcpPlaced, LcpChildBuilt, BwtBuilt, PsiBuilt, InfoWritten, Checksummed, HeaderWritten, HeaderSynced, MagicWritten,
    ];
}

/// <summary>Explicit values for the sizes of PH6 (null = the default).</summary>
internal sealed record SesaPh6Tuning
{
    internal int? WindowBytes { get; init; }

    internal int? SymbolsPerPass { get; init; }

    internal int? ReadBytes { get; init; }
}

/// <summary>What <see cref="SesaBuilder.Build(string, string, SesaBuildOptions?)"/> needs besides the two paths.</summary>
internal sealed record SesaBuildOptions
{
    /// <summary>Worker threads of the bucket tasks of PH1 and PH3 and of the B2 tasks of PH4.</summary>
    internal int Threads { get; init; } = 4;

    /// <summary>The codec of the CHILD section (work package 1b.9a): null = by the length of the text (<see cref="SesaBuilder.ChildCodecFor"/>: tagged up to 2^30 - 1 symbols, else packed).</summary>
    internal ChildCodec? ChildCodec { get; init; }

    /// <summary>Write the optional PSI section (kind 12, <c>REQUIRED</c> clear). The cost is one more pass over the suffix array and the text, a scratch BWT of 1 B/char and 4 B/char in the file.</summary>
    internal bool IncludePsi { get; init; } = true;

    /// <summary>
    /// Write the optional RMQ section (kind 9, <c>REQUIRED</c> clear; work package S2.5): the LCP pyramid of the navigation pack (fanout 32, 0.13 bytes per character), so that a reader serves <c>Parent</c>, <c>SuffixLink</c>, <c>Lcp</c> and <c>Lca</c>
    /// without building it. The cost is one sequential pass over the LCP section after PH5. Off by default, and a container built without it is byte for byte the container of S1; not combined with <see cref="Resume"/>.
    /// </summary>
    internal bool IncludeRmq { get; init; }

    /// <summary>
    /// The derived document sections to write (work package S3.8: <c>DOCARRAY</c>, <c>DOCCOUNT</c>, <c>DOCBITS</c>; optional, <c>REQUIRED</c> clear): after the container is complete and before it is published the build appends them to the temporary container with <see cref="DerivedSectionWriter"/>
    /// (the same bytes that <see cref="EsaDerivedSections"/> gives a finished container). They need a FASTA input with a separator and are refused by name, right after pass 1, when the collection is too large for the budget; not combined with <see cref="Resume"/>. None by default: the container is then byte for byte what the build wrote before.
    /// </summary>
    internal CollectionSections DerivedSections { get; init; }

    /// <summary>X of the difference cover (nominal; a Singer period nearby is used unless <see cref="ExactPeriod"/>: 993 for the default 1024).</summary>
    internal int Period { get; init; } = 1024;

    internal bool ExactPeriod { get; init; }

    /// <summary>The scale-down emulation of ADR-004 section 5 (E3 to E7): 3,000,000,000 for the 100 Mbp runs, 0 = the reference sizes.</summary>
    internal long ScaleN { get; init; }

    /// <summary>E7 series A: the n at which the scale-down rule is evaluated (0 = the text length).</summary>
    internal long RuleN { get; init; }

    /// <summary>Cap of the native buffers of each of PH1, PH2 / PH3 and PH4 (owner decision: 160 MiB).</summary>
    internal long ArenaCapBytes { get; init; } = 160L << 20;

    /// <summary>Cap of the native buffers of PH5 (owner decision: 64 MiB).</summary>
    internal long ChildArenaCapBytes { get; init; } = 64L << 20;

    /// <summary>Cap of the mapped windows and buffers of PH6.</summary>
    internal long Ph6CapBytes { get; init; } = 160L << 20;

    internal SaBuildTuning SaTuning { get; init; } = new();

    internal LcpChildTuning LcpTuning { get; init; } = new();

    internal SesaPh6Tuning Ph6Tuning { get; init; } = new();

    /// <summary>Symbols per block of the two passes over the input of PH0 (a positive multiple of 8).</summary>
    internal int TextBlockSymbols { get; init; } = 1 << 20;

    /// <summary>Window of the mapped writers of PH0.</summary>
    internal int TextWindowBytes { get; init; } = MappedWindowWriter.DefaultWindowBytes;

    /// <summary>Seed of the sampling; the output does not depend on it.</summary>
    internal ulong Seed { get; init; } = 1;

    /// <summary>The counters of the whole build (a private instance when null).</summary>
    internal IoCounters? Counters { get; init; }

    /// <summary>How the container and the BWT scratch are created (reservation of the disk space); null = <see cref="ReservationMode.Auto"/>.</summary>
    internal MappedFileOptions? Files { get; init; }

    /// <summary>Test hook: options of the arenas (guard bands, poison pattern); null = production arenas.</summary>
    internal ArenaOptions? ArenaGuards { get; init; }

    /// <summary>fsync the file before the magic is written and after it (the atomic publication of ADR-003 section 6; off only in tests that do not care).</summary>
    internal bool Fsync { get; init; } = true;

    /// <summary>Read every slot of the rank file once between PH1 and PH2 / PH3 and check it (an O(S) pass).</summary>
    internal bool VerifyRanks { get; init; }

    /// <summary>
    /// Work package 1b.9e, ADR-004 section 4.3: record the build in <c>state.json</c> in the scratch directory of the target (<c>&lt;target&gt;.tmp.d</c>, or <c>&lt;name&gt;.tmp.d</c> in <see cref="WorkDirectory"/>) (the fingerprint of the input and what each completed stage wrote, every output forced to storage before its stage is
    /// marked) and, when a valid state of the same input is found, skip the completed stages whose outputs still verify (length and CRC-32C). A build that fails (an exception) keeps its temporary file and state for the next call;
    /// a state that is missing, cut, damaged, of another format, of another input or of another layout is discarded and the build starts clean. False (the default): no state file and no extra fsync, and a failure removes everything.
    /// The output is the same either way. The lock <c>&lt;target&gt;.lock</c> is taken by every build, with Resume and without (work package S2.12, review row R02), so that two builds of one target cannot run at once.
    /// </summary>
    internal bool Resume { get; init; }

    /// <summary>
    /// Work package S2.17, with <see cref="Resume"/> and a FASTA file: a state that is intact (it parses, its CRC and its writer are right) and is not of THIS file with THESE options of the ingest (its size, the SHA-256 of what pass 1 read, the options) is not discarded: the build is refused with a
    /// <see cref="SesaResumeRefusedException"/> that names the file and the field, before anything is deleted, created or written, so that the state of the killed build survives a mistake of the caller. A state that is missing, cut, damaged, of another writer or whose stages do not verify is
    /// handled as ever (the build starts clean or keeps the stages that verify). False (the default): the build starts clean on a state of another input, as it always did, whatever the input.
    /// </summary>
    internal bool RefuseOtherInput { get; init; }

    /// <summary>Sample RssAnon while the build runs (the figure of the gate); unavailable where there is no <c>/proc</c>.</summary>
    internal bool MeasureRss { get; init; } = true;

    /// <summary>Where the kernel's text files come from (null = the real <c>/proc</c>); a test passes a source that fails like a platform without one.</summary>
    internal IProcSource? ProcSource { get; init; }

    /// <summary>The gate of the owner decision of 2026-11-18: RssAnon of the process at most 320 MB (10^6 bytes) at every n with the default parameters and four threads.</summary>
    internal double RssAnonCapMb { get; init; } = 320;

    /// <summary>
    /// Test hook, called with a name of <see cref="SesaHooks"/> at every boundary of the build; an exception thrown here fails the build like a failing step, a call that blocks holds the build at that point. With
    /// <see cref="Resume"/> a boundary is reached whether the build ran the stage before it or found it done (the hooks of a skipped stage are called in order, one after the other), and the state of a stage is
    /// recorded before the hook that follows the stage, so that a failure here is a kill just after the stage.
    /// </summary>
    internal Action<string>? Hook { get; init; }

    /// <summary>Test hook, called between the two passes over the input.</summary>
    internal Action? BetweenPasses { get; init; }

    /// <summary>
    /// The directory of ALL the scratch of the build (work packages S2.11 and S2.12b): the spool of a stream input and the record table of a FASTA input go to <c>&lt;name&gt;.tmp.in</c> in it, the scratch of PH1 to PH6 and the state of a resumable build to <c>&lt;name&gt;.tmp.d</c> in it (<c>&lt;name&gt;</c> is the file name of the target); both are removed when the
    /// build ends, also when it fails (with <see cref="Resume"/> the second is kept for the next call, as before), and nothing else in the directory is touched. The temporary container stays beside the target. Null: no work directory was named; a stream input is then refused (by name), the record table of a FASTA file goes next to the target, and
    /// so does the scratch of the phases (<c>&lt;target&gt;.tmp.d</c>), as it always did.
    /// </summary>
    internal string? WorkDirectory { get; init; }

    /// <summary>Test hook passed to PH1 and PH2 / PH3 (<see cref="SaBuildOptions.Trace"/>).</summary>
    internal Action<string>? SaTrace { get; init; }

    /// <summary>Test hook passed to PH4 (<see cref="LcpChildOptions.Trace"/>).</summary>
    internal Action<string>? LcpTrace { get; init; }

    /// <summary>
    /// The caller's token (work package S2.12). It is looked at before anything is created, at every phase boundary and at every hook point (before and after the hook), before every block of both passes of PH0 and inside the loops of every stage; a request ends the build
    /// with <see cref="OperationCanceledException"/> (of this token) after the cleanup of a failed build: the temporary file, the scratch directories, the spool and the lock are removed (with <see cref="Resume"/> the temporary file and the scratch directory stay, as they do
    /// when a build fails), nothing is published and a container at the target is not touched. After the container is published the token is not looked at any more.
    /// </summary>
    internal CancellationToken Cancellation { get; init; }

    /// <summary>
    /// Called on the calling thread with the phase and the fraction of it that is done: 0 when the phase begins, 1 when it ends (every phase that the build has, also one that a resumed build finds done), a value strictly between inside the passes of PH0 (before every block, so the
    /// callee decides how often it passes them on). A call is made before the next phase begins and never after the build ended. An exception that the callback throws fails the build like a failing step.
    /// </summary>
    internal Action<EsaBuildPhase, double>? Progress { get; init; }
}

/// <summary>Wall seconds of the phases of one build.</summary>
internal sealed record SesaPhaseSeconds
{
    internal double Scan { get; init; }

    internal double Create { get; init; }

    internal double Pack { get; init; }

    internal double Ph1 { get; init; }

    internal double Ph23 { get; init; }

    internal double Ph45 { get; init; }

    internal double Bwt { get; init; }

    internal double Psi { get; init; }

    /// <summary>The RMQ pyramid (0 when the container has none).</summary>
    internal double Rmq { get; init; }

    internal double Crc { get; init; }

    internal double Seal { get; init; }

    internal double Total { get; init; }
}

/// <summary>Peak RssAnon of the whole process (MB, 10^6 bytes) during each phase, or null where it is unavailable.</summary>
internal sealed record SesaPhaseRss
{
    internal double? Ph0 { get; init; }

    internal double? Ph1 { get; init; }

    internal double? Ph23 { get; init; }

    internal double? Ph45 { get; init; }

    internal double? Ph6 { get; init; }

    internal double? Seal { get; init; }
}

/// <summary>The checksum pass over one section: bytes, seconds and whether the hardware path ran.</summary>
internal sealed record SesaCrcRow(int Kind, long Bytes, double Seconds, bool Hardware);

/// <summary>What a finished build knows.</summary>
internal sealed class SesaBuildResult
{
    internal required string TargetPath { get; init; }

    internal long N { get; init; }

    internal int Sigma { get; init; }

    internal int Bits { get; init; }

    internal long FileSize { get; init; }

    internal required SesaHeader Header { get; init; }

    /// <summary>The section table as written, in file order.</summary>
    internal required IReadOnlyList<SesaSection> Sections { get; init; }

    internal LcpKind LcpKind { get; init; }

    internal long OverflowCount { get; init; }

    internal long NodeCount { get; init; }

    internal long InternalCount { get; init; }

    internal long LrsDepth { get; init; }

    /// <summary>-1 when the text has no repeated substring.</summary>
    internal long LrsRank { get; init; }

    internal long MaxLcp { get; init; }

    internal bool HasPsi { get; init; }

    /// <summary>The row of the suffix 0 (<c>PARAM0</c> of PSI), -1 without PSI.</summary>
    internal long PrimaryRow { get; init; }

    internal required SaBuildResult Sa { get; init; }

    internal required LcpChildResult Lcp { get; init; }

    internal PsiStats? Psi { get; init; }

    internal BwtResult? Bwt { get; init; }

    /// <summary>The counters of the whole build.</summary>
    internal IoSnapshot Io { get; init; }

    internal required SesaPhaseSeconds Seconds { get; init; }

    internal required SesaPhaseRss Rss { get; init; }

    /// <summary>Peak RssAnon of the whole process during the build, MB, or null.</summary>
    internal double? RssAnonPeakMb { get; init; }

    internal RssVerdict RssVerdict { get; init; }

    /// <summary>The largest peak of the native buffers of any stage (the stages run one after the other).</summary>
    internal long ArenaPeakBytes { get; init; }

    internal long ScratchPeakBytes { get; init; }

    /// <summary>What the creation of the container did about the disk space.</summary>
    internal ReservationOutcome Reservation { get; init; }

    /// <summary>What the growth of the file behind the reserved length did (null when it did not grow): <see cref="ReservationOutcome.Filled"/> when its blocks were reserved by writing zeros before PH4 wrote the LCP (work package 1b.9d), the outcome of the check of the free space when the build was asked for sparse files.</summary>
    internal ReservationOutcome? GrowthReservation { get; init; }

    /// <summary>Bytes the file grew by after PH4-B2 (0 when it did not).</summary>
    internal long GrownBytes { get; init; }

    internal required IReadOnlyList<SesaCrcRow> CrcRows { get; init; }

    /// <summary>What <see cref="SesaBuildOptions.Resume"/> did (null when it was off).</summary>
    internal SesaResumeReport? Resume { get; init; }

    /// <summary>Records of the DOCMAP section (0 when the container has none).</summary>
    internal long DocMapRecords { get; init; }

    /// <summary>Bytes of the payload of the DOCMAP section (0 when the container has none).</summary>
    internal long DocMapBytes { get; init; }

    /// <summary>Bytes of the spool of a stream input (0 for an input that is read in place).</summary>
    internal long SpoolBytes { get; init; }

    /// <summary>The largest number of worker threads that a phase of this build started (the calling thread counts as one; a stage that a resumed build found done is not counted).</summary>
    internal int ThreadsUsed { get; init; }
}

/// <summary>Cost of recording one completed stage (<see cref="SesaBuildOptions.Resume"/>): the fsync of its outputs, the CRC pass over them, the write of the state file.</summary>
internal sealed record SesaCheckpointRow(string Stage, double FsyncSeconds, double CrcSeconds, double StateSeconds, long CrcBytes);

/// <summary>What a build with <see cref="SesaBuildOptions.Resume"/> found and recorded.</summary>
internal sealed class SesaResumeReport
{
    /// <summary>A state file was read (valid or not does not matter: it existed).</summary>
    internal bool StateFound { get; init; }

    /// <summary>A state of this input and layout was accepted, so that at least the stage <see cref="SesaStages.Packed"/> was skipped.</summary>
    internal bool Accepted { get; init; }

    /// <summary>In words: why the state was not used or why its stages were cut (empty when everything it held was used).</summary>
    internal string Reason { get; init; } = string.Empty;

    /// <summary>The stages that were not run because an earlier run completed them and their outputs verified, in order.</summary>
    internal IReadOnlyList<string> Skipped { get; init; } = [];

    /// <summary>Seconds spent finding, parsing and verifying the state (the CRC pass over the outputs of the skipped stages).</summary>
    internal double VerifySeconds { get; init; }

    /// <summary>The checkpoints this run recorded.</summary>
    internal IReadOnlyList<SesaCheckpointRow> Checkpoints { get; init; } = [];

    /// <summary>State files written and their bytes.</summary>
    internal int StateWrites { get; init; }

    internal long StateBytes { get; init; }

    /// <summary>Bytes of the reopened container outside the ranges of the kept stages that were read and compared with zero (work package 1b.9e.1; 0 when nothing was kept).</summary>
    internal long ClearScannedBytes { get; init; }

    /// <summary>Of those, the bytes that were not zero and were written as zeros (in units of 4,096 bytes).</summary>
    internal long ClearedBytes { get; init; }

    /// <summary>Seconds that the normalisation took.</summary>
    internal double ClearSeconds { get; init; }
}

/// <summary>
/// The end-to-end builder of the SESA container (work package 1b.7e, ADR-004 sections 3-4, ADR-003 as amended on 2026-11-18): PH0 (the packed text, the alphabet, the symbol counts and the SHA-256) -> PH1-PH3 (the suffix
/// array) -> PH4-PH5 (LCP, child table) -> PH6 (BWT and PSI, optional) -> PH7 (the section checksums, the header, the atomic publication). Every big output is built directly into its section of
/// <c>&lt;target&gt;.tmp</c>, created through <see cref="MappedOutputFile.Create"/>; scratch lives under <c>&lt;target&gt;.tmp.d</c> (beside the target, or in <see cref="SesaBuildOptions.WorkDirectory"/> when one is named). The target appears only by the rename at the end; a failure removes the temporary file and
/// the scratch and leaves no target (an existing target stays as it was). The output depends on the input and on <see cref="SesaBuildOptions.IncludePsi"/> only.
/// </summary>
internal static class SesaBuilder
{
    /// <summary>
    /// The codec of the CHILD section for a text of <paramref name="n"/> symbols (work package 1b.9a): <paramref name="requested"/> when it is given, else the tagged codec up to <see cref="TaggedChild.MaxLength"/> symbols (the file form
    /// of the layout that the in-memory tree uses, and the one whose descent touches fewer cache lines) and the packed one above it.
    /// </summary>
    /// <exception cref="NotSupportedException">The tagged codec is requested for a text whose ranks do not fit 30 bits.</exception>
    internal static ChildCodec ChildCodecFor(long n, ChildCodec? requested)
    {
        ChildCodec codec = requested ?? (n <= TaggedChild.MaxLength ? ChildCodec.Tagged : ChildCodec.Packed);
        if (codec == ChildCodec.Tagged && n > TaggedChild.MaxLength) throw new NotSupportedException($"the tagged child table holds ranks in 30 bits (CHILD codec 2); a text of {n} symbols needs the packed codec (CHILD codec 1)");
        return codec;
    }

    /// <summary>
    /// Builds the container of an input of <see cref="IIndexInput"/> (work package S2.11) at <paramref name="targetPath"/>: a FASTA file (the text is its letters, the container gets a record table unless <see cref="FastaOptions.RecordTable"/> is false), a stream (read once into a spool in
    /// <see cref="SesaBuildOptions.WorkDirectory"/>), memory, or a text file (as <see cref="Build(string, string, SesaBuildOptions?)"/>). The packed text, the alphabet and the counts are those that the text path makes of the cleaned text; with the record table the container is the container
    /// of the cleaned text plus the DOCMAP section (ADR-005 section 7.2). <paramref name="options"/> is required, so that <c>Build(null, target)</c> stays the call of the text-file overload.
    /// </summary>
    /// <exception cref="ArgumentException">The input is not one of the factories of <see cref="IIndexInput"/>, or a stream input without <see cref="SesaBuildOptions.WorkDirectory"/>, or a stream input with <see cref="SesaBuildOptions.Resume"/>.</exception>
    /// <exception cref="InvalidDataException">A FASTA input breaks the grammar (<see cref="FastaFailure"/>).</exception>
    /// <exception cref="InvalidOperationException">The input changed between the two passes.</exception>
    internal static SesaBuildResult Build(IIndexInput input, string targetPath, SesaBuildOptions options)
    {
        ArgumentNullException.ThrowIfNull(input);
        ArgumentNullException.ThrowIfNull(targetPath);
        ArgumentNullException.ThrowIfNull(options);
        if (input is not IndexInputBase impl) throw new ArgumentException("the input is not one that IIndexInput.FromTextFile, FromFasta, FromStream or FromMemory made: the builder reads the inputs of those factories and no other", nameof(input));
        return BuildFrom(impl, targetPath, options);
    }

    /// <summary>Builds the container of the text in the file <paramref name="inputPath"/> (one byte per code unit) at <paramref name="targetPath"/>.</summary>
    /// <exception cref="DirectoryNotFoundException">The directory of the target does not exist.</exception>
    /// <exception cref="NotSupportedException">The text is longer than <see cref="PackedTextFormat.MaxSymbols"/>.</exception>
    /// <exception cref="IOException">A file cannot be created or written (a full disk included); nothing of the build is left.</exception>
    /// <exception cref="InvalidOperationException">The input changed between the two passes.</exception>
    internal static SesaBuildResult Build(string inputPath, string targetPath, SesaBuildOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(inputPath);
        ArgumentNullException.ThrowIfNull(targetPath);
        return BuildFrom(new TextFileInput(inputPath), targetPath, options ?? new SesaBuildOptions());
    }

    private static SesaBuildResult BuildFrom(IndexInputBase input, string targetPath, SesaBuildOptions options)
    {
        CancellationToken cancellation = options.Cancellation;
        cancellation.ThrowIfCancellationRequested(); // before anything is created: a token that is cancelled before the call throws before the call does a thing
        ArgumentOutOfRangeException.ThrowIfLessThan(options.Threads, 1);
        ArgumentOutOfRangeException.ThrowIfNegative(options.ArenaCapBytes);
        ArgumentOutOfRangeException.ThrowIfNegative(options.ChildArenaCapBytes);
        ArgumentOutOfRangeException.ThrowIfNegative(options.Ph6CapBytes);
        ArgumentOutOfRangeException.ThrowIfNegative(options.RssAnonCapMb);
        if (!BitConverter.IsLittleEndian) throw new PlatformNotSupportedException("the file layouts are little endian");
        if (options.IncludeRmq && options.Resume) throw new ArgumentException("the RMQ section is not written by a resumable build (the stage records know nothing of it)", nameof(options));
        if (options.DerivedSections != CollectionSections.None && options.Resume) throw new ArgumentException("the derived document sections are not written by a resumable build (the stage records know nothing of them)", nameof(options));
        string target = Path.GetFullPath(targetPath);
        string directory = Path.GetDirectoryName(target) ?? ".";
        if (!Directory.Exists(directory)) throw new DirectoryNotFoundException($"the directory of {targetPath} does not exist");
        string tmp = target + ".tmp";
        IoCounters counters = options.Counters ?? new IoCounters();
        // what the input needs is asked before the first lock and before anything is made (work package S2.11): a stream without a work directory, or with Resume, is refused here, before any hook point; no I/O
        bool hasWorkDirectory = !string.IsNullOrEmpty(options.WorkDirectory);
        string? workRoot = hasWorkDirectory ? Path.GetFullPath(options.WorkDirectory!) : null;
        // S2.12b, item 3: with a work directory ALL the scratch is in it, the ingest (`<name>.tmp.in`) and the scratch of PH1 to PH6 with the state of a resumable build (`<name>.tmp.d`), under the lock of the work directory for this target, `<name>.tmp.scratch.lock` (S2.12c: it was called `<name>.tmp.in.lock` when it guarded the ingest only; it guards both directories since S2.12b, so it is named after the scratch);
        // the temporary container stays beside the target (the rename is atomic inside one file system). Without a work directory everything is beside the target, as it was.
        string scratch = workRoot is null ? tmp + ".d" : Path.Combine(workRoot, Path.GetFileName(target) + ".tmp.d");
        string ingestDirectory = Path.Combine(workRoot ?? directory, Path.GetFileName(target) + ".tmp.in");
        input.CheckBuildable(hasWorkDirectory);
        if (options.Resume && !input.Rereadable) throw new ArgumentException($"{input.Description} cannot be built with Resume: a stream cannot be read again after a failure, so there is nothing to resume from (build from a file)", nameof(options));
        // R02 (work package S2.12): the lock of the target is taken by EVERY build, before anything is created, deleted or written, and held until the build has removed what it made and, on success, renamed the container over the target. A build that finds it held is refused
        // here, with an IOException that names the target and the lock, having touched nothing of the other build. A scratch directory that the caller names is shared between builds of different targets; the name of the directory of the ingest in it is the file name of the target,
        // so two targets of one file name in two directories would use one: the second is refused, by the name of the scratch directory, as the second build of one target is
        using SesaBuildLock gate = SesaBuildLock.Acquire(target + ".lock", target);
        if (workRoot is not null) Directory.CreateDirectory(workRoot); // a work directory that does not exist is made, as the ingest always made it; the lock of the work directory lies in it
        using SesaBuildLock? scratchGate = workRoot is not null ? SesaBuildLock.Acquire(Path.Combine(workRoot, Path.GetFileName(target) + ScratchLockSuffix), target, $"the scratch directory {workRoot} (the scratch files of a target called {Path.GetFileName(target)}: its ingest and its phases)") : null;
        // the ingest is made AFTER both locks are held and is declared after them, so that it is disposed of BEFORE they are given up (a `using` is disposed in the reverse order): its disposal deletes the spool and the record table in `<target>.tmp.in` (or in the
        // work directory), a path that only the holder of the locks may delete. A build that a lock refuses has not made it, and what it would have cleaned up is the other build's
        using PackedSource ingest = input.Open(new IngestContext(ingestDirectory, hasWorkDirectory, counters)); // removes the spool and the scratch of the record table, whatever way the build ends
        IReservationSource source = options.Files?.Source ?? SystemReservationSource.Instance;
        long tStart = Stopwatch.GetTimestamp();
        using var whole = options.MeasureRss ? new RssSampler(new RssReader(options.ProcSource), 10) : null;
        whole?.Start();
        void Hook(string point)
        {
            cancellation.ThrowIfCancellationRequested();
            options.Hook?.Invoke(point);
            cancellation.ThrowIfCancellationRequested(); // a request made by the hook is honoured at that point
        }
        void Begin(EsaBuildPhase phase)
        {
            cancellation.ThrowIfCancellationRequested();
            options.Progress?.Invoke(phase, 0);
        }
        void End(EsaBuildPhase phase)
        {
            options.Progress?.Invoke(phase, 1);
            cancellation.ThrowIfCancellationRequested();
        }
        Hook(SesaHooks.Start);

        // ---- PH0: the alphabet, the counts, the hash (pass 1); what the layout needs
        using var ph0 = new PhaseRss(options);
        long t = Stopwatch.GetTimestamp();
        PackedTextWriterOptions PassOptions(EsaBuildPhase phase) => new()
        {
            BlockSymbols = options.TextBlockSymbols,
            WindowBytes = options.TextWindowBytes,
            Counters = counters,
            File = options.Files,
            Fsync = false,
            Cancellation = cancellation,
            RecordInput = options.Resume, // S2.17: a resumable build binds its state to the FASTA file that pass 1 reads (its size and the SHA-256 of its bytes); a build without Resume reads the file as it always did
            Progress = options.Progress is null ? null : (done, total) =>
            {
                if (total > 0 && done > 0 && done < total) options.Progress(phase, (double)done / total);
            },
        };
        Begin(EsaBuildPhase.Scan);
        PackedTextInfo info = ingest.Scan(PassOptions(EsaBuildPhase.Scan));
        double secScan = Elapsed(t);
        End(EsaBuildPhase.Scan);
        long n = info.N;
        DocMapTable? table = ingest.Table; // the record table of a FASTA input (null for every other input and for a FASTA without a record)
        long docMapRecords = table?.Count ?? 0, docMapNames = table?.NamesBytes ?? 0, docMapLength = table?.PayloadLength ?? 0;
        uint docMapCrc = table?.Crc ?? 0;
        CollectionInfo? collection = ingest.Collection; // a FASTA input with a separator (work package S3.6): the COLLECTION section behind DOCMAP
        if (options.DerivedSections != CollectionSections.None) CheckDerived(options, n, collection); // S3.8: refused by name before the container is created, whatever the size of the collection
        Hook(SesaHooks.Scanned);
        options.BetweenPasses?.Invoke();
        ChildCodec childCodec = ChildCodecFor(n, options.ChildCodec);
        SesaPlan plan = SesaLayout.Plan(info, options.IncludePsi, options.IncludeRmq, docMapLength, collection is null ? 0 : CollectionSection.PayloadBytes);
        SesaResumeRun? run = options.Resume ? SesaResumeRun.Load(options, tmp, scratch, info, plan, childCodec, counters, docMapCrc, ingest.Identity, input.Description) : null;
        bool resumed = run?.Accepted == true;
        string scratchVolume = workRoot ?? directory;
        if (resumed)
        {
            // the container exists: what is still to come is the scratch of the stages that are not done, less what already exists, and what the resume frees first
            long need = ResumeNeedBytes(n, options.IncludePsi, run!.Skipped, run.ExistingScratchBytes);
            CheckFreeSpace(source, directory, scratchVolume, 0, need, run.ReclaimableContainerBytes, run.ReclaimableScratchBytes, resumed: true);
        }
        else
        {
            CheckFreeSpace(source, directory, scratchVolume, plan.ReservedLength, ScratchBytesPerChar * n, 0, 0, resumed: false);
        }

        if (resumed) run!.Prepare();
        else DeleteStale(tmp, scratch);
        bool published = false;
        MappedOutputFile? container = null;
        MappedTextReader? text = null;
        try
        {
            Begin(EsaBuildPhase.Create);
            t = Stopwatch.GetTimestamp();
            Directory.CreateDirectory(scratch);
            if (resumed)
            {
                // the part behind the reserved length that an interrupted growth added is cut off, so that PH4 grows and reserves it again, whole, unless the LCP stage is done and the file is as it left it; and every byte that
                // no kept stage has a CRC for (the header page, the padding, the room of BUILD_INFO, the slots that a writer never writes, whatever the stages that are not kept left) is made zero, as in a new file (1b.9e.1)
                long? cut = run!.Has(SesaStages.Lcp) ? null : plan.ReservedLength;
                long tClear = Stopwatch.GetTimestamp();
                container = MappedOutputFile.OpenExisting(tmp, cut, run.KeptContainerRanges(), hold: true);
                run.NoteCleared(container.Cleared, Elapsed(tClear));
            }
            else
            {
                container = MappedOutputFile.Create(tmp, plan.ReservedLength, options.Files, hold: true); // the handle that creates the file stays open until the build ends: the header and the magic are written through it
            }
            double secCreate = Elapsed(t);
            ReservationOutcome reservation = container.Outcome;
            Hook(SesaHooks.Created);
            End(EsaBuildPhase.Create);

            Begin(EsaBuildPhase.Pack);
            t = Stopwatch.GetTimestamp();
            bool packedKept = run?.Has(SesaStages.Packed) == true;
            if (!packedKept)
            {
                using (MappedWindowWriter w = container.CreateWriter(plan.TextOffset, plan.TextLength, options.TextWindowBytes, counters)) ingest.Pack(info, w, PassOptions(EsaBuildPhase.Pack));
                WriteSection(container, plan.AlphabetOffset, [.. info.Letters.Select(l => (ushort)l)], options.TextWindowBytes, counters);
                WriteSection(container, plan.CountsOffset, [.. info.Counts.Select(c => (ulong)c)], options.TextWindowBytes, counters);
                if (table is not null)
                {
                    using MappedWindowWriter w = container.CreateWriter(plan.DocMapOffset, plan.DocMapLength, options.TextWindowBytes, counters);
                    table.Stream(w.Append); // the record table streams from its scratch files into its section
                }
            }
            double secPack = Elapsed(t);
            if (run is not null && !packedKept) run.CommitPacked(container);
            double? rssPh0 = ph0.Stop();
            ingest.ReleaseInput(); // the spool of a stream and the scratch of the record table are not needed any more: PH1 to PH6 do not hold them
            End(EsaBuildPhase.Pack);
            Hook(SesaHooks.Packed);
            text = MappedTextReader.OpenRegion(tmp, plan.TextOffset, plan.TextLength, n, info.Bits);

            // ---- PH1-PH3: the suffix array, straight into its section
            var saOptions = new SaBuildOptions
            {
                ScratchDir = scratch,
                Threads = options.Threads,
                Period = options.Period,
                ExactPeriod = options.ExactPeriod,
                ScaleN = options.ScaleN,
                RuleN = options.RuleN,
                ArenaCapBytes = options.ArenaCapBytes,
                Tuning = options.SaTuning,
                Seed = options.Seed,
                Counters = counters,
                Files = options.Files,
                ArenaGuards = options.ArenaGuards,
                VerifyRanks = options.VerifyRanks,
                MeasureRss = options.MeasureRss,
                ProcSource = options.ProcSource,
                RssAnonCapMb = options.RssAnonCapMb,
                Trace = options.SaTrace,
                Checkpoint = run is null ? null : new SaCheckpoint(run, container),
                Cancellation = cancellation,
                Progress = options.Progress,
            };
            SaBuildResult sa;
            if (run?.Has(SesaStages.Sa) == true)
            {
                // PH1 to PH3 are done: the phases begin and end at once
                foreach (EsaBuildPhase done in new[] { EsaBuildPhase.SampleRanks, EsaBuildPhase.SuffixArray })
                {
                    Begin(done);
                    End(done);
                }
                sa = SkippedSa(n, saOptions, container.Outcome);
            }
            else
            {
                sa = SaBuilder.Build(text, container, plan.SaOffset, saOptions);
            }
            Hook(SesaHooks.SaBuilt);

            // ---- PH4-PH5: LCP (placed behind the sections known after PH0, once its width is known), overflow list and child table, straight into their sections
            SesaTail? tail = null;
            ReservationOutcome? growth = null;
            long grown = 0;
            LcpPlacement Place(LcpPlacementRequest request)
            {
                tail = SesaLayout.PlaceTail(plan, request.Kind, request.OverflowCount);
                long growthBytes = tail.FinalLength - container.Length;
                long spillBound = SpillBytesPerEntry * (request.MaxLcp + 1);
                CheckFreeSpace(source, directory, scratchVolume, growthBytes, spillBound, 0, 0, resumed: false, what: "the LCP sections and the spill of the scan stack");
                if (growthBytes > 0)
                {
                    growth = container.Grow(tail.FinalLength, options.Files, counters);
                    grown = growthBytes;
                }
                Hook(SesaHooks.LcpPlaced);
                return new LcpPlacement(container, plan.LcpOffset, tail.OverflowOffset);
            }
            var lcpOptions = new LcpChildOptions
            {
                ScratchDir = scratch,
                Threads = options.Threads,
                Codec = childCodec,
                ScaleN = options.ScaleN,
                RuleN = options.RuleN,
                ArenaCapBytes = options.ArenaCapBytes,
                ChildArenaCapBytes = options.ChildArenaCapBytes,
                Tuning = options.LcpTuning,
                Counters = counters,
                Files = options.Files,
                ArenaGuards = options.ArenaGuards,
                MeasureRss = options.MeasureRss,
                ProcSource = options.ProcSource,
                RssAnonCapMb = options.RssAnonCapMb,
                Trace = options.LcpTrace,
                Cancellation = cancellation,
            };
            Begin(EsaBuildPhase.LcpChild);
            LcpChildResult lcp;
            bool lcpKept = run?.Has(SesaStages.Lcp) == true;
            if (lcpKept)
            {
                SesaStageRecord kept = run!.Record(SesaStages.Lcp);
                tail = SesaLayout.PlaceTail(plan, (LcpKind)kept.Value("kind"), kept.Value("overflow"));
                lcp = SkippedLcp(n, lcpOptions, tail, kept, container.Outcome);
                Hook(SesaHooks.LcpPlaced);
            }
            else
            {
                lcp = SectionLcpChildBuilder.Build(tmp, plan.SaOffset, text, container, plan.ChildOffset, Place, lcpOptions);
            }
            SesaTail placed = tail ?? throw new InvalidOperationException("PH4 did not ask for the placement of the LCP");
            if (run is not null && !lcpKept) run.CommitLcp(container, placed, lcp.Scan);
            End(EsaBuildPhase.LcpChild);
            Hook(SesaHooks.LcpChildBuilt);

            // ---- PH6 (optional): the BWT as scratch, then PSI by the sigma-way distribution, straight into its section
            BwtResult? bwt = null;
            PsiStats? psi = null;
            double secBwt = 0, secPsi = 0;
            double? rssPh6 = null;
            long primaryRow = -1;
            if (options.IncludePsi)
            {
                if (run?.Has(SesaStages.Psi) == true)
                {
                    primaryRow = run.PrimaryRow();
                    Begin(EsaBuildPhase.Bwt);
                    End(EsaBuildPhase.Bwt);
                    Hook(SesaHooks.BwtBuilt);
                    Begin(EsaBuildPhase.Psi);
                    End(EsaBuildPhase.Psi);
                    Hook(SesaHooks.PsiBuilt);
                }
                else
                {
                    using var ph6 = new PhaseRss(options);
                    (bwt, psi, secBwt, secPsi) = RunPh6(options, counters, scratch, tmp, plan, info, text, container, Hook, run, Begin, End);
                    rssPh6 = ph6.Stop();
                    primaryRow = bwt.PrimaryRow;
                }
            }

            // ---- the RMQ section (optional, S2.5): the pyramid of the LCP section, one sequential pass over it, into its section
            double secRmq = 0;
            if (placed.RmqLength > 0)
            {
                Begin(EsaBuildPhase.Rmq);
                t = Stopwatch.GetTimestamp();
                uint[] levels = RmqWriter.Build(tmp, placed.Kind, plan.LcpOffset, n + 1, placed.OverflowOffset, placed.OverflowCount, counters, cancellation: cancellation);
                WriteSection(container, placed.RmqOffset, levels, options.TextWindowBytes, counters);
                secRmq = Elapsed(t);
                End(EsaBuildPhase.Rmq);
            }

            // ---- PH7: BUILD_INFO, the checksums, the header page, the atomic publication
            Begin(EsaBuildPhase.Checksums);
            using var seal = new PhaseRss(options);
            t = Stopwatch.GetTimestamp();
            string buildInfo = BuildInfoText(info, placed.Kind, placed.OverflowCount, options.IncludePsi, childCodec);
            byte[] infoBytes = Encoding.UTF8.GetBytes(buildInfo);
            CheckBuildInfoFits(infoBytes.Length, plan.BuildInfoCapacity);
            WriteSection(container, plan.BuildInfoOffset, infoBytes, options.TextWindowBytes, counters);
            if (collection is { } collectionInfo) WriteSection(container, plan.CollectionOffset, CollectionSection.Encode(collectionInfo), options.TextWindowBytes, counters);
            Hook(SesaHooks.InfoWritten);
            container.Complete(fsync: false);
            text.Dispose();
            text = null;
            container.ReleaseMapping(); // the mapping is given up, the handle that created the file is not: the header and the magic go through it
            CheckContainerLength(container.HeldLength, placed.FinalLength);

            (int Kind, long Offset, long Length)[] ranges = SectionRanges(plan, placed, infoBytes.Length);
            (uint Crc, SesaCrcRow Row)[] sums = SesaChecksums.Compute(tmp, ranges, cancellation: cancellation);
            double secCrc = Elapsed(t);
            Hook(SesaHooks.Checksummed);
            End(EsaBuildPhase.Checksums);

            Begin(EsaBuildPhase.Seal);
            t = Stopwatch.GetTimestamp();
            SesaSection[] sections = BuildSections(plan, placed, info, primaryRow, buildInfo, infoBytes.Length, sums.Select(s => s.Crc).ToArray(), ranges, childCodec, docMapRecords, docMapNames, collection);
            var header = new SesaHeader
            {
                TextLength = n,
                NodeCount = lcp.Scan.NodeCount,
                FileSize = placed.FinalLength,
                LrsDepth = lcp.Scan.LrsDepth,
                LrsRank = lcp.Scan.LrsDepth == 0 ? -1 : lcp.Scan.LrsRank,
                PosWidth = 4,
                Sigma = info.Sigma,
                TextSha256 = Convert.FromHexString(info.Sha256),
            };
            byte[] page = SesaFormat.EncodeHeaderPage(header, sections, withMagic: false);
            container.WriteAt(page, 0, counters); // through the handle that created the file, not through a second open of the path: the bytes go to the file that this build made, whatever the name tmp has come to mean
            Hook(SesaHooks.HeaderWritten);
            if (options.Fsync) container.FlushToDisk(counters);
            Hook(SesaHooks.HeaderSynced);
            container.WriteAt(SesaFormat.Magic, 0, counters); // the magic is written last: a file without it is not an index
            if (options.Fsync) container.FlushToDisk(counters);
            Hook(SesaHooks.MagicWritten);
            CheckSameFile(tmp, page, placed.FinalLength); // the rename publishes the file that this build created and no other
            options.Progress?.Invoke(EsaBuildPhase.Seal, 1); // the last report: everything of the phase is done but the rename
            cancellation.ThrowIfCancellationRequested(); // the last place at which a request is honoured: from here the container is published
            container.Dispose();
            container = null;
            long finalSize = placed.FinalLength;
            IReadOnlyList<SesaSection> finalSections = sections;
            if (options.DerivedSections != CollectionSections.None)
            {
                // S3.8: the derived sections are appended to the complete temporary container and the header page is rewritten, before the rename publishes it (the lock of the target is held)
                DerivedSectionWriter.Outcome derived = DerivedSectionWriter.Add(tmp, options.DerivedSections, options.Fsync, EsaDerivedSections.DefaultBuildBudgetBytes, cancellation);
                finalSize = derived.FileSize;
                finalSections = derived.Sections;
            }

            File.Move(tmp, target, overwrite: true);
            published = true;
            DeleteDirectoryQuietly(scratch);
            double secSeal = Elapsed(t);
            double? rssSeal = seal.Stop();

            RssStats all = whole?.Stop() ?? default;
            double? anonMb = all.Available ? all.MaxRssAnonKb * 1024.0 / 1e6 : null;
            RssVerdict verdict = RssVerdict.Unavailable;
            if (anonMb is { } mb) verdict = mb <= options.RssAnonCapMb ? RssVerdict.Within : RssVerdict.Exceeded;
            return new SesaBuildResult
            {
                TargetPath = target,
                N = n,
                Sigma = info.Sigma,
                Bits = info.Bits,
                FileSize = finalSize,
                Header = header with { FileSize = finalSize },
                Sections = finalSections,
                LcpKind = placed.Kind,
                OverflowCount = placed.OverflowCount,
                NodeCount = lcp.Scan.NodeCount,
                InternalCount = lcp.Scan.InternalCount,
                LrsDepth = lcp.Scan.LrsDepth,
                LrsRank = header.LrsRank,
                MaxLcp = lcp.Scan.MaxLcp,
                HasPsi = options.IncludePsi,
                PrimaryRow = primaryRow,
                Sa = sa,
                Lcp = lcp,
                Psi = psi,
                Bwt = bwt,
                Io = counters.Snapshot(),
                Seconds = new SesaPhaseSeconds
                {
                    Scan = secScan,
                    Create = secCreate,
                    Pack = secPack,
                    Ph1 = sa.Ph1Seconds,
                    Ph23 = sa.Ph23Seconds,
                    Ph45 = lcp.Seconds,
                    Bwt = secBwt,
                    Psi = secPsi,
                    Rmq = secRmq,
                    Crc = secCrc,
                    Seal = secSeal,
                    Total = Elapsed(tStart),
                },
                Rss = new SesaPhaseRss { Ph0 = rssPh0, Ph1 = sa.Ph1RssAnonPeakMb, Ph23 = sa.Ph23RssAnonPeakMb, Ph45 = lcp.RssAnonPeakMb, Ph6 = rssPh6, Seal = rssSeal },
                RssAnonPeakMb = anonMb,
                RssVerdict = verdict,
                ArenaPeakBytes = Math.Max(Math.Max(sa.Ph1ArenaPeakBytes, sa.Ph23ArenaPeakBytes), Math.Max(lcp.ArenaPeakBytes + lcp.ChildArenaPeakBytes, psi?.MappedBoundBytes ?? 0)),
                ScratchPeakBytes = counters.ScratchPeakBytes,
                Reservation = reservation,
                GrowthReservation = growth,
                GrownBytes = grown,
                CrcRows = sums.Select(s => s.Row).ToArray(),
                Resume = run?.Report(),
                DocMapRecords = docMapRecords,
                DocMapBytes = docMapLength,
                SpoolBytes = ingest.SpoolBytes,
                ThreadsUsed = Math.Max(1, Math.Max(Math.Max(sa.Ph1Workers, sa.Ph23Workers), lcp.Lcp.Workers)), // a stage that a resumed build found done started no worker
            };
        }
        finally
        {
            text?.Dispose();
            container?.Dispose();
            bool keep = !published && run is { Keeps: true }; // a build that records its stages leaves them for the next call when it fails
            if (!published && !keep) DeleteQuietly(tmp);
            if (!keep) DeleteDirectoryQuietly(scratch);
        }
    }

    /// <summary>
    /// The pre-flight of the disk space (work package S2.12b, item 3: it asked about the directory of the target only, because the scratch was beside the target; work package S2.12c, item 1: what one volume is): the volume of the container needs <paramref name="containerBytes"/> and the volume of
    /// the scratch directory needs <paramref name="scratchBytes"/>. The two directories are ONE volume, and the two needs are ONE sum against its room, in any of three cases: (1) they are the same directory; (2) <see cref="IReservationSource.VolumeOf"/> knows both and the two are equal (the same
    /// mount point: another process that writes to the volume between the two readings makes them differ, and two readings of one volume must not be taken for two volumes, or the sum would not be enforced); (3) both readings are known and equal (the old rule, kept on the conservative side: a bind mount or a sub-volume
    /// shows the room of one pool under two mount points, and two different volumes with equal rooms are then taken for one, which errs towards a refusal of a build that would have fitted, the safe side). Otherwise (different mounts, or a mount that is not known, and different readings) they are two volumes and each is checked
    /// against its own need, with what a resume frees counted on the volume where it is freed. The room of one volume read twice is the LOWER of the two known readings. A directory whose room is unknown (-1) is not checked; a source that does not say where a directory lies (the default
    /// of <see cref="IReservationSource.VolumeOf"/>) is judged by the readings alone. The readings and the volumes are what <see cref="IReservationSource"/> says, which is also the injection point of the tests.
    /// </summary>
    /// <exception cref="IOException">A volume has less room than the build needs of it (the message names the directory).</exception>
    internal static void CheckFreeSpace(IReservationSource source, string containerDirectory, string scratchDirectory, long containerBytes, long scratchBytes, long reclaimableContainerBytes, long reclaimableScratchBytes, bool resumed = false, string? what = null)
    {
        long freeContainer = source.AvailableFreeBytes(containerDirectory);
        bool sameDirectory = string.Equals(Path.GetFullPath(containerDirectory), Path.GetFullPath(scratchDirectory), StringComparison.Ordinal);
        long freeScratch = sameDirectory ? freeContainer : source.AvailableFreeBytes(scratchDirectory);
        string subject = resumed ? "the resumed build" : "the build";
        if (sameDirectory || SameMount(source, containerDirectory, scratchDirectory) || (freeContainer >= 0 && freeContainer == freeScratch))
        {
            long free = LowerKnown(freeContainer, freeScratch); // one volume read twice: the lower reading is the room
            long need = containerBytes + scratchBytes;
            long reclaim = reclaimableContainerBytes + reclaimableScratchBytes;
            if (free < 0 || free + reclaim >= need) return;
            string freed = reclaim > 0 ? $" and {reclaim} more are freed first" : "";
            if (what is not null) throw new IOException($"not enough free space in {containerDirectory} for {what}: {containerBytes} + {scratchBytes} bytes needed, {free} bytes are available{freed}");
            if (resumed) throw new IOException($"not enough free space in {containerDirectory}: the resumed build needs about {need} bytes for the stages that are not done ({ScratchBytesPerChar} bytes per character of scratch at most), {free} bytes are available{freed}");
            throw new IOException($"not enough free space in {containerDirectory}: the build needs about {need} bytes (the container {containerBytes} and {ScratchBytesPerChar} bytes per character of scratch), {free} bytes are available");
        }
        if (freeContainer >= 0 && containerBytes > 0 && freeContainer + reclaimableContainerBytes < containerBytes) throw new IOException($"not enough free space in {containerDirectory} for the container{(what is null ? "" : " (" + what + ")")}: {subject} needs about {containerBytes} bytes there, {freeContainer} bytes are available{(reclaimableContainerBytes > 0 ? $" and {reclaimableContainerBytes} more are freed first" : "")}");
        if (freeScratch >= 0 && scratchBytes > 0 && freeScratch + reclaimableScratchBytes < scratchBytes) throw new IOException($"not enough free space in {scratchDirectory} for the scratch files{(what is null ? "" : " (" + what + ")")}: {subject} needs about {scratchBytes} bytes there ({ScratchBytesPerChar} bytes per character at most), {freeScratch} bytes are available{(reclaimableScratchBytes > 0 ? $" and {reclaimableScratchBytes} more are freed first" : "")}");
    }

    /// <summary>The lower of two readings of the room of one volume, an unknown one (-1) not counting; -1 when neither is known.</summary>
    private static long LowerKnown(long a, long b)
    {
        if (a < 0) return b;
        return b < 0 ? a : Math.Min(a, b);
    }

    /// <summary>The two directories lie on one mount point: the source knows both volumes (null is not a volume: two directories whose volume is not known are not "the same volume") and they are equal.</summary>
    private static bool SameMount(IReservationSource source, string containerDirectory, string scratchDirectory)
    {
        string? container = source.VolumeOf(containerDirectory);
        return container is not null && string.Equals(container, source.VolumeOf(scratchDirectory), StringComparison.Ordinal);
    }

    /// <summary>The name of the lock of the scratch directory of a target, after the file name of the target: <c>&lt;scratch&gt;/&lt;name&gt;.tmp.scratch.lock</c> guards the whole scratch of the target (<c>&lt;name&gt;.tmp.in</c> and <c>&lt;name&gt;.tmp.d</c>; it was <c>.tmp.in.lock</c> in S2.12, when it guarded the ingest only).</summary>
    internal const string ScratchLockSuffix = ".tmp.scratch.lock";

    /// <summary>Bytes per character of scratch that the pre-flight reserves: the peak of PH4 in base mode (E4: 12.0 B/char) plus the rank file.</summary>
    internal const int ScratchBytesPerChar = 12;

    /// <summary>The bytes of scratch that the stages still to run will need (the pre-flight of a resume), from the stages that are kept and the bytes of scratch files that already exist.</summary>
    internal static long ResumeNeedBytes(long n, bool psi, IReadOnlyCollection<string> kept, long existingScratchBytes)
    {
        long need = ScratchBytesPerChar * n;
        if (kept.Contains(SesaStages.Lcp))
        {
            // only the BWT file is still to be created; PSI is written into the container, which is reserved
            bool bwtToCome = psi && !kept.Contains(SesaStages.Psi);
            need = bwtToCome ? n + 1 : 0;
        }
        return Math.Max(0, need - existingScratchBytes);
    }

    /// <summary>What a build that found PH1-PH3 done reports for them: the sizes that its options would give and nothing that ran.</summary>
    private static SaBuildResult SkippedSa(long n, SaBuildOptions options, ReservationOutcome outcome) => new()
    {
        Parameters = SaBuildRules.Resolve(n, options),
        N = n,
        Dcs = new ExtDcsStats(),
        Sort = new SortStats(),
        Reservation = outcome,
    };

    /// <summary>What a build that found PH4-PH5 done reports for them: the numbers that the stage recorded.</summary>
    private static LcpChildResult SkippedLcp(long n, LcpChildOptions options, SesaTail tail, SesaStageRecord record, ReservationOutcome outcome)
    {
        long depth = record.Value("lrs_depth");
        return new LcpChildResult
        {
            Parameters = LcpChildRules.Resolve(n, options),
            Lcp = new ExtLcpStats { Kind = tail.Kind, N = n, OverflowCount = tail.OverflowCount, Reservation = outcome },
            Scan = new ChildScanResult
            {
                N = n,
                InternalCount = record.Value("internal_count"),
                NodeCount = record.Value("node_count"),
                LrsDepth = (uint)depth,
                LrsRank = depth == 0 ? 0 : (uint)record.Value("lrs_rank"),
                MaxLcp = record.Value("max_lcp"),
            },
            Reservation = outcome,
        };
    }

    /// <summary>The window of <see cref="SaBuilder"/> onto the recording of the build: the rank file after PH1, the suffix array after PH3.</summary>
    private sealed class SaCheckpoint(SesaResumeRun run, MappedOutputFile container) : ISaCheckpoint
    {
        public DifferenceCover? Cover => run.Cover;

        public bool KeepRanks => run.Vouches("ranks.bin");

        public double CheckpointSeconds => run.CheckpointSeconds;

        public bool TryReuseRanks(DifferenceCover cover) => run.Has(SesaStages.Ranks);

        public void RanksBuilt(DifferenceCover cover) => run.CommitRanks(cover);

        public void SaWritten() => run.CommitSa(container);
    }

    /// <summary>Bytes of one entry of the scan stack of PH5 (the upper bound of its spill is this times the depth).</summary>
    internal const int SpillBytesPerEntry = 16;

    private static (BwtResult Bwt, PsiStats Psi, double SecBwt, double SecPsi) RunPh6(SesaBuildOptions options, IoCounters counters, string scratch, string tmp, SesaPlan plan, PackedTextInfo info, MappedTextReader text, MappedOutputFile container, Action<string> hook, SesaResumeRun? run, Action<EsaBuildPhase> begin, Action<EsaBuildPhase> end)
    {
        long n = info.N;
        string dir = Path.Combine(scratch, "ph6");
        Directory.CreateDirectory(dir);
        string bwtPath = Path.Combine(dir, "bwt.bin");
        var budget = new ArenaBudget(options.Ph6CapBytes);
        SesaPh6Tuning tune = options.Ph6Tuning;
        int window = tune.WindowBytes ?? MappedWindowWriter.DefaultWindowBytes;
        begin(EsaBuildPhase.Bwt);
        long t = Stopwatch.GetTimestamp();
        bool bwtKept = run?.Has(SesaStages.Bwt) == true;
        BwtResult bwt = bwtKept
            ? new BwtResult(n, run!.PrimaryRow(), [.. info.Counts]) // an earlier run built it, its counts were those of the text, and the file verified
            : BwtPass.Build(tmp, plan.SaOffset, text, info.Sigma, bwtPath, new BwtOptions
            {
                ReadBytes = tune.ReadBytes ?? 1 << 20,
                WindowBytes = window,
                Budget = budget,
                ArenaGuards = options.ArenaGuards,
                Counters = counters,
                Files = options.Files,
                Cancellation = options.Cancellation,
            });
        double secBwt = bwtKept ? 0 : Elapsed(t);
        counters.AddScratch(n + 1); // the BWT file is scratch until PSI is built
        try
        {
            if (!bwt.Counts.AsSpan().SequenceEqual(info.Counts)) throw new InvalidDataException("the symbol counts of the BWT differ from those of the text: the suffix array does not belong to the text");
            if (run is not null && !bwtKept) run.CommitBwt(bwt.PrimaryRow);
            end(EsaBuildPhase.Bwt);
            hook(SesaHooks.BwtBuilt);
            begin(EsaBuildPhase.Psi);
            t = Stopwatch.GetTimestamp();
            PsiStats psi = PsiStream.Build(bwtPath, n, bwt.PrimaryRow, info.Counts, container, plan.PsiOffset, new PsiOptions
            {
                WindowBytes = window,
                SymbolsPerPass = tune.SymbolsPerPass ?? 64,
                ReadBytes = tune.ReadBytes ?? 1 << 20,
                WindowCapBytes = options.Ph6CapBytes,
                Budget = budget,
                ArenaGuards = options.ArenaGuards,
                Counters = counters,
                Cancellation = options.Cancellation,
            });
            double secPsi = Elapsed(t);
            run?.CommitPsi(container, bwt.PrimaryRow);
            File.Delete(bwtPath);
            Directory.Delete(dir);
            end(EsaBuildPhase.Psi);
            hook(SesaHooks.PsiBuilt);
            return (bwt, psi, secBwt, secPsi);
        }
        finally
        {
            counters.RemoveScratch(n + 1);
            if (run is null || !run.Vouches("ph6/bwt.bin")) DeleteQuietly(bwtPath); // the state vouches for it: a failure of PSI must not lose the BWT
        }
    }

    private static void WriteSection<T>(MappedOutputFile container, long offset, T[] values, int window, IoCounters counters)
        where T : unmanaged
        => WriteSection(container, offset, MemoryMarshal.AsBytes(values.AsSpan()), window, counters);

    private static void WriteSection(MappedOutputFile container, long offset, ReadOnlySpan<byte> bytes, int window, IoCounters counters)
    {
        using MappedWindowWriter w = container.CreateWriter(offset, bytes.Length, window, counters);
        w.Append(bytes);
    }

    /// <summary>The payload ranges of the sections in file order (the order of the table).</summary>
    private static (int Kind, long Offset, long Length)[] SectionRanges(SesaPlan plan, SesaTail tail, int infoLength)
    {
        var list = new List<(int, long, long)>
        {
            (SesaFormat.KindText, plan.TextOffset, plan.TextLength),
            (SesaFormat.KindAlphabet, plan.AlphabetOffset, plan.AlphabetLength),
            (SesaFormat.KindCounts, plan.CountsOffset, plan.CountsLength),
        };
        if (plan.DocMapLength > 0) list.Add((SesaFormat.KindDocMap, plan.DocMapOffset, plan.DocMapLength));
        if (plan.CollectionLength > 0) list.Add((SesaFormat.KindCollection, plan.CollectionOffset, plan.CollectionLength));
        list.Add((SesaFormat.KindSa, plan.SaOffset, plan.SaLength));
        list.Add((SesaFormat.KindChild, plan.ChildOffset, plan.ChildLength));
        if (plan.Psi) list.Add((SesaFormat.KindPsi, plan.PsiOffset, plan.PsiLength));
        list.Add((SesaFormat.KindBuildInfo, plan.BuildInfoOffset, infoLength));
        list.Add((SesaFormat.KindLcp, plan.LcpOffset, tail.LcpLength));
        if (tail.OverflowCount > 0) list.Add((SesaFormat.KindLcpOverflow, tail.OverflowOffset, tail.OverflowLength));
        if (tail.RmqLength > 0) list.Add((SesaFormat.KindRmq, tail.RmqOffset, tail.RmqLength));
        return [.. list];
    }

    private static SesaSection[] BuildSections(SesaPlan plan, SesaTail tail, PackedTextInfo info, long primaryRow, string buildInfo, int infoLength, uint[] crcs, (int Kind, long Offset, long Length)[] ranges, ChildCodec childCodec, long docMapRecords, long docMapNames, CollectionInfo? collection = null)
    {
        long rows = plan.N + 1;
        const int required = SesaFormat.FlagRequired | SesaFormat.FlagHasCrc;
        const int optional = SesaFormat.FlagHasCrc;
        var sections = new SesaSection[ranges.Length];
        for (int i = 0; i < ranges.Length; i++)
        {
            (int kind, long offset, long length) = ranges[i];
            sections[i] = kind switch
            {
                SesaFormat.KindText => new SesaSection(kind, required, offset, length, plan.N, 0, PackedTextFormat.CodecId, info.Bits, 0, crcs[i]),
                SesaFormat.KindAlphabet => new SesaSection(kind, required, offset, length, info.Sigma, 2, 1, 0, 0, crcs[i]),
                SesaFormat.KindCounts => new SesaSection(kind, optional, offset, length, info.Sigma, 8, 1, 0, 0, crcs[i]),
                SesaFormat.KindDocMap => new SesaSection(kind, optional, offset, length, docMapRecords, 4, 1, docMapNames, 0, crcs[i]),
                SesaFormat.KindCollection => new SesaSection(kind, optional, offset, length, collection!.Value.Documents, 0, CollectionSection.Version, collection.Value.Separator, 0, crcs[i]),
                SesaFormat.KindSa => new SesaSection(kind, required, offset, length, rows, 4, 1, 0, 0, crcs[i]),
                SesaFormat.KindChild => new SesaSection(kind, required, offset, length, rows, 4, childCodec == ChildCodec.Tagged ? SesaFormat.ChildCodecTagged : SesaFormat.ChildCodecPacked, 0, 0, crcs[i]),
                SesaFormat.KindPsi => new SesaSection(kind, optional, offset, length, rows, 4, 1, primaryRow, 0, crcs[i]),
                SesaFormat.KindBuildInfo => new SesaSection(kind, optional, offset, length, buildInfo.Count(c => c == '\n'), 0, 1, 0, 0, crcs[i]),
                SesaFormat.KindLcp => new SesaSection(kind, required, offset, length, rows, tail.LcpWidth, tail.Kind switch { LcpKind.U8 => 1, LcpKind.U16 => 2, _ => 3 }, tail.OverflowCount, 0, crcs[i]),
                SesaFormat.KindLcpOverflow => new SesaSection(kind, required, offset, length, tail.OverflowCount, 8, 1, 0, 0, crcs[i]),
                SesaFormat.KindRmq => new SesaSection(kind, optional, offset, length, length / 4, 4, 1, SesaFormat.RmqFanout, 0, crcs[i]),
                _ => throw new InvalidOperationException($"unknown section kind {kind}"),
            };
        }
        _ = infoLength;
        return sections;
    }

    /// <summary>
    /// The pre-flight of the derived sections (work package S3.8), right after pass 1 of the input and before the container is created: the input must be a separated collection (a FASTA input with <see cref="FastaOptions.Separator"/> and at least one record), and
    /// the collection must fit the budget of the passes (<see cref="EsaDerivedSections.CheckBuild"/>), refused by name.
    /// </summary>
    /// <exception cref="ArgumentException">The input is no separated collection.</exception>
    /// <exception cref="NotSupportedException">The collection needs more than the budget.</exception>
    internal static void CheckDerived(SesaBuildOptions options, long textLength, CollectionInfo? collection)
    {
        CollectionSections kinds = options.DerivedSections;
        if (collection is not { } info) throw new ArgumentException("the derived document sections describe a separated collection: the input has no documents to separate (a FASTA input read with FastaOptions.Separator and with at least one record is needed)", nameof(options));
        EsaDerivedSections.CheckBuild(kinds, textLength, info.Documents, EsaDerivedSections.DefaultBuildBudgetBytes, (kinds & CollectionSections.DocBits) != 0);
    }

    /// <summary>BUILD_INFO is written into a room of fixed size that the layout reserved before it was known (4,096 bytes); a text that would overrun it would overwrite the next section, so it is refused.</summary>
    /// <exception cref="InvalidOperationException">The text of <paramref name="length"/> bytes does not fit <paramref name="capacity"/>.</exception>
    internal static void CheckBuildInfoFits(int length, long capacity)
    {
        if (length > capacity) throw new InvalidOperationException($"BUILD_INFO has {length} bytes, the reserved room is {capacity}");
    }

    /// <summary>The container, closed, has exactly the length that the layout planned (a file that is shorter or longer is not the container that the table describes).</summary>
    internal static void CheckContainerLength(long actual, long planned)
    {
        if (actual != planned) throw new InvalidOperationException($"the container has {actual} bytes, expected {planned}");
    }

    /// <summary>
    /// The file at <paramref name="tmp"/> is the file that this build created and wrote its header into (work package S2.12, review row R02): it has the length that the layout planned and its first page, the header and the magic, is byte for byte the page that the
    /// build wrote through its own handle. The lock keeps another build of the target from replacing it; this finds a replacement by anything else (a tool, a person, a build of an older version that took no lock) before the rename publishes it.
    /// </summary>
    /// <exception cref="IOException">The file at the path is not the file that the build wrote.</exception>
    internal static void CheckSameFile(string tmp, byte[] page, long plannedLength)
    {
        var expected = new byte[page.Length];
        page.CopyTo(expected, 0);
        SesaFormat.Magic.CopyTo(expected);
        var found = new byte[page.Length];
        long length;
        try
        {
            using var file = new CountedFile(tmp, FileMode.Open, FileAccess.Read);
            length = file.Length;
            if (length >= page.Length) file.ReadExactAt(found, 0);
        }
        catch (Exception e) when (e is FileNotFoundException or DirectoryNotFoundException)
        {
            throw new IOException($"the temporary file {tmp} is gone: the container that this build wrote is not the file that the name {tmp} names any more, and it is not published", e);
        }
        if (length != plannedLength || !found.AsSpan().SequenceEqual(expected)) throw new IOException($"the temporary file {tmp} is not the file that this build created (its length or its header page differ from what the build wrote): it is not published");
    }

    /// <summary>The text of the BUILD_INFO section: everything that is a fact about the output, nothing about the run (no time, no thread count, no sizes), so that the same input gives the same bytes.</summary>
    internal static string BuildInfoText(PackedTextInfo info, LcpKind kind, long overflowCount, bool psi, ChildCodec childCodec)
        => string.Create(CultureInfo.InvariantCulture,
            $"format=SESA 1.0\nwriter=SuffixTree.Esa.External.SesaBuilder 1\nalgorithm=B-DCS (ADR-004)\nn={info.N}\nsigma={info.Sigma}\ntext=codec 4, {info.Bits} bits per symbol\nlcp={kind}, {overflowCount} overflow entries\nchild=layout A, {(childCodec == ChildCodec.Tagged ? "tagged" : "packed")}\npsi={(psi ? "yes" : "no")}\n");

    private static double Elapsed(long t0) => (Stopwatch.GetTimestamp() - t0) / (double)Stopwatch.Frequency;

    /// <summary>What a hard kill of an earlier build of this target left: the temporary file and the scratch directory (a file of that name too) are replaced.</summary>
    private static void DeleteStale(string tmp, string scratch)
    {
        if (File.Exists(tmp)) File.Delete(tmp);
        if (Directory.Exists(scratch)) Directory.Delete(scratch, true);
        else if (File.Exists(scratch)) File.Delete(scratch);
    }

    private static void DeleteQuietly(string path)
    {
        try
        {
            File.Delete(path);
        }
        catch (Exception e) when (e is IOException or UnauthorizedAccessException)
        {
            // the failure of the build is what the caller needs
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

    /// <summary>One RssAnon sampler per phase (a no-op where measuring is off or the platform has no <c>/proc</c>).</summary>
    private sealed class PhaseRss : IDisposable
    {
        private readonly RssSampler? _sampler;

        internal PhaseRss(SesaBuildOptions options)
        {
            if (!options.MeasureRss) return;
            _sampler = new RssSampler(new RssReader(options.ProcSource), 10);
            _sampler.Start();
        }

        /// <summary>The peak RssAnon of the process since the start, MB (10^6 bytes), or null.</summary>
        internal double? Stop()
        {
            RssStats stats = _sampler?.Stop() ?? default;
            return stats.Available ? stats.MaxRssAnonKb * 1024.0 / 1e6 : null;
        }

        public void Dispose() => _sampler?.Dispose();
    }
}
