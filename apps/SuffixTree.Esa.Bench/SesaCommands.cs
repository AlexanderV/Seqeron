using System.Diagnostics;
using System.Globalization;
using Microsoft.Win32.SafeHandles;
using SuffixTree.Esa.External;

namespace SuffixTree.Esa.Bench;

/// <summary>
/// Work package 1b.9d: the production container build (<c>SesaBuilder.Build</c>, default parameters unless an option says otherwise) as a command, for the two measurements of the package. <c>sesa build</c>: one build in
/// this process, all the figures of the result and of the operating system as rows (the page-cache-limited runs of <c>analysis/em/run_1b9d_cache.sh</c> start it inside a cgroup). <c>sesa ab</c>: the same build several
/// times in this one process, alternating the two ways of treating the growth of the container behind its reserved length, the sparse growth that the builder had before this package (<c>A</c>: the range that PH4 writes the
/// LCP into has no blocks) and the reserved growth (<c>B</c>: zeros are written into it first), so that the difference is measured inside one process, where two percent can be told from noise.
/// </summary>
internal static class SesaCommands
{
    private static readonly CultureInfo Inv = CultureInfo.InvariantCulture;

    private static double Seconds(long start) => (Stopwatch.GetTimestamp() - start) / (double)Stopwatch.Frequency;

    /// <summary>The system's reservation, but the growth is sparse: the behaviour before work package 1b.9d (variant A of the A/B).</summary>
    private sealed class SparseTailSource : IReservationSource
    {
        public bool CanPreallocate => SystemReservationSource.Instance.CanPreallocate;

        public FileStream CreatePreallocated(string path, long length) => SystemReservationSource.Instance.CreatePreallocated(path, length);

        public long AvailableFreeBytes(string directory) => SystemReservationSource.Instance.AvailableFreeBytes(directory);

        public void ReserveRange(SafeFileHandle file, long offset, long length, IoCounters? counters)
        {
            // nothing: the range is a hole until PH4 writes into it
        }
    }

    /// <summary>Experiment of the tail measurement: one zero byte at the start of every 4 KiB page of the range instead of all of it (the pages are dirty either way).</summary>
    private sealed class StrideSource : IReservationSource
    {
        public bool CanPreallocate => SystemReservationSource.Instance.CanPreallocate;

        public FileStream CreatePreallocated(string path, long length) => SystemReservationSource.Instance.CreatePreallocated(path, length);

        public long AvailableFreeBytes(string directory) => SystemReservationSource.Instance.AvailableFreeBytes(directory);

        public void ReserveRange(SafeFileHandle file, long offset, long length, IoCounters? counters)
        {
            ReadOnlySpan<byte> one = [0];
            for (long at = offset; at < offset + length; at += 4096)
            {
                RandomAccess.Write(file, one, at);
                counters?.AddReserved(1);
            }
        }
    }

    /// <summary>Experiment of the tail measurement: the zeros, then a flush of the file to the device before the mapped writes (which adds the device writes of the zeros).</summary>
    private sealed class SyncedZeroSource : IReservationSource
    {
        public bool CanPreallocate => SystemReservationSource.Instance.CanPreallocate;

        public FileStream CreatePreallocated(string path, long length) => SystemReservationSource.Instance.CreatePreallocated(path, length);

        public long AvailableFreeBytes(string directory) => SystemReservationSource.Instance.AvailableFreeBytes(directory);

        public void ReserveRange(SafeFileHandle file, long offset, long length, IoCounters? counters)
        {
            ZeroFill.Write(file, offset, length, counters);
            RandomAccess.FlushToDisk(file);
        }
    }

    /// <summary>The system's reservation with the seconds of the reservation of the growth (variant B of the A/B).</summary>
    private sealed class TimedSource : IReservationSource
    {
        internal double ReserveSeconds { get; private set; }

        public bool CanPreallocate => SystemReservationSource.Instance.CanPreallocate;

        public FileStream CreatePreallocated(string path, long length) => SystemReservationSource.Instance.CreatePreallocated(path, length);

        public long AvailableFreeBytes(string directory) => SystemReservationSource.Instance.AvailableFreeBytes(directory);

        public void ReserveRange(SafeFileHandle file, long offset, long length, IoCounters? counters)
        {
            long t = Stopwatch.GetTimestamp();
            ZeroFill.Write(file, offset, length, counters);
            ReserveSeconds += Seconds(t);
        }
    }

    private sealed record Config(string Input, string Work, string Label, int Threads, long ScaleN, bool Psi, bool Fsync, bool Sparse, bool Cold, bool Keep, string Device, string? RowsFile, int Pairs, bool MeasureRss, bool Lean, string? FillAt, bool Rmq = false, int? LcpTupleBytes = null, IngestConfig? Ingest = null, bool Internal = false, string? CancelPhase = null, int CancelAfterMs = 0, bool ProgressRows = false, CollectionSections Derived = CollectionSections.None)
    {
        /// <summary>
        /// Work package S2.12: <c>sesa build</c> builds through the public <see cref="EsaIndexBuilder"/>, so that the gates measure the facade, for everything that the facade can express (threads, PSI, RMQ, fsync, the scratch directory, the input kinds). The experiment-only flags have no
        /// place in it and keep the internal path (<see cref="SesaBuilder"/>): <c>--scale-n</c>, <c>--lean</c>, <c>--lcp-tuple-bytes</c>, <c>--fill-at</c> (hooks), <c>--sparse</c> (an injected reservation source), <c>--rss false</c>; and so does <c>--internal true</c>. <c>sesa ab</c> compares two
        /// injected reservation sources: it is the internal path always.
        /// </summary>
        /// <summary>Work package S2.12b: the scratch directory of the build (null: the work directory, as before).</summary>
        internal string? Scratch { get; init; }

        /// <summary>The scratch directory that the build is given: <c>--scratch &lt;dir&gt;</c>, nothing for <c>--scratch none</c> (the scratch is beside the target, as for a caller that names no directory), the work directory by default (as before).</summary>
        internal string? ScratchOrWork => Scratch == "none" ? null : Scratch ?? Work;

        internal bool UsesFacade => !Internal && ScaleN == 0 && !Lean && LcpTupleBytes is null && FillAt is null && !Sparse && MeasureRss;
    }

    /// <summary>Work package S2.11: how the input is read. <c>Format</c> is <c>text</c> (a file of bytes, today's path: the default) or <c>fasta</c>; <c>Stream</c> reads the input through a <see cref="FileStream"/> as a stream (in pieces of <c>Chunk</c> bytes when it is positive).</summary>
    private sealed record IngestConfig(string Format, FastaOptions Fasta, bool Stream, int Chunk);

    internal static void Run(string[] args)
    {
        if (args.Length > 0 && args[0] == "tail")
        {
            Tail(args[1..]);
            return;
        }
        if (args.Length > 0 && args[0] == "resume")
        {
            ResumeCommands.Run(args[1..]);
            return;
        }
        if (args.Length > 0 && args[0] == "handoff")
        {
            HandoffCommands.Run(args[1..]);
            return;
        }
        if (args.Length == 0 || args[0] is not ("build" or "ab")) throw new ArgumentException("usage: sesa build|ab --input <text file or FASTA> --work <directory> [--scratch <directory>] [--format text|fasta] [--no-record-table] [--n-policy keep|reject] [--no-case-fold] [--records concatenate|first] [--stream true [--chunk <bytes>]] [--internal true] [--progress-rows true] [--cancel-phase <phase> --cancel-after-ms <ms>] [options] | sesa tail --work <directory> --mb <n> [options] | sesa resume ... | sesa handoff env|open|queries ...");
        string mode = args[0];
        string? input = null, work = null, label = null, rows = null, fillAt = null, scratch = null;
        string device = "vda";
        int threads = 4, pairs = 3;
        long scaleN = 0;
        bool psi = true, fsync = true, sparse = false, cold = false, keep = false, rss = true, lean = false, rmq = false, internalPath = false, progressRows = false, docArray = false, docCount = false, docBits = false;
        string? cancelPhase = null;
        int cancelAfterMs = 0;
        int? lcpTupleBytes = null;
        string format = "text";
        bool recordTable = true, caseFold = true, stream = false;
        int chunk = 0;
        FastaNPolicy nPolicy = FastaNPolicy.Keep;
        FastaRecords records = FastaRecords.Concatenate;
        int i = 1;
        while (i < args.Length)
        {
            if (args[i] is "--no-record-table" or "--no-case-fold") // work package S2.11: flags without a value
            {
                if (args[i] == "--no-record-table") recordTable = false;
                else caseFold = false;
                i++;
                continue;
            }
            string value = i + 1 < args.Length ? args[i + 1] : throw new ArgumentException($"option {args[i]} needs a value");
            switch (args[i])
            {
                case "--input": input = value; break;
                case "--work": work = value; break;
                case "--scratch": scratch = value; break; // S2.12b: ALL the scratch of the build (the ingest, the scratch of PH1 to PH6, the state of a resume) goes to this directory; the container is made in --work. `none`: no scratch directory is named (the scratch is beside the target). Default: the work directory, as before
                case "--label": label = value; break;
                case "--threads": threads = int.Parse(value, Inv); break;
                case "--scale-n": scaleN = long.Parse(value, Inv); break;
                case "--psi": psi = bool.Parse(value); break;
                case "--rmq": rmq = bool.Parse(value); break;
                case "--doc-array": docArray = bool.Parse(value); break; // S3.8: the derived document sections of a separated FASTA collection
                case "--doc-count": docCount = bool.Parse(value); break;
                case "--doc-bits": docBits = bool.Parse(value); break;
                case "--fsync": fsync = bool.Parse(value); break;
                case "--sparse": sparse = bool.Parse(value); break;
                case "--cold": cold = bool.Parse(value); break;
                case "--keep": keep = bool.Parse(value); break;
                case "--device": device = value; break;
                case "--rows": rows = value; break;
                case "--pairs": pairs = int.Parse(value, Inv); break;
                case "--rss": rss = bool.Parse(value); break;
                case "--lean": lean = bool.Parse(value); break;
                case "--fill-at": fillAt = value; break;
                case "--format": format = value is "text" or "fasta" ? value : throw new ArgumentException($"--format is text or fasta, not '{value}'"); break;
                case "--n-policy": nPolicy = value switch { "keep" => FastaNPolicy.Keep, "reject" => FastaNPolicy.Reject, _ => throw new ArgumentException($"--n-policy is keep or reject, not '{value}'") }; break;
                case "--records": records = value switch { "concatenate" => FastaRecords.Concatenate, "first" => FastaRecords.First, _ => throw new ArgumentException($"--records is concatenate or first, not '{value}'") }; break;
                case "--stream": stream = bool.Parse(value); break;
                case "--chunk": chunk = int.Parse(value, Inv); break;
                case "--internal": internalPath = bool.Parse(value); break; // S2.12: the path of the experiments (SesaBuilder), also for a command that the facade could run
                case "--progress-rows": progressRows = bool.Parse(value); break; // S2.12: one row per report of the facade
                case "--cancel-phase": cancelPhase = value; break; // S2.12: cancel the build --cancel-after-ms after the phase of that name begins (the facade path); the latency of the request is reported
                case "--cancel-after-ms": cancelAfterMs = int.Parse(value, Inv); break;
                case "--lcp-tuple-bytes": lcpTupleBytes = int.Parse(value, Inv); break; // S2.14: the write buffer of a chunk of PH4 (default 32 KB); with --scale-n 3000000000 and a buffer of 32 KB x n / 3x10^9 the flushes of a text of 3x10^9 symbols are modelled at n symbols
                default: throw new ArgumentException($"unknown option '{args[i]}'");
            }
            i += 2;
        }
        if (input is null || work is null) throw new ArgumentException("--input and --work are required");
        Directory.CreateDirectory(work);
        var ingest = new IngestConfig(format, new FastaOptions { CaseFold = caseFold, NPolicy = nPolicy, Records = records, RecordTable = recordTable }, stream, chunk);
        var c = new Config(Path.GetFullPath(input), Path.GetFullPath(work), label ?? Path.GetFileNameWithoutExtension(input), threads, scaleN, psi, fsync, sparse, cold, keep, device, rows, pairs, rss, lean, fillAt, rmq, lcpTupleBytes, ingest, internalPath, cancelPhase, cancelAfterMs, progressRows, (docArray ? CollectionSections.DocArray : 0) | (docCount ? CollectionSections.DocCount : 0) | (docBits ? CollectionSections.DocBits : 0));
        if (scratch is not null)
        {
            if (scratch != "none") Directory.CreateDirectory(scratch);
            c = c with { Scratch = scratch == "none" ? scratch : Path.GetFullPath(scratch) };
        }
        if (mode == "build") Build(c);
        else Ab(c);
    }

    /// <summary>
    /// <c>sesa tail</c>: the growth of a container alone, the cost of its three ways, with and without the page cache. A file of 1 MiB is created (reserved) and grown by <c>--mb</c> MiB, then the whole growth is written
    /// through 1 MiB mapped windows (what PH4 does with the LCP), then the file is completed and synced. Variants: <c>sparse</c> (the growth is a hole: the behaviour before 1b.9d), <c>zero</c> (the growth is reserved
    /// by writing zeros: 1b.9d), <c>worst</c> (the file is created with the growth reserved by <c>fallocate</c> and the unused part would be cut off afterwards: the alternative of reserving the worst case up front; the
    /// length is not cut here, only the creation is timed, and the file is deleted at once, so the disk it holds is the transient cost). Rows: seconds of the growth, of the write, of the sync, the process's I/O and the device's.
    /// </summary>
    private static void Tail(string[] args)
    {
        string? work = null;
        string variant = "zero", label = "tail";
        int mb = 100;
        bool cold = false;
        string device = "vda";
        for (int i = 0; i < args.Length; i += 2)
        {
            string value = i + 1 < args.Length ? args[i + 1] : throw new ArgumentException($"option {args[i]} needs a value");
            switch (args[i])
            {
                case "--work": work = value; break;
                case "--mb": mb = int.Parse(value, Inv); break;
                case "--variant": variant = value; break;
                case "--cold": cold = bool.Parse(value); break;
                case "--device": device = value; break;
                case "--label": label = value; break;
                default: throw new ArgumentException($"unknown option '{args[i]}'");
            }
        }
        if (work is null) throw new ArgumentException("--work is required");
        Directory.CreateDirectory(work);
        string path = Path.Combine(Path.GetFullPath(work), "tail.bin");
        File.Delete(path);
        const long head = 1 << 20;
        long growth = (long)mb << 20;
        var counters = new IoCounters();
        if (cold)
        {
            Sync();
            DropCaches();
        }
        ProcIoSnapshot? p0 = ProcIoSnapshot.TryRead();
        (long r0, long w0) = Sectors(device);
        long t0 = Stopwatch.GetTimestamp();
        double growS, writeS, syncS;
        long t1;
        if (variant == "worst")
        {
            using MappedOutputFile big = MappedOutputFile.Create(path, head + growth);
            growS = Seconds(t0);
            t1 = Stopwatch.GetTimestamp();
            using (MappedWindowWriter w = big.CreateWriter(0, head + growth, 1 << 20, counters)) w.Append(new byte[head + growth]);
            big.Complete(false);
            writeS = Seconds(t1);
        }
        else
        {
            IReservationSource source = variant switch
            {
                "sparse" => new SparseTailSource(),
                "stride" => new StrideSource(),
                "zerosync" => new SyncedZeroSource(),
                _ => SystemReservationSource.Instance,
            };
            using MappedOutputFile file = MappedOutputFile.Create(path, head);
            file.Grow(head + growth, new MappedFileOptions { Source = source }, counters);
            growS = Seconds(t0);
            t1 = Stopwatch.GetTimestamp();
            using (MappedWindowWriter w = file.CreateWriter(head, growth, 1 << 20, counters)) w.Append(new byte[growth]);
            file.Complete(false);
            writeS = Seconds(t1);
        }
        long t2 = Stopwatch.GetTimestamp();
        ProcIoSnapshot? p1 = ProcIoSnapshot.TryRead();
        (long r1, long w1) = Sectors(device);
        Sync();
        syncS = Seconds(t2);
        (_, long w2) = Sectors(device);
        string tag = $"{label} {variant} {mb} MiB {(cold ? "cold" : "warm")}";
        void Row(string metric, double v, string unit, string notes = "") => Emit.Row("sesa-tail", metric, v, unit, $"{tag} {notes}".TrimEnd());
        Row("grow_s", growS, "s", "create or grow, with the reservation");
        Row("write_s", writeS, "s", "the mapped windows over the whole growth");
        Row("sync_s", syncS, "s", "sync after the write");
        Row("total_s", growS + writeS + syncS, "s");
        Emit.Row("sesa-tail", "reserved_bytes", counters.ReservedWriteBytes, "bytes", tag);
        if (p0 is { } a && p1 is { } b)
        {
            ProcIoSnapshot d = b.Since(a);
            Emit.Row("sesa-tail", "proc_wchar", d.WChar, "bytes", tag);
            Emit.Row("sesa-tail", "proc_write_bytes", d.WriteBytes, "bytes", $"{tag} pages dirtied");
        }
        Emit.Row("sesa-tail", "dev_read_bytes", (r1 - r0) * 512, "bytes", tag);
        Emit.Row("sesa-tail", "dev_written_bytes_before_sync", (w1 - w0) * 512, "bytes", tag);
        Emit.Row("sesa-tail", "dev_written_bytes", (w2 - w0) * 512, "bytes", $"{tag} until the end of the sync");
        File.Delete(path);
    }

    private static void Build(Config c)
    {
        Measured m;
        try
        {
            m = BuildOnce(c, c.Sparse ? new SparseTailSource() : null);
        }
        catch (IOException e)
        {
            // a build that cannot get the disk space ends here with its exception (a signal would end the process before this line): exit code 3
            Emit.Row("sesa", "io_exception", e.Message.Replace('\t', ' ').Replace('\n', ' '), "text", c.Label);
            Emit.Row("sesa", "left_behind", Directory.GetFileSystemEntries(c.Work).Count(x => Path.GetFileName(x) is not "ballast"), "entries", $"{c.Label} entries of the work directory besides the ballast");
            Environment.ExitCode = 3;
            return;
        }
        Report(c, c.Label, m);
    }

    private static void Ab(Config c)
    {
        var ratios = new List<double>();
        var ratios45 = new List<double>();
        var reserve = new List<double>();
        // pair 0 is the warm-up of the process (JIT, the first touch of every buffer): it is run and reported like the others but left out of the ratios
        for (int pair = 0; pair <= c.Pairs; pair++)
        {
            bool aFirst = pair % 2 == 1 || pair == 0;
            Measured? a = null, b = null;
            TimedSource timed = new();
            foreach (char which in aFirst ? "AB" : "BA")
            {
                string label = $"{c.Label}.{pair}.{which}";
                if (which == 'A')
                {
                    a = BuildOnce(c, new SparseTailSource());
                    Report(c, label, a);
                }
                else
                {
                    b = BuildOnce(c, timed);
                    Report(c, label, b);
                    Emit.Row("sesa", "reserve_s", timed.ReserveSeconds, "s", $"{label} the seconds inside ReserveRange (the zeros of the growth)");
                }
            }
            if (pair == 0) continue;
            ratios.Add(b!.Result!.Seconds.Total / a!.Result!.Seconds.Total);
            ratios45.Add(b.Result!.Seconds.Ph45 / a.Result!.Seconds.Ph45);
            reserve.Add(timed.ReserveSeconds);
            Emit.Row("sesa", "pair_ratio_total", ratios[^1], "B / A", $"{c.Label} pair {pair}: total {b.Result!.Seconds.Total:F3} / {a.Result!.Seconds.Total:F3} s, first {(aFirst ? "A" : "B")}");
            Emit.Row("sesa", "pair_ratio_ph45", ratios45[^1], "B / A", $"{c.Label} pair {pair}: PH4 + PH5 {b.Result!.Seconds.Ph45:F3} / {a.Result!.Seconds.Ph45:F3} s");
        }
        ratios.Sort();
        ratios45.Sort();
        reserve.Sort();
        Emit.Row("sesa", "ratio_total_median", ratios[ratios.Count / 2], "B / A", $"{c.Label}: min {ratios[0]:F4} max {ratios[^1]:F4} over {ratios.Count} pairs");
        Emit.Row("sesa", "ratio_ph45_median", ratios45[ratios45.Count / 2], "B / A", $"{c.Label}: min {ratios45[0]:F4} max {ratios45[^1]:F4}");
        Emit.Row("sesa", "reserve_s_median", reserve[reserve.Count / 2], "s", $"{c.Label}: min {reserve[0]:F4} max {reserve[^1]:F4}");
    }

    /// <summary>What one build reported: the internal result (the internal path) or the public one (the facade path, work package S2.12), and what the Bench measured around the call.</summary>
    private sealed record Measured(SesaBuildResult? Result, ProcIoSnapshot? Proc, long SectorsRead, long SectorsWritten, long SectorsWrittenAfterSync, double Wall, long Reserved, EsaBuildResult? Facade = null, int Reports = 0, CancelReport? Cancel = null);

    /// <summary>The request of <c>--cancel-phase</c>: the phase that had begun when it was made, the seconds from the request to the exception, and whether the build was cancelled at all.</summary>
    private sealed record CancelReport(string Phase, double LatencySeconds, bool Cancelled, string Left);

    private static Measured BuildOnce(Config c, IReservationSource? source)
    {
        string target = Path.Combine(c.Work, "out.sesa");
        Cleanup(target, c.ScratchOrWork ?? c.Work);
        if (c.Cold)
        {
            Sync();
            DropCaches();
        }
        var counters = new IoCounters();
        bool facade = source is null && c.UsesFacade;
        var options = new SesaBuildOptions
        {
            Threads = c.Threads,
            ScaleN = c.ScaleN,
            IncludePsi = c.Psi,
            IncludeRmq = c.Rmq,
            DerivedSections = c.Derived,
            Fsync = c.Fsync,
            MeasureRss = c.MeasureRss,
            // the lean settings of the cache tests of E7 (section 8 of RESULTS-E7.md: --budget-mb 64 --ph5-budget-mb 24 --spill-kb 16 --tuple-kb 8 --b2-workers 2), which cut RssAnon by more than half
            ArenaCapBytes = c.Lean ? 64L << 20 : new SesaBuildOptions().ArenaCapBytes,
            ChildArenaCapBytes = c.Lean ? 24L << 20 : new SesaBuildOptions().ChildArenaCapBytes,
            SaTuning = c.Lean ? new SaBuildTuning { SpillBytes = 16 << 10 } : new SaBuildTuning(),
            LcpTuning = c.Lean ? new LcpChildTuning { LcpTupleBytes = 8 << 10, LcpWorkers = 2 } : new LcpChildTuning { LcpTupleBytes = c.LcpTupleBytes },
            WorkDirectory = c.ScratchOrWork,
            Counters = counters,
            Files = source is null ? null : new MappedFileOptions { Source = source },
            Hook = c.FillAt is null ? null : point =>
            {
                if (point == c.FillAt) FillVolume(c.Work);
            },
        };
        ProcIoSnapshot? p0 = ProcIoSnapshot.TryRead();
        (long r0, long w0) = Sectors(c.Device);
        long t0 = Stopwatch.GetTimestamp();
        SesaBuildResult? r = null;
        EsaBuildResult? pub = null;
        int reports = 0;
        CancelReport? cancel = null;
        FileStream? file = null;
        try
        {
            IngestConfig ingest = c.Ingest ?? new IngestConfig("text", new FastaOptions(), false, 0);
            IIndexInput? input = null;
            if (facade || ingest.Format != "text" || ingest.Stream)
            {
                if (ingest.Stream)
                {
                    file = new FileStream(c.Input, FileMode.Open, FileAccess.Read, FileShare.Read, 1 << 16, FileOptions.SequentialScan);
                    Stream stream = ingest.Chunk > 0 ? new LimitedReadStream(file, ingest.Chunk) : file;
                    input = ingest.Format == "fasta" ? IIndexInput.FromStream(stream, ingest.Fasta) : IIndexInput.FromStream(stream);
                }
                else
                {
                    input = ingest.Format == "fasta" ? IIndexInput.FromFasta(c.Input, ingest.Fasta) : IIndexInput.FromTextFile(c.Input);
                }
            }
            if (!facade)
            {
                r = input is null ? SesaBuilder.Build(c.Input, target, options) : SesaBuilder.Build(input, target, options);
            }
            else
            {
                // the public builder, with a callback and a token that is never cancelled (the gates of S2.12 measure what a caller gets), unless --cancel-phase asks for the request
                using var cts = new CancellationTokenSource();
                string begun = "none";
                long requestedAt = 0;
                Timer? timer = null;
                var progress = new BenchProgress(report =>
                {
                    reports++;
                    if (c.ProgressRows) Emit.Row("sesa-progress", report.Phase.ToString(), report.Fraction, "fraction", $"{c.Label} at {report.Elapsed.TotalSeconds:F3} s");
                    if (report.Fraction == 0) begun = report.Phase.ToString();
                    if (c.CancelPhase is not null && report.Fraction == 0 && string.Equals(report.Phase.ToString(), c.CancelPhase, StringComparison.OrdinalIgnoreCase) && timer is null)
                    {
                        timer = new Timer(_ =>
                        {
                            requestedAt = Stopwatch.GetTimestamp();
                            Volatile.Write(ref s_cancelPhase, begun);
                            cts.Cancel();
                        }, null, c.CancelAfterMs, Timeout.Infinite);
                    }
                });
                var build = new EsaBuildOptions { Threads = c.Threads, IncludePsi = c.Psi, IncludeRmq = c.Rmq, IncludeDocArray = (c.Derived & CollectionSections.DocArray) != 0, IncludeDocCount = (c.Derived & CollectionSections.DocCount) != 0, IncludeDocBits = (c.Derived & CollectionSections.DocBits) != 0, Fsync = c.Fsync, ScratchDirectory = c.ScratchOrWork };
                try
                {
                    pub = EsaIndexBuilder.Build(input!, target, build, progress, cts.Token);
                    timer?.Dispose();
                    if (c.CancelPhase is not null) cancel = new CancelReport(c.CancelPhase, 0, false, string.Join(',', Directory.GetFileSystemEntries(c.Work).Select(Path.GetFileName)));
                }
                catch (OperationCanceledException) when (c.CancelPhase is not null && requestedAt != 0)
                {
                    double latency = (Stopwatch.GetTimestamp() - requestedAt) / (double)Stopwatch.Frequency;
                    timer?.Dispose();
                    cancel = new CancelReport(Volatile.Read(ref s_cancelPhase), latency, true, string.Join(',', Directory.GetFileSystemEntries(c.Work).Select(Path.GetFileName).Where(x => x is not "ballast")));
                }
            }
        }
        finally
        {
            file?.Dispose();
        }
        double wall = Seconds(t0);
        ProcIoSnapshot? p1 = ProcIoSnapshot.TryRead();
        (long r1, long w1) = Sectors(c.Device);
        Sync();
        (_, long w2) = Sectors(c.Device);
        if (!c.Keep) Cleanup(target, c.ScratchOrWork ?? c.Work);
        return new Measured(r, p0 is { } a && p1 is { } b ? b.Since(a) : null, r1 - r0, w1 - w0, w2 - w0, wall, counters.ReservedWriteBytes, pub, reports, cancel);
    }

    private static string s_cancelPhase = "none";

    /// <summary>An <see cref="IProgress{T}"/> that calls a function on the thread of the builder (not <see cref="Progress{T}"/>, which posts to the thread pool: the callback of the gate is the cheapest that a caller can give).</summary>
    private sealed class BenchProgress(Action<EsaBuildProgress> onReport) : IProgress<EsaBuildProgress>
    {
        public void Report(EsaBuildProgress value) => onReport(value);
    }

    private static void Report(Config c, string label, Measured m)
    {
        if (m.Cancel is { } cancelled)
        {
            ReportCancel(label, cancelled);
            if (cancelled.Cancelled)
            {
                Emit.Row("sesa", "wall_s", m.Wall, "s", $"{label} around the call (cancelled)");
                return;
            }
        }
        if (m.Facade is { } f)
        {
            ReportFacade(c, label, m, f);
            return;
        }
        SesaBuildResult r = m.Result!;
        void Row(string metric, double v, string unit, string notes = "") => Emit.Row("sesa", metric, v, unit, string.IsNullOrEmpty(notes) ? label : $"{label} {notes}");
        void RowL(string metric, long v, string unit, string notes = "") => Emit.Row("sesa", metric, v, unit, string.IsNullOrEmpty(notes) ? label : $"{label} {notes}");
        Row("total_s", r.Seconds.Total, "s", "SesaBuilder.Build, inside the call");
        Row("wall_s", m.Wall, "s", "around the call");
        Row("scan_s", r.Seconds.Scan, "s");
        Row("create_s", r.Seconds.Create, "s");
        Row("pack_s", r.Seconds.Pack, "s");
        Row("ph1_s", r.Seconds.Ph1, "s");
        Row("ph23_s", r.Seconds.Ph23, "s");
        Row("ph45_s", r.Seconds.Ph45, "s");
        Row("bwt_s", r.Seconds.Bwt, "s");
        Row("psi_s", r.Seconds.Psi, "s");
        Row("crc_s", r.Seconds.Crc, "s");
        Row("seal_s", r.Seconds.Seal, "s");
        Row("ph0_fraction", (r.Seconds.Scan + r.Seconds.Pack) / r.Seconds.Total, "scan + pack / total", "the gate of S2.11: PH0 is at most 5 % of the build");
        RowL("docmap_records", r.DocMapRecords, "records", $"the record table (DOCMAP): {r.DocMapBytes} bytes");
        RowL("spool_bytes", r.SpoolBytes, "bytes", "the spool of a stream input");
        RowL("n", r.N, "symbols", $"sigma {r.Sigma}, {r.Bits} bits");
        RowL("file_size", r.FileSize, "bytes", $"LCP {r.LcpKind}, {r.OverflowCount} overflow pairs");
        RowL("grown_bytes", r.GrownBytes, "bytes", $"growth {(r.GrowthReservation?.ToString() ?? "none")}, creation {r.Reservation}");
        RowL("counted_read", r.Io.ReadBytes, "bytes", "explicit reads of the build (IoCounters)");
        RowL("counted_write", r.Io.WriteBytes, "bytes", "explicit writes of the build (IoCounters)");
        RowL("counted_mapped_write", r.Io.MappedWriteBytes, "bytes", "writes through mapped windows (IoCounters)");
        RowL("counted_reserved_write", m.Reserved, "bytes", "zeros written to reserve the growth");
        RowL("scratch_peak", r.ScratchPeakBytes, "bytes");
        RowL("threads_used", r.ThreadsUsed, "threads", $"the largest number of workers that a phase started (asked for {c.Threads}; S2.12b)");
        RowL("arena_peak", r.ArenaPeakBytes, "bytes");
        if (m.Proc is { } p)
        {
            RowL("proc_rchar", p.RChar, "bytes", "/proc/self/io over the call");
            RowL("proc_wchar", p.WChar, "bytes");
            RowL("proc_read_bytes", p.ReadBytes, "bytes", "block-layer reads charged to the process");
            RowL("proc_write_bytes", p.WriteBytes, "bytes", "pages dirtied (a page that is written again counts again)");
        }
        RowL("dev_sectors_read", m.SectorsRead, "sectors", $"/sys/block/{c.Device}/stat over the call (512 B)");
        RowL("dev_sectors_written", m.SectorsWritten, "sectors", "over the call");
        RowL("dev_sectors_written_synced", m.SectorsWrittenAfterSync, "sectors", "until the end of a sync after the call");
        if (r.RssAnonPeakMb is { } rss) Row("rssanon_peak_mb", rss, "MB", $"verdict {r.RssVerdict}");
        foreach ((string name, double? v) in new[] { ("ph0", r.Rss.Ph0), ("ph1", r.Rss.Ph1), ("ph23", r.Rss.Ph23), ("ph45", r.Rss.Ph45), ("ph6", r.Rss.Ph6), ("seal", r.Rss.Seal) })
        {
            if (v is { } x) Row("rssanon_" + name + "_mb", x, "MB");
        }
        if (c.RowsFile is not null) File.AppendAllText(c.RowsFile, $"#{label}\ttotal {r.Seconds.Total:F3}\tph45 {r.Seconds.Ph45:F3}\n");
    }

    private static void ReportCancel(string label, CancelReport c)
    {
        Emit.Row("sesa", "cancel_phase", c.Phase, "text", $"{label} the phase that had begun when the request was made");
        Emit.Row("sesa", "cancel_latency_s", c.LatencySeconds, "s", $"{label} from the request to the exception ({(c.Cancelled ? "cancelled" : "the build finished before the request")})");
        Emit.Row("sesa", "cancel_left", string.IsNullOrEmpty(c.Left) ? "(nothing)" : c.Left, "text", $"{label} what is left in the work directory");
    }

    /// <summary>The rows of a build through the public builder (work package S2.12): what <see cref="EsaBuildResult"/> reports and what the Bench measures around the call. The rows that need the internal result (the counters of the explicit I/O, the RssAnon of each phase, the arena peak) are those of the internal path.</summary>
    private static void ReportFacade(Config c, string label, Measured m, EsaBuildResult r)
    {
        void Row(string metric, double v, string unit, string notes = "") => Emit.Row("sesa", metric, v, unit, string.IsNullOrEmpty(notes) ? label : $"{label} {notes}");
        void RowL(string metric, long v, string unit, string notes = "") => Emit.Row("sesa", metric, v, unit, string.IsNullOrEmpty(notes) ? label : $"{label} {notes}");
        EsaBuildSeconds s = r.Seconds;
        Emit.Row("sesa", "path", "facade", "text", $"{label} EsaIndexBuilder.Build with a progress callback and a token ({m.Reports} reports)");
        Row("total_s", s.Total, "s", "EsaIndexBuilder.Build, inside the build (from the lock to the publication)");
        Row("wall_s", m.Wall, "s", "around the call (the validation and the facade included)");
        Row("scan_s", s.Scan, "s");
        Row("create_s", s.Create, "s");
        Row("pack_s", s.Pack, "s");
        Row("ph1_s", s.SampleRanks, "s");
        Row("ph23_s", s.SuffixArray, "s");
        Row("ph45_s", s.LcpChild, "s");
        Row("bwt_s", s.Bwt, "s");
        Row("psi_s", s.Psi, "s");
        Row("rmq_s", s.Rmq, "s");
        Row("crc_s", s.Checksums, "s");
        Row("seal_s", s.Seal, "s");
        Row("ph0_fraction", (s.Scan + s.Pack) / s.Total, "scan + pack / total", "the gate of S2.11: PH0 is at most 5 % of the build");
        RowL("progress_reports", m.Reports, "reports", "made to the callback");
        RowL("docmap_records", r.RecordCount, "records", "the record table (DOCMAP)");
        RowL("n", r.TextLength, "symbols", $"sigma {r.AlphabetSize}, format minor {r.FormatMinor}");
        RowL("file_size", r.ContainerBytes, "bytes", $"PSI {r.IncludesPsi}, RMQ {r.IncludesRmq}, resumed {r.Resumed}");
        RowL("scratch_peak", r.ScratchPeakBytes, "bytes");
        RowL("threads_used", r.ThreadsUsed, "threads", $"the largest number of workers that a phase ran (asked for {c.Threads}; S2.12b)");
        if (m.Proc is { } p)
        {
            RowL("proc_rchar", p.RChar, "bytes", "/proc/self/io over the call");
            RowL("proc_wchar", p.WChar, "bytes");
            RowL("proc_read_bytes", p.ReadBytes, "bytes", "block-layer reads charged to the process");
            RowL("proc_write_bytes", p.WriteBytes, "bytes", "pages dirtied (a page that is written again counts again)");
        }
        RowL("dev_sectors_read", m.SectorsRead, "sectors", $"/sys/block/{c.Device}/stat over the call (512 B)");
        RowL("dev_sectors_written", m.SectorsWritten, "sectors", "over the call");
        RowL("dev_sectors_written_synced", m.SectorsWrittenAfterSync, "sectors", "until the end of a sync after the call");
        if (r.RssAnonPeakMb is { } rss) Row("rssanon_peak_mb", rss, "MB", $"verdict {(rss <= 320 ? "Within" : "Exceeded")}");
        if (c.RowsFile is not null) File.AppendAllText(c.RowsFile, $"#{label}\ttotal {s.Total:F3}\tph45 {s.LcpChild:F3}\n");
    }

    internal static (long Read, long Written) Sectors(string device)
    {
        try
        {
            string[] f = File.ReadAllText($"/sys/block/{device}/stat").Split(' ', StringSplitOptions.RemoveEmptyEntries);
            return (long.Parse(f[2], Inv), long.Parse(f[6], Inv));
        }
        catch (Exception e) when (e is IOException or UnauthorizedAccessException or IndexOutOfRangeException or FormatException)
        {
            return (0, 0);
        }
    }

    /// <summary>
    /// The disk of a full-volume run is taken at the point <c>--fill-at</c> names (a hook of <see cref="SesaHooks"/>, e.g. <c>lcp-placed</c>: after the late pre-flight and the growth of the container): a file of the name
    /// <c>ballast</c> in the directory is written until the volume refuses the next byte, and a thread goes on trying for the rest of the process, so that every block that the build frees afterwards (it deletes its scratch
    /// files as it goes) is taken at once: that is what another process that writes without end does to the volume in the window of work package 1b.9d.
    /// </summary>
    private static void FillVolume(string directory)
    {
        SafeFileHandle handle = File.OpenHandle(Path.Combine(directory, "ballast"), FileMode.Create, FileAccess.Write, FileShare.None);
        long offset = 0;
        offset = TakeWhatIsFree(handle, offset);
        Console.Error.WriteLine($"filled {directory}: ballast of {offset} bytes");
        var thief = new Thread(() =>
        {
            while (true)
            {
                offset = TakeWhatIsFree(handle, offset);
                Thread.Sleep(1);
            }
        })
        { IsBackground = true, Name = "ballast" };
        thief.Start();
    }

    private static long TakeWhatIsFree(SafeFileHandle handle, long offset)
    {
        var chunk = new byte[1 << 20];
        foreach (int size in new[] { 1 << 20, 4096, 1 })
        {
            try
            {
                while (true)
                {
                    RandomAccess.Write(handle, chunk.AsSpan(0, size), offset);
                    offset += size;
                }
            }
            catch (IOException)
            {
                offset = RandomAccess.GetLength(handle);
            }
        }
        return offset;
    }

    internal static void Sync()
    {
        using System.Diagnostics.Process? p = System.Diagnostics.Process.Start(new ProcessStartInfo("/usr/bin/sync"));
        p?.WaitForExit();
    }

    internal static void DropCaches() => File.WriteAllText("/proc/sys/vm/drop_caches", "3");

    private static void Cleanup(string target, string scratchDirectory)
    {
        File.Delete(target);
        File.Delete(target + ".tmp");
        string name = Path.GetFileName(target);
        foreach (string root in new[] { Path.GetDirectoryName(target)!, scratchDirectory }.Distinct())
        {
            if (Directory.Exists(Path.Combine(root, name + ".tmp.d"))) Directory.Delete(Path.Combine(root, name + ".tmp.d"), true);
            if (Directory.Exists(Path.Combine(root, name + ".tmp.in"))) Directory.Delete(Path.Combine(root, name + ".tmp.in"), true);
        }
    }

    /// <summary>A stream that gives at most <c>chunk</c> bytes in a read (<c>sesa build --stream true --chunk n</c>: a pipe, a socket, a decompressor give what they have).</summary>
    private sealed class LimitedReadStream(Stream inner, int chunk) : Stream
    {
        public override bool CanRead => true;

        public override bool CanSeek => false;

        public override bool CanWrite => false;

        public override long Length => throw new NotSupportedException();

        public override long Position
        {
            get => throw new NotSupportedException();
            set => throw new NotSupportedException();
        }

        public override void Flush()
        {
        }

        public override int Read(byte[] buffer, int offset, int count) => inner.Read(buffer, offset, Math.Min(chunk, count));

        public override int Read(Span<byte> buffer) => inner.Read(buffer[..Math.Min(chunk, buffer.Length)]);

        public override long Seek(long offset, SeekOrigin origin) => throw new NotSupportedException();

        public override void SetLength(long value) => throw new NotSupportedException();

        public override void Write(byte[] buffer, int offset, int count) => throw new NotSupportedException();
    }
}
