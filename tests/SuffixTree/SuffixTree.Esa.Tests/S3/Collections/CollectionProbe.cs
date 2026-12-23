// The code of the measurements of work package S3.6 that needs no test framework: it is compiled into the test project (the [Explicit] tests of CollectionMeasurementTests call it) and into the plain console program
// analysis/s3/s36/probe (the figures of rows R4 - R6 are read in a process that is not a test host, as the brief of the package asks).
using System.Diagnostics;
using System.Globalization;
using System.Text;
using Microsoft.Win32.SafeHandles;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.Collections;

/// <summary>The environment of the measurements: the benchmark directory and a work directory (a missing input is a failure, never a skip).</summary>
internal static class ProbeEnv
{
    /// <summary>The text file of the benchmark directory that holds at least <paramref name="n"/> symbols (<c>data/dna_10m.txt</c>, <c>dna_100m.txt</c>, <c>dna_1000m.txt</c>).</summary>
    internal static string TextFile(long n)
    {
        string? dir = Environment.GetEnvironmentVariable("SEQERON_BENCH_DIR");
        if (string.IsNullOrEmpty(dir)) throw new InvalidOperationException("SEQERON_BENCH_DIR must name the benchmark directory (a missing input is a failure, never a skip)");
        string name = n <= 1_000_000 ? "dna_1m.txt" : n <= 10_000_000 ? "dna_10m.txt" : n <= 100_000_000 ? "dna_100m.txt" : "dna_1000m.txt";
        string path = Path.Combine(dir, "data", name);
        if (!File.Exists(path)) throw new FileNotFoundException("the benchmark input is missing", path);
        return path;
    }

    /// <summary>The directory of the containers and scratch of a measurement: <c>S36_WORK</c> when set, else the temporary directory.</summary>
    internal static string WorkRoot() => Environment.GetEnvironmentVariable("S36_WORK") is { Length: > 0 } w ? w : Path.GetTempPath();

    internal static long Number(string name, long fallback) => long.TryParse(Environment.GetEnvironmentVariable(name), NumberStyles.Integer, CultureInfo.InvariantCulture, out long v) ? v : fallback;
}

/// <summary>Makes the FASTA file of a collection: <c>records</c> records cut at random points from the first <c>n</c> symbols of a text file, 60 letters per line, written in blocks (nothing of the size of the text is held).</summary>
internal static class FastaMaker
{
    /// <summary>Writes the file and returns the number of bytes.</summary>
    internal static long Write(string textPath, long n, long records, ulong seed, string target)
    {
        var rng = new SplitMix64(seed);
        var cuts = new long[records + 1];
        cuts[records] = n;
        for (long i = 1; i < records; i++) cuts[i] = (long)(rng.Next() % (ulong)(n + 1));
        Array.Sort(cuts, 1, (int)(records - 1));
        using SafeFileHandle input = File.OpenHandle(textPath, FileMode.Open, FileAccess.Read);
        if (RandomAccess.GetLength(input) < n) throw new InvalidOperationException($"the text file has fewer than {n} symbols");
        using var output = new FileStream(target, FileMode.Create, FileAccess.Write, FileShare.None, 1 << 20);
        var block = new byte[1 << 20];
        var line = new byte[61];
        for (long k = 0; k < records; k++)
        {
            output.Write(Encoding.ASCII.GetBytes(">r" + k.ToString(CultureInfo.InvariantCulture) + "\n"));
            long at = cuts[k], end = cuts[k + 1];
            int fill = 0;
            while (at < end)
            {
                int take = (int)Math.Min(block.Length, end - at);
                if (RandomAccess.Read(input, block.AsSpan(0, take), at) != take) throw new IOException("short read of the text file");
                for (int i = 0; i < take; i++)
                {
                    line[fill++] = block[i];
                    if (fill != 60) continue;
                    line[60] = (byte)'\n';
                    output.Write(line, 0, 61);
                    fill = 0;
                }

                at += take;
            }

            if (fill > 0)
            {
                line[fill] = (byte)'\n';
                output.Write(line, 0, fill + 1);
            }
        }

        return output.Length;
    }
}

/// <summary>The peak sampler of <c>RssAnon</c> that allocates nothing: one open handle of <c>/proc/self/status</c> and one buffer, a sample every 10 ms on a thread of its own.</summary>
internal sealed class CollectionPeakSampler : IDisposable
{
    private static readonly byte[] Key = "RssAnon:"u8.ToArray();
    private readonly Thread _thread;
    private readonly SafeFileHandle? _handle;
    private readonly byte[] _buffer = new byte[16384];
    private volatile bool _running;
    private volatile bool _disposed;
    private long _peakKb = -1;
    private long _samples;

    internal CollectionPeakSampler()
    {
        try
        {
            _handle = File.OpenHandle("/proc/self/status");
        }
        catch (IOException)
        {
            _handle = null;
        }
        catch (UnauthorizedAccessException)
        {
            _handle = null;
        }

        _thread = new Thread(Loop) { IsBackground = true, Name = "s36-rss-sampler" };
    }

    /// <summary>The RssAnon of this process in KB now, or -1.</summary>
    internal long ReadKb()
    {
        if (_handle is null) return -1;
        int n = RandomAccess.Read(_handle, _buffer, 0);
        ReadOnlySpan<byte> text = _buffer.AsSpan(0, n);
        int at = text.IndexOf(Key);
        if (at < 0) return -1;
        text = text[(at + Key.Length)..];
        long kb = 0;
        foreach (byte b in text)
        {
            if (b is (byte)' ' or (byte)'\t')
            {
                if (kb == 0) continue;
                break;
            }

            if (b < (byte)'0' || b > (byte)'9') break;
            kb = (kb * 10) + (b - (byte)'0');
        }

        return kb;
    }

    private void Loop()
    {
        while (!_disposed)
        {
            if (_running)
            {
                long now = ReadKb();
                if (now > Interlocked.Read(ref _peakKb)) Interlocked.Exchange(ref _peakKb, now);
                Interlocked.Increment(ref _samples);
            }

            Thread.Sleep(10);
        }
    }

    internal void Start()
    {
        Interlocked.Exchange(ref _peakKb, ReadKb());
        Interlocked.Exchange(ref _samples, 0);
        _running = true;
        if (!_thread.IsAlive) _thread.Start();
    }

    /// <summary>Stops and returns the peak in MB (10^6 bytes) and the number of samples.</summary>
    internal (double PeakMb, long Samples) Stop()
    {
        _running = false;
        long kb = Math.Max(Interlocked.Read(ref _peakKb), ReadKb());
        return (kb * 1024.0 / 1e6, Interlocked.Read(ref _samples));
    }

    public void Dispose()
    {
        _disposed = true;
        _running = false;
        if (_thread.IsAlive) _thread.Join();
        _handle?.Dispose();
    }
}

/// <summary>One cell of the measurements: n symbols in r records, the FASTA file made once, the containers built beside it.</summary>
internal sealed class CollectionCell : IDisposable
{
    private readonly string _root;

    internal CollectionCell(long n, long records, string tag)
    {
        N = n;
        Records = records;
        _root = Path.Combine(ProbeEnv.WorkRoot(), $"s36-{tag}-{Environment.ProcessId}");
        Directory.CreateDirectory(_root);
        Fasta = Path.Combine(_root, "in.fa");
        FastaBytes = FastaMaker.Write(ProbeEnv.TextFile(n), n, records, 0x5336_0001UL + (ulong)records, Fasta);
    }

    internal long N { get; }

    internal long Records { get; }

    internal string Fasta { get; }

    internal long FastaBytes { get; }

    /// <summary>The path of a container (and its scratch directory) of this cell.</summary>
    internal (string Target, string Scratch) Paths(string name) => (Path.Combine(_root, name + ".sesa"), Path.Combine(_root, name + ".w"));

    /// <summary>Builds the container of the FASTA file with the product builder (4 threads, PSI, no fsync) and returns the seconds.</summary>
    internal double Build(string name, char? separator)
    {
        (string target, string scratch) = Paths(name);
        Directory.CreateDirectory(scratch);
        long t0 = Stopwatch.GetTimestamp();
        _ = EsaIndexBuilder.Build(IIndexInput.FromFasta(Fasta, new FastaOptions { Separator = separator }), target, new EsaBuildOptions { Threads = 4, Fsync = false, ScratchDirectory = scratch });
        double seconds = Stopwatch.GetElapsedTime(t0).TotalSeconds;
        Directory.Delete(scratch, true);
        return seconds;
    }

    internal void DeleteContainer(string name)
    {
        (string target, string scratch) = Paths(name);
        if (File.Exists(target)) File.Delete(target);
        if (Directory.Exists(scratch)) Directory.Delete(scratch, true);
    }

    public void Dispose()
    {
        if (Directory.Exists(_root)) Directory.Delete(_root, true);
    }
}

/// <summary>Row R4: the build of a collection against the build of the same records without a separator (A, B and the null A' alternate in one process).</summary>
internal static class BuildCostProbe
{
    /// <summary>Runs 2 warm-up and 7 timed rounds of A (no separator), B (the separator) and A' (the null: A again); prints one line per build and the summary; returns the median ratios B / A and A' / A.</summary>
    internal static (double Ratio, double Null) Run(long n, long records, Action<string> log)
    {
        using var cell = new CollectionCell(n, records, "cost");
        log(string.Create(CultureInfo.InvariantCulture, $"S36-COST-INPUT n={n} r={records} fasta_bytes={cell.FastaBytes} threads=4 psi=1"));
        var a = new List<double>();
        var b = new List<double>();
        var nul = new List<double>();
        for (int round = 0; round < 9; round++)
        {
            double ta = cell.Build("a", null);
            cell.DeleteContainer("a");
            double tb = cell.Build("b", '#');
            cell.DeleteContainer("b");
            double tn = cell.Build("a", null);
            cell.DeleteContainer("a");
            log(string.Create(CultureInfo.InvariantCulture, $"S36-COST-ROUND n={n} r={records} round={round} warmup={(round < 2 ? 1 : 0)} a_s={ta:F3} b_s={tb:F3} null_s={tn:F3}"));
            if (round < 2) continue;
            a.Add(ta);
            b.Add(tb);
            nul.Add(tn);
        }

        double ma = Median(a), mb = Median(b), mn = Median(nul);
        log(string.Create(CultureInfo.InvariantCulture, $"S36-COST n={n} r={records} rounds=7 median_a_s={ma:F3} median_b_s={mb:F3} median_null_s={mn:F3} ratio={mb / ma:F4} null_ratio={mn / ma:F4} min_ratio={b.Zip(a, (x, y) => x / y).Min():F4} max_ratio={b.Zip(a, (x, y) => x / y).Max():F4}"));
        return (mb / ma, mn / ma);
    }

    private static double Median(List<double> values)
    {
        var sorted = values.Order().ToList();
        return sorted[sorted.Count / 2];
    }
}

/// <summary>Row R5: RssAnon of the build of a collection container, of opening it at the Structure level and of 10^6 calls of the document map, by the sampler that allocates nothing.</summary>
internal static class MemoryProbe
{
    internal static List<(string Phase, double PeakMb, long Samples, double Seconds)> Run(long n, long records, Action<string> log, string structureLevel = "Structure")
    {
        var results = new List<(string, double, long, double)>();
        using var cell = new CollectionCell(n, records, "mem");
        using var sampler = new CollectionPeakSampler();
        double baseline = sampler.ReadKb() * 1024.0 / 1e6;
        log(string.Create(CultureInfo.InvariantCulture, $"S36-MEM-INPUT n={n} r={records} fasta_bytes={cell.FastaBytes} baseline_rssanon_mb={baseline:F1}"));
        void Phase(string name, Action body)
        {
            GC.Collect();
            sampler.Start();
            long t0 = Stopwatch.GetTimestamp();
            body();
            double seconds = Stopwatch.GetElapsedTime(t0).TotalSeconds;
            (double peak, long samples) = sampler.Stop();
            results.Add((name, peak, samples, seconds));
            log(string.Create(CultureInfo.InvariantCulture, $"S36-MEM n={n} r={records} phase={name} peak_rssanon_mb={peak:F1} samples={samples} seconds={seconds:F1}"));
        }

        Phase("build", () => cell.Build("c", '#'));
        (string target, _) = cell.Paths("c");
        Phase("open-" + structureLevel.ToLowerInvariant(), () => SuffixIndexFactory.OpenIndex(target, new EsaOpenOptions { Validation = Enum.Parse<EsaValidationLevel>(structureLevel), WorkDirectory = Path.GetDirectoryName(target) }).Dispose());
        Phase("queries", () =>
        {
            using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(target, new EsaOpenOptions { Validation = EsaValidationLevel.Header });
            DocumentMap map = DocumentMap.Of(tree)!;
            long total = map.TextLength, sink = 0;
            var rng = new SplitMix64(0x5336_0003UL);
            for (int i = 0; i < 1_000_000; i++)
            {
                long d = map.DocumentOf((long)(rng.Next() % (ulong)total), out long offset);
                if (d >= 0) sink += map.PositionOf(d, offset);
            }

            log("S36-MEM-SINK " + sink.ToString(CultureInfo.InvariantCulture));
        });
        cell.DeleteContainer("c");
        return results;
    }
}

/// <summary>Row R6: the time of <c>DocumentOf</c> by binary search over the starts of a container (random positions, the median of 7 rounds of 10^6 calls after 2 warm-ups).</summary>
internal static class DocumentOfProbe
{
    internal static void Run(long n, long records, Action<string> log, out double median, out long allocated)
    {
        using var cell = new CollectionCell(n, records, "docof");
        _ = cell.Build("d", '#');
        (string target, _) = cell.Paths("d");
        using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(target, new EsaOpenOptions { Validation = EsaValidationLevel.Header });
        DocumentMap map = DocumentMap.Of(tree)!;
        long total = map.TextLength;
        const int Calls = 1_000_000;
        var positions = new long[Calls];
        var rng = new SplitMix64(0x5336_0002UL);
        for (int i = 0; i < Calls; i++) positions[i] = (long)(rng.Next() % (ulong)total);
        var rounds = new List<double>();
        long sink = 0;
        allocated = 0;
        for (int round = 0; round < 9; round++)
        {
            long before = GC.GetAllocatedBytesForCurrentThread();
            long t0 = Stopwatch.GetTimestamp();
            for (int i = 0; i < Calls; i++) sink += map.DocumentOf(positions[i], out long offset) + offset;
            double ns = Stopwatch.GetElapsedTime(t0).TotalNanoseconds / Calls;
            allocated = Math.Max(allocated, GC.GetAllocatedBytesForCurrentThread() - before);
            if (round >= 2) rounds.Add(ns);
        }

        rounds.Sort();
        median = rounds[rounds.Count / 2];
        log(string.Create(CultureInfo.InvariantCulture, $"S36-DOCOF n={total} r={records} median_ns={median:F1} min_ns={rounds[0]:F1} max_ns={rounds[^1]:F1} rounds=7 calls={Calls} allocated_bytes_per_round={allocated} sink={sink}"));
    }
}
