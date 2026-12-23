using System.Diagnostics;
using System.Globalization;
using System.Text;
using Microsoft.Win32.SafeHandles;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.Collections;

/// <summary>The environment of the measurement tests of S3.6: the size of the inputs and the benchmark directory (a missing input is a failure, never a skip).</summary>
internal static class S3Env
{
    /// <summary>The number of symbols of a cell: the environment variable <c>S36_N</c> when set, else <paramref name="fallback"/>.</summary>
    internal static long Symbols(long fallback) => long.TryParse(Environment.GetEnvironmentVariable("S36_N"), NumberStyles.Integer, CultureInfo.InvariantCulture, out long n) ? n : fallback;

    /// <summary>The number of records of a cell: <c>S36_R</c> when set, else <paramref name="fallback"/>.</summary>
    internal static long Records(long fallback) => long.TryParse(Environment.GetEnvironmentVariable("S36_R"), NumberStyles.Integer, CultureInfo.InvariantCulture, out long r) ? r : fallback;

    /// <summary>The text of the benchmark directory of that many symbols (<c>data/dna_10m.txt</c>, <c>dna_100m.txt</c>) or the cut of a longer one.</summary>
    internal static string TextFile(long n)
    {
        string? dir = Environment.GetEnvironmentVariable("SEQERON_BENCH_DIR");
        Assert.That(dir, Is.Not.Null.And.Not.Empty, "SEQERON_BENCH_DIR must name the benchmark directory (a missing input is a failure, never a skip)");
        string name = n switch { 1_000_000 => "dna_1m.txt", 10_000_000 => "dna_10m.txt", 100_000_000 => "dna_100m.txt", 1_000_000_000 => "dna_1000m.txt", _ => "dna_1000m.txt" };
        string path = Path.Combine(dir!, "data", name);
        Assert.That(File.Exists(path), Is.True, path);
        return path;
    }

    /// <summary>A scratch directory for the containers of a measurement: <c>S36_WORK</c> when set (the benchmark directory's disk), else the temporary directory.</summary>
    internal static string WorkRoot() => Environment.GetEnvironmentVariable("S36_WORK") is { Length: > 0 } w ? w : Path.GetTempPath();
}

/// <summary>Makes the FASTA file of a collection: <paramref name="records"/> records cut at random points from the first <paramref name="n"/> symbols of a text file, 60 letters per line, written in blocks (nothing of the size of the text is held).</summary>
internal static class FastaMaker
{
    /// <summary>Writes the file and returns the sorted cut points (record k is [cut k, cut k + 1)).</summary>
    internal static long[] Write(string textPath, long n, long records, ulong seed, string target)
    {
        var rng = new SplitMix64(seed);
        var cuts = new long[records + 1];
        cuts[records] = n;
        for (long i = 1; i < records; i++) cuts[i] = (long)(rng.Next() % (ulong)(n + 1));
        Array.Sort(cuts, 1, (int)(records - 1));
        using SafeFileHandle input = File.OpenHandle(textPath, FileMode.Open, FileAccess.Read);
        Assert.That(RandomAccess.GetLength(input), Is.GreaterThanOrEqualTo(n), "the text file has the symbols");
        using var output = new FileStream(target, FileMode.Create, FileAccess.Write, FileShare.None, 1 << 20);
        var block = new byte[1 << 20];
        var line = new byte[61];
        line[60] = (byte)'\n';
        for (long k = 0; k < records; k++)
        {
            byte[] header = Encoding.ASCII.GetBytes(">r" + k.ToString(CultureInfo.InvariantCulture) + "\n");
            output.Write(header);
            long at = cuts[k], end = cuts[k + 1], fill = 0;
            while (at < end)
            {
                int take = (int)Math.Min(block.Length, end - at);
                int got = RandomAccess.Read(input, block.AsSpan(0, take), at);
                Assert.That(got, Is.EqualTo(take));
                for (int i = 0; i < take; i++)
                {
                    line[fill++] = block[i];
                    if (fill == 60)
                    {
                        output.Write(line, 0, 61);
                        fill = 0;
                    }
                }

                at += take;
            }

            if (fill > 0)
            {
                line[fill] = (byte)'\n';
                output.Write(line, 0, (int)fill + 1);
                line[60] = (byte)'\n';
            }
        }

        return cuts;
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
        try { _handle = File.OpenHandle("/proc/self/status"); }
        catch (IOException) { _handle = null; }
        catch (UnauthorizedAccessException) { _handle = null; }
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
            if (b is (byte)' ' or (byte)'\t') { if (kb == 0) continue; break; }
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

/// <summary>Row R6: the time of <c>DocumentOf</c> by binary search over the starts of a container (random positions, the median of 7 rounds of 10^6 calls after 2 warm-ups).</summary>
internal static class DocumentMapCost
{
    internal static void Run(long n, params long[] recordCounts)
    {
        string text = S3Env.TextFile(n);
        using var dir = new TempDir();
        string root = S3Env.WorkRoot();
        foreach (long r in recordCounts)
        {
            string fasta = Path.Combine(root, $"s36-docof-{Environment.ProcessId}-{r}.fa"), target = Path.Combine(root, $"s36-docof-{Environment.ProcessId}-{r}.sesa");
            string scratch = Path.Combine(root, $"s36-docof-{Environment.ProcessId}-{r}.w");
            Directory.CreateDirectory(scratch);
            try
            {
                FastaMaker.Write(text, n, r, 0x5336_0001UL + (ulong)r, fasta);
                _ = EsaIndexBuilder.Build(IIndexInput.FromFasta(fasta, new FastaOptions { Separator = CollectionSupport.Sep }), target, new EsaBuildOptions { Threads = 4, Fsync = false, ScratchDirectory = scratch });
                using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(target, new EsaOpenOptions { Validation = EsaValidationLevel.Header });
                DocumentMap map = DocumentMap.Of(tree)!;
                long total = map.TextLength;
                const int Calls = 1_000_000;
                var positions = new long[Calls];
                var rng = new SplitMix64(0x5336_0002UL);
                for (int i = 0; i < Calls; i++) positions[i] = (long)(rng.Next() % (ulong)total);
                var rounds = new List<double>();
                long sink = 0, allocated = 0;
                for (int round = 0; round < 9; round++)
                {
                    long before = GC.GetAllocatedBytesForCurrentThread();
                    long t0 = Stopwatch.GetTimestamp();
                    for (int i = 0; i < Calls; i++) sink += map.DocumentOf(positions[i], out long offset) + offset;
                    double ns = Stopwatch.GetElapsedTime(t0).TotalNanoseconds / Calls;
                    allocated = GC.GetAllocatedBytesForCurrentThread() - before;
                    if (round >= 2) rounds.Add(ns);
                }

                rounds.Sort();
                double median = rounds[rounds.Count / 2];
                TestContext.Out.WriteLine(string.Create(CultureInfo.InvariantCulture, $"S36-DOCOF n={total} r={r} median_ns={median:F1} min_ns={rounds[0]:F1} max_ns={rounds[^1]:F1} rounds=7 calls={Calls} allocated_bytes={allocated} sink={sink}"));
                Assert.That(allocated, Is.Zero, $"r = {r}: DocumentOf allocates nothing");
                if (r >= 100_000) Assert.That(median, Is.LessThanOrEqualTo(130.0), $"r = {r}: DocumentOf by binary search at most 130 ns");
            }
            finally
            {
                foreach (string f in new[] { fasta, target }) if (File.Exists(f)) File.Delete(f);
                if (Directory.Exists(scratch)) Directory.Delete(scratch, true);
            }
        }
    }
}
