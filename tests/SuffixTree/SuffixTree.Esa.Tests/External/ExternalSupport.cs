using System.Runtime.InteropServices;
using System.Text;
using SuffixTree.Esa.External;

namespace SuffixTree.Esa.Tests.External;

/// <summary>A scratch directory of one test (deleted with it).</summary>
/// <summary>The memory gate A1 (RssAnon at most 320 MB) reads the whole process, and in a test run that process is the test host.</summary>
internal static class HostMemory
{
    /// <summary>Returns to the system what earlier tests left behind, so that the figure of the next build is the builder's and not their garbage.</summary>
    internal static void Settle() => GC.Collect(GC.MaxGeneration, GCCollectionMode.Aggressive, blocking: true, compacting: true);

    /// <summary>
    /// The managed heap once it has stopped changing, for a figure that is the difference of two readings. <c>GC.GetTotalMemory(true)</c> is content with a change under
    /// 5 % of the heap, so what earlier tests left (objects with a finalizer above all) can be counted in the first reading and be gone at the second.
    /// </summary>
    internal static long SettledHeapBytes()
    {
        long previous = long.MaxValue, current = 0;
        for (int pass = 0; pass < 10; pass++)
        {
            Settle();
            GC.WaitForPendingFinalizers();
            Settle();
            current = GC.GetTotalMemory(forceFullCollection: false);
            if (Math.Abs(current - previous) < 1024) break;
            previous = current;
        }

        return current;
    }

    /// <summary>
    /// The live bytes of the large and pinned object heaps, as the collector recorded them at a settling collection. Unlike <see cref="SettledHeapBytes"/> it does not
    /// count what other threads of the test host allocate after that collection (small objects, some kilobytes), so a difference of two readings is exact for arrays.
    /// </summary>
    internal static long SettledLargeObjectBytes()
    {
        _ = SettledHeapBytes();
        ReadOnlySpan<GCGenerationInfo> generations = GC.GetGCMemoryInfo(GCKind.FullBlocking).GenerationInfo;
        long live = 0;
        for (int g = GC.MaxGeneration + 1; g < generations.Length; g++)
            live += generations[g].SizeAfterBytes - generations[g].FragmentationAfterBytes;
        return live;
    }
}

/// <summary>A build in a process of its own (the Bench, which builds through <c>EsaIndexBuilder.Build</c>), for a figure that reads the whole process.</summary>
internal static class OwnProcessBuild
{
    internal static double RssAnonPeakMb(TempDir dir, string input, int threads, int expectedThreadsUsed)
    {
        string host = Environment.ProcessPath is { } path && Path.GetFileNameWithoutExtension(path) == "dotnet" ? path : "dotnet";
        var start = new System.Diagnostics.ProcessStartInfo(host) { RedirectStandardOutput = true, RedirectStandardError = true, UseShellExecute = false };
        foreach (string arg in new[] { Path.Combine(AppContext.BaseDirectory, "SuffixTree.Esa.Bench.dll"), "sesa", "build", "--input", input, "--work", dir.Sub("own-process"), "--threads", threads.ToString(System.Globalization.CultureInfo.InvariantCulture), "--fsync", "false" })
            start.ArgumentList.Add(arg);
        using var process = System.Diagnostics.Process.Start(start) ?? throw new InvalidOperationException("the Bench did not start");
        Task<string> stdout = process.StandardOutput.ReadToEndAsync();
        Task<string> stderr = process.StandardError.ReadToEndAsync();
        Assert.That(process.WaitForExit(TimeSpan.FromMinutes(3)), Is.True, "the Bench finished");
        Assert.That(process.ExitCode, Is.Zero, stdout.Result + stderr.Result);
        var rows = new Dictionary<string, string>();
        foreach (string line in stdout.Result.Split('\n'))
        {
            string[] f = line.Split('\t');
            if (f.Length >= 4 && f[0] == "R" && f[1] == "sesa") rows[f[2]] = f[3];
        }
        Assert.That(rows.GetValueOrDefault("path"), Is.EqualTo("facade"), "the Bench builds through EsaIndexBuilder");
        Assert.That(rows.GetValueOrDefault("threads_used"), Is.EqualTo(expectedThreadsUsed.ToString(System.Globalization.CultureInfo.InvariantCulture)), "the measured build ran the same workers");
        return double.Parse(rows["rssanon_peak_mb"], System.Globalization.CultureInfo.InvariantCulture);
    }
}

internal sealed class TempDir : IDisposable
{
    internal TempDir()
    {
        Path = System.IO.Path.Combine(System.IO.Path.GetTempPath(), "esa-ext-" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(Path);
    }

    internal string Path { get; }

    /// <summary>A file path inside the directory (nothing is created).</summary>
    internal string File(string name) => System.IO.Path.Combine(Path, name);

    /// <summary>A subdirectory path (nothing is created).</summary>
    internal string Sub(string name) => System.IO.Path.Combine(Path, name);

    public void Dispose()
    {
        if (Directory.Exists(Path)) Directory.Delete(Path, true);
    }
}

/// <summary>An <see cref="IProcSource"/> that serves fixed texts, or fails the way a platform without <c>/proc</c> does.</summary>
internal sealed class FakeProcSource : IProcSource
{
    private readonly Dictionary<string, Func<byte[]>> _files = [];

    /// <summary>Number of reads, answered or not.</summary>
    internal int Calls { get; private set; }

    /// <summary>When set, every read throws this exception (a hostile source).</summary>
    internal Exception? Throws { get; set; }

    internal FakeProcSource With(string path, string text)
    {
        byte[] bytes = Encoding.ASCII.GetBytes(text);
        _files[path] = () => bytes;
        return this;
    }

    /// <summary>The content is produced anew at every read.</summary>
    internal FakeProcSource WithSeries(string path, Func<int, string> text)
    {
        int call = 0;
        _files[path] = () => Encoding.ASCII.GetBytes(text(call++));
        return this;
    }

    public int TryRead(string path, Span<byte> buffer)
    {
        Calls++;
        if (Throws is not null) throw Throws;
        if (!_files.TryGetValue(path, out Func<byte[]>? make)) return -1;
        byte[] bytes = make();
        int take = Math.Min(bytes.Length, buffer.Length);
        bytes.AsSpan(0, take).CopyTo(buffer);
        return take;
    }
}

internal static class FileBits
{
    internal static void WriteUInts(string path, ReadOnlySpan<uint> values) => File.WriteAllBytes(path, MemoryMarshal.AsBytes(values).ToArray());

    internal static uint[] ReadUInts(string path) => MemoryMarshal.Cast<byte, uint>(File.ReadAllBytes(path)).ToArray();

    /// <summary>Every permutation of 0..count-1 (Heap's algorithm order is not needed: lexicographic by recursion).</summary>
    internal static IEnumerable<uint[]> Permutations(int count)
    {
        var current = Enumerable.Range(0, count).Select(i => (uint)i).ToArray();
        return Permute(current, 0);
    }

    private static IEnumerable<uint[]> Permute(uint[] a, int k)
    {
        if (k == a.Length)
        {
            yield return (uint[])a.Clone();
            yield break;
        }
        for (int i = k; i < a.Length; i++)
        {
            (a[k], a[i]) = (a[i], a[k]);
            foreach (uint[] p in Permute(a, k + 1)) yield return p;
            (a[k], a[i]) = (a[i], a[k]);
        }
    }
}

/// <summary>An <see cref="IReservationSource"/> that behaves like a platform: with or without fallocate, with a known or unknown amount of free space, or like a disk that is full.</summary>
internal sealed class FakeReservationSource : IReservationSource
{
    public bool CanPreallocate { get; set; }

    /// <summary>Free bytes reported (-1: unknown).</summary>
    public long Free { get; set; } = -1;

    /// <summary>When set, the preallocating creation throws this exception.</summary>
    public Exception? PreallocateThrows { get; set; }

    public int PreallocateCalls { get; private set; }

    public int FreeCalls { get; private set; }

    public string? LastDirectory { get; private set; }

    /// <summary>Every directory that the source was asked about, in order.</summary>
    public List<string> Asked { get; } = [];

    public FileStream CreatePreallocated(string path, long length)
    {
        PreallocateCalls++;
        if (PreallocateThrows is not null) throw PreallocateThrows;
        return new FileStream(path, FileMode.Create, FileAccess.ReadWrite, FileShare.ReadWrite);
    }

    public long AvailableFreeBytes(string directory)
    {
        FreeCalls++;
        Asked.Add(directory);
        LastDirectory = directory;
        return Free;
    }
}

/// <summary>What the kernel says about the mappings of this process (Linux: <c>/proc/self/maps</c>): lets a test see that a disposed window or reader really unmapped its view.</summary>
internal static class ProcMaps
{
    /// <summary>True when a mapping of <paramref name="path"/> exists, false when none does, null when this platform has no <c>/proc/self/maps</c>.</summary>
    internal static bool? Contains(string path)
    {
        const string maps = "/proc/self/maps";
        if (!OperatingSystem.IsLinux() || !File.Exists(maps)) return null;
        string full = System.IO.Path.GetFullPath(path);
        return File.ReadLines(maps).Any(l => l.EndsWith(full, StringComparison.Ordinal) || l.EndsWith(full + " (deleted)", StringComparison.Ordinal)); // the kernel appends " (deleted)" to the mapping of a file that was removed while it was mapped
    }
}
