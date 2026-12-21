using System.Globalization;
using Microsoft.Win32.SafeHandles;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.Strands;

/// <summary>
/// S3.2, G4 and the registered row R5 (measurement; [Explicit], listed in <c>skips.tsv</c>): the strand queries add no resident anonymous memory. Over an opened container of 10^8 symbols, the peak of <c>RssAnon</c> (a
/// sampler thread, every 10 ms) during 10^6 count queries on <see cref="StrandMode.Both"/> is within 5 MB of the peak during the same 10^6 queries on <see cref="StrandMode.Forward"/>; the two arms alternate twice in the process
/// (the second pair is the null of the first). The container is built by the public builder from <c>dna_100m.txt</c> unless <c>S32_CONTAINER_1E8</c> names a path: an existing container there is used, and a missing one is built there once and kept (the script of the row sets it, so that three processes build once).
/// Needs <c>SEQERON_BENCH_DIR</c> with <c>data/dna_100m.txt</c>.
/// </summary>
[TestFixture]
[Category("Measurement")]
[Explicit("Measurement of row R5 (work package S3.2): builds or opens a container of 10^8 symbols; run with SEQERON_BENCH_DIR=<dir> --filter FullyQualifiedName~StrandMemoryTests")]
public class StrandMemoryTests
{
    private const int Queries = 1_000_000;
    private const double WithinMb = 5.0;

    private static string Container(string work)
    {
        string? kept = Environment.GetEnvironmentVariable("S32_CONTAINER_1E8");
        string? dir = Environment.GetEnvironmentVariable("SEQERON_BENCH_DIR");
        if (!string.IsNullOrEmpty(kept) && File.Exists(kept)) return kept;
        if (string.IsNullOrEmpty(dir)) Assert.Ignore("SEQERON_BENCH_DIR is not set");
        string target = string.IsNullOrEmpty(kept) ? Path.Combine(work, "dna_100m.sesa") : kept;
        EsaIndexBuilder.Build(IIndexInput.FromTextFile(Path.Combine(dir!, "data", "dna_100m.txt")), target, new EsaBuildOptions { Threads = 4, Fsync = false });
        return target;
    }

    /// <summary>The text of the benchmark file at random offsets: <see cref="Queries"/> windows of 20 letters, as bytes (20 MB, held in both arms alike).</summary>
    private static byte[] Windows(string file)
    {
        var rng = new SplitMix64(77);
        var windows = new byte[Queries * 20];
        using SafeFileHandle handle = File.OpenHandle(file);
        long length = RandomAccess.GetLength(handle);
        for (int i = 0; i < Queries; i++) RandomAccess.Read(handle, windows.AsSpan(i * 20, 20), (long)(rng.Next() % (ulong)(length - 20)));
        return windows;
    }

    private static long Arm(EsaSuffixTree tree, byte[] windows, StrandMode mode)
    {
        long sum = 0;
        Span<char> pattern = stackalloc char[20];
        for (int i = 0; i < Queries; i++)
        {
            for (int k = 0; k < 20; k++) pattern[k] = (char)windows[(i * 20) + k];
            sum += tree.LongCount(pattern, mode, StrandAlphabet.Dna);
        }

        return sum;
    }

    [Test]
    public void RssAnon_IsUnchanged_ByTheStrandQueries()
    {
        string work = Path.Combine(Path.GetTempPath(), "esa-s32-" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(work);
        try
        {
            string container = Container(work);
            string? dir = Environment.GetEnvironmentVariable("SEQERON_BENCH_DIR");
            byte[] windows = Windows(Path.Combine(dir!, "data", "dna_100m.txt"));
            using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(container);
            Assert.That(tree.TextLength, Is.EqualTo(100_000_000));
            using var sampler = new PeakSampler();
            if (sampler.ReadMb() < 0) Assert.Inconclusive("RssAnon is not readable on this platform");
            Arm(tree, windows, StrandMode.Forward);                                             // touch the pages once, so that the arms start alike
            var peaks = new List<(string Arm, double Peak, long Samples, long Sum)>();
            foreach (StrandMode mode in new[] { StrandMode.Forward, StrandMode.Both, StrandMode.Forward, StrandMode.Both })
            {
                GC.Collect();                                                                   // the arms start from the same heap
                sampler.Start();
                long sum = Arm(tree, windows, mode);
                (double peak, long samples) = sampler.Stop();
                peaks.Add((mode.ToString(), peak, samples, sum));
            }

            foreach ((string name, double peak, long samples, long sum) in peaks)
                TestContext.Out.WriteLine(string.Create(CultureInfo.InvariantCulture, $"S32-MEM arm={name} peakRssAnonMb={peak:F1} samples={samples} sum={sum} queries={Queries}"));
            double forward = Math.Max(peaks[0].Peak, peaks[2].Peak), both = Math.Max(peaks[1].Peak, peaks[3].Peak);
            TestContext.Out.WriteLine(string.Create(CultureInfo.InvariantCulture, $"S32-MEM forwardPeakMb={forward:F1} bothPeakMb={both:F1} differenceMb={both - forward:F1} limitMb={WithinMb}"));
            Assert.That(peaks[1].Sum, Is.GreaterThanOrEqualTo(peaks[0].Sum), "the both arm counts at least what the forward arm counts");
            Assert.That(both - forward, Is.LessThanOrEqualTo(WithinMb), "the peak during the strand queries, against the peak during the forward queries (MB)");
        }
        finally
        {
            Directory.Delete(work, true);
        }
    }
}
