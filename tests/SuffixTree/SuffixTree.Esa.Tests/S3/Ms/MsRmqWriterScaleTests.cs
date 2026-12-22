using System.Diagnostics;
using System.Globalization;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.Ms;

/// <summary>
/// S3.4, the decision of row R7 (RMQ) at scale (measurement; [Explicit], listed in <c>skips.tsv</c>): <see cref="EsaRmqWriter.AddRmqSection"/> over a copy of the container named by <c>S34_CONTAINER</c> (a container without the section, at most one copy of
/// it on the disk of <c>S34_WORK</c>, default the temporary directory; the copy is kept when <c>S34_KEEP</c> is 1, for the measurement of the walk over it): the peak of <c>RssAnon</c> of the call (a sampler thread, every 10 ms; the gate A1 is 320 MB), the seconds, a call cancelled in the middle leaves the container as it was (size and
/// header page), the section equals the one that <c>RmqWriter</c> computes in memory, and the matching statistics over the container with the section equal those over the one without. The line <c>S34-RMQ</c> prints the figures.
/// </summary>
[TestFixture]
[Category("Measurement")]
[Explicit("Measurement of row R7 (RMQ) of S3.4: the post-build RMQ writer over a copy of a container of 10^7 .. 2 x 10^8 symbols; run with S34_CONTAINER=<file> --filter FullyQualifiedName~MsRmqWriterScaleTests")]
public class MsRmqWriterScaleTests
{
    private const double LimitMb = 320.0;

    [Test]
    public void AddRmqSection_OverACopyOfAContainer_HoldsA1_EqualsTheBuildersSection_AndTheCancelledCallLeavesTheContainerAsItWas()
    {
        string? source = Environment.GetEnvironmentVariable("S34_CONTAINER");
        Assert.That(source, Is.Not.Null.And.Not.Empty, "S34_CONTAINER must name the container (a missing input is a failure, never a skip)");
        Assert.That(File.Exists(source), Is.True, source);
        string work = Environment.GetEnvironmentVariable("S34_WORK") is { Length: > 0 } w ? w : Path.GetTempPath();
        string copy = Path.Combine(work, "s34-rmq-" + Guid.NewGuid().ToString("N") + ".sesa");
        File.Copy(source!, copy);
        try
        {
            long originalLength = new FileInfo(copy).Length;
            byte[] originalPage = ReadPage(copy);
            long n, rows;
            (SesaSection lcp, SesaSection? overflow, LcpKind kind) = ReadSections(copy, out n, out rows);
            Assert.That(SesaOracle.FromBytes(originalPage).Find(SesaFormat.KindRmq), Is.Null, "the copy has no RMQ section");

            // a call cancelled in the middle: the file ends as it was
            using (var cancel = new CancellationTokenSource())
            {
                cancel.CancelAfter(TimeSpan.FromMilliseconds(400));
                bool cancelled = false;
                try { _ = EsaRmqWriter.AddRmqSection(copy, fsync: false, cancel.Token); }
                catch (OperationCanceledException) { cancelled = true; }
                TestContext.Out.WriteLine($"S34-RMQ-CANCEL cancelled={cancelled} lengthAfter={new FileInfo(copy).Length} lengthBefore={originalLength}");
                if (cancelled)
                {
                    Assert.That(new FileInfo(copy).Length, Is.EqualTo(originalLength), "the data that the cancelled call had written are cut off");
                    Assert.That(ReadPage(copy), Is.EqualTo(originalPage), "the header page is the old one");
                    Assert.That(File.Exists(copy + ".header.bak"), Is.False);
                }
                else
                {
                    Assert.That(n, Is.LessThan(20_000_000), "a call that is not cancelled in 400 ms is a call over a small container");
                    File.Copy(source!, copy, overwrite: true);
                }
            }

            double baseline, peak;
            long samples;
            double seconds;
            using (var sampler = new MsPeakSampler())
            {
                baseline = sampler.ReadMb();
                sampler.Start();
                var clock = Stopwatch.StartNew();
                long written = EsaRmqWriter.AddRmqSection(copy, fsync: true);
                seconds = clock.Elapsed.TotalSeconds;
                (peak, samples) = sampler.Stop();
                Assert.That(written, Is.EqualTo(RmqWriter.LengthFor(rows)));
            }

            // the section equals the pyramid of the builder's own writer (in memory: 0.13 bytes per symbol)
            uint[] expected = RmqWriter.Build(source!, kind, lcp.Offset, rows, overflow?.Offset ?? 0, overflow?.Count ?? 0, null);
            long equalBytes = CompareSection(copy, expected);
            TestContext.Out.WriteLine(string.Create(CultureInfo.InvariantCulture,
                $"S34-RMQ n={n} sectionBytes={4L * expected.Length} seconds={seconds:F1} baselineMb={baseline:F1} peakMb={peak:F1} samples={samples} limitMb={LimitMb} equalBytes={equalBytes} fileBytes={new FileInfo(copy).Length}"));
            Assert.That(equalBytes, Is.EqualTo(4L * expected.Length), "the section is the one of the builder's writer, byte for byte");
            Assert.That(peak, Is.LessThanOrEqualTo(LimitMb), $"n={n}: the peak of RssAnon (MB) of the call");

            // the matching statistics over the container with the section equal those over the one without
            var a = Sums(source!);
            var b = Sums(copy);
            TestContext.Out.WriteLine($"S34-RMQ-MS n={n} withoutSection={a} withSection={b}");
            Assert.That(b, Is.EqualTo(a));
            Assert.That(EsaRmqWriter.AddRmqSection(copy), Is.Zero, "a second call finds the section");
        }
        finally
        {
            File.Delete(copy + ".header.bak");
            if (Environment.GetEnvironmentVariable("S34_KEEP") == "1") TestContext.Out.WriteLine($"S34-RMQ-KEPT file={Path.GetFileName(copy)}");
            else File.Delete(copy);
        }
    }

    private static byte[] ReadPage(string path)
    {
        using var f = new FileStream(path, FileMode.Open, FileAccess.Read, FileShare.Read);
        var page = new byte[SesaFormat.PageBytes];
        f.ReadExactly(page);
        return page;
    }

    private static (SesaSection Lcp, SesaSection? Overflow, LcpKind Kind) ReadSections(string path, out long n, out long rows)
    {
        using SesaFile file = SesaFile.Open(path, new EsaOpenOptions { Validation = EsaValidationLevel.Header, Access = EsaAccessMode.Checked });
        n = file.Parsed.Header.TextLength;
        rows = n + 1;
        return (file.Parsed.Lcp, file.Parsed.Overflow, file.Parsed.LcpKind);
    }

    private static long CompareSection(string path, uint[] expected)
    {
        using SesaFile file = SesaFile.Open(path, new EsaOpenOptions { Validation = EsaValidationLevel.Header, Access = EsaAccessMode.Checked });
        SesaSection s = file.Sections.Single(x => x.Kind == SesaFormat.KindRmq);
        Assert.That(s.Length, Is.EqualTo(4L * expected.Length));
        using var f = new FileStream(path, FileMode.Open, FileAccess.Read, FileShare.ReadWrite);
        f.Position = s.Offset;
        var buffer = new byte[1 << 20];
        long equal = 0;
        uint crc = 0;
        while (equal < s.Length)
        {
            int take = (int)Math.Min(buffer.Length, s.Length - equal);
            f.ReadExactly(buffer.AsSpan(0, take));
            crc = Crc32C.Append(crc, buffer.AsSpan(0, take));
            for (int i = 0; i < take; i += 4)
            {
                if (System.Buffers.Binary.BinaryPrimitives.ReadUInt32LittleEndian(buffer.AsSpan(i)) != expected[(equal + i) / 4]) return equal + i;
            }

            equal += take;
        }

        Assert.That(s.Crc, Is.EqualTo(crc), "the CRC-32C of the entry");
        return equal;
    }

    private static (long Starts, long SumLength, long SumCount) Sums(string path)
    {
        using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(path);
        long n = tree.TextLength;
        int length = (int)Math.Min(2_000_000, n / 2);
        var rng = new SplitMix64(0x34E1UL);
        long start = (long)(rng.Next() % (ulong)(n - length));
        var q = new char[length];
        EsaText text = tree.Index.TextView;
        for (int from = 0; from < length; from += 1 << 20) text.CopyTo(start + from, q.AsSpan(from, Math.Min(1 << 20, length - from)));
        for (int i = 0; i < q.Length; i++)
        {
            if (rng.Next() % 100 == 0) q[i] = "ACGT"[(int)(rng.Next() % 4)];
        }

        var sink = new MsSumSink();
        MatchingStatistics.Stream(tree, q, ref sink);
        return (sink.Starts, sink.SumLength, sink.SumCount);
    }
}
