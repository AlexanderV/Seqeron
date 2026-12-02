using System.Diagnostics;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;

namespace SuffixTree.Esa.Tests.Large;

/// <summary>
/// Work package S2.8: the whole structure pass, scratch files included, over the generated sections of <c>(a^k b)*</c> at 2^31 + 10 symbols (category <c>LargeScratch</c>, explicit, NOT part of <c>Category=Large</c>): the first text that a 32-bit index cannot
/// hold, through the text stage, the order of the suffix array, the distribution of 2.1 x 10^9 tuples of 12 bytes into scratch (26 GB on disk, written, read, written and read again), Kasai's scan over them, the comparison of the LCP and PSI arrays, the RMQ
/// levels and the child table. It needs 40 GB free in <c>$SEQERON_LARGE_DIR</c> (or the temporary directory) and takes about half an hour (every section is computed by a closed form at about 100 ns an entry, several times over); it is run by hand
/// (<c>--filter Category=LargeScratch</c>) at the end of a package that changes the pass, and its report line (<c>SCRATCH-REPORT</c>) is the evidence that no index of the pass narrows at 2^31. What it cannot prove: 2^32 symbols (60 GB of scratch do not fit this machine; the
/// 40-bit tuple and the cut of the keys are tested as values by <see cref="StructureTuplesTests"/>), and the speed of the pass on a real container.
/// </summary>
[TestFixture]
[Category("LargeScratch")]
[Explicit("Heavy: 26 GB of scratch on disk and about half an hour; run with --filter Category=LargeScratch (see tests/SuffixTree/SuffixTree.Esa.Tests/Large/README.md)")]
public class StructureScratchLargeTests : LargeFixtureBase
{
    private const long TwoTo31 = 1L << 31;
    private const long FreeBytesNeeded = 40L << 30;

    [Test]
    public void TheWholePass_OverGeneratedSections_At2To31Plus10_AcceptsAValidText_WithScratchOnDisk()
    {
        string work = Path.Combine(Directory, "structure-scratch-whole");
        System.IO.Directory.CreateDirectory(work);
        long free = new DriveInfo(Path.GetFullPath(work)).AvailableFreeSpace;
        if (free < FreeBytesNeeded) Assert.Inconclusive($"the scratch of this run is 26 GB: {free >> 30} GB are free in {work}, 40 GB are needed");
        var f = new PeriodicAkB(TwoTo31 + 10, (1 << 15) - 1);
        using GeneratedText text = GeneratedText.Of(f);
        StructureInput<PosGen<W4>> input = GeneratedStructure.Width4(text, work: work);
        long peakScratch = 0;
        SesaVerifierTuning.Trace = step => { if (step == "b2") peakScratch = new DirectoryInfo(work).EnumerateFiles("*", SearchOption.AllDirectories).Sum(x => x.Length); };
        try
        {
            var clock = Stopwatch.StartNew();
            StructureResult result = StructurePass.Run(input);
            TestContext.Out.WriteLine($"SCRATCH-REPORT n={f.Length} seconds={clock.Elapsed.TotalSeconds:F0} scratch_at_b2_bytes={peakScratch} scratch_peak_bytes={result.ScratchPeakBytes} sa_scans={result.SaScans} buffer_bytes={result.BufferBytes} bitmap_bytes={result.BitmapBytes}");
            Assert.That(result.SaScans, Is.EqualTo(2));
            Assert.That(result.ScratchPeakBytes, Is.LessThanOrEqualTo(12L * (f.Length + 1)), "12 bytes per symbol");
            Assert.That(result.ScratchPeakBytes, Is.GreaterThan(10L * f.Length), "the whole suffix array went through scratch");
            Assert.That(System.IO.Directory.GetFileSystemEntries(work), Is.Empty, "nothing is left");
        }
        finally
        {
            SesaVerifierTuning.Reset();
        }
    }
}
