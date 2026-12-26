using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.Ingest;
using SuffixTree.Esa.Tests.S3.Collections;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.DerivedSections;

/// <summary>Work package S3.8, row R18: a read through a section allocates nothing (the median of five windows of calls, after the first call), and the stored count and the rank are read in place.</summary>
[TestFixture]
public class DerivedSectionAllocationTests
{
    private const int Calls = 2_500;

    private static long MedianOfWindows(Action call)
    {
        call();
        var windows = new List<long>();
        for (int w = 0; w < 5; w++)
        {
            long before = GC.GetAllocatedBytesForCurrentThread();
            for (int i = 0; i < Calls; i++) call();
            windows.Add(GC.GetAllocatedBytesForCurrentThread() - before);
        }

        windows.Sort();
        return windows[2];
    }

    [Test]
    public void TheReadsThroughTheSections_AllocateNothing()
    {
        using var dir = new TempDir();
        string[] docs = [.. Enumerable.Range(0, 60).Select(k => string.Concat(Enumerable.Repeat("ACGTTGCAAC"[(k % 7)..], 8)))];
        IngestBuild.Built built = DerivedBuild.Of(dir, docs, '#', DerivedKinds.All, tag: "a");
        using EsaSuffixTree tree = CollectionSupport.Open(built.Target);
        CollectionIndex index = CollectionIndex.Open(tree);
        Assert.That(index.Sections, Is.EqualTo(DerivedKinds.All));
        var documents = new long[256];
        foreach (StrandMode mode in new[] { StrandMode.Forward, StrandMode.Reverse, StrandMode.Both })
        {
            Assert.That(MedianOfWindows(() => index.ListDocuments("ACGT", mode, StrandAlphabet.Dna, 0, documents)), Is.Zero, $"ListDocuments through DOCARRAY, {mode}");
            Assert.That(MedianOfWindows(() => index.CountDocuments("TTGCA", mode, StrandAlphabet.Dna)), Is.Zero, $"CountDocuments through DOCCOUNT, {mode}");
        }

        DocumentMap map = index.Documents;
        long p = 0;
        Assert.That(MedianOfWindows(() => _ = map.DocumentOf(p++ % map.TextLength)), Is.Zero, "DocumentOf through DOCBITS");
        Assert.That(MedianOfWindows(() => _ = map.DocumentOf(p++ % map.TextLength, out _)), Is.Zero, "DocumentOf with the offset through DOCBITS");
    }
}
