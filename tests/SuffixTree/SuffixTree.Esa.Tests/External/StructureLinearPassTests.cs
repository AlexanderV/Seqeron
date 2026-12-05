using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.Large;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.External;

/// <summary>
/// Work package S2.8, first commit (red on the S1 pass): the <c>Structure</c> level is a LINEAR pass. The Phi pass of S1 read the suffix array once per chunk of the text (n^2 / chunk entries: 24.7 s at 10^8, about ten minutes at 5 x 10^8); the
/// pass of S2.8 distributes the suffix array once into scratch files by the chunk of the text (the distribution of PH4), checks the LCP array and the PSI array from the chunks, and reads the suffix array twice in all (the order check and the
/// distribution). What these tests pin: the scratch lives in the work directory of the open options, in a subdirectory of its own that the opening removes (also when the container is damaged), it is at most 12 bytes per symbol at 4-byte
/// positions and 14 at 5-byte positions, and the number of scans of the suffix array does not depend on the size of a chunk.
/// </summary>
[TestFixture]
public class StructureLinearPassTests
{
    private const int N = 20_000;

    [TearDown]
    public void RestoreTuning() => SesaVerifierTuning.Reset();

    private static string Text => StringFamilies.Random(N, 4, 11);

    private static byte[] Image(string text, int width, bool psi = true)
    {
        byte[] image = SesaTestFile.Image(LcpChildCase.Of(text), psi, codec: ChildCodec.Packed);
        return width == 5 ? Sesa5Encoder.Encode(image) : image;
    }

    private static string Write(TempDir dir, byte[] image, string name = "t.sesa")
    {
        string path = dir.File(name);
        File.WriteAllBytes(path, image);
        return path;
    }

    private static SesaFile OpenAtStructure(string path, string? work) => SesaFile.Open(path, new EsaOpenOptions { Validation = EsaValidationLevel.Structure, WorkDirectory = work });

    private static long Bytes(string directory) => Directory.Exists(directory) ? new DirectoryInfo(directory).EnumerateFiles("*", SearchOption.AllDirectories).Sum(f => f.Length) : 0;

    // ------------------------------------------------------------------------------------------------ the scratch

    [TestCase(4, false, 12)]
    [TestCase(5, false, 12)]
    [TestCase(4, true, 14)]
    [TestCase(5, true, 14)]
    public void TheScratch_LivesInTheWorkDirectory_AtMostTheBytesPerSymbolOfTheTuple_AndTheDirectoryIsLeftAsItWas(int width, bool wide, int bytesPerSymbol)
    {
        // the tuple follows the length of the text, not the width of the container: a text of up to 2^32 - 4 symbols takes 12 bytes at either width; 14 bytes belong to a longer text and are forced here
        SesaVerifierTuning.WideTuple = wide;
        using var dir = new TempDir();
        string path = Write(dir, Image(Text, width));
        string work = dir.Sub("work"); // does not exist: the pass creates it
        SesaVerifierTuning.ChunkSymbols = 1000;
        SesaVerifierTuning.TupleBufferBytes = bytesPerSymbol * 100; // a buffer of 100 tuples: a chunk of 1,000 is written out in ten pieces
        var seen = new Dictionary<string, long>();
        SesaVerifierTuning.Trace = step => seen[step] = Bytes(work);
        SesaOpenReport report;
        using (SesaFile file = OpenAtStructure(path, work)) report = file.Report;
        Assert.That(seen.Keys, Is.SupersetOf(new[] { "b1", "b2", "b3" }), "the three steps of the distributed pass");
        Assert.That(seen["b1"], Is.Zero, "nothing is scratch before the distribution");
        Assert.That(seen["b2"], Is.EqualTo((long)bytesPerSymbol * N), "the whole suffix array is in the scratch files when the first chunk is taken: one tuple per position");
        // between the two distributions every chunk of the first is gone and the second is whole: one tuple per position again, less the 99 + 1 that are still in the write buffers of the first and the last chunk of ranks (the first has 999 tuples, the last one)
        Assert.That(seen["b3"], Is.EqualTo((long)bytesPerSymbol * (N - 100)), "the chunks of the first distribution were removed as they were taken, those of the second are all written");
        Assert.That(seen["end"], Is.Zero, "the chunks of the second distribution were removed as they were taken");
        Assert.That(report.ScratchPeakBytes, Is.InRange((long)bytesPerSymbol * N, (long)bytesPerSymbol * (N + 1)), "the peak of the scratch");
        Assert.That(Directory.Exists(work), Is.True, "the work directory was created for the pass");
        Assert.That(Directory.GetFileSystemEntries(work), Is.Empty, "the files and the subdirectory of the pass are removed");
    }

    [TestCase(4)]
    [TestCase(5)]
    public void TheDefaultWorkDirectory_IsTheSystemTemporaryDirectory_AndItIsLeftAsItWas(int width)
    {
        using var dir = new TempDir();
        string path = Write(dir, Image(Text, width));
        static string[] Ours() => [.. Directory.GetFileSystemEntries(Path.GetTempPath(), "esa-structure-*")];
        string[] before = Ours();
        SesaVerifierTuning.ChunkSymbols = 2000;
        SesaVerifierTuning.TupleBufferBytes = 1200;
        var during = new List<int>();
        SesaVerifierTuning.Trace = step => { if (step == "b2") during.Add(Ours().Except(before).Count()); };
        using (OpenAtStructure(path, null)) { }
        Assert.That(during, Is.EqualTo(new[] { 1 }), "the pass made one subdirectory of its own in the temporary directory");
        Assert.That(Ours().Except(before), Is.Empty);
    }

    /// <summary>The container of <paramref name="text"/> in which the LCP entry of one rank is one too high and nothing else is damaged: the order check passes (the suffixes differ, in order, at the stored depth), so the Phi pass is the one that sees it.</summary>
    private static byte[] OneLcpEntryTooHigh(string text, int width, out int rank)
    {
        LcpChildCase c = LcpChildCase.Of(text);
        int[] sa = c.Sa, lcp = c.Lcp.ToArray();
        byte[] image = Image(text, width);
        OracleSection section = SesaTestFile.Section(image, SesaFormat.KindLcp);
        Assert.That(c.Lcp.Kind, Is.EqualTo(LcpKind.U8), "one byte per LCP entry in this text");
        for (int r = text.Length / 2; r <= text.Length; r++)
        {
            int l = lcp[r], a = sa[r - 1] + l + 1, b = sa[r] + l + 1;
            if (l >= 100 || a >= text.Length || b >= text.Length || text[a] >= text[b]) continue;
            image[section.Offset + r]++;
            SesaTestFile.Reseal(image);
            rank = r;
            return image;
        }
        throw new InvalidOperationException("no rank of this text can take the damage");
    }

    [TestCase(4)]
    [TestCase(5)]
    public void ADamagedContainer_LeavesTheWorkDirectoryEmpty(int width)
    {
        using var dir = new TempDir();
        string path = Write(dir, OneLcpEntryTooHigh(Text, width, out int rank));
        string work = dir.Sub("work");
        SesaVerifierTuning.ChunkSymbols = 1000;
        SesaVerifierTuning.TupleBufferBytes = 1200;
        var reached = new List<string>();
        SesaVerifierTuning.Trace = reached.Add;
        InvalidDataException? e = Assert.Throws<InvalidDataException>(() => OpenAtStructure(path, work).Dispose());
        Assert.That(e!.Message, Does.StartWith($"LCP[{rank}] is "), "the Phi pass names the rank");
        Assert.That(reached, Does.Contain("b3"), "the damage was found after the distribution, not before it");
        Assert.That(Directory.GetFileSystemEntries(work), Is.Empty, "a failed pass removes its scratch");
    }

    [Test]
    public void TwoOpeningsAtOnce_ShareAWorkDirectory_WithoutTouchingEachOthersFiles()
    {
        using var dir = new TempDir();
        string path = Write(dir, Image(Text, 4));
        string work = dir.Sub("work");
        SesaVerifierTuning.ChunkSymbols = 500;
        SesaVerifierTuning.TupleBufferBytes = 1200;
        var failures = new List<Exception>();
        var threads = Enumerable.Range(0, 4).Select(_ => new Thread(() =>
        {
            try
            {
                for (int i = 0; i < 3; i++) OpenAtStructure(path, work).Dispose();
            }
            catch (Exception e)
            {
                lock (failures) failures.Add(e);
            }
        })).ToArray();
        foreach (Thread t in threads) t.Start();
        foreach (Thread t in threads) t.Join();
        Assert.That(failures, Is.Empty, string.Join("; ", failures.Select(f => f.Message)));
        Assert.That(Directory.GetFileSystemEntries(work), Is.Empty);
    }

    [TestCase(4)]
    [TestCase(5)]
    public void ASmallContainer_TouchesNoFileSystem_AtTheDefaultTuning_AsTheLevelOfS1DidNot(int width)
    {
        using var dir = new TempDir();
        string path = Write(dir, Image(StringFamilies.Random(2_000, 4, 3), width));
        string notADirectory = dir.File("a-file");
        File.WriteAllText(notADirectory, "x");
        string work = Path.Combine(notADirectory, "work"); // a directory that cannot be made: any attempt to use it is an IOException
        using (SesaFile file = OpenAtStructure(path, work)) Assert.That(file.Report.ScratchPeakBytes, Is.Zero, "every tuple stayed in its write buffer: no file, no directory");
        SesaVerifierTuning.ChunkSymbols = 500;
        SesaVerifierTuning.TupleBufferBytes = 1200;
        Assert.That(() => OpenAtStructure(path, work), Throws.InstanceOf<IOException>(), "a text that needs files needs a work directory that exists or can be made");
    }

    [TestCase(4, 2_000)]
    [TestCase(5, 2_000)]
    [TestCase(4, 20_000)]
    public void TheMemoryOfTheLevel_FollowsTheSizeOfTheContainer_NotTheTuningOfAHugeOne(int width, int symbols)
    {
        // the stack of the child check held 2^22 frames whatever the text: 64 MiB per opening at S1, 128 MiB with the frames of 32 bytes; a container of two thousand symbols allocated as much as one of 2^32
        using var dir = new TempDir();
        string path = Write(dir, Image(StringFamilies.Random(symbols, 4, 3), width));
        using (OpenAtStructure(path, null)) { } // the first opening compiles the generic instances: it is not the one measured
        long before = GC.GetAllocatedBytesForCurrentThread();
        using (OpenAtStructure(path, null)) { }
        long allocated = GC.GetAllocatedBytesForCurrentThread() - before;
        Assert.That(allocated, Is.LessThan(4L << 20), $"{symbols} symbols allocated {allocated:N0} bytes at the Structure level");
    }

    [TestCase(4, 200)]
    [TestCase(5, 200)]
    [TestCase(4, 3)]
    public void TheStackOfTheChildCheck_HoldsTheDeepestTreeOfTheTextInMemory_SoItNeverSpills(int width, int symbols)
    {
        // a^n has n open intervals at the deepest point of the scan (the depths 0 .. n - 1): the stack made for a text of n symbols holds them without a file
        using var dir = new TempDir();
        string path = Write(dir, Image(new string('a', symbols), width));
        string work = dir.File("not-made");
        using SesaFile file = OpenAtStructure(path, work);
        Assert.That(file.Report.ScratchPeakBytes, Is.Zero);
        Assert.That(Directory.Exists(work), Is.False, "the stack of a^n is not written out, and the work directory is made only when a file is");
    }

    [TestCase(1, 1)]
    [TestCase(2_729, 2_729)]
    [TestCase(2_730, 2_730)]
    [TestCase(4_000, 4_000)]
    public void TheBufferOfAChunk_IsFilledOnlyByAChunkThatIsAsLongAsTheBuffer_SoTheFilesAreMadeFromThere(int symbols, int chunk)
    {
        using var dir = new TempDir();
        string path = Write(dir, Image(StringFamilies.Random(symbols, 4, 4), 4));
        SesaVerifierTuning.ChunkSymbols = chunk;
        string work = dir.Sub("work");
        using SesaFile file = OpenAtStructure(path, work);
        // the default buffer is 32 KB = 2,730 tuples of 12 bytes: a chunk of 2,729 tuples (or the rank chunk of the 2,730th) stays in memory, a chunk of 2,730 fills it and is written
        if (chunk <= 2_729) Assert.That(file.Report.ScratchPeakBytes, Is.Zero, $"{chunk} tuples never fill a buffer of 2,730");
        else Assert.That(file.Report.ScratchPeakBytes, Is.GreaterThan(0), $"a chunk of {chunk} tuples fills a buffer of 2,730 and is written out");
        Assert.That(Directory.Exists(work), Is.EqualTo(chunk > 2_729), "the work directory is made when a file is written, and not before");
    }

    // ------------------------------------------------------------------------------------------------ the linearity

    [TestCase(4, 1000)]
    [TestCase(4, 64)]
    [TestCase(4, 7)]
    [TestCase(5, 1000)]
    [TestCase(5, 64)]
    public void TheSuffixArray_IsScannedTwice_WhateverTheSizeOfAChunk(int width, int chunk)
    {
        using var dir = new TempDir();
        string path = Write(dir, Image(Text, width));
        SesaVerifierTuning.ChunkSymbols = chunk;
        SesaVerifierTuning.SpillDirectory = dir.Sub("spill");
        using SesaFile file = OpenAtStructure(path, dir.Sub("work"));
        Assert.That(file.Report.SaScans, Is.EqualTo(2), "the order check and the distribution; the pass of S1 read it once per chunk of the text");
    }

    // ------------------------------------------------------------------------------------------------ the limit

    [Test]
    public void TheStructureLevel_HasNoLimitOfTheThirtyTwoBitPass_ItsLimitIsTheBitmapOfOneArray()
    {
        Assert.That(IndexLimits.MaxStructureLevel, Is.EqualTo(1L << 36), "2^36 symbols: a bitmap of 2^30 words; S1: 2,147,483,645");
        Assert.That(IndexLimits.MaxStructureLevel, Is.GreaterThan(IndexLimits.MaxContainer4), "a container of 5-byte positions is read by the level");
        Assert.That(IndexLimits.MaxStructureLevel, Is.LessThan(IndexLimits.MaxContainer5));
    }
}
