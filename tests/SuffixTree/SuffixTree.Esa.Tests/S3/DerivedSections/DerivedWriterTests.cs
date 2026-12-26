using System.Buffers.Binary;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.Ingest;
using SuffixTree.Esa.Tests.S3.Collections;
using SuffixTree.Esa.Tests.TestSupport;
using SuffixTree.Indexing;

namespace SuffixTree.Esa.Tests.S3.DerivedSections;

/// <summary>
/// Work package S3.8, rows R6, R8 and R17: the writer at its edges: a table with no room, a table of 61 entries, the budget with the section DOCBITS beside, the data that a crash left past the file size, and a container that another party changes between the phases of a call (the staging file
/// is the signal: it exists from the moment that the pass of the last section starts, and the pass of the DOCCOUNT section of a text of two million letters takes about a tenth of a second, so a thread that waits for the file is in time).
/// </summary>
[TestFixture]
public class DerivedWriterTests
{
    private static string Copy(TempDir dir, string source, string name)
    {
        string path = dir.File(name);
        File.Copy(source, path, overwrite: true);
        return path;
    }

    /// <summary>A container whose table holds <paramref name="entries"/> sections: the sections of the container and empty optional sections of unknown kinds (a table is checked for the bounds of each entry, not for a gap or an overlap).</summary>
    private static byte[] WithEntries(byte[] image, int entries)
    {
        SesaOracle o = SesaOracle.FromBytes(image);
        var sections = o.Sections.Select(s => new SesaSection(s.Kind, s.Flags, s.Offset, s.Length, s.Count, s.ElemWidth, s.Codec, s.Param0, s.Param1, s.Crc)).ToList();
        int dummy = 200;
        while (sections.Count < entries) sections.Add(new SesaSection(dummy++, SesaFormat.FlagHasCrc, SesaFormat.PageBytes, 0, 0, 0, 1, 0, 0, 0));
        var header = new SesaHeader { TextLength = o.TextLen, NodeCount = o.NodeCount, FileSize = o.FileSize, LrsDepth = o.LrsDepth, LrsRank = o.LrsRank, PosWidth = o.PosWidth, Sigma = o.Sigma, TextSha256 = o.TextSha256, BuildFlags = o.BuildFlags };
        byte[] result = (byte[])image.Clone();
        SesaFormat.EncodeHeaderPage(header, sections, withMagic: true).CopyTo(result, 0);
        return result;
    }

    [Test]
    public void ATableWithNoRoom_IsRefusedByName_AndATableWithOneEntryLeftTakesTheSection()
    {
        using var dir = new TempDir();
        byte[] plain = CollectionSupport.Build(dir, ["ACGT", "CGTA", "GTAC"], '#', tag: "r").Container;
        int have = SesaOracle.FromBytes(plain).SectionCount;
        string full = dir.File("full.sesa");
        File.WriteAllBytes(full, WithEntries(plain, SesaFormat.MaxSections));
        NotSupportedException e = Assert.Throws<NotSupportedException>(() => EsaDerivedSections.AddDocBitsSection(full, fsync: false))!;
        Assert.That(e.Message, Does.Contain("62").And.Contain("no room"));
        string room = dir.File("room.sesa");
        File.WriteAllBytes(room, WithEntries(plain, SesaFormat.MaxSections - 1));
        Assert.That(EsaDerivedSections.AddDocBitsSection(room, fsync: false), Is.GreaterThan(0), $"{have} sections of the container and the dummies make 61 entries: one more fits");
        Assert.That(SesaOracle.FromBytes(File.ReadAllBytes(room)).SectionCount, Is.EqualTo(SesaFormat.MaxSections));
    }

    [Test]
    public void TheBudget_OfTheDocArrayPass_IsNotAskedWhenDocBitsIsThereOrComesInTheSameCall()
    {
        using var dir = new TempDir();
        byte[] plain = CollectionSupport.Build(dir, [new string('A', 40_000), "ACGT", new string('C', 40_000)], '#', tag: "b").Container;
        long text = SesaOracle.FromBytes(plain).TextLen;
        string a = dir.File("a.sesa"), b = dir.File("b.sesa"), c = dir.File("c.sesa");
        File.WriteAllBytes(a, plain);
        File.WriteAllBytes(b, plain);
        File.WriteAllBytes(c, plain);
        const long Tiny = 1_000; // the bit vector of this text takes 10,700 bytes
        Assert.That(EsaDerivedSections.DocArrayBuildBytes(text), Is.GreaterThan(Tiny));
        Assert.Throws<NotSupportedException>(() => DerivedSectionWriter.Add(a, CollectionSections.DocArray, false, Tiny, default), "alone, the pass needs the bit vector");
        DerivedSectionWriter.Outcome both = DerivedSectionWriter.Add(a, CollectionSections.DocArray | CollectionSections.DocBits, false, Tiny, default);
        Assert.That(both.Written, Is.GreaterThan(0), "with DOCBITS in the same call the pass reads the rank from the section and needs no bit vector");
        Assert.That(EsaDerivedSections.AddDocBitsSection(b, fsync: false), Is.GreaterThan(0));
        Assert.That(EsaDerivedSections.AddDocArraySection(b, fsync: false, budgetBytes: Tiny), Is.GreaterThan(0), "with DOCBITS in the container the pass needs no bit vector either");
        SesaOracle viaOneCall = SesaOracle.FromBytes(File.ReadAllBytes(a)), viaTwoCalls = SesaOracle.FromBytes(File.ReadAllBytes(b));
        foreach (int kind in new[] { DerivedKinds.DocArray, DerivedKinds.DocBits })
        {
            Assert.That(viaOneCall.Payload(kind), Is.EqualTo(viaTwoCalls.Payload(kind)), $"the sections of the same call and of two calls (the order in the file differs) have the same payload: {DerivedKinds.NameOf(kind)}");
        }

        _ = EsaDerivedSections.AddDocArraySection(c, fsync: false);
        _ = EsaDerivedSections.AddDocBitsSection(c, fsync: false);
        Assert.That(SesaOracle.FromBytes(File.ReadAllBytes(c)).Payload(DerivedKinds.DocArray), Is.EqualTo(SesaOracle.FromBytes(File.ReadAllBytes(b)).Payload(DerivedKinds.DocArray)), "the heap vector and the mapped section give the same DOCARRAY");
    }

    [Test]
    public void TheDataThatACrashLeftPastTheFileSize_AreCutOff_WhateverTheirLength()
    {
        using var dir = new TempDir();
        byte[] plain = CollectionSupport.Build(dir, ["ACGT", "CGTA", "GTAC"], '#', tag: "x").Container;
        string expected = dir.File("expected.sesa");
        File.WriteAllBytes(expected, plain);
        _ = EsaDerivedSections.AddDocBitsSection(expected, fsync: false);
        foreach (int extra in new[] { 1, 2, 9, 5000 })
        {
            string path = dir.File("extra" + extra + ".sesa");
            File.WriteAllBytes(path, [.. plain, .. new byte[extra].Select(_ => (byte)0x5A)]);
            Assert.That(EsaDerivedSections.AddDocBitsSection(path, fsync: false), Is.GreaterThan(0), $"{extra} bytes past the file size");
            Assert.That(File.ReadAllBytes(path), Is.EqualTo(File.ReadAllBytes(expected)), $"{extra} bytes past the file size are not part of the container");
        }
    }

    [Test]
    public void TheLongestText_OfTheDocArrayPass_IsExactAtTheLowestBudget()
    {
        long least = EsaDerivedSections.DocArrayBuildBytes(0);
        long longest = EsaDerivedSections.MaxDocArrayTextLength(least);
        Assert.That(longest, Is.GreaterThan(0), "a budget of exactly the bytes of the empty text holds the texts that share its words");
        Assert.That(EsaDerivedSections.DocArrayBuildBytes(longest), Is.EqualTo(least));
        Assert.That(EsaDerivedSections.DocArrayBuildBytes(longest + 1), Is.GreaterThan(least));
        Assert.That(EsaDerivedSections.MaxDocArrayTextLength(least - 1), Is.Zero, "one byte less holds nothing");
    }

    /// <summary>Runs <c>AddDocCountSection</c> on a copy of a container of two million letters and, when the staging file of the pass appears, lets <paramref name="whileStaged"/> change the container or the staging file (the pass is still running).</summary>
    private static (Exception? Failure, byte[] After, byte[] Before) Race(Action<string, string> whileStaged)
    {
        using var dir = new TempDir();
        var rng = new SplitMix64(0x5338_00AAUL);
        string[] docs = [.. Enumerable.Range(0, 4).Select(_ => string.Create(500_000, rng, static (span, g) => { for (int i = 0; i < span.Length; i++) span[i] = "ACGT"[g.NextInt(4)]; }))];
        string input = dir.File("race.fa"), plain = dir.File("plain.sesa"), scratch = dir.Sub("s");
        Directory.CreateDirectory(scratch);
        File.WriteAllBytes(input, CollectionSupport.Fasta(docs));
        _ = EsaIndexBuilder.Build(IIndexInput.FromFasta(input, new FastaOptions { Separator = '#' }), plain, new EsaBuildOptions { Fsync = false, ScratchDirectory = scratch });
        string target = Copy(dir, plain, "target.sesa");
        byte[] before = File.ReadAllBytes(target);
        string stage = target + ".doccount.stage";
        using var cancel = new CancellationTokenSource(TimeSpan.FromMinutes(2));
        var watcher = new Thread(() =>
        {
            while (!cancel.IsCancellationRequested && !File.Exists(stage)) Thread.Sleep(1);
            if (File.Exists(stage)) whileStaged(target, stage);
        });
        watcher.Start();
        Exception? failure = null;
        try
        {
            _ = EsaDerivedSections.AddDocCountSection(target, fsync: false);
        }
        catch (Exception e) when (e is IOException or InvalidDataException or NotSupportedException)
        {
            failure = e;
        }

        watcher.Join();
        return (failure, File.ReadAllBytes(target), before);
    }

    [Test]
    public void AStagingFileThatIsGone_FailsTheCall_AndLeavesTheContainerAsItWas()
    {
        (Exception? failure, byte[] after, byte[] before) = Race((_, stage) => File.Delete(stage));
        Assert.That(failure, Is.InstanceOf<FileNotFoundException>());
        Assert.That(after, Is.EqualTo(before), "the container is as it was: the failure is rolled back to the old file size");
    }

    [Test]
    public void AContainerThatGrowsDuringTheCall_IsRefusedByName_AndNothingIsWritten()
    {
        (Exception? failure, byte[] after, byte[] before) = Race((target, _) =>
        {
            using var file = new FileStream(target, FileMode.Append, FileAccess.Write, FileShare.ReadWrite | FileShare.Delete);
            file.WriteByte(0x5A);
        });
        Assert.That(failure, Is.InstanceOf<IOException>());
        Assert.That(failure!.Message, Does.Contain("changed").And.Contain("nothing was written"));
        Assert.That(after, Is.EqualTo([.. before, 0x5A]), "the container is what the other party left");
    }

    [Test]
    public void AHeaderPageThatChangesDuringTheCall_IsRefusedByName_AndNothingIsWritten()
    {
        (Exception? failure, byte[] after, byte[] before) = Race((target, _) =>
        {
            using var file = new FileStream(target, FileMode.Open, FileAccess.Write, FileShare.ReadWrite | FileShare.Delete);
            file.Position = 4000;
            file.WriteByte(0x5A); // a byte of the zero padding of the header page: its length is the same
        });
        Assert.That(failure, Is.InstanceOf<IOException>());
        Assert.That(failure!.Message, Does.Contain("changed").And.Contain("header page"));
        byte[] expected = (byte[])before.Clone();
        expected[4000] = 0x5A;
        Assert.That(after, Is.EqualTo(expected), "the container is what the other party left");
        _ = BinaryPrimitives.ReadUInt32LittleEndian(after);
    }
}
