using System.Text;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;

namespace SuffixTree.Esa.Tests.Ingest;

/// <summary>
/// The edges of the sources of PH0 (work package S2.11), read through <see cref="PackedSource"/> directly: the limit of the writer is a limit on the letters (exactly the limit is accepted, one more is refused, whatever the input), a stale directory of the ingest that a killed build left
/// is replaced, a reader that does not keep names does not judge them, the packer refuses a target of another size, and the statistics are those that the text path makes of the same bytes.
/// </summary>
[TestFixture]
public sealed class IngestBoundaryTests
{
    private static byte[] B(string latin1) => Encoding.Latin1.GetBytes(latin1);

    private static PackedSource Open(TempDir dir, IIndexInput input, bool work = true, string name = "ingest") => ((IndexInputBase)input).Open(new IngestContext(dir.Sub(name), work, null));

    [Test]
    public void TheLimitOfTheWriter_IsALimitOnTheLetters_ExactlyTheLimitIsAccepted_OneMoreIsRefused_WhateverTheInput()
    {
        using var dir = new TempDir();
        string fa = dir.File("in.fa");
        File.WriteAllBytes(fa, B(">a\nACGT\nACGT\n>b\nACGT\n"));
        byte[] plain = B("ACGTACGTACGT");
        Func<IIndexInput>[] factories =
        [
            () => IIndexInput.FromMemory(plain),
            () => IIndexInput.FromFasta(fa),
            () => IIndexInput.FromFasta(fa, new FastaOptions { RecordTable = false }),
            () => IIndexInput.FromStream(new MemoryStream(B(">a\nACGTACGTACGT\n")), new FastaOptions()),
            () => IIndexInput.FromStream(new MemoryStream(plain)),
        ];
        int at = 0;
        foreach (Func<IIndexInput> make in factories)
        {
            string description = make().Description;
            using PackedSource ok = Open(dir, make(), name: $"ok{at}");
            Assert.That(ok.Scan(new PackedTextWriterOptions { MaxSymbols = 12 }).N, Is.EqualTo(12), $"{description}: exactly the limit");
            using PackedSource over = Open(dir, make(), name: $"over{at}");
            NotSupportedException e = Assert.Throws<NotSupportedException>(() => over.Scan(new PackedTextWriterOptions { MaxSymbols = 11 }), description)!;
            Assert.That(e.Message, Does.Contain("PackedTextWriterOptions.MaxSymbols"), description);
            at++;
        }
    }

    [Test]
    public void TheStatistics_OfEveryInput_AreWhatTheTextPathMakesOfTheSameBytes()
    {
        using var dir = new TempDir();
        byte[] cleaned = B("ACGTTGCANACGTRYACGTAAAACCCCGGGGTTTT");
        string text = dir.File("t.txt");
        File.WriteAllBytes(text, cleaned);
        PackedTextInfo expected = PackedTextWriter.Scan(text);
        string fa = dir.File("in.fa");
        File.WriteAllBytes(fa, B(">x\nACGTTGCANACGTRY\n>y\nACGTAAAACCCCGGGGTTTT\n"));
        foreach (IIndexInput input in new[] { IIndexInput.FromMemory(cleaned), IIndexInput.FromFasta(fa), IIndexInput.FromStream(new ChunkedStream(File.ReadAllBytes(fa), 3), new FastaOptions()), IIndexInput.FromStream(new ChunkedStream(cleaned, 5)) })
        {
            using PackedSource source = Open(dir, input);
            PackedTextInfo got = source.Scan(new PackedTextWriterOptions { BlockSymbols = 8 });
            Assert.That((got.N, got.Bits, got.Sha256, got.Letters, got.Counts), Is.EqualTo((expected.N, expected.Bits, expected.Sha256, expected.Letters, expected.Counts)), input.Description);
        }
    }

    [Test]
    public void AStaleDirectoryOfTheIngest_FromAKilledBuild_IsReplaced_NotTrusted()
    {
        using var dir = new TempDir();
        foreach (string kind in new[] { "stream", "fasta" })
        {
            string stale = dir.Sub("ingest-" + kind);
            Directory.CreateDirectory(stale);
            File.WriteAllBytes(Path.Combine(stale, "spool.bin"), B("left behind by a build that was killed"));
            File.WriteAllBytes(Path.Combine(stale, "docmap-starts.bin"), B("stale"));
            string fa = dir.File("in.fa");
            File.WriteAllBytes(fa, B(">a\nACGT\n"));
            IIndexInput input = kind == "stream" ? IIndexInput.FromStream(new MemoryStream(B(">a\nACGT\n")), new FastaOptions()) : IIndexInput.FromFasta(fa);
            using PackedSource source = Open(dir, input, name: "ingest-" + kind);
            PackedTextInfo info = source.Scan(new PackedTextWriterOptions());
            Assert.That(info.N, Is.EqualTo(4), kind);
            Assert.That(source.Table?.Count, Is.EqualTo(1), kind);
            Assert.That(new FileInfo(Path.Combine(stale, "docmap-starts.bin")).Length, Is.EqualTo(4), $"{kind}: the file of the starts is the one of this table (one record of 4 bytes), not the stale one");
            if (kind == "stream") Assert.That(new FileInfo(Path.Combine(stale, "spool.bin")).Length, Is.EqualTo(4), "the spool is the new one");
        }
    }

    [Test]
    public void AStaleSpool_IsNotAppendedTo_TheStreamBuildOfTheSameTargetStillWorks()
    {
        using var dir = new TempDir();
        string work = dir.Sub("work");
        string outDir = dir.Sub("out");
        Directory.CreateDirectory(outDir);
        string stale = Path.Combine(work, "x.sesa.tmp.in");
        Directory.CreateDirectory(stale);
        File.WriteAllBytes(Path.Combine(stale, "spool.bin"), B("left behind"));
        SesaBuildResult r = SesaBuilder.Build(IIndexInput.FromStream(new MemoryStream(B(">a\nACGTACGTAC\n")), new FastaOptions()), Path.Combine(outDir, "x.sesa"), SesaRun.Tiny(1) with { WorkDirectory = work });
        Assert.That(r.N, Is.EqualTo(10));
        Assert.That(Directory.GetFileSystemEntries(work), Is.Empty);
    }

    [Test]
    public void ANameOverTheLimit_IsNotJudgedByAReaderThatDoesNotKeepNames_ItIsPassTwo()
    {
        byte[] file = [.. B(">"), .. Enumerable.Repeat((byte)'n', FastaReader.MaxNameBytes + 5), .. B("\nACGT\n>ÿ\nGG\n")];
        var sink = new RecordingSink();
        var reader = new FastaReader(new FastaOptions(), sink, collectNames: false);
        Assert.That(reader.Feed(file), Is.True);
        reader.Finish();
        Assert.That(Encoding.Latin1.GetString(sink.Result(null).Text), Is.EqualTo("ACGTGG"));
        Assert.That(FastaFailure.Of(Assert.Throws<InvalidDataException>(() => new FastaReader(new FastaOptions(), new RecordingSink(), collectNames: true).Feed(file))!)!.Value.Error, Is.EqualTo(FastaError.NameTooLong));
    }

    [Test]
    public void ThePacker_RefusesATargetOfAnotherSize_AndAnInputThatHasMoreLettersThanTheScanCounted()
    {
        using var dir = new TempDir();
        byte[] text = B("ACGTACGTAC");
        string path = dir.File("t.txt");
        File.WriteAllBytes(path, text);
        PackedTextInfo info = PackedTextWriter.Scan(path);
        using MappedOutputFile file = MappedOutputFile.Create(dir.File("o.bin"), info.TotalBytes + 1);
        using MappedWindowWriter wrong = file.CreateWriter(0, info.TotalBytes + 1, 1 << 10, null);
        Assert.Throws<ArgumentException>(() => _ = new BlockPacker(info, wrong, 8));
        using MappedOutputFile right = MappedOutputFile.Create(dir.File("p.bin"), info.TotalBytes);
        using MappedWindowWriter writer = right.CreateWriter(0, info.TotalBytes, 1 << 10, null);
        var packer = new BlockPacker(info, writer, 8);
        packer.Add(text);
        InvalidOperationException e = Assert.Throws<InvalidOperationException>(() => packer.Add(B("ACGTACGTACGTACGT")))!;
        Assert.That(e.Message, Does.Contain("changed between the two passes"));
    }

    [Test]
    public void AMemorySource_PackedAgainstTheScanOfAnotherLength_NamesTheTwoLengths()
    {
        using var dir = new TempDir();
        var options = new PackedTextWriterOptions { BlockSymbols = 8 };
        using PackedSource longer = Open(dir, IIndexInput.FromMemory(B("ACGTACGTAC")), name: "a");
        PackedTextInfo info = longer.Scan(options);
        using PackedSource shorter = Open(dir, IIndexInput.FromMemory(B("ACGTACGT")), name: "b");
        using MappedOutputFile file = MappedOutputFile.Create(dir.File("o.bin"), info.TotalBytes);
        using MappedWindowWriter writer = file.CreateWriter(0, info.TotalBytes, 1 << 10, null);
        InvalidOperationException e = Assert.Throws<InvalidOperationException>(() => shorter.Pack(info, writer, options))!;
        Assert.That(e.Message, Does.StartWith("the input has 8 bytes, 10 were scanned").And.Contain("changed between the two passes"));
    }

    [Test]
    public void TheSources_OfTheSameText_PackTheSameBytes_WhateverTheBlockSize()
    {
        using var dir = new TempDir();
        var rng = new Random(5);
        byte[] cleaned = [.. Enumerable.Range(0, 1003).Select(_ => (byte)"ACGTN"[rng.Next(5)])];
        string fa = dir.File("in.fa");
        File.WriteAllBytes(fa, B(">a\n" + string.Join('\n', Enumerable.Range(0, (cleaned.Length + 59) / 60).Select(i => Encoding.Latin1.GetString(cleaned, i * 60, Math.Min(60, cleaned.Length - (i * 60))))) + "\n"));
        string text = dir.File("t.txt");
        File.WriteAllBytes(text, cleaned);
        byte[]? reference = null;
        foreach (int block in new[] { 8, 16, 24, 1 << 20 })
        {
            foreach (IIndexInput input in new[] { IIndexInput.FromTextFile(text), IIndexInput.FromFasta(fa, new FastaOptions { RecordTable = false }), IIndexInput.FromMemory(cleaned), IIndexInput.FromStream(new ChunkedStream(File.ReadAllBytes(fa), 11), new FastaOptions { RecordTable = false }) })
            {
                var options = new PackedTextWriterOptions { BlockSymbols = block };
                using PackedSource source = Open(dir, input, name: $"b{block}-{input.Description.GetHashCode(StringComparison.Ordinal)}");
                PackedTextInfo info = source.Scan(options);
                string target = dir.File($"p{block}.bin");
                using (MappedOutputFile file = MappedOutputFile.Create(target, info.TotalBytes))
                using (MappedWindowWriter writer = file.CreateWriter(0, info.TotalBytes, 1 << 10, null)) source.Pack(info, writer, options);
                byte[] packed = IngestBuild.ReadAll(target);
                reference ??= packed;
                Assert.That(packed, Is.EqualTo(reference), $"{input.Description}, block {block}");
            }
        }
    }
}
