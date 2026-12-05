using System.IO.Compression;
using System.Text;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;

namespace SuffixTree.Esa.Tests.Ingest;

/// <summary>
/// The stream input of work package S2.11 (test (d)): a stream cannot be read twice, so it is read once into a clean byte file in the work directory (the spool: n bytes of disk, on the account of the scratch ledger) and built as a text file; the container equals the one of
/// the same FASTA as a file, whatever the pieces in which the stream gives its bytes and through a <see cref="GZipStream"/>; the spool is gone after a success and after a failure at every hook point of the builder and inside the reading itself.
/// </summary>
[TestFixture]
public sealed class StreamInputTests
{
    private static byte[] B(string latin1) => Encoding.Latin1.GetBytes(latin1);

    private static SesaBuildOptions Opts(int v = 3) => SesaRun.Tiny(v) with { MeasureRss = false };

    private static byte[] Fasta()
    {
        var sb = new StringBuilder();
        var rng = new Random(77);
        for (int r = 0; r < 5; r++)
        {
            sb.Append($">rec{r} é stream test\r\n");
            for (int i = 0; i < 300 + (r * 41); i += 60) sb.Append(string.Concat(Enumerable.Range(0, 60).Select(_ => "ACGTNacgtn"[rng.Next(10)]))).Append(r % 2 == 0 ? "\r\n" : "\n");
            if (r == 2) sb.Append("\n\n");
        }
        sb.Append(">empty\n>last\nACGT");
        return Encoding.UTF8.GetBytes(sb.ToString());
    }

    [TestCase(1)]
    [TestCase(7)]
    [TestCase(4093)]
    [TestCase(1 << 20)]
    public void AStream_GivesTheContainerOfTheSameFastaAsAFile_WhateverThePiecesItGivesItsBytesIn(int piece)
    {
        using var dir = new TempDir();
        byte[] fasta = Fasta();
        foreach (bool table in new[] { true, false })
        {
            FastaOptions options = new() { RecordTable = table };
            IngestBuild.Built file = IngestBuild.FromFasta(dir, fasta, options, Opts(), $"f{table}");
            var stream = new ChunkedStream(fasta, piece);
            IngestBuild.Built streamed = IngestBuild.FromInput(dir, IIndexInput.FromStream(stream, options), Opts(), $"s{table}");
            Assert.That(streamed.Container, Is.EqualTo(file.Container), $"table {table}: the stream and the file give one container");
            Assert.That(stream.LargestRead, Is.LessThanOrEqualTo(piece), "the stream was asked for what it gave");
            IngestBuild.AssertRuling8(IngestBuild.FromText(dir, IngestBuild.Cleaned(fasta, options), Opts(), $"t{table}").Container, streamed.Container, table, $"table {table}");
            Assert.That(stream.CanRead, Is.True, "the builder does not dispose the caller's stream");
        }
    }

    [Test]
    public void AGZipStream_GivesTheContainerOfTheSameFastaAsAFile()
    {
        using var dir = new TempDir();
        byte[] fasta = Fasta();
        var gz = new MemoryStream();
        using (var z = new GZipStream(gz, CompressionLevel.SmallestSize, leaveOpen: true)) z.Write(fasta);
        gz.Position = 0;
        using var inflate = new GZipStream(gz, CompressionMode.Decompress);
        IngestBuild.Built streamed = IngestBuild.FromInput(dir, IIndexInput.FromStream(inflate, new FastaOptions()), Opts(), "z");
        Assert.That(streamed.Container, Is.EqualTo(IngestBuild.FromFasta(dir, fasta, new FastaOptions(), Opts(), "f").Container));
        Assert.That(streamed.Result.N, Is.GreaterThan(1000));
    }

    [Test]
    public void APlainStream_IsTheTextPath_AndAFileStreamIsNotDisposed()
    {
        using var dir = new TempDir();
        byte[] text = B("mississippi banana mississippi\nand againÿ");
        IngestBuild.Built viaPath = IngestBuild.FromText(dir, text, Opts(5), "p");
        IngestBuild.Built viaStream = IngestBuild.FromInput(dir, IIndexInput.FromStream(new ChunkedStream(text, 5)), Opts(5), "s");
        Assert.That(viaStream.Container, Is.EqualTo(viaPath.Container), "a plain stream is the bytes, line breaks included, as a text file is");
        Assert.That(SesaOracle.FromBytes(viaStream.Container).VersionMinor, Is.Zero);
        string path = dir.File("t.txt");
        File.WriteAllBytes(path, text);
        using FileStream fs = File.OpenRead(path);
        IngestBuild.Built viaFile = IngestBuild.FromInput(dir, IIndexInput.FromStream(fs), Opts(5), "f");
        Assert.That(viaFile.Container, Is.EqualTo(viaPath.Container));
        Assert.That(fs.CanRead, Is.True);
    }

    [Test]
    public void AStreamWithoutAWorkDirectory_IsRefusedByName_BeforeAnythingHappens_AndIsNotRead()
    {
        using var dir = new TempDir();
        string outDir = dir.Sub("out");
        Directory.CreateDirectory(outDir);
        var calls = new List<string>();
        foreach (IIndexInput input in new Func<ChunkedStream, IIndexInput>[] { s => IIndexInput.FromStream(s), s => IIndexInput.FromStream(s, new FastaOptions()) }.Select(f => f(new ChunkedStream(Fasta(), 100))))
        {
            ArgumentException e = Assert.Throws<ArgumentException>(() => SesaBuilder.Build(input, Path.Combine(outDir, "x.sesa"), Opts() with { Hook = calls.Add }))!;
            Assert.That(e.Message, Does.Contain("work directory"), "the refusal names what is missing");
            Assert.That(e.Message, Does.Contain("WorkDirectory"), "and the option that names it");
        }
        Assert.That(calls, Is.Empty, "refused before the first hook point");
        Assert.That(Directory.GetFileSystemEntries(outDir), Is.Empty);
        var untouched = new ChunkedStream(Fasta(), 100);
        Assert.Throws<ArgumentException>(() => SesaBuilder.Build(IIndexInput.FromStream(untouched), Path.Combine(outDir, "x.sesa"), Opts()));
        Assert.That(untouched.Reads, Is.Zero, "the stream was not read");
    }

    [Test]
    public void AResumableBuild_OfAStream_IsRefusedByName_ABuildOfFileAndMemoryIsNot()
    {
        using var dir = new TempDir();
        string outDir = dir.Sub("out");
        string work = dir.Sub("work");
        Directory.CreateDirectory(outDir);
        Directory.CreateDirectory(work);
        var calls = new List<string>();
        ArgumentException e = Assert.Throws<ArgumentException>(() => SesaBuilder.Build(IIndexInput.FromStream(new ChunkedStream(Fasta(), 100), new FastaOptions()), Path.Combine(outDir, "x.sesa"), Opts() with { Resume = true, WorkDirectory = work, Hook = calls.Add }))!;
        Assert.That(e.Message, Does.Contain("stream").And.Contain("Resume"));
        Assert.That(calls, Is.Empty);
        Assert.That(Directory.GetFileSystemEntries(outDir), Is.Empty);
        Assert.That(Directory.GetFileSystemEntries(work), Is.Empty);
        Assert.DoesNotThrow(() => SesaBuilder.Build(IIndexInput.FromMemory(B("mississippi")), Path.Combine(outDir, "m.sesa"), Opts() with { Resume = true }));
    }

    [Test]
    public void TheSpool_HoldsTheCleanLetters_IsOnTheLedger_AndIsGoneAsSoonAsTheTextIsPacked()
    {
        using var dir = new TempDir();
        byte[] fasta = Fasta();
        byte[] cleaned = IngestBuild.Cleaned(fasta, new FastaOptions());
        string work = dir.Sub("work");
        string outDir = dir.Sub("out");
        Directory.CreateDirectory(work);
        Directory.CreateDirectory(outDir);
        var counters = new IoCounters();
        var seen = new Dictionary<string, (string[] Files, long Length, long Live)>();
        SesaBuildOptions o = Opts() with
        {
            Counters = counters,
            WorkDirectory = work,
            Hook = point =>
            {
                string[] files = Directory.GetFiles(work, "*", SearchOption.AllDirectories);
                string? spool = files.FirstOrDefault(f => Path.GetFileName(f) == "spool.bin");
                seen[point] = (files, spool is null ? -1 : new FileInfo(spool).Length, counters.ScratchLiveBytes);
            },
        };
        SesaBuildResult r = SesaBuilder.Build(IIndexInput.FromStream(new ChunkedStream(fasta, 333), new FastaOptions()), Path.Combine(outDir, "x.sesa"), o);
        Assert.That(seen[SesaHooks.Start].Files.Where(f => !f.EndsWith(".lock", StringComparison.Ordinal)), Is.Empty, "nothing before the first pass (but the lock of the directory of the ingest: work package S2.12 takes it before the build begins)");
        Assert.That(seen[SesaHooks.Scanned].Length, Is.EqualTo(cleaned.Length), "the spool is the cleaned text: n bytes of disk");
        Assert.That(seen[SesaHooks.Scanned].Live, Is.GreaterThanOrEqualTo(cleaned.Length), "and is on the account of the scratch ledger");
        Assert.That(seen[SesaHooks.Created].Length, Is.EqualTo(cleaned.Length));
        Assert.That(seen[SesaHooks.Packed].Length, Is.EqualTo(-1), "the spool is deleted as soon as the text is packed: PH1 to PH6 do not hold it");
        Assert.That(seen[SesaHooks.SaBuilt].Files.Select(Path.GetFileName), Does.Not.Contain("spool.bin"));
        Assert.That(r.SpoolBytes, Is.EqualTo(cleaned.Length));
        Assert.That(counters.ScratchPeakBytes, Is.GreaterThanOrEqualTo(cleaned.Length));
        Assert.That(Directory.GetFileSystemEntries(work), Is.Empty, "nothing is left after the build");
        Assert.That(counters.ScratchLiveBytes, Is.Zero);
    }

    [Test]
    public void ThePlainStreamSpool_IsTheStreamsBytes_AndOnTheLedger()
    {
        using var dir = new TempDir();
        byte[] text = B(new string('a', 700) + new string('c', 300));
        string work = dir.Sub("work");
        string outDir = dir.Sub("out");
        Directory.CreateDirectory(work);
        Directory.CreateDirectory(outDir);
        var counters = new IoCounters();
        long length = -2, live = -2;
        SesaBuildOptions o = Opts() with
        {
            Counters = counters,
            WorkDirectory = work,
            Hook = point =>
            {
                if (point != SesaHooks.Scanned) return;
                length = new FileInfo(Directory.GetFiles(work, "spool.bin", SearchOption.AllDirectories).Single()).Length;
                live = counters.ScratchLiveBytes;
            },
        };
        SesaBuilder.Build(IIndexInput.FromStream(new ChunkedStream(text, 64)), Path.Combine(outDir, "x.sesa"), o);
        Assert.That((length, live), Is.EqualTo((1000L, 1000L)));
    }

    [Test]
    public void TheSpool_IsGoneAfterAFailureAtEveryHookPointOfTheBuilder_AndNothingIsLeft()
    {
        byte[] fasta = Fasta();
        foreach (string point in SesaHooks.All)
        {
            using var dir = new TempDir();
            string work = dir.Sub("work");
            string outDir = dir.Sub("out");
            Directory.CreateDirectory(work);
            Directory.CreateDirectory(outDir);
            var counters = new IoCounters();
            SesaBuildOptions o = Opts() with { Counters = counters, WorkDirectory = work, Hook = p => { if (p == point) throw new InjectedFailureException(p); } };
            Assert.Throws<InjectedFailureException>(() => SesaBuilder.Build(IIndexInput.FromStream(new ChunkedStream(fasta, 500), new FastaOptions()), Path.Combine(outDir, "x.sesa"), o), point);
            Assert.That(Directory.GetFileSystemEntries(work), Is.Empty, $"{point}: the spool and the table are gone");
            Assert.That(Directory.GetFileSystemEntries(outDir), Is.Empty, $"{point}: no target, no temporary file, no scratch directory");
            Assert.That(counters.ScratchLiveBytes, Is.Zero, $"{point}: nothing is left on the account");
            ProcFds.AssertClosed(point, Directory.GetFiles(dir.Path, "*", SearchOption.AllDirectories), [work, outDir]);
        }
    }

    [Test]
    public void TheSpool_IsGoneAfterAFailureAtEveryHookPoint_AlsoForAPlainStreamAndAFileFasta()
    {
        byte[] fasta = Fasta();
        foreach (string kind in new[] { "plain", "fasta-file" })
        {
            foreach (string point in new[] { SesaHooks.Start, SesaHooks.Scanned, SesaHooks.Created, SesaHooks.Packed, SesaHooks.SaBuilt, SesaHooks.Checksummed, SesaHooks.MagicWritten })
            {
                using var dir = new TempDir();
                string work = dir.Sub("work");
                string outDir = dir.Sub("out");
                Directory.CreateDirectory(work);
                Directory.CreateDirectory(outDir);
                string file = dir.File("in.fa");
                File.WriteAllBytes(file, fasta);
                IIndexInput input = kind == "plain" ? IIndexInput.FromStream(new ChunkedStream(B("mississippi banana mississippi"), 4)) : IIndexInput.FromFasta(file);
                SesaBuildOptions o = Opts() with { WorkDirectory = work, Hook = p => { if (p == point) throw new InjectedFailureException(p); } };
                Assert.Throws<InjectedFailureException>(() => SesaBuilder.Build(input, Path.Combine(outDir, "x.sesa"), o), $"{kind} {point}");
                Assert.That(Directory.GetFileSystemEntries(work), Is.Empty, $"{kind} {point}");
                Assert.That(Directory.GetFileSystemEntries(outDir), Is.Empty, $"{kind} {point}");
            }
        }
    }

    [Test]
    public void AStreamThatFailsWhileItIsSpooled_FailsTheBuild_AndLeavesNoSpool()
    {
        using var dir = new TempDir();
        byte[] fasta = Fasta();
        string work = dir.Sub("work");
        string outDir = dir.Sub("out");
        Directory.CreateDirectory(work);
        Directory.CreateDirectory(outDir);
        var counters = new IoCounters();
        IOException e = Assert.Throws<IOException>(() => SesaBuilder.Build(IIndexInput.FromStream(new FailingStream(fasta, 700), new FastaOptions()), Path.Combine(outDir, "x.sesa"), Opts() with { Counters = counters, WorkDirectory = work }))!;
        Assert.That(e.Message, Does.Contain("dropped"));
        Assert.That(Directory.GetFileSystemEntries(work), Is.Empty);
        Assert.That(Directory.GetFileSystemEntries(outDir), Is.Empty);
        Assert.That(counters.ScratchLiveBytes, Is.Zero);
    }

    [Test]
    public void AStreamThatBreaksTheGrammar_AfterTheSpoolWasWritten_IsRefusedWithTheLineAndTheOffset_AndLeavesNoSpool()
    {
        using var dir = new TempDir();
        byte[] fasta = [.. Fasta(), .. B("\nACG T\n")];
        string work = dir.Sub("work");
        string outDir = dir.Sub("out");
        Directory.CreateDirectory(work);
        Directory.CreateDirectory(outDir);
        var counters = new IoCounters();
        InvalidDataException e = Assert.Throws<InvalidDataException>(() => SesaBuilder.Build(IIndexInput.FromStream(new ChunkedStream(fasta, 257), new FastaOptions()), Path.Combine(outDir, "x.sesa"), Opts() with { Counters = counters, WorkDirectory = work }))!;
        Assert.That(FastaFailure.Of(e)?.Error, Is.EqualTo(FastaError.ControlByte));
        Assert.That(FastaFailure.Of(e), Is.EqualTo(FastaReference.Parse(fasta, new FastaOptions()).Error));
        Assert.That(Directory.GetFileSystemEntries(work), Is.Empty);
        Assert.That(counters.ScratchLiveBytes, Is.Zero);
    }

    [Test]
    public void AStream_IsReadOnceToItsEnd_AndRecordsFirstReadsOnlyAsFarAsTheFirstRecordNeeds()
    {
        using var dir = new TempDir();
        byte[] fasta = Fasta();
        var stream = new ChunkedStream(fasta, 1000);
        IngestBuild.FromInput(dir, IIndexInput.FromStream(stream, new FastaOptions()), Opts(), "a");
        Assert.That(stream.TotalBytes, Is.EqualTo(fasta.Length), "every byte was asked for once");
        byte[] twoRecords = B(">a\nACGT\n>b\nGG\n \u0001 not valid FASTA " + new string('x', 5000));
        var first = new ChunkedStream(twoRecords, 3);
        IngestBuild.Built built = IngestBuild.FromInput(dir, IIndexInput.FromStream(first, new FastaOptions { Records = FastaRecords.First }), Opts(), "b");
        Assert.That(built.Result.N, Is.EqualTo(4), "the first record only; the rest, which is not valid FASTA, is not read");
        Assert.That(first.TotalBytes, Is.LessThan(200), "and the stream was not drained");
    }
}
