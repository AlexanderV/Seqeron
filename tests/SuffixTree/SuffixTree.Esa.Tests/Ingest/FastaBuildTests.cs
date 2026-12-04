using System.Text;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;

namespace SuffixTree.Esa.Tests.Ingest;

/// <summary>
/// PH0 over FASTA (work package S2.11): the container built from a FASTA file is the container of the cleaned text (ruling 8: byte for byte without the record table; with it every other section's payload and CRC are the same and the header differs only in the version
/// minor, the section table and FILE_SIZE and the header CRC), at the sizes that the default set can afford (the corpus, with the tiny parameters that rotate the block sizes, the windows and the stages), and what the build does when the input is refused or changes.
/// </summary>
[TestFixture]
public sealed class FastaBuildTests
{
    private static readonly (string Label, FastaOptions Options)[] s_sets =
    [
        ("default", new FastaOptions()),
        ("nofold", new FastaOptions { CaseFold = false }),
        ("reject", new FastaOptions { NPolicy = FastaNPolicy.Reject }),
        ("first", new FastaOptions { Records = FastaRecords.First }),
    ];

    private static byte[] B(string latin1) => Encoding.Latin1.GetBytes(latin1);

    private static SesaBuildOptions Opts(int v) => SesaRun.Tiny(v) with { MeasureRss = false };

    public static IEnumerable<TestCaseData> AcceptedCases()
    {
        int i = 0;
        foreach ((string name, byte[] file) in FastaCorpus.Files)
        {
            if (file.Length > 20_000) continue;
            foreach ((string label, FastaOptions options) in s_sets)
            {
                FastaParse p = FastaReference.Parse(file, options);
                if (p.Error is not null || p.Text.Length == 0) continue;
                foreach (bool table in new[] { true, false }) yield return new TestCaseData(file, options with { RecordTable = table }, i++).SetName($"{name}__{label}__table-{table}");
            }
        }
    }

    [TestCaseSource(nameof(AcceptedCases))]
    public void TheContainerOfAFasta_IsTheContainerOfTheCleanedText_UnderRuling8(byte[] fasta, FastaOptions options, int v)
    {
        using var dir = new TempDir();
        byte[] cleaned = IngestBuild.Cleaned(fasta, options);
        IngestBuild.Built text = IngestBuild.FromText(dir, cleaned, Opts(v));
        IngestBuild.Built fromFasta = IngestBuild.FromFasta(dir, fasta, options, Opts(v));
        IngestBuild.AssertRuling8(text.Container, fromFasta.Container, options.RecordTable, "the container");
        Assert.That(IngestBuild.TextOf(fromFasta.Container), Is.EqualTo(cleaned), "the packed text decodes to the cleaned letters");
    }

    [TestCaseSource(nameof(AcceptedCases))]
    public void TheRecordTable_OfTheContainer_IsTheTableOfTheReference_WhenTheTableIsAsked(byte[] fasta, FastaOptions options, int v)
    {
        using var dir = new TempDir();
        IngestBuild.Built built = IngestBuild.FromFasta(dir, fasta, options, Opts(v));
        FastaParse expected = FastaReference.Parse(fasta, options);
        List<FastaRecord> table = IngestBuild.RecordsOf(built.Container);
        if (!options.RecordTable || expected.Records.Count == 0)
        {
            Assert.That(table, Is.Empty, "no table, no section");
            Assert.That(built.Result.DocMapRecords, Is.Zero);
            return;
        }
        Assert.That(new FastaParse(expected.Text, table, null).Difference(expected), Is.Null, "the oracle's decoding of the section");
        Assert.That((built.Result.DocMapRecords, built.Result.DocMapBytes), Is.EqualTo(((long)expected.Records.Count, DocMapOracle.Length(expected.Records.Count, expected.Records.Sum(r => (long)r.Name.Length), 4))));
        using SesaFile file = SesaFile.Open(built.Target, new EsaOpenOptions { Validation = EsaValidationLevel.Structure });
        DocMapReader reader = DocMapReader.Open(file) ?? throw new AssertionException("the container has no DOCMAP reader");
        Assert.That(reader.Count, Is.EqualTo(expected.Records.Count));
        for (int i = 0; i < expected.Records.Count; i++)
        {
            Assert.That((reader.NameBytes(i).ToArray(), reader.Start(i), reader.Length(i)), Is.EqualTo((expected.Records[i].Name, expected.Records[i].Start, expected.Records[i].Length)), $"record {i}");
            Assert.That(reader.Name(i), Is.EqualTo(expected.Records[i].NameText), $"name of record {i}");
        }
    }

    [Test]
    public void TheContainerOfAFasta_WithPsiAndWithout_AndWithThreads_IsTheContainerOfTheCleanedText()
    {
        using var dir = new TempDir();
        byte[] fasta = B(">one\nACGTACGTAC\nGTACGT\n>two\nGGGGCCCC\nTTTT\n>three\nAC\n");
        FastaOptions options = new() { RecordTable = false };
        byte[] cleaned = IngestBuild.Cleaned(fasta, options);
        foreach ((bool psi, int threads, int v) in new[] { (true, 2, 3), (false, 1, 5), (true, 4, 8) })
        {
            SesaBuildOptions o = SesaRun.Tiny(v, threads, psi) with { MeasureRss = false };
            IngestBuild.AssertRuling8(IngestBuild.FromText(dir, cleaned, o, $"t{v}").Container, IngestBuild.FromFasta(dir, fasta, options, o, $"f{v}").Container, false, $"psi {psi}, threads {threads}");
        }
    }

    [Test]
    public void TheContainerOfAFasta_WithTheDefaultParameters_IsTheContainerOfTheCleanedText_AtAFewThousandLetters()
    {
        using var dir = new TempDir();
        var rng = new Random(2112);
        var sb = new StringBuilder();
        for (int r = 0; r < 7; r++)
        {
            sb.Append(CultureInfoInvariant($">contig_{r} len={r * 100}\r\n"));
            int length = r == 3 ? 0 : 200 + (r * 337);
            for (int i = 0; i < length; i += 60) sb.Append(string.Concat(Enumerable.Range(0, Math.Min(60, length - i)).Select(_ => "ACGTNacgtn"[rng.Next(10)]))).Append(r % 2 == 0 ? "\r\n" : "\n");
        }
        byte[] fasta = B(sb.ToString());
        foreach (bool table in new[] { false, true })
        {
            FastaOptions options = new() { RecordTable = table };
            byte[] cleaned = IngestBuild.Cleaned(fasta, options);
            var o = new SesaBuildOptions { MeasureRss = false, Fsync = false, Threads = 2 };
            IngestBuild.AssertRuling8(IngestBuild.FromText(dir, cleaned, o, $"t{table}").Container, IngestBuild.FromFasta(dir, fasta, options, o, $"f{table}").Container, table, $"table {table}");
        }
    }

    private static string CultureInfoInvariant(FormattableString s) => s.ToString(System.Globalization.CultureInfo.InvariantCulture);

    // ------------------------------------------------------------------------------------------------ ruling 6: no letter at all

    [Test]
    public void AnEmptyTextFile_BuildsTheEmptyContainer_Today_AndAFastaWithNoLetterDoesTheSame()
    {
        using var dir = new TempDir();
        IngestBuild.Built text = IngestBuild.FromText(dir, [], Opts(2));
        Assert.That(text.Result.N, Is.Zero, "the premise of the brief is not the case: an empty text file does not fail, it builds the container of n = 0");
        Assert.That(SesaOracle.FromBytes(text.Container).TextLen, Is.Zero);
        foreach (string name in new[] { "empty-file", "only-blank-lines", "bom-only", "only-lf" })
        {
            byte[] fasta = FastaCorpus.Files.First(f => f.Name == name).Bytes;
            IngestBuild.Built built = IngestBuild.FromFasta(dir, fasta, new FastaOptions(), Opts(2), name);
            Assert.That(built.Container, Is.EqualTo(text.Container), $"{name}: no record and no letter is the empty text, and the container is today's");
        }
    }

    [Test]
    public void AFastaWithRecordsButNoLetter_BuildsTheEmptyContainer_WithATableOfEmptyRecords()
    {
        using var dir = new TempDir();
        byte[] empty = IngestBuild.FromText(dir, [], Opts(2)).Container;
        foreach (string name in new[] { "header-only", "header-only-no-eol", "headers-only" })
        {
            byte[] fasta = FastaCorpus.Files.First(f => f.Name == name).Bytes;
            IngestBuild.Built noTable = IngestBuild.FromFasta(dir, fasta, new FastaOptions { RecordTable = false }, Opts(2), name + "n");
            Assert.That(noTable.Container, Is.EqualTo(empty), $"{name} without the table");
            IngestBuild.Built withTable = IngestBuild.FromFasta(dir, fasta, new FastaOptions(), Opts(2), name + "t");
            IngestBuild.AssertRuling8(empty, withTable.Container, true, name);
            FastaParse expected = FastaReference.Parse(fasta, new FastaOptions());
            Assert.That(IngestBuild.RecordsOf(withTable.Container).Select(r => (r.NameText, r.Start, r.Length)), Is.EqualTo(expected.Records.Select(r => (r.NameText, r.Start, r.Length))));
            Assert.That(withTable.Container.Length, Is.GreaterThan(0));
            using SesaFile file = SesaFile.Open(withTable.Target, new EsaOpenOptions { Validation = EsaValidationLevel.Structure });
            Assert.That(file.Header.TextLength, Is.Zero);
        }
    }

    // ------------------------------------------------------------------------------------------------ an input that is refused

    public static IEnumerable<TestCaseData> RefusedCases()
    {
        foreach ((string name, byte[] file) in FastaCorpus.Files)
        {
            if (file.Length > 20_000) continue;
            foreach ((string label, FastaOptions options) in s_sets)
            {
                if (FastaReference.Parse(file, options).Error is not null) yield return new TestCaseData(file, options).SetName($"{name}__{label}");
            }
        }
    }

    [TestCaseSource(nameof(RefusedCases))]
    public void AFastaThatBreaksTheGrammar_IsRefusedByTheBuild_WithTheLineAndTheOffset_AndNothingIsLeft(byte[] fasta, FastaOptions options)
    {
        using var dir = new TempDir();
        FastaErrorInfo expected = FastaReference.Parse(fasta, options).Error!.Value;
        string input = dir.File("in.fa");
        File.WriteAllBytes(input, fasta);
        string outDir = dir.Sub("out");
        string work = dir.Sub("work");
        Directory.CreateDirectory(outDir);
        Directory.CreateDirectory(work);
        var counters = new IoCounters();
        InvalidDataException e = Assert.Throws<InvalidDataException>(() => SesaBuilder.Build(IIndexInput.FromFasta(input, options), Path.Combine(outDir, "x.sesa"), Opts(1) with { WorkDirectory = work, Counters = counters }))!;
        Assert.That(FastaFailure.Of(e), Is.EqualTo(expected));
        Assert.That(e.Message, Does.Contain($"line {expected.Line}").And.Contain($"offset {expected.Offset}"));
        Assert.That(Directory.GetFileSystemEntries(outDir), Is.Empty, "no target, no temporary file, no scratch directory");
        Assert.That(Directory.GetFileSystemEntries(work), Is.Empty, "no scratch of the ingest");
        Assert.That(counters.ScratchLiveBytes, Is.Zero, "nothing is left on the account of the scratch");
    }

    // ------------------------------------------------------------------------------------------------ records

    [Test]
    public void RecordsFirst_BuildsTheContainerOfTheFirstRecord_WithATableOfOne()
    {
        using var dir = new TempDir();
        byte[] fasta = B(">first one\nACGTAC\nGT\n>second\nTTTT\n>third\nGG\n");
        IngestBuild.Built built = IngestBuild.FromFasta(dir, fasta, new FastaOptions { Records = FastaRecords.First }, Opts(4));
        IngestBuild.Built text = IngestBuild.FromText(dir, B("ACGTACGT"), Opts(4));
        IngestBuild.AssertRuling8(text.Container, built.Container, true, "first");
        List<FastaRecord> table = IngestBuild.RecordsOf(built.Container);
        Assert.That(table.Select(r => (r.NameText, r.Start, r.Length)), Is.EqualTo(new[] { ("first one", 0L, 8L) }));
    }

    [Test]
    public void TheCaseFoldAndTheNPolicy_ChangeTheAlphabet_AsTheDocumentationSays()
    {
        using var dir = new TempDir();
        byte[] fasta = B(">a\nacgtnACGTN\n");
        Assert.That(IngestBuild.TextOf(IngestBuild.FromFasta(dir, fasta, new FastaOptions(), Opts(1), "a").Container), Is.EqualTo(B("ACGTNACGTN")));
        Assert.That(IngestBuild.TextOf(IngestBuild.FromFasta(dir, fasta, new FastaOptions { CaseFold = false }, Opts(1), "b").Container), Is.EqualTo(B("acgtnACGTN")));
        Assert.That(IngestBuild.FromFasta(dir, fasta, new FastaOptions(), Opts(1), "c").Result.Sigma, Is.EqualTo(5));
        Assert.That(IngestBuild.FromFasta(dir, fasta, new FastaOptions { CaseFold = false }, Opts(1), "d").Result.Sigma, Is.EqualTo(10));
    }

    // ------------------------------------------------------------------------------------------------ the input changes between the passes

    [Test]
    public void AFastaThatChangesItsLengthBetweenThePasses_IsRefused_AndNothingIsLeft()
    {
        foreach (string change in new[] { "append", "same-length", "shorter" })
        {
            using var dir = new TempDir();
            string input = dir.File("in.fa");
            File.WriteAllBytes(input, B(">a\nACGTACGTACGT\n>b\nTTTTGGGG\n"));
            string outDir = dir.Sub("out");
            string work = dir.Sub("work");
            Directory.CreateDirectory(outDir);
            Directory.CreateDirectory(work);
            SesaBuildOptions o = Opts(1) with
            {
                WorkDirectory = work,
                BetweenPasses = () => File.WriteAllBytes(input, B(change switch
                {
                    "append" => ">a\nACGTACGTACGT\n>b\nTTTTGGGG\nAC\n",
                    "same-length" => ">a\nACGTACGTACGT\n>b\nTTTTGGGC\n",
                    _ => ">a\nACGTACGTACGT\n>b\nTTTT\n",
                })),
            };
            InvalidOperationException e = Assert.Throws<InvalidOperationException>(() => SesaBuilder.Build(IIndexInput.FromFasta(input, new FastaOptions()), Path.Combine(outDir, "x.sesa"), o))!;
            Assert.That(e.Message, Does.Contain("changed between the two passes"), change);
            if (change == "shorter") Assert.That(e.Message, Does.StartWith("the input has 16 letters, 20 were scanned"), "the reader's own count of the letters is compared with the scan's, before the packer sees the difference");
            Assert.That(Directory.GetFileSystemEntries(outDir), Is.Empty, change);
            Assert.That(Directory.GetFileSystemEntries(work), Is.Empty, change);
        }
    }

    [Test]
    public void AFastaThatBecomesInvalid_BetweenThePasses_IsRefused_AndNothingIsLeft()
    {
        using var dir = new TempDir();
        string input = dir.File("in.fa");
        File.WriteAllBytes(input, B(">a\nACGTACGT\n"));
        string outDir = dir.Sub("out");
        Directory.CreateDirectory(outDir);
        SesaBuildOptions o = Opts(1) with { WorkDirectory = dir.Sub("w"), BetweenPasses = () => File.WriteAllBytes(input, B(">a\nACG TACGT\n")) };
        Directory.CreateDirectory(dir.Sub("w"));
        Assert.Throws<InvalidDataException>(() => SesaBuilder.Build(IIndexInput.FromFasta(input, new FastaOptions()), Path.Combine(outDir, "x.sesa"), o));
        Assert.That(Directory.GetFileSystemEntries(outDir), Is.Empty);
        Assert.That(Directory.GetFileSystemEntries(dir.Sub("w")), Is.Empty);
    }

    // ------------------------------------------------------------------------------------------------ the other inputs, through the new overload

    [Test]
    public void FromTextFile_ThroughTheNewOverload_IsTheTextPath()
    {
        using var dir = new TempDir();
        byte[] text = B("mississippi banana mississippi");
        string input = dir.File("t.txt");
        File.WriteAllBytes(input, text);
        IngestBuild.Built viaPath = IngestBuild.FromText(dir, text, Opts(3), "p");
        IngestBuild.Built viaInput = IngestBuild.FromInput(dir, IIndexInput.FromTextFile(input), Opts(3), "i");
        Assert.That(viaInput.Container, Is.EqualTo(viaPath.Container));
        Assert.That(SesaOracle.FromBytes(viaInput.Container).VersionMinor, Is.Zero, "a text file has no record table: format 1.0");
    }

    [Test]
    public void FromMemory_IsTheTextPath_NeedsNoWorkDirectory_AndLeavesNothing()
    {
        using var dir = new TempDir();
        byte[] text = B("mississippi banana mississippi");
        IngestBuild.Built viaPath = IngestBuild.FromText(dir, text, Opts(3), "p");
        string outDir = dir.Sub("memout");
        Directory.CreateDirectory(outDir);
        SesaBuilder.Build(IIndexInput.FromMemory(text), Path.Combine(outDir, "x.sesa"), Opts(3));
        Assert.That(IngestBuild.ReadAll(Path.Combine(outDir, "x.sesa")), Is.EqualTo(viaPath.Container));
        Assert.That(Directory.GetFileSystemEntries(outDir).Select(Path.GetFileName), Is.EqualTo(new[] { "x.sesa" }));
        IngestBuild.Built empty = IngestBuild.FromInput(dir, IIndexInput.FromMemory(ReadOnlyMemory<byte>.Empty), Opts(3), "e");
        Assert.That(empty.Result.N, Is.Zero);
    }

    [Test]
    public void FromMemory_ChangedBetweenThePasses_IsRefused()
    {
        using var dir = new TempDir();
        byte[] text = B("mississippi banana mississippi");
        string outDir = dir.Sub("out");
        Directory.CreateDirectory(outDir);
        SesaBuildOptions o = Opts(3) with { BetweenPasses = () => text[3] = (byte)'z' };
        Assert.Throws<InvalidOperationException>(() => SesaBuilder.Build(IIndexInput.FromMemory(text), Path.Combine(outDir, "x.sesa"), o));
        Assert.That(Directory.GetFileSystemEntries(outDir), Is.Empty);
    }

    [Test]
    public void ATextLongerThanTheLimit_IsRefusedByTheScanOfEveryInput_BeforeAnythingIsCreated()
    {
        using var dir = new TempDir();
        byte[] fasta = B(">a\nACGTACGTACGT\n");
        string input = dir.File("in.fa");
        File.WriteAllBytes(input, fasta);
        var options = new PackedTextWriterOptions { MaxSymbols = 5 };
        using PackedSource source = ((IndexInputBase)IIndexInput.FromFasta(input)).Open(new IngestContext(dir.Sub("scratch"), true, null));
        NotSupportedException e = Assert.Throws<NotSupportedException>(() => source.Scan(options))!;
        Assert.That(e.Message, Does.Contain("PackedTextWriterOptions.MaxSymbols"));
        using PackedSource memory = ((IndexInputBase)IIndexInput.FromMemory(B("ACGTACGTACGT"))).Open(new IngestContext(dir.Sub("scratch2"), false, null));
        Assert.Throws<NotSupportedException>(() => memory.Scan(options));
    }
}
