using System.Text;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;

namespace SuffixTree.Esa.Tests.Ingest;

/// <summary>
/// Resume (<see cref="SesaBuildOptions.Resume"/>) of a build from FASTA (work package S2.11, test (g)): the build stopped at every hook point and called again gives the container of an uninterrupted build; the record table is part of the stage that wrote it, so a table
/// that is not the table of this input is not kept; what the ingest left on the disk is removed whether the build ends or fails (the state is the builder's, the spool is not).
/// </summary>
[TestFixture]
public sealed class IngestResumeTests
{
    private static readonly byte[] s_fasta = Encoding.UTF8.GetBytes(">one é\r\nACGTACGTACGTAAAACCCC\r\nGGGGTTTTACGT\n>two\n\n" + string.Concat(Enumerable.Repeat("ACGGTCAAGTCCATTG", 90)) + "\n>empty\n>three ✓\nTTGACCA\n");

    private sealed class Case : IDisposable
    {
        private readonly TempDir _dir = new();

        internal Case(byte[] fasta)
        {
            Input = _dir.File("in.fa");
            File.WriteAllBytes(Input, fasta);
            OutDir = _dir.Sub("out");
            Work = _dir.Sub("work");
            Directory.CreateDirectory(OutDir);
            Directory.CreateDirectory(Work);
            Target = Path.Combine(OutDir, "x.sesa");
        }

        internal string Input { get; }

        internal string OutDir { get; }

        internal string Work { get; }

        internal string Target { get; }

        public void Dispose() => _dir.Dispose();
    }

    private static SesaBuildOptions Opts(bool resume, string work, Action<string>? hook = null) => SesaRun.Tiny(3, 2) with { Resume = resume, WorkDirectory = work, MeasureRss = false, Hook = hook };

    private static byte[] Reference(FastaOptions options, byte[]? fasta = null)
    {
        using var c = new Case(fasta ?? s_fasta);
        SesaBuilder.Build(IIndexInput.FromFasta(c.Input, options), c.Target, Opts(false, c.Work));
        return IngestBuild.ReadAll(c.Target);
    }

    private static Action<string> FailAt(string point) => p =>
    {
        if (p == point) throw new InjectedFailureException(p);
    };

    [TestCase(true)]
    [TestCase(false)]
    public void AFastaBuild_StoppedAtEveryHookPoint_AndCalledAgain_GivesTheContainerOfAnUninterruptedBuild(bool table)
    {
        FastaOptions options = new() { RecordTable = table };
        byte[] reference = Reference(options);
        foreach (string point in SesaHooks.All)
        {
            using var c = new Case(s_fasta);
            IIndexInput input = IIndexInput.FromFasta(c.Input, options);
            Assert.Throws<InjectedFailureException>(() => SesaBuilder.Build(input, c.Target, Opts(true, c.Work, FailAt(point))), point);
            // S2.12b: the scratch of the phases and the state of a resumable build are in the work directory now (<name>.tmp.d), where the first build left them for the next call; what must be gone is the ingest (the spool, the table and the lock of the directory)
            Assert.That(Directory.GetFileSystemEntries(c.Work).Select(Path.GetFileName).Where(n => n != "x.sesa.tmp.d"), Is.Empty, $"{point}: the spool and the table of the ingest are gone, as after any failure");
            Assert.That(File.Exists(c.Target), Is.False, point);
            SesaBuildResult r = SesaBuilder.Build(IIndexInput.FromFasta(c.Input, options), c.Target, Opts(true, c.Work));
            Assert.That(IngestBuild.ReadAll(c.Target), Is.EqualTo(reference), $"{point}: the resumed container is the container of an uninterrupted build");
            Assert.That(Directory.GetFileSystemEntries(c.OutDir).Select(Path.GetFileName), Is.EqualTo(new[] { "x.sesa" }), $"{point}: nothing but the target is left");
            Assert.That(Directory.GetFileSystemEntries(c.Work), Is.Empty, point);
            if (point != SesaHooks.Start && point != SesaHooks.Scanned && point != SesaHooks.Created) Assert.That(r.Resume?.Skipped, Does.Contain("packed"), $"{point}: the stage that wrote the text and the table was kept");
        }
    }

    [TestCase(">trees", TestName = "AKeptTable_IsTheTableOfThisInput__NamesOfTheSameTotalLength_SoThatOnlyTheBytesOfTheTableDiffer")]
    [TestCase(">tres", TestName = "AKeptTable_IsTheTableOfThisInput__NamesOfAnotherTotalLength_SoThatTheLayoutDiffers")]
    public void AKeptTable_IsTheTableOfThisInput_AFastaWhoseNamesChanged_IsNotResumedFromTheOldTable(string third)
    {
        byte[] edited = Encoding.UTF8.GetBytes(Encoding.UTF8.GetString(s_fasta).Replace(">one", ">uno", StringComparison.Ordinal).Replace(">three", third, StringComparison.Ordinal));
        Assert.That(IngestBuild.Cleaned(edited, new FastaOptions()), Is.EqualTo(IngestBuild.Cleaned(s_fasta, new FastaOptions())), "the fixture: the same letters, other names");
        byte[] expected = Reference(new FastaOptions(), edited);
        using var c = new Case(s_fasta);
        Assert.Throws<InjectedFailureException>(() => SesaBuilder.Build(IIndexInput.FromFasta(c.Input, new FastaOptions()), c.Target, Opts(true, c.Work, FailAt(SesaHooks.SaBuilt))));
        File.WriteAllBytes(c.Input, edited);
        SesaBuildResult r = SesaBuilder.Build(IIndexInput.FromFasta(c.Input, new FastaOptions()), c.Target, Opts(true, c.Work));
        byte[] got = IngestBuild.ReadAll(c.Target);
        Assert.That(got, Is.EqualTo(expected), "the container has the new names");
        Assert.That(IngestBuild.RecordsOf(got).Select(x => x.NameText).Take(1), Is.EqualTo(new[] { "uno é" }));
        Assert.That(r.Resume?.Skipped ?? [], Does.Not.Contain("sa"), "the stages after the packed text of another table are not trusted either: the table changed the stage that wrote it");
    }

    [Test]
    public void AStateOfAnotherLayout_IsNotKept_TheTableOptionChangesTheLayout()
    {
        byte[] withTable = Reference(new FastaOptions());
        byte[] without = Reference(new FastaOptions { RecordTable = false });
        using var c = new Case(s_fasta);
        Assert.Throws<InjectedFailureException>(() => SesaBuilder.Build(IIndexInput.FromFasta(c.Input, new FastaOptions()), c.Target, Opts(true, c.Work, FailAt(SesaHooks.SaBuilt))));
        SesaBuildResult r = SesaBuilder.Build(IIndexInput.FromFasta(c.Input, new FastaOptions { RecordTable = false }), c.Target, Opts(true, c.Work));
        Assert.That(IngestBuild.ReadAll(c.Target), Is.EqualTo(without));
        Assert.That(r.Resume?.Skipped ?? [], Is.Empty, "a state of the layout with the table is of another layout: it is discarded");

        using var d = new Case(s_fasta);
        Assert.Throws<InjectedFailureException>(() => SesaBuilder.Build(IIndexInput.FromFasta(d.Input, new FastaOptions { RecordTable = false }), d.Target, Opts(true, d.Work, FailAt(SesaHooks.SaBuilt))));
        SesaBuilder.Build(IIndexInput.FromFasta(d.Input, new FastaOptions()), d.Target, Opts(true, d.Work));
        Assert.That(IngestBuild.ReadAll(d.Target), Is.EqualTo(withTable));
    }

    [Test]
    public void AStateOfATextFile_OfTheSameLetters_IsNotTrustedByAFastaBuild_AndTheOtherWayRound()
    {
        byte[] cleaned = IngestBuild.Cleaned(s_fasta, new FastaOptions());
        byte[] withTable = Reference(new FastaOptions());
        using var c = new Case(s_fasta);
        string text = Path.Combine(c.Work, "clean.txt");
        Directory.CreateDirectory(c.Work);
        File.WriteAllBytes(text, cleaned);
        Assert.Throws<InjectedFailureException>(() => SesaBuilder.Build(text, c.Target, SesaRun.Tiny(3, 2) with { Resume = true, MeasureRss = false, Hook = FailAt(SesaHooks.SaBuilt) }));
        SesaBuilder.Build(IIndexInput.FromFasta(c.Input, new FastaOptions()), c.Target, Opts(true, c.Work));
        Assert.That(IngestBuild.ReadAll(c.Target), Is.EqualTo(withTable), "the state of the text build lists other outputs than the layout with a table has");

        using var d = new Case(s_fasta);
        Assert.Throws<InjectedFailureException>(() => SesaBuilder.Build(IIndexInput.FromFasta(d.Input, new FastaOptions()), d.Target, Opts(true, d.Work, FailAt(SesaHooks.SaBuilt))));
        string text2 = Path.Combine(d.OutDir, "..", "clean2.txt");
        File.WriteAllBytes(text2, cleaned);
        SesaBuilder.Build(text2, d.Target, SesaRun.Tiny(3, 2) with { Resume = true, MeasureRss = false });
        byte[] viaText = IngestBuild.ReadAll(d.Target);
        Assert.That(SesaOracle.FromBytes(viaText).VersionMinor, Is.Zero, "a build of the text file never writes a table, whatever state it finds");
        Assert.That(SesaOracle.FromBytes(viaText).Find(14), Is.Null);
    }

    [Test]
    public void AFastaFileThatDoesNotChange_IsScannedAgainByTheResumedBuild_AndTheTableIsRebuiltEveryTime()
    {
        using var c = new Case(s_fasta);
        Assert.Throws<InjectedFailureException>(() => SesaBuilder.Build(IIndexInput.FromFasta(c.Input, new FastaOptions()), c.Target, Opts(true, c.Work, FailAt(SesaHooks.PsiBuilt))));
        var counters = new IoCounters();
        SesaBuildResult r = SesaBuilder.Build(IIndexInput.FromFasta(c.Input, new FastaOptions()), c.Target, Opts(true, c.Work) with { Counters = counters });
        Assert.That(r.Resume?.Skipped, Does.Contain("packed").And.Contain("lcp"), "the stages of the earlier run were kept");
        Assert.That(r.DocMapRecords, Is.EqualTo(4), "and the result reports the table: the four records of the file");
        Assert.That(counters.ScratchLiveBytes, Is.Zero);
    }
}
