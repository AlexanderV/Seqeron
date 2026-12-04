using System.Text;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;

namespace SuffixTree.Esa.Tests.Ingest;

/// <summary>Option validation of the ingest (work package S2.11, test (h)): the defaults, what the factories of <see cref="IIndexInput"/> refuse (option errors are <see cref="ArgumentException"/>), what the builder refuses, and the layout of a container with a record table.</summary>
[TestFixture]
public sealed class IngestOptionsTests
{
    private sealed class ForeignInput : IIndexInput
    {
        public string Description => "an input that nobody made with a factory";
    }

    [Test]
    public void TheDefaults_AreTheOnesOfTheBrief()
    {
        var o = new FastaOptions();
        Assert.That((o.CaseFold, o.NPolicy, o.Records, o.RecordTable), Is.EqualTo((true, FastaNPolicy.Keep, FastaRecords.Concatenate, true)));
        Assert.That(((int)FastaNPolicy.Keep, (int)FastaNPolicy.Reject, (int)FastaRecords.Concatenate, (int)FastaRecords.First), Is.EqualTo((0, 1, 0, 1)));
        Assert.That(o with { CaseFold = false }, Is.Not.EqualTo(o), "a record: value equality");
    }

    [Test]
    public void TheFactories_RefuseWhatIsNotAnInput_WithAnArgumentException()
    {
        Assert.Throws<ArgumentNullException>(() => IIndexInput.FromTextFile(null!));
        Assert.Throws<ArgumentException>(() => IIndexInput.FromTextFile(string.Empty));
        Assert.Throws<ArgumentNullException>(() => IIndexInput.FromFasta(null!));
        Assert.Throws<ArgumentException>(() => IIndexInput.FromFasta(string.Empty, new FastaOptions()));
        Assert.Throws<ArgumentNullException>(() => IIndexInput.FromStream(null!));
        Assert.Throws<ArgumentNullException>(() => IIndexInput.FromStream(null!, new FastaOptions()));
        Assert.Throws<ArgumentNullException>(() => IIndexInput.FromStream(new MemoryStream(), null!));
        using var dir = new TempDir();
        using var writeOnly = new FileStream(dir.File("w.bin"), FileMode.Create, FileAccess.Write);
        Assert.Throws<ArgumentException>(() => IIndexInput.FromStream(writeOnly));
        Assert.Throws<ArgumentException>(() => IIndexInput.FromStream(writeOnly, new FastaOptions()));
    }

    [Test]
    public void AnOptionThatNamesNoMember_IsRefused_ByEveryFactoryThatTakesOptions()
    {
        foreach (FastaOptions bad in new[] { new FastaOptions { NPolicy = (FastaNPolicy)7 }, new FastaOptions { NPolicy = (FastaNPolicy)(-1) }, new FastaOptions { Records = (FastaRecords)2 }, new FastaOptions { Records = (FastaRecords)99 } })
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => IIndexInput.FromFasta("x.fa", bad), bad.ToString());
            Assert.Throws<ArgumentOutOfRangeException>(() => IIndexInput.FromStream(new MemoryStream(), bad), bad.ToString());
            Assert.That(typeof(ArgumentOutOfRangeException).IsSubclassOf(typeof(ArgumentException)), Is.True, "an option error is an ArgumentException");
        }
    }

    [Test]
    public void TheFactories_DoNoIo_AndTheDescriptionsSayWhatTheyAre()
    {
        Assert.That(IIndexInput.FromTextFile("/no/such/dir/x.txt").Description, Does.Contain("text file").And.Contain("/no/such/dir/x.txt"));
        Assert.That(IIndexInput.FromFasta("/no/such/dir/x.fa").Description, Does.Contain("FASTA file").And.Contain("/no/such/dir/x.fa"));
        Assert.That(IIndexInput.FromStream(new MemoryStream(), new FastaOptions()).Description, Does.Contain("stream").And.Contain("FASTA"));
        Assert.That(IIndexInput.FromStream(new MemoryStream()).Description, Does.Contain("stream").And.Contain("plain"));
        Assert.That(IIndexInput.FromMemory(new byte[12]).Description, Does.Contain("12").And.Contain("memory"));
    }

    [Test]
    public void TheBuilder_RefusesNull_AnInputThatIsNotOneOfTheFactories_AndAMissingFile()
    {
        using var dir = new TempDir();
        string target = dir.File("x.sesa");
        var hooks = new List<string>();
        SesaBuildOptions o = SesaRun.Tiny(1) with { Hook = hooks.Add };
        Assert.Throws<ArgumentNullException>(() => SesaBuilder.Build((IIndexInput)null!, target, o));
        Assert.Throws<ArgumentNullException>(() => SesaBuilder.Build(IIndexInput.FromMemory(new byte[3]), null!, o));
        Assert.Throws<ArgumentNullException>(() => SesaBuilder.Build(IIndexInput.FromMemory(new byte[3]), target, null!));
        ArgumentException e = Assert.Throws<ArgumentException>(() => SesaBuilder.Build(new ForeignInput(), target, o))!;
        Assert.That(e.Message, Does.Contain("IIndexInput.From"), "the refusal says where inputs come from");
        Assert.Throws<FileNotFoundException>(() => SesaBuilder.Build(IIndexInput.FromFasta(dir.File("missing.fa")), target, o));
        Assert.Throws<FileNotFoundException>(() => SesaBuilder.Build(IIndexInput.FromTextFile(dir.File("missing.txt")), target, o));
        Assert.That(File.Exists(target), Is.False);
        Assert.That(Directory.GetFileSystemEntries(dir.Path), Is.Empty);
    }

    [Test]
    public void TheBuilderOptions_AreRefusedBeforeAnythingStarts_ForTheNewOverloadToo()
    {
        using var dir = new TempDir();
        var hooks = new List<string>();
        Assert.Throws<ArgumentOutOfRangeException>(() => SesaBuilder.Build(IIndexInput.FromMemory(new byte[3]), dir.File("x.sesa"), SesaRun.Tiny(1) with { Threads = 0, Hook = hooks.Add }));
        Assert.Throws<DirectoryNotFoundException>(() => SesaBuilder.Build(IIndexInput.FromMemory(new byte[3]), Path.Combine(dir.Path, "no-such", "x.sesa"), SesaRun.Tiny(1) with { Hook = hooks.Add }));
        Assert.That(hooks, Is.Empty);
    }

    [Test]
    public void ANonExistentWorkDirectory_IsMade_AndTheIngestLeavesNothingInIt()
    {
        using var dir = new TempDir();
        string work = Path.Combine(dir.Path, "a", "b", "work");
        string outDir = dir.Sub("out");
        Directory.CreateDirectory(outDir);
        byte[] fasta = Encoding.ASCII.GetBytes(">a\nACGTACGT\n>b\nTTGG\n");
        SesaBuilder.Build(IIndexInput.FromStream(new MemoryStream(fasta), new FastaOptions()), Path.Combine(outDir, "x.sesa"), SesaRun.Tiny(1) with { WorkDirectory = work });
        Assert.That(Directory.Exists(work), Is.True, "the work directory was made");
        Assert.That(Directory.GetFileSystemEntries(work), Is.Empty, "and holds nothing after the build");
    }

    [Test]
    public void TheTableOfAFastaFile_GoesNextToTheTarget_WhenNoWorkDirectoryIsNamed_AndIsGoneAfterTheBuild()
    {
        using var dir = new TempDir();
        string input = dir.File("in.fa");
        File.WriteAllBytes(input, Encoding.ASCII.GetBytes(">a\nACGTACGT\n>b\nTTGG\n"));
        string outDir = dir.Sub("out");
        Directory.CreateDirectory(outDir);
        var seen = new List<string[]>();
        SesaBuildOptions o = SesaRun.Tiny(1) with { Hook = p => { if (p == SesaHooks.Scanned) seen.Add(Directory.GetFileSystemEntries(outDir, "*", SearchOption.AllDirectories)); } };
        SesaBuilder.Build(IIndexInput.FromFasta(input), Path.Combine(outDir, "x.sesa"), o);
        Assert.That(seen.Single().Any(f => f.Contains("docmap", StringComparison.Ordinal)), Is.True, "the scratch of the record table is in the directory of the target while the build runs");
        Assert.That(Directory.GetFileSystemEntries(outDir).Select(Path.GetFileName), Is.EqualTo(new[] { "x.sesa" }));
    }

    // ------------------------------------------------------------------------------------------------ the layout of a container with a record table

    [Test]
    public void ThePlan_WithoutATable_IsThePlanOfToday_FieldForField()
    {
        PackedTextInfo info = TextOracle.Info(new byte[] { 0, 1, 2, 0, 3, 0, 4, 0, 1, 2, 0 }, 3, 5);
        foreach (bool psi in new[] { true, false })
        {
            SesaPlan a = SesaLayout.Plan(info, psi), b = SesaLayout.Plan(info, psi, false, 0);
            Assert.That(b, Is.EqualTo(a));
            Assert.That((a.DocMapOffset, a.DocMapLength), Is.EqualTo((0L, 0L)));
        }
    }

    [Test]
    public void ThePlan_WithATable_PlacesItBehindCounts_AndBeforeSa_AndMovesWhatFollows()
    {
        PackedTextInfo info = TextOracle.Info(new byte[] { 0, 1, 2, 0, 3, 0, 4, 0, 1, 2, 0 }, 3, 5);
        SesaPlan plain = SesaLayout.Plan(info, true);
        foreach (long length in new[] { 1L, 20L, 81L, 4096L, 1_500_000L })
        {
            SesaPlan p = SesaLayout.Plan(info, true, false, length);
            Assert.That(p.DocMapLength, Is.EqualTo(length));
            Assert.That(p.DocMapOffset, Is.EqualTo(SesaFormat.AlignedOffset(plain.CountsOffset + plain.CountsLength, length)), $"{length}: behind COUNTS, at the alignment of its length");
            Assert.That(p.SaOffset, Is.EqualTo(SesaFormat.AlignedOffset(p.DocMapOffset + length, p.SaLength)), $"{length}: SA behind the table");
            Assert.That((p.TextOffset, p.AlphabetOffset, p.CountsOffset), Is.EqualTo((plain.TextOffset, plain.AlphabetOffset, plain.CountsOffset)), $"{length}: what comes before does not move");
            Assert.That(p.ReservedLength, Is.GreaterThan(plain.ReservedLength), $"{length}: the container is longer");
            Assert.That((p.SaLength, p.ChildLength, p.PsiLength, p.BuildInfoCapacity), Is.EqualTo((plain.SaLength, plain.ChildLength, plain.PsiLength, plain.BuildInfoCapacity)));
            Assert.That(p.LcpOffset % 64, Is.Zero);
        }
    }

    [Test]
    public void ThePlan_RefusesANegativeLengthOfTheTable()
    {
        PackedTextInfo info = TextOracle.Info(new byte[] { 0, 1, 2, 0, 3, 0, 4, 0, 1, 2, 0 }, 3, 5);
        Assert.Throws<ArgumentOutOfRangeException>(() => SesaLayout.Plan(info, true, false, -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => SesaLayout.Plan(info, false, true, long.MinValue));
    }
}
