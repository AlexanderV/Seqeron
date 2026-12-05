using SuffixTree.Esa.External;

namespace SuffixTree.Esa.Tests.External;

/// <summary>
/// Work package S2.7, first commit (item of the verification of S2.6): every refusal of a text that is too long for the builder quotes the constant of <see cref="IndexLimits"/> that it enforces, by name, as <c>MaxContainer4 = 4294967292</c> (the form in
/// which the facade, the in-memory guard, the header reader and the Structure level already refuse). Before it the ten stages and the writer said "positions are 32-bit, the limit is N": the number, not the name, so a message and the table of the README could
/// disagree. Each site is called with a text one symbol above the limit (a sparse file, nothing is allocated or read) and its message is read; the limit itself passes the guard (the stage goes on and fails at a later check, never at the guard).
/// </summary>
[TestFixture]
public class BuilderRefusalNamesTests
{
    private const long Over = IndexLimits.MaxContainer4 + 1;

    private static string Quoted => $"MaxContainer4 = {IndexLimits.MaxContainer4}";

    private TempDir _dir = null!;

    [SetUp]
    public void SetUp() => _dir = new TempDir();

    [TearDown]
    public void TearDown() => _dir.Dispose();

    private sealed class NoSink : ISaSliceSink
    {
        public ISaSliceWriter CreateWriter() => throw new InvalidOperationException("the stage went on after the entry checks");
    }

    private MappedTextReader SparseText(long n, string name)
    {
        string path = _dir.File(name);
        using (var f = new FileStream(path, FileMode.Create)) f.SetLength(PackedTextFormat.TotalBytes(n, 1));
        return MappedTextReader.Open(path, n, 1);
    }

    private static void AssertRefusal(Action call, string site, long n)
    {
        NotSupportedException e = Assert.Throws<NotSupportedException>(() => call(), site)!;
        Assert.That(e.Message, Does.Contain($"{n} symbols").And.Contain(Quoted), $"{site}: the refusal names the constant of the table and the length it refused");
        Assert.That(e.Message, Does.Not.Contain("the limit is"), $"{site}: the old form (a number without a name)");
    }

    [Test]
    public void ThePackedTextWriter_RefusesAnInputAboveItsLimit_NamingTheTableWhenTheLimitIsTheTables_AndTheOptionWhenItIsNot()
    {
        string txt = _dir.File("in.txt");
        File.WriteAllBytes(txt, new byte[101]);
        // an option below the table's limit: the message names the option and its value (the writer's own limit, which a caller lowers)
        NotSupportedException e = Assert.Throws<NotSupportedException>(() => PackedTextWriter.Scan(txt, new PackedTextWriterOptions { MaxSymbols = 100 }))!;
        Assert.That(e.Message, Does.Contain("101 symbols").And.Contain("PackedTextWriterOptions.MaxSymbols = 100"));
        // the default limit is the table's: the same refusal of a sparse input one byte above it (the length is read, the content never) quotes the table
        Assert.That(new PackedTextWriterOptions().MaxSymbols, Is.EqualTo(IndexLimits.MaxContainer4));
        string sparse = _dir.File("sparse.txt");
        using (var f = new FileStream(sparse, FileMode.Create)) f.SetLength(Over);
        AssertRefusal(() => PackedTextWriter.Scan(sparse), "PackedTextWriter.Scan", Over);
        AssertRefusal(() => PackedTextWriter.WriteFile(sparse, _dir.File("p.pk")), "PackedTextWriter.WriteFile", Over);
        Assert.That(Directory.GetFiles(_dir.Path).Select(Path.GetFileName), Does.Not.Contain("p.pk"), "refused before anything is written");
    }

    [Test]
    public void TheStagesOfTheBuilder_RefuseATextAboveTheTable_ByTheNameOfTheConstant()
    {
        string scratch = _dir.File("scratch-blocker");
        File.WriteAllText(scratch, "x"); // a stage that goes on past its entry check fails at its scratch directory: only the refusal at the entry gives a NotSupportedException
        DifferenceCover cover = DifferenceCover.Create(7);
        SaCase small = SaCase.Of("banana");
        using RankTable ranks = RankTable.Open(SaInputs.WriteRankFile(_dir, small, cover), cover, small.N);
        using MappedTextReader text = SparseText(Over, "over.pk");

        AssertRefusal(() => ExternalDcs.BuildRankFile(text, cover, _dir.File("r.bin"), SaTiny.Dcs(scratch, 1)), "PH1 ExternalDcs.BuildRankFile", Over);
        AssertRefusal(() => BucketSorter.Run(text, SaTiny.Sort(scratch, 1), new NoSink(), ranks), "PH3 BucketSorter.Run", Over);
        AssertRefusal(() => SaBuilder.Build(text, _dir.File("o.sa"), SaTiny.Build(scratch, 1)), "SaBuilder.Build", Over);
        AssertRefusal(() => _ = new LcpGeometry(Over, 8_000_000), "LcpGeometry", Over);
        AssertRefusal(() => LcpChildBuilder.Build(_dir.File("missing.sa"), text, new LcpChildOutputs(_dir.File("a"), _dir.File("b"), _dir.File("c")), new LcpChildOptions { ScratchDir = scratch }), "PH4 LcpChildBuilder.Build", Over);
        AssertRefusal(() => BwtPass.Build(_dir.File("sa.bin"), 0, text, 4, _dir.File("x.bwt")), "PH6 BwtPass.Build", Over);
        using MappedOutputFile psiFile = MappedOutputFile.Create(_dir.File("psi.bin"), 64, new MappedFileOptions { Reservation = ReservationMode.Sparse });
        AssertRefusal(() => PsiStream.Build(_dir.File("x.bwt"), Over, 0, [Over], psiFile, 0), "PH6 PsiStream.Build", Over);
        using MappedOutputFile child = MappedOutputFile.Create(_dir.File("child.bin"), 16);
        AssertRefusal(() => ChildScan.Create(Over, child, 0, new ChildBuildOptions { ScratchDir = _dir.Path, BlockEntries = 2, WindowBytes = 16, WindowSlots = 2, SpillFlushBytes = 64, Codec = ChildCodec.Packed }), "PH5 ChildScan.Create", Over);
        using MappedOutputFile section = MappedOutputFile.Create(_dir.File("section.bin"), 4096);
        Func<LcpPlacementRequest, LcpPlacement> place = _ => throw new InvalidOperationException("the stage must refuse before it asks for the LCP");
        AssertRefusal(() => SectionLcpChildBuilder.Build(_dir.File("missing.sa"), 0, text, section, 128, place, LcpChildRun.Options(_dir.Sub("t"), LcpChildRun.TinyTuning(1))), "SectionLcpChildBuilder.Build", Over);
    }

    [Test]
    public void TheDistributionPasses_RefuseATextAboveTheTable_ByTheNameOfTheConstant_AndTheTextAtTheLimitPassesTheGuard()
    {
        FileBits.WriteUInts(_dir.File("sa.bin"), [0u]);
        DistOptions Opt() => new() { ScratchDir = _dir.Sub("dscratch"), ChunkEntries = 4, IoBufferBytes = 8, ReadBytes = 8, WindowBytes = 8, Arena = ArenaOptions.Guarded(0xCD) };
        foreach (long n in new[] { Over, Over + 1, 4_294_967_294L })
        {
            AssertRefusal(() => Dist.BuildIsa(_dir.File("sa.bin"), n, _dir.File("isa.bin"), Opt()), "Dist.BuildIsa", n);
            AssertRefusal(() => Dist.BuildPhi(_dir.File("sa.bin"), n, _dir.File("phi.bin"), Opt()), "Dist.BuildPhi", n);
        }
        // the limit itself passes the guard: the pass goes on and fails at the file that is shorter than n + 1 entries, never with the refusal of the guard
        Assert.That(() => Dist.BuildIsa(_dir.File("sa.bin"), IndexLimits.MaxContainer4, _dir.File("isa.bin"), Opt()), Throws.Exception.Not.TypeOf<NotSupportedException>().Or.Matches<NotSupportedException>(e => !e.Message.Contains(Quoted)));
        Assert.That(() => Dist.BuildPhi(_dir.File("sa.bin"), IndexLimits.MaxContainer4, _dir.File("phi.bin"), Opt()), Throws.Exception.Not.TypeOf<NotSupportedException>().Or.Matches<NotSupportedException>(e => !e.Message.Contains(Quoted)));
    }
}
