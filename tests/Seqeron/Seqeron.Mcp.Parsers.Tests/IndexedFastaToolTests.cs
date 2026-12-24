using NUnit.Framework;
using Seqeron.Mcp.Parsers.Tools;
using Seqeron.Mcp.Workspace;

namespace Seqeron.Mcp.Parsers.Tests;

/// <summary>
/// IO-FAIDX-001 MCP tools fasta_build_index and fasta_fetch_region (research-grade, alpha, not for clinical or
/// diagnostic use). Expected .fai text and sequences: samtools 1.19.2 (htslib 1.19) <c>faidx</c> / <c>fqidx</c> run on
/// the same bytes; expected SHA-256 values: coreutils <c>sha256sum</c>.
/// </summary>
[TestFixture]
public class IndexedFastaToolTests
{
    internal const string Fasta = ">chr1 test chromosome\nACGTACGTAC\nGGGGCCCCAA\nTTTT\n>chr2\nacgtNNRY\n";
    internal const string SamtoolsFai = "chr1\t24\t22\t10\t11\nchr2\t8\t55\t8\t9\n";
    private const string FastaSha256 = "7e065db78d20973a29eaf659aae41c21d43253c1ec305fb8ef66114d74b46885";
    private const string FaiSha256 = "eb68b42670966108c1433752b8878c629014ab65d7d654c3bbda25dd0bca4d29";

    private DirectoryInfo _directory = null!;
    private WorkspaceContext _workspace = null!;

    [SetUp]
    public void SetUp()
    {
        _directory = Directory.CreateTempSubdirectory("faidx-mcp-");
        _workspace = new WorkspaceContext(WorkspaceRoot.Open(_directory.FullName), "Seqeron.Mcp.Parsers", "1.0.0");
        File.WriteAllText(Path.Combine(_directory.FullName, "ref.fa"), Fasta);
    }

    [TearDown]
    public void TearDown() => _directory.Delete(recursive: true);

    private string ReadFile(string handle) => File.ReadAllText(Path.Combine(_directory.FullName, handle));

    private void WriteFile(string handle, string text) => File.WriteAllText(Path.Combine(_directory.FullName, handle), text);

    [Test]
    public void FastaBuildIndex_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => ParsersTools.FastaBuildIndex(_workspace, ""));
        Assert.Throws<ArgumentNullException>(() => ParsersTools.FastaBuildIndex(_workspace, null!));
        Assert.Throws<ArgumentException>(() => ParsersTools.FastaBuildIndex(_workspace, "ref.fa", maxEntries: -1));
        Assert.Throws<ArgumentException>(() => ParsersTools.FastaBuildIndex(_workspace, "ref.fa", maxEntries: 10_001));
        Assert.Throws<ArgumentException>(() => ParsersTools.FastaBuildIndex(_workspace, "ref.fa", faiHandle: "ref.idx"));
        Assert.Throws<WorkspaceException>(() => ParsersTools.FastaBuildIndex(_workspace, "../ref.fa"));
        Assert.Throws<WorkspaceException>(() => ParsersTools.FastaBuildIndex(_workspace, "missing.fa"));
        Assert.That(File.Exists(Path.Combine(_directory.FullName, "ref.fa.fai")), Is.False);
    }

    [Test]
    public void FastaBuildIndex_Binding_WritesTheSamtoolsFai()
    {
        FastaIndexResult result = ParsersTools.FastaBuildIndex(_workspace, "ref.fa");

        Assert.Multiple(() =>
        {
            Assert.That(ReadFile("ref.fa.fai"), Is.EqualTo(SamtoolsFai));
            Assert.That(result.Fasta, Is.EqualTo(new FileHandle("ref.fa", 64, FastaSha256)));
            Assert.That(result.Fai, Is.EqualTo(new FileHandle("ref.fa.fai", SamtoolsFai.Length, FaiSha256)));
            Assert.That(result.Format, Is.EqualTo("fasta"));
            Assert.That(result.SequenceCount, Is.EqualTo(2));
            Assert.That(result.TotalLength, Is.EqualTo(32));
            Assert.That(result.Entries.Select(e => (e.Name, e.Length, e.Offset, e.LineBases, e.LineWidth, e.QualOffset)),
                Is.EqualTo(new[] { ("chr1", 24L, 22L, 10, 11, (long?)null), ("chr2", 8L, 55L, 8, 9, null) }));
            Assert.That(result.EntriesTruncated, Is.False);
        });

        ProvenanceRecord record = _workspace.Provenance.Read().Single();
        Assert.Multiple(() =>
        {
            Assert.That(record.Tool, Is.EqualTo("fasta_build_index"));
            Assert.That(record.Status, Is.EqualTo("ok"));
        });
    }

    [Test]
    public void FastaBuildIndex_ListsAtMostMaxEntries_AndReportsFastq()
    {
        WriteFile("r.fq", "@r1\nACGT\n+\nIIII\n");

        FastaIndexResult result = ParsersTools.FastaBuildIndex(_workspace, "r.fq", "idx/r.fq.fai", maxEntries: 0);

        Assert.Multiple(() =>
        {
            Assert.That(ReadFile("idx/r.fq.fai"), Is.EqualTo("r1\t4\t4\t4\t5\t11\n")); // samtools fqidx
            Assert.That(result.Format, Is.EqualTo("fastq"));
            Assert.That(result.SequenceCount, Is.EqualTo(1));
            Assert.That(result.Entries, Is.Empty);
            Assert.That(result.EntriesTruncated, Is.True);
        });
    }

    [Test]
    public void FastaBuildIndex_DoesNotReplaceFilesUnlessAsked_AndNeverTheFasta()
    {
        WriteFile("ref.fa.fai", "old");
        Assert.Throws<WorkspaceException>(() => ParsersTools.FastaBuildIndex(_workspace, "ref.fa"));
        Assert.That(ReadFile("ref.fa.fai"), Is.EqualTo("old"));

        ParsersTools.FastaBuildIndex(_workspace, "ref.fa", overwrite: true);
        Assert.That(ReadFile("ref.fa.fai"), Is.EqualTo(SamtoolsFai));

        WriteFile("copy.fai", Fasta);
        Assert.Throws<ArgumentException>(() => ParsersTools.FastaBuildIndex(_workspace, "ref.fa", "copy.fai", overwrite: true));
        Assert.That(ReadFile("copy.fai"), Is.EqualTo(Fasta));
    }

    [Test]
    public void FastaFetchRegion_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => ParsersTools.FastaFetchRegion(_workspace, "", "chr1"));
        Assert.Throws<ArgumentException>(() => ParsersTools.FastaFetchRegion(_workspace, "ref.fa", ""));
        Assert.Throws<ArgumentException>(() => ParsersTools.FastaFetchRegion(_workspace, "ref.fa", "chr1", maxBases: 0));
        Assert.Throws<ArgumentException>(() => ParsersTools.FastaFetchRegion(_workspace, "ref.fa", "chr1", maxBases: 1_048_577));
        Assert.That(Assert.Throws<ArgumentException>(() => ParsersTools.FastaFetchRegion(_workspace, "ref.fa", "chr9"))!.Message,
            Does.Contain("chr9"));
        Assert.Throws<WorkspaceException>(() => ParsersTools.FastaFetchRegion(_workspace, "ref.fa", "chr1", faiHandle: "no.fai"));
        Assert.That(_workspace.Provenance.Read().Select(r => r.Status), Is.All.EqualTo("failed"));
    }

    // samtools faidx ref.fa <region> (and -i for the reverse complement)
    [TestCase("chr1:8-13", false, "TACGGG")]
    [TestCase("chr1", false, "ACGTACGTACGGGGCCCCAATTTT")]
    [TestCase("chr1:20-100", false, "ATTTT")]
    [TestCase("chr1:100-200", false, "")]
    [TestCase("chr2", true, "RYNNacgt")]
    public void FastaFetchRegion_Binding_MatchesSamtools(string region, bool reverseComplement, string expected)
    {
        FastaRegionResult result = ParsersTools.FastaFetchRegion(_workspace, "ref.fa", region, reverseComplement);

        Assert.That(result, Is.EqualTo(new FastaRegionResult(region, expected, expected.Length, false, reverseComplement, null)));
        Assert.That(File.Exists(Path.Combine(_directory.FullName, "ref.fa.fai")), Is.False, "a fetch writes no index");
    }

    [Test]
    public void FastaFetchRegion_UsesThePresentIndex_AndCapsTheReturnedBases()
    {
        ParsersTools.FastaBuildIndex(_workspace, "ref.fa");

        FastaRegionResult result = ParsersTools.FastaFetchRegion(_workspace, "ref.fa", "chr1", maxBases: 12);

        Assert.That(result, Is.EqualTo(new FastaRegionResult("chr1", "ACGTACGTACGG", 24, true, false, "ref.fa.fai")));
        Assert.That(_workspace.Provenance.Read()[^1].Inputs.Select(h => h.Path), Is.EqualTo(new[] { "ref.fa", "ref.fa.fai" }));
    }

    [Test]
    public void FastaFetchRegion_IndexThatDoesNotFitTheFile_IsAnInputError()
    {
        WriteFile("bad.fai", "chr1\t2000\t22\t10\t11\n");

        Assert.Throws<ArgumentException>(() => ParsersTools.FastaFetchRegion(_workspace, "ref.fa", "chr1", faiHandle: "bad.fai"));
    }

    // ref.fa as two BGZF blocks (30 bytes + the rest) plus the EOF block; .gzi and .fai as samtools faidx 1.19.2 wrote them.
    private const string BgzfFasta =
        "H4sIBAAAAAAA/wYAQkMCADUAs0vOKDJUKEktLlEAsvJz84vzc1O5HJ3dQ0AYAFLKQ84eAAAAH4sIBAAAAAAA/wYAQkMCADgAc3TmcgcCZyBwdOQKAQIu" +
        "u+SMIiOuxOT0Ej+/oEguAP2Vy3ciAAAAH4sIBAAAAAAA/wYAQkMCABsAAwAAAAAAAAAAAA==";

    private static readonly byte[] SamtoolsGzi = [1, 0, 0, 0, 0, 0, 0, 0, 54, 0, 0, 0, 0, 0, 0, 0, 30, 0, 0, 0, 0, 0, 0, 0];

    private void WriteBytes(string handle, byte[] bytes) => File.WriteAllBytes(Path.Combine(_directory.FullName, handle), bytes);

    [Test]
    public void FastaBuildIndex_Bgzf_WritesTheSamtoolsFaiAndGzi()
    {
        WriteBytes("ref.fa.gz", Convert.FromBase64String(BgzfFasta));

        FastaIndexResult result = ParsersTools.FastaBuildIndex(_workspace, "ref.fa.gz");

        Assert.Multiple(() =>
        {
            Assert.That(ReadFile("ref.fa.gz.fai"), Is.EqualTo(SamtoolsFai));
            Assert.That(File.ReadAllBytes(Path.Combine(_directory.FullName, "ref.fa.gz.gzi")), Is.EqualTo(SamtoolsGzi));
            Assert.That(result.Gzi?.Path, Is.EqualTo("ref.fa.gz.gzi"));
            Assert.That(_workspace.Provenance.Read()[^1].Outputs.Select(h => h.Path),
                Is.EqualTo(new[] { "ref.fa.gz.fai", "ref.fa.gz.gzi" }));
        });
    }

    [Test]
    public void FastaFetchRegion_Bgzf_EqualsSamtools_WithAndWithoutIndexFiles()
    {
        WriteBytes("ref.fa.gz", Convert.FromBase64String(BgzfFasta));

        FastaRegionResult inMemory = ParsersTools.FastaFetchRegion(_workspace, "ref.fa.gz", "chr1:8-13");
        ParsersTools.FastaBuildIndex(_workspace, "ref.fa.gz");
        FastaRegionResult indexed = ParsersTools.FastaFetchRegion(_workspace, "ref.fa.gz", "chr2");

        Assert.Multiple(() =>
        {
            Assert.That(inMemory, Is.EqualTo(new FastaRegionResult("chr1:8-13", "TACGGG", 6, false, false, null)));
            Assert.That(indexed, Is.EqualTo(new FastaRegionResult("chr2", "acgtNNRY", 8, false, false, "ref.fa.gz.fai", "ref.fa.gz.gzi")));
            Assert.That(_workspace.Provenance.Read()[^1].Inputs.Select(h => h.Path),
                Is.EqualTo(new[] { "ref.fa.gz", "ref.fa.gz.fai", "ref.fa.gz.gzi" }));
        });
    }

    [Test]
    public void PlainGzip_IsRefusedWithAHint()
    {
        using (var file = File.Create(Path.Combine(_directory.FullName, "plain.fa.gz")))
        using (var gzip = new System.IO.Compression.GZipStream(file, System.IO.Compression.CompressionMode.Compress))
            gzip.Write(System.Text.Encoding.ASCII.GetBytes(Fasta));

        var build = Assert.Throws<ArgumentException>(() => ParsersTools.FastaBuildIndex(_workspace, "plain.fa.gz"));
        var fetch = Assert.Throws<ArgumentException>(() => ParsersTools.FastaFetchRegion(_workspace, "plain.fa.gz", "chr1"));

        Assert.Multiple(() =>
        {
            Assert.That(build!.Message, Does.Contain("bgzip"));
            Assert.That(fetch!.Message, Does.Contain("bgzip"));
            Assert.That(File.Exists(Path.Combine(_directory.FullName, "plain.fa.gz.fai")), Is.False);
        });
    }

}
