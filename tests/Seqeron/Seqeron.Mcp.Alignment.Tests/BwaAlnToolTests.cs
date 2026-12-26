using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary><c>bwa_index</c>, <c>bwa_aln</c> and the file inputs of <c>bwa_mem</c> / <c>bwa_bwasw</c>; expected lines are those of bwa 0.7.17-r1188.</summary>
[TestFixture]
public sealed class BwaAlnToolTests
{
    private const string Reference = "ACGTACGGTCAGTTCAGGATCCATGACGATGACCAGTAGGACCAGTTAACGGATGCATGCCCGGGTTTAAACGATCGATCGTAGCTAGCTAGG";
    private const string Read = "ACGGTCAGTTCAGGATCCATGACGATGACCAGTAGGA";
    private static readonly string Quality = new('I', Read.Length);
    private static readonly string AlnLine = $"r1\t0\tc1\t5\t37\t37M\t*\t0\t0\t{Read}\t{Quality}\tXT:A:U\tNM:i:0\tX0:i:1\tX1:i:0\tXM:i:0\tXO:i:0\tXG:i:0\tMD:Z:37";

    private string _directory = "";

    [SetUp]
    public void SetUp()
    {
        _directory = Directory.CreateTempSubdirectory("bwa-mcp-").FullName;
        File.WriteAllText(P("r.fa"), $">c1 some comment\n{Reference}\n");
        File.WriteAllText(P("q.fq"), $"@r1\n{Read}\n+\n{Quality}\n");
    }

    [TearDown]
    public void TearDown() => Directory.Delete(_directory, true);

    private string P(string name) => Path.Combine(_directory, name);

    [Test]
    public void IndexThenAlnFromFiles_GivesTheRecordsOfBwaSamse()
    {
        var index = AlignmentTools.BwaIndex(P("idx"), P("r.fa"));
        Assert.That(index.Files.Select(File.Exists), Is.All.True);
        Assert.That(File.ReadAllText(P("idx.ann")), Is.EqualTo("93 1 11\n0 c1 some comment\n0 93 0\n"));
        var result = AlignmentTools.BwaAln([], [], indexPrefix: P("idx"), readsFile: P("q.fq"), commandLine: "bwa samse idx q.sai q.fq");
        Assert.That(result.Header, Is.EqualTo(new[] { "@SQ\tSN:c1\tLN:93", "@PG\tID:bwa\tPN:bwa\tVN:0.7.17-r1188\tCL:bwa samse idx q.sai q.fq" }));
        Assert.That(result.Records.Select(r => r.Sam), Is.EqualTo(new[] { AlnLine }));
        Assert.That(result.InsertSizes, Is.Null);
        var inline = AlignmentTools.BwaAln(["c1"], [Reference], [Read], readNames: ["r1"], qualities: [Quality]);
        Assert.That(inline.Records.Single().Sam, Is.EqualTo(AlnLine));
    }

    [Test]
    public void Aln_PairedAndErrors()
    {
        var pair = AlignmentTools.BwaAln(["c1"], [Reference], [Read], reads2: ["CCTAGCTAGCTACGATCGATCGTTTAAACCCGGGCAT"]);
        Assert.That(pair.Records.Select(r => (r.Mate, r.Flag)), Is.EqualTo(new[] { (1, 99), (2, 147) }));
        const string Tags = "XT:A:U\tNM:i:0\tSM:i:37\tAM:i:37\tX0:i:1\tX1:i:0\tXM:i:0\tXO:i:0\tXG:i:0\tMD:Z:37";
        Assert.That(pair.Records.Select(r => r.Sam), Is.EqualTo(new[]
        {
            $"read1\t99\tc1\t5\t60\t37M\t=\t57\t89\t{Read}\t*\t{Tags}",
            $"read1\t147\tc1\t57\t60\t37M\t=\t5\t-89\tATGCCCGGGTTTAAACGATCGATCGTAGCTAGCTAGG\t*\t{Tags}",
        }));
        Assert.That(pair.InsertSizes!.Single().Failed, Is.True);
        Assert.Throws<ArgumentException>(() => AlignmentTools.BwaAln(["c1"], [Reference]));
        Assert.Throws<ArgumentException>(() => AlignmentTools.BwaAln(["c1"], [Reference], [Read], readsFile: P("q.fq")));
        Assert.Throws<ArgumentException>(() => AlignmentTools.BwaAln(["c1"], [Reference], referenceFasta: P("r.fa"), readsFile: P("q.fq")));
    }

    [Test]
    public void MemAndBwaSw_ReadTheSameFilesAsTheInlineArguments()
    {
        var mem = AlignmentTools.BwaMem([], [], referenceFasta: P("r.fa"), readsFile: P("q.fq"));
        var inline = AlignmentTools.BwaMem(["c1"], [Reference], [Read], readNames: ["r1"], qualities: [Quality]);
        Assert.That(mem.Records.Select(r => r.Sam), Is.EqualTo(inline.Records.Select(r => r.Sam)));
        Assert.That(mem.Records.Single().Sam, Is.EqualTo($"r1\t0\tc1\t5\t60\t37M\t*\t0\t0\t{Read}\t{Quality}\tNM:i:0\tMD:Z:37\tAS:i:37\tXS:i:0"));
        Assert.That(mem.Header, Is.EqualTo(new[] { "@SQ\tSN:c1\tLN:93", "@PG\tID:bwa\tPN:bwa\tVN:0.7.17-r1188" }));
        var sw = AlignmentTools.BwaSw([], [], referenceFasta: P("r.fa"), readsFile: P("q.fq"));
        Assert.That(sw.Records.Single().Sam, Is.EqualTo($"r1\t0\tc1\t5\t10\t37M\t*\t0\t0\t{Read}\t{Quality}\tAS:i:37\tXS:i:0\tXF:i:3\tXE:i:1\tNM:i:0"));
        Assert.That(sw.Header, Is.EqualTo(new[] { "@SQ\tSN:c1\tLN:93" }));
    }
}
