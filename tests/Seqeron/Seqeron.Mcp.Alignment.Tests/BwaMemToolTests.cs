using Seqeron.Genomics.Alignment;
using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>R25c (F2370-F2389), R26c (F2480-F2499): <c>bwa_mem</c> delegates to <see cref="BwaMemIndex"/> (compared with the real <c>bwa mem</c> 0.7.17 in the Genomics tests).</summary>
[TestFixture]
public class BwaMemToolTests
{
    private static readonly string Genome = MakeGenome(3000, 11);

    private static string MakeGenome(int n, int seed)
    {
        var random = new Random(seed);
        return new string(Enumerable.Range(0, n).Select(_ => "ACGT"[random.Next(4)]).ToArray());
    }

    private static string ReverseComplement(string s) => new(s.Reverse().Select(c => "TGCA"["ACGT".IndexOf(c)]).ToArray());

    [Test]
    public void SingleEnd_ReturnsTheLibraryRecords()
    {
        string read = string.Concat(Genome.AsSpan(100, 40), Genome.AsSpan(141, 40));   // 1-base deletion
        var result = AlignmentTools.BwaMem(new[] { "g" }, new[] { Genome }, new[] { read });
        var expected = new BwaMemIndex(new[] { "g" }, new[] { Genome }).AlignSingleEnd(new[] { new BwaMemRead("read1", read) })[0];

        Assert.Multiple(() =>
        {
            Assert.That(result.Header, Is.EqualTo(new[] { "@SQ\tSN:g\tLN:3000", "@PG\tID:bwa\tPN:bwa\tVN:0.7.17-r1188" }));
            Assert.That(result.InsertSizes, Is.Null);
            Assert.That(result.Records.Select(r => r.Sam), Is.EqualTo(expected.Select(r => r.ToSamLine())));
            Assert.That((result.Records[0].Position, result.Records[0].Cigar, result.Records[0].EditDistance), Is.EqualTo((101L, "40M1D40M", 1)));
        });
    }

    [Test]
    public void PairedEnd_FlagsMatesAndInsertSizes()
    {
        var first = new List<string>();
        var second = new List<string>();
        for (int i = 0; i < 20; i++)
        {
            string fragment = Genome.Substring(50 + i * 100, 300);
            first.Add(fragment[..80]);
            second.Add(ReverseComplement(fragment[^80..]));
        }

        var result = AlignmentTools.BwaMem(new[] { "g" }, new[] { Genome }, first.ToArray(), second.ToArray(), matchScore: 2, readGroupLine: "@RG\\tID:x");

        Assert.Multiple(() =>
        {
            Assert.That(result.Records.Select(r => r.Flag).Distinct(), Is.EquivalentTo(new[] { 99, 147 }));
            Assert.That((result.Records[0].Mate, result.Records[0].TemplateLength, result.Records[0].AlignmentScore), Is.EqualTo((1, 300L, 160)));
            Assert.That(result.InsertSizes!.Single(s => !s.Failed).Mean, Is.EqualTo(299.0));   // mem_infer_dir: distance between the two 5' ends = fragment - 1
            Assert.That(result.Records[0].Sam, Does.Contain("\tRG:Z:x"));
        });
    }

    [Test]
    public void AltContig_SmartPairing_AndHeaderOptions_AreThoseOfTheLibrary()
    {
        // The ALT contig copies chr 500..899 with one substitution at contig position 201 (chr 701): a read over it maps to both, the ALT hit is better and the primary record carries pa.
        char substituted = Genome[700] == 'A' ? 'C' : 'A';
        string alt = string.Concat(Genome.AsSpan(500, 200), substituted.ToString(), Genome.AsSpan(701, 199));
        string read = alt.Substring(150, 100);
        var names = new[] { "g", "g_alt" };
        var sequences = new[] { Genome, alt };
        var result = AlignmentTools.BwaMem(names, sequences, new[] { read }, altContigs: new[] { "g_alt" }, referenceCommentTag: true, referenceComments: new[] { "main", "an alt" },
            headerLines: new[] { "@CO\\thello" });
        var fromAltFile = AlignmentTools.BwaMem(names, sequences, new[] { read }, altFile: "g_alt\t0\tg\n");
        var ignored = AlignmentTools.BwaMem(names, sequences, new[] { read }, altContigs: new[] { "g_alt" }, ignoreAlt: true);
        var smart = AlignmentTools.BwaMem(new[] { "g" }, new[] { Genome },
            new[] { Genome.Substring(100, 80), ReverseComplement(Genome.Substring(300, 80)), Genome.Substring(1000, 80) }, readNames: new[] { "p", "p", "s" }, smartPairing: true);

        Assert.Multiple(() =>
        {
            Assert.That(result.Header, Is.EqualTo(new[] { "@SQ\tSN:g\tLN:3000", "@SQ\tSN:g_alt\tLN:400\tAH:*", "@CO\thello", "@PG\tID:bwa\tPN:bwa\tVN:0.7.17-r1188" }));
            var primary = result.Records[0];
            Assert.That((primary.ReferenceName, primary.Position, primary.Flag), Is.EqualTo(("g", 651L, 0)));
            Assert.That(primary.Sam, Does.Contain("\tpa:f:0.950\t").And.EndsWith("\tXR:Z:main"));
            Assert.That((result.Records[1].ReferenceName, result.Records[1].Flag, result.Records[1].Cigar), Is.EqualTo(("g_alt", 0x800, "100M")));
            Assert.That(fromAltFile.Records.Select(r => r.Sam), Is.EqualTo(result.Records.Select(r => r.Sam[..r.Sam.IndexOf("\tXR:", StringComparison.Ordinal)])));
            Assert.That(ignored.Records.Select(r => r.ReferenceName), Is.EqualTo(new[] { "g_alt" }));
            Assert.That(smart.Records.Select(r => (r.ReadIndex, r.Mate, r.Flag)), Is.EqualTo(new[] { (0, 1, 97), (1, 2, 145), (2, 0, 0) }));
            Assert.That(smart.InsertSizes!.All(s => s.Failed), Is.True);
        });
    }

    private const string BwaPac = "G+SjUsY/GShyTSAC";
    private const string BwaBwt = "BwAAAAAAAAAVAAAAAAAAACoAAAAAAAAAPwAAAAAAAABUAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAXfXy9PCbrqK3SiksRtTAc3QhUK4AAAB4FQAAAAAAAAAVAAAAAAAAABUAAAAAAAAAFQAAAAAAAAA=";
    private const string BwaSa = "BwAAAAAAAAAVAAAAAAAAACoAAAAAAAAAPwAAAAAAAABUAAAAAAAAACAAAAAAAAAAVAAAAAAAAAAZAAAAAAAAAFMAAAAAAAAA";

    [Test]
    public void IndexPrefix_ReadsTheFilesOfBwaIndex()
    {
        // `bwa index` (0.7.17) of ">r first\nACGTTGCAGGATCCAGTACGATTTACGCAGGACTAGCATCAG\n"
        var files = new Dictionary<string, string>
        {
            ["amb"] = "42 1 0\n",
            ["ann"] = "42 1 11\n0 r first\n0 42 0\n",
        };
        string directory = Directory.CreateTempSubdirectory("bwa-mcp-").FullName;
        try
        {
            string prefix = Path.Combine(directory, "ref.fa");
            foreach (var (ext, text) in files) File.WriteAllText($"{prefix}.{ext}", text);
            File.WriteAllBytes(prefix + ".pac", Convert.FromBase64String(BwaPac));
            File.WriteAllBytes(prefix + ".bwt", Convert.FromBase64String(BwaBwt));
            File.WriteAllBytes(prefix + ".sa", Convert.FromBase64String(BwaSa));
            var result = AlignmentTools.BwaMem(Array.Empty<string>(), Array.Empty<string>(), new[] { "ACGTTGCAGGATCCAGTACGATTTACGCAGG" }, indexPrefix: prefix, referenceCommentTag: true);

            Assert.Multiple(() =>
            {
                Assert.That(result.Header, Is.EqualTo(new[] { "@SQ\tSN:r\tLN:42", "@PG\tID:bwa\tPN:bwa\tVN:0.7.17-r1188" }));
                Assert.That(result.Records.Single().Sam, Is.EqualTo("read1\t0\tr\t1\t60\t31M\t*\t0\t0\tACGTTGCAGGATCCAGTACGATTTACGCAGG\t*\tNM:i:0\tMD:Z:31\tAS:i:31\tXS:i:0\tXR:Z:first"));
                Assert.Throws<ArgumentException>(() => AlignmentTools.BwaMem(new[] { "g" }, new[] { Genome }, new[] { "ACGT" }, indexPrefix: prefix));
                Assert.Throws<ArgumentException>(() => AlignmentTools.BwaMem(new[] { "g" }, new[] { Genome }, new[] { "ACGT" }, smartPairing: true));
            });
        }
        finally
        {
            Directory.Delete(directory, recursive: true);
        }
    }

    [Test]
    public void InvalidInput_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => AlignmentTools.BwaMem(new[] { "g" }, new[] { Genome }, new[] { "ACGT" }, new[] { "ACGT", "ACGT" }));
            Assert.Throws<ArgumentException>(() => AlignmentTools.BwaMem(new[] { "g" }, new[] { Genome }, new[] { "" }));
            Assert.Throws<ArgumentException>(() => AlignmentTools.BwaMem(new[] { "g" }, new[] { Genome }, new[] { "ACGT" }, readType: "illumina"));
        });
    }
}
