// B10 R20d (F1990-F1993, F2010-F2011): fresh rows of the real velveth / velvetg 1.2.10 (apt package velvet 1.2.10+dfsg1-8, CATEGORIES = 2) beside the R19c corpora, run by the same VelvetR19cRunner.
// Oracle: tools/review/oracles/B10/velvet_r20d_real_oracle.py; frozen corpora velvet_r20d_{tworef,latefresh,samfresh,rbroutes,evenk}_real_oracle.jsonl.gz. Every row is a complete velveth + velvetg run: the Sequences
// file (sam: reads, categories and M lines), stats.txt byte for byte, LastGraph and Graph2 by SHA-256, contigs.fa strand-canonical.

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_VelvetR20d_Tests
{
    private static List<JsonElement> Rows(string feature) => OracleData.ReadRows($"velvet_r20d_{feature}_real_oracle.jsonl");

    private static string Describe(string feature) =>
        string.Join("; ", Rows(feature).Select(r => (Name: r.GetProperty("name").GetString(), Diff: VelvetR19cRunner.Diff(r))).Where(x => x.Diff.Count > 0).Select(x => x.Name + ": " + string.Join(",", x.Diff)));

    [Test]
    public void Corpora_HaveTheDocumentedShape()
    {
        Assert.Multiple(() =>
        {
            Assert.That(Rows("tworef"), Has.Count.EqualTo(151), "150 generated rows + the minimal reduced reference21 repro");
            Assert.That(Rows("latefresh"), Has.Count.EqualTo(110));
            Assert.That(Rows("samfresh"), Has.Count.EqualTo(160));
            Assert.That(Rows("rbroutes"), Has.Count.EqualTo(240));
            Assert.That(Rows("evenk"), Has.Count.EqualTo(230));
            Assert.That(Rows("tworef").Count(r => r.GetProperty("files").EnumerateArray().Sum(f => System.Text.Encoding.ASCII.GetString(Convert.FromBase64String(f.GetProperty("b64").GetString()!)).Count(c => c == '>') * (f.GetProperty("flag").GetString() == "-reference" ? 1 : 0)) >= 2), Is.GreaterThanOrEqualTo(145), "rows with two or more -reference sequences");
            Assert.That(Rows("latefresh").Count(r => r.GetProperty("files").EnumerateArray().Select(f => f.GetProperty("flag").GetString()).SkipWhile(x => x == "-reference").Contains("-reference")), Is.GreaterThanOrEqualTo(100), "rows with a late -reference");
            Assert.That(Rows("samfresh").Count(r => r.GetProperty("paired").GetBoolean()), Is.GreaterThanOrEqualTo(60), "paired -sam / -bam rows");
            Assert.That(Rows("evenk").All(r => r.GetProperty("k").GetInt32() % 2 == 0), Is.True);
        });
    }

    /// <summary>F1992: several overlapping, diverged or reversed -reference sequences with errors, paired or single reads, optional long reads: 151 of 151 rows equal (the former open row reference21, reduced to 26 reads, is the last row).</summary>
    [Test]
    public void SeveralReferenceSequences_EqualRealVelvetg() => Assert.That(Describe("tworef"), Is.Empty);

    /// <summary>F1990: a -reference behind another read, any position, one or several late files, a leading one first: 110 of 110 rows equal.</summary>
    [Test]
    public void LateReferences_EqualRealVelvetg() => Assert.That(Describe("latefresh"), Is.Empty);

    /// <summary>F1991: fresh -sam / -bam rows (paired and single, reverse records, errors, partial references): 160 of 160 equal.</summary>
    [Test]
    public void SamBamReads_EqualRealVelvetg() => Assert.That(Describe("samfresh"), Is.Empty);

    /// <summary>F2011 (evidence for the even-k handling): velveth decrements an even hash length; the port with velvethHashLength equals the real velvetg on 230 more rows over -long, -longPaired, -reference and the read formats (F1655: 86/86; F1993 closed the one row that differed, a library-2 read without a mate).</summary>
    [Test]
    public void EvenHashLengths_EqualRealVelvetg() => Assert.That(Describe("evenk"), Is.Empty);

    /// <summary>
    /// F2010 / F1510 (default flipped in R21a): 240 more rows of one unpaired -short library + -long reads, odd k, no mask. ResolveRepeatsWithLongReads with its default route (the node graph) equals the real velvetg on
    /// 236 of 240 (the 4 others, rbroutes13/26/138/203, are equal in the full runner with emulatePackagedVelvetgUnguardedRead, which this route harness does not pass); the retired unitig-string route did on 13 of 240
    /// (R19c: 20/20 against 0/20; F954: 30/30 against 2/30).
    /// </summary>
    [Test]
    public void RockBandDefaultRoute_EqualsRealVelvetg()
    {
        var routes = Rows("rbroutes").Select(VelvetR19cRunner.RockBandRoutes).Where(x => x is not null).Select(x => x!.Value).ToList();
        Assert.Multiple(() =>
        {
            Assert.That(routes, Has.Count.EqualTo(240));
            Assert.That(routes.Count(x => x.DefaultRoute), Is.GreaterThanOrEqualTo(236));
            Assert.That(routes.Count(x => x.NodeRoute), Is.EqualTo(routes.Count(x => x.DefaultRoute)), "the default route is the explicit node route");
        });
    }
}
