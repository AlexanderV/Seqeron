using System.Text;
using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>sga_preprocess (real sga 0.10.15 behaviour) and velveth_no_hash (real velveth 1.2.10 Sequences text).</summary>
[TestFixture]
public class SgaPreprocessVelvethToolsTests
{
    private static string B64(string s) => Convert.ToBase64String(Encoding.ASCII.GetBytes(s));

    [Test]
    public void SgaPreprocess_PrimerCheckDefault_DustAndQualityTrim()
    {
        string primer = "AATGATACGGCGAC" + "CAGTTGCAGGTCAAGCTAGGCTAACGGTTCAA";
        string plain = "CAGTTGCAGGTCAAGCTAGGCTAACGGTTCAAGTCCATGGAC";
        var r = AlignmentTools.SgaPreprocess(new[] { primer, plain });
        Assert.That(r.ReadIds, Is.EqualTo(new[] { "r1" }));
        Assert.That(r.Discarded, Is.EqualTo(1));
        Assert.That(AlignmentTools.SgaPreprocess(new[] { primer }, primerCheck: false).Reads, Is.EqualTo(new[] { primer }));
        Assert.That(AlignmentTools.SgaPreprocess(new[] { new string('A', 60) }, dustFilter: true).Reads, Is.Empty);
        var q = AlignmentTools.SgaPreprocess(new[] { plain }, qualities: new[] { new string('I', 40) + "##" }, qualityTrim: 20);
        Assert.That(q.Reads, Is.EqualTo(new[] { plain[..40] }));
        Assert.That(q.Qualities, Is.EqualTo(new[] { new string('I', 40) }));
        Assert.Throws<ArgumentException>(() => AlignmentTools.SgaPreprocess(new[] { plain }, qualities: Array.Empty<string>()));
    }

    [Test]
    public void VelvethNoHash_WritesTheSequencesFile()
    {
        var files = new[]
        {
            new VelvetReadFileDto(B64(">a x\nACGTacgtRY\n>b\n\n"), "fasta", 1),
            new VelvetReadFileDto(B64("acgtn\n"), "raw", 4),
        };
        var r = AlignmentTools.VelvethNoHash(files);
        Assert.That(r.Sequences, Is.EqualTo(">a\t1\t1\nACGTACGTNN\n>b\t2\t1\n\n>RAW\t3\t4\nACGTN\n"));
        Assert.That(r.ReadCount, Is.EqualTo(3));
        Assert.That(r.Binary, Is.Null);
        var bin = AlignmentTools.VelvethNoHash(files, createBinary: true);
        Assert.That(bin.Sequences, Is.Null);
        Assert.That(bin.Binary, Is.Not.Null);
    }

    [Test]
    public void AlignReads_EachResultEqualsAlignRead()
    {
        var rng = new Random(9);
        string reference = new(Enumerable.Range(0, 800).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var reads = new[] { reference.Substring(10, 50), reference.Substring(300, 40), new string('A', 30) };
        var names = new[] { "a", "b", "c" };
        var got = AlignmentTools.AlignReads(reference, reads, readNames: names);
        Assert.That(got.Aligned, Is.EqualTo(2));
        for (int i = 0; i < reads.Length; i++)
            Assert.That(got.Alignments[i], Is.EqualTo(AlignmentTools.AlignRead(reference, reads[i], readName: names[i])));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AlignReads(reference, reads, placementMode: "ungapped"));
    }
}
