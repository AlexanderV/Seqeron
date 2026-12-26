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
    public void SgaPreprocess_PairedModes_OrphansAndRemainingOptions()
    {
        string a = "CAGTTGCAGGTCAAGCTAGGCTAACGGTTCAAGTCCATGGAC", b = "GTCCATGGACTTGAACCGTTAGCCTAGCTTGACCTGCAACTG";
        var p = AlignmentTools.SgaPreprocess(new[] { a, a }, peMode: 1, mateReads: new[] { b, "ACGT" }, suffix: "_s");
        Assert.That(p.ReadIds, Is.EqualTo(new[] { "r0_s/1", "r0_s/2" }));
        Assert.That(p.OrphanIds, Is.EqualTo(new[] { "r1_s/1" }));
        Assert.That((p.Discarded, p.MismatchedPairReads), Is.EqualTo((1, (int?)0)));
        var i = AlignmentTools.SgaPreprocess(new[] { a, b, a }, readIds: new[] { "x/1", "x/2", "y/1" }, peMode: 2);
        Assert.That(i.Reads, Is.EqualTo(new[] { a, b }));
        var o = AlignmentTools.SgaPreprocess(new[] { "TTTT" + a }, qualities: new[] { new string('h', 46) }, phred64: true, adapterForward: "TTTT", adapterReverse: "GGGG");
        Assert.That(o.Reads, Is.EqualTo(new[] { a }));
        Assert.That(o.Qualities, Is.EqualTo(new[] { new string('I', 42) }));
        Assert.That(AlignmentTools.SgaPreprocess(new[] { a }, sampleFraction: 0.0, seed: 1).Reads, Is.Empty);
        Assert.Throws<ArgumentException>(() => AlignmentTools.SgaPreprocess(new[] { a }, peMode: 1));
        Assert.Throws<ArgumentException>(() => AlignmentTools.SgaPreprocess(new[] { a }, mateReads: new[] { b }));
        Assert.Throws<ArgumentException>(() => AlignmentTools.SgaPreprocess(new[] { a }, peMode: 3));
    }

    [Test]
    public void SgaOverlapAsqg_ReadsToAsqg_FeedsSgaAssemble()
    {
        string genome = "GGATCACAGTCTACACTGCTCACTCCAACCCCGGCCCCTGAGTCCGAGGAGAGGGTGCTTCAGAGTATGTATACCACTGG";
        var r = AlignmentTools.SgaOverlapAsqg(new[] { genome[..60], genome[10..].ToLowerInvariant() }, readIds: new[] { "r1", "r0" });
        // The file sga 0.10.15 writes for these reads (sga index; sga overlap -m 45): one 50 bp overlap, from the id that is not ordinally lower (r1).
        Assert.That(r.Asqg, Is.EqualTo("HT\tVN:i:1\tER:f:0\tOL:i:45\tIN:Z:reads.pp.fa\tCN:i:1\tTE:i:0\nVT\tr1\t" + genome[..60] + "\tSS:i:0\nVT\tr0\t" + genome[10..]
            + "\tSS:i:0\nED\tr1 r0 10 59 60 0 49 70 0 0\n"));
        Assert.That((r.ReadCount, r.EdgeCount), Is.EqualTo((2, 1)));
        Assert.That(AlignmentTools.AssembleSgaAsqg(r.Asqg, trimRounds: 0).Contigs.Single().Sequence.Length, Is.EqualTo(genome.Length));
        Assert.Throws<ArgumentException>(() => AlignmentTools.SgaOverlapAsqg(new[] { "ACGN" }));
        Assert.Throws<ArgumentException>(() => AlignmentTools.SgaOverlapAsqg(new[] { "ACGT", "ACGT" }, readIds: new[] { "a", "a" }));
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
