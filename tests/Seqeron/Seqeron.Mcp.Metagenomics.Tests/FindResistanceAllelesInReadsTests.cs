using NUnit.Framework;
using Seqeron.Genomics.Core;
using Seqeron.Mcp.Metagenomics.Tools;

namespace Seqeron.Mcp.Metagenomics.Tests;

// Wraps MetagenomicsAnalyzer.KmaMapReadsToSam, BwaMapReadsToSam and RgiBwtReport (their values: the unit tests of the library).
[TestFixture]
public class FindResistanceAllelesInReadsTests
{
    private const string Gene = "ATGACCGTTAGCAGGTTCAAGCTGATCCGTAACGGTCACTGGATCCAGTTGGACAAGCCGTATGCTAGCTTAGGCATCGAACCGGTTAACAGGCTCTAGACTGCATGGCAATTCGATAA";
    private const string Reference = ">gb|X|+|0-120|ARO:3000001|tet(A)\n" + Gene + "\n";
    private const string Card = """
        {"1": {"model_id": "1", "ARO_accession": "3000001", "model_name": "tet(A)", "model_type": "protein homolog model",
               "ARO_category": {}}}
        """;

    private static readonly SequencingReadInput[] Reads = [new(Gene[..70]), new(Gene[..70])];

    private static readonly SequencingReadInput[] Mates =
    [
        new(DnaSequence.GetReverseComplementString(Gene[50..])),
        new(DnaSequence.GetReverseComplementString(Gene[50..])),
    ];

    [Test]
    public void FindResistanceAllelesInReads_Reads_GivesRgiReports()
    {
        var result = MetagenomicsTools.FindResistanceAllelesInReads(Card, Reads, Mates, Reference);

        var rows = result.AlleleMappingData.Split("\r\n", StringSplitOptions.RemoveEmptyEntries);
        Assert.Multiple(() =>
        {
            Assert.That(rows, Has.Length.EqualTo(2));
            Assert.That(rows[1], Does.Contain("tet(A)").And.Contain("3000001"));
            Assert.That(result.BaitsMappingStats, Is.Null);
        });
    }

    [Test]
    public void FindResistanceAllelesInReads_ReadsWithBwa_GivesRgiReports()
    {
        var result = MetagenomicsTools.FindResistanceAllelesInReads(Card, Reads, Mates, Reference, aligner: "bwa");

        var rows = result.AlleleMappingData.Split("\r\n", StringSplitOptions.RemoveEmptyEntries);
        Assert.Multiple(() =>
        {
            Assert.That(rows, Has.Length.EqualTo(2));
            Assert.That(rows[1], Does.Contain("tet(A)").And.Contain("3000001"));
        });
    }

    [Test]
    public void FindResistanceAllelesInReads_WrongInput_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => MetagenomicsTools.FindResistanceAllelesInReads(Card));
            Assert.Throws<ArgumentException>(() => MetagenomicsTools.FindResistanceAllelesInReads(Card, Reads, Mates));
            Assert.Throws<ArgumentException>(() => MetagenomicsTools.FindResistanceAllelesInReads(Card, Reads, Mates, Reference, aligner: "bowtie2"));
            Assert.Throws<ArgumentException>(() => MetagenomicsTools.FindResistanceAllelesInReads(Card, sam: "@HD\n"));
            Assert.Throws<ArgumentException>(() => MetagenomicsTools.FindResistanceAllelesInReads(Card, sam: "@HD\n", aligner: "star"));
        });
    }
}
