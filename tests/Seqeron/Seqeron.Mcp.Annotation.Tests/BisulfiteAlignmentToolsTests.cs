using NUnit.Framework;
using Seqeron.Genomics.Annotation;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

/// <summary>B15 audit A17: MCP bindings of the Bismark aligner stage (align_bisulfite_reads, methylation_from_bisulfite_reads, gapped reads in methylation_from_bisulfite).</summary>
[TestFixture]
public class BisulfiteAlignmentToolsTests
{
    private const string Chr =
        "TTGACTCAGTTAGGCATCGATCCAGTACGTTAACGGATCAGTCATGACCTTAGGCAATCGACTAGCTTAGGATACGCATTCGAACTGATC" +
        "AGGTCATTCGGACTAACGTAGCATGGTCCAATGCAGATTCGTACCAGTAGGCTTACAAGCTATGGCCATAGTCAGTTCAGGATCGTACAG";

    private static readonly BisulfiteChromosomeDto[] Genome = [new BisulfiteChromosomeDto("chrT", Chr)];

    private static string TopRead(int start, int length, params int[] methylated) =>
        EpigeneticsAnalyzer.SimulateBisulfiteConversion(Chr.Substring(start, length), methylated.Select(p => p - start).ToHashSet());

    [Test]
    public void AlignBisulfiteReads_TopStrandRead_IsUniqueOt()
    {
        var read = new BisulfiteReadInputDto("r1", TopRead(20, 50, 27, 38));
        var result = AnnotationTools.AlignBisulfiteReads(Genome, [read]);

        var a = result.Alignments.Single();
        Assert.That((a.Status, a.Chromosome, a.Position, a.ReferenceEnd, a.Strand, a.Cigar, a.Score, a.SecondBestScore, a.Mapq),
            Is.EqualTo(("Unique", "chrT", 20, 70, "OT", "50M", 0, (int?)null, 42)));
        Assert.That((result.Report.Sequences, result.Report.UniqueBest, result.Report.OriginalTop), Is.EqualTo((1, 1, 1)));
    }

    [Test]
    public void AlignBisulfiteReads_LibraryAndUnalignedReads()
    {
        string ctot = Genomics.Core.SequenceExtensions.ReverseComplementAcgt(TopRead(20, 50));
        var reads = new[] { new BisulfiteReadInputDto("c", ctot), new BisulfiteReadInputDto("x", "ACGTACGTTTGCAGCATCGACGGGATTACACATACG") };

        var directional = AnnotationTools.AlignBisulfiteReads(Genome, reads);
        Assert.That(directional.Alignments.Select(a => a.Status), Is.All.EqualTo("Unaligned"));
        Assert.That(directional.Alignments[0].Chromosome, Is.Null);
        Assert.That(directional.Alignments[0].Position, Is.Null);

        var nonDirectional = AnnotationTools.AlignBisulfiteReads(Genome, reads, "nondirectional");
        Assert.That(nonDirectional.Alignments[0].Strand, Is.EqualTo("CTOT"));
        Assert.That(nonDirectional.Report.ComplementaryToOriginalTop, Is.EqualTo(1));
        Assert.That(AnnotationTools.AlignBisulfiteReads(Genome, reads, "Pbat").Alignments[0].Strand, Is.EqualTo("CTOT"));
    }

    [Test]
    public void MethylationFromBisulfiteReads_EqualsAlignThenCallThroughTheLibrary()
    {
        var reads = new[] { new BisulfiteReadInputDto("r1", TopRead(20, 50, 27, 38)), new BisulfiteReadInputDto("r2", TopRead(60, 60, 61)) };
        var result = AnnotationTools.MethylationFromBisulfiteReads(Genome, reads, contexts: ["CpG", "CHG", "CHH"]);

        var genome = new EpigeneticsAnalyzer.BisulfiteGenome("chrT", Chr);
        var expected = EpigeneticsAnalyzer.CalculateMethylationFromBisulfiteReads(
            genome, reads.Select(r => new EpigeneticsAnalyzer.BisulfiteReadInput(r.Name, r.Sequence)))["chrT"];
        Assert.That(result.Chromosomes.Single().Chromosome, Is.EqualTo("chrT"));
        Assert.That(result.Chromosomes.Single().Sites.Select(s => (s.Position, s.Type, s.MethylationLevel, s.Coverage, s.ReverseStrand)),
            Is.EqualTo(expected.Select(s => (s.Position, s.Type.ToString(), s.MethylationLevel, s.Coverage, s.ReverseStrand))));
        Assert.That(result.Report.UniqueBest, Is.EqualTo(2));
        Assert.That(result.Chromosomes.Single().Sites.Single(s => s.Position == 27).MethylationLevel, Is.EqualTo(1.0));
    }

    [Test]
    public void MethylationFromBisulfiteReads_DefaultContextIsCpgAndTrimmingApplies()
    {
        var reads = new[] { new BisulfiteReadInputDto("r1", TopRead(20, 50, 27, 38)) };
        var cpg = AnnotationTools.MethylationFromBisulfiteReads(Genome, reads).Chromosomes.Single().Sites;
        Assert.That(cpg.Select(s => s.Type).Distinct(), Is.EqualTo(new[] { "CpG" }));
        var trimmed = AnnotationTools.MethylationFromBisulfiteReads(Genome, reads, ignoreFivePrime: 10).Chromosomes.Single().Sites;
        Assert.That(trimmed.Select(s => s.Position), Is.EqualTo(cpg.Where(s => s.Position >= 30).Select(s => s.Position)));
    }

    [Test]
    public void MethylationFromBisulfite_GappedReadCigar_UsesBismarkReadAlignedContext()
    {
        // Perl-run Bismark methylation_call: the C before the deleted G of the CpG is called CHH (see EPIGEN-BISULF-001 tests).
        var read = new BisulfiteReadDto("ATCACTTT", 0, Cigar: "3M1D5M");
        var sites = AnnotationTools.MethylationFromBisulfite("ATCGACTTTGG", [read], contexts: ["CpG", "CHG", "CHH"]).Sites;
        Assert.That(sites.Select(s => (s.Position, s.Type)), Is.EqualTo(new[] { (2, "CHH"), (5, "CHH") }));
        Assert.Throws<ArgumentException>(() => AnnotationTools.MethylationFromBisulfite("ATCGACTTTGG", [new BisulfiteReadDto("ATCACTTT", 0, Cigar: "5M")]));
    }

    [Test]
    public void AlignTools_InvalidArguments_Throw()
    {
        var read = new BisulfiteReadInputDto("r", TopRead(20, 50));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => AnnotationTools.AlignBisulfiteReads([], [read]));
            Assert.Throws<ArgumentException>(() => AnnotationTools.AlignBisulfiteReads(Genome, [read], "Sideways"));
            Assert.Throws<ArgumentException>(() => AnnotationTools.AlignBisulfiteReads(Genome, [read], scoreMinSlope: double.NaN));
            Assert.Throws<ArgumentException>(() => AnnotationTools.AlignBisulfiteReads([new("a", "ACGT"), new("a", "ACGT")], [read]));
            Assert.Throws<ArgumentException>(() => AnnotationTools.MethylationFromBisulfiteReads(Genome, [read], contexts: ["CpX"]));
            Assert.Throws<ArgumentNullException>(() => AnnotationTools.AlignBisulfiteReads(Genome, null!));
        });
    }
}
