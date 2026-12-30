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

    // ---- R2-A5: paired-end, local, --non_bs_mm, --ambig_bam, routing, phred64 -------------------------------------------------------

    private static string Rc(string s) => Genomics.Core.SequenceExtensions.ReverseComplementAcgt(s);

    private static BisulfitePairInputDto TopPair(string name, int start, int length, int mate2Start, int mate2Length, params int[] methylated)
    {
        string fragment = EpigeneticsAnalyzer.SimulateBisulfiteConversion(Chr.Substring(start, length), methylated.Select(p => p - start).ToHashSet());
        string mate2 = Rc(EpigeneticsAnalyzer.SimulateBisulfiteConversion(Chr.Substring(mate2Start, mate2Length), methylated.Select(p => p - mate2Start).ToHashSet()));
        return new BisulfitePairInputDto(name, fragment, mate2);
    }

    [Test]
    public void AlignBisulfiteReadPairs_TopStrandPair_IsUniqueOtAndEqualsTheLibrary()
    {
        var pair = TopPair("p1", 10, 45, 60, 45, 27, 38, 70);
        var result = AnnotationTools.AlignBisulfiteReadPairs(Genome, [pair]);

        var a = result.Alignments.Single();
        var expected = EpigeneticsAnalyzer.AlignBisulfiteReadPairs(new EpigeneticsAnalyzer.BisulfiteGenome("chrT", Chr),
            [new EpigeneticsAnalyzer.BisulfitePairInput("p1", pair.Sequence1, pair.Sequence2)]).Single();
        Assert.That((a.Status, a.Chromosome, a.Position1, a.Position2, a.Strand, a.Cigar1, a.Cigar2, a.Score, a.Mapq),
            Is.EqualTo(("Unique", "chrT", (int?)10, (int?)60, "OT", "45M", "45M", (int?)0, (int?)expected.Mapq)));
        Assert.That((a.ReferenceEnd1, a.ReferenceEnd2, a.SecondBestScore), Is.EqualTo(((int?)55, (int?)105, expected.SecondBestScoreSum)));
        Assert.That((result.Report.Sequences, result.Report.UniqueBest, result.Report.OriginalTop), Is.EqualTo((1, 1, 1)));
        Assert.That(a.NonBisulfiteMismatches1, Is.EqualTo(0));
        Assert.That(a.NonBisulfiteMismatches2, Is.EqualTo(0));
    }

    [Test]
    public void AlignBisulfiteReadPairs_FragmentLimitsAndDovetail_AreForwarded()
    {
        var pair = TopPair("p1", 10, 45, 60, 45, 27, 38, 70);
        // Fragment 10..105 = 95 bp: -X 80 rejects it, -I 100 rejects it, -I 95 accepts it.
        Assert.That(AnnotationTools.AlignBisulfiteReadPairs(Genome, [pair], maxFragmentLength: 80).Alignments.Single().Status, Is.EqualTo("Unaligned"));
        Assert.That(AnnotationTools.AlignBisulfiteReadPairs(Genome, [pair], minFragmentLength: 100).Alignments.Single().Status, Is.EqualTo("Unaligned"));
        Assert.That(AnnotationTools.AlignBisulfiteReadPairs(Genome, [pair], minFragmentLength: 95).Alignments.Single().Status, Is.EqualTo("Unique"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.AlignBisulfiteReadPairs(Genome, [pair], maxFragmentLength: 5000));
    }

    [Test]
    public void MethylationFromBisulfiteReadPairs_EqualsAlignThenCallThroughTheLibrary()
    {
        var pairs = new[] { TopPair("p1", 10, 45, 60, 45, 27, 38, 70), TopPair("p2", 20, 50, 50, 50, 27, 61) };
        var result = AnnotationTools.MethylationFromBisulfiteReadPairs(Genome, pairs, contexts: ["CpG", "CHG", "CHH"]);

        var genome = new EpigeneticsAnalyzer.BisulfiteGenome("chrT", Chr);
        var expected = EpigeneticsAnalyzer.CalculateMethylationFromBisulfiteReadPairs(
            genome, pairs.Select(p => new EpigeneticsAnalyzer.BisulfitePairInput(p.Name, p.Sequence1, p.Sequence2)))["chrT"];
        Assert.That(result.Chromosomes.Single().Sites.Select(s => (s.Position, s.Type, s.MethylationLevel, s.Coverage, s.ReverseStrand)),
            Is.EqualTo(expected.Select(s => (s.Position, s.Type.ToString(), s.MethylationLevel, s.Coverage, s.ReverseStrand))));
        Assert.That(result.Report.UniqueBest, Is.EqualTo(2));

        // The overlap of the mates (positions 50..69 of p2) is counted once, or twice with includeOverlap.
        int once = result.Chromosomes.Single().Sites.Where(s => s.Position is >= 50 and < 70).Sum(s => s.Coverage);
        var twice = AnnotationTools.MethylationFromBisulfiteReadPairs(Genome, pairs, contexts: ["CpG", "CHG", "CHH"], includeOverlap: true);
        Assert.That(twice.Chromosomes.Single().Sites.Where(s => s.Position is >= 50 and < 70).Sum(s => s.Coverage), Is.GreaterThan(once));
    }

    [Test]
    public void AlignBisulfiteReads_LocalAndPhred64_AreForwarded()
    {
        string seq = TopRead(20, 50, 27, 38);
        var read = new BisulfiteReadInputDto("r", "GGGGG" + seq, new string('I', 55));
        var local = AnnotationTools.AlignBisulfiteReads(Genome, [read], local: true).Alignments.Single();
        Assert.That(local.Status, Is.EqualTo("Unique"));
        Assert.That(local.Cigar, Does.Contain("S"));
        Assert.That(local.NonBisulfiteMismatches, Is.Null, "Bismark has --non_bs_mm only for end-to-end alignments");
        Assert.That(local.Mapq, Is.GreaterThan(0));

        var fine = new BisulfiteReadInputDto("q", seq, new string('h', 50)); // 'h' = Phred+33 71 = Phred+64 40
        Assert.That(AnnotationTools.AlignBisulfiteReads(Genome, [fine], phred64: true).Alignments.Single().Status, Is.EqualTo("Unique"));
        // R5-A9.2: the Phred+64 conversion is QualityScoreAnalyzer.ConvertEncoding, which throws ArgumentOutOfRangeException (a subclass of ArgumentException).
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.AlignBisulfiteReads(Genome, [new BisulfiteReadInputDto("q", seq, new string('5', 50))], phred64: true));
        Assert.DoesNotThrow(() => AnnotationTools.AlignBisulfiteReads(Genome, [fine], local: true, scoreMinIntercept: 20, scoreMinSlope: 8));
    }

    [Test]
    public void AlignBisulfiteReads_NonBsMmRoutingAndAmbiguousRecord()
    {
        // A read with one non-bisulfite mismatch (T where the genome has A: not a C->T conversion) has x = 6 -> XA = 1.
        string seq = TopRead(20, 50);
        char[] mm = seq.ToCharArray();
        mm[10] = mm[10] == 'A' ? 'G' : 'A';
        var mismatched = new BisulfiteReadInputDto("mm", new string(mm));
        var unaligned = new BisulfiteReadInputDto("x", "ACGTACGTTTGCAGCATCGACGGGATTACACATACG");
        var result = AnnotationTools.AlignBisulfiteReads(Genome, [mismatched, unaligned], includeAmbiguousRecords: true, writeUnmapped: true);
        Assert.That(result.Alignments[0].NonBisulfiteMismatches, Is.EqualTo(1));
        Assert.That(result.Alignments[1].NonBisulfiteMismatches, Is.Null);
        Assert.That(result.Alignments[1].AmbiguousRecord, Is.Null);
        Assert.That(result.Routing!.Unmapped, Is.EqualTo(new[] { "x" }));
        Assert.That(result.Routing.Ambiguous, Is.Empty);
    }

    [Test]
    public void PairTools_InvalidArguments_Throw()
    {
        var pair = TopPair("p", 10, 45, 60, 45);
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => AnnotationTools.AlignBisulfiteReadPairs([], [pair]));
            Assert.Throws<ArgumentException>(() => AnnotationTools.AlignBisulfiteReadPairs(Genome, [pair], "Sideways"));
            Assert.Throws<ArgumentException>(() => AnnotationTools.AlignBisulfiteReadPairs(Genome, [pair], scoreMinSlope: double.NaN));
            Assert.Throws<ArgumentException>(() => AnnotationTools.AlignBisulfiteReadPairs(Genome, [pair], minFragmentLength: -1));
            Assert.Throws<ArgumentException>(() => AnnotationTools.MethylationFromBisulfiteReadPairs(Genome, [pair], contexts: ["CpX"]));
            Assert.Throws<ArgumentNullException>(() => AnnotationTools.AlignBisulfiteReadPairs(Genome, null!));
        });
    }
}
