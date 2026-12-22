using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

[TestFixture]
public class CalculateCoverageTests
{
    [Test]
    public void CalculateCoverage_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AlignmentTools.CalculateCoverage("ACGTACGTAC", new[] { "ACGTA" }, 5));
        // Coverage array length always equals reference length.
        var r = AlignmentTools.CalculateCoverage("ACGTACGTAC", Array.Empty<string>(), 5);
        Assert.That(r.Coverage, Has.Length.EqualTo(10));
        Assert.That(r.Coverage, Is.All.EqualTo(0));
    }

    [Test]
    public void CalculateCoverage_Binding_InvokesSuccessfully()
    {
        // Reference "ACGTACGTAC" (len 10). Read "ACGTA" best-places at 0 (covers [0,5));
        // read "GTACG" best-places at 2 (covers [2,7)). Per-base depth follows.
        // R21b: both reads tie between several loci; the leftmost rule is the explicit exhaustive model, the default Bowtie 2 model draws.
        var r = AlignmentTools.CalculateCoverage("ACGTACGTAC", new[] { "ACGTA", "GTACG" }, 5, placementMode: "exhaustive");
        Assert.That(r.Coverage, Is.EqualTo(new[] { 1, 1, 2, 2, 2, 1, 1, 0, 0, 0 }));
        Assert.That(AlignmentTools.CalculateCoverage("ACGTACGTAC", new[] { "ACGTA", "GTACG" }, 5).Coverage.Sum(), Is.EqualTo(10), "default: each read placed once");
    }

    [Test]
    public void CalculateCoverage_StrandAndMultiMapOptions_DelegateToCore()
    {
        // samtools depth -a oracle (Evidence): TTGACC = revcomp(GGTCAA at [2,8)).
        Assert.That(AlignmentTools.CalculateCoverage("ACGGTCAATGCC", new[] { "TTGACC" }, 6).Coverage,
            Is.EqualTo(new[] { 0, 0, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0 }), "A6-1: both strands by default");
        Assert.That(AlignmentTools.CalculateCoverage("ACGGTCAATGCC", new[] { "TTGACC" }, 6, includeReverseComplement: false).Coverage,
            Is.EqualTo(new int[12]), "explicit forward-only (Bowtie 2 --norc)");
        // ACGTA hits loci 0 and 4 → skipped with excludeMultiMapped (samtools depth -Q 2).
        Assert.That(AlignmentTools.CalculateCoverage("ACGTACGTAC", new[] { "ACGTA", "GTACG" }, 5,
                includeReverseComplement: false, excludeMultiMapped: true).Coverage,
            Is.EqualTo(new[] { 0, 0, 1, 1, 1, 1, 1, 0, 0, 0 }));
        // Both strands (default): GTACG also matches its reverse complement CGTAC at loci 1 and 5 -> multi-mapped too
        // (samtools depth -a -Q 2 oracle: all zeros).
        Assert.That(AlignmentTools.CalculateCoverage("ACGTACGTAC", new[] { "ACGTA", "GTACG" }, 5, excludeMultiMapped: true).Coverage,
            Is.EqualTo(new int[10]));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.CalculateCoverage("ACGT", new[] { "ACGT" }, 0));
    }

    [Test]
    public void CalculateCoverage_MapqAndBaseQualityOptions_DelegateToCore()
    {
        // pysam samtools depth -a -Q 2 over the BowtieMapq2 SAM: both reads multi-map -> all dropped; -Q 1 keeps the perfect-score ties.
        Assert.That(AlignmentTools.CalculateCoverage("ACGTACGTAC", new[] { "ACGTA", "GTACG" }, 5, minMapq: 2).Coverage, Is.EqualTo(new int[10]));
        // R21b: -Q 1 keeps the perfect-score ties; the leftmost tie placement is the explicit exhaustive model (the default Bowtie 2 model draws the locus)
        Assert.That(AlignmentTools.CalculateCoverage("ACGTACGTAC", new[] { "ACGTA", "GTACG" }, 5, minMapq: 1, placementMode: "exhaustive").Coverage,
            Is.EqualTo(new[] { 1, 1, 2, 2, 2, 1, 1, 0, 0, 0 }));
        Assert.That(AlignmentTools.CalculateCoverage("ACGTACGTAC", new[] { "ACGTA", "GTACG" }, 5, minMapq: 1).Coverage.Sum(), Is.EqualTo(10), "default: both tied reads are kept once each");
        // pysam samtools depth -a -q 6 (reverse read: qualities reversed as in SAM).
        Assert.That(AlignmentTools.CalculateCoverage("ACGGTCAATGCC", new[] { "TTGACC" }, 6,
                qualities: new[] { "I#I#I#" }, minBaseQuality: 6).Coverage,
            Is.EqualTo(new[] { 0, 0, 0, 1, 0, 1, 0, 1, 0, 0, 0, 0 }));
        Assert.That(AlignmentTools.CalculateCoverage("ACGGTCAATGCC", new[] { "GGTCAA" }, 6, includeReverseComplement: false,
                qualities: new[] { "hhh@@@" }, minBaseQuality: 20, phredOffset: 64).Coverage,
            Is.EqualTo(new[] { 0, 0, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0 }));
        Assert.Throws<ArgumentException>(() => AlignmentTools.CalculateCoverage("ACGT", new[] { "ACGT" }, 4, minBaseQuality: 5));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.CalculateCoverage("ACGT", new[] { "ACGT" }, 4, minMapq: -1));
    }

    private const string Reference60 = "GATCGGCTAAGCTTCGGATCCATGCAATTGCCGTAGGCTATCGACGGATTCAGCTAGGCT";

    [Test]
    public void CalculateCoverage_GappedPlacementModes_DelegateToCore()
    {
        // Read lacks ref[30]: end-to-end gapped placement (CIGAR 20M1D19M); D columns only with includeDeletions (samtools depth -J).
        // R21b: this 39-base read has no 22-base seed on either side of the gap, so Bowtie 2 (and the default model) leave it unaligned; the affine gap model is
        // the explicit exhaustive one (placementMode 'exhaustive'); the default's gapped placement is covered by AssemblyToolsR21bTests with a 90-base read.
        string read = Reference60[10..30] + Reference60[31..50];
        Assert.That(AlignmentTools.CalculateCoverage(Reference60, new[] { read }, 1, includeReverseComplement: false).Coverage.Sum(), Is.EqualTo(0));
        var expected = new int[60];
        for (int i = 10; i < 50; i++) expected[i] = i == 30 ? 0 : 1;
        Assert.That(AlignmentTools.CalculateCoverage(Reference60, new[] { read }, 1, includeReverseComplement: false, placementMode: "exhaustive").Coverage,
            Is.EqualTo(expected));
        expected[30] = 1;
        Assert.That(AlignmentTools.CalculateCoverage(Reference60, new[] { read }, 1, includeReverseComplement: false, placementMode: "exhaustive", includeDeletions: true).Coverage,
            Is.EqualTo(expected));
        // The ungapped default cannot place the 39-base read with a deletion at its minimum-Hamming window as a 20M1D19M alignment.
        Assert.That(AlignmentTools.CalculateCoverage(Reference60, new[] { read }, 39).Coverage.Sum(), Is.Not.EqualTo(40));
        // Local mode soft-clips junk ends (--ma 2, --score-min G,20,8).
        string junk = "TTTTTTTTTT" + Reference60[10..45] + "AAAAAAAAAA";
        int[] local = AlignmentTools.CalculateCoverage(Reference60, new[] { junk }, 1, includeReverseComplement: false, placementMode: "local").Coverage;
        Assert.That(local.Sum(), Is.EqualTo(35));
        Assert.That(local[10], Is.EqualTo(1));
        // Custom penalties and --score-min: an unaffordable gap (open 1000) leaves the read unplaced.
        Assert.That(AlignmentTools.CalculateCoverage(Reference60, new[] { read }, 1, includeReverseComplement: false, placementMode: "exhaustive",
            readGapOpen: 1000).Coverage.Sum(), Is.EqualTo(0));
        Assert.That(AlignmentTools.CalculateCoverage(Reference60, new[] { read }, 1, includeReverseComplement: false, placementMode: "exhaustive",
            scoreMin: "C,-7,0").Coverage.Sum(), Is.EqualTo(0), "gap costs 8 > 7");
        Assert.Throws<ArgumentException>(() => AlignmentTools.CalculateCoverage(Reference60, new[] { read }, 1, placementMode: "banded"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.CalculateCoverage(Reference60, new[] { read }, 1, placementMode: "local", scoreMin: "X,1,1"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.CalculateCoverage(Reference60, new[] { read }, 1, placementMode: "local", gapBarrier: 0));
    }

    // A16-2: --n-ceil (default L,0,0.15 -> floor(0.15 * 20) = 3 Ns for a 20-base read) is exposed as nCeilFraction.
    [Test]
    public void CalculateCoverage_NCeilFraction_DropsReadsWithTooManyNs()
    {
        string read = Reference60[10..20] + "N" + Reference60[21..30]; // 20 bases, one N
        Assert.Multiple(() =>
        {
            Assert.That(AlignmentTools.CalculateCoverage(Reference60, new[] { read }, 1, includeReverseComplement: false,
                placementMode: "end-to-end").Coverage.Sum(), Is.EqualTo(20), "1 N <= ceiling 3");
            Assert.That(AlignmentTools.CalculateCoverage(Reference60, new[] { read }, 1, includeReverseComplement: false,
                placementMode: "end-to-end", nCeilFraction: 0.04).Coverage.Sum(), Is.EqualTo(0), "ceiling floor(0.04 * 20) = 0 < 1 N");
            Assert.That(AlignmentTools.CalculateCoverage(Reference60, new[] { read }, 1, includeReverseComplement: false,
                placementMode: "end-to-end", nCeilFraction: 0.15).Coverage.Sum(), Is.EqualTo(20), "explicit default");
            Assert.Throws<ArgumentException>(() => AlignmentTools.CalculateCoverage(Reference60, new[] { read }, 1,
                placementMode: "end-to-end", nCeilFraction: -1));
        });
    }

    // R3-WP2 (A20-5): the default placementMode is 'end-to-end' (Bowtie 2 gapped), 'ungapped' is the explicit opt-out.
    [Test]
    public void CalculateCoverage_DefaultPlacementMode_IsGappedEndToEnd_UngappedIsExplicit()
    {
        // R21b: 90-base read (the default Bowtie 2 heuristic needs a 22-base seed beside the gap; real bowtie2 2.5.2: 45M1D45M, AS -8)
        const string reference = "CAGTAGCTAACAGACATGGCAAGAGTCAGCGAAGAGTCTATGGCTCCGGACTAATGGTACTGAGTTCTGATTCTGGACTGTTAAATACTACCTTTCTTTTCCGCTTAAAGCGATTCCCCACGATGAGTATGGTTAATTCT";
        string read = reference[10..55] + reference[56..101]; // reference base 55 deleted from the read
        var byDefault = AlignmentTools.CalculateCoverage(reference, new[] { read }, 20, includeReverseComplement: false).Coverage;
        var gapped = AlignmentTools.CalculateCoverage(reference, new[] { read }, 20, includeReverseComplement: false, placementMode: "end-to-end").Coverage;
        var ungapped = AlignmentTools.CalculateCoverage(reference, new[] { read }, 20, includeReverseComplement: false, placementMode: "ungapped").Coverage;
        Assert.That(byDefault, Is.EqualTo(gapped));
        Assert.That(byDefault.Sum(), Is.EqualTo(90));
        Assert.That(ungapped, Is.Not.EqualTo(byDefault));
    }
}
