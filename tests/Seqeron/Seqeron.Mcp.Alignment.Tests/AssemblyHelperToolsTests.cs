using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// R1-WP28 (A16-1) tools: <c>quality_trim_index</c>, <c>nextseq_trim_index</c>, <c>poly_a_trim_index</c>,
/// <c>build_de_bruijn_graph</c>, <c>find_maximal_non_branching_paths</c>, <c>kmer_multiplicity_histogram</c>,
/// <c>estimate_kmer_cutoff</c>, <c>mate_edge_length</c>, <c>transitive_reduce_links</c>, <c>bowtie_mapq2</c>.
/// Expected values are the sourced values of the core tests (cutadapt 5.2 qualtrim worked example, Rosalind BA3M/BA3K,
/// Musket oracle, Huson et al. 2002 section 2.2/2.3, Bowtie 2 unique.h harness) and are asserted through the wrapper.
/// </summary>
[TestFixture]
public class AssemblyHelperToolsTests
{
    // ---- quality_trim_index / nextseq_trim_index / poly_a_trim_index (cutadapt 5.2) ---------------------------------

    // cutadapt worked example: Phred 42,40,26,27,8,7,11,4,2,3 with cutoff 10 -> keep [0, 4).
    private static readonly int[] Worked = { 42, 40, 26, 27, 8, 7, 11, 4, 2, 3 };

    [Test]
    public void QualityTrimIndex_Binding_MatchesCutadaptWorkedExample()
    {
        Assert.Multiple(() =>
        {
            Assert.That(AlignmentTools.QualityTrimIndex(Worked, 0, 10), Is.EqualTo(new QualityTrimIndexResult(0, 4)));
            // reversed read, 5' only (cutadapt -q 10,0) -> (6, 10); 3' only keeps everything.
            var rev = Worked.Reverse().ToArray();
            Assert.That(AlignmentTools.QualityTrimIndex(rev, 10, 0), Is.EqualTo(new QualityTrimIndexResult(6, 10)));
            Assert.That(AlignmentTools.QualityTrimIndex(rev, 0, 10), Is.EqualTo(new QualityTrimIndexResult(0, 10)));
            // Defaults: 3' cutoff 20, no 5' trimming, no BWA floor.
            Assert.That(AlignmentTools.QualityTrimIndex(Worked), Is.EqualTo(new QualityTrimIndexResult(0, 4)));
            Assert.That(AlignmentTools.QualityTrimIndex(Array.Empty<int>()), Is.EqualTo(new QualityTrimIndexResult(0, 0)));
        });
    }

    [Test]
    public void QualityTrimIndex_BwaMinLength_IsAppliedAndValidated()
    {
        // bwa_trim_read never scans below min(35, length): a 10-base read keeps all of it with the BWA floor.
        Assert.That(AlignmentTools.QualityTrimIndex(Worked, 0, 10, bwaMinLength: 35).Stop, Is.EqualTo(10));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => AlignmentTools.QualityTrimIndex(null!));
            Assert.Throws<ArgumentException>(() => AlignmentTools.QualityTrimIndex(new[] { 300 }));
            Assert.Throws<ArgumentException>(() => AlignmentTools.QualityTrimIndex(new[] { -1 }));
            Assert.Throws<ArgumentException>(() => AlignmentTools.QualityTrimIndex(Worked, bwaMinLength: -1));
        });
    }

    // cutadapt 5.2: nextseq_trim_index("ACGTACGTGGGGGG", Q40 x14, 20) = 8; poly_a_trim_index("ACGTAAAAAA") = 4.
    [Test]
    public void NextSeqAndPolyATrimIndex_Binding_MatchCutadapt()
    {
        Assert.Multiple(() =>
        {
            Assert.That(AlignmentTools.NextSeqTrimIndex("ACGTACGTGGGGGG", Enumerable.Repeat(40, 14).ToArray(), 20).Index, Is.EqualTo(8));
            Assert.That(AlignmentTools.PolyATrimIndex("ACGTAAAAAA").Index, Is.EqualTo(4));
            Assert.That(AlignmentTools.PolyATrimIndex("TTTTACGT", revcomp: true).Index, Is.EqualTo(4));
            Assert.That(AlignmentTools.PolyATrimIndex("ACGTACGT").Index, Is.EqualTo(8), "no tail: the read length");
            Assert.That(AlignmentTools.PolyATrimIndex("ACGTACGT", revcomp: true).Index, Is.EqualTo(0), "no head: 0");
        });
    }

    [Test]
    public void TrimIndexTools_Schema_ValidatesCorrectly()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => AlignmentTools.NextSeqTrimIndex(null!, Array.Empty<int>(), 20));
            Assert.Throws<ArgumentException>(() => AlignmentTools.NextSeqTrimIndex("ACGT", new[] { 40 }, 20));
            Assert.Throws<ArgumentException>(() => AlignmentTools.NextSeqTrimIndex("ACGT", null!, 20));
            Assert.Throws<ArgumentException>(() => AlignmentTools.PolyATrimIndex(null!));
        });
    }

    // ---- build_de_bruijn_graph / find_maximal_non_branching_paths (Rosalind BA3M / BA3K, Langmead DBG) ------------------

    [Test]
    public void BuildDeBruijnGraph_Binding_AaabbbaK3_AndMultiedges()
    {
        // Langmead DBG p.5-11: k=3 graph of AAABBBA: AA->AA, AA->AB, AB->BB, BB->BB, BB->BA.
        var g = AlignmentTools.BuildDeBruijnGraph(new[] { "AAABBBA" }, 3).Graph.ToDictionary(n => n.Node, n => n.Successors);
        Assert.Multiple(() =>
        {
            Assert.That(g["AA"], Is.EqualTo(new[] { "AA", "AB" }));
            Assert.That(g["AB"], Is.EqualTo(new[] { "BB" }));
            Assert.That(g["BB"], Is.EqualTo(new[] { "BB", "BA" }));
            // A repeated k-mer is a repeated successor (multiedge, BA3K).
            Assert.That(AlignmentTools.BuildDeBruijnGraph(new[] { "ATGATG" }, 3).Graph.Single(n => n.Node == "AT").Successors,
                Is.EqualTo(new[] { "TG", "TG" }));
            Assert.Throws<ArgumentException>(() => AlignmentTools.BuildDeBruijnGraph(null!, 3));
            Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.BuildDeBruijnGraph(new[] { "ACGT" }, 1));
        });
    }

    // Rosalind BA3M sample: 1->2, 2->3, 3->4,5, 6->7, 7->6 -> 1->2->3, 3->4, 3->5 and the isolated cycle 6->7->6.
    [Test]
    public void FindMaximalNonBranchingPaths_Binding_Ba3mSample()
    {
        var graph = new[]
        {
            new DeBruijnNodeDto("1", new[] { "2" }), new DeBruijnNodeDto("2", new[] { "3" }),
            new DeBruijnNodeDto("3", new[] { "4", "5" }),
            new DeBruijnNodeDto("6", new[] { "7" }), new DeBruijnNodeDto("7", new[] { "6" }),
        };

        var paths = AlignmentTools.FindMaximalNonBranchingPaths(graph).Paths;

        Assert.That(paths.Select(p => string.Join("->", p)), Is.EqualTo(new[] { "1->2->3", "3->4", "3->5", "6->7->6" }));
    }

    // Rosalind BA3K sample through both tools: contigs AGA ATG ATG CAT GAT TGGA TGT.
    [Test]
    public void BuildThenFindPaths_Ba3kSample_Contigs()
    {
        var patterns = new[] { "ATG", "ATG", "TGT", "TGG", "CAT", "GGA", "GAT", "AGA" };
        var graph = AlignmentTools.BuildDeBruijnGraph(patterns, 3).Graph;
        var contigs = AlignmentTools.FindMaximalNonBranchingPaths(graph).Paths
            .Select(p => p[0] + string.Concat(p.Skip(1).Select(n => n[^1])))
            .OrderBy(c => c, StringComparer.Ordinal);
        Assert.That(contigs, Is.EqualTo(new[] { "AGA", "ATG", "ATG", "CAT", "GAT", "TGGA", "TGT" }));
    }

    [Test]
    public void FindMaximalNonBranchingPaths_Schema_ValidatesCorrectly()
    {
        Assert.Multiple(() =>
        {
            Assert.That(AlignmentTools.FindMaximalNonBranchingPaths(Array.Empty<DeBruijnNodeDto>()).Paths, Is.Empty);
            Assert.Throws<ArgumentException>(() => AlignmentTools.FindMaximalNonBranchingPaths(null!));
            Assert.Throws<ArgumentException>(() => AlignmentTools.FindMaximalNonBranchingPaths(new[]
            {
                new DeBruijnNodeDto("1", new[] { "2" }), new DeBruijnNodeDto("1", new[] { "3" }),
            }));
            Assert.Throws<ArgumentException>(() => AlignmentTools.FindMaximalNonBranchingPaths(new DeBruijnNodeDto[] { null! }));
        });
    }

    // ---- kmer_multiplicity_histogram / estimate_kmer_cutoff (Musket oracle values of the core tests) -------------------

    [Test]
    public void KmerHistogramAndCutoff_Binding_MatchMusketOracle()
    {
        // ACGTACGTAC x4 + TTTTTGGGGG x2, k=4: oracle histogram [0,0,3,0,2,0,0,0,2,0,0,0], estimate 4.
        string[] reads = Enumerable.Repeat("ACGTACGTAC", 4).Concat(Enumerable.Repeat("TTTTTGGGGG", 2)).ToArray();
        Assert.Multiple(() =>
        {
            Assert.That(AlignmentTools.KmerMultiplicityHistogram(reads, 4).Histogram,
                Is.EqualTo(new long[] { 0, 0, 3, 0, 2, 0, 0, 0, 2, 0, 0, 0 }));
            Assert.That(AlignmentTools.EstimateKmerCutoff(reads, 4).Cutoff, Is.EqualTo(4));
            Assert.That(AlignmentTools.EstimateKmerCutoff(kmerHistogram: new long[] { 0, 0, 5, 4, 3, 2, 6, 1 }).Cutoff, Is.EqualTo(6));
            Assert.That(AlignmentTools.EstimateKmerCutoff(kmerHistogram: new long[] { 0, 0, 7 }).Cutoff, Is.EqualTo(3));
            Assert.That(AlignmentTools.EstimateKmerCutoff(new[] { "ACGGT" }, 3).Cutoff, Is.EqualTo(3), "nothing repeats: floor 3");
            // canonical = false counts the forward strand only (core test: ACGGT, k = 3 has no repeated k-mer).
            Assert.That(AlignmentTools.KmerMultiplicityHistogram(new[] { "ACGGT" }, 3, canonical: false).Histogram, Is.EqualTo(new long[1]));
        });
    }

    [Test]
    public void KmerCutoffTools_Schema_ValidatesCorrectly()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => AlignmentTools.KmerMultiplicityHistogram(null!));
            Assert.Throws<ArgumentException>(() => AlignmentTools.EstimateKmerCutoff());
            Assert.Throws<ArgumentException>(() => AlignmentTools.EstimateKmerCutoff(new[] { "ACGT" }, kmerHistogram: new long[] { 0 }));
            Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.KmerMultiplicityHistogram(new[] { "ACGT" }, 0));
        });
    }

    // ---- mate_edge_length / transitive_reduce_links (Huson, Reinert & Myers 2002) ---------------------------------------

    [Test]
    public void MateEdgeLength_Binding_IsInsertMinusTheContigExtensions()
    {
        // l(e) = m - (l(B) - p1(f)) - p1(g): 300 - (1000 - 900) - 50 = 150; 300 - (1000 - 100) - 60 = -660.
        Assert.Multiple(() =>
        {
            Assert.That(AlignmentTools.MateEdgeLength(300, 1000, 900, 50).Length, Is.EqualTo(150.0));
            Assert.That(AlignmentTools.MateEdgeLength(300, 1000, 100, 60).Length, Is.EqualTo(-660.0));
            Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.MateEdgeLength(300, 1000, 1001, 50));
        });
    }

    [Test]
    public void TransitiveReduceLinks_Binding_RemovesImpliedEdge_AndAddsItsWeight()
    {
        // 0->1 (5), 1->2 (5), contig 1 has length 10: path length 5 + 10 + 5 = 20 = l(0->2); sigma 1 each.
        var links = new[]
        {
            new ContigLinkInput(0, 1, 5, Weight: 1, StdDev: 1),
            new ContigLinkInput(1, 2, 5, Weight: 1, StdDev: 1),
            new ContigLinkInput(0, 2, 20, Weight: 3, StdDev: 1),
        };

        var reduced = AlignmentTools.TransitiveReduceLinks(new[] { 10, 10, 10 }, links).Links;

        Assert.That(reduced, Is.EqualTo(new[]
        {
            new ContigLinkInput(0, 1, 5, Weight: 4, StdDev: 1),
            new ContigLinkInput(1, 2, 5, Weight: 4, StdDev: 1),
        }));
    }

    [Test]
    public void TransitiveReduceLinks_Schema_ValidatesCorrectly()
    {
        var links = new[] { new ContigLinkInput(0, 1, 5, StdDev: 1) };
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => AlignmentTools.TransitiveReduceLinks(null!, links));
            Assert.Throws<ArgumentException>(() => AlignmentTools.TransitiveReduceLinks(new[] { 10, 10 }, null!));
            Assert.Throws<ArgumentException>(() => AlignmentTools.TransitiveReduceLinks(new[] { 10, 10 }, links, c: -1));
            Assert.Throws<ArgumentException>(() => AlignmentTools.TransitiveReduceLinks(new[] { 10, 10 }, links, maxMateEdges: 1));
        });
    }

    // ---- bowtie_mapq2 (verbatim bowtie2 harness values of the core tests) ----------------------------------------------

    [TestCase(0, null, 50, 42, -30)]
    [TestCase(-6, null, 50, 40, -30)]
    [TestCase(-3, null, 20, 40, -12)]
    [TestCase(-6, null, 20, 23, -12)]
    [TestCase(-30, null, 50, 0, -30)]
    [TestCase(-6, -6, 50, 1, -30)]
    [TestCase(0, -30, 50, 39, -30)]
    [TestCase(-12, -6, 20, 5, -12)]
    public void BowtieMapq2_Binding_MatchesBowtie2Harness(int best, int? second, int length, int mapq, int minScore)
    {
        var r = AlignmentTools.BowtieMapq2(best, second, length);
        Assert.That((r.Mapq, r.MinScore), Is.EqualTo((mapq, minScore)));
    }

    [Test]
    public void BowtieMapq2_Schema_ValidatesCorrectly() =>
        Assert.Throws<ArgumentException>(() => AlignmentTools.BowtieMapq2(0, null, -1));
}
