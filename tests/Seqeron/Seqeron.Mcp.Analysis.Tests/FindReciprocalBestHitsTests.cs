using NUnit.Framework;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// Tests for the <c>find_reciprocal_best_hits</c> MCP tool.
/// Expected values from ComparativeGenomics' own unit test
/// (ComparativeGenomics_FindReciprocalBestHits_Tests: two identical-sequence pairs are
/// both RBH), NOT the wrapper output.
/// </summary>
[TestFixture]
public class FindReciprocalBestHitsTests
{
    private const string AcgtRepeat14 = "ACGTACGTACGTAC";
    private const string TtBlock = "TTTTGGGGCCCCAAAA";

    private static GeneInput Gene(string id, string genome, string seq)
        => new(id, genome, 0, seq.Length, '+', seq);

    [Test]
    public void FindReciprocalBestHits_Schema_ValidatesCorrectly()
    {
        var g1 = new[] { Gene("a1", "G1", AcgtRepeat14) };
        var g2 = new[] { Gene("b1", "G2", AcgtRepeat14) };
        Assert.DoesNotThrow(() => AnalysisTools.FindReciprocalBestHits(g1, g2));
    }

    [Test]
    public void FindReciprocalBestHits_Binding_InvokesSuccessfully()
    {
        var g1 = new[] { Gene("a1", "G1", AcgtRepeat14), Gene("a2", "G1", TtBlock) };
        var g2 = new[] { Gene("b1", "G2", AcgtRepeat14), Gene("b2", "G2", TtBlock) };

        var pairs = AnalysisTools.FindReciprocalBestHits(g1, g2).Items;
        Assert.Multiple(() =>
        {
            Assert.That(pairs, Has.Length.EqualTo(2));
            var byG1 = pairs.ToDictionary(p => p.Gene1Id, p => p.Gene2Id);
            Assert.That(byG1["a1"], Is.EqualTo("b1"));
            Assert.That(byG1["a2"], Is.EqualTo("b2"));
        });
    }

    // Reference: NCBI BLAST+ 2.12.0 blastp -use_sw_tback (-comp_based_stats 2): P1 vs Q1 (every 5th
    // residue substituted) 64/80 identities, 145 bits, E 1.2e-52; O1 unrelated. No 5-mer is shared.
    [Test]
    public void FindReciprocalBestHits_ProteinAlignmentMethod_FindsDivergedOrtholog()
    {
        const string p1 = "MSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGKLTLKFICTTGKLPVPWPTLVTTFSYGVQCFSRYPDHMKQ";
        const string q1 = "MSKGDELFTAVVPIMVELDADVNGYKFSVTGEGEADATYAKLTLRFICTSGKLPIPWPTMVTTFTYGVQSFSRYADHMKE";
        const string o1 = "MAHHHHHHVGTGSNDDDDKSPMGYRDPMSDNPRRWQWCCNNAPLLQRSTAVWYHIKMFEDCPQNGA";
        var g1 = new[] { Gene("p1", "G1", p1) };
        var g2 = new[] { Gene("q1", "G2", q1), Gene("o1", "G2", o1) };

        var pair = AnalysisTools.FindReciprocalBestHits(g1, g2, method: "protein_alignment").Items.Single();

        Assert.Multiple(() =>
        {
            Assert.That(AnalysisTools.FindReciprocalBestHits(g1, g2).Items, Is.Empty);
            Assert.That((pair.Gene1Id, pair.Gene2Id), Is.EqualTo(("p1", "q1")));
            Assert.That(pair.Identity, Is.EqualTo(0.8).Within(1e-12));
            Assert.That(pair.Coverage, Is.EqualTo(1.0));
            Assert.That(pair.AlignmentLength, Is.EqualTo(80));
            Assert.That(AnalysisTools.FindReciprocalBestHits(g1, g2, method: "protein_alignment", maxEValue: 1e-60).Items,
                Is.Empty, "E 1.2e-52 > 1e-60");
        });
    }

    // blastp 2.12.0 -use_sw_tback -evalue 2e-40, P1 vs Q1: reported with -comp_based_stats 2 (the blastp default), not
    // with 0 (the Karlin-Altschul significance cut-off of scores 367 and 361).
    [Test]
    public void FindReciprocalBestHits_CompositionBasedStatistics_DefaultsTo2AndIsPassedThrough()
    {
        const string p1 = "MSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGKLTLKFICTTGKLPVPWPTLVTTFSYGVQCFSRYPDHMKQ";
        const string q1 = "MSKGDELFTAVVPIMVELDADVNGYKFSVTGEGEADATYAKLTLRFICTSGKLPIPWPTMVTTFTYGVQSFSRYADHMKE";
        const string o1 = "MAHHHHHHVGTGSNDDDDKSPMGYRDPMSDNPRRWQWCCNNAPLLQRSTAVWYHIKMFEDCPQNGA";
        var g1 = new[] { Gene("p1", "G1", p1) };
        var g2 = new[] { Gene("q1", "G2", q1), Gene("o1", "G2", o1) };

        Assert.Multiple(() =>
        {
            Assert.That(AnalysisTools.FindReciprocalBestHits(g1, g2, method: "protein_alignment", maxEValue: 2e-40).Items,
                Has.Length.EqualTo(1));
            Assert.That(AnalysisTools.FindReciprocalBestHits(g1, g2, method: "protein_alignment", maxEValue: 2e-40,
                compositionBasedStatistics: 0).Items, Is.Empty);
            Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.FindReciprocalBestHits(
                g1, g2, method: "protein_alignment", compositionBasedStatistics: 4));
        });
    }

    // 5-mer sets of the two sequences: 6 shared of 11 each => Jaccard 6/16, coverage 6/11.
    [Test]
    public void FindReciprocalBestHits_MinCoverage_IsPassedThrough()
    {
        var g1 = new[] { Gene("a1", "G1", "AAAAACCCCCGGGGG") };
        var g2 = new[] { Gene("b1", "G2", "AAAAACCCCCTTTTT") };

        Assert.Multiple(() =>
        {
            Assert.That(AnalysisTools.FindReciprocalBestHits(g1, g2).Items, Has.Length.EqualTo(1));
            Assert.That(AnalysisTools.FindReciprocalBestHits(g1, g2, minCoverage: 0.6).Items, Is.Empty);
        });
    }

    // NCBI BLAST+ 2.12.0 blastn -task blastn: g1 vs h1 155/180 identities, E 4.64e-59; g2 vs the reverse strand of h2
    // 141/150, E 4.08e-65. The CAG-repeat pair (54/54, E 5.4e-26) is found only with -dust no.
    [Test]
    public void FindReciprocalBestHits_NucleotideAlignmentMethod_EqualsBlastn()
    {
        const string g1 =
            "TCATACGGAGGTATATGTACATGAAAAGCGATTGGTACATGACTGATATTTTGACGTCTACACTATTGACGACATTTTGACTTAAATACCTACTAAATAG" +
            "CTGGCCTAGCCCAGAAAATGGTATCCCGTATCCTTTCTTTTTCGTGGCTCGGGCAGACTATGGGAAGGGTCATAGGTAGA";
        const string g2 =
            "CGTAGACTTAAATATTTTGTGGAGTCGACGTCCAGTCGGAGAGTCGCGAGTACAAGTGCCATCGCAACCGGGTTGTGCTTCTCTAGTCTGAACTGGTCAC" +
            "TACCCATCTACAGGCAGATCGCAAGCCGTGGGTAGGGATTCTAGAAGGCA";
        const string h1 =
            "TCATACGGTGATATATGTAAGTGAAAAGCGATTGGTACATGACCGATATTTTGACGTCTCCACTATTGACCACAGTCTCACTTTAATACCTATTATATAG" +
            "CTGGCCCAGCCCAGAAAATGGTATCCCGTCTCCTTTCTGTTACGCACGGGCACACTTTGGGTGGGGTCATAGGTAGA";
        const string h2reversestrand =
            "TGCTTTCTAGGATCCCTACCCACGGCTTGAGATCTGCCTGTAGAGGGGTAGTGTCTAGTTCAGACTAGAGAAGCACAACCCGGTAGCGATGGCACTTGTA" +
            "CTCGCGACTCTCCGACTGGTCGTCGACTCAACAAAATATTTAAGTCTACG";
        const string l1 =
            "GAGTTGTGTAAGCTGCCTTAATGCCAGGCTCAGCGTGCGACGATATCTGAAAAGCGCTTGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGC" +
            "AGCAGCAGCAGCAGGAGAAGGACAAGCGTGACGATCGAGACCGTTCTGCTCCACAAGTAAACCTGGCTAAATAC";
        const string l2 =
            "TTCGCGTTTCAGAAGTGCCCAAATGAGCGTGGATACAATGCATGTGAGTGGATGGGGTACCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGC" +
            "AGCAGCAGCAGCAGTATTGCTATTAACCGAATGTCCGGCTGACCGCATATGAAGGTCCCCAGGGAATGAGTCGT";
        var genes1 = new[] { Gene("g1", "G1", g1), Gene("g2", "G1", g2) };
        var genes2 = new[] { Gene("h1", "G2", h1), Gene("h2", "G2", h2reversestrand) };

        var pairs = AnalysisTools.FindReciprocalBestHits(genes1, genes2, method: "nucleotide_alignment")
            .Items.OrderBy(p => p.Gene1Id).ToList();
        var low1 = new[] { Gene("l1", "G1", l1) };
        var low2 = new[] { Gene("l2", "G2", l2) };

        Assert.Multiple(() =>
        {
            Assert.That(pairs.Select(p => (p.Gene1Id, p.Gene2Id)), Is.EqualTo(new[] { ("g1", "h1"), ("g2", "h2") }));
            Assert.That(pairs[0].Identity, Is.EqualTo(155.0 / 180).Within(1e-12));
            Assert.That(pairs[1].AlignmentLength, Is.EqualTo(150));
            Assert.That(AnalysisTools.FindReciprocalBestHits(genes1, genes2, method: "nucleotide_alignment",
                maxEValue: 1e-60).Items.Single().Gene1Id, Is.EqualTo("g2"));
            // The shared repeat covers 54 of 174 nt (< 0.5), so the coverage gate is lowered for this pair.
            Assert.That(AnalysisTools.FindReciprocalBestHits(low1, low2, method: "nucleotide_alignment",
                minCoverage: 0.3).Items, Is.Empty);
            Assert.That(AnalysisTools.FindReciprocalBestHits(low1, low2, method: "nucleotide_alignment",
                minCoverage: 0.3, dust: false).Items, Has.Length.EqualTo(1));
        });
    }

    [Test]
    public void FindReciprocalBestHits_UnknownMethod_Throws()
        => Assert.Throws<ArgumentException>(() => AnalysisTools.FindReciprocalBestHits([], [], method: "blast"));
}
