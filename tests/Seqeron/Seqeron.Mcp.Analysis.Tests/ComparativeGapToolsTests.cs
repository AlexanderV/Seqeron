using NUnit.Framework;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// MCP exposure of ComparativeGenomics features (B18 WP15): anchor pairs, ortholog methods, paralogs, homology
/// hits, InParanoid groups, compare_genomes parameters, reversal bounds and contig ANI. Expected values are
/// derived from the definitions (identical sequences, hand-built gene orders), not from the wrapper output.
/// </summary>
[TestFixture]
public class ComparativeGapToolsTests
{
    private const string Protein1 = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQ";
    private const string Protein2 = "GSSHHHHHHSSGLVPRGSHMASMTGGQQMGRDLYDDDDKDPTWCNHEFAGMLPYWCDNRTAEPWHQMNCFYDLGICRKM";

    private static GeneInput Protein(string id, string genome, string sequence) => new(id, genome, 0, sequence.Length, '+', sequence);

    private static GeneInput[] Genome(string prefix, string genomeId, int count) =>
        Enumerable.Range(0, count)
            .Select(i => new GeneInput($"{prefix}{i}", genomeId, i * 100, i * 100 + 50, '+'))
            .ToArray();

    [Test]
    public void FindSyntenicBlocks_AnchorPairs_AreManyToMany_AndVisualized()
    {
        var genome1 = Genome("g", "genome1", 7);
        // Two copies of the genome-1 segment on two chromosomes of genome 2: each gene has two partners.
        var genome2 = Genome("h", "chrA", 7).Concat(Genome("k", "chrB", 7)).ToArray();
        var pairs = Enumerable.Range(0, 7)
            .SelectMany(i => new[] { new GenePairInput($"g{i}", $"h{i}"), new GenePairInput($"g{i}", $"k{i}") })
            .ToArray();

        var result = AnalysisTools.FindSyntenicBlocks(genome1, genome2, anchorPairs: pairs, includeVisualization: true);

        Assert.Multiple(() =>
        {
            Assert.That(result.Items, Has.Length.EqualTo(2));
            Assert.That(result.Items.Select(b => b.GeneCount), Is.All.EqualTo(7));
            Assert.That(result.Items.Select(b => b.Genome2Id), Is.EquivalentTo(new[] { "chrA", "chrB" }));
            Assert.That(result.Visualization, Does.Contain("genome1:0-650 <=> chrA:0-650 [forward, 7 genes]"));
            Assert.Throws<ArgumentException>(() => AnalysisTools.FindSyntenicBlocks(genome1, genome2,
                new Dictionary<string, string> { ["g0"] = "h0" }, anchorPairs: pairs));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => AnalysisTools.FindSyntenicBlocks(genome1, genome2, anchorPairs: pairs, overlapWindow: -1));
        });
    }

    [Test]
    public void FindOrthologs_AlignmentMethod_PairsIdenticalProteins()
    {
        var g1 = new[] { Protein("a1", "G1", Protein1), Protein("a2", "G1", Protein2) };
        var g2 = new[] { Protein("b1", "G2", Protein1), Protein("b2", "G2", Protein2) };

        var pairs = AnalysisTools.FindOrthologs(g1, g2, method: "protein_alignment").Items;

        Assert.Multiple(() =>
        {
            Assert.That(pairs.Select(p => $"{p.Gene1Id}-{p.Gene2Id}"), Is.EquivalentTo(new[] { "a1-b1", "a2-b2" }));
            Assert.That(pairs.Select(p => p.Identity), Is.All.EqualTo(1.0).Within(1e-12));
            Assert.That(pairs.Select(p => p.AlignmentLength), Is.All.EqualTo(Protein1.Length).Or.EqualTo(Protein2.Length));
        });
    }

    [Test]
    public void FindParalogs_ReportsTheDuplicatedPairOnly()
    {
        var genes = new[]
        {
            Protein("p1", "G", "ACGTACGTTGCATGCA"), Protein("p2", "G", "ACGTACGTTGCATGCA"),
            Protein("p3", "G", "TTTTTTTTTTGGGGGG"),
        };

        var pairs = AnalysisTools.FindParalogs(genes).Items;

        Assert.Multiple(() =>
        {
            Assert.That(pairs, Has.Length.EqualTo(1));
            Assert.That(new[] { pairs[0].Gene1Id, pairs[0].Gene2Id }, Is.EquivalentTo(new[] { "p1", "p2" }));
            Assert.That(pairs[0].Identity, Is.EqualTo(1.0).Within(1e-12));
        });
    }

    [Test]
    public void SearchHomologyHits_FeedsReciprocalBestHits()
    {
        var g1 = new[] { Protein("a1", "G1", Protein1), Protein("a2", "G1", Protein2) };
        var g2 = new[] { Protein("b1", "G2", Protein1), Protein("b2", "G2", Protein2) };

        var forward = AnalysisTools.SearchHomologyHits(g1, g2).Items;
        var backward = AnalysisTools.SearchHomologyHits(g2, g1).Items;
        var self = forward.Single(h => h.QueryId == "a1" && h.SubjectId == "b1");
        var pairs = AnalysisTools.FindReciprocalBestHits(method: "hits", hits1To2: forward, hits2To1: backward).Items;

        Assert.Multiple(() =>
        {
            Assert.That(self.Identities, Is.EqualTo(Protein1.Length));
            Assert.That(self.AlignmentColumns, Is.EqualTo(Protein1.Length));
            Assert.That(self.QueryLength, Is.EqualTo(Protein1.Length));
            Assert.That(pairs.Select(p => $"{p.Gene1Id}-{p.Gene2Id}"), Is.EquivalentTo(new[] { "a1-b1", "a2-b2" }));
            Assert.Throws<ArgumentException>(() => AnalysisTools.FindReciprocalBestHits(method: "hits"));
            Assert.Throws<ArgumentException>(() => AnalysisTools.FindReciprocalBestHits(method: "kmer"));
            Assert.Throws<ArgumentException>(() => AnalysisTools.SearchHomologyHits(g1, g2, method: "x"));
        });
    }

    [Test]
    public void SearchAlgorithm_EveryValueFindsTheIdenticalProteins_AndHitsCarryCoordinates()
    {
        var g1 = new[] { Protein("a1", "G1", Protein1) };
        var g2 = new[] { Protein("b1", "G2", Protein1), Protein("b2", "G2", Protein2) };

        Assert.Multiple(() =>
        {
            foreach (var algorithm in new[] { "blastp_sw_tback", "blastp", "exhaustive" })
            {
                var hit = AnalysisTools.SearchHomologyHits(g1, g2, searchAlgorithm: algorithm).Items.First();
                Assert.That((hit.SubjectId, hit.QueryStart, hit.SubjectStart, hit.Identities),
                    Is.EqualTo(("b1", (int?)0, (int?)0, Protein1.Length)), algorithm);
                Assert.That(AnalysisTools.FindReciprocalBestHits(g1, g2, method: "protein_alignment", searchAlgorithm: algorithm)
                    .Items.Single().Gene2Id, Is.EqualTo("b1"), algorithm);
                Assert.That(AnalysisTools.FindInParanoidGroups(g1, g2, searchAlgorithm: algorithm)
                    .Items.Single().SeedB, Is.EqualTo("b1"), algorithm);
                Assert.That(AnalysisTools.CompareGenomes(g1, g2, orthologMethod: "alignment", searchAlgorithm: algorithm)
                    .Orthologs.Single().Gene2Id, Is.EqualTo("b1"), algorithm);
            }
            Assert.Throws<ArgumentException>(() => AnalysisTools.SearchHomologyHits(g1, g2, searchAlgorithm: "x"));
            Assert.Throws<ArgumentException>(() => AnalysisTools.FindInParanoidGroups(g1, g2, searchAlgorithm: "x"));
        });
    }

    [Test]
    public void SearchHomologyHits_Nucleotide_FindsTheIdenticalGene()
    {
        var gene = "ATGGCTAGCAAAGGAGAAGAACTTTTCACTGGAGTTGTCCCAATTCTTGTTGAATTAGATGGTGATGTTAATGG";
        var hits = AnalysisTools.SearchHomologyHits(
            [Protein("q", "G1", gene)], [Protein("s", "G2", gene)], method: "nucleotide", dust: false).Items;

        Assert.That(hits, Has.Length.EqualTo(1));
        Assert.That(hits[0].Identities, Is.EqualTo(gene.Length));
    }

    [Test]
    public void FindInParanoidGroups_IdenticalCopiesAreInParalogs()
    {
        // a1 and a2 are identical copies and both identical to b1: one group, both A members with confidence 1.
        var a = new[] { Protein("a1", "A", Protein1), Protein("a2", "A", Protein1) };
        var b = new[] { Protein("b1", "B", Protein1) };

        var groups = AnalysisTools.FindInParanoidGroups(a, b).Items;
        var fromHits = AnalysisTools.FindInParanoidGroups(a, b,
            hitsAB: AnalysisTools.SearchHomologyHits(a, b).Items,
            hitsBA: AnalysisTools.SearchHomologyHits(b, a).Items,
            hitsAA: AnalysisTools.SearchHomologyHits(a, a).Items,
            hitsBB: AnalysisTools.SearchHomologyHits(b, b).Items).Items;

        Assert.Multiple(() =>
        {
            foreach (var result in new[] { groups, fromHits })
            {
                Assert.That(result, Has.Length.EqualTo(1));
                Assert.That(result[0].MembersA.Select(m => m.GeneId), Is.EquivalentTo(new[] { "a1", "a2" }));
                Assert.That(result[0].MembersA.Select(m => m.Confidence), Is.All.EqualTo(1.0));
                Assert.That(result[0].MembersB.Select(m => m.GeneId), Is.EqualTo(new[] { "b1" }));
            }

            Assert.Throws<ArgumentException>(() => AnalysisTools.FindInParanoidGroups(a, b, hitsAB: []));
        });
    }

    [Test]
    public void CompareGenomes_SyntenyEValueAndSuppliedPairs()
    {
        var genome1 = Genome("g", "genome1", 6);
        var genome2 = Genome("h", "genome2", 6);
        var pairs = Enumerable.Range(0, 6).Select(i => new OrthologPairInput($"g{i}", $"h{i}")).ToArray();

        var strict = AnalysisTools.CompareGenomes(genome1, genome2, orthologMethod: "pairs", orthologPairs: pairs);
        // MCScanX: 6 collinear anchors have E = 1.5e-4.
        var relaxed = AnalysisTools.CompareGenomes(genome1, genome2, orthologMethod: "pairs", orthologPairs: pairs,
            syntenyMaxEValue: 1e-3);

        Assert.Multiple(() =>
        {
            Assert.That(strict.ConservedGenes, Is.EqualTo(6));
            Assert.That(strict.SyntenicBlocks, Is.Empty);
            Assert.That(strict.OverallSynteny, Is.Zero);
            Assert.That(relaxed.SyntenicBlocks, Has.Length.EqualTo(1));
            Assert.That(relaxed.SyntenicBlocks[0].Identity, Is.Null);
            Assert.That(relaxed.OverallSynteny, Is.EqualTo(1.0));
            Assert.Throws<ArgumentException>(
                () => AnalysisTools.CompareGenomes(genome1, genome2, orthologMethod: "pairs"));
            Assert.Throws<ArgumentException>(
                () => AnalysisTools.CompareGenomes(genome1, genome2, orthologPairs: pairs));
        });
    }

    [Test]
    public void CompareGenomes_MaxGapSplitsBlocks()
    {
        // 14 collinear anchors with three unmatched genes between the 7th and the 8th in genome 2.
        var genome1 = Genome("g", "genome1", 14);
        var genome2 = Genome("h", "genome2", 17);
        var pairs = Enumerable.Range(0, 14)
            .Select(i => new OrthologPairInput($"g{i}", $"h{(i < 7 ? i : i + 3)}", Identity: 1.0))
            .ToArray();

        var joined = AnalysisTools.CompareGenomes(genome1, genome2, orthologMethod: "pairs", orthologPairs: pairs);
        var split = AnalysisTools.CompareGenomes(genome1, genome2, orthologMethod: "pairs", orthologPairs: pairs,
            maxGap: 0, syntenyMaxEValue: 1e9);

        Assert.Multiple(() =>
        {
            Assert.That(joined.SyntenicBlocks.Select(b => b.GeneCount), Is.EqualTo(new[] { 14 }));
            Assert.That(joined.SyntenicBlocks[0].Identity, Is.EqualTo(1.0));
            Assert.That(split.SyntenicBlocks.Select(b => b.GeneCount), Is.EqualTo(new[] { 7, 7 }));
        });
    }

    [Test]
    public void ReversalDistance_BoundsOnly()
    {
        // [1,2,3] -> [3,2,1] is one reversal; two breakpoints give ceil(2/2) = 1.
        var bounds = AnalysisTools.ReversalDistance([1, 2, 3], [3, 2, 1], boundsOnly: true);

        Assert.Multiple(() =>
        {
            Assert.That(bounds.Distance, Is.EqualTo(1));
            Assert.That(bounds.LowerBound, Is.EqualTo(1));
            Assert.That(bounds.UpperBound, Is.EqualTo(1));
            Assert.That(bounds.IsExact, Is.True);
            Assert.That(bounds.BreakpointLowerBound, Is.EqualTo(1));
            Assert.That(AnalysisTools.ReversalDistance([1, 2, 3], [3, 2, 1]).LowerBound, Is.Null);
            Assert.Throws<ArgumentException>(() => AnalysisTools.ReversalDistance([1, 2], [2, 1], maxSearchNodes: 5));
            Assert.Throws<ArgumentException>(
                () => AnalysisTools.ReversalDistance([1, 2], [2, 1], signed: true, boundsOnly: true));
        });
    }

    [Test]
    public void CalculateAni_Contigs()
    {
        var random = new Random(1);
        string Contig() => new(Enumerable.Range(0, 1020).Select(_ => "ACGT"[random.Next(4)]).ToArray());
        string first = Contig(), second = Contig();

        Assert.Multiple(() =>
        {
            // Every fragment occurs exactly in the other genome, whatever the contig order.
            Assert.That(AnalysisTools.CalculateAni(genome1Contigs: [first, second], genome2Contigs: [second, first]).Ani,
                Is.EqualTo(1.0).Within(1e-12));
            Assert.That(AnalysisTools.CalculateAni(genome1Contigs: [first, second], genome2Contigs: [second, first],
                reciprocal: true).Ani, Is.EqualTo(1.0).Within(1e-12));
            Assert.That(AnalysisTools.CalculateAni(first, genome2Contigs: [second, first]).Ani,
                Is.EqualTo(1.0).Within(1e-12));
            Assert.Throws<ArgumentException>(() => AnalysisTools.CalculateAni(first, genome1Contigs: [first],
                genome2Sequence: second));
        });
    }
}
