using NUnit.Framework;
using Seqeron.Mcp.Metagenomics.Tools;

namespace Seqeron.Mcp.Metagenomics.Tests;

/// <summary>
/// MCP exposure of PanGenomeAnalyzer features (B18 WP15): clustering options on the pan-genome tools,
/// presence/absence input, all-genome core alignment and align_gene_sequences. Expected values follow from the
/// definitions (cd-hit-est strands, Chao formula, parsimony-informative sites), not from the wrapper output.
/// </summary>
[TestFixture]
public class PanGenomeGapToolsTests
{
    private const string Gene = "ATGGCTAGCAAAGGAGAAGAACTTTTCACTGGAGTTGTCC";
    private const string ReverseComplement = "GGACAACTCCAGTGAAAAGTTCTTCTCCTTTGCTAGCCAT";

    private static GenomeInput Genome(string id, string geneId, string sequence)
        => new(id, new[] { new GeneInput(geneId, sequence) });

    private static PresenceAbsenceRowInput Row(string genome, params string[] present)
        => new(genome, new[] { "c1", "c2", "c3", "c4" }
            .Select(c => new GenePresenceItem(c, present.Contains(c))).ToList());

    // c1 in 3 genomes, c4 in 2, c2 and c3 in 1: S = 4, y1 = 2, y2 = 1, Chao = 4 + 4/2 = 6.
    private static PresenceAbsenceRowInput[] Matrix() =>
        new[] { Row("g1", "c1", "c2", "c4"), Row("g2", "c1", "c3", "c4"), Row("g3", "c1") };

    [Test]
    public void ConstructPanGenome_CompareBothStrands()
    {
        var genomes = new[] { Genome("g1", "a", Gene), Genome("g2", "b", ReverseComplement) };

        Assert.Multiple(() =>
        {
            Assert.That(MetagenomicsTools.ConstructPanGenome(genomes).Statistics.CoreGeneCount, Is.EqualTo(1));
            var given = MetagenomicsTools.ConstructPanGenome(genomes, compareBothStrands: false).Statistics;
            Assert.That(given.CoreGeneCount, Is.Zero);
            Assert.That(given.UniqueGeneCount, Is.EqualTo(2));
            Assert.Throws<ArgumentException>(() => MetagenomicsTools.ConstructPanGenome(genomes, sequenceType: "rna"));
        });
    }

    [Test]
    public void SizeEstimators_AcceptPresenceAbsence()
    {
        Assert.Multiple(() =>
        {
            Assert.That(MetagenomicsTools.ChaoPanGenomeSize(presenceAbsence: Matrix()).PanGenomeSize, Is.EqualTo(6));
            Assert.That(MetagenomicsTools.FitHeapsLaw(presenceAbsence: Matrix()).Alpha, Is.GreaterThan(0));
            Assert.That(MetagenomicsTools.FitCoreNewGeneDecay(presenceAbsence: Matrix()).CoreGenes.MeanCurve,
                Is.EqualTo(new[] { 7.0 / 3.0, 4.0 / 3.0, 1.0 }).Within(1e-12)); // mean core size over all 1-, 2- and 3-genome sets
            Assert.That(MetagenomicsTools.BinomialMixtureEstimate(presenceAbsence: Matrix(), componentCounts: new[] { 2 })
                .Models, Has.Count.EqualTo(1));
            Assert.Throws<ArgumentException>(() => MetagenomicsTools.ChaoPanGenomeSize());
            Assert.Throws<ArgumentException>(() => MetagenomicsTools.ChaoPanGenomeSize(
                new[] { Genome("g1", "a", Gene) }, presenceAbsence: Matrix()));
        });
    }

    [Test]
    public void CoreGenomeAlignment_WithoutGenomeId_ReturnsAllRows()
    {
        var genomes = new[] { Genome("g1", "a", Gene), Genome("g2", "b", Gene) };
        var clusters = MetagenomicsTools.ClusterGenes(genomes).Items;

        var all = MetagenomicsTools.CoreGenomeAlignment(genomes, clusters);

        Assert.Multiple(() =>
        {
            Assert.That(all.Rows!.Select(r => (r.GenomeId, r.Alignment)),
                Is.EquivalentTo(new[] { ("g1", Gene), ("g2", Gene) }));
            Assert.That(MetagenomicsTools.CoreGenomeAlignment(genomes, clusters, "g1").Result, Is.EqualTo(Gene));
        });
    }

    [Test]
    public void AlignGeneSequences_AlignsAndCountsInformativeSites()
    {
        var gapped = MetagenomicsTools.AlignGeneSequences(new[] { "AAAACCCCGGGG", "AAAAGGGG" });
        // One column with two states, each in two sequences.
        var informative = MetagenomicsTools.AlignGeneSequences(
            new[] { "ACGTACGTAC", "ACGTACGTAC", "ACGAACGTAC", "ACGAACGTAC" }, alignedInput: true);

        Assert.Multiple(() =>
        {
            Assert.That(gapped.Aligned, Is.EqualTo(new[] { "AAAACCCCGGGG", "AAAA----GGGG" }));
            Assert.That(gapped.ParsimonyInformativeSites, Is.Zero);
            Assert.That(informative.ParsimonyInformativeSites, Is.EqualTo(1));
            Assert.Throws<ArgumentException>(
                () => MetagenomicsTools.AlignGeneSequences(new[] { "AC", "A" }, alignedInput: true));
        });
    }
}
