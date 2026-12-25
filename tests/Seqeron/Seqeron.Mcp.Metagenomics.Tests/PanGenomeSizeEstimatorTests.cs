using NUnit.Framework;
using Seqeron.Mcp.Metagenomics.Tools;

namespace Seqeron.Mcp.Metagenomics.Tests;

// fit_core_new_gene_decay, chao_pan_genome_size, binomial_mixture_estimate wrap PanGenomeAnalyzer
// (reference values of the estimators: PanGenomeAnalyzer_SizeEstimators_Tests).
[TestFixture]
public class PanGenomeSizeEstimatorTests
{
    private const string Core = "ATGCGATCGATCGATCGATCGATCGATCGA";
    private const string A = "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAA";
    private const string B = "CCCCCCCCCCCCCCCCCCCCCCCCCCCCCC";

    private static GenomeInput Genome(string id, params string[] sequences)
        => new(id, sequences.Select((s, i) => new GeneInput($"{id}_{i}", s)).ToList());

    // Occupancies: Core 4, A 2, B 1.
    private static GenomeInput[] Genomes() => new[]
    {
        Genome("g1", Core, A), Genome("g2", Core, A), Genome("g3", Core, B), Genome("g4", Core),
    };

    [Test]
    public void FitCoreNewGeneDecay_Binding_ReturnsMeanCurves()
    {
        var model = MetagenomicsTools.FitCoreNewGeneDecay(Genomes());

        // core(n) = 1 + C(2,n)/C(4,n) for A plus C(1,n)/C(4,n) for B: n=1 -> 1.75, n=2 -> 1+1/6.
        Assert.That(model.CoreGenes.MeanCurve, Is.EqualTo(new[] { 1.75, 7.0 / 6, 1.0, 1.0 }).Within(1e-12));
        Assert.That(model.NewGenes.FirstGenomeCount, Is.EqualTo(2));
        Assert.That(model.NewGenes.MeanCurve.Count, Is.EqualTo(3));

        var empty = MetagenomicsTools.FitCoreNewGeneDecay(System.Array.Empty<GenomeInput>());
        Assert.That(empty.CoreGenes.Converged, Is.False);
        Assert.That(empty.CoreGenes.Asymptote, Is.Null);
    }

    [Test]
    public void ChaoPanGenomeSize_Binding_MatchesFormula()
    {
        // S = 3, y1 = 1, y2 = 1 -> round(3 + 1/2) = 4 (R round half to even).
        Assert.That(MetagenomicsTools.ChaoPanGenomeSize(Genomes()).PanGenomeSize, Is.EqualTo(4));
    }

    [Test]
    public void BinomialMixtureEstimate_Binding_ReturnsOneModelPerK()
    {
        var result = MetagenomicsTools.BinomialMixtureEstimate(Genomes(), componentCounts: new[] { 2, 3 });

        Assert.That(result.Models.Select(m => m.ComponentCount), Is.EqualTo(new[] { 2, 3 }));
        Assert.That(result.Best.Bic, Is.EqualTo(result.Models.Min(m => m.Bic)));
    }
}
