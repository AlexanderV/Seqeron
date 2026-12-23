using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

[TestFixture]
public class PredictImprintedGenesTests
{
    private static List<ImprintedGeneInputDto> Genes() =>
        new()
        {
            new ImprintedGeneInputDto("IGF2", 1000, 2000, 0.9, 0.1),  // diff 0.8 -> imprinted
            new ImprintedGeneInputDto("BALANCED", 3000, 4000, 0.5, 0.5), // diff 0 -> excluded
        };

    [Test]
    public void PredictImprintedGenes_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnnotationTools.PredictImprintedGenes(Genes()));
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.PredictImprintedGenes(null!));
    }

    [Test]
    public void PredictImprintedGenes_Binding_InvokesSuccessfully()
    {
        // Default criterion Akbari2022Delta: |maternal-paternal| > 0.20 (eLife 2022). IGF2: diff=0.8 -> included.
        // origin = maternal>paternal -> "Maternal"; ImprintingScore = |Δ| = 0.8; HasDMR = criterion passed.
        var result = AnnotationTools.PredictImprintedGenes(Genes());

        Assert.That(result.Imprinted, Has.Count.EqualTo(1));
        Assert.Multiple(() =>
        {
            Assert.That(result.Imprinted[0].GeneId, Is.EqualTo("IGF2"));
            Assert.That(result.Imprinted[0].Start, Is.EqualTo(1000));
            Assert.That(result.Imprinted[0].End, Is.EqualTo(2000));
            Assert.That(result.Imprinted[0].ParentalOrigin, Is.EqualTo("Maternal"));
            Assert.That(result.Imprinted[0].ImprintingScore, Is.EqualTo(0.8).Within(1e-9));
            Assert.That(result.Imprinted[0].HasDMR, Is.True);
        });
    }

    [Test]
    public void PredictImprintedGenes_PaternalOriginAndNoDmr()
    {
        // Paternal higher, |Δ| = 0.45 > 0.20 (Akbari 2022): HasDMR = criterion passed, score = |Δ|.
        var genes = new List<ImprintedGeneInputDto>
        {
            new ImprintedGeneInputDto("PEG", 10, 20, 0.1, 0.55),
        };
        var sourced = AnnotationTools.PredictImprintedGenes(genes).Imprinted.Single();
        Assert.Multiple(() =>
        {
            Assert.That(sourced.ParentalOrigin, Is.EqualTo("Paternal"));
            Assert.That(sourced.HasDMR, Is.True);
            Assert.That(sourced.ImprintingScore, Is.EqualTo(0.45).Within(1e-9));
        });
        // The retired 'Legacy' criterion (0.4 cut-off, relative score) is no longer accepted (R2-A7.2).
        Assert.Throws<ArgumentException>(() => AnnotationTools.PredictImprintedGenes(genes, criterion: "Legacy"));
    }

    [Test]
    public void PredictImprintedGenes_RejectsOutOfDomainInput()
    {
        Assert.Throws<ArgumentException>(() => AnnotationTools.PredictImprintedGenes(Genes(), criterion: "nope"));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.PredictImprintedGenes(
            new List<ImprintedGeneInputDto> { new("X", 0, 1, 1.5, 0.1) }));
    }

    [Test]
    public void PredictImprintedGenes_Court2014_NeedsProbeCount_AndThreshold()
    {
        var genes = new List<ImprintedGeneInputDto>
        {
            new("OK", 0, 10, 0.875, 0.5, ProbeCount: 3),                         // Δ 0.375 > 0.3, 3 probes
            new("FEWPROBES", 0, 10, 0.875, 0.5, ProbeCount: 2),
            new("SMALLDELTA", 0, 10, 0.75, 0.5, ProbeCount: 8),                  // Δ 0.25 ≤ 0.3
            new("NORMALOUT", 0, 10, 0.875, 0.25, ProbeCount: 4, NormalMethylation: 0.9)
        };
        var result = AnnotationTools.PredictImprintedGenes(genes, criterion: "Court2014");
        Assert.That(result.Imprinted.Select(g => g.GeneId), Is.EqualTo(new[] { "OK" }));
        Assert.That(result.Imprinted[0].ImprintingScore, Is.EqualTo(0.375));
        Assert.Throws<ArgumentException>(() => AnnotationTools.PredictImprintedGenes(Genes(), criterion: "Court2014"));   // probeCount missing
    }
}
