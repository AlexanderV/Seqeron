using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

[TestFixture]
public class FindRibosomeBindingSitesTests
{
    // Mirrors GenomeAnnotator_Gene_Tests: minimal ORF = ATG + (aa-1)*3 A's + TAA.
    private static string CreateMinimalOrf(int aminoAcidCount = 100)
        => "ATG" + new string('A', (aminoAcidCount - 1) * 3) + "TAA";

    // Mirrors GenomeAnnotator_Gene_Tests.CreateSequenceWithSd: padding + SD + spacer + ORF.
    private static string CreateSequenceWithSd(string sdMotif, int distanceToStart, int orfLength = 100)
        => new string('C', 10) + sdMotif + new string('C', distanceToStart) + CreateMinimalOrf(orfLength);

    [Test]
    public void FindRibosomeBindingSites_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnnotationTools.FindRibosomeBindingSites(CreateSequenceWithSd("AGGAGG", 8)));
        Assert.Throws<ArgumentException>(() => AnnotationTools.FindRibosomeBindingSites(""));
        Assert.Throws<ArgumentException>(() => AnnotationTools.FindRibosomeBindingSites(null!));
    }

    [Test]
    public void FindRibosomeBindingSites_DetectsConsensusAggagg()
    {
        // Mirrors GenomeAnnotator_Gene_Tests.FindRibosomeBindingSites_DetectsConsensusAggagg.
        string sequence = CreateSequenceWithSd("AGGAGG", distanceToStart: 8, orfLength: 100);

        var result = AnnotationTools.FindRibosomeBindingSites(
            sequence, upstreamWindow: 20, minDistance: 4, maxDistance: 15);

        var aggagg = result.Sites.Single(s => s.Sequence == "AGGAGG");
        Assert.Multiple(() =>
        {
            // SD begins right after the 10-C padding.
            Assert.That(aggagg.Position, Is.EqualTo(10));
            // score = motif.Length / 6.0 (GenomeAnnotator.cs L389); AGGAGG -> 1.0.
            Assert.That(aggagg.Score, Is.EqualTo(1.0).Within(1e-9));
        });
    }

    [Test]
    public void FindRibosomeBindingSites_TooClose_FullConsensusFiltered()
    {
        // Mirrors FindRibosomeBindingSites_TooClose_NotDetected: AGGAGG at aligned spacing 2 (< minDistance=4).
        string sequence = CreateSequenceWithSd("AGGAGG", distanceToStart: 2, orfLength: 100);

        var result = AnnotationTools.FindRibosomeBindingSites(
            sequence, upstreamWindow: 20, minDistance: 4, maxDistance: 15);

        var fullConsensusAtInvalid = result.Sites.Where(s => s.Sequence == "AGGAGG" && s.Position == 10);
        Assert.That(fullConsensusAtInvalid.Count(), Is.EqualTo(0));
    }

    [Test]
    public void FindRibosomeBindingSites_AtMinDistance_Detected()
    {
        // Mirrors FindRibosomeBindingSites_AtMinDistance_Detected.
        string sequence = CreateSequenceWithSd("AGGAGG", distanceToStart: 4, orfLength: 100);

        var result = AnnotationTools.FindRibosomeBindingSites(
            sequence, upstreamWindow: 25, minDistance: 4, maxDistance: 15);

        Assert.That(result.Sites.Any(s => s.Sequence == "AGGAGG"), Is.True);
    }

    [Test]
    public void FindRibosomeBindingSites_ScoreMode_ValidatedAndDefaultIsMotifLength()
    {
        string sequence = CreateSequenceWithSd("AGGAGG", distanceToStart: 8);

        var def = AnnotationTools.FindRibosomeBindingSites(sequence);
        var explicitMode = AnnotationTools.FindRibosomeBindingSites(sequence, scoreMode: "motiflength");

        Assert.That(explicitMode.Sites.Select(s => (s.Position, s.Sequence, s.Score)), Is.EqualTo(def.Sites.Select(s => (s.Position, s.Sequence, s.Score))));
        Assert.Throws<ArgumentException>(() => AnnotationTools.FindRibosomeBindingSites(sequence, scoreMode: "Bogus"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.FindRibosomeBindingSites(sequence, scoreMode: "5"));
        // LogOdds trains on the input genome: < 20000 nt cannot be trained on.
        Assert.Throws<ArgumentException>(() => AnnotationTools.FindRibosomeBindingSites(sequence, scoreMode: "LogOdds").Sites.ToList());
    }

    [Test]
    public void FindRibosomeBindingSites_StrandBoth_DelegatesToBothStrandsMethodAndFindsReverseGene()
    {
        string forward = CreateSequenceWithSd("AGGAGG", distanceToStart: 8);
        string sequence = forward + new string('C', 30)
            + Seqeron.Genomics.Core.DnaSequence.GetReverseComplementString(forward);

        var expected = Seqeron.Genomics.Annotation.GenomeAnnotator.FindRibosomeBindingSitesBothStrands(sequence)
            .Select(t => (t.position, t.sequence, t.score, t.strand.ToString())).ToList();
        var actual = AnnotationTools.FindRibosomeBindingSites(sequence, strand: "both").Sites
            .Select(t => (t.Position, t.Sequence, t.Score, t.Strand!)).ToList();

        Assert.That(actual, Is.EqualTo(expected));
        Assert.That(actual.Select(a => a.Item4), Does.Contain("-").And.Contain("+"));
    }

    [Test]
    public void FindRibosomeBindingSites_DefaultStrand_IsForwardOnlyWithoutStrandField()
    {
        string forward = CreateSequenceWithSd("AGGAGG", distanceToStart: 8);
        string sequence = forward + new string('C', 30)
            + Seqeron.Genomics.Core.DnaSequence.GetReverseComplementString(forward);

        var def = AnnotationTools.FindRibosomeBindingSites(sequence);
        var explicitForward = AnnotationTools.FindRibosomeBindingSites(sequence, strand: "FORWARD");
        Assert.That(def.Sites, Is.EqualTo(explicitForward.Sites));
        Assert.That(def.Sites.Select(s => (s.Position, s.Sequence, s.Score)).ToList(),
            Is.EqualTo(Seqeron.Genomics.Annotation.GenomeAnnotator.FindRibosomeBindingSites(sequence).ToList()));
        Assert.That(def.Sites.All(s => s.Strand is null));
        Assert.That(System.Text.Json.JsonSerializer.Serialize(def.Sites[0]), Does.Not.Contain("Strand"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.FindRibosomeBindingSites(sequence, strand: "minus"));
    }

    [Test]
    public void FindRibosomeBindingSites_TranslationTable_RestrictsStartCodonsAndRejectsUnsupported()
    {
        // AGGAGG + 6 nt spacer + GTG + 40 x AAA + TAA: GTG is a start in table 11, not in Prodigal table 6 (ATG only).
        string sequence = "CCCCCCCCCC" + "AGGAGG" + "TTTTTT" + "GTG" + string.Concat(Enumerable.Repeat("AAA", 40)) + "TAA";
        Assert.That(AnnotationTools.FindRibosomeBindingSites(sequence).Sites, Is.Not.Empty);
        Assert.That(AnnotationTools.FindRibosomeBindingSites(sequence, translationTable: 6).Sites, Is.Empty);
        Assert.That(AnnotationTools.FindRibosomeBindingSites(sequence, strand: "both", translationTable: 6).Sites, Is.Empty);
        Assert.Throws<ArgumentException>(() => AnnotationTools.FindRibosomeBindingSites(sequence, translationTable: 7));
    }
}
