using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

[TestFixture]
public class CalculateConservationTests
{
    private static ConservationPositionInputDto Pos(string alleles) => new("chr1", 100, alleles);

    private const string Tree = "((hg:0.1,mm:0.3):0.05,(dog:0.2,cow:0.15):0.06,chk:0.8);";

    private static CalculateConservationResult Score(string alleles) =>
        AnnotationTools.CalculateConservation(new List<ConservationPositionInputDto> { Pos(alleles) }, Tree);

    [Test]
    public void CalculateConservation_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => Score("AAAAA"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.CalculateConservation(null!, Tree));
        Assert.Throws<ArgumentException>(() => AnnotationTools.CalculateConservation(
            new List<ConservationPositionInputDto>(), Tree));
        Assert.Throws<ArgumentException>(() => AnnotationTools.CalculateConservation(
            new List<ConservationPositionInputDto> { Pos("AAAAA") }));
    }

    [Test]
    public void CalculateConservation_MatchesLibraryModel()
    {
        var conserved = Score("AAAAA").Scores[0];
        var variable = Score("AGATC").Scores[0];

        Assert.Multiple(() =>
        {
            Assert.That(conserved.PhyloP, Is.GreaterThan(0));
            Assert.That(conserved.Gerp, Is.EqualTo(0.1 + 0.3 + 0.05 + 0.2 + 0.15 + 0.06 + 0.8).Within(1e-6));
            Assert.That(conserved.ConservedSpeciesCount, Is.EqualTo(5));
            Assert.That(variable.PhyloP, Is.LessThan(0));
            Assert.That(variable.PhastCons, Is.LessThan(conserved.PhastCons));
        });
    }

    [Test]
    public void CalculateConservation_MissingData_ZeroScores()
    {
        var s = Score("NNNNN").Scores[0];
        Assert.Multiple(() =>
        {
            Assert.That(s.PhyloP, Is.EqualTo(0.0));
            Assert.That(s.PhastCons, Is.EqualTo(0.0));
            Assert.That(s.Gerp, Is.EqualTo(0.0));
        });
    }
}
