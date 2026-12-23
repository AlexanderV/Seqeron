using NUnit.Framework;
using Seqeron.Genomics.Annotation;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

[TestFixture]
public class ClassifyPreMiRnaMicroPredTests
{
    [Test]
    public void ClassifyPreMiRnaMicroPred_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => AnnotationTools.ClassifyPreMiRnaMicroPred(""));
        Assert.Throws<ArgumentException>(() => AnnotationTools.ClassifyPreMiRnaMicroPred(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.ClassifyPreMiRnaMicroPred(MiRnaTestSequences.Mir21, null, 1, 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.ClassifyPreMiRnaMicroPred(MiRnaTestSequences.Mir21, null, 1, 10001));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.ClassifyPreMiRnaMicroPred(MiRnaTestSequences.Mir21, null, 1, 5, -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.ClassifyPreMiRnaMicroPred(new string('G', 251), null, 1, 5));
    }

    [Test]
    public void ClassifyPreMiRnaMicroPred_Binding_MatchesLibrary()
    {
        var r = AnnotationTools.ClassifyPreMiRnaMicroPred(MiRnaTestSequences.Mir21, null, 7, 30);
        var lib = MiRnaAnalyzer.ClassifyPreMiRnaMicroPred(MiRnaTestSequences.Mir21, null, new Random(7), 30)!.Value;
        Assert.Multiple(() =>
        {
            Assert.That(r.Found, Is.True);
            Assert.That(r.DotBracket, Is.EqualTo(lib.DotBracket));
            Assert.That(r.FreeEnergy, Is.EqualTo(lib.FreeEnergy));
            Assert.That(r.Features, Is.EqualTo(lib.Features));
            Assert.That(r.ScaledFeatures, Is.EqualTo(lib.ScaledFeatures));
            Assert.That(r.DecisionValue, Is.EqualTo(lib.DecisionValue));
            Assert.That(r.IsPreMiRna, Is.EqualTo(lib.IsPreMiRna));
            Assert.That(r.Features, Has.Count.EqualTo(MiRnaAnalyzer.MicroPredFeatureCount));
            Assert.That(r.Seed, Is.EqualTo(7));
            Assert.That(r.ShuffleCount, Is.EqualTo(30));
        });
    }

    [Test]
    public void ClassifyPreMiRnaMicroPred_PackageQuirkFlagAndGivenStructure_AreForwarded()
    {
        string db = MiRnaAnalyzer.ClassifyPreMiRnaMicroPred(MiRnaTestSequences.Mir21, null, new Random(1), 5)!.Value.DotBracket;
        var a = AnnotationTools.ClassifyPreMiRnaMicroPred(MiRnaTestSequences.Mir21, db, 1, 5);
        var b = AnnotationTools.ClassifyPreMiRnaMicroPred(MiRnaTestSequences.Mir21, db, 1, 5, 3, true);
        Assert.That(b.Features, Is.EqualTo(a.Features));
        Assert.That(b.DecisionValue, Is.Not.EqualTo(a.DecisionValue));
        Assert.That(b.DecisionValue, Is.EqualTo(MiRnaAnalyzer.MicroPredDecisionValue(a.Features!, true)).Within(1e-9));
    }

    [Test]
    public void ClassifyPreMiRnaMicroPred_NothingLeftAfterCleanUp_NotFound()
    {
        var r = AnnotationTools.ClassifyPreMiRnaMicroPred("NNNN--");
        Assert.Multiple(() =>
        {
            Assert.That(r.Found, Is.False);
            Assert.That(r.Features, Is.Null);
        });
    }
}
