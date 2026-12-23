using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

/// <summary>Regressions of the guard defects found by <see cref="MiRnaToolDelegationTests"/> (B13 F57).</summary>
[TestFixture]
public class MiRnaToolGuardTests
{
    // A minLoopSize no hairpin can satisfy means "no pair": the folder's minLoopSize + 2 overflowed to IndexOutOfRange.
    [TestCase(int.MaxValue)]
    [TestCase(int.MaxValue - 1)]
    [TestCase(1000)]
    public void HugeMinLoopSize_MeansNoPairs(int minLoop)
    {
        string s = MiRnaTestSequences.Mir21;
        Assert.Multiple(() =>
        {
            Assert.That(AnnotationTools.AssessHairpinByMfe(s, 0.85, minLoop).Found, Is.False);
            Assert.That(AnnotationTools.FindPreMiRnaHairpinsByMfe(s, 55, 70, 0.85, minLoop).Hairpins, Is.Empty);
            Assert.That(AnnotationTools.CalculateRandfoldPValue(s, 2, 1, minLoop).FreeEnergy, Is.Zero);
            Assert.That(AnnotationTools.ClassifyPreMiRna(s, 0.5, minLoop).Features!.StemBasePairs, Is.Zero);
            Assert.That(AnnotationTools.ClassifyPreMiRnaTripletSvm(s, null, 22, minLoop).Found, Is.False);
            Assert.That(AnnotationTools.ClassifyPreMiRnaMiPred(s, 1, 2, minLoop).IsHairpinLike, Is.False);
            Assert.That(AnnotationTools.ClassifyPreMiRnaMicroPred(s, null, 1, 2, minLoop).Found, Is.False);
        });
    }

    [Test]
    public void NullMiRnaEntry_IsAnArgumentError()
    {
        var ok = AnnotationTools.CreateMiRna("let-7a", MiRnaTestSequences.Let7a).MiRna;
        var list = new List<MiRnaDto> { ok, null! };
        Assert.That(() => AnnotationTools.GroupBySeedFamily(list), Throws.InstanceOf<ArgumentException>());
        Assert.That(() => AnnotationTools.FindSimilarMiRnas(ok, list), Throws.InstanceOf<ArgumentException>());
    }
}
