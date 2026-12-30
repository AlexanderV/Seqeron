// R6-A8 (B15 round 6): residue upper-casing is ASCII-only (SequenceCase.ToUpperAscii), as F6 / F20 fixed for the first sites.
// char.ToUpperInvariant('\u017f') is 'S' (Python str.upper() folds it too, so the metapredict / DynaMine references would read it as serine);
// the library convention treats every non-ASCII residue as an unknown letter, never as a standard one.

using Seqeron.Genomics.Analysis;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
[Category("Unit")]
public class DisorderPredictor_NonAsciiResidue_Tests
{
    private const string LongS = "\u017f";

    [Test]
    public void FoldIndex_LongS_IsRejected_NotSerine()
    {
        Assert.That(DisorderPredictor.PredictFoldIndex("ACDSK", 3).Scores, Has.Length.EqualTo(5));
        Assert.That(() => DisorderPredictor.PredictFoldIndex("ACD" + LongS + "K", 3), NUnit.Framework.Throws.InstanceOf<ArgumentException>().With.Message.Contains("Invalid amino acid"));
    }

    [Test]
    public void DynaMine_LongS_IsUnknownResidue_NotSerine()
    {
        var unknown = DisorderPredictor.PredictDynaMine("MKTAYIAKQRQ" + "X" + "FVKSHFSRQ").Values;
        var longS = DisorderPredictor.PredictDynaMine("MKTAYIAKQRQ" + LongS + "FVKSHFSRQ").Values;
        var serine = DisorderPredictor.PredictDynaMine("MKTAYIAKQRQ" + "S" + "FVKSHFSRQ").Values;
        Assert.That(longS, Is.EqualTo(unknown));
        Assert.That(longS, Is.Not.EqualTo(serine));
    }

    [Test]
    public void IsUnstruct_LongS_IsUnknownResidue_NotSerine()
    {
        var unknown = DisorderPredictor.PredictIsUnstruct("MKTAYIAKQRQ" + "X" + "FVKSHFSRQ").Probabilities;
        var longS = DisorderPredictor.PredictIsUnstruct("MKTAYIAKQRQ" + LongS + "FVKSHFSRQ").Probabilities;
        var serine = DisorderPredictor.PredictIsUnstruct("MKTAYIAKQRQ" + "S" + "FVKSHFSRQ").Probabilities;
        Assert.That(longS, Is.EqualTo(unknown));
        Assert.That(longS, Is.Not.EqualTo(serine));
    }

    [Test]
    public void Ronn_LongS_IsRejected_NotSerine()
    {
        string seq = new string('A', 10) + "S" + new string('K', 10);
        Assert.That(() => DisorderPredictor.PredictRonn(seq), NUnit.Framework.Throws.Nothing);
        Assert.That(() => DisorderPredictor.PredictRonn(seq.Replace("S", LongS)), NUnit.Framework.Throws.InstanceOf<ArgumentException>().With.Message.Contains("cannot read"));
    }
}
