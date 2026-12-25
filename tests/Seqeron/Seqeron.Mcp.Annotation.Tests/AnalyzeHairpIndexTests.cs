using NUnit.Framework;
using Seqeron.Genomics.Annotation;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

[TestFixture]
public class AnalyzeHairpIndexTests
{
    // Same hand-derived hairpin as MiRnaAnalyzer_HairpIndex_Tests.PerfectStem (1-based: tail 1..10, 20-nt arm 11..30, loop 31..36, arm 37..56, tail 57..76).
    private static (string Seq, string Fold) PerfectStem()
    {
        string arm5 = "GCAUCGGCAUGCCGAUCGAU";
        string rc = new(arm5.Reverse().Select(c => c switch { 'A' => 'U', 'U' => 'A', 'G' => 'C', _ => 'G' }).ToArray());
        string seq = "AAAAAAAAAU" + arm5 + "GUGAAA" + rc + "AAAACAACAAAAAAAAAAAA";
        return (seq, new string('.', 10) + new string('(', 20) + "......" + new string(')', 20) + new string('.', 20));
    }

    [Test]
    public void AnalyzeHairpIndex_Schema_ValidatesCorrectly()
    {
        var (seq, fold) = PerfectStem();
        Assert.DoesNotThrow(() => AnnotationTools.AnalyzeHairpIndex(seq, fold));
        Assert.Throws<ArgumentException>(() => AnnotationTools.AnalyzeHairpIndex("", fold));
        Assert.Throws<ArgumentException>(() => AnnotationTools.AnalyzeHairpIndex(null!, fold));
        Assert.Throws<ArgumentException>(() => AnnotationTools.AnalyzeHairpIndex(seq + "X", null), "character outside A/C/G/U/T");
        Assert.Throws<ArgumentException>(() => AnnotationTools.AnalyzeHairpIndex(seq, fold[..^1]), "length mismatch");
        Assert.Throws<ArgumentException>(() => AnnotationTools.AnalyzeHairpIndex(seq, new string('(', seq.Length)), "unbalanced");
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.AnalyzeHairpIndex(new string('A', 1001)), "fold cap");
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.AnalyzeHairpIndex(new string('A', 10001), new string('.', 10001)), "hard cap");
        Assert.DoesNotThrow(() => AnnotationTools.AnalyzeHairpIndex(new string('A', 1001), new string('.', 1001)), "supplied structure allows more");
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.AnalyzeHairpIndex(seq, fold, largeBubble: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.AnalyzeHairpIndex(seq, fold, minStemLength: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.AnalyzeHairpIndex(seq, fold, cactusBreak: -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.AnalyzeHairpIndex(seq, fold, superBubble: int.MaxValue));
        Assert.DoesNotThrow(() => AnnotationTools.AnalyzeHairpIndex(seq, fold, cactusBreak: 0));
    }

    [Test]
    public void AnalyzeHairpIndex_Binding_PerfectStem_AllFeatures()
    {
        var (seq, fold) = PerfectStem();
        var r = AnnotationTools.AnalyzeHairpIndex(seq, fold);
        var h = r.Hairpins.Single();
        Assert.Multiple(() =>
        {
            Assert.That(r.HairpinCount, Is.EqualTo(1));
            Assert.That((h.ApicalLoopStart, h.ApicalLoopEnd, h.LoopSize), Is.EqualTo((29, 36, 6)));
            Assert.That((h.Stem5Length, h.Stem3Length, h.StemLength), Is.EqualTo((20, 20, 20)));
            Assert.That((h.BasalJunction5, h.BasalJunction3), Is.EqualTo((10, 55)));
            Assert.That(h.HasApicalUgug && h.HasApicalUgu && h.HasBasalUg, Is.True);
            Assert.That(h.BasalUgStart, Is.EqualTo(9));
            Assert.That(h.CnncDistances, Is.EqualTo(new[] { 5 }));
        });
        Assert.That(AnnotationTools.AnalyzeHairpIndex(seq, fold, minStemLength: 21).Hairpins, Is.Empty, "stem floor is a parameter");
    }

    [Test]
    public void AnalyzeHairpIndex_DelegatesToLibrary_DnaLowerCaseAndDefaultFold()
    {
        var (seq, fold) = PerfectStem();
        var direct = MiRnaAnalyzer.AnalyzeHairpIndex(seq, fold);
        var wrapped = AnnotationTools.AnalyzeHairpIndex(seq.Replace('U', 't').ToLowerInvariant(), fold).Hairpins;
        Assert.That(wrapped.Select(h => (h.ApicalLoopStart, h.ApicalLoopEnd, h.BasalJunction5, h.BasalJunction3, h.BasalUgStart)),
            Is.EqualTo(direct.Select(h => (h.ApicalLoopStart, h.ApicalLoopEnd, h.BasalJunction5, h.BasalJunction3, h.BasalUgStart))));
        // default fold = the library's canonical MFE structure
        var libFold = MiRnaAnalyzer.AnalyzeHairpIndex(seq);
        Assert.That(AnnotationTools.AnalyzeHairpIndex(seq).HairpinCount, Is.EqualTo(libFold.Count));
        Assert.That(AnnotationTools.AnalyzeHairpIndex("ACGU").HairpinCount, Is.Zero, "shorter than 8 nt has no hairpin");
    }
}
