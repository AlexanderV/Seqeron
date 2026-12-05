using NUnit.Framework;
using Seqeron.Genomics.Annotation;
using Seqeron.Genomics.Infrastructure;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

/// <summary>classify_repeat — delegation to both GenomeAnnotator.ClassifyRepeat overloads (RepeatMasker both-strand model).</summary>
[TestFixture]
public class ClassifyRepeatTests
{
    private const string Alu = "GGCCGGGCGCGGTGGCTCACGCCTGTAATCCCAGCA";
    private const string L1 = "GGGGGAGGAGCCAAGATGGCCGAATAGGAACAGCTCC";

    private static readonly RepeatLibraryEntry[] Db =
    {
        new(Alu, "SINE/Alu"),
        new(L1, "LINE/L1"),
    };

    private static Dictionary<string, string> LibDb() => Db.ToDictionary(e => e.Sequence, e => e.RepeatClass);

    [Test]
    public void ClassifyRepeat_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnnotationTools.ClassifyRepeat(Alu, Db));
        Assert.Throws<ArgumentException>(() => AnnotationTools.ClassifyRepeat("", Db));
        Assert.Throws<ArgumentException>(() => AnnotationTools.ClassifyRepeat(null!, Db));
        Assert.Throws<ArgumentException>(() => AnnotationTools.ClassifyRepeat(Alu, null!));
        Assert.Throws<ArgumentException>(() => AnnotationTools.ClassifyRepeat(Alu, new RepeatLibraryEntry[] { new(Alu, "a"), new(Alu, "b") }));
    }

    [Test]
    public void ClassifyRepeat_Exact_EqualsLibraryOnBothStrandsAndFallbacks()
    {
        string rc = Seqeron.Genomics.Core.DnaSequence.GetReverseComplementString(Alu);
        foreach (var q in new[] { "tt" + Alu + "aa", "TT" + rc + "AA", "ACACACACACAC", "GATTACAGATTACA" + "C" })
        {
            Assert.That(AnnotationTools.ClassifyRepeat(q, Db).RepeatClass,
                Is.EqualTo(GenomeAnnotator.ClassifyRepeat(q, LibDb())), q);
        }
        Assert.That(AnnotationTools.ClassifyRepeat(rc, Db).RepeatClass, Is.EqualTo("SINE/Alu"));
        Assert.That(AnnotationTools.ClassifyRepeat("ACACACACACAC", Db).RepeatClass, Is.EqualTo("Simple_repeat"));
        Assert.That(AnnotationTools.ClassifyRepeat("GATTACAGATTACAC", Db).RepeatClass, Is.EqualTo("Unknown"));
    }

    [Test]
    public void ClassifyRepeat_Scored_EqualsLibraryScoredOverload()
    {
        // One mismatch inside the Alu element: no exact containment, but a high local-alignment score.
        string mutated = string.Concat(Alu.AsSpan(0, 15), "A", Alu.AsSpan(16));
        var scoring = new ScoringMatrix(2, -3, -5, -2);

        Assert.That(AnnotationTools.ClassifyRepeat(mutated, Db).RepeatClass, Is.EqualTo("Unknown"));

        var scored = AnnotationTools.ClassifyRepeat(mutated, Db, minScore: 40, match: 2, mismatch: -3, gapOpen: -5, gapExtend: -2);
        Assert.That(scored.RepeatClass, Is.EqualTo(GenomeAnnotator.ClassifyRepeat(mutated, LibDb(), scoring, 40)));
        Assert.That(scored.RepeatClass, Is.EqualTo("SINE/Alu"));

        var tooStrict = AnnotationTools.ClassifyRepeat(mutated, Db, minScore: 1000, match: 2, mismatch: -3, gapOpen: -5, gapExtend: -2);
        Assert.That(tooStrict.RepeatClass, Is.EqualTo(GenomeAnnotator.ClassifyRepeat(mutated, LibDb(), scoring, 1000)));
        Assert.That(tooStrict.RepeatClass, Is.EqualTo("Unknown"));
    }

    [Test]
    public void ClassifyRepeat_ScoringArguments_AreAllOrNothing()
    {
        // cutoff required when scoring is used; whole scheme required with the cutoff; library rejects minScore < 1.
        Assert.Throws<ArgumentException>(() => AnnotationTools.ClassifyRepeat(Alu, Db, match: 2, mismatch: -3, gapOpen: -5, gapExtend: -2));
        Assert.Throws<ArgumentException>(() => AnnotationTools.ClassifyRepeat(Alu, Db, minScore: 10));
        Assert.Throws<ArgumentException>(() => AnnotationTools.ClassifyRepeat(Alu, Db, minScore: 10, match: 2, mismatch: -3, gapOpen: -5));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.ClassifyRepeat(Alu, Db, minScore: 0, match: 2, mismatch: -3, gapOpen: -5, gapExtend: -2));
    }
}
