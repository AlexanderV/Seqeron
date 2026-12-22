using NUnit.Framework;
using Seqeron.Genomics.Annotation;
using Seqeron.Genomics.Core;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

/// <summary>annotate_repeats_with_library — path validation and delegation to RepeatLibrary / RepeatLibraryAnnotator.</summary>
[TestFixture]
public class AnnotateRepeatsWithLibraryTests
{
    private static readonly Random Rnd = new(11);
    private static readonly string Cons = new string(Enumerable.Range(0, 150)
        .Select(_ => "ACGT"[Rnd.Next(4)]).ToArray());
    private string _dir = null!;
    private string _lib = null!;

    [SetUp]
    public void SetUp()
    {
        _dir = Path.Combine(Path.GetTempPath(), "mcp-replib-" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(_dir);
        _lib = Path.Combine(_dir, "Dfam-RepeatMasker.lib");
        var other = new Random(22);
        File.WriteAllText(_lib, $">FamA#SINE/Alu @Homo_sapiens [S:35,85]\n{Cons}\n>Other#LINE/L1\n{new string(Enumerable.Range(0, 120).Select(_ => "ACGT"[other.Next(4)]).ToArray())}\n");
    }

    [TearDown]
    public void TearDown() => Directory.Delete(_dir, true);

    private static string Query()
    {
        var r = new Random(5);
        string left = new string(Enumerable.Range(0, 300).Select(_ => "ACGT"[r.Next(4)]).ToArray());
        string right = new string(Enumerable.Range(0, 300).Select(_ => "ACGT"[r.Next(4)]).ToArray());
        return left + DnaSequence.GetReverseComplementString(Cons) + right;
    }

    [Test]
    public void AnnotateRepeatsWithLibrary_Schema_ValidatesCorrectly()
    {
        string q = Query();
        Assert.DoesNotThrow(() => AnnotationTools.AnnotateRepeatsWithLibrary(q, _lib));
        Assert.Throws<ArgumentException>(() => AnnotationTools.AnnotateRepeatsWithLibrary("", _lib));
        Assert.Throws<ArgumentException>(() => AnnotationTools.AnnotateRepeatsWithLibrary(null!, _lib));
        Assert.Throws<ArgumentException>(() => AnnotationTools.AnnotateRepeatsWithLibrary(q, ""));
        Assert.Throws<ArgumentException>(() => AnnotationTools.AnnotateRepeatsWithLibrary(q, null!));
        Assert.Throws<ArgumentException>(() => AnnotationTools.AnnotateRepeatsWithLibrary(q, Path.Combine(_dir, "missing.lib")));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.AnnotateRepeatsWithLibrary(q, _lib, minScore: 0));
    }

    [Test]
    public void AnnotateRepeatsWithLibrary_DelegatesToCore_AndReportsLibrarySize()
    {
        string q = Query();
        var result = AnnotationTools.AnnotateRepeatsWithLibrary(q, _lib);
        var core = RepeatLibraryAnnotator.AnnotateRepeats(q, _lib);
        Assert.Multiple(() =>
        {
            Assert.That(result.LibraryFamilies, Is.EqualTo(2));
            Assert.That(result.Hits, Has.Count.EqualTo(1));
            Assert.That(core, Has.Count.EqualTo(1));
            var h = result.Hits[0];
            Assert.That((h.Name, h.RepeatClass, h.Family, h.Label), Is.EqualTo(("FamA", "SINE", "Alu", "SINE/Alu")));
            Assert.That(h.Strand, Is.EqualTo("-"));
            Assert.That((h.Start, h.End, h.Score), Is.EqualTo((core[0].Start, core[0].End, core[0].Score)));
            Assert.That((h.Start, h.End), Is.EqualTo((300, 450)));
            Assert.That(h.PercentIdentity, Is.EqualTo(100.0));
            Assert.That((h.LibraryStart, h.LibraryEnd, h.LibraryLength), Is.EqualTo((0, 150, 150)));
        });
    }

    [Test]
    public void AnnotateRepeatsWithLibrary_ScoringOverrides_AreForwarded()
    {
        string q = Query();
        // match 3 -> perfect 150-bp copy scores 450 < 500: nothing reported
        Assert.That(AnnotationTools.AnnotateRepeatsWithLibrary(q, _lib, minScore: 500, match: 3, mismatch: -4, gapOpen: -8, gapExtend: -2).Hits, Is.Empty);
        // match 3 and minScore 300: the copy is reported with score 450
        var hit = AnnotationTools.AnnotateRepeatsWithLibrary(q, _lib, minScore: 300, match: 3, mismatch: -4, gapOpen: -8, gapExtend: -2).Hits.Single();
        Assert.That(hit.Score, Is.EqualTo(450));
    }
}
