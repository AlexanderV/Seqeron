using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

[TestFixture]
public class FindCpGIslandsTests
{
    // 200 bp of perfect CpG dinucleotides: every window has GC=1.0 and CpG O/E=2.0.
    private static string CpGIsland() => string.Concat(Enumerable.Repeat("CG", 100));

    [Test]
    public void FindCpGIslands_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnnotationTools.FindCpGIslands(CpGIsland()));
        Assert.Throws<ArgumentException>(() => AnnotationTools.FindCpGIslands(""));
        Assert.Throws<ArgumentException>(() => AnnotationTools.FindCpGIslands(null!));
    }

    [Test]
    public void FindCpGIslands_Binding_InvokesSuccessfully()
    {
        // EpigeneticsAnalyzer.FindCpGIslands (Gardiner-Garden & Frommer): default minLength=200,
        // minGc=0.5, minCpGRatio=0.6. A 200 bp perfect CpG run is a single island 0..200,
        // GC content 1.0, CpG O/E 2.0.
        var result = AnnotationTools.FindCpGIslands(CpGIsland());

        Assert.That(result.Islands, Has.Count.EqualTo(1));
        Assert.Multiple(() =>
        {
            Assert.That(result.Islands[0].Start, Is.EqualTo(0));
            Assert.That(result.Islands[0].End, Is.EqualTo(200));
            Assert.That(result.Islands[0].GcContent, Is.EqualTo(1.0).Within(1e-9));
            Assert.That(result.Islands[0].CpGRatio, Is.EqualTo(2.0).Within(1e-9));
        });
    }

    [Test]
    public void FindCpGIslands_ShorterThanMinLength_ReturnsEmpty()
    {
        // Below the default 200 bp minimum -> no islands.
        var shortSeq = string.Concat(Enumerable.Repeat("CG", 50)); // 100 bp
        Assert.That(AnnotationTools.FindCpGIslands(shortSeq).Islands, Is.Empty);
    }

    [Test]
    public void FindCpGIslands_LowGc_ReturnsEmpty()
    {
        // 300 bp AT-only: GC=0 < minGc -> no islands.
        var atRich = new string('A', 150) + new string('T', 150);
        Assert.That(AnnotationTools.FindCpGIslands(atRich).Islands, Is.Empty);
    }

    [Test]
    public void FindCpGIslands_MinWindowCpGCount_ExcludesMathematicalIsland()
    {
        // Takai & Jones 2002: 150 C + 1 G + 149 A (one CpG) meets GC/O-E but not "at least seven CpGs in 200 bp".
        var seq = new string('A', 149) + new string('C', 150) + "G";
        var plain = AnnotationTools.FindCpGIslands(seq).Islands;
        Assert.That(plain, Has.Count.EqualTo(1));
        Assert.That((plain[0].Start, plain[0].End), Is.EqualTo((100, 300)));
        Assert.That(AnnotationTools.FindCpGIslands(seq, minWindowCpGCount: 7).Islands, Is.Empty);
    }

    [Test]
    public void FindCpGIslands_JoinGapAndWindow_AreForwarded()
    {
        // 300 bp CG repeat + 95 A + 300 bp CG repeat, minGc 0.6: candidates (0,380),(380,695) join to (0,695) unless joinGap = 0.
        var seq = string.Concat(Enumerable.Repeat("CG", 150)) + new string('A', 95) + string.Concat(Enumerable.Repeat("CG", 150));
        var joined = AnnotationTools.FindCpGIslands(seq, minGc: 0.6).Islands;
        Assert.That(joined.Select(i => (i.Start, i.End)), Is.EqualTo(new[] { (0, 695) }));
        var apart = AnnotationTools.FindCpGIslands(seq, minGc: 0.6, joinGap: 0).Islands;
        Assert.That(apart.Select(i => (i.Start, i.End)), Is.EqualTo(new[] { (0, 380), (380, 695) }));
        Assert.That(AnnotationTools.FindCpGIslands(seq, windowLength: 0).Islands, Is.Empty);
    }

    [Test]
    public void FindCpGIslands_MethodEmboss_MatchesNewcpgreportOracle()
    {
        // EMBOSS 6.6.0: newcpgreport -window 10 -minlen 100 on 150 x CG reports "CpG island 1..299" (trailing island, one base short).
        var seq = string.Concat(Enumerable.Repeat("CG", 150));
        var islands = AnnotationTools.FindCpGIslands(seq, minLength: 100, windowLength: 10, method: "emboss").Islands;
        Assert.That(islands.Select(i => (i.Start, i.End)), Is.EqualTo(new[] { (0, 299) }));
        Assert.That(AnnotationTools.FindCpGIslands(seq, minLength: 100, windowLength: 10, method: "EMBOSS", embossShift: 1).Islands, Has.Count.EqualTo(1));
    }

    [Test]
    public void FindCpGIslands_MethodUcsc_MatchesCpgLhWalk()
    {
        var seq = string.Concat(Enumerable.Repeat("CG", 150));
        var islands = AnnotationTools.FindCpGIslands(seq, method: "ucsc").Islands;
        Assert.That(islands.Select(i => (i.Start, i.End)), Is.EqualTo(new[] { (0, 300) }));
        // cpg_lh requires length > 200 (strict): 200 bp of CG repeats is not an island.
        Assert.That(AnnotationTools.FindCpGIslands(CpGIsland(), method: "ucsc").Islands, Is.Empty);
    }

    [Test]
    public void FindCpGIslands_PresetAndExpectedModel_AreForwarded()
    {
        // 100 x CCCG: G-G&F O/E = 1.333, Saxonov O/E = 1.0.
        var seq = string.Concat(Enumerable.Repeat("CCCG", 100));
        Assert.That(AnnotationTools.FindCpGIslands(seq, minCpGRatio: 1.2).Islands, Has.Count.EqualTo(1));
        Assert.That(AnnotationTools.FindCpGIslands(seq, minCpGRatio: 1.2, expectedModel: "saxonov").Islands, Is.Empty);
        var sax = AnnotationTools.FindCpGIslands(seq, minCpGRatio: 0.9, expectedModel: "saxonov").Islands;
        Assert.That(sax.Single().CpGRatio, Is.EqualTo(1.0).Within(1e-12));

        // takai_jones_2002 preset = 500 bp / 0.55 / 0.65: a 400-bp island is below the length; explicit minLength overrides the preset.
        Assert.That(AnnotationTools.FindCpGIslands(seq, preset: "takai_jones_2002").Islands, Is.Empty);
        Assert.That(AnnotationTools.FindCpGIslands(seq, preset: "takai_jones_2002", minLength: 300).Islands, Has.Count.EqualTo(1));
        Assert.That(AnnotationTools.FindCpGIslands(seq, preset: "takai_jones_2002_saxonov", minLength: 300, minCpGRatio: 1.2).Islands, Is.Empty);
    }

    [Test]
    public void FindCpGIslands_UnknownMethodPresetOrModel_Throws()
    {
        Assert.Throws<ArgumentException>(() => AnnotationTools.FindCpGIslands(CpGIsland(), method: "nope"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.FindCpGIslands(CpGIsland(), preset: "nope"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.FindCpGIslands(CpGIsland(), expectedModel: "nope"));
    }
}
