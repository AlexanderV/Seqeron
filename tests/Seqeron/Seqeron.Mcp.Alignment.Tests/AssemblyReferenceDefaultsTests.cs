using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// R4-WP2 (A21-13): the MCP assemblers forward "omitted" to the per-assembler reference defaults of
/// <see cref="SequenceAssembler.AssemblyParameters"/> (SGA overlap -m 45 -e 0 / no contig filter, Velvet 2k - 1, IDBA --min_contig 200).
/// </summary>
[TestFixture]
public class AssemblyReferenceDefaultsTests
{
    private static string Dna(int seed, int n)
    {
        var rng = new Random(seed);
        return new string(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
    }

    [Test]
    public void AssembleStringGraph_OmittedThresholds_AreSgaOverlapDefaults()
    {
        string g = Dna(5, 220);
        var thirty = new[] { g[..120], g[90..] };     // 30-base overlap < 45
        var sixty = new[] { g[..120], g[60..] };      // 60-base overlap >= 45
        Assert.Multiple(() =>
        {
            Assert.That(AlignmentTools.AssembleStringGraph(thirty, minTipLength: 0, layout: "compact-unitig").Contigs, Has.Length.EqualTo(2));
            Assert.That(AlignmentTools.AssembleStringGraph(thirty, minOverlap: 20, minIdentity: 0.9, minContigLength: 100, minTipLength: 0, layout: "compact-unitig").Contigs, Has.Length.EqualTo(1),
                "the former 20 / 0.9 / 100 stay reachable explicitly");
            Assert.That(AlignmentTools.AssembleStringGraph(sixty, minTipLength: 0, layout: "compact-unitig").Contigs, Has.Length.EqualTo(1));
            Assert.That(AlignmentTools.AssembleStringGraph(new[] { g[..30] }, minTipLength: 0, layout: "compact-unitig").Contigs, Has.Length.EqualTo(1), "no minimum contig length (sga assemble)");
        });
    }

    [Test]
    public void AssembleDeBruijn_OmittedMinContigLength_IsTwoKMinusOne()
    {
        string g = Dna(6, 60);
        Assert.Multiple(() =>
        {
            Assert.That(AlignmentTools.AssembleDeBruijn(new[] { g[..20] }, 11, clipTips: false, removeBubbles: false).Contigs, Is.Empty, "20 < 2k - 1 = 21");
            Assert.That(AlignmentTools.AssembleDeBruijn(new[] { g[..21] }, 11, clipTips: false, removeBubbles: false).Contigs, Has.Length.EqualTo(1));
            Assert.That(AlignmentTools.AssembleDeBruijn(new[] { g[..21] }, 11, minContigLength: 100, clipTips: false, removeBubbles: false).Contigs, Is.Empty, "explicit 100");
        });
    }

    [Test]
    public void AssembleDeBruijnMultiK_DefaultMinContigLength_IsIdba200()
    {
        string g = Dna(7, 150);
        Assert.Multiple(() =>
        {
            Assert.That(AlignmentTools.AssembleDeBruijnMultiK(new[] { g }, new[] { 21 }).Contigs, Is.Empty);
            Assert.That(AlignmentTools.AssembleDeBruijnMultiK(new[] { g }, new[] { 21 }, minContigLength: 100).Contigs, Has.Length.EqualTo(1));
        });
    }
}
