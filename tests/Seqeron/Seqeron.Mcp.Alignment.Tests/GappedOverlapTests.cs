using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// R1-WP18 tools: <c>find_overlap_gapped</c>, <c>find_all_overlaps_gapped</c>, <c>merge_sequences</c> and the new
/// optional parameters of <c>assemble_olc</c> (<c>allowIndels</c>) and <c>scaffold_contigs</c> (<c>alignOverlaps</c>...).
/// Oracles: tools/review/oracles/B10/gapped_overlap_oracle.py (EMBOSS embaln.c/merger.c and ABySS smith_waterman.cpp ports).
/// </summary>
[TestFixture]
public class GappedOverlapTests
{
    private const string G = "ATGGCGTGCAAGTTCCGATCCGGATTACAGGCTTAACGGTCATTCAGGACCTAAGCTTGCA";

    [Test]
    public void FindOverlapGapped_Binding_ReturnsAlignment()
    {
        var r = AlignmentTools.FindOverlapGapped(G[..40], G[20..].Remove(10, 1), 15, 0.9);
        Assert.That(r.Overlap, Is.Not.Null);
        Assert.That(r.Overlap!.Position1, Is.EqualTo(20));
        Assert.That(r.Overlap.Matches, Is.EqualTo(19));
        Assert.That(r.Overlap.Columns, Is.EqualTo(20));
        Assert.That(r.Overlap.AlignedRead2, Does.Contain("-"));
        Assert.That(AlignmentTools.FindOverlapGapped("ACGT", "TTTT", 4).Overlap, Is.Null);
    }

    [Test]
    public void FindAllOverlapsGapped_Binding_ListsPairs()
    {
        var r = AlignmentTools.FindAllOverlapsGapped(new[] { G[..40], G[20..].Remove(10, 1) }, 15, 0.9);
        Assert.That(r.Overlaps, Has.Length.EqualTo(1));
        Assert.That((r.Overlaps[0].ReadIndex1, r.Overlaps[0].ReadIndex2), Is.EqualTo((0, 1)));
    }

    [Test]
    public void GappedOverlap_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => AlignmentTools.FindOverlapGapped(null!, "A"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.FindAllOverlapsGapped(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.FindOverlapGapped("ACGT", "ACGT", 0));
    }

    [Test]
    public void MergeSequences_Binding_MatchesEmbossMerger()
    {
        Assert.That(AlignmentTools.MergeSequences("TTGACCGATTACAGGTCCAATG", "GATTACAGGTTCCAATGAAAC", 10, 2).Merged,
            Is.EqualTo("TTGACCGATTACAGGTTCCAATGAAAC"));
        Assert.That(AlignmentTools.MergeSequences("AAAACCCCGGGG", "CCCCGTGGTTTT").Merged, Is.EqualTo("AAAACCCCGTGGTTTT"));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.MergeSequences("A", "A", -1));
    }

    [Test]
    public void AssembleOlc_AllowIndels_JoinsReadsAcrossIndel_DefaultDoesNot()
    {
        var reads = new[] { G[..40], G[20..].Remove(10, 1), G[40..] };
        Assert.That(AlignmentTools.AssembleOlc(reads, 12, 0.9, 31, 1).Contigs, Has.Length.EqualTo(2));
        var gapped = AlignmentTools.AssembleOlc(reads, 12, 0.9, 31, 1, allowIndels: true);
        Assert.That(gapped.Contigs, Is.EqualTo(new[] { G }));
    }

    [Test]
    public void ScaffoldContigs_AlignOverlaps_CollapsesInexactOverlap_AndCanBeDisabled()
    {
        string c1 = "TATCACACCCAACCTTCAAATGCCGTGCCCTAACGCCCTAATCCTGCGCTAGGGGTTGCAGCGACCAGATGGCATCGTTAAGAACCGCCTATGG";
        string c2 = "AGCGACCAGATGGCATCGTTAAGAACCGCCGATGGTAATCTAGTTGCAATGTCACAACCGC";
        var links = new[] { new ContigLinkInput(0, 1, -36) };
        var on = AlignmentTools.ScaffoldContigs(new[] { c1, c2 }, links);
        Assert.That(on.Scaffolds, Is.EqualTo(new[]
        {
            "TATCACACCCAACCTTCAAATGCCGTGCCCTAACGCCCTAATCCTGCGCTAGGGGTTGCAGCGACCAGATGGCATCGTTAAGAACCGCCKATGGTAATCTAGTTGCAATGTCACAACCGC"
        }));
        var off = AlignmentTools.ScaffoldContigs(new[] { c1, c2 }, links, alignOverlaps: false);
        Assert.That(off.Scaffolds[0], Is.EqualTo(c1 + new string('N', 100) + c2));
    }
}
