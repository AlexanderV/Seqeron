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

    // A16-2: the scoring of the gapped overlap alignment is exposed (core OverlapAlignment.Scoring).
    // G[..40] vs G[20..].Remove(10, 1): 19 matches + 1 gap column; default ABySS score = 19*5 - 12 = 83.
    [Test]
    public void GappedOverlap_ScoringOptions_AreAppliedAndDefaultsAreAbyss()
    {
        string a = G[..40], b = G[20..].Remove(10, 1);
        Assert.Multiple(() =>
        {
            Assert.That(AlignmentTools.FindOverlapGapped(a, b, 15, 0.9).Overlap!.Score, Is.EqualTo(83.0));
            // Explicit ABySS values reproduce the default.
            Assert.That(AlignmentTools.FindOverlapGapped(a, b, 15, 0.9, 5, -4, -12, -4).Overlap!.Score, Is.EqualTo(83.0));
            // match 10 -> 19*10 - 12 = 178; a prohibitive gap (open -1000) forbids the indel: the ungapped overlaps fail
            // minOverlap 15 / minIdentity 0.9 (only 10 columns precede the deletion), so no overlap qualifies.
            Assert.That(AlignmentTools.FindOverlapGapped(a, b, 15, 0.9, matchScore: 10).Overlap!.Score, Is.EqualTo(178.0));
            Assert.That(AlignmentTools.FindOverlapGapped(a, b, 15, 0.9, gapOpen: -1000).Overlap, Is.Null);
            // The all-pairs tool takes the same options.
            Assert.That(AlignmentTools.FindAllOverlapsGapped(new[] { a, b }, 15, 0.9, matchScore: 10).Overlaps.Single().Score, Is.EqualTo(178.0));
            Assert.Throws<ArgumentException>(() => AlignmentTools.FindOverlapGapped(a, b, 15, 0.9, gapOpen: 1));
            Assert.Throws<ArgumentException>(() => AlignmentTools.FindOverlapGapped(a, b, 15, 0.9, gapExtend: 1));
            Assert.Throws<ArgumentException>(() => AlignmentTools.FindOverlapGapped(a, b, 15, 0.9, matchScore: double.NaN));
            Assert.Throws<ArgumentException>(() => AlignmentTools.FindAllOverlapsGapped(new[] { a, b }, 15, 0.9, mismatchScore: double.PositiveInfinity));
        });
    }

    [Test]
    public void AssembleOlc_ScoringOptions_RequireAllowIndels_AndKeepTheDefaultAssembly()
    {
        var reads = new[] { G[..40], G[20..].Remove(10, 1), G[40..] };
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => AlignmentTools.AssembleOlc(reads, 12, 0.9, 31, 1, matchScore: 5));
            var explicitAbyss = AlignmentTools.AssembleOlc(reads, 12, 0.9, 31, 1, allowIndels: true,
                matchScore: 5, mismatchScore: -4, gapOpen: -12, gapExtend: -4);
            Assert.That(explicitAbyss.Contigs, Is.EqualTo(new[] { G }));
            Assert.Throws<ArgumentException>(() => AlignmentTools.AssembleOlc(reads, 12, 0.9, 31, 1, allowIndels: true, gapOpen: 3));
        });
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
