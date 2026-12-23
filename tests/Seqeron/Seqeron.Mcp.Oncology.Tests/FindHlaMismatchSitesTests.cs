// MCP-ONCO-001 - MCP tool `find_hla_mismatch_sites` (delegates to OncologyAnalyzer.FindHlaMismatchSites(AlignmentResult); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S102 / D102 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-HLA-001 - docs/Evidence/ONCO-HLA-001-Evidence.md, tests/TestSpecs/ONCO-HLA-001.md (LOHHLA step 3)
// Source: McGranahan N et al. (2017), Cell 171(6):1259-1271 (LOHHLA), STAR Methods, and mskcc/lohhla
//   LOHHLAscript.R `getMisMatchPositionsPairwiseAlignment`: the two HLA allele references are aligned
//   pairwise and every aligned column whose two characters differ is a mismatch site, reported as the 1-based
//   position in each of the two input sequences;
//   https://raw.githubusercontent.com/mskcc/lohhla/master/LOHHLAscript.R
// The alignment that LOHHLA uses is Biostrings `pairwiseAlignment(type = "local", match = 2, mismatch = -1,
// gapOpening = -2, gapExtension = -4)`; this tool takes the alignment as data (the MCP layer passes objects
// as JSON, Evidence naming rule 7) and only maps its columns to positions, so the expected sites below are
// written out from that definition for a gap-free alignment, where it fully determines them (MCP-ONCO-001
// Evidence source rule (c)): with both aligned segments starting at the first base, columns 3 and 7 are the
// only ones whose characters differ, so the sites are (3, 3) and (7, 7).
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class FindHlaMismatchSitesTests
{
    #region find_hla_mismatch_sites

    // S102 - schema: the alignment is required, its two aligned sequences must have the same length (they are
    // the two rows of one alignment) and the alignment type must be one of the documented enum names.
    [Test]
    public void FindHlaMismatchSites_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.FindHlaMismatchSites(Alignment("ACGTACGT", "ACCTACTT")));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.FindHlaMismatchSites(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.FindHlaMismatchSites(Alignment("ACGT", "ACG")),
                "the two rows of an alignment have the same length");
            Assert.Throws<ArgumentException>(() => OncologyTools.FindHlaMismatchSites(
                new AlignmentResultItem("ACGT", "ACCT", 5, "Diagonal", 0, 0, 3, 3)),
                "the alignment type must be one of the documented names");
        });
    }

    // D102 - ONCO-HLA-001 (LOHHLA step 3, `getMisMatchPositionsPairwiseAlignment`): in a gap-free alignment
    // of two 8-base allele segments that both start at base 1, the differing columns 3 (G vs C) and 7 (G vs
    // T) are the mismatch sites, reported as 1-based positions in both sequences.
    [Test]
    public void FindHlaMismatchSites_Binding_InvokesSuccessfully()
    {
        var sites = OncologyTools.FindHlaMismatchSites(Alignment("ACGTACGT", "ACCTACTT")).Sites;

        Assert.Multiple(() =>
        {
            Assert.That(sites, Has.Count.EqualTo(2),
                "ONCO-HLA-001: only the two differing columns are mismatch sites (McGranahan et al. 2017)");
            Assert.That(sites.Select(s => (s.Position1, s.Position2)), Is.EqualTo(new[] { (3, 3), (7, 7) }),
                "ONCO-HLA-001: a mismatch site is the 1-based position in each input sequence (LOHHLA step 3)");
        });
    }

    // D102 / ONCO-HLA-001: the positions are those of the full input sequences, so the local alignment's
    // start offsets are added - an alignment that begins at the sixth base of sequence 1 and the third of
    // sequence 2 reports its first differing column at (6, 3), not (1, 1).
    [Test]
    public void FindHlaMismatchSites_Binding_AddsTheLocalAlignmentStartOffsets()
    {
        var sites = OncologyTools.FindHlaMismatchSites(
            new AlignmentResultItem("GACGT", "CACGT", 7, "Local", 5, 2, 9, 6)).Sites;

        Assert.That(sites.Select(s => (s.Position1, s.Position2)), Is.EqualTo(new[] { (6, 3) }),
            "ONCO-HLA-001: LOHHLA numbers mismatch sites in the coordinates of the full allele sequences, " +
            "which are the coordinates the reads carry (McGranahan et al. 2017)");
    }

    // D102 / ONCO-HLA-001: two identical alleles (or an empty alignment) have no mismatch site, which is the
    // homozygous case LOHHLA cannot assess.
    [Test]
    public void FindHlaMismatchSites_Binding_IdenticalSequencesHaveNoSite()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.FindHlaMismatchSites(Alignment("ACGTACGT", "ACGTACGT")).Sites, Is.Empty,
                "ONCO-HLA-001: identical alleles are homozygous and yield no mismatch site");
            Assert.That(OncologyTools.FindHlaMismatchSites(
                new AlignmentResultItem("", "", 0, "Global", 0, 0, 0, 0)).Sites, Is.Empty,
                "ONCO-HLA-001: an empty alignment yields no mismatch site");
        });
    }

    // A gap-free local alignment of two equally long segments that both start at the first base.
    private static AlignmentResultItem Alignment(string alignedSequence1, string alignedSequence2) =>
        new(alignedSequence1, alignedSequence2, 2 * alignedSequence1.Length, "Local",
            0, 0, alignedSequence1.Length - 1, alignedSequence2.Length - 1);

    #endregion
}
