using Seqeron.Genomics.Core;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

/// <summary>
/// ANNOT-ORF-001 (R4-1): genetic-code and start-codon options of the public
/// <see cref="GenomeAnnotator.FindOrfs(string, int, bool, bool, GeneticCode?, IEnumerable{string}?)"/> and
/// <see cref="GenomeAnnotator.FindLongestOrfsPerFrame(string, bool, GeneticCode?, IEnumerable{string}?)"/>.
/// Expected values are the Biopython 1.88 <c>Seq.translate(table=N, cds=True)</c> results (start / stop sets of
/// <c>Bio.Data.CodonTable</c>) and the Rosalind ORF sample; the engine was cross-checked against an independent
/// Python reference (19,800 cases, tables 1/2/4/11/25) and EMBOSS getorf 6.6 <c>-table N -find 1</c>.
/// </summary>
[TestFixture]
public class GenomeAnnotator_ORF_GeneticCode_Tests
{
    private const string RosalindSample =
        "AGCCATGTAGCTAACTCAGGTTACATGGGGATGACCCCGCGACTTGGATTAGAGTCTCTTTTGGAATAAGCCTGAATGATCCGAGTAGCATCTCAG";

    private static List<string> Proteins(IEnumerable<GenomeAnnotator.OpenReadingFrame> orfs) =>
        orfs.Select(o => o.ProteinSequence).OrderBy(p => p, StringComparer.Ordinal).ToList();

    [Test]
    public void FindOrfs_RosalindSample_AtgOnly_YieldsPublishedFourProteins()
    {
        // Rosalind ORF sample output (ATG starts, standard code, both strands, nested starts).
        var orfs = GenomeAnnotator.FindOrfs(RosalindSample, 1, true, true, GeneticCode.Standard, new[] { "ATG" });
        var distinct = Proteins(orfs).Select(p => p.TrimEnd('*')).Distinct().ToList();
        var expected = new[] { "M", "MGMTPRLGLESLLE", "MLLGSFRLIPKETLIQVAGSSPCNLS", "MTPRLGLESLLE" }
            .OrderBy(p => p, StringComparer.Ordinal);
        Assert.That(distinct, Is.EqualTo(expected));
    }

    [Test]
    public void FindOrfs_NullCode_EqualsDefaultOverload()
    {
        var def = GenomeAnnotator.FindOrfs(RosalindSample, 1, true, true).ToList();
        var viaNew = GenomeAnnotator.FindOrfs(RosalindSample, 1, true, true, null).ToList();
        Assert.That(viaNew, Is.EqualTo(def));
        Assert.That(def, Has.Count.EqualTo(7)); // ATG/GTG/TTG starts
    }

    [Test]
    public void FindOrfs_Table4_TgaReadAsTrp()
    {
        // Biopython: translate("ATGTGAAAATAA", table=4, cds=True) == "MWK"; under table 1 TGA is an in-frame stop.
        var t4 = GenomeAnnotator.FindOrfs("ATGTGAAAATAA", 1, false, true, GeneticCode.GetByTableNumber(4)).ToList();
        Assert.That(t4.Select(o => o.ProteinSequence), Is.EqualTo(new[] { "MWK*" }));
        var t1 = GenomeAnnotator.FindOrfs("ATGTGAAAATAA", 1, false, true, GeneticCode.Standard).ToList();
        Assert.That(t1.Select(o => o.ProteinSequence), Is.EqualTo(new[] { "M*" }));
    }

    [Test]
    public void FindOrfs_CodeGiven_UsesTablesOwnStartCodons()
    {
        // Biopython table 1 starts = {TTG, CTG, ATG}: CTG opens an ORF, translated as Met; GTG does not.
        Assert.That(GenomeAnnotator.FindOrfs("CTGAAATAA", 1, false, true, GeneticCode.Standard).Select(o => o.ProteinSequence),
            Is.EqualTo(new[] { "MK*" }));
        Assert.That(GenomeAnnotator.FindOrfs("GTGAAATAA", 1, false, true, GeneticCode.Standard), Is.Empty);
        // Table 11 starts include ATT (Biopython translate("ATTAAATAA", table=11, cds=True) == "MK"); table 1 does not.
        Assert.That(GenomeAnnotator.FindOrfs("ATTAAATAA", 1, false, true, GeneticCode.GetByTableNumber(11)).Select(o => o.ProteinSequence),
            Is.EqualTo(new[] { "MK*" }));
        Assert.That(GenomeAnnotator.FindOrfs("ATTAAATAA", 1, false, true, GeneticCode.Standard), Is.Empty);
        // No code: the default ATG/GTG/TTG policy (unchanged): CTG is not a start, GTG is.
        Assert.That(GenomeAnnotator.FindOrfs("CTGAAATAA", 1, false, true), Is.Empty);
        Assert.That(GenomeAnnotator.FindOrfs("GTGAAATAA", 1, false, true).Select(o => o.ProteinSequence), Is.EqualTo(new[] { "MK*" }));
    }

    [Test]
    public void FindOrfs_CustomStartCodons_OverrideDefaultSet()
    {
        Assert.That(GenomeAnnotator.FindOrfs("GTGAAATAA", 1, false, true, null, new[] { "ATG" }), Is.Empty);
        Assert.That(GenomeAnnotator.FindOrfs("GTGAAATAA", 1, false, true, null, new[] { "gtg" }).Select(o => o.ProteinSequence),
            Is.EqualTo(new[] { "MK*" }));
        // U is read as T.
        Assert.That(GenomeAnnotator.FindOrfs("GTGAAATAA", 1, false, true, null, new[] { "GUG" }).ToList(), Has.Count.EqualTo(1));
        // ATG-only vs ATG/GTG/TTG on nested starts: ATG AAA GTG AAA TAA -> 2 ORFs vs 1.
        Assert.That(GenomeAnnotator.FindOrfs("ATGAAAGTGAAATAA", 1, false, true, null, new[] { "ATG" }).ToList(), Has.Count.EqualTo(1));
        Assert.That(GenomeAnnotator.FindOrfs("ATGAAAGTGAAATAA", 1, false, true).ToList(), Has.Count.EqualTo(2));
    }

    [Test]
    public void FindOrfs_InvalidStartCodon_Throws()
    {
        Assert.Throws<ArgumentException>(() => GenomeAnnotator.FindOrfs("ATGAAATAA", 1, false, true, null, new[] { "AT" }).ToList());
        Assert.Throws<ArgumentException>(() => GenomeAnnotator.FindOrfs("ATGAAATAA", 1, false, true, null, new[] { "ATN" }).ToList());
    }

    [Test]
    public void FindOrfs_StopToStop_UsesCodeStops_AndIgnoresStartCodons()
    {
        // Table 4: TGA is Trp, so "AAATGAAAATAA" is one region AAA W K * -> "KWK*"; standard: "K*" then "K*".
        var t4 = GenomeAnnotator.FindOrfs("AAATGAAAATAA", 1, false, false, GeneticCode.GetByTableNumber(4), new[] { "ATG" }).ToList();
        // frame 1 is one region AAA TGA AAA TAA -> K W K * (frames 2 and 3 hold the other stop-delimited segments).
        Assert.That(t4.Where(o => o.Frame == 1).Select(o => o.ProteinSequence).ToList(), Is.EqualTo(new[] { "KWK*" }));
        var std = GenomeAnnotator.FindOrfs("AAATGAAAATAA", 1, false, false, GeneticCode.Standard).ToList();
        Assert.That(std.Where(o => o.Frame == 1).Select(o => o.ProteinSequence).ToList(), Is.EqualTo(new[] { "K*", "K*" }));
    }

    [Test]
    public void FindOrfs_ReverseStrand_UsesCode()
    {
        string rc = DnaSequence.GetReverseComplementString("ATGTGAAAATAA");
        var orfs = GenomeAnnotator.FindOrfs(rc, 1, true, true, GeneticCode.GetByTableNumber(4)).Where(o => o.IsReverseComplement).ToList();
        Assert.That(orfs.Select(o => o.ProteinSequence), Is.EqualTo(new[] { "MWK*" }));
        Assert.That(orfs[0].Start, Is.EqualTo(0));
        Assert.That(orfs[0].End, Is.EqualTo(12));
    }

    [Test]
    public void FindLongestOrfsPerFrame_CodeAndStarts_Applied()
    {
        var def = GenomeAnnotator.FindLongestOrfsPerFrame("ATGTGAAAATAA", false);
        Assert.That(def[1]!.Value.ProteinSequence, Is.EqualTo("M*"));
        var t4 = GenomeAnnotator.FindLongestOrfsPerFrame("ATGTGAAAATAA", false, GeneticCode.GetByTableNumber(4));
        Assert.That(t4[1]!.Value.ProteinSequence, Is.EqualTo("MWK*"));
        var none = GenomeAnnotator.FindLongestOrfsPerFrame("GTGAAATAA", false, null, new[] { "ATG" });
        Assert.That(none[1]!.Value.ProteinSequence, Is.Null); // empty sentinel: no ORF in the frame
    }
}
