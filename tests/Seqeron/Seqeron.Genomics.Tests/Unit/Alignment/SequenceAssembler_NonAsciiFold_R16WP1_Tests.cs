// R16-WP1 (A23-13): the remaining invariant-culture folds on sequence characters of the assembler code now use the ASCII-only
// SequenceCase (U+017F long s upper-cases to 'S' under ToUpperInvariant; it is an unknown residue, never S).
// Sites: GenomeAssemblyAnalyzer.BuscoGenome (BUSCO protein text, the only site that can change a result), VelvetPebbleRun.CanonicalMasked,
// VelvetReference mask / VelvetAlignmentReader.Velvetify (no ACGT letter has a non-ASCII fold: behaviour identical, proven by the ACGT-only
// differential), EmbossSubstitutionMatrices.Get (matrix name).

using System.Reflection;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Chromosome;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_NonAsciiFold_R16WP1_Tests
{
    private const char LongS = 'ſ';

    [Test]
    public void BuscoMiniprotGenes_ProteinWithLongS_KeepsItAsUnknownResidue_NotS()
    {
        var rec = new GenomeAssemblyAnalyzer.MiniprotOutputRecord(
            "100at1_p", 12, 0, 12, '+', "c1", 100, 0, 36, 30, 36, 50, 50, 10, 0, 0, 0, 0,
            "mak" + LongS + "lm", 0.9, [new GenomeAssemblyAnalyzer.MiniprotCds(1, 36, 50, '+')]);
        var genes = GenomeAssemblyAnalyzer.BuscoMiniprotGenesFromRecords([rec]);
        Assert.That(genes, Has.Count.EqualTo(1));
        Assert.That(genes[0].Protein, Is.EqualTo("MAK" + LongS + "LM"));
        Assert.That(genes[0].Protein, Does.Not.Contain("S"));
    }

    [Test]
    public void BuscoMiniprotGenes_AsciiProtein_IsUpperCased()
    {
        var rec = new GenomeAssemblyAnalyzer.MiniprotOutputRecord(
            "100at1_p", 12, 0, 12, '+', "c1", 100, 0, 36, 30, 36, 50, 50, 10, 0, 0, 0, 0,
            "maklm", 0.9, [new GenomeAssemblyAnalyzer.MiniprotCds(1, 36, 50, '+')]);
        Assert.That(GenomeAssemblyAnalyzer.BuscoMiniprotGenesFromRecords([rec])[0].Protein, Is.EqualTo("MAKLM"));
    }

    [Test]
    public void VelvetPebbleCanonicalMasked_LongSIsNotFoldedToS()
    {
        var m = typeof(SequenceAssembler).GetMethod("CanonicalMasked", BindingFlags.NonPublic | BindingFlags.Static)!;
        string Run(string s) => (string)m.Invoke(null, [s])!;
        // The earlier invariant fold read "ſACGT" as "SACGT" and returned the reverse complement "ACGTS".
        Assert.That(Run(LongS + "ACGT"), Is.EqualTo("ACGT" + LongS));
        // ASCII behaviour unchanged: the orientation is chosen on the upper-case letters, the mask follows the position.
        Assert.That(Run("ACGT"), Is.EqualTo("ACGT"));
        Assert.That(Run("TTTa"), Is.EqualTo("tAAA"));
    }

    [Test]
    public void EmbossMatrixName_LongSLookAlike_IsRejected_AsciiCaseStillAccepted()
    {
        Assert.Throws<ArgumentException>(() => EmbossSubstitutionMatrices.Get("EDNA" + LongS + "IMPLE"));
        Assert.That(EmbossSubstitutionMatrices.Get("ednasimple")('A', 'A'), Is.EqualTo(EmbossSubstitutionMatrices.Get("EDNASIMPLE")('A', 'A')));
    }

    [Test]
    public void VelvetReferenceMask_AcgtOnlyFold_LowerCaseAcgtStillCounts()
    {
        var upper = SequenceAssembler.VelvetReferences.FromRaw(["ACGTNNACGT"]);
        var lower = SequenceAssembler.VelvetReferences.FromRaw(["acgtnnacgt"]);
        var odd = SequenceAssembler.VelvetReferences.FromRaw(["acgt" + LongS + LongS + "acgt"]);
        Assert.That(lower.Masks[0], Is.EqualTo(upper.Masks[0]));
        Assert.That(odd.Masks[0], Is.EqualTo(upper.Masks[0]));
    }
}
