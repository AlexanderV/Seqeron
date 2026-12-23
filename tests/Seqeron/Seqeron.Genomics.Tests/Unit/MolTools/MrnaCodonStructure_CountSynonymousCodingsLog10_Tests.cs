// MRNA-CODON-STRUCT-001 - number of synonymous codings (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-CODON-STRUCT-001-Evidence.md (D1)
// TestSpec: tests/TestSpecs/MRNA-CODON-STRUCT-001.md
// Oracle:   tools/review/oracles/B32/mrna_codon_struct_oracle.py (kind "count")
// Source: Zhang H et al. (2023) Nature 621:396, main text: the 1,273-aa spike 'can be encoded by approximately 2.4 x 10^632 mRNA sequences'.
//         https://doi.org/10.1038/s41586-023-06127-z
//         NCBI genetic code table 1 (degeneracy A4 C2 D2 E2 F2 G4 H2 I3 K2 L6 M1 N2 P4 Q2 R6 S6 T4 V4 W1 Y2, stop 3).

using System.Text.Json;
using Rows = Seqeron.Genomics.Tests.Unit.MolTools.MrnaCodonStructure_OracleRows;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

[TestFixture]
public class MrnaCodonStructure_CountSynonymousCodingsLog10_Tests
{
    // M12 / D1 - degeneracy of each residue under the standard code: log10 of the number of codons (stop family = 3).
    [TestCase("A", 4)]
    [TestCase("C", 2)]
    [TestCase("D", 2)]
    [TestCase("E", 2)]
    [TestCase("F", 2)]
    [TestCase("G", 4)]
    [TestCase("H", 2)]
    [TestCase("I", 3)]
    [TestCase("K", 2)]
    [TestCase("L", 6)]
    [TestCase("M", 1)]
    [TestCase("N", 2)]
    [TestCase("P", 4)]
    [TestCase("Q", 2)]
    [TestCase("R", 6)]
    [TestCase("S", 6)]
    [TestCase("T", 4)]
    [TestCase("V", 4)]
    [TestCase("W", 1)]
    [TestCase("Y", 2)]
    [TestCase("*", 3)]
    public void SingleResidue_IsLog10OfDegeneracy(string aa, int degeneracy)
    {
        Assert.That(MrnaCodonStructure.CountSynonymousCodingsLog10(aa), Is.EqualTo(Math.Log10(degeneracy)).Within(1e-12), $"{aa}: standard code degeneracy {degeneracy} (D1, NCBI table 1)");
    }

    // M12 / D1 - MNDTEAI = 1 x 2 x 2 x 4 x 2 x 4 x 3 = 384 -> log10 = 2.58433 (oracle count and brute.codings = 384).
    [Test]
    public void Mndteai_Is384Codings()
    {
        double v = MrnaCodonStructure.CountSynonymousCodingsLog10("MNDTEAI");

        Assert.That(v, Is.EqualTo(Math.Log10(384)).Within(1e-9), "D1: 384 codings");
        Assert.That(v, Is.EqualTo(Rows.Num(Rows.OfKind("count").Single(r => Rows.Str(r, "protein") == "MNDTEAI"), "log10Codings")).Within(1e-9), "oracle count row");
        Assert.That(Rows.Brute.First(r => Rows.Str(r, "protein") == "MNDTEAI").GetProperty("codings").GetInt32(), Is.EqualTo(384), "oracle brute.codings");
    }

    // M12 - spike (translation of the published CDS, 1,273 aa): without stop 631.8959; with stop 632.3730 = 2.36 x 10^632 (paper: 'approximately 2.4 x 10^632').
    [Test]
    public void Spike_MatchesPaperCount()
    {
        string spike = Rows.Translate(Rows.PublishedSequence("Sequence A"));
        double withoutStop = MrnaCodonStructure.CountSynonymousCodingsLog10(spike);
        double withStop = MrnaCodonStructure.CountSynonymousCodingsLog10(spike + "*");

        Assert.That(spike, Has.Length.EqualTo(1273), "spike length (Zhang main text)");
        Assert.That(withoutStop, Is.EqualTo(631.8959).Within(1e-3), "oracle count spike_P0DTC2");
        Assert.That(withStop, Is.EqualTo(632.3730).Within(1e-3), "oracle count spike_P0DTC2+stop");
        Assert.That(Math.Pow(10, withStop - 632), Is.EqualTo(2.36).Within(0.01), "2.36 x 10^632 ~ the paper's 2.4 x 10^632 (the paper counts the stop codon)");
    }

    // M12 / INV-9 - additivity: log10 of a concatenation is the sum; case does not matter; the empty protein has one (empty) coding.
    [Test]
    public void Count_IsAdditive_AndCaseInsensitive()
    {
        double ab = MrnaCodonStructure.CountSynonymousCodingsLog10("LR");

        Assert.That(ab, Is.EqualTo(2 * Math.Log10(6)).Within(1e-12), "INV-9: sum of log10 degeneracies (L6 R6 -> 36)");
        Assert.That(MrnaCodonStructure.CountSynonymousCodingsLog10("lr"), Is.EqualTo(ab).Within(1e-12), "INV-11: case-insensitive");
    }

    // Input contract (M13 applied to the counter): null -> ArgumentNullException; a residue outside the 20 amino acids and '*' -> ArgumentException.
    [Test]
    public void InvalidInput_Throws()
    {
        Assert.That(() => MrnaCodonStructure.CountSynonymousCodingsLog10(null!), NUnit.Framework.Throws.TypeOf<ArgumentNullException>(), "null protein");
        Assert.That(() => MrnaCodonStructure.CountSynonymousCodingsLog10("MXK"), NUnit.Framework.Throws.TypeOf<ArgumentException>(), "X is not one of the 20 amino acids (Ev-Corner#4)");
    }
}
