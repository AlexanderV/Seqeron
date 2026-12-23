// MRNA-MODNUC-001 - boundary and malformed-input tests added by the independent check (phase U8)
// (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-MODNUC-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-MODNUC-001.md
// Source: Hudson GA, Bloomingdale RJ, Znosko BM (2013). RNA 19:1474. https://doi.org/10.1261/rna.039610.113
//         ViennaRNA 2.8.0 modified-base engine (oracle rows). https://pypi.org/project/ViennaRNA/2.8.0/

using Seqeron.Genomics.MolTools;
using Rows = Seqeron.Genomics.Tests.Unit.MolTools.MrnaModifiedNucleosides_OracleRows;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

[TestFixture]
public class MrnaModifiedNucleosides_Boundary_Tests
{
    private const string Hairpin = "GCAUACGGAAACGUAUGC";
    private const string HairpinDb = "(((((((....)))))))";

    // B1 - Psi at the last nucleotide (3' end pairs with the 5'-terminal A): stack CP/GA -2.77 minus Turner AG/UC -2.08 (Hudson Table 3, Xia 1998)
    //      plus the terminal term 0.31 - 0.45 = -0.69 - 0.14 = -0.83 (oracle row, engine -0.86 within the stack rounding 0.07)
    [Test]
    public void CalculateFreeEnergy_PsiAtLastPosition_HandComputation()
    {
        var r = MrnaModifiedNucleosides.CalculateFreeEnergy("AGCGGAAACGCU", "((((....))))", Rows.PsiMods(11));

        Assert.That(r.Delta, Is.EqualTo(-0.83).Within(1e-9), "(-2.77 - -2.08) + (0.31 - 0.45)");
        Assert.That(r.ReplacedStacks, Is.EqualTo(1));
        Assert.That(r.ReplacedTerminals, Is.EqualTo(1));
    }

    // B2 - NaN temperature must be refused like any temperature other than 310.15 K (A4)
    [Test]
    public void CalculateFreeEnergy_NaNTemperature_ThrowsArgumentOutOfRange()
    {
        Assert.That(() => MrnaModifiedNucleosides.CalculateFreeEnergy(Hairpin, HairpinDb, Rows.PsiMods(3), double.NaN),
            NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
    }

    // B3 - malformed structures are refused (pseudoknot letters, wrong length, unbalanced, closing before opening, non-canonical pair)
    [TestCase("(((((((....))))))]", "pseudoknot bracket")]
    [TestCase("((((((....))))))", "shorter than the sequence")]
    [TestCase("(((((((....)))))))(", "longer than the sequence")]
    [TestCase("(((((((....))))))).", "longer than the sequence, unpaired tail")]
    [TestCase("((((((((...))))))))", "longer")]
    [TestCase("(((((((....))))))..", "unbalanced")]
    [TestCase(")))))))....(((((((", "closing before opening")]
    public void CalculateFreeEnergy_MalformedStructure_ThrowsArgumentException(string db, string why)
    {
        Assert.That(() => MrnaModifiedNucleosides.CalculateFreeEnergy(Hairpin, db, Rows.PsiMods(3)),
            NUnit.Framework.Throws.InstanceOf<ArgumentException>(), why);
        Assert.That(() => MrnaModifiedNucleosides.CalculateFreeEnergy(Hairpin, db, []),
            NUnit.Framework.Throws.InstanceOf<ArgumentException>(), why + " (empty modification list)");
    }

    // B4 - a Psi that would pair with C (non-canonical pair) is refused
    [Test]
    public void CalculateFreeEnergy_PsiPairedWithCytidine_ThrowsArgumentException()
    {
        Assert.That(() => MrnaModifiedNucleosides.CalculateFreeEnergy("GCAUACGGAAACGCAUGC", HairpinDb, Rows.PsiMods(3)),
            NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "U3 pairs with C14");
    }

    // B5 - a literal 'P' (the ViennaRNA / Table 1 notation) in a plain sequence is not RNA: refused, never read as an unlisted Psi
    [Test]
    public void PredictDuplexFreeEnergy_LiteralPInTopStrand_ThrowsArgumentException()
    {
        Assert.That(() => MrnaModifiedNucleosides.PredictDuplexFreeEnergy("CGAPACG", []),
            NUnit.Framework.Throws.InstanceOf<ArgumentException>());
    }

    [Test]
    public void CalculateFreeEnergy_LiteralPInSequence_ThrowsArgumentException()
    {
        Assert.That(() => MrnaModifiedNucleosides.CalculateFreeEnergy("GCAPACGGAAACGUAUGC", HairpinDb, []),
            NUnit.Framework.Throws.InstanceOf<ArgumentException>());
    }

    // B6 - lower-case 'p' is not one of the ViennaRNA codes (P, 1, ?) and must not leak into the parsed RNA as a 'P'
    [Test]
    public void ParseModifiedString_LowerCaseP_ThrowsArgumentException()
    {
        Assert.That(() => MrnaModifiedNucleosides.ParseModifiedString("GCApACG"), NUnit.Framework.Throws.InstanceOf<ArgumentException>());
    }

    // B7 - duplex edge cases: shorter than two pairs, two adjacent Psi-A pairs (no Table 3 value), enum value outside the definition
    [TestCase("")]
    [TestCase("A")]
    public void PredictDuplexFreeEnergy_FewerThanTwoPairs_ThrowsArgumentException(string top)
    {
        Assert.That(() => MrnaModifiedNucleosides.PredictDuplexFreeEnergy(top, []), NUnit.Framework.Throws.InstanceOf<ArgumentException>());
    }

    [Test]
    public void PredictDuplexFreeEnergy_TwoAdjacentPsiAPairs_ThrowsArgumentException()
    {
        Assert.That(() => MrnaModifiedNucleosides.PredictDuplexFreeEnergy("GCUUGC", Rows.PsiMods(2, 3)),
            NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "Hudson 2013: nonadjacent Psi-A pairs only");
    }

    [Test]
    public void ValidateModifications_UndefinedEnumValue_Throws()
    {
        Assert.That(() => MrnaModifiedNucleosides.ValidateModifications(Hairpin, [new NucleosideModification(3, (ModifiedNucleoside)99)]),
            NUnit.Framework.Throws.InstanceOf<ArgumentException>());
    }

    // B8 - boundaries of Substitute: empty sequence, no parent base, fraction on the edges, DNA T and lower case
    [Test]
    public void Substitute_EmptyAndNoParentBase_ReturnEmpty()
    {
        Assert.That(MrnaModifiedNucleosides.Substitute("", ModifiedNucleoside.Pseudouridine), Is.Empty);
        Assert.That(MrnaModifiedNucleosides.Substitute("GGGAAA", ModifiedNucleoside.Pseudouridine), Is.Empty);
        Assert.That(MrnaModifiedNucleosides.Substitute("GGGAAA", ModifiedNucleoside.FiveMethylcytidine, 0.5), Is.Empty);
    }

    [TestCase(-0.0001)]
    [TestCase(1.0001)]
    [TestCase(double.PositiveInfinity)]
    [TestCase(double.NegativeInfinity)]
    [TestCase(double.NaN)]
    public void Substitute_FractionOutsideUnitInterval_Throws(double fraction)
    {
        Assert.That(() => MrnaModifiedNucleosides.Substitute(Hairpin, ModifiedNucleoside.Pseudouridine, fraction),
            NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
    }

    [Test]
    public void Substitute_DnaLowerCase_FindsEveryThymine()
    {
        var mods = MrnaModifiedNucleosides.Substitute("gcatacggaaacgtatgc", ModifiedNucleoside.Pseudouridine);

        Assert.That(mods.Select(m => m.Position), Is.EqualTo(new[] { 3, 13, 15 }), "A6");
    }
}
