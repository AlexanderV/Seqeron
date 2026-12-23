// MRNA-CODON-STRUCT-001 - input contract of the joint design (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-CODON-STRUCT-001-Evidence.md (Corner cases #4, #5; Implementation point 1)
// TestSpec: tests/TestSpecs/MRNA-CODON-STRUCT-001.md (M13; assumptions A3, A4, A9)
// Source: LinearDesign reference implementation (linear_design.cpp: upper-casing, "invalid protein sequence!", table needs 64 codons).
//         https://github.com/LinearDesignSoftware/LinearDesign
//         Zhang H et al. (2023) Nature 621:396. https://doi.org/10.1038/s41586-023-06127-z
// A3 (internal stop rejected), A4 (NaN / -infinity rejected) and A9 (empty protein rejected) and the reading of a default table as 'null' are
// ASSUMPTIONS of the TestSpec (no source defines them): their tests carry Category("Assumption").

using CodonUsageTable = Seqeron.Genomics.MolTools.CodonOptimizer.CodonUsageTable;
using Rows = Seqeron.Genomics.Tests.Unit.MolTools.MrnaCodonStructure_OracleRows;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

[TestFixture]
public class MrnaCodonStructure_InputContract_Tests
{
    private static CodonUsageTable Human => Rows.Table("human");

    // M13 - null protein -> ArgumentNullException.
    [Test]
    public void NullProtein_Throws()
    {
        Assert.That(() => MrnaCodonStructure.Design(null!, Human), NUnit.Framework.Throws.TypeOf<ArgumentNullException>(), "M13: null protein");
    }

    // M13 / A9 - an empty protein is an ArgumentException (the tool prints nothing; no source defines it).
    [Test]
    [Category("Assumption")]
    public void Assumption_A9_EmptyProtein_Throws()
    {
        Assert.That(() => MrnaCodonStructure.Design("", Human), NUnit.Framework.Throws.TypeOf<ArgumentException>(), "M13 / A9: empty protein");
    }

    // M13 - a character outside the 20 amino acids and '*' (X, B, Z, U, J, O, digit, space, '-') -> ArgumentException (tool: "invalid protein sequence!").
    [TestCase("MXK")]
    [TestCase("MBK")]
    [TestCase("MZK")]
    [TestCase("MUK")]
    [TestCase("MJK")]
    [TestCase("MOK")]
    [TestCase("M1K")]
    [TestCase("M K")]
    [TestCase("M-K")]
    public void InvalidResidue_Throws(string protein)
    {
        Assert.That(() => MrnaCodonStructure.Design(protein, Human), NUnit.Framework.Throws.TypeOf<ArgumentException>(), $"M13: '{protein}' is not 20 amino acids + '*' (Ev-Corner#4)");
    }

    // M13 (U8 break) - the alphabet is the 20 ASCII one-letter codes: invariant upper-casing maps U+017F (long s) to 'S' and U+0131 (dotless i) to 'I',
    // which are not amino-acid codes (linear_design.cpp accepts only the ASCII letters after upper-casing; Evidence Corner#4). Design and
    // CountSynonymousCodingsLog10 must reject them like any other non-amino-acid character.
    [TestCase("M\u017F")]
    [TestCase("\u017FK")]
    [TestCase("M\u0131")]
    [TestCase("K\u212A")]
    public void NonAsciiLookalikeLetter_Throws(string protein)
    {
        Assert.That(() => MrnaCodonStructure.Design(protein, Human), NUnit.Framework.Throws.TypeOf<ArgumentException>(), $"M13: Design '{protein}' is not 20 amino acids + '*' (Ev-Corner#4)");
        Assert.That(() => MrnaCodonStructure.CountSynonymousCodingsLog10(protein), NUnit.Framework.Throws.TypeOf<ArgumentException>(), $"M13: Count '{protein}' is not 20 amino acids + '*' (Ev-Corner#4)");
    }

    // M13 / A3 - an internal '*' is rejected (the tool accepts it; a CDS with an internal stop is not a coding design); a trailing '*' is accepted.
    [Test]
    [Category("Assumption")]
    public void Assumption_A3_InternalStop_Throws_TrailingStopAccepted()
    {
        Assert.That(() => MrnaCodonStructure.Design("M*K", Human), NUnit.Framework.Throws.TypeOf<ArgumentException>(), "M13 / A3: internal stop");
        Assert.That(MrnaCodonStructure.Design("MK*", Human, 1.0).Sequence, Has.Length.EqualTo(9), "trailing '*' is the STOP lattice (Ev-Impl#4)");
    }

    // M13 - a table without exactly 64 codons -> ArgumentException (tool: "Codon frequency file needs to contain 64 codons!").
    [Test]
    public void TableWithoutSixtyFourCodons_Throws()
    {
        CodonUsageTable t = Human;
        var freq = t.CodonFrequencies.Where(kv => kv.Key != "GCG").ToDictionary(kv => kv.Key, kv => kv.Value);
        var map = t.CodonToAminoAcid.Where(kv => kv.Key != "GCG").ToDictionary(kv => kv.Key, kv => kv.Value);
        var truncated = new CodonUsageTable("truncated", freq, map);

        Assert.That(freq, Has.Count.EqualTo(63), "premise: 63 codons");
        Assert.That(() => MrnaCodonStructure.Design("MA", truncated), NUnit.Framework.Throws.TypeOf<ArgumentException>(), "M13: Ev-Corner#5, Ev-Impl#2");
    }

    // M13 - a default (null-dictionary) table is the 'null table' of a struct -> ArgumentNullException (reading of the TestSpec row for a value type).
    [Test]
    [Category("Assumption")]
    public void Assumption_DefaultTable_ActsAsNullTable()
    {
        Assert.That(() => MrnaCodonStructure.Design("MK", default), NUnit.Framework.Throws.TypeOf<ArgumentNullException>(), "M13: null table (default struct has null dictionaries)");
    }

    // M13 / A4 - NaN and -infinity lambda -> ArgumentOutOfRangeException; +infinity is accepted (C2).
    [Test]
    [Category("Assumption")]
    public void Assumption_A4_NonFiniteLambda()
    {
        Assert.That(() => MrnaCodonStructure.Design("MK", Human, double.NaN), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(), "M13 / A4: NaN");
        Assert.That(() => MrnaCodonStructure.Design("MK", Human, double.NegativeInfinity), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(), "M13 / A4: -infinity");
        Assert.That(() => MrnaCodonStructure.Design("MK", Human, double.PositiveInfinity), NUnit.Framework.Throws.Nothing, "A4: +infinity accepted as the paper's lambda = infinity");
    }

    // M13 - the tool upper-cases the protein: lower and mixed case equal upper case (Ev-Impl#1).
    [TestCase("mk")]
    [TestCase("mK")]
    [TestCase("mk*")]
    public void LowerCase_IsAccepted_AndEqualToUpper(string protein)
    {
        JointDesignResult lower = MrnaCodonStructure.Design(protein, Human, 1.0);
        JointDesignResult upper = MrnaCodonStructure.Design(protein.ToUpperInvariant(), Human, 1.0);

        Assert.That(lower.Sequence, Is.EqualTo(upper.Sequence), "M13: case-insensitive (linear_design.cpp upper-cases)");
        Assert.That(lower.Objective, Is.EqualTo(upper.Objective).Within(1e-12), "M13: same objective");
        Assert.That(lower.Protein, Is.EqualTo(protein.ToUpperInvariant()), "the result carries the upper-cased protein");
    }

    // Beam size must be positive (A1 contract): 0 and negative sizes -> ArgumentOutOfRangeException.
    [TestCase(0)]
    [TestCase(-1)]
    [Category("Assumption")]
    public void Assumption_A1_NonPositiveBeam_Throws(int beam)
    {
        Assert.That(() => MrnaCodonStructure.Design("MK", Human, 0.0, beam), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(), "A1: beam size is a count of kept items");
    }
}
