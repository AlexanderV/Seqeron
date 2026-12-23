// MRNA-MODNUC-001 - Effect of Psi-A pairs on the secondary-structure free energy (Hudson 2013 stack substitution on the Turner 2004 energy)
// (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-MODNUC-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-MODNUC-001.md
// Oracle:   tools/review/oracles/B32/mrna_modnuc_oracle.py (ViennaRNA 2.8.0 modified-base engine + NNDB hand rule) -> TestData/MrnaModNuc/mrna_modnuc_oracle.jsonl.gz
// Source: Hudson GA, Bloomingdale RJ, Znosko BM (2013). RNA 19:1474. https://doi.org/10.1261/rna.039610.113
//         ViennaRNA 2.8.0 (sc_cb_mod.c, modified-base soft constraints). https://pypi.org/project/ViennaRNA/2.8.0/
// Note: the oracle uses the engine's constrained-MFE path as structure-energy truth (Evidence F1). The terminal Psi-A term (0.31 instead of 0.45)
//       is charged at every helix end the engine charges it at, hairpin and interior-loop closing pairs included (U8 check F-MODNUC-1);
//       a single-nucleotide bulge is a stack of the two pairs (NNDB, ViennaRNA 2.8.0).

using System.Text.Json;
using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.MolTools;
using Rows = Seqeron.Genomics.Tests.Unit.MolTools.MrnaModifiedNucleosides_OracleRows;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

[TestFixture]
public class MrnaModifiedNucleosides_FreeEnergy_Tests
{
    private const string Hairpin = "GCAUACGGAAACGUAUGC";
    private const string HairpinDb = "(((((((....)))))))";
    private const string ExteriorStem = "UGCGGAAACGCA";
    private const string ExteriorStemDb = "((((....))))";
    private const string TwoStems = "UGCGGAAACGCAUGCGGAAACGCA";
    private const string TwoStemsDb = "((((....))))((((....))))";
    private const string Multiloop = "GCGACUAGGAAACUAGAUGCGGAAACGCAACGC";
    private const string MultiloopDb = "(((.((((....)))).((((....)))).)))";
    private const string StemWithTwoU = "GCAUUCGGAAACGAAUGC";

    private static JsonElement StructureRow(string seq, params int[] sites) =>
        Rows.OfKind("structure").Single(r => Rows.Str(r, "seq") == seq
            && r.GetProperty("sites").EnumerateArray().Select(s => s.GetInt32()).SequenceEqual(sites));

    public static IEnumerable<TestCaseData> ComparableRows()
    {
        foreach (var r in Rows.ComparableStructureRows())
            yield return new TestCaseData(r).SetName($"CalculateFreeEnergy_OracleStructure_{Rows.RowName(r)}");
    }

    public static IEnumerable<TestCaseData> AllStructureRows()
    {
        foreach (var r in Rows.OfKind("structure"))
            yield return new TestCaseData(r).SetName($"CalculateFreeEnergy_NeverRaisesEnergy_{Rows.RowName(r)}");
    }

    public static IEnumerable<TestCaseData> MfeRows()
    {
        int i = 0;
        foreach (var r in Rows.OfKind("mfe"))
            yield return new TestCaseData(r).SetName($"EvaluateMfeStructure_OracleMfeRow{i++}");
    }

    #region Hairpin with an internal Psi-A pair (M6, M7, M8)

    // M6 - GCAUACG-GAAA-CGUAUGC, Psi at 3 (U3.A14 flanked by A2.U15 and A4.U13): AU/UA -> A-Psi... Delta -2.47 (NNDB hand rule); engine -2.50
    [Test]
    public void CalculateFreeEnergy_Hairpin_PsiOn5PrimeStrand_SiteThree()
    {
        var row = StructureRow(Hairpin, 3);

        var r = MrnaModifiedNucleosides.CalculateFreeEnergy(Hairpin, HairpinDb, Rows.PsiMods(3));

        Assert.That(r.Delta, Is.EqualTo(-2.47).Within(1e-9), "Hudson 2013 Table 3 replaces two Turner stacks (hand_nndb_all)");
        Assert.That(r.Delta, Is.EqualTo(Rows.Num(row, "hand_nndb_all")).Within(1e-9), "oracle hand rule");
        Assert.That(r.Delta, Is.EqualTo(Rows.Num(row, "dE_engine")).Within(Rows.Num(row, "tol_nndb_vs_vienna_all") + 1e-9),
            "ViennaRNA 2.8.0 modified-base engine (-2.50) within the stack-rounding difference");
        Assert.That(r.ReplacedStacks, Is.EqualTo(2), "two stacks contain the Psi-A pair");
        Assert.That(r.ReplacedTerminals, Is.EqualTo(0), "the pair is internal");
    }

    // M7 - Psi on the 3' strand (sites 13 and 15): the doublet is read from the other strand (INV-9)
    [TestCase(13, -1.82)]
    [TestCase(15, -1.79)]
    public void CalculateFreeEnergy_Hairpin_PsiOn3PrimeStrand_UsesFlippedDoublet(int site, double expected)
    {
        var row = StructureRow(Hairpin, site);

        var r = MrnaModifiedNucleosides.CalculateFreeEnergy(Hairpin, HairpinDb, Rows.PsiMods(site));

        Assert.That(r.Delta, Is.EqualTo(expected).Within(1e-9), "Hudson 2013 Table 3 doublet read from the lower strand");
        Assert.That(r.Delta, Is.EqualTo(Rows.Num(row, "dE_engine")).Within(Rows.Num(row, "tol_nndb_vs_vienna_all") + 1e-9), "ViennaRNA 2.8.0");
    }

    // M8 - all structure rows (67: 33 hand-designed + 34 added by the independent check: bulges, interior loops, 24 seeded random MFE structures)
    [TestCaseSource(nameof(ComparableRows))]
    public void CalculateFreeEnergy_OracleStructureRows_MatchHandRuleAndEngine(JsonElement row)
    {
        string seq = Rows.Str(row, "seq"), db = Rows.Str(row, "db");

        var r = MrnaModifiedNucleosides.CalculateFreeEnergy(seq, db, Rows.PsiMods(row));

        Assert.That(r.Delta, Is.EqualTo(Rows.Num(row, "hand_nndb_all")).Within(1e-9), "hand_nndb_all: Table 3 stack - NNDB stack (+ 0.31 - 0.45 at every helix end)");
        Assert.That(r.Delta, Is.EqualTo(Rows.Num(row, "dE_engine")).Within(Rows.Num(row, "tol_nndb_vs_vienna_all") + 1e-9),
            "ViennaRNA 2.8.0 constrained-MFE energy difference; tolerance = sum |Vienna stack - NNDB stack|");
        Assert.That(r.ReplacedStacks, Is.EqualTo(row.GetProperty("n_stack").GetInt32()), "replaced stack count");
        Assert.That(r.ReplacedTerminals, Is.EqualTo(row.GetProperty("n_term_all").GetInt32()), "replaced terminal count");
    }

    [Test]
    public void OracleCorpus_HasSixtySevenStructureRows_AndEightMfeRows()
    {
        Assert.That(Rows.OfKind("structure"), Has.Count.EqualTo(67));
        Assert.That(Rows.OfKind("mfe"), Has.Count.EqualTo(8));
    }

    #endregion

    #region Terminal Psi-A (M9, M10, M11)

    // M9 - exterior-loop stem closed by Psi-A: stack PG/AC -2.20 vs Turner -2.11 = -0.09; terminal 0.31 - 0.45 = -0.14; total -0.23
    [Test]
    public void CalculateFreeEnergy_ExteriorLoopTerminalPsiA()
    {
        var r = MrnaModifiedNucleosides.CalculateFreeEnergy(ExteriorStem, ExteriorStemDb, Rows.PsiMods(0));

        Assert.That(r.Delta, Is.EqualTo(-0.09 + (0.31 - 0.45)).Within(1e-9), "Hudson 2013: stack -2.20 vs -2.11 and terminal 0.31 vs 0.45");
        Assert.That(r.Delta, Is.EqualTo(-0.23).Within(1e-9));
        Assert.That(r.ReplacedTerminals, Is.EqualTo(1), "one helix end closed by Psi-A");
        Assert.That(r.ReplacedStacks, Is.EqualTo(1));
    }

    // M10 - two stems in the exterior loop, Psi at 0 and 12: -0.46, two terminals
    [Test]
    public void CalculateFreeEnergy_TwoExteriorStems_TerminalsAdd()
    {
        var r = MrnaModifiedNucleosides.CalculateFreeEnergy(TwoStems, TwoStemsDb, Rows.PsiMods(0, 12));

        Assert.That(r.Delta, Is.EqualTo(-0.46).Within(1e-9), "2 x (-0.09 - 0.14)");
        Assert.That(r.ReplacedTerminals, Is.EqualTo(2));
    }

    // M11 - multiloop: Psi 5 (stack -1.46, internal) and 17 (branch end: stack -0.09, terminal -0.14)
    [Test]
    public void CalculateFreeEnergy_MultiloopBranchEndAndStem()
    {
        var r = MrnaModifiedNucleosides.CalculateFreeEnergy(Multiloop, MultiloopDb, Rows.PsiMods(5, 17));

        Assert.That(r.Delta, Is.EqualTo(-1.69).Within(1e-9), "stack -1.46 + (stack -0.09 + terminal -0.14)");
        Assert.That(r.ReplacedStacks, Is.EqualTo(3), "oracle n_stack");
        Assert.That(r.ReplacedTerminals, Is.EqualTo(1), "only the multiloop branch end 17 is closed by a Psi-A pair");
    }

    // S6 (revised by the U8 check, F-MODNUC-1) - hairpin / interior-loop closing Psi-A: the Turner model of the repository charges the AU end term there
    // (interior loops, bulges > 1, triloops) and ViennaRNA 2.8.0 replaces it by 0.31: Delta follows the engine (-1.28, -0.29) within the stack rounding
    [TestCase("GCGUGAAAACGC", "((((....))))", 3, -1.19, -1.28)]
    [TestCase("GGCAAUGCGAAAGCAAAGCC", "(((..(((....)))..)))", 5, -0.23, -0.29)]
    public void CalculateFreeEnergy_HairpinAndInteriorLoopClosingPsiA_ChargesTerminalTerm(string seq, string db, int site, double nndb, double engine)
    {
        var row = StructureRow(seq, site);

        var r = MrnaModifiedNucleosides.CalculateFreeEnergy(seq, db, Rows.PsiMods(site));

        Assert.That(Rows.Num(row, "dE_engine"), Is.EqualTo(engine).Within(1e-9), "oracle engine value");
        Assert.That(r.Delta, Is.EqualTo(nndb).Within(1e-9), "hand: Table 3 stack - NNDB stack + (0.31 - 0.45) at the loop-closing Psi-A pair");
        Assert.That(r.Delta, Is.EqualTo(engine).Within(Rows.Num(row, "tol_nndb_vs_vienna_all") + 1e-9), "ViennaRNA 2.8.0 modified-base engine");
        Assert.That(r.ReplacedTerminals, Is.EqualTo(1), "the loop-closing pair is a helix end");
    }

    // U8 F-MODNUC-2 - a single-nucleotide bulge is the stack of the two pairs (NNDB bulge-1 rule; ViennaRNA replaces it for Psi too)
    [TestCase("GGCAUACGAAAGUAGCC", "(((.(((....))))))", 4, -1.46, -1.47)]
    [TestCase("GGCAUACGAAAGUAGCC", "(((.(((....))))))", 12, -1.82, -1.89)]
    [TestCase("GGCUACGAAAGUAAGCC", "((((((....))).)))", 11, -1.82, -1.89)]
    public void CalculateFreeEnergy_SingleNucleotideBulge_ReplacesStackAcrossTheBulge(string seq, string db, int site, double nndb, double engine)
    {
        var row = StructureRow(seq, site);

        var r = MrnaModifiedNucleosides.CalculateFreeEnergy(seq, db, Rows.PsiMods(site));

        Assert.That(Rows.Num(row, "dE_engine"), Is.EqualTo(engine).Within(1e-9), "oracle engine value");
        Assert.That(r.Delta, Is.EqualTo(nndb).Within(1e-9), "Table 3 - NNDB for the two stacks, one of them across the 1-nt bulge");
        Assert.That(r.ReplacedStacks, Is.EqualTo(2));
        Assert.That(r.ReplacedTerminals, Is.EqualTo(0), "a single-nucleotide bulge has no AU end term");
    }

        #endregion

    #region Un-parameterised contexts and empty list (M12, M13)

    // M12 / A1 - Psi at both U of GCAUUCG: the doublets Psi-Psi / A-A (pairs 3-14, 4-13) and the pair 2-15 beside Psi 3 are not in Table 3
    [Test]
    public void CalculateFreeEnergy_UnparameterisedContexts_UnchangedAndCounted()
    {
        var row = StructureRow(StemWithTwoU, 3, 4, 15);

        var r = MrnaModifiedNucleosides.CalculateFreeEnergy(StemWithTwoU, HairpinDb, Rows.PsiMods(3, 4, 15));

        Assert.That(r.Delta, Is.EqualTo(-0.23).Within(1e-9), "oracle row [3,4,15]; the Psi-Psi stack contributes 0 (E8.2)");
        Assert.That(r.Delta, Is.EqualTo(Rows.Num(row, "hand_nndb_all")).Within(1e-9));
        Assert.That(r.ReplacedStacks, Is.EqualTo(2), "stacks 1-16/2-15 and 4-13/5-12 are parameterised");
        Assert.That(r.UnparameterisedStacks, Is.EqualTo(2), "stacks 2-15/3-14 and 3-14/4-13 hold two adjacent Psi-A pairs: no value in Table 3");
    }

    // M13 / INV-3 / INV-5 - empty list: Delta 0, Modified == Unmodified == repository energy (all structures of the corpus)
    [Test]
    public void CalculateFreeEnergy_NoModification_EqualsRepositoryEnergy([ValueSource(nameof(DistinctStructures))] (string Seq, string Db) s)
    {
        double expected = RnaSecondaryStructure.CalculateFreeEnergy(s.Seq, s.Db);

        var r = MrnaModifiedNucleosides.CalculateFreeEnergy(s.Seq, s.Db, []);

        Assert.That(r.Delta, Is.EqualTo(0.0).Within(1e-12), "INV-3");
        Assert.That(r.Unmodified, Is.EqualTo(expected).Within(1e-12), "INV-5");
        Assert.That(r.Modified, Is.EqualTo(expected).Within(1e-12), "M13");
        Assert.That(r.ReplacedStacks + r.ReplacedTerminals + r.UnparameterisedStacks, Is.EqualTo(0));
    }

    private static IEnumerable<(string, string)> DistinctStructures() =>
        Rows.OfKind("structure").Select(r => (Rows.Str(r, "seq"), Rows.Str(r, "db"))).Distinct();

    // INV-5 - Modified = Unmodified + Delta; Unmodified = repository energy of the same sequence (Psi read as U)
    [TestCaseSource(nameof(AllStructureRows))]
    public void CalculateFreeEnergy_Identities_ModifiedIsUnmodifiedPlusDelta(JsonElement row)
    {
        string seq = Rows.Str(row, "seq"), db = Rows.Str(row, "db");

        var r = MrnaModifiedNucleosides.CalculateFreeEnergy(seq, db, Rows.PsiMods(row));

        Assert.That(r.Unmodified, Is.EqualTo(RnaSecondaryStructure.CalculateFreeEnergy(seq, db)).Within(1e-12), "INV-5: Psi read as U");
        Assert.That(r.Modified, Is.EqualTo(r.Unmodified + r.Delta).Within(1e-12), "INV-5");
    }

    // S2 / INV-4 - Psi never raises the energy
    [TestCaseSource(nameof(AllStructureRows))]
    public void CalculateFreeEnergy_Psi_NeverRaisesEnergy(JsonElement row)
    {
        var r = MrnaModifiedNucleosides.CalculateFreeEnergy(Rows.Str(row, "seq"), Rows.Str(row, "db"), Rows.PsiMods(row));

        Assert.That(r.Delta, Is.LessThanOrEqualTo(1e-12), "INV-4: all 8 ddG of Table 3 and the terminal ddG are negative");
    }

    // INV-4 - a Psi that forms no pair changes nothing (Psi in the loop)
    [Test]
    public void CalculateFreeEnergy_PsiInUnpairedLoop_NoChange()
    {
        const string rna = "GCGCUUUUGCGC"; // loop UUUU = 4..7 of ((((....))))
        var r = MrnaModifiedNucleosides.CalculateFreeEnergy(rna, "((((....))))", Rows.PsiMods(4, 5));

        Assert.That(r.Delta, Is.EqualTo(0.0).Within(1e-12), "INV-3: no Psi-A pair next to a Watson-Crick pair");
    }

    #endregion

    #region Substitution of a whole molecule (M14 + thermodynamics)

    // Full Psi substitution of the oracle hairpin = sites {3, 13, 15}: oracle row (Delta -1.14)
    [Test]
    public void CalculateFreeEnergy_FullSubstitution_EqualsOracleRowOfAllSites()
    {
        var mods = MrnaModifiedNucleosides.Substitute(Hairpin, ModifiedNucleoside.Pseudouridine, 1.0);
        var row = StructureRow(Hairpin, 3, 13, 15);

        var r = MrnaModifiedNucleosides.CalculateFreeEnergy(Hairpin, HairpinDb, mods);

        Assert.That(r.Delta, Is.EqualTo(Rows.Num(row, "hand_nndb_all")).Within(1e-9), "oracle all-U row");
        Assert.That(r.Delta, Is.EqualTo(-1.14).Within(1e-9));
    }

    #endregion

    #region Unsupported modifications (M17) and temperature (M18)

    // M17 / A7 - m1Psi, m5C, 5moU thermodynamics are refused, not approximated
    [TestCase(ModifiedNucleoside.N1MethylPseudouridine, 3)]
    [TestCase(ModifiedNucleoside.FiveMethoxyuridine, 3)]
    [TestCase(ModifiedNucleoside.FiveMethylcytidine, 1)]
    public void CalculateFreeEnergy_UnsupportedModification_ThrowsNotSupported(ModifiedNucleoside n, int position)
    {
        var ex = Assert.Throws<NotSupportedException>(() =>
            MrnaModifiedNucleosides.CalculateFreeEnergy(Hairpin, HairpinDb, [new NucleosideModification(position, n)]),
            "BLOCKED record (Evidence): no experimental nearest-neighbour source opened");
        Assert.That(ex!.Message, Is.Not.Empty, "names the missing source");
    }

    // M17 - a mixed list (Psi + m1Psi) is refused as a whole, never partially evaluated
    [Test]
    public void CalculateFreeEnergy_MixedWithUnsupported_ThrowsNotSupported()
    {
        var mods = new[]
        {
            new NucleosideModification(3, ModifiedNucleoside.Pseudouridine),
            new NucleosideModification(13, ModifiedNucleoside.N1MethylPseudouridine),
        };

        Assert.That(() => MrnaModifiedNucleosides.CalculateFreeEnergy(Hairpin, HairpinDb, mods), NUnit.Framework.Throws.TypeOf<NotSupportedException>());
    }

    // S3 - m1Psi + m5C list from Substitute is accepted by the representation and refused by the thermodynamics
    [Test]
    public void CalculateFreeEnergy_SubstitutedMixedClasses_AcceptedByValidationRefusedByThermodynamics()
    {
        var mods = MrnaModifiedNucleosides.Substitute(Hairpin, ModifiedNucleoside.N1MethylPseudouridine)
            .Concat(MrnaModifiedNucleosides.Substitute(Hairpin, ModifiedNucleoside.FiveMethylcytidine)).ToList();

        Assert.That(() => MrnaModifiedNucleosides.ValidateModifications(Hairpin, mods), NUnit.Framework.Throws.Nothing, "Andries 2015: m1Psi + m5C");
        Assert.That(() => MrnaModifiedNucleosides.CalculateFreeEnergy(Hairpin, HairpinDb, mods), NUnit.Framework.Throws.TypeOf<NotSupportedException>(), "A7");
    }

    // M17 - EvaluateMfeStructure refuses as well
    [Test]
    public void EvaluateMfeStructure_UnsupportedModification_ThrowsNotSupported()
    {
        Assert.That(() => MrnaModifiedNucleosides.EvaluateMfeStructure(Hairpin, [new NucleosideModification(3, ModifiedNucleoside.N1MethylPseudouridine)]),
            NUnit.Framework.Throws.TypeOf<NotSupportedException>(), "A7");
    }

    // M18 / A4 - only 310.15 K
    [TestCase(300.0)]
    [TestCase(298.15)]
    [TestCase(330.0)]
    public void CalculateFreeEnergy_OtherTemperature_Throws(double temperature)
    {
        Assert.That(() => MrnaModifiedNucleosides.CalculateFreeEnergy(Hairpin, HairpinDb, Rows.PsiMods(3), temperature),
            NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(), "A4: Table 3 is a 37 C table");
    }

    [Test]
    public void CalculateFreeEnergy_ExplicitBodyTemperature_EqualsDefault()
    {
        var a = MrnaModifiedNucleosides.CalculateFreeEnergy(Hairpin, HairpinDb, Rows.PsiMods(3), 310.15);
        var b = MrnaModifiedNucleosides.CalculateFreeEnergy(Hairpin, HairpinDb, Rows.PsiMods(3));

        Assert.That(a.Modified, Is.EqualTo(b.Modified).Within(1e-12), "default temperature is 310.15 K");
    }

    #endregion

    #region Modified MFE bound (S1)

    // S1 / INV-8 - EvaluateMfeStructure: repository MFE structure, Delta = hand rule, within tolerance of the engine, and an upper bound of the modified MFE
    [TestCaseSource(nameof(MfeRows))]
    public void EvaluateMfeStructure_OracleMfeRows(JsonElement row)
    {
        string seq = Rows.Str(row, "seq");
        var mods = Rows.PsiMods(row);
        double tol = Rows.Num(row, "tol_nndb_vs_vienna_all");
        string db = RnaSecondaryStructure.CalculateMfeStructure(seq).DotBracket;

        var r = MrnaModifiedNucleosides.EvaluateMfeStructure(seq, mods);
        var direct = MrnaModifiedNucleosides.CalculateFreeEnergy(seq, db, mods);

        Assert.That(r.Modified, Is.EqualTo(direct.Modified).Within(1e-9), "structure = RnaSecondaryStructure.CalculateMfeStructure(seq).DotBracket");
        Assert.That(r.Delta, Is.EqualTo(Rows.Num(row, "hand_nndb_all")).Within(1e-9), "hand_nndb_all");
        Assert.That(r.Delta, Is.EqualTo(Rows.Num(row, "dE_unmodstruct_engine")).Within(Rows.Num(row, "tol_nndb_vs_vienna_all") + 1e-9),
            "ViennaRNA 2.8.0 modified-base engine, energy of the unmodified-MFE structure (TestSpec S1)");
        Assert.That(r.Modified, Is.GreaterThanOrEqualTo(Rows.Num(row, "mfe_mod_engine") - tol - 1e-9),
            "INV-8: the energy of the unmodified-MFE structure under Psi is an upper bound of the modified MFE");
    }

    #endregion

    #region Order, null (S5, S7), strand symmetry (C2)

    // S7 - the order of the modification list is not part of the input
    [TestCase(new[] { 17, 5 })]
    [TestCase(new[] { 5, 17 })]
    public void CalculateFreeEnergy_ListOrder_DoesNotMatter(int[] sites)
    {
        var r = MrnaModifiedNucleosides.CalculateFreeEnergy(Multiloop, MultiloopDb, Rows.PsiMods(sites));

        Assert.That(r.Delta, Is.EqualTo(-1.69).Within(1e-9));
        Assert.That(r.ReplacedStacks, Is.EqualTo(3));
        Assert.That(r.ReplacedTerminals, Is.EqualTo(1));
    }

    [Test]
    public void CalculateFreeEnergy_AllSitesAnyPermutation_SameResult()
    {
        var a = MrnaModifiedNucleosides.CalculateFreeEnergy(Hairpin, HairpinDb, Rows.PsiMods(3, 13, 15));
        var b = MrnaModifiedNucleosides.CalculateFreeEnergy(Hairpin, HairpinDb, Rows.PsiMods(15, 3, 13));

        Assert.That(b.Delta, Is.EqualTo(a.Delta).Within(1e-12), "S7");
    }

    // S4 / A6 - lower case and T
    [Test]
    public void CalculateFreeEnergy_LowerCaseDna_SameEnergy()
    {
        var upper = MrnaModifiedNucleosides.CalculateFreeEnergy(Hairpin, HairpinDb, Rows.PsiMods(3, 13));
        var dna = MrnaModifiedNucleosides.CalculateFreeEnergy("gcatacggaaacgtatgc", HairpinDb, Rows.PsiMods(3, 13));

        Assert.That(dna.Modified, Is.EqualTo(upper.Modified).Within(1e-12), "A6");
        Assert.That(dna.Delta, Is.EqualTo(upper.Delta).Within(1e-12));
    }

    // S5 - null arguments
    [Test]
    public void CalculateFreeEnergy_NullArguments_ThrowArgumentNull()
    {
        Assert.That(() => MrnaModifiedNucleosides.CalculateFreeEnergy(null!, HairpinDb, []), NUnit.Framework.Throws.TypeOf<ArgumentNullException>(), "rna");
        Assert.That(() => MrnaModifiedNucleosides.CalculateFreeEnergy(Hairpin, null!, []), NUnit.Framework.Throws.TypeOf<ArgumentNullException>(), "dot-bracket");
        Assert.That(() => MrnaModifiedNucleosides.CalculateFreeEnergy(Hairpin, HairpinDb, null!), NUnit.Framework.Throws.TypeOf<ArgumentNullException>(), "modifications");
        Assert.That(() => MrnaModifiedNucleosides.EvaluateMfeStructure(null!, []), NUnit.Framework.Throws.TypeOf<ArgumentNullException>(), "mfe rna");
        Assert.That(() => MrnaModifiedNucleosides.EvaluateMfeStructure(Hairpin, null!), NUnit.Framework.Throws.TypeOf<ArgumentNullException>(), "mfe modifications");
    }

    // M16 - validation is applied before any energy is computed
    [Test]
    public void CalculateFreeEnergy_PsiOnNonUridine_Throws()
    {
        Assert.That(() => MrnaModifiedNucleosides.CalculateFreeEnergy(Hairpin, HairpinDb, Rows.PsiMods(0)), NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "position 0 is G");
        Assert.That(() => MrnaModifiedNucleosides.CalculateFreeEnergy(Hairpin, HairpinDb, Rows.PsiMods(99)), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(), "out of range");
    }

    // C2 / INV-9 - strand symmetry on the palindromic stem GUAUACG-GAAA-CGUAUAC: Psi 1 (5' strand) and Psi 13 (3' strand), Psi 3 and Psi 15
    [TestCase(1, 13, -1.82)]
    [TestCase(3, 15, -2.47)]
    public void CalculateFreeEnergy_StrandSwap_SameDelta(int site5, int site3, double expected)
    {
        const string seq = "GUAUACGGAAACGUAUAC";

        var a = MrnaModifiedNucleosides.CalculateFreeEnergy(seq, HairpinDb, Rows.PsiMods(site5));
        var b = MrnaModifiedNucleosides.CalculateFreeEnergy(seq, HairpinDb, Rows.PsiMods(site3));

        Assert.That(a.Delta, Is.EqualTo(b.Delta).Within(1e-9), "INV-9: the same doublet is read from either strand");
        Assert.That(a.Delta, Is.EqualTo(expected).Within(1e-9), "oracle rows");
    }

    #endregion
}
