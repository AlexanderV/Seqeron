// MRNA-MODNUC-001 - Modified nucleosides: representation (full / partial substitution, validation)
// (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-MODNUC-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-MODNUC-001.md
// Source: Kariko K et al. (2008). Mol Ther 16:1833 (full substitution). https://doi.org/10.1038/mt.2008.200
//         Andries O et al. (2015). J Control Release 217:337 (m1Psi + m5C). https://doi.org/10.1016/j.jconrel.2015.08.051
//         Miles JR et al. (2026). Mol Ther Nucleic Acids (25/50/100 % substitution). https://doi.org/10.1016/j.omtn.2026.103058

using Seqeron.Genomics.MolTools;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

[TestFixture]
public class MrnaModifiedNucleosides_Substitute_Tests
{
    private const string Hairpin = "GCAUACGGAAACGUAUGC"; // every U at 0-based 3, 13, 15 (oracle structure rows)
    private const string EightU = "AUAUAUAUAUAUAUAU";    // U at 1,3,5,7,9,11,13,15

    private static readonly int[] EightUPositions = [1, 3, 5, 7, 9, 11, 13, 15];

    #region ParentBase (E4, E6, E7, E8)

    // Parent bases: Psi, m1Psi, 5moU are uridine analogues; m5C is a cytidine analogue (Kariko 2008, Andries 2015, Miles 2026)
    [TestCase(ModifiedNucleoside.Pseudouridine, 'U')]
    [TestCase(ModifiedNucleoside.N1MethylPseudouridine, 'U')]
    [TestCase(ModifiedNucleoside.FiveMethoxyuridine, 'U')]
    [TestCase(ModifiedNucleoside.FiveMethylcytidine, 'C')]
    public void ParentBase_ReturnsTheUnmodifiedBase(ModifiedNucleoside n, char expected)
    {
        Assert.That(MrnaModifiedNucleosides.ParentBase(n), Is.EqualTo(expected), "Kariko 2008 / Andries 2015 / Miles 2026: parent base of the modified nucleoside");
    }

    #endregion

    #region Substitute - full (M14, INV-1)

    // M14 - full substitution marks every U in order (Kariko 2008: "substituted ... at every position")
    [TestCase(ModifiedNucleoside.Pseudouridine)]
    [TestCase(ModifiedNucleoside.N1MethylPseudouridine)]
    [TestCase(ModifiedNucleoside.FiveMethoxyuridine)]
    public void Substitute_FullUridineAnalogue_MarksEveryUInOrder(ModifiedNucleoside n)
    {
        var mods = MrnaModifiedNucleosides.Substitute(Hairpin, n, 1.0);

        Assert.That(mods.Select(m => m.Position), Is.EqualTo(new[] { 3, 13, 15 }), "every U of GCAUACGGAAACGUAUGC, increasing order (Kariko 2008)");
        Assert.That(mods.All(m => m.Nucleoside == n), Is.True, "all entries carry the requested nucleoside");
    }

    // M14 - m5C marks every C
    [Test]
    public void Substitute_FullM5C_MarksEveryCInOrder()
    {
        var mods = MrnaModifiedNucleosides.Substitute(Hairpin, ModifiedNucleoside.FiveMethylcytidine, 1.0);

        Assert.That(mods.Select(m => m.Position), Is.EqualTo(new[] { 1, 5, 11, 17 }), "every C of GCAUACGGAAACGUAUGC");
        Assert.That(mods.All(m => m.Nucleoside == ModifiedNucleoside.FiveMethylcytidine), Is.True);
    }

    // M14 - default arguments = full substitution
    [Test]
    public void Substitute_DefaultFraction_IsFullSubstitution()
    {
        var mods = MrnaModifiedNucleosides.Substitute(Hairpin, ModifiedNucleoside.Pseudouridine);

        Assert.That(mods.Select(m => m.Position), Is.EqualTo(new[] { 3, 13, 15 }), "fraction default 1.0 (TestSpec section 2)");
    }

    // INV-1 - fraction 0 returns none
    [Test]
    public void Substitute_FractionZero_ReturnsNone()
    {
        Assert.That(MrnaModifiedNucleosides.Substitute(Hairpin, ModifiedNucleoside.Pseudouridine, 0.0), Is.Empty, "INV-1");
    }

    #endregion

    #region Substitute - partial (M15, INV-2)

    // M15 - 8 uridines: 25 / 50 / 100 / 0 % -> 2 / 4 / 8 / 0 (Miles 2026 fractions)
    [TestCase(0.25, 2)]
    [TestCase(0.5, 4)]
    [TestCase(1.0, 8)]
    [TestCase(0.0, 0)]
    public void Substitute_Partial_CountIsFractionOfUridines(double fraction, int expected)
    {
        var mods = MrnaModifiedNucleosides.Substitute(EightU, ModifiedNucleoside.N1MethylPseudouridine, fraction, seed: 7);

        Assert.That(mods, Has.Count.EqualTo(expected), "Miles 2026: 25/50/100 % of the uridines");
        Assert.That(mods.Select(m => m.Position).Distinct().Count(), Is.EqualTo(expected), "positions are distinct");
        Assert.That(mods.Select(m => m.Position), Is.SubsetOf(EightUPositions), "only U positions are modified (parent base)");
    }

    // M15 - same seed -> same list; f = 1 and f = 0 do not depend on the seed
    [Test]
    public void Substitute_Partial_SameSeedSameList()
    {
        var a = MrnaModifiedNucleosides.Substitute(EightU, ModifiedNucleoside.FiveMethoxyuridine, 0.5, seed: 11);
        var b = MrnaModifiedNucleosides.Substitute(EightU, ModifiedNucleoside.FiveMethoxyuridine, 0.5, seed: 11);

        Assert.That(b, Is.EqualTo(a), "deterministic for a fixed seed (INV-2, A2)");
    }

    [Test]
    public void Substitute_FullAndNone_AreIndependentOfSeed()
    {
        var full0 = MrnaModifiedNucleosides.Substitute(EightU, ModifiedNucleoside.Pseudouridine, 1.0, seed: 0);
        var full9 = MrnaModifiedNucleosides.Substitute(EightU, ModifiedNucleoside.Pseudouridine, 1.0, seed: 9);
        var none0 = MrnaModifiedNucleosides.Substitute(EightU, ModifiedNucleoside.Pseudouridine, 0.0, seed: 0);
        var none9 = MrnaModifiedNucleosides.Substitute(EightU, ModifiedNucleoside.Pseudouridine, 0.0, seed: 9);

        Assert.That(full9, Is.EqualTo(full0), "f = 1 is the full set for every seed");
        Assert.That(none9, Is.EqualTo(none0), "f = 0 is the empty set for every seed");
    }

    // INV-2 - count = round-half-away(f * N): 6 U, f = 0.25 -> 1.5 -> 2; 2 U, f = 0.25 -> 0.5 -> 1; 10 U, f = 0.25 -> 2.5 -> 3
    [TestCase("AUAUAUAUAUAU", 0.25, 2)]
    [TestCase("AUAU", 0.25, 1)]
    [TestCase("AUAUAUAUAUAUAUAUAUAU", 0.25, 3)]
    [TestCase("AUAUAU", 0.5, 2)] // 1.5 -> 2
    public void Substitute_Partial_RoundsHalfAwayFromZero(string rna, double fraction, int expected)
    {
        var mods = MrnaModifiedNucleosides.Substitute(rna, ModifiedNucleoside.Pseudouridine, fraction, seed: 3);

        Assert.That(mods, Has.Count.EqualTo(expected), "INV-2 / A2: round-half-away(f*N)");
    }

    // M15 - partial substitution of C analogue only touches C
    [Test]
    public void Substitute_PartialM5C_OnlyCytidines()
    {
        const string rna = "ACACACACGGUU"; // C at 1,3,5,7
        var mods = MrnaModifiedNucleosides.Substitute(rna, ModifiedNucleoside.FiveMethylcytidine, 0.5, seed: 2);

        Assert.That(mods, Has.Count.EqualTo(2));
        Assert.That(mods.Select(m => m.Position), Is.SubsetOf(new[] { 1, 3, 5, 7 }));
    }

    #endregion

    #region ValidateModifications (M16)

    // M16 - Psi at a C / A / G position is rejected (parent base is U)
    [TestCase(1)]  // C
    [TestCase(2)]  // A
    [TestCase(0)]  // G
    public void ValidateModifications_PsiOnNonUridine_Throws(int position)
    {
        var mods = new[] { new NucleosideModification(position, ModifiedNucleoside.Pseudouridine) };

        Assert.That(() => MrnaModifiedNucleosides.ValidateModifications(Hairpin, mods), NUnit.Framework.Throws.InstanceOf<ArgumentException>(),
            "A5/E4: the parent base of Psi is U");
    }

    // M16 - m5C at a U is rejected
    [Test]
    public void ValidateModifications_M5COnUridine_Throws()
    {
        var mods = new[] { new NucleosideModification(3, ModifiedNucleoside.FiveMethylcytidine) };

        Assert.That(() => MrnaModifiedNucleosides.ValidateModifications(Hairpin, mods), NUnit.Framework.Throws.InstanceOf<ArgumentException>(),
            "the parent base of m5C is C");
    }

    // M16 - position -1 and >= length
    [TestCase(-1)]
    [TestCase(18)]
    [TestCase(1000)]
    public void ValidateModifications_PositionOutOfRange_Throws(int position)
    {
        var mods = new[] { new NucleosideModification(position, ModifiedNucleoside.Pseudouridine) };

        Assert.That(() => MrnaModifiedNucleosides.ValidateModifications(Hairpin, mods), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(),
            "A5: 0-based positions 0 .. length-1");
    }

    // M16 - duplicate position (even with a different nucleoside)
    [Test]
    public void ValidateModifications_DuplicatePosition_Throws()
    {
        var mods = new[]
        {
            new NucleosideModification(3, ModifiedNucleoside.Pseudouridine),
            new NucleosideModification(3, ModifiedNucleoside.N1MethylPseudouridine),
        };

        Assert.That(() => MrnaModifiedNucleosides.ValidateModifications(Hairpin, mods), NUnit.Framework.Throws.InstanceOf<ArgumentException>(),
            "one modification per position");
    }

    // M16 - valid list does not throw and the check is the positive control of the negative ones above
    [Test]
    public void ValidateModifications_ValidList_DoesNotThrow()
    {
        var mods = new[]
        {
            new NucleosideModification(3, ModifiedNucleoside.Pseudouridine),
            new NucleosideModification(5, ModifiedNucleoside.FiveMethylcytidine),
        };

        Assert.That(() => MrnaModifiedNucleosides.ValidateModifications(Hairpin, mods), NUnit.Framework.Throws.Nothing, "U at 3 and C at 5");
    }

    #endregion

    #region Mixed classes (S3), case / DNA (S4), null / empty (S5)

    // S3 - m1Psi at some U and m5C at some C in one list (Andries 2015: m1Psi + m5C)
    [Test]
    public void Substitute_MixedClasses_AreDisjointAndAccepted()
    {
        const string rna = "CUCUCUCUGAAUCCUU";
        var u = MrnaModifiedNucleosides.Substitute(rna, ModifiedNucleoside.N1MethylPseudouridine, 0.5, seed: 1);
        var c = MrnaModifiedNucleosides.Substitute(rna, ModifiedNucleoside.FiveMethylcytidine, 0.5, seed: 1);
        var all = u.Concat(c).ToList();

        Assert.That(u.Select(m => m.Position).Intersect(c.Select(m => m.Position)), Is.Empty, "U and C positions are disjoint");
        Assert.That(() => MrnaModifiedNucleosides.ValidateModifications(rna, all), NUnit.Framework.Throws.Nothing, "Andries 2015: both classes in one construct");
    }

    // S4 / A6 - lower case and T read as U give the same positions
    [Test]
    public void Substitute_LowerCaseAndDna_SamePositions()
    {
        var upper = MrnaModifiedNucleosides.Substitute(Hairpin, ModifiedNucleoside.Pseudouridine, 1.0);
        var dna = MrnaModifiedNucleosides.Substitute("gcatacggaaacgtatgc", ModifiedNucleoside.Pseudouridine, 1.0);

        Assert.That(dna.Select(m => m.Position), Is.EqualTo(upper.Select(m => m.Position)), "A6: T read as U, case-insensitive");
    }

    // S5 - null arguments
    [Test]
    public void Substitute_NullRna_ThrowsArgumentNull()
    {
        Assert.That(() => MrnaModifiedNucleosides.Substitute(null!, ModifiedNucleoside.Pseudouridine), NUnit.Framework.Throws.TypeOf<ArgumentNullException>());
    }

    [Test]
    public void ValidateModifications_NullArguments_ThrowArgumentNull()
    {
        Assert.That(() => MrnaModifiedNucleosides.ValidateModifications(null!, []), NUnit.Framework.Throws.TypeOf<ArgumentNullException>(), "rna");
        Assert.That(() => MrnaModifiedNucleosides.ValidateModifications(Hairpin, null!), NUnit.Framework.Throws.TypeOf<ArgumentNullException>(), "mods");
    }

    // S5 - empty sequence -> empty list
    [Test]
    public void Substitute_EmptySequence_ReturnsEmptyList()
    {
        Assert.That(MrnaModifiedNucleosides.Substitute("", ModifiedNucleoside.Pseudouridine), Is.Empty);
    }

    // fraction outside [0, 1] is not a fraction of the uridines
    [TestCase(-0.1)]
    [TestCase(1.1)]
    [TestCase(double.NaN)]
    public void Substitute_FractionOutsideUnitInterval_Throws(double fraction)
    {
        Assert.That(() => MrnaModifiedNucleosides.Substitute(Hairpin, ModifiedNucleoside.Pseudouridine, fraction),
            NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(), "a fraction of the uridines lies in [0, 1] (Miles 2026)");
    }

    #endregion

    #region Text notation (C1)

    // C1 - ViennaRNA one-letter codes P (Psi), 1 (m1Psi), ? (m5C) round trip (rank-3 notation, Evidence E8).
    // Assumed signatures (not fixed by the TestSpec table): string ToModifiedString(string rna, IReadOnlyList<NucleosideModification>)
    // and (string Rna, IReadOnlyList<NucleosideModification> Modifications) ParseModifiedString(string text).
    [Test]
    public void ModifiedString_UsesViennaCodes_AndRoundTrips()
    {
        const string rna = "GCAUACGGAAACGUAUGC"; // U 3, 13, 15; C 1, 5, 11, 17
        var mods = new List<NucleosideModification>
        {
            new(3, ModifiedNucleoside.Pseudouridine),
            new(13, ModifiedNucleoside.N1MethylPseudouridine),
            new(5, ModifiedNucleoside.FiveMethylcytidine),
        };

        string text = MrnaModifiedNucleosides.ToModifiedString(rna, mods);
        var (parsedRna, parsedMods) = MrnaModifiedNucleosides.ParseModifiedString(text);

        Assert.That(text, Is.EqualTo(ExpectedText()),
            "P at 3, ? at 5, 1 at 13 (ViennaRNA codes)");
        Assert.That(parsedRna, Is.EqualTo(rna), "parent bases restored");
        Assert.That(parsedMods.OrderBy(m => m.Position), Is.EqualTo(mods.OrderBy(m => m.Position)), "round trip");
    }

    private static string ExpectedText()
    {
        char[] c = "GCAUACGGAAACGUAUGC".ToCharArray();
        c[3] = 'P';
        c[5] = '?';
        c[13] = '1';
        return new string(c);
    }

    #endregion
}
