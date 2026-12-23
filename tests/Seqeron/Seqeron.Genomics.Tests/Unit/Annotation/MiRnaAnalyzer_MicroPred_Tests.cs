using Seqeron.Genomics.Analysis;
using static Seqeron.Genomics.Annotation.MiRnaAnalyzer;
using static Seqeron.Genomics.Tests.Unit.Annotation.MiRnaMicroPredReferenceData;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

/// <summary>
/// MIRNA-MICROPRED-001: the structure features of microPred (Batuwita and Palade 2009, Bioinformatics 25:989) —
/// dF (Fiedler value of the RNA tree graph), dS and dS/L (entropy change, melt.pl formula).
/// Oracles: (1) closed forms of the Laplacian spectrum of path and star graphs (Fiedler 1973); (2) the 1973 per-hairpin dF
/// values of the package output shipped with SMIRP/HuntMi (excerpt in MiRnaMicroPredReferenceData; the rule reproduces all of
/// them); (3) the five hairpin examples of the NNDB Turner pages (5.3), whose free energies and enthalpies are sums of
/// published parameters; (4) ViennaRNA 2.8 temperature slope (reported in the unit report) and the package dS values
/// (statistical agreement only: the package used Turner 1999 / UNAfold, the library is Turner 2004).
/// </summary>
[TestFixture]
public class MiRnaAnalyzer_MicroPred_Tests
{
    private static string Repeat(string unit, int count) => string.Concat(Enumerable.Repeat(unit, count));

    // MPD1 - a helix closed by a hairpin is two vertices joined by an edge: eigenvalues 0 and 2.
    [Test]
    public void Df_SingleHelixWithHairpin_IsTwo()
        => Assert.That(CalculateMicroPredFiedlerValue("((((....))))"), Is.EqualTo(2.0).Within(1e-12));

    // MPD2 - k two-nucleotide bulges in a chain give the path graph P(k+2): second eigenvalue 2 - 2cos(pi/(k+2)).
    [TestCase(1)]
    [TestCase(2)]
    [TestCase(3)]
    [TestCase(5)]
    [TestCase(8)]
    public void Df_ChainOfBulges_IsPathGraphClosedForm(int bulges)
    {
        string structure = Repeat("((..", bulges) + "((...))" + Repeat("))", bulges);
        Assert.That(CalculateMicroPredFiedlerValue(structure), Is.EqualTo(2 - 2 * Math.Cos(Math.PI / (bulges + 2))).Within(1e-12));
    }

    // MPD3 - exterior loop, multiloop and two hairpins form the star K(1,3): Laplacian eigenvalues 0, 1, 1, 4.
    [Test]
    public void Df_MultiloopWithTwoHairpins_IsStarGraph()
        => Assert.That(CalculateMicroPredFiedlerValue("((.((...)).((...)).))"), Is.EqualTo(1.0).Within(1e-12));

    // MPD4 - a 1x1 mismatch and a 1-nt bulge are absorbed into the helix (no vertex); a 1x2 loop or a 2-nt bulge is a vertex.
    [TestCase("(((.(((...))).)))", 2.0)]
    [TestCase("(((.(((...)))))) ", 2.0)]
    [TestCase("(((.(((...)))..)))", 1.0)]
    [TestCase("(((..(((...)))))) ", 1.0)]
    public void Df_SmallLoops_AbsorbedOrCounted(string structure, double expected)
        => Assert.That(CalculateMicroPredFiedlerValue(structure.Trim()), Is.EqualTo(expected).Within(1e-12));

    // MPD5 - helices of one base pair are removed; without any helix the graph has one vertex and dF is 0 (Fiedler's convention).
    [TestCase(".(...).")]
    [TestCase(".....")]
    [TestCase("")]
    public void Df_NoHelix_IsZero(string structure)
        => Assert.That(CalculateMicroPredFiedlerValue(structure), Is.EqualTo(0.0));

    // MPD6 - package behaviour (12 shipped hairpins, class "outer lone pair at position 0"): a lone pair that starts at
    // position 0 stays a helix, any other lone pair is removed and its loops merge into the exterior loop.
    [Test]
    public void Df_OuterLonePairAtPositionZero_IsKept()
    {
        Assert.That(CalculateMicroPredFiedlerValue("(..((...))..)"), Is.EqualTo(1.0).Within(1e-12));
        Assert.That(CalculateMicroPredFiedlerValue(".(..((...))..)"), Is.EqualTo(2.0).Within(1e-12));
    }

    // MPD7 - every bracket family is the same pair; crossing pairs and unbalanced strings are rejected.
    [Test]
    public void Df_BracketFamilies_And_InvalidInput()
    {
        Assert.That(CalculateMicroPredFiedlerValue("[[..[[...]]]]"), Is.EqualTo(CalculateMicroPredFiedlerValue("((..((...))))")));
        Assert.Throws<ArgumentNullException>(() => CalculateMicroPredFiedlerValue(null!));
        Assert.Throws<ArgumentException>(() => CalculateMicroPredFiedlerValue("(((..)"));
        Assert.Throws<ArgumentException>(() => CalculateMicroPredFiedlerValue("(([[))]]"));
    }

    // MPD8 - the package's own dF for 37 shipped hairpins covering every lone-pair class (|difference| below the six printed decimals).
    [Test]
    public void Df_ShippedPackageOutput_Excerpt()
    {
        Assert.That(DfRows, Has.Length.EqualTo(37));
        foreach (var (cls, structure, df) in DfRows)
            Assert.That(CalculateMicroPredFiedlerValue(structure), Is.EqualTo(df).Within(1e-5), cls + ": " + structure);
    }

    // MPE1 - the five hairpin examples of NNDB Turner 2004 section 5.3 (rna.urmc.rochester.edu/NNDB, opened 2026-12-23):
    // dG37 = sum of published free energies (printed to 0.1), dH = sum of published enthalpies. The library's enthalpies are
    // ViennaRNA's (rounded to 0.1 kcal/mol) so dH may differ from the NNDB two-decimal sums by rounding only.
    private static readonly (string Name, string Sequence, string Structure, double Dg, double Dh)[] NndbExamples =
    {
        // CG-AU, AU-CG, CG-AU stacks + AU end + (AU followed by AA) + hairpin initiation (6)
        ("6-nt loop", "CACAAAAAAAUGUG", "((((......))))",
            -2.11 - 2.24 - 2.11 + 0.45 - 0.8 + 5.4, -10.44 - 11.40 - 10.44 + 3.72 - 3.9 - 2.9),
        // ... + (AU followed by GG) + GG first mismatch -0.8 (no enthalpy term) + initiation (5)
        ("5-nt loop, GG first mismatch", "CACAGAAAGUGUG", "((((.....))))",
            -2.11 - 2.24 - 2.11 + 0.45 - 0.8 - 0.8 + 5.7, -10.44 - 11.40 - 10.44 + 3.72 - 3.5 + 3.6),
        // CG-AU, AU-CG, CG-CG stacks + special tetraloop CcgagG (dG +3.5, dH -6.6)
        ("special tetraloop CCGAGG", "CACCCGAGGGUG", "((((....))))",
            -2.11 - 2.24 - 3.26 + 3.5, -10.44 - 11.40 - 13.39 - 6.6),
        // all-C loop: AU followed by CC, initiation (6), 6 x A + B (dG 0.3, 1.6; dH 3.4, 7.6)
        ("6-nt all-C loop", "CACACCCCCCUGUG", "((((......))))",
            -2.11 - 2.24 - 2.11 + 0.45 - 0.7 + 5.4 + 6 * 0.3 + 1.6, -10.44 - 11.40 - 10.44 + 3.72 + 6.0 - 2.9 + 6 * 3.4 + 7.6),
        // CG-GC, GC-GC, GC-GU stacks + GU end + (GU followed by GG) + GG mismatch + initiation (5) + special GU closure (-2.2, dH -14.8)
        ("5-nt loop, special GU closure", "CGGGGAAAGUCCG", "((((.....))))",
            -2.36 - 3.26 - 1.53 + 0.45 - 0.8 - 0.8 + 5.7 - 2.2, -10.64 - 13.39 - 8.33 + 3.72 - 3.5 + 3.6 - 14.8),
    };

    [TestCaseSource(nameof(NndbExampleIndices))]
    public void Enthalpy_NndbHairpinExamples(int index)
    {
        var (name, sequence, structure, dg, dh) = NndbExamples[index];
        Assert.That(RnaSecondaryStructure.CalculateFreeEnergy(sequence, structure), Is.EqualTo(dg).Within(0.006), name + " dG");
        Assert.That(CalculateMicroPredEnthalpy(sequence, structure), Is.EqualTo(dh).Within(0.08), name + " dH");
    }

    private static IEnumerable<int> NndbExampleIndices() => Enumerable.Range(0, NndbExamples.Length);

    // MPE2 - dS = 1000 (dH - dG) / 310.15 (melt.pl) and dG(T) is linear in T through (dH, dS): dG(T) = dH - T dS / 1000.
    [Test]
    public void Entropy_MeltPlFormula_AndLinearityInTemperature()
    {
        var (sequence, structure, _) = DsRows[0];
        double dh = CalculateMicroPredEnthalpy(sequence, structure);
        double dg = RnaSecondaryStructure.CalculateFreeEnergy(sequence, structure);
        double ds = CalculateMicroPredEntropy(sequence, structure);
        Assert.That(ds, Is.EqualTo(1000.0 * (dh - dg) / 310.15).Within(1e-9));
        Assert.That(CalculateMicroPredEntropyPerLength(sequence, structure), Is.EqualTo(ds / sequence.Length).Within(1e-12));
        foreach (double kelvin in new[] { 278.15, 298.15, 330.15 })
        {
            double expected = dh - kelvin * ds / 1000.0;
            // the 37 C value is rounded to 0.01, so the line through (dH, dS) hits it within that rounding scaled by T/310.15
            Assert.That(RnaSecondaryStructure.CalculateFreeEnergy(sequence, structure, kelvin), Is.EqualTo(expected).Within(0.02), $"T={kelvin}");
        }
    }

    // MPE3 - package dS on the package's own structures: statistical agreement only (Turner 2004 vs the package's Turner 1999 /
    // UNAfold). Measured on all 1973 shipped hairpins: Pearson 0.929, median |relative difference| 10 %, mean difference
    // +10 cal/(mol K); this 24-row excerpt (hairpins up to 90 nt, so a narrower range and a lower correlation) is checked with margins.
    [Test]
    public void Entropy_ShippedPackageOutput_StatisticalAgreement()
    {
        var ours = DsRows.Select(r => CalculateMicroPredEntropy(r.Sequence, r.Structure)).ToArray();
        var theirs = DsRows.Select(r => r.Ds).ToArray();
        double mo = ours.Average(), mt = theirs.Average();
        double corr = ours.Zip(theirs, (a, b) => (a - mo) * (b - mt)).Sum()
            / Math.Sqrt(ours.Sum(a => (a - mo) * (a - mo)) * theirs.Sum(b => (b - mt) * (b - mt)));
        var relative = ours.Zip(theirs, (a, b) => Math.Abs(a - b) / Math.Abs(b)).OrderBy(x => x).ToArray();
        Assert.That(corr, Is.GreaterThan(0.5));
        Assert.That(relative[relative.Length / 2], Is.LessThan(0.2));
        Assert.That(ours.All(v => v < 0), Is.True, "folding lowers the entropy");
    }

    // MPS1 - ComputeMicroPredStructureFeatures: default structure = canonical MFE fold; fields consistent; T = U, case-insensitive.
    [Test]
    public void ComputeFeatures_DefaultsToCanonicalMfe_AndIsConsistent()
    {
        string rna = DsRows[3].Sequence;
        var f = ComputeMicroPredStructureFeatures(rna);
        var mfe = RnaSecondaryStructure.CalculateMfeStructure(rna);
        Assert.That(f.DotBracket, Is.EqualTo(mfe.DotBracket));
        Assert.That(f.FreeEnergy, Is.EqualTo(mfe.FreeEnergy).Within(1e-9));
        Assert.That(f.Df, Is.EqualTo(CalculateMicroPredFiedlerValue(mfe.DotBracket)));
        Assert.That(f.Ds, Is.EqualTo(CalculateMicroPredEntropy(rna, mfe.DotBracket)).Within(1e-9));
        Assert.That(f.DsPerLength, Is.EqualTo(f.Ds / rna.Length).Within(1e-12));
        Assert.That(ComputeMicroPredStructureFeatures(rna.Replace('U', 't').ToLowerInvariant()), Is.EqualTo(f));
        var given = ComputeMicroPredStructureFeatures(rna, DsRows[3].Structure);
        Assert.That(given.DotBracket, Is.EqualTo(DsRows[3].Structure));
    }

    [Test]
    public void Entropy_InvalidInput_Throws()
    {
        Assert.Throws<ArgumentNullException>(() => ComputeMicroPredStructureFeatures(null!));
        Assert.Throws<ArgumentException>(() => ComputeMicroPredStructureFeatures(""));
        Assert.Throws<ArgumentException>(() => CalculateMicroPredEntropyPerLength("", ""));
        Assert.Throws<ArgumentException>(() => CalculateMicroPredEntropy("GGGAAACCC", "(((..)))"));
    }
}
