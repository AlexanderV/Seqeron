using Seqeron.Genomics.Population;
using static Seqeron.Genomics.Population.PopulationGeneticsAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Population;

/// <summary>
/// Missing alleles inside haplotypes for EHH and iHS (audit item A17, test unit POP-SELECT-001).
///
/// Two sourced treatments (<see cref="MissingAlleleHandling"/>):
/// - AssumeShared: scikit-allel 1.3.13 <c>ihs</c> / <c>ihh01_scan</c> ("missing allele, assume sharing continues");
///   reference values below are scikit-allel's, sign flipped (this library's haplotype iHS is Voight's ln(iHH_A/iHH_D)).
///   In a 200-data-set comparison (8-40 haplotypes, 25-70 markers, up to 25 % missing) 4493 finite scores agreed to 4.4e-16
///   with identical NaN positions.
/// - ExcludeChromosome: rehh 3.2.3 <c>calc_ehh</c> (<c>update_hap</c>): the chromosome leaves its haplotype group at the marker
///   where it is missing. 644,452 EHH values (466,028 from data with missing alleles) agreed to 5e-16. The only
///   disagreements (816 of 681,554 values) start where every chromosome of a multi-member haplotype group is missing at the same
///   marker: rehh's loop then skips the next group and mis-indexes the haplotype array (an artefact of its C code; the group
///   removal documented in <c>update_hap</c> is what is implemented here).
/// The 14-marker, 8-haplotype data set is a random draw from that comparison with ~10 % missing calls ('.').
/// </summary>
[TestFixture]
public class PopulationGeneticsAnalyzer_MissingHaplotypeAlleles_Tests
{
    private static readonly int[] Positions = new[] { 5000, 9000, 9500, 13500, 14000, 16000, 16500, 18500, 19000, 19500, 23500, 25500, 26000, 27000 };

    private static readonly string[] Haplotypes =
    [
        "00101010100111", "10000110001110", "111101.1100101", "01110011011111", "1.1110.0000010", "1011.10011.11.", "00100001111001", "10.00011101101"
    ];

    // scikit-allel ihs(min_maf=0, min_ehh=0.05), as ln(iHH_1/iHH_0): 0 = ancestral, 1 = derived.
    private static readonly double[] AlleleNoEdges = new[] { double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, 0.3085887572710947, 0.6931471805599453, 0.02702867238791942, 0.32208349916911355, double.NaN, -0.2595111954850844, double.NaN, double.NaN, double.NaN };
    private static readonly double[] AlleleEdges = new[] { 0.2803019651541585, 0.3044891907681621, double.NaN, 0.15942773692810217, 0.08883121370661583, 0.3085887572710947, 0.6931471805599453, 0.02702867238791942, 0.32208349916911355, 0.35097692282409465, -0.2595111954850844, 1.1755733298042381, 0.6601073264817453, -0.1743533871447778 };

    // rehh 3.2.3 calc_ehh EHH curves, integrated with this library's trapezoid/cutoff rule; ln(iHH_A/iHH_D).
    private static readonly double[] RehhNoEdges = new[] { double.NaN, double.NaN, double.NaN, double.NaN, 0.42308670945798443, 0.11630045569616083, -0.6931471805599453, -0.3471961999841886, -0.4478858239921178, -0.2663722858650298, 0.2595111954850846, double.NaN, double.NaN, double.NaN };
    private static readonly double[] RehhEdges = new[] { 0.30748469974796006, -0.5643143087169767, double.NaN, -0.0763729787845741, 0.42308670945798443, 0.11630045569616083, -0.6931471805599453, -0.3471961999841886, -0.4478858239921178, -0.2663722858650298, 0.2595111954850846, -1.000631880307906, -0.26236426446749156, 0.17435338714477774 };

    private static readonly double[] RehhEhhAncestralAtMarker6 = new[] { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
    private static readonly double[] RehhEhhDerivedAtMarker6 = new[] { 0.0, 0.0, 0.0, 0.0, 0.166666666666667, 0.5, 1.0, 0.333333333333333, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };

    private static IhsOptions Options(MissingAlleleHandling handling, bool edges) =>
        new() { MinMaf = 0, IncludeEdges = edges, MissingData = handling };

    private static void AssertScores(double[] expectedVoight, MissingAlleleHandling handling, bool edges, bool negate)
    {
        for (int m = 0; m < Positions.Length; m++)
        {
            double expected = negate ? -expectedVoight[m] : expectedVoight[m];
            double actual;
            try
            {
                actual = CalculateIHS(Haplotypes, Positions, m, Options(handling, edges)).UnstandardizedIHS;
            }
            catch (ArgumentException)
            {
                actual = double.NaN; // monomorphic core after missing calls are dropped
            }

            if (double.IsNaN(expected))
                Assert.That(actual, Is.NaN, $"marker {m}");
            else
                Assert.That(actual, Is.EqualTo(expected).Within(1e-12), $"marker {m}");
        }
    }

    [Test]
    public void AssumeShared_NoEdges_MatchesScikitAllelIhs() =>
        AssertScores(AlleleNoEdges, MissingAlleleHandling.AssumeShared, edges: false, negate: true);

    [Test]
    public void AssumeShared_IncludeEdges_MatchesScikitAllelIhs() =>
        AssertScores(AlleleEdges, MissingAlleleHandling.AssumeShared, edges: true, negate: true);

    [Test]
    public void AssumeShared_IsTheDefault() =>
        Assert.That(new IhsOptions().MissingData, Is.EqualTo(MissingAlleleHandling.AssumeShared));

    [Test]
    public void ExcludeChromosome_NoEdges_MatchesRehhEhhCurves() =>
        AssertScores(RehhNoEdges, MissingAlleleHandling.ExcludeChromosome, edges: false, negate: false);

    [Test]
    public void ExcludeChromosome_IncludeEdges_MatchesRehhEhhCurves() =>
        AssertScores(RehhEdges, MissingAlleleHandling.ExcludeChromosome, edges: true, negate: false);

    [Test]
    public void ExcludeChromosome_EhhDecay_MatchesRehhCalcEhh()
    {
        foreach (var (allele, expected) in new[] { ('0', RehhEhhAncestralAtMarker6), ('1', RehhEhhDerivedAtMarker6) })
        {
            var curve = CalculateEhhDecay(Haplotypes, 6, allele, MissingAlleleHandling.ExcludeChromosome);
            for (int i = 0; i < expected.Length; i++)
            {
                if (expected[i] > 0)
                    Assert.That(curve[i], Is.EqualTo(expected[i]).Within(1e-12), $"allele {allele} marker {i}");
                else
                    Assert.That(double.IsNaN(curve[i]) || curve[i] == 0, Is.True, $"allele {allele} marker {i}: rehh stops (EHH 0)");
            }
        }
    }

    // ---- hand-checkable window: chromosomes 1.1, 111, 101, 111 (core allele 1 at marker 0) ----

    private static readonly string[] Window = { "1.1", "111", "101", "111" };

    [Test]
    public void CalculateEhh_Window_AssumeSharedKeepsCompatiblePairs()
    {
        // pairs: (1.1,111) (1.1,101) (1.1,111) (111,111) compatible; (111,101) x2 differ -> 4 of 6.
        Assert.That(CalculateEhh(Window, MissingAlleleHandling.AssumeShared), Is.EqualTo(4.0 / 6.0).Within(1e-15));
    }

    [Test]
    public void CalculateEhh_Window_ExcludeChromosomeDropsTheMissingOne()
    {
        // rehh calc_ehh on this window gives 1/3: 1.1 is removed at marker 1, leaving 111, 101, 111 -> 1 identical pair of 3.
        Assert.That(CalculateEhh(Window, MissingAlleleHandling.ExcludeChromosome), Is.EqualTo(1.0 / 3.0).Within(1e-15));
    }

    [Test]
    public void CalculateEhhDecay_Window_BothTreatments()
    {
        var shared = CalculateEhhDecay(Window, 0, '1', MissingAlleleHandling.AssumeShared);
        var excluded = CalculateEhhDecay(Window, 0, '1', MissingAlleleHandling.ExcludeChromosome);
        Assert.Multiple(() =>
        {
            Assert.That(shared, Is.EqualTo(new[] { 1.0, 4.0 / 6.0, 4.0 / 6.0 }).Within(1e-15));
            Assert.That(excluded, Is.EqualTo(new[] { 1.0, 1.0 / 3.0, 1.0 / 3.0 }).Within(1e-15));
        });
    }

    [Test]
    public void WithoutMissingAlleles_BothTreatmentsAgreeWithPlainEhh()
    {
        var plain = new[] { "1100", "1101", "1110", "1100", "1011" };
        double expected = CalculateEhh(plain);
        Assert.Multiple(() =>
        {
            Assert.That(CalculateEhh(plain, MissingAlleleHandling.AssumeShared), Is.EqualTo(expected).Within(1e-15));
            Assert.That(CalculateEhh(plain, MissingAlleleHandling.ExcludeChromosome), Is.EqualTo(expected).Within(1e-15));
        });
    }

    [Test]
    public void ExcludeChromosome_ChromosomeAlone_IsNeverRemoved()
    {
        // rehh update_hap: a haplotype group of one chromosome is neither split nor removed (even at a missing allele).
        // Groups after marker 1: {11, 11} and {01} (singleton); the singleton stays through its missing marker 2.
        var haps = new[] { "11.", "11.", "01." };
        // Marker 0 splits {0,1} | {2}; marker 1 keeps them; marker 2: group {0,1} loses both (missing) -> group vanishes,
        // the singleton remains, N = 1 < 2 -> EHH undefined.
        Assert.That(CalculateEhh(haps, MissingAlleleHandling.ExcludeChromosome), Is.NaN);
    }

    [Test]
    public void MissingCoreAllele_ChromosomeIsLeftOutOfBothGroups()
    {
        // Chromosomes whose core allele is missing belong to neither core group (scikit-allel ihh01_scan; rehh init_allele_hap):
        // adding them changes nothing, whatever they carry elsewhere.
        const int core = 6;
        var known = Haplotypes.Where(h => h[core] != '.').ToList();
        var extra = new[] { new string('1', Positions.Length), new string('0', Positions.Length) }
            .Select(h => h.Remove(core, 1).Insert(core, ".")).ToArray();
        foreach (var handling in new[] { MissingAlleleHandling.AssumeShared, MissingAlleleHandling.ExcludeChromosome })
        {
            var options = Options(handling, true);
            var without = CalculateIHS(known, Positions, core, options);
            var with = CalculateIHS(known.Concat(extra).ToList(), Positions, core, options);
            Assert.That(with.UnstandardizedIHS, Is.EqualTo(without.UnstandardizedIHS).Within(1e-15), handling.ToString());
            Assert.That(with.DerivedAlleleFrequency, Is.EqualTo(without.DerivedAlleleFrequency));
        }
    }

    [Test]
    public void MissingAllelesOption_CustomSymbolAndValidation()
    {
        var custom = new IhsOptions { MissingAlleles = "N", MinMaf = 0, IncludeEdges = true };
        var dotted = Options(MissingAlleleHandling.AssumeShared, true);
        var withN = Haplotypes.Select(h => h.Replace('.', 'N')).ToArray();
        for (int m = 0; m < Positions.Length; m++)
        {
            double a, b;
            try { a = CalculateIHS(Haplotypes, Positions, m, dotted).UnstandardizedIHS; } catch (ArgumentException) { a = double.NaN; }
            try { b = CalculateIHS(withN, Positions, m, custom).UnstandardizedIHS; } catch (ArgumentException) { b = double.NaN; }
            Assert.That(b, Is.EqualTo(a).Within(1e-15).Or.NaN, $"marker {m}");
        }
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateIHS(Haplotypes, Positions, 6, new IhsOptions { MissingAlleles = "0." }));
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateIHS(Haplotypes, Positions, 6, new IhsOptions { MissingData = (MissingAlleleHandling)5 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateEhh(Window, (MissingAlleleHandling)5));
        Assert.Throws<ArgumentNullException>(() => CalculateEhh(null!, MissingAlleleHandling.AssumeShared));
        Assert.Throws<ArgumentException>(() => CalculateEhh(new[] { "11", "1" }, MissingAlleleHandling.AssumeShared));
    }

    [Test]
    public void OtherCharactersAreStillAlleles()
    {
        // 'X' is an allele symbol, not a missing call: the two chromosomes differ.
        Assert.That(CalculateEhh(new[] { "1X", "11" }, MissingAlleleHandling.AssumeShared), Is.EqualTo(0));
    }
}
