// PROTMOTIF-CC-001 — Coiled-coil prediction (COILS)
// Evidence: docs/Evidence/PROTMOTIF-CC-001-Evidence.md
// TestSpec: tests/TestSpecs/PROTMOTIF-CC-001.md
// Method:   Lupas A, Van Dyke M, Stock J (1991) Science 252:1162-1164.
// Oracles:  ncoils 2002 (Russell & Lupas; Debian package ncoils 2002-9) and EMBOSS 6.6.0 pepcoil. The values below are
//           their output, or closed-form geometric means of the entries of the ncoils matrix files.
//           tools/review/oracles/B14/coiled_coil_ncoils_oracle.py reproduces them.

using CoiledCoilMatrix = Seqeron.Genomics.Analysis.ProteinMotifFinder.CoiledCoilMatrix;
using CoiledCoilOptions = Seqeron.Genomics.Analysis.ProteinMotifFinder.CoiledCoilOptions;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
[Category("PROTMOTIF-CC-001")]
public class ProteinMotifFinder_PredictCoiledCoils_Tests
{
    // ncoils prints three decimals.
    private const double PrintedPrecision = 0.00051;

    // Seryl-tRNA synthetase of T. thermophilus (PDB 1SRY chain A), the example of the ncoils README.
    private const string SerylTrnaSynthetase =
        "MVDLKRLRQEPEVFHRAIREKGVALDLEALLALDREVQELKKRLQEVQTERNQVAKRVPKAPPEEKEALIARGKALGEEA" +
        "KRLEEALREKEARLEALLLQVPLPPWPGAPVGGEEANREIKRVGGPPEFSFPPLDHVALMEKNGWWEPRISQVSGSRSYA" +
        "LKGDLALYELALLRFAMDFMARRGFLPMTLPSYAREKAFLGTGHFPAYRDQVWAIAETDLYLTGTAEVVLNALHSGEILP" +
        "YEALPLRYAGYAPAFRSEAGSFGKDVRGLMRVHQFHKVEQYVLTEASLEASDRAFQELLENAEEILRLLELPYRLVEVAT" +
        "GDMGPGKWRQVDIEVYLPSEGRYRETHSCSALLDWQARRANLRYRDPEGRVRYAYTLNNTALATPRILAMLLENHQLQDG" +
        "RVRVPQALIPYMGKEVLEPCG";

    // GCN4_YEAST (UniProt P03069), the example of the EMBOSS pepcoil manual.
    private const string Gcn4 =
        "MSEYQPSLFALNPMGFSPLDGSKSTNENVSASTSTAKPMVGQLIFDKFIKTEEDPIIKQDTPSNLDFDFALPQTATAPDA" +
        "KTVLPIPELDDAVVESFFSSSTDSTPMFEYENLEDNSKEWTSLFDNDIPVTTDDVSLADKAIESTEEVSLVPSNLEVSTT" +
        "SFLPTPVLEDAKLTQTRKVKKPNSVVKKSHHVGKDDESRLDHLGVVAYNRKQRSIPLSPIVPESSDPAALKRARNTEAAR" +
        "RSRARKLQRMKQLEDKVEELLSKNYHLENEVARLKKLVGER";

    // GCN4 leucine zipper (P03069 residues 249-281).
    private const string LeucineZipper = "RMKQLEDKVEELLSKNYHLENEVARLKKLVGER";

    private static string Repeat(string unit, int times) => string.Concat(Enumerable.Repeat(unit, times));

    #region Published examples

    // M1 — ncoils README: "ncoils -f < 1srya.fa" (window 21) masks residues 30-57 and 66-100, "63 in coil".
    [Test]
    public void PredictCoiledCoils_SerylTrnaSynthetase_MatchesNcoilsReadme()
    {
        var regions = ProteinMotifFinder.PredictCoiledCoils(SerylTrnaSynthetase, windowSize: 21).ToList();

        Assert.That(regions.Select(r => (r.Start, r.End)), Is.EqualTo(new[] { (29, 56), (65, 99) }));
        Assert.That(regions.Sum(r => r.End - r.Start + 1), Is.EqualTo(63));
    }

    // M2 — EMBOSS manual, pepcoil gcn4_yeast: score 1.910, Max_coil_pos 249, residues 233-281.
    // (pepcoil's probability uses slightly wider distributions; on this protein the region is the same.)
    [Test]
    public void PredictCoiledCoils_Gcn4AllRegistersMtk_MatchesPepcoilManual()
    {
        var options = new CoiledCoilOptions { Matrix = CoiledCoilMatrix.Mtk, ScoreAllRegisters = true };

        var regions = ProteinMotifFinder.PredictCoiledCoils(Gcn4, options).ToList();
        var profile = ProteinMotifFinder.PredictCoiledCoilProfile(Gcn4, options);

        Assert.Multiple(() =>
        {
            Assert.That(regions.Select(r => (r.Start, r.End)), Is.EqualTo(new[] { (232, 280) }));
            Assert.That(profile.Max(r => r.Score), Is.EqualTo(1.910).Within(PrintedPrecision));
            Assert.That(profile.MaxBy(r => r.Score).Position, Is.EqualTo(249 - 1));
        });
    }

    #endregion

    #region ncoils cross-check

    // M3 — highest score and probability, and the frame string, printed by ncoils for the zipper in every setting.
    [TestCase(CoiledCoilMatrix.Mtidk, 14, false, 2.100, 0.998, "aabcdefgabcdefgabcdefgabcdefgefgg")]
    [TestCase(CoiledCoilMatrix.Mtidk, 14, true, 2.250, 0.998, "aabcdefgabcdefgabcdefgabcdefgefgg")]
    [TestCase(CoiledCoilMatrix.Mtidk, 21, false, 1.810, 0.999, "aabcdefgabcdefgabcdefgabcdefgefgg")]
    [TestCase(CoiledCoilMatrix.Mtidk, 21, true, 1.989, 1.000, "aabcdefgabcdefgabcdefgabcdefgefgg")]
    [TestCase(CoiledCoilMatrix.Mtidk, 28, false, 1.758, 1.000, "aabcdefgabcdefgabcdefgabcdefgefgg")]
    [TestCase(CoiledCoilMatrix.Mtidk, 28, true, 1.946, 1.000, "aabcdefgabcdefgabcdefgabcdefgefgg")]
    [TestCase(CoiledCoilMatrix.Mtk, 14, false, 2.294, 0.998, "aabcdefgabcdefgabcdefgabcdefgefgg")]
    [TestCase(CoiledCoilMatrix.Mtk, 14, true, 2.421, 0.993, "aabcdefgabcdefgabcdefgefgabcdefgg")]
    [TestCase(CoiledCoilMatrix.Mtk, 21, false, 1.926, 0.999, "aabcdefgabcdefgabcdefgabcdefgefgg")]
    [TestCase(CoiledCoilMatrix.Mtk, 21, true, 2.054, 0.999, "aabcdefgabcdefgabcdefgabcdefgefgg")]
    [TestCase(CoiledCoilMatrix.Mtk, 28, false, 1.822, 1.000, "aabcdefgabcdefgabcdefgabcdefgefgg")]
    [TestCase(CoiledCoilMatrix.Mtk, 28, true, 1.986, 1.000, "aabcdefgabcdefgabcdefgabcdefgefgg")]
    public void PredictCoiledCoilProfile_LeucineZipper_MatchesNcoils(
        CoiledCoilMatrix matrix, int window, bool weighted, double score, double probability, string frames)
    {
        var profile = ProteinMotifFinder.PredictCoiledCoilProfile(
            LeucineZipper,
            new CoiledCoilOptions { Matrix = matrix, WindowSize = window, WeightCorePositions = weighted });

        Assert.Multiple(() =>
        {
            Assert.That(profile.Max(r => r.Score), Is.EqualTo(score).Within(PrintedPrecision));
            Assert.That(profile.Max(r => r.Probability), Is.EqualTo(probability).Within(PrintedPrecision));
            Assert.That(string.Concat(profile.Select(r => r.HeptadPosition)), Is.EqualTo(frames));
        });
    }

    // M4 — per-residue ncoils lines for the zipper, window 28: residues 1, 2, 30 and 33.
    [TestCase(0, 0.821, 0.000)]
    [TestCase(1, 1.758, 1.000)]
    [TestCase(29, 1.213, 0.014)]
    [TestCase(32, 0.942, 0.000)]
    public void PredictCoiledCoilProfile_LeucineZipperResidues_MatchNcoils(int position, double score, double probability)
    {
        var residue = ProteinMotifFinder.PredictCoiledCoilProfile(LeucineZipper)[position];

        Assert.Multiple(() =>
        {
            Assert.That(residue.Position, Is.EqualTo(position));
            Assert.That(residue.Score, Is.EqualTo(score).Within(PrintedPrecision));
            Assert.That(residue.Probability, Is.EqualTo(probability).Within(PrintedPrecision));
        });
    }

    // M5 — the two register rules on GCN4 (ncoils -win 28: residues 236-277; seven registers: 231-281).
    [TestCase(false, 235, 276)]
    [TestCase(true, 230, 280)]
    public void PredictCoiledCoils_Gcn4_RegisterRules(bool allRegisters, int start, int end)
    {
        var regions = ProteinMotifFinder.PredictCoiledCoils(
            Gcn4, new CoiledCoilOptions { ScoreAllRegisters = allRegisters }).ToList();

        Assert.That(regions.Select(r => (r.Start, r.End)), Is.EqualTo(new[] { (start, end) }));
    }

    #endregion

    #region Closed-form scores

    // M6 — "LEALEKK" in register a..g: score = seventh root of the product of the seven matrix entries.
    [Test]
    public void PredictCoiledCoilProfile_PerfectHeptads_ScoreIsGeometricMean()
    {
        double[] entries = [2.998, 3.351, 1.077, 3.852, 4.868, 1.686, 2.027]; // L(a) E(b) A(c) L(d) E(e) K(f) K(g)
        double expected = Math.Pow(entries.Aggregate((x, y) => x * y), 1.0 / 7);

        var profile = ProteinMotifFinder.PredictCoiledCoilProfile(Repeat("LEALEKK", 5));

        Assert.That(profile.Select(r => r.Score), Is.All.EqualTo(expected).Within(1e-12));
        Assert.That(string.Concat(profile.Select(r => r.HeptadPosition)), Is.EqualTo(Repeat("abcdefg", 5)));
    }

    // M7 — weighting: a and d count 2.5 times, divisor 5 + 2 * 2.5 = 10 per heptad.
    [Test]
    public void PredictCoiledCoilProfile_WeightedCore_ScoreIsWeightedGeometricMean()
    {
        double core = Math.Pow(2.998 * 3.852, 2.5);
        double expected = Math.Pow(core * 3.351 * 1.077 * 4.868 * 1.686 * 2.027, 0.1);

        var profile = ProteinMotifFinder.PredictCoiledCoilProfile(
            Repeat("LEALEKK", 5), new CoiledCoilOptions { WeightCorePositions = true });

        Assert.That(profile.Select(r => r.Score), Is.All.EqualTo(expected).Within(1e-12));
    }

    // M8 — probability of poly-Ala (window 28): S = 1.129197, P = G_cc / (30 G_g + G_cc) with N(1.69, 0.18), N(0.80, 0.18).
    [Test]
    public void PredictCoiledCoilProfile_PolyAlanine_ProbabilityFromTheTwoGaussians()
    {
        double score = Math.Pow(1.283 * 1.364 * 1.077 * 2.219 * 0.490 * 1.265 * 0.903, 1.0 / 7);
        double coil = Math.Exp(-0.5 * Math.Pow((score - 1.69) / 0.18, 2)) / 0.18;
        double globular = Math.Exp(-0.5 * Math.Pow((score - 0.80) / 0.18, 2)) / 0.18;

        var profile = ProteinMotifFinder.PredictCoiledCoilProfile(new string('A', 40));

        Assert.That(profile.Select(r => r.Probability), Is.All.EqualTo(coil / (30 * globular + coil)).Within(1e-12));
        Assert.That(profile[0].Probability, Is.EqualTo(0.0013828818).Within(1e-9));
    }

    // M9 — charged and Gln-rich homopolymers have no hydrophobic core; only the weighted scan rejects them (ncoils).
    [TestCase('E', 0.99999992, 0.03135289)]
    [TestCase('K', 0.99316785, 0.05336242)]
    [TestCase('Q', 0.98759300, 0.00038262)]
    public void PredictCoiledCoils_HydrophilicHomopolymer_IsRejectedByCoreWeighting(char residue, double unweighted, double weighted)
    {
        string sequence = new(residue, 40);
        var weightedOptions = new CoiledCoilOptions { WeightCorePositions = true };

        Assert.Multiple(() =>
        {
            Assert.That(ProteinMotifFinder.PredictCoiledCoils(sequence).Single().Score, Is.EqualTo(unweighted).Within(1e-8));
            Assert.That(ProteinMotifFinder.PredictCoiledCoils(sequence, weightedOptions), Is.Empty);
            Assert.That(
                ProteinMotifFinder.PredictCoiledCoilProfile(sequence, weightedOptions).Max(r => r.Probability),
                Is.EqualTo(weighted).Within(1e-8));
        });
    }

    // M10 — hydrophobic periodicity alone is not enough: the former a/d occupancy heuristic called this a certain coil.
    [Test]
    public void PredictCoiledCoils_LeucineHeptadInAlanine_IsBorderline()
    {
        string sequence = Repeat("LAALAAA", 5);

        Assert.That(ProteinMotifFinder.PredictCoiledCoils(sequence).Single().Score, Is.EqualTo(0.5712126991).Within(1e-9));
        Assert.That(ProteinMotifFinder.PredictCoiledCoils(sequence, windowSize: 21), Is.Empty);
    }

    // M11 — MTK has zero frequencies (W, P); they count as the smallest non-zero entry, 0.008.
    [Test]
    public void PredictCoiledCoilProfile_MtkZeroFrequency_UsesSmallestEntry()
    {
        // Register a..g of "WPWPWPW": W(a) 0.24, P(b) 0.008, W(c) 0, P(d) 0.013, W(e) 0.019, P(f) 0, W(g) 0.
        double expected = Math.Pow(0.24 * 0.008 * 0.008 * 0.013 * 0.019 * 0.008 * 0.008, 1.0 / 7);

        var profile = ProteinMotifFinder.PredictCoiledCoilProfile(
            Repeat("WPWPWPW", 4), new CoiledCoilOptions { Matrix = CoiledCoilMatrix.Mtk });

        Assert.That(profile.Select(r => r.Score), Is.All.EqualTo(expected).Within(1e-12));
    }

    #endregion

    #region Regions

    [Test]
    public void PredictCoiledCoils_GlycineTail_RegionEndsWithTheHeptads()
    {
        var regions = ProteinMotifFinder.PredictCoiledCoils(Repeat("LEALEKK", 5) + new string('G', 35)).ToList();

        Assert.That(regions.Select(r => (r.Start, r.End)), Is.EqualTo(new[] { (0, 34) }));
    }

    [Test]
    public void PredictCoiledCoils_TwoCoils_AreSeparateRegions()
    {
        string sequence = Repeat("LEALEKK", 5) + new string('G', 40) + Repeat("LEALEKK", 5);

        var regions = ProteinMotifFinder.PredictCoiledCoils(sequence).ToList();

        Assert.That(regions.Select(r => (r.Start, r.End)), Is.EqualTo(new[] { (0, 34), (75, 109) }));
    }

    [Test]
    public void PredictCoiledCoils_ThresholdIsInclusive()
    {
        double peak = ProteinMotifFinder.PredictCoiledCoilProfile(new string('Q', 40)).Max(r => r.Probability);

        Assert.That(ProteinMotifFinder.PredictCoiledCoils(new string('Q', 40), threshold: peak), Is.Not.Empty);
        Assert.That(ProteinMotifFinder.PredictCoiledCoils(new string('Q', 40), threshold: Math.BitIncrement(peak)), Is.Empty);
    }

    // ncoils skips X in the mean and leaves it unscored, so the coil is reported in two parts: 2-14 and 16-29.
    // U+017F (long s) is no residue either; char.ToUpperInvariant would read it as Ser.
    [TestCase('X')]
    [TestCase('\u017F')]
    public void PredictCoiledCoils_UnknownResidue_IsSkippedAndSplitsTheRegion(char unknown)
    {
        string sequence = LeucineZipper[..14] + unknown + LeucineZipper[15..];

        var regions = ProteinMotifFinder.PredictCoiledCoils(sequence).ToList();
        var profile = ProteinMotifFinder.PredictCoiledCoilProfile(sequence);

        Assert.Multiple(() =>
        {
            Assert.That(regions.Select(r => (r.Start, r.End)), Is.EqualTo(new[] { (1, 13), (15, 28) }));
            Assert.That(profile[13].Score, Is.EqualTo(1.749).Within(PrintedPrecision));
            Assert.That(profile[14].Score, Is.Zero);
            Assert.That(profile[14].HeptadPosition, Is.EqualTo('x'));
        });
    }

    #endregion

    #region Input handling

    [Test]
    public void PredictCoiledCoils_NullOrEmpty_ReturnsNothing()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ProteinMotifFinder.PredictCoiledCoils(null!), Is.Empty);
            Assert.That(ProteinMotifFinder.PredictCoiledCoils(string.Empty), Is.Empty);
            Assert.That(ProteinMotifFinder.PredictCoiledCoilProfile(null!), Is.Empty);
        });
    }

    [Test]
    public void PredictCoiledCoils_ShorterThanWindow_IsUnscored()
    {
        string sequence = Repeat("LEALEKK", 4)[..27];

        Assert.That(ProteinMotifFinder.PredictCoiledCoils(sequence, threshold: 0), Is.Empty);
        Assert.That(ProteinMotifFinder.PredictCoiledCoilProfile(sequence).Select(r => r.HeptadPosition), Is.All.EqualTo('x'));
        Assert.That(ProteinMotifFinder.PredictCoiledCoils(sequence, windowSize: 21).Single().Start, Is.Zero);
    }

    [Test]
    public void PredictCoiledCoils_Lowercase_SameAsUppercase()
    {
        Assert.That(
            ProteinMotifFinder.PredictCoiledCoils(Gcn4.ToLowerInvariant()),
            Is.EqualTo(ProteinMotifFinder.PredictCoiledCoils(Gcn4)));
    }

    [TestCase(0)]
    [TestCase(7)]
    [TestCase(27)]
    [TestCase(35)]
    public void PredictCoiledCoils_WindowWithoutCalibration_Throws(int windowSize)
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => ProteinMotifFinder.PredictCoiledCoils(Gcn4, windowSize));
    }

    [Test]
    public void PredictCoiledCoils_InvalidOptions_Throw()
    {
        Assert.Throws<ArgumentNullException>(() => ProteinMotifFinder.PredictCoiledCoils(Gcn4, null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => ProteinMotifFinder.PredictCoiledCoils(Gcn4, threshold: double.NaN));
        Assert.Throws<ArgumentOutOfRangeException>(
            () => ProteinMotifFinder.PredictCoiledCoilProfile(Gcn4, new CoiledCoilOptions { Matrix = (CoiledCoilMatrix)9 }));
    }

    #endregion
}
