// MCP-ONCO-001 - MCP tool `fit_subclonal_copy_number_bootstrap` (delegates to OncologyAnalyzer.FitSubclonalCopyNumberWithBootstrap(IReadOnlyList<SubclonalSegmentSnpBafs>, double, double, int, ...); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (inventory row 107, "seed required"; ASM-7: a wall-clock default becomes a REQUIRED integer seed at the tool)
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S105 / D105 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ASCAT-001 - docs/Evidence/ONCO-ASCAT-001-Evidence.md (section F41), tests/TestSpecs/ONCO-ASCAT-001.md section 15 (rows s1, s1n20, s2)
// Source: Wedge-lab/battenberg master, R/fitcopynumber.R determine_copynumber, sub-clonal branch - all.edges gives the
//   alternative solutions A-F, sdl/sdtau the analytic SDfrac, and "Bootstrapping to obtain 95% confidence intervals"
//   resamples the phased SNP BAFs (sample(BAFke, replace = T)) to give SDfrac_BS and the 2.5 % / 97.5 % order
//   statistics sort(permFraction)[25] / [975]; https://github.com/Wedge-lab/battenberg
// Source: Nik-Zainal S et al. (2012), Cell 149(5):994-1007 (Battenberg); https://doi.org/10.1016/j.cell.2012.04.023
// Every solution row below was printed with %.17g from that ORIGINAL determine_copynumber sourced verbatim in R 4.3.3
// after set.seed(seed) (R's Mersenne-Twister stream is reproduced exactly), not read off this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class FitSubclonalCopyNumberBootstrapTests
{
    // ONCO-ASCAT-001 section 15 dataset s1: rho 0.8, psit 2.5, logR 0.222392, BAFseg 0.672857, five phased SNP BAFs.
    private static readonly double[] S1SnpBafs = [0.6689, 0.6759, 0.6739, 0.6709, 0.6749];

    #region fit_subclonal_copy_number_bootstrap

    // S105 - schema / ASM-7: the seed is REQUIRED (the bootstrap resamples), the segments with their phased SNP BAFs
    // are required, the permutation count is positive, the purity is in (0, 1] and the tumour ploidy is positive.
    [Test]
    public void FitSubclonalCopyNumberBootstrap_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.FitSubclonalCopyNumberBootstrap(
            [Segment(0.222392, 0.672857, S1SnpBafs)], 0.8, 2.5, seed: 7));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.FitSubclonalCopyNumberBootstrap(null!, 0.8, 2.5, seed: 7));
            Assert.Throws<ArgumentException>(() => OncologyTools.FitSubclonalCopyNumberBootstrap(
                [Segment(0.222392, 0.672857, S1SnpBafs)], 0.8, 2.5, seed: 7, permutations: 0),
                "ONCO-ASCAT-001 F41: the bootstrap needs at least one permutation");
            Assert.Throws<ArgumentException>(() => OncologyTools.FitSubclonalCopyNumberBootstrap(
                [Segment(0.222392, 0.672857, S1SnpBafs)], 1.5, 2.5, seed: 7),
                "ONCO-ASCAT-001: the purity is in (0, 1]");
            // U5 correction (B34): an empty BAF list is accepted here too. Battenberg resamples BAFke with
            // sample(..., replace = TRUE), which yields an empty vector whose mean is NA, so the solution
            // columns become NA while pval is 0 (ONCO-ASCAT-001 Evidence F39/F41, R/fitcopynumber.R); the
            // backing unit implements exactly that (n == 0 => NaN) and documents "may be empty". The
            // replaced assertion demanded an ArgumentException, which no source asks for.
            Assert.That(OncologyTools.FitSubclonalCopyNumberBootstrap(
                    [Segment(0.222392, 0.672857, [])], 0.8, 2.5, seed: 7).Single().PValue, Is.Zero,
                "ONCO-ASCAT-001 F39: no SNP BAF => sd NA => Battenberg pval 0");
        });
    }

    // D105 - ONCO-ASCAT-001 s1 (Battenberg determine_copynumber run in R 4.3.3 after set.seed(7), noperms 1000):
    // the segment is sub-clonal with p = 2.1020858614373501e-05 and total copy number 2.9999989778315501; its first
    // alternative solution is (2,0) at 0.15605024544591201 beside (2,1) at 0.84394975455408805, with the analytic
    // SDfrac 0.0064798217571942303, the bootstrap SDfrac_BS 0.0058290159705588597 and the 95 % interval
    // [0.145295959445356, 0.16716042067841799].
    [Test]
    public void FitSubclonalCopyNumberBootstrap_Binding_InvokesSuccessfully()
    {
        var call = OncologyTools.FitSubclonalCopyNumberBootstrap(
            [Segment(0.222392, 0.672857, S1SnpBafs)], 0.8, 2.5, seed: 7, permutations: 1000).Single();
        var solutionA = call.Solutions[0];

        Assert.Multiple(() =>
        {
            Assert.That(call.PValue, Is.EqualTo(2.1020858614373501e-05).Within(1e-16),
                "ONCO-ASCAT-001 s1: the Battenberg per-SNP t-test p-value (R 4.3.3)");
            Assert.That(call.TotalCopyNumber, Is.EqualTo(2.9999989778315501).Within(1e-12),
                "ONCO-ASCAT-001 s1: ntot (Battenberg determine_copynumber in R)");
            Assert.That(call.Baf, Is.EqualTo(0.672857).Within(1e-15),
                "ONCO-ASCAT-001 s1: the BAF column is the segment's BAFseg (Battenberg)");
            Assert.That((solutionA.MajorCopyNumber1, solutionA.MinorCopyNumber1), Is.EqualTo((2, 0)),
                "ONCO-ASCAT-001 s1 solution A: nMaj1:nMin1 (Battenberg all.edges in R)");
            Assert.That(solutionA.Fraction1, Is.EqualTo(0.15605024544591201).Within(1e-12),
                "ONCO-ASCAT-001 s1 solution A: frac1 (Battenberg in R)");
            Assert.That((solutionA.MajorCopyNumber2, solutionA.MinorCopyNumber2), Is.EqualTo((2, 1)),
                "ONCO-ASCAT-001 s1 solution A: nMaj2:nMin2 (Battenberg in R)");
            Assert.That(solutionA.Fraction2, Is.EqualTo(0.84394975455408805).Within(1e-12),
                "ONCO-ASCAT-001 s1 solution A: frac2 (Battenberg in R)");
            Assert.That(solutionA.FractionSd, Is.EqualTo(0.0064798217571942303).Within(1e-12),
                "ONCO-ASCAT-001 s1 solution A: the analytic SDfrac (Battenberg sdl/sdtau in R)");
            Assert.That(solutionA.FractionBootstrapSd, Is.EqualTo(0.0058290159705588597).Within(1e-12),
                "ONCO-ASCAT-001 s1 solution A: SDfrac_BS after set.seed(7) (Battenberg in R)");
            Assert.That(solutionA.Fraction1Lower, Is.EqualTo(0.145295959445356).Within(1e-12),
                "ONCO-ASCAT-001 s1 solution A: frac1_0.025, the 25th order statistic (Battenberg in R)");
            Assert.That(solutionA.Fraction1Upper, Is.EqualTo(0.16716042067841799).Within(1e-12),
                "ONCO-ASCAT-001 s1 solution A: frac1_0.975, the 975th order statistic (Battenberg in R)");
        });
    }

    // D105 / ONCO-ASCAT-001 s1: the sixth Battenberg solution (F) would need a negative minor copy number, so R
    // reports NA for every column and moves the row last; INV-7 turns those into JSON nulls.
    [Test]
    public void FitSubclonalCopyNumberBootstrap_Binding_UnreachableSolutionIsNull()
    {
        var call = OncologyTools.FitSubclonalCopyNumberBootstrap(
            [Segment(0.222392, 0.672857, S1SnpBafs)], 0.8, 2.5, seed: 7, permutations: 1000).Single();

        Assert.That(call.Solutions, Has.Count.EqualTo(6),
            "ONCO-ASCAT-001 F41: Battenberg reports six alternative solutions A-F");
        Assert.Multiple(() =>
        {
            Assert.That(call.Solutions[5].MajorCopyNumber1, Is.Null,
                "ONCO-ASCAT-001 s1: solution F needs nMin = -1, so R reports NA (MCP-ONCO-001 INV-7: JSON null)");
            Assert.That(call.Solutions[5].Fraction1, Is.Null,
                "ONCO-ASCAT-001 s1: an NA fraction reaches the model as JSON null (INV-7)");
        });
    }

    // D105 / ONCO-ASCAT-001 s1n20 and s2: the order statistics only exist when enough permutations were drawn, and a
    // single SNP leaves the bootstrap constant - with 20 permutations R has no 25th or 975th order statistic
    // (both NA), and with one SNP the analytic SDfrac is NA (sd of a single value) while SDfrac_BS is exactly 0.
    [Test]
    public void FitSubclonalCopyNumberBootstrap_Binding_DegenerateBootstrapsAreNull()
    {
        var fewPermutations = OncologyTools.FitSubclonalCopyNumberBootstrap(
            [Segment(0.222392, 0.672857, S1SnpBafs)], 0.8, 2.5, seed: 7, permutations: 20).Single();
        var singleSnp = OncologyTools.FitSubclonalCopyNumberBootstrap(
            [Segment(0.222392, 0.672857, [0.6729])], 0.8, 2.5, seed: 3, permutations: 1000).Single();

        Assert.Multiple(() =>
        {
            Assert.That(fewPermutations.Solutions[0].Fraction1Lower, Is.Null,
                "ONCO-ASCAT-001 s1n20: 20 permutations have no 25th order statistic, so R gives NA (INV-7)");
            Assert.That(fewPermutations.Solutions[0].Fraction1Upper, Is.Null,
                "ONCO-ASCAT-001 s1n20: and no 975th order statistic (INV-7)");
            Assert.That(fewPermutations.Solutions[0].FractionBootstrapSd,
                Is.EqualTo(0.0084178392254478495).Within(1e-12),
                "ONCO-ASCAT-001 s1n20: SDfrac_BS over 20 resamples after set.seed(7) (Battenberg in R)");
            Assert.That(singleSnp.Solutions[0].FractionSd, Is.Null,
                "ONCO-ASCAT-001 s2: the sd of a single SNP BAF is NA in R (INV-7: JSON null)");
            Assert.That(singleSnp.Solutions[0].FractionBootstrapSd, Is.EqualTo(0.0),
                "ONCO-ASCAT-001 s2: resampling one value is constant, so SDfrac_BS is 0 (Battenberg in R)");
            Assert.That(singleSnp.Solutions[0].Fraction1Lower, Is.EqualTo(0.15626393223361601).Within(1e-12),
                "ONCO-ASCAT-001 s2: both interval bounds equal tau of that SNP's BAF (Battenberg in R)");
            Assert.That(singleSnp.Solutions[0].Fraction1Upper, Is.EqualTo(0.15626393223361601).Within(1e-12),
                "ONCO-ASCAT-001 s2: the constant bootstrap gives identical bounds (Battenberg in R)");
        });
    }

    private static SubclonalSegmentSnpBafsItem Segment(double logR, double baf, double[] snpBafs) =>
        new(new AlleleSpecificSegmentSummaryItem("1", 1000, 1000L * Math.Max(snpBafs.Length, 1), Math.Max(snpBafs.Length, 1), logR, baf), snpBafs);

    #endregion
}
