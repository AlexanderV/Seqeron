// MCP-ONCO-001 - MCP tool `build_fragment_size_profile` (delegates to OncologyAnalyzer.FragmentSizeProfile.FromKernelDensity(IReadOnlyDictionary<int,int>, IReadOnlyDictionary<int,int>, double?, double, int, int); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S018 / D018 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-MRD-001 - docs/Evidence/ONCO-MRD-001-Evidence.md, tests/TestSpecs/ONCO-MRD-001.md K1 (INV-15)
// Source: INVAR2 reference implementation (nrlab-CRUK/INVAR2), R/shared/detectionFunctions.R
//   `estimate_real_length_probability`: R `density(fragment_length, weights = counts/sum(counts),
//   adjust = bw_adjust, from = min_length - 0.5, to = max_length + 0.5)` interpolated and integrated over
//   each integer bin; the weights count the reads of ALL lengths, so lengths outside the window lower every
//   mass and the masses are NOT renormalised. Re-opened 2026-12-23 at
//   https://raw.githubusercontent.com/nrlab-CRUK/INVAR2/master/R/shared/detectionFunctions.R
// Source: Silverman (1986), Density Estimation for Statistics and Data Analysis (Gaussian kernel eq. 2.2a,
//   bandwidth eq. 3.31); https://ned.ipac.caltech.edu/level5/March02/Silverman/paper.pdf
// The expected masses are the R-locked oracle of ONCO-MRD-001 K1, not a run of this library.
//
// NOTE (U5): the argument-domain assertions use Assert.Catch<ArgumentException>, not Assert.Throws. The
// backing unit raises ArgumentOutOfRangeException - an ArgumentException - wherever a value is out of its
// documented range, and the tool delegates without re-wrapping it (no logic of its own); NUnit's
// Assert.Throws demands the exact type, Assert.Catch accepts the documented type or a derived one.
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class BuildFragmentSizeProfileTests
{
    // NOTE (U5): the R-locked masses are compared at 1e-6, the tolerance the backing unit itself uses for
    // this oracle (ONCO-MRD-001, OncologyAnalyzer_DetectMRD_Tests.RIntegrateTolerance). R's density() and
    // this library's kernel integration agree to about 7e-7 on this window, so a tighter bound would assert
    // agreement the source does not support; the tool delegates and reproduces the unit bit for bit.
    private const double RIntegrateTolerance = 1e-6;

    #region build_fragment_size_profile

    // S018 - schema: both count maps are required, an explicit bandwidth and the bandwidth multiplier must
    // be positive and the size window must not be inverted.
    [Test]
    public void BuildFragmentSizeProfile_Schema_ValidatesCorrectly()
    {
        var counts = new Dictionary<int, int> { [100] = 1, [200] = 1 };

        Assert.DoesNotThrow(() => OncologyTools.BuildFragmentSizeProfile(counts, counts, bandwidth: 0.5, minLength: 99, maxLength: 101));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.BuildFragmentSizeProfile(null!, counts));
            Assert.Throws<ArgumentNullException>(() => OncologyTools.BuildFragmentSizeProfile(counts, null!));
            Assert.Catch<ArgumentException>(() => OncologyTools.BuildFragmentSizeProfile(counts, counts, bandwidth: 0.0));
            Assert.Catch<ArgumentException>(() => OncologyTools.BuildFragmentSizeProfile(counts, counts, bandwidthAdjust: 0.0));
            Assert.Catch<ArgumentException>(() => OncologyTools.BuildFragmentSizeProfile(counts, counts, minLength: 200, maxLength: 100));
        });
    }

    // D018 - ONCO-MRD-001 K1: lengths {100, 200} with one molecule each, an explicit bandwidth of 0.5 bp
    // and the window 99..101. Half of the reads (length 200) lie outside the window and INVAR2 does not
    // renormalise, so the R reference masses are 0.078671028409079968 at 99, 0.34130510522680207 at 100 and
    // 0.078671028409079871 at 101.
    [Test]
    public void BuildFragmentSizeProfile_Binding_InvokesSuccessfully()
    {
        var counts = new Dictionary<int, int> { [100] = 1, [200] = 1 };

        var profile = OncologyTools.BuildFragmentSizeProfile(counts, counts, bandwidth: 0.5, minLength: 99, maxLength: 101);

        Assert.Multiple(() =>
        {
            Assert.That(profile.MinLength, Is.EqualTo(99), "ONCO-MRD-001 K1: the requested size window is reported back");
            Assert.That(profile.MaxLength, Is.EqualTo(101), "ONCO-MRD-001 K1: the requested size window is reported back");
            Assert.That(profile.MutantProbabilities[99], Is.EqualTo(0.078671028409079968).Within(RIntegrateTolerance),
                "ONCO-MRD-001 K1: R density mass of bin 99 (INVAR2 estimate_real_length_probability)");
            Assert.That(profile.MutantProbabilities[100], Is.EqualTo(0.34130510522680207).Within(RIntegrateTolerance),
                "ONCO-MRD-001 K1: R density mass of bin 100 (INVAR2 estimate_real_length_probability)");
            Assert.That(profile.MutantProbabilities[101], Is.EqualTo(0.078671028409079871).Within(RIntegrateTolerance),
                "ONCO-MRD-001 K1: R density mass of bin 101 (INVAR2 estimate_real_length_probability)");
            Assert.That(profile.MutantProbabilities[99] + profile.MutantProbabilities[100] + profile.MutantProbabilities[101],
                Is.LessThan(1.0),
                "ONCO-MRD-001 K1: the reads outside the window are not renormalised away (INVAR2 comment)");
        });
    }

    #endregion
}
