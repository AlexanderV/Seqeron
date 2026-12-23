// MCP-ONCO-001 - MCP tool `estimate_invar_signal_with_size` (delegates to OncologyAnalyzer.EstimateInvarSignalWithSize(IEnumerable<InvarMolecule>, FragmentSizeProfile, double, bool); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S084 / D084 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-MRD-001 - docs/Evidence/ONCO-MRD-001-Evidence.md "SIZE scenario", tests/TestSpecs/ONCO-MRD-001.md M17 / M18 (INV-10, INV-11)
// Source: INVAR2 reference implementation (nrlab-CRUK/INVAR2), R/shared/detectionFunctions.R -
//   `calc_likelihood_ratio_with_RL` / `estimate_p_EM_with_RL`: each molecule's likelihood is weighted by the
//   ratio of its fragment length probability under the tumour (P1) and the normal (P0) size distribution;
//   re-opened 2026-12-23 at https://raw.githubusercontent.com/nrlab-CRUK/INVAR2/master/R/shared/detectionFunctions.R
// Source: Wan et al. (2020), Sci Transl Med 12(548):eaaz8084 (short tumour-derived cfDNA fragments);
//   https://www.science.org/doi/10.1126/scitranslmed.aaz8084
// The expected numbers are the ONCO-MRD-001 M17 oracle of the INVAR2 with-RL formulas, not a run of this library.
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
public sealed class EstimateInvarSignalWithSizeTests
{
    // ONCO-MRD-001 "SIZE scenario": 200 molecules in two size bins - SHORT (120 bp, tumour-enriched) and
    // LONG (170 bp, normal-enriched); 12 mutant (10 short, 2 long) and 188 wild-type (38 short, 150 long),
    // tumour AF 0.4, background 0.002.
    private const int ShortLength = 120;
    private const int LongLength = 170;
    private const double SizeAf = 0.4;
    private const double SizeBackground = 0.002;

    #region estimate_invar_signal_with_size

    // S084 - schema: molecules and the size profile are required, at least one molecule must be
    // informative (tumour AF > 0), every fragment length must lie inside the profile's size window and the
    // detection threshold is non-negative.
    [Test]
    public void EstimateInvarSignalWithSize_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.EstimateInvarSignalWithSize(ShortTumourMolecules(), ShortTumourProfile()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.EstimateInvarSignalWithSize(null!, ShortTumourProfile()));
            Assert.Throws<ArgumentNullException>(() => OncologyTools.EstimateInvarSignalWithSize(ShortTumourMolecules(), null!));
            Assert.Catch<ArgumentException>(() => OncologyTools.EstimateInvarSignalWithSize(
                [new InvarMoleculeItem(true, ShortLength, 0.0, SizeBackground)], ShortTumourProfile()),
                "no informative molecule: INVAR only uses molecules with tumour AF > 0");
            Assert.Catch<ArgumentException>(() => OncologyTools.EstimateInvarSignalWithSize(
                [new InvarMoleculeItem(true, 10, SizeAf, SizeBackground)], ShortTumourProfile()),
                "a fragment length outside the profile's size window has no length probability");
            Assert.Catch<ArgumentException>(() => OncologyTools.EstimateInvarSignalWithSize(
                ShortTumourMolecules(), ShortTumourProfile(), detectionThreshold: -1.0));
        });
    }

    // D084 - ONCO-MRD-001 M17: on the SIZE scenario the size-weighted GLRT gives the INVAR2 with-RL
    // reference LR 0.19691792427890276 and p-hat 0.12042621132507245, and the sample is detected.
    [Test]
    public void EstimateInvarSignalWithSize_Binding_InvokesSuccessfully()
    {
        var result = OncologyTools.EstimateInvarSignalWithSize(ShortTumourMolecules(), ShortTumourProfile());

        Assert.Multiple(() =>
        {
            Assert.That(result.LikelihoodRatio, Is.EqualTo(0.19691792427890276).Within(1e-9),
                "ONCO-MRD-001 M17: INVAR2 calc_likelihood_ratio_with_RL reference statistic");
            Assert.That(result.EstimatedTumorFraction, Is.EqualTo(0.12042621132507245).Within(1e-9),
                "ONCO-MRD-001 M17: INVAR2 estimate_p_EM_with_RL reference ctDNA fraction");
            Assert.That(result.Detected, Is.True,
                "ONCO-MRD-001 M17: a positive size-weighted statistic at threshold 0 is a detection");
        });
    }

    // D084 / ONCO-MRD-001 M18 (INV-11): when the tumour and normal size distributions are identical the
    // P1/P0 weight cancels, so the size-weighted statistic equals the no-size GLRT of the same molecules.
    [Test]
    public void EstimateInvarSignalWithSize_Binding_FlatProfileEqualsTheNoSizeStatistic()
    {
        var flat = new FragmentSizeProfileItem(
            60,
            300,
            new Dictionary<int, double> { [ShortLength] = 0.5, [LongLength] = 0.5 },
            new Dictionary<int, double> { [ShortLength] = 0.5, [LongLength] = 0.5 });

        var sized = OncologyTools.EstimateInvarSignalWithSize(ShortTumourMolecules(), flat);
        var noSize = OncologyTools.EstimateInvarSignal(OneLocusPerMolecule());

        Assert.That(sized.LikelihoodRatio, Is.EqualTo(noSize.LikelihoodRatio).Within(1e-9),
            "ONCO-MRD-001 M18: P1 == P0 makes the INVAR2 with-RL size factor cancel (INV-11)");
    }

    private static InvarMoleculeItem[] ShortTumourMolecules()
    {
        var molecules = new List<InvarMoleculeItem>();
        void Add(bool mutant, int length, int count)
        {
            for (int i = 0; i < count; i++)
            {
                molecules.Add(new InvarMoleculeItem(mutant, length, SizeAf, SizeBackground));
            }
        }

        Add(mutant: true, ShortLength, 10);
        Add(mutant: true, LongLength, 2);
        Add(mutant: false, ShortLength, 38);
        Add(mutant: false, LongLength, 150);
        return [.. molecules];
    }

    // One InvarLocus per molecule (depth 1, alt = the mutant indicator): the same data without size.
    private static InvarLocusItem[] OneLocusPerMolecule() =>
        [.. Array.ConvertAll(ShortTumourMolecules(),
            m => new InvarLocusItem(m.IsMutant ? 1 : 0, 1, m.TumorAlleleFraction, m.BackgroundErrorRate))];

    // INVAR2 sizeCharacterisation PROPORTION = COUNT/TOTAL: the tumour profile is short-enriched
    // (80/100 short, 20/100 long), the normal profile long-enriched (20/100 short, 80/100 long). Lengths
    // without an entry carry the uniform probability of the window, as in the library's histogram profile.
    private static FragmentSizeProfileItem ShortTumourProfile() =>
        new(
            60,
            300,
            new Dictionary<int, double> { [ShortLength] = 0.8, [LongLength] = 0.2 },
            new Dictionary<int, double> { [ShortLength] = 0.2, [LongLength] = 0.8 });

    #endregion
}
