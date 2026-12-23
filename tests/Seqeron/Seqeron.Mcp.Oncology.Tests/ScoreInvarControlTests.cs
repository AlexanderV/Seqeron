// MCP-ONCO-001 - MCP tool `score_invar_control` (delegates to OncologyAnalyzer.ScoreInvarControl(IEnumerable<InvarMolecule>, FragmentSizeProfile?, bool, int, int); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S170 / D170 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-MRD-001 - docs/Evidence/ONCO-MRD-001-Evidence.md "SIZE scenario", tests/TestSpecs/ONCO-MRD-001.md M39 (INV-6)
// Source: INVAR2 reference implementation (nrlab-CRUK/INVAR2) - `singleIteration`: the first control score is
//   the sample itself, the remaining scores are bootstrap resamples of the same number of molecules, so a
//   control contributes one real and `iterations - 1` resampled GLRT scores; https://github.com/nrlab-CRUK/INVAR2
// The expected score is the ONCO-MRD-001 M17 / M39 oracle of the INVAR2 with-RL statistic, not a run of this
// library.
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
public sealed class ScoreInvarControlTests
{
    private const int ShortLength = 120;
    private const int LongLength = 170;
    private const double SizeAf = 0.4;
    private const double SizeBackground = 0.002;

    #region score_invar_control

    // S170 - schema: the molecules are required, the iteration count is positive and the seed makes the
    // bootstrap reproducible (INV-6: the same seed must give the same scores).
    [Test]
    public void ScoreInvarControl_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ScoreInvarControl(ShortTumourMolecules(), ShortTumourProfile(), seed: 7));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.ScoreInvarControl(null!));
            Assert.Catch<ArgumentException>(() => OncologyTools.ScoreInvarControl(ShortTumourMolecules(), iterations: 0));
            Assert.Catch<ArgumentException>(() => OncologyTools.ScoreInvarControl(
                [new InvarMoleculeItem(true, ShortLength, 0.0, SizeBackground)]),
                "no informative molecule: INVAR only uses molecules with tumour AF > 0");
        });
    }

    // D170 - ONCO-MRD-001 M39: on the SIZE scenario the first of the ten control scores is the sample's own
    // size-weighted GLRT statistic 0.19691792427890675 over all 200 informative reads, and the remaining
    // nine are bootstrap resamples (not all equal to it); the same seed reproduces the whole series
    // (INVAR2 singleIteration).
    [Test]
    public void ScoreInvarControl_Binding_InvokesSuccessfully()
    {
        var scores = OncologyTools.ScoreInvarControl(ShortTumourMolecules(), ShortTumourProfile(), seed: 7).Scores;
        var again = OncologyTools.ScoreInvarControl(ShortTumourMolecules(), ShortTumourProfile(), seed: 7).Scores;

        Assert.That(scores, Has.Count.EqualTo(10), "ONCO-MRD-001 M39: one real score plus nine resamples (INVAR2 default)");
        Assert.Multiple(() =>
        {
            Assert.That(scores[0].Score, Is.EqualTo(0.19691792427890675).Within(1e-12),
                "ONCO-MRD-001 M39: score 1 is the sample itself, i.e. the M17 INVAR2 with-RL statistic");
            Assert.That(scores[0].InformativeReads, Is.EqualTo(200L),
                "ONCO-MRD-001 M39: all 200 molecules of the SIZE scenario are informative");
            Assert.That(scores[0].MutantReadsPresent, Is.True,
                "ONCO-MRD-001 M39: the SIZE scenario carries 12 mutant molecules");
            Assert.That(scores.Skip(1).Select(s => s.Score), Has.Some.Not.EqualTo(scores[0].Score),
                "ONCO-MRD-001 M39: scores 2..10 are bootstrap resamples, not copies of the sample score");
            Assert.That(again.Select(s => s.Score), Is.EqualTo(scores.Select(s => s.Score)),
                "INV-6: the same seed gives the same control scores (no wall clock, no hidden state)");
        });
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

    private static FragmentSizeProfileItem ShortTumourProfile() =>
        new(
            60,
            300,
            new Dictionary<int, double> { [ShortLength] = 0.8, [LongLength] = 0.2 },
            new Dictionary<int, double> { [ShortLength] = 0.2, [LongLength] = 0.8 });

    #endregion
}
