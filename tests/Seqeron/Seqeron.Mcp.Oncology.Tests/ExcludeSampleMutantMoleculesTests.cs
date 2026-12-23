// MCP-ONCO-001 - MCP tool `exclude_sample_mutant_molecules` (delegates to OncologyAnalyzer.FragmentSizeProfile.ExcludeSampleMutantMolecules(IReadOnlyDictionary<int,int>, IEnumerable<InvarMolecule>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S094 / D094 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-MRD-001 - docs/Evidence/ONCO-MRD-001-Evidence.md, tests/TestSpecs/ONCO-MRD-001.md K12 (M33 leave-one-out)
// Source: INVAR2 reference implementation (nrlab-CRUK/INVAR2) - `leaveOneOutFilter`: when a sample is scored
//   against the cohort size profile its own mutant molecules are first subtracted from the pooled mutant
//   length counts, one read per mutant molecule and never below zero; wild-type molecules are not subtracted.
//   https://github.com/nrlab-CRUK/INVAR2
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class ExcludeSampleMutantMoleculesTests
{
    private const int ShortLength = 120;
    private const int LongLength = 170;

    #region exclude_sample_mutant_molecules

    // S094 - schema: the pooled count map and the sample molecules are required and no pooled count may be
    // negative.
    [Test]
    public void ExcludeSampleMutantMolecules_Schema_ValidatesCorrectly()
    {
        var pooled = new Dictionary<int, int> { [ShortLength] = 25, [LongLength] = 1, [180] = 7 };

        Assert.DoesNotThrow(() => OncologyTools.ExcludeSampleMutantMolecules(pooled, SampleMolecules()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.ExcludeSampleMutantMolecules(null!, SampleMolecules()));
            Assert.Throws<ArgumentNullException>(() => OncologyTools.ExcludeSampleMutantMolecules(pooled, null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.ExcludeSampleMutantMolecules(
                new Dictionary<int, int> { [ShortLength] = -1 }, SampleMolecules()));
        });
    }

    // D094 - ONCO-MRD-001 K12: the SIZE-scenario sample contributes 10 mutant molecules of 120 bp and 2 of
    // 170 bp (its 188 wild-type molecules are ignored). Subtracting them from the pooled mutant counts
    // {120: 25, 170: 1, 180: 7} leaves {120: 15, 170: 0, 180: 7} - the 170 bp bin is clamped at zero, not
    // driven negative (INVAR2 leaveOneOutFilter).
    [Test]
    public void ExcludeSampleMutantMolecules_Binding_InvokesSuccessfully()
    {
        var pooled = new Dictionary<int, int> { [ShortLength] = 25, [LongLength] = 1, [180] = 7 };

        var remaining = OncologyTools.ExcludeSampleMutantMolecules(pooled, SampleMolecules()).Counts;

        Assert.Multiple(() =>
        {
            Assert.That(remaining[ShortLength], Is.EqualTo(15),
                "ONCO-MRD-001 K12: 25 - 10 mutant molecules of 120 bp (INVAR2 leaveOneOutFilter)");
            Assert.That(remaining[LongLength], Is.EqualTo(0),
                "ONCO-MRD-001 K12: 1 - 2 mutant molecules of 170 bp is clamped at 0, never negative");
            Assert.That(remaining[180], Is.EqualTo(7),
                "ONCO-MRD-001 K12: a length the sample does not carry is untouched");
        });
    }

    // D094 / ONCO-MRD-001 K12: wild-type molecules of the same lengths are not subtracted.
    [Test]
    public void ExcludeSampleMutantMolecules_Binding_IgnoresWildTypeMolecules()
    {
        var pooled = new Dictionary<int, int> { [ShortLength] = 25 };

        var remaining = OncologyTools.ExcludeSampleMutantMolecules(
            pooled, [new InvarMoleculeItem(false, ShortLength, 0.4, 0.002)]).Counts;

        Assert.That(remaining[ShortLength], Is.EqualTo(25),
            "ONCO-MRD-001 K12: only mutant molecules are left out of the pooled mutant counts (INVAR2)");
    }

    private static InvarMoleculeItem[] SampleMolecules()
    {
        var molecules = new List<InvarMoleculeItem>();
        void Add(bool mutant, int length, int count)
        {
            for (int i = 0; i < count; i++)
            {
                molecules.Add(new InvarMoleculeItem(mutant, length, 0.4, 0.002));
            }
        }

        Add(mutant: true, ShortLength, 10);
        Add(mutant: true, LongLength, 2);
        Add(mutant: false, ShortLength, 38);
        Add(mutant: false, LongLength, 150);
        return [.. molecules];
    }

    #endregion
}
