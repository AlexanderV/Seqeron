using NUnit.Framework;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// Tests for the <c>multibranch_loop_energy</c> MCP tool.
/// Expected values: linear Turner 2004 model 9.3 + 0·unpaired − 0.9·helices (ViennaRNA 2.7.2 default.c,
/// eval_structure_verbose "Multi loop" 660 for a GC-closed 3-way loop, dangles = 0) and the NNDB efn2 model
/// (rna_2004_multibranch_loops.html §9.1), NOT the wrapper output.
/// </summary>
[TestFixture]
public class MultibranchLoopEnergyTests
{
    [Test]
    public void MultibranchLoopEnergy_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnalysisTools.MultibranchLoopEnergy(3, 6));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.MultibranchLoopEnergy(2, 6));
        // Strain is an efn2 term: rejected without the per-gap counts, and must match them when given.
        Assert.Throws<ArgumentException>(() => AnalysisTools.MultibranchLoopEnergy(3, 1, hasStrain: true));
        Assert.Throws<ArgumentException>(() => AnalysisTools.MultibranchLoopEnergy(3, 1, unpairedBetweenHelices: new[] { 1, 0, 0 }));
        Assert.Throws<ArgumentException>(() => AnalysisTools.MultibranchLoopEnergy(3, 2, unpairedBetweenHelices: new[] { 1, 0, 0 }));
        Assert.Throws<ArgumentException>(() => AnalysisTools.MultibranchLoopEnergy(4, 1, unpairedBetweenHelices: new[] { 1, 0, 0 }));
    }

    [Test]
    public void MultibranchLoopEnergy_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            // Linear (engine) model: 9.3 − 0.9·3 = 6.6, independent of the unpaired count (b = 0).
            Assert.That(AnalysisTools.MultibranchLoopEnergy(3, 6).Energy, Is.EqualTo(6.6).Within(1e-9));
            Assert.That(AnalysisTools.MultibranchLoopEnergy(3, 3, stackingEnergy: -4.1).Energy, Is.EqualTo(2.5).Within(1e-9));
            // NNDB efn2: gaps (1,0,0) → mean asymmetry 2/3, strained 3-way: 9.25 + 0.61 − 1.89 − 2.0 + 3.14 = 9.11.
            Assert.That(AnalysisTools.MultibranchLoopEnergy(3, 1, hasStrain: true, stackingEnergy: -2.0,
                unpairedBetweenHelices: new[] { 1, 0, 0 }).Energy, Is.EqualTo(9.11).Within(1e-9));
            // NNDB §9.3 example: 4 helices, mean asymmetry capped at 2.0 → 9.25 + 1.82 − 2.52 = 8.55 (NNDB prints 8.6).
            Assert.That(AnalysisTools.MultibranchLoopEnergy(4, 8, unpairedBetweenHelices: new[] { 2, 0, 1, 5 }).Energy,
                Is.EqualTo(8.55).Within(1e-9));
        });
    }

    [Test]
    public void MultibranchLoopEnergy_Efn2_AtTemperature_UsesNndbEnthalpies()
    {
        // NNDB efn2 a 9.25/38.9, b 0.91/12.9, c -0.63/-11.9, strain 3.14/27.1 (turner_2004_multi_branch.htm), dG(T) = dH - (dH - dG37)*T/310.15.
        // Four helices, asymmetry capped at 2.0: dG37 8.55, dH 17.1 (NNDB 9.3 example) -> 9.5700 at 273.15 K, 7.0889 at 363.15 K.
        Assert.Multiple(() =>
        {
            Assert.That(AnalysisTools.MultibranchLoopEnergy(4, 8, unpairedBetweenHelices: new[] { 2, 0, 1, 5 }, temperature: 273.15).Energy, Is.EqualTo(9.5700).Within(1e-4));
            Assert.That(AnalysisTools.MultibranchLoopEnergy(4, 8, unpairedBetweenHelices: new[] { 2, 0, 1, 5 }, temperature: 363.15).Energy, Is.EqualTo(7.0889).Within(1e-4));
            // Strained 3-way, gaps (1,0,0): dG37 11.1067, dH 38.9 -> 14.4223 at 273.15 K.
            Assert.That(AnalysisTools.MultibranchLoopEnergy(3, 1, hasStrain: true, unpairedBetweenHelices: new[] { 1, 0, 0 }, temperature: 273.15).Energy, Is.EqualTo(14.4223).Within(1e-4));
        });
    }
}
