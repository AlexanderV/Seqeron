using NUnit.Framework;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// Tests for the <c>flush_coaxial_stacking</c> MCP tool.
/// Expected value from RnaSecondaryStructure's NNDB coax unit test
/// (GC onto CG -> -3.42), NOT the wrapper output.
/// </summary>
[TestFixture]
public class FlushCoaxialStackingTests
{
    [Test]
    public void FlushCoaxialStacking_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnalysisTools.FlushCoaxialStacking("G", "C", "C", "G"));
        Assert.Throws<ArgumentException>(() => AnalysisTools.FlushCoaxialStacking("", "C", "C", "G"));
        Assert.Throws<ArgumentException>(() => AnalysisTools.FlushCoaxialStacking("GG", "C", "C", "G"));
    }

    [Test]
    public void FlushCoaxialStacking_Binding_InvokesSuccessfully()
    {
        // Flush stack of GC onto CG -> -3.42 (WC stacking table).
        var e = AnalysisTools.FlushCoaxialStacking("G", "C", "C", "G").Energy;
        Assert.That(e, Is.EqualTo(-3.42).Within(0.01));
    }

    [Test]
    public void FlushCoaxialStacking_AtTemperature_UsesHelicalStackEnthalpy()
    {
        // NNDB 8.4: A.U followed by C.G, dG37 -2.24, dH -11.40 -> dH - (dH - dG37)*T/310.15 = -3.3328 at 273.15 K, -0.6747 at 363.15 K.
        Assert.That(AnalysisTools.FlushCoaxialStacking("A", "U", "C", "G", 273.15).Energy, Is.EqualTo(-3.3328).Within(1e-4));
        Assert.That(AnalysisTools.FlushCoaxialStacking("A", "U", "C", "G", 363.15).Energy, Is.EqualTo(-0.6747).Within(1e-4));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.FlushCoaxialStacking("A", "U", "C", "G", 0.0));
    }
}
