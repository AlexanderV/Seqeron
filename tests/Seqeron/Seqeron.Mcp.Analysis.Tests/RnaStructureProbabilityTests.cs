using NUnit.Framework;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// Tests for the <c>rna_structure_probability</c> MCP tool. Expected values: ViennaRNA 2.7.2
/// <c>fc.pr_structure(s)</c> for GGGGAAAACCCCAUAUGGGAAACCCAUAUAGCGCAAUUGCGC at 37 C:
/// MFE structure E = -19.5, G_ensemble = -19.637210845947266 -> 0.8004122102306863;
/// the open chain E = 0 -> 1.4538200247141185e-14.
/// </summary>
[TestFixture]
public class RnaStructureProbabilityTests
{
    private const double G = -19.637210845947266;

    [Test]
    public void RnaStructureProbability_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnalysisTools.RnaStructureProbability(-1.0, -2.0));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.RnaStructureProbability(-1.0, -2.0, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.RnaStructureProbability(-1.0, -2.0, double.NaN));
    }

    [Test]
    public void RnaStructureProbability_Binding_MatchesViennaRna()
    {
        Assert.That(AnalysisTools.RnaStructureProbability(-19.5, G).Probability, Is.EqualTo(0.8004122102306863).Within(1e-6)); // ViennaRNA kT rounding: 4.2e-7 below the closed form with R = 1.98717e-3
        Assert.That(AnalysisTools.RnaStructureProbability(-19.5, G).Probability, Is.EqualTo(Math.Exp((G + 19.5) / (1.98717e-3 * 310.15))).Within(1e-12));
        Assert.That(AnalysisTools.RnaStructureProbability(0.0, G).Probability, Is.EqualTo(1.4538200247141185e-14).Within(1e-19));
    }

    [Test]
    public void RnaStructureProbability_EqualEnergies_IsOne()
        => Assert.That(AnalysisTools.RnaStructureProbability(-5.0, -5.0, 298.15).Probability, Is.EqualTo(1.0).Within(1e-15));
}
