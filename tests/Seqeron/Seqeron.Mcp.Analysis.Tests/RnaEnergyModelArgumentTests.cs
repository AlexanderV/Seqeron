using NUnit.Framework;
using Seqeron.Genomics.Analysis;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// The <c>model</c> argument of the RNA energy tools (Turner 2004 default, Turner 1999 optional) and the huge
/// minLoopSize contract: a minimum hairpin size above the sequence length leaves only the open chain.
/// </summary>
[TestFixture]
public class RnaEnergyModelArgumentTests
{
    // NNDB Turner 1999 hairpin example: CGAAAG tetraloop on CACC/GGUG, -7.2 kcal/mol.
    private const string Hairpin = "CACCGAAAGGUG";
    private const string Structure = "((((....))))";

    [Test]
    public void Turner1999_SelectsThe1999Parameters()
    {
        Assert.Multiple(() =>
        {
            Assert.That(AnalysisTools.RnaStructureEnergy(Hairpin, Structure, model: "turner1999").Energy, Is.EqualTo(-7.2).Within(1e-9));
            Assert.That(AnalysisTools.MinimumFreeEnergy(Hairpin, model: "Turner1999").Mfe,
                Is.EqualTo(RnaSecondaryStructure.CalculateMinimumFreeEnergy(Hairpin, RnaEnergyParameters.Turner1999)));
            Assert.That(AnalysisTools.RnaMfeStructure(Hairpin, model: "turner1999").MinimumFreeEnergy,
                Is.EqualTo(AnalysisTools.MinimumFreeEnergy(Hairpin, model: "turner1999").Mfe));
            Assert.That(AnalysisTools.RnaWindowMfe(Hairpin, 12, 12, model: "turner1999").Windows.Single().FreeEnergy,
                Is.EqualTo(AnalysisTools.MinimumFreeEnergy(Hairpin, model: "turner1999").Mfe));
            Assert.That(AnalysisTools.RnaLoopEnergy(Hairpin, 3, 8, model: "turner1999").Energy,
                Is.EqualTo(RnaSecondaryStructure.CalculateLoopEnergy(Hairpin, RnaEnergyParameters.Turner1999, 3, 8)));
        });
    }

    [Test]
    public void DefaultModel_IsTurner2004()
    {
        Assert.That(AnalysisTools.RnaStructureEnergy(Hairpin, Structure).Energy,
            Is.EqualTo(RnaSecondaryStructure.CalculateFreeEnergy(Hairpin, Structure)));
        Assert.That(AnalysisTools.RnaStructureEnergy(Hairpin, Structure, model: "turner2004").Energy,
            Is.EqualTo(AnalysisTools.RnaStructureEnergy(Hairpin, Structure).Energy));
    }

    [Test]
    public void UnknownModel_IsRejected() =>
        Assert.That(() => AnalysisTools.MinimumFreeEnergy(Hairpin, model: "turner1989"), Throws.ArgumentException);

    [Test]
    public void HugeMinLoopSize_IsTheOpenChain()
    {
        Assert.Multiple(() =>
        {
            Assert.That(AnalysisTools.MinimumFreeEnergy(Hairpin, int.MaxValue).Mfe, Is.Zero);
            Assert.That(AnalysisTools.RnaMfeStructure(Hairpin, int.MaxValue).DotBracket, Is.EqualTo(new string('.', 12)));
            Assert.That(AnalysisTools.RnaWindowMfe(Hairpin, 12, 12, minLoopSize: int.MaxValue).Windows.Single().FreeEnergy, Is.Zero);
        });
    }
}
