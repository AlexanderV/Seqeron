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
    public void Turner1999_SelectsThe1999Ensemble()
    {
        var t99 = RnaEnergyParameters.Turner1999;
        var pf = AnalysisTools.RnaPartitionFunction(Hairpin, model: "turner1999");
        var region = AnalysisTools.RnaRegionAccessibility(Hairpin, 7, 4, model: "Turner1999");
        var window = AnalysisTools.RnaWindowedAccessibility(Hairpin, 12, 12, 4, model: "turner1999");
        Assert.Multiple(() =>
        {
            Assert.That(pf.EnsembleFreeEnergy,
                Is.EqualTo(RnaSecondaryStructure.CalculatePartitionFunction(Hairpin, t99).EnsembleFreeEnergy));
            Assert.That(pf.MfeFreeEnergy, Is.EqualTo(-7.2).Within(1e-9));
            Assert.That(region.UnpairedProbability,
                Is.EqualTo(RnaSecondaryStructure.CalculateRegionUnpairedProbability(Hairpin, t99, 7, 4)));
            Assert.That(region.OpeningEnergy,
                Is.EqualTo(RnaSecondaryStructure.CalculateRegionOpeningEnergy(Hairpin, t99, 7, 4)));
            Assert.That(window.UnpairedProbabilities[7][3],
                Is.EqualTo(RnaSecondaryStructure.CalculateWindowedUnpairedProbabilities(Hairpin, t99, 12, 12, 4)[7][3]));
            Assert.That(pf.EnsembleFreeEnergy, Is.Not.EqualTo(AnalysisTools.RnaPartitionFunction(Hairpin).EnsembleFreeEnergy));
        });
    }

    [Test]
    public void UnknownModel_IsRejectedByTheEnsembleTools()
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => AnalysisTools.RnaPartitionFunction(Hairpin, model: "turner1989"), Throws.ArgumentException);
            Assert.That(() => AnalysisTools.RnaRegionAccessibility(Hairpin, 7, 4, model: "turner1989"), Throws.ArgumentException);
            Assert.That(() => AnalysisTools.RnaWindowedAccessibility(Hairpin, model: "turner1989"), Throws.ArgumentException);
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
