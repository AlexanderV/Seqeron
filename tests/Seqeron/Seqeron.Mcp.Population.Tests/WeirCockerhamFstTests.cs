using NUnit.Framework;
using Seqeron.Mcp.Population.Tools;

namespace Seqeron.Mcp.Population.Tests;

/// <summary>
/// weir_cockerham_fst: reference values from R hierfstat 0.5-11 <c>wc</c> (theta, f) and scikit-allel 1.3.13
/// <c>weir_cockerham_fst</c> (F) on a 2-locus, 3-population, multi-allelic sample with missing genotypes.
/// </summary>
[TestFixture]
public class WeirCockerhamFstTests
{
    private const string Data = "11 11 12 -- 21 31 12 22 21 11 32 21 21 22 11 11 21|-- 11 12 11 22 31 32 12 11 22 12 12 11 31 12 31 11 12 12 23 -- 33 12 21 32 11 12 12 21|23 -- 21 23 21 23 12 21 23/11 21 22 33|13 12 13 12 31 22 13 11 13 23 33 --|-- 22 11 33 22 12 31 23 11 -- 12 22 32 11 21 21 12 32 31 -- 32";

    private static GenotypeLocusItem[] Parse(string data) =>
        data.Split('/').Select((locus, i) => new GenotypeLocusItem($"L{i}", locus.Split('|').Select((pop, p) =>
            new PopulationGenotypesItem($"P{p}", pop.Split(' ', StringSplitOptions.RemoveEmptyEntries)
                .Select(g => g == "--" ? new[] { -1, -1 } : new[] { g[0] - '0', g[1] - '0' }).ToArray())).ToList())).ToArray();

    [Test]
    public void WeirCockerhamFst_Binding_MatchesHierfstatAndScikitAllel()
    {
        var r = PopulationTools.WeirCockerhamFst(Parse(Data));
        Assert.Multiple(() =>
        {
            Assert.That(r.Fst, Is.EqualTo(-0.00554452536610004).Within(1e-12));
            Assert.That(r.Fis, Is.EqualTo(-0.00544318110408864).Within(1e-12));
            Assert.That(r.Fit, Is.EqualTo(-0.011017886325892734).Within(1e-12));
            Assert.That(r.LociAnalysed, Is.EqualTo(2));
            Assert.That(r.Loci, Has.Count.EqualTo(2));
            Assert.That(r.Loci[0].LocusId, Is.EqualTo("L0"));
            Assert.That(r.Loci[0].Fst, Is.EqualTo(0.0190311172491522).Within(1e-12));
            Assert.That(r.Loci[1].Fis, Is.EqualTo(0.112699488569844).Within(1e-12));
            Assert.That(r.Loci[0].Alleles.Sum(a => a.A!.Value), Is.EqualTo(r.Loci[0].A!.Value).Within(1e-13));
            Assert.That(1 - r.Fit!.Value, Is.EqualTo((1 - r.Fis!.Value) * (1 - r.Fst!.Value)).Within(1e-13));
        });
    }

    [Test]
    public void WeirCockerhamFst_SingleLocusOnePopulation_IsUndefined()
    {
        var r = PopulationTools.WeirCockerhamFst(Parse("11 12 22"));
        Assert.Multiple(() =>
        {
            Assert.That(r.Fst, Is.Null);
            Assert.That(r.Loci[0].Analysed, Is.False);
            Assert.That(r.Loci[0].MeanSampleSize, Is.EqualTo(3));
        });
    }

    [Test]
    public void WeirCockerhamFst_InvalidInput_Throws()
    {
        Assert.Throws<ArgumentNullException>(() => PopulationTools.WeirCockerhamFst(null!));
        Assert.Throws<ArgumentException>(() => PopulationTools.WeirCockerhamFst(
            new[] { new GenotypeLocusItem("x", new[] { new PopulationGenotypesItem("a", new[] { new[] { 1, 2, 3 } }) }) }));
        Assert.Throws<ArgumentException>(() => PopulationTools.WeirCockerhamFst(new[] { new GenotypeLocusItem("x", null!) }));
    }
}
