using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

/// <summary>B15 R2-A1: MCP bindings of the AIMER imprinting-like AMR caller (aimer_get_bin, aimer_bin_extension, aimer_get_amr).</summary>
[TestFixture]
public class AimerToolsTests
{
    private static AimerReadDto[] ImprintedReads() =>
        Enumerable.Repeat(new AimerReadDto(4, 0), 12).Concat(Enumerable.Repeat(new AimerReadDto(0, 4), 12)).ToArray();

    [Test]
    public void AimerGetBin_SplitsAnImprintedBin()
    {
        var r = AnnotationTools.AimerGetBin("chr1", 6000, 6300, 15, ImprintedReads());
        Assert.That(r.Bin, Is.Not.Null);
        Assert.Multiple(() =>
        {
            Assert.That(r.Bin!.Group1Reads + r.Bin.Group2Reads, Is.EqualTo(24));
            Assert.That(r.MinorFraction, Is.EqualTo(0.5).Within(1e-12));
            Assert.That(Math.Abs(r.Diff!.Value), Is.EqualTo(1.0).Within(1e-6));
            Assert.That(r.Bin.AverageMethylation, Is.EqualTo(0.5).Within(1e-12));
        });
    }

    [Test]
    public void AimerGetBin_TooFewReadsIsNull()
    {
        var r = AnnotationTools.AimerGetBin("chr1", 0, 300, 15, ImprintedReads().Take(10).ToArray());
        Assert.That((r.Bin, r.Diff, r.MinorFraction), Is.EqualTo(((AimerBinDto?)null, (double?)null, (double?)null)));
    }

    [Test]
    public void AimerBinExtension_And_GetAmr_ChainDelegatingTools()
    {
        var bins = new[]
        {
            new AimerBinDto("chr1", 1000, 1300, 0.01, 0.98, 20, 20, 0.5, 15, 0.5),
            new AimerBinDto("chr1", 1400, 1700, 0.02, 0.97, 19, 21, 0.5, 12, 0.5),
        };
        var ext = AnnotationTools.AimerBinExtension(bins);
        var region = ext.Regions.Single();
        Assert.Multiple(() =>
        {
            Assert.That((region.Start, region.End, region.BinCount, region.MaxCpG), Is.EqualTo((1000, 1700, 2, 15)));
            Assert.That(region.Score, Is.EqualTo((0.97 + 0.95) / 2).Within(1e-12));
            Assert.That(region.Ratio, Is.EqualTo((0.5 + 19.0 / 40) / 2).Within(1e-12));
        });

        var amr = AnnotationTools.AimerGetAmr(
            ext.Regions, new AimerLogisticModelDto(-1.0, 0, 0.001, 0, 0),
            [new AimerGeneDto("Peg10", "chr1", 3000, 4000)], [new AimerKnownDmrDto("chr1", 1500, 1600, "gdmr")],
            [new AimerTissueGenesDto("Lung", ["Peg10"])]).Amrs.Single();
        Assert.Multiple(() =>
        {
            Assert.That(amr.Probability, Is.EqualTo(1 / (1 + Math.Exp(-(-1.0 + 0.7)))).Within(1e-12));
            Assert.That(amr.Genes, Is.EqualTo(new[] { "Peg10" }));
            Assert.That(amr.KnownDmrs, Is.EqualTo(new[] { "gdmr" }));
            Assert.That(amr.Tissues, Is.EqualTo(new[] { "Lung" }));
        });

        Assert.That(AnnotationTools.AimerGetAmr(ext.Regions, new AimerLogisticModelDto(0, 0, 0, 0, 0),
            [new AimerGeneDto("Peg10", "chr1", 3000, 4000)], null, [new AimerTissueGenesDto("Lung", ["Peg10"])], "Lung").Amrs, Is.Empty);
    }

    [Test]
    public void AimerTools_ValidateArguments()
    {
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.AimerGetBin("c", 0, 1, 5, null!));
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.AimerBinExtension(null!));
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.AimerGetAmr(null!, new AimerLogisticModelDto(0, 0, 0, 0, 0)));
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.AimerGetAmr([], null!));
        Assert.Throws<ArgumentException>(() => AnnotationTools.AimerGetBin("c", 5, 5, 5, ImprintedReads()));
    }
}
