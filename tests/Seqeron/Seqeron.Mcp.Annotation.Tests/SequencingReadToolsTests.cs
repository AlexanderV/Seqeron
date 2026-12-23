using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

/// <summary>B15 audit A16/A18/A26: MCP bindings of the paired-end / M-bias calling, over-conversion and callpeak APIs.</summary>
[TestFixture]
public class SequencingReadToolsTests
{
    private const string Reference = "ACGTACGTAC";

    [Test]
    public void MethylationFromBisulfite_ReadPair_CountsOverlapOnce()
    {
        // Mates cover the same CpGs; Bismark --no_overlap (default) takes read 1 only for the shared positions.
        var pair = new BisulfiteReadPairDto(new BisulfiteReadDto(Reference, 0), new BisulfiteReadDto(Reference, 0));
        var pairs = new[] { pair };

        var deduplicated = AnnotationTools.MethylationFromBisulfite(Reference, readPairs: pairs).Sites;
        var doubled = AnnotationTools.MethylationFromBisulfite(Reference, readPairs: pairs, includeOverlap: true).Sites;

        Assert.That(deduplicated.Select(s => (s.Position, s.Coverage)), Is.EqualTo(new[] { (1, 1), (5, 1) }));
        Assert.That(doubled.Select(s => (s.Position, s.Coverage)), Is.EqualTo(new[] { (1, 2), (5, 2) }));
    }

    [Test]
    public void MethylationFromBisulfite_TrimmingAndQuality_Delegate()
    {
        var read = new BisulfiteReadDto(Reference, 0, Qualities: "I#IIIIIIII");
        Assert.That(AnnotationTools.MethylationFromBisulfite(Reference, new[] { read }, ignoreFivePrime: 2).Sites.Select(s => s.Position),
            Is.EqualTo(new[] { 5 }));
        Assert.That(AnnotationTools.MethylationFromBisulfite(Reference, new[] { read }, minBaseQuality: 20).Sites.Select(s => s.Position),
            Is.EqualTo(new[] { 5 }));
        Assert.Throws<ArgumentException>(() => AnnotationTools.MethylationFromBisulfite(
            Reference, new[] { read }, readPairs: new[] { new BisulfiteReadPairDto(read, read) }));
        Assert.Throws<ArgumentException>(() => AnnotationTools.MethylationFromBisulfite(Reference));
    }

    [Test]
    public void BisulfiteMBias_ReportsTrimmedReadPositions()
    {
        var table = AnnotationTools.BisulfiteMBias(Reference, new[] { new BisulfiteReadDto("ACGTATGTAC", 0) }).Positions;
        Assert.That(table.Where(r => r.Methylated + r.Unmethylated > 0).Select(r => (r.ReadNumber, r.Context, r.Position, r.Methylated, r.Unmethylated)),
            Is.EquivalentTo(new[] { (1, "CpG", 2, 1, 0), (1, "CpG", 6, 0, 1) }));
    }

    [Test]
    public void SimulateBisulfiteConversion_FullOverConversion_ConvertsProtectedCytosine()
    {
        var result = AnnotationTools.SimulateBisulfiteConversion("ACGCGT", new List<int> { 1 }, methylatedConversionRate: 1.0);
        Assert.That(result.Converted, Is.EqualTo("ATGTGT"));
    }

    [Test]
    public void CallPeaks_LonePile_GivesMacsPeakAndTrack()
    {
        var reads = Enumerable.Range(0, 3).Select(_ => new ReadIntervalDto("chr1", 1000, 1036)).ToList();
        var result = AnnotationTools.CallPeaks(reads, effectiveGenomeSize: 3000, noModel: true, extensionSize: 100,
            noLambda: true, keepAllDuplicates: true, includeTrack: true);

        var peak = result.Peaks.Single();
        Assert.That((peak.Start, peak.End, peak.Summit, peak.Pileup), Is.EqualTo((1000, 1100, 1050, 3.0)));
        // -log10 scipy.stats.poisson.sf(3, 0.1) = 5.414897
        Assert.That(peak.PValueScore, Is.EqualTo(5.414897).Within(1e-4));
        Assert.That(result.TreatmentTotal, Is.EqualTo(3));
        Assert.That(result.Track, Is.Not.Empty);
        Assert.That(AnnotationTools.CallPeaks(reads, noModel: true).Track, Is.Null);
        Assert.Throws<InvalidOperationException>(() => AnnotationTools.CallPeaks(reads));
    }
}
