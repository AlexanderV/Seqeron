using Seqeron.Genomics.Chromosome;
using NUnit.Framework;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// Tests for the <c>analyze_centromere</c> MCP tool.
/// Expected values come from ChromosomeAnalyzer.AnalyzeCentromere behavior documented in
/// Seqeron.Genomics.Tests/Unit/Chromosome/ChromosomeAnalyzer_Centromere_Tests.cs (CHROM-CENT-001,
/// Levan et al. 1964) — NOT from the wrapper's own output.
/// </summary>
[TestFixture]
public class AnalyzeCentromereTests
{
    [Test]
    public void AnalyzeCentromere_Schema_ValidatesCorrectly()
    {
        // Valid call must not throw.
        Assert.DoesNotThrow(() =>
            ChromosomeTools.AnalyzeCentromere("chr1", new string('A', 3000), 1000, 0.3));

        // Guards.
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AnalyzeCentromere("chr1", ""));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AnalyzeCentromere("chr1", null!));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AnalyzeCentromere("", "ACGTACGT"));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AnalyzeCentromere(null!, "ACGTACGT"));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AnalyzeCentromere("chr1", "ACGTACGT", windowSize: 0));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AnalyzeCentromere("chr1", "ACGTACGT", minAlphaSatelliteContent: 1.5));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AnalyzeCentromere("chr1", "ACGTACGT", minAlphaSatelliteContent: -0.1));
    }

    [Test]
    public void AnalyzeCentromere_Binding_InvokesSuccessfully()
    {
        // An array of 100 copies of the 171-bp alpha-satellite consensus (17100 bp) between runs of N, which end the
        // array exactly: arms 2000 + 8550 and 8550 + 30000, r = 3.65.
        string array = string.Concat(Enumerable.Repeat(ChromosomeAnalyzer.AlphaSatelliteConsensus, 100));
        var result = ChromosomeTools.AnalyzeCentromere(
            "chr1", new string('N', 2000) + array + new string('N', 30000), windowSize: 10000, minAlphaSatelliteContent: 0.3);

        Assert.Multiple(() =>
        {
            Assert.That(result.Chromosome, Is.EqualTo("chr1"));
            Assert.That(result.Start, Is.EqualTo(2000));
            Assert.That(result.End, Is.EqualTo(19100));
            Assert.That(result.Length, Is.EqualTo(17100));
            Assert.That(result.CentromereType, Is.EqualTo("Subtelocentric"));
            Assert.That(result.AlphaSatelliteContent, Is.EqualTo(1));
            Assert.That(result.TandemRepeatContent, Is.EqualTo(1));
            Assert.That(result.MonomerLength, Is.EqualTo(171));
            Assert.That(result.IsAcrocentric, Is.False);
        });
    }

    [Test]
    public void AnalyzeCentromere_NonRepetitiveSequence_ReturnsUnknown()
    {
        // Random, non-repetitive input: no centromere detected (mirrors
        // AnalyzeCentromere_RandomSequence_ReturnsUnknown).
        var random = new Random(12345);
        var bases = new[] { 'A', 'C', 'G', 'T' };
        var buf = new char[200000];
        for (int i = 0; i < buf.Length; i++) buf[i] = bases[random.Next(4)];
        var sequence = new string(buf);

        var result = ChromosomeTools.AnalyzeCentromere(
            "chr1", sequence, windowSize: 50000, minAlphaSatelliteContent: 0.3);

        Assert.Multiple(() =>
        {
            Assert.That(result.CentromereType, Is.EqualTo("Unknown"));
            Assert.That(result.Start, Is.Null);
            Assert.That(result.End, Is.Null);
            Assert.That(result.Length, Is.EqualTo(0));
            Assert.That(result.AlphaSatelliteContent, Is.Zero);
        });
    }
}
