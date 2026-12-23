using NUnit.Framework;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// Tests for the <c>analyze_telomeres</c> MCP tool.
/// Expected values derive from ChromosomeAnalyzer.AnalyzeTelomeres: the 3' end is matched against
/// the repeat unit and the 5' end against its reverse complement; the tract is the maximal scoring one (seqtk telo).
/// </summary>
[TestFixture]
public class AnalyzeTelomeresTests
{
    private static string Repeat(string unit, int n) => string.Concat(Enumerable.Repeat(unit, n));

    [Test]
    public void AnalyzeTelomeres_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => ChromosomeTools.AnalyzeTelomeres("chr1", "ACGTACGT"));

        Assert.Throws<ArgumentException>(() => ChromosomeTools.AnalyzeTelomeres("chr1", ""));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AnalyzeTelomeres("chr1", null!));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AnalyzeTelomeres("", "ACGT"));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AnalyzeTelomeres("chr1", "ACGT", telomereRepeat: ""));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AnalyzeTelomeres("chr1", "ACGT", searchLength: 0));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AnalyzeTelomeres("chr1", "ACGT", penalty: -1));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AnalyzeTelomeres("chr1", "ACGT", maxDrop: -1));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AnalyzeTelomeres("chr1", "ACGT", variantRepeats: ["TCAG"]));
    }

    [Test]
    public void AnalyzeTelomeres_Binding_InvokesSuccessfully()
    {
        // 100 tandem TTAGGG = 600 bp: pure 3' telomere; 5' end starts with TTAGGG, not CCCTAA.
        var result = ChromosomeTools.AnalyzeTelomeres("chrT", Repeat("TTAGGG", 100));

        Assert.Multiple(() =>
        {
            Assert.That(result.Chromosome, Is.EqualTo("chrT"));
            Assert.That(result.Has3PrimeTelomere, Is.True);
            Assert.That(result.TelomereLength3Prime, Is.EqualTo(600));
            Assert.That(result.RepeatPurity3Prime, Is.EqualTo(1.0).Within(1e-9));
            Assert.That(result.Has5PrimeTelomere, Is.False);
            Assert.That(result.TelomereLength5Prime, Is.EqualTo(0));
            // 600 < criticalLength (3000) and 3' telomere present -> critically short.
            Assert.That(result.IsCriticallyShort, Is.True);
        });
    }

    [Test]
    public void AnalyzeTelomeres_ScoringParameters_ArePassedOn()
    {
        // Two tracts of 120 bp around 60 bp without repeats: joined unless maxDrop stops the scan or the penalty outweighs the second tract.
        string sequence = new string('C', 200) + Repeat("TTAGGG", 20) + new string('C', 60) + Repeat("TTAGGG", 20);
        Assert.Multiple(() =>
        {
            Assert.That(ChromosomeTools.AnalyzeTelomeres("c", sequence).TelomereLength3Prime, Is.EqualTo(300));
            Assert.That(ChromosomeTools.AnalyzeTelomeres("c", sequence, maxDrop: 30).TelomereLength3Prime, Is.EqualTo(120));
            Assert.That(ChromosomeTools.AnalyzeTelomeres("c", sequence, penalty: 3).TelomereLength3Prime, Is.EqualTo(120));
            Assert.That(ChromosomeTools.AnalyzeTelomeres("c", new string('C', 99) + Repeat("TCAGGG", 9) + Repeat("TTAGGG", 9),
                variantRepeats: ["TCAGGG"]).TelomereLength3Prime, Is.EqualTo(108));
        });
    }

    [Test]
    public void AnalyzeTelomeres_NonTelomericSequence_NoTelomere()
    {
        var result = ChromosomeTools.AnalyzeTelomeres("chr1", Repeat("ACGT", 300));

        Assert.Multiple(() =>
        {
            Assert.That(result.Has3PrimeTelomere, Is.False);
            Assert.That(result.TelomereLength3Prime, Is.EqualTo(0));
            Assert.That(result.Has5PrimeTelomere, Is.False);
        });
    }
}
