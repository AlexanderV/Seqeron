using NUnit.Framework;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>Tests for the <c>generate_random_rna</c> MCP tool (delegates to RnaSecondaryStructure.GenerateRandomRna).</summary>
[TestFixture]
public class GenerateRandomRnaTests
{
    [Test]
    public void GenerateRandomRna_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnalysisTools.GenerateRandomRna(10));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.GenerateRandomRna(10, 1.5));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.GenerateRandomRna(10, -0.1));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.GenerateRandomRna(-1));
    }

    [Test]
    public void GenerateRandomRna_Binding_SeedIsDeterministicAndAlphabetIsAcgu()
    {
        string a = AnalysisTools.GenerateRandomRna(64, 0.5, seed: 42).Sequence;
        string b = AnalysisTools.GenerateRandomRna(64, 0.5, seed: 42).Sequence;
        Assert.Multiple(() =>
        {
            Assert.That(a, Is.EqualTo(b));
            Assert.That(a, Has.Length.EqualTo(64));
            Assert.That(a.All(c => "ACGU".Contains(c)), Is.True);
            Assert.That(a, Is.EqualTo(Seqeron.Genomics.Analysis.RnaSecondaryStructure.GenerateRandomRna(64, new Random(42), 0.5)));
            Assert.That(AnalysisTools.GenerateRandomRna(0).Sequence, Is.Empty);
        });
    }

    [Test]
    public void GenerateRandomRna_GcContentExtremes()
    {
        Assert.That(AnalysisTools.GenerateRandomRna(100, 1.0, 1).Sequence.All(c => c is 'G' or 'C'), Is.True);
        Assert.That(AnalysisTools.GenerateRandomRna(100, 0.0, 1).Sequence.All(c => c is 'A' or 'U'), Is.True);
    }
}
