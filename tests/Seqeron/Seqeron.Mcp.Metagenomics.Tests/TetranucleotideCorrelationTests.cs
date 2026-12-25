using NUnit.Framework;
using Seqeron.Mcp.Metagenomics.Tools;

namespace Seqeron.Mcp.Metagenomics.Tests;

// Wraps MetagenomicsAnalyzer.TetranucleotideZScoreCorrelation. Values: tools/review/oracles/B17/tetra_oracle.py.
[TestFixture]
public class TetranucleotideCorrelationTests
{
    private const string X = "ATGGCGTACGCTTGAGGCTAAGCTTGCATGCCGGATCCGTAAACGT";
    private const string Y = "TTGACCGGTAAGCCTTAGGCATCGATCGGATCCAAGCTTGCA";

    [Test]
    public void TetranucleotideCorrelation_Schema_ValidatesCorrectly()
        => Assert.DoesNotThrow(() => MetagenomicsTools.TetranucleotideCorrelation("", ""));

    [Test]
    public void TetranucleotideCorrelation_Binding_InvokesSuccessfully()
        => Assert.That(MetagenomicsTools.TetranucleotideCorrelation(X, Y).Correlation,
            Is.EqualTo(0.2756610759202066).Within(1e-12));
}
