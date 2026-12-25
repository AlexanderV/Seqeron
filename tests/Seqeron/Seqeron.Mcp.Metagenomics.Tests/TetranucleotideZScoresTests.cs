using NUnit.Framework;
using Seqeron.Mcp.Metagenomics.Tools;

namespace Seqeron.Mcp.Metagenomics.Tests;

// Wraps MetagenomicsAnalyzer.CalculateTetranucleotideZScores. Values: tools/review/oracles/B17/tetra_oracle.py.
[TestFixture]
public class TetranucleotideZScoresTests
{
    private const string X = "ATGGCGTACGCTTGAGGCTAAGCTTGCATGCCGGATCCGTAAACGT";

    [Test]
    public void TetranucleotideZScores_Schema_ValidatesCorrectly()
        => Assert.That(MetagenomicsTools.TetranucleotideZScores("").Items.Select(i => i.ZScore), Has.Exactly(256).Zero);

    [Test]
    public void TetranucleotideZScores_Binding_InvokesSuccessfully()
    {
        var z = MetagenomicsTools.TetranucleotideZScores(X).Items.ToDictionary(i => i.Tetranucleotide, i => i.ZScore);

        Assert.Multiple(() =>
        {
            Assert.That(z, Has.Count.EqualTo(256));
            Assert.That(z["ACGT"], Is.EqualTo(-0.6324555320336759).Within(1e-12));
            Assert.That(z["AAGC"], Is.EqualTo(1.3693063937629155).Within(1e-12));
        });
    }
}
