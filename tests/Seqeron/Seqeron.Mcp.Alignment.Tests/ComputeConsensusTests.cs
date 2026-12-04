using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

[TestFixture]
public class ComputeConsensusTests
{
    [Test]
    public void ComputeConsensus_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AlignmentTools.ComputeConsensus(new[] { "ACGT", "ACGT" }));
        // Ragged lengths are rejected by the binding when more than one read is supplied.
        Assert.Throws<ArgumentException>(() => AlignmentTools.ComputeConsensus(new[] { "ACGT", "ACG" }));
        // Empty input yields empty consensus.
        Assert.That(AlignmentTools.ComputeConsensus(Array.Empty<string>()).Consensus, Is.EqualTo(""));
    }

    [Test]
    public void ComputeConsensus_Binding_InvokesSuccessfully()
    {
        // Majority vote per column (Biopython dumb_consensus, threshold 0.5):
        // col 4: A,A,A -> A. col 4 of "ACGA" differs but A/G tie broken by majority A.
        // "ACGT","ACGT","ACGA": columns A,C,G,{T,T,A} -> T wins (2/3 >= 0.5).
        var r = AlignmentTools.ComputeConsensus(new[] { "ACGT", "ACGT", "ACGA" }, threshold: 0.5);
        Assert.That(r.Consensus, Is.EqualTo("ACGT"));

        // No majority at a column (tie) -> ambiguous 'N'.
        var tie = AlignmentTools.ComputeConsensus(new[] { "A", "C" });
        Assert.That(tie.Consensus, Is.EqualTo("N"));
    }

    [Test]
    public void ComputeConsensus_BiopythonOptions_DelegateToCanonicalConsensus()
    {
        // Values from Biopython 1.85 dumb_consensus (docs/Evidence/ASSEMBLY-CONSENSUS-001-Evidence.md).
        Assert.Multiple(() =>
        {
            Assert.That(AlignmentTools.ComputeConsensus(new[] { "N", "N", "A" }, threshold: 0.5, ambiguous: "X").Consensus,
                Is.EqualTo("N"), "N is a residue, not ignored.");
            Assert.That(AlignmentTools.ComputeConsensus(new[] { "A-", "AC" }, requireMultiple: true).Consensus,
                Is.EqualTo("AN"));
            Assert.That(AlignmentTools.ComputeConsensus(new[] { "ACGT", "ATGT", "ATGT" }, threshold: 0.7).Consensus,
                Is.EqualTo("ANGT"));
            Assert.That(AlignmentTools.ComputeConsensus(new[] { "aa", "Aa", "AA" }, threshold: 0.5, ignoreCase: false).Consensus,
                Is.EqualTo("Aa"));
            // R3-WP2 (A20-8): the default threshold is Biopython's 0.7 (2/3 < 0.7 -> ambiguous), 0.5 stays explicit.
            Assert.That(AlignmentTools.ComputeConsensus(new[] { "ACGT", "ACGT", "TCGT" }).Consensus, Is.EqualTo("NCGT"));
            Assert.That(AlignmentTools.ComputeConsensus(new[] { "ACGT", "ACGT", "TCGT" }, threshold: 0.5).Consensus, Is.EqualTo("ACGT"));
            Assert.Throws<ArgumentException>(() => AlignmentTools.ComputeConsensus(new[] { "A" }, ambiguous: "XY"));
            Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.ComputeConsensus(new[] { "A" }, double.NaN));
        });
    }
}
