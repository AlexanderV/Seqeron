using NUnit.Framework;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// <see cref="BlastUngappedKarlin.ComputeNucleotide"/> against NCBI BLAST+ 2.12.0 <c>blastn -ungapped -dust no</c>
/// (<c>Statistics_lambda</c> / <c>kappa</c> / <c>entropy</c> of the XML report; random cross-check:
/// <c>tools/review/oracles/B17/blastn_ungapped_karlin_oracle.py</c>).
/// </summary>
[TestFixture]
public class BlastUngappedKarlin_Nucleotide_Tests
{
    [TestCase("ATCTCCACCACCTTCCGKCGCAGGYGGGTC", 4, -5, 0.315505635067737, 0.311527280047469, 0.793695414051781)]
    [TestCase("DTCCTATCTTGATDAAAWCTWAGACAGAACT", 1, -2, 1.46689812470464, 0.654597622919368, 1.24808641818729)]
    [TestCase("VRATCGCGGCCGRCVGMCTGTYCGGGGGCYAGTGGCCR", 2, -3, 0.741481357254675, 0.434611326150761, 1.08318562312725)]
    public void ComputeNucleotide_QueryWithAmbiguityCodes_MatchesBlastn(string query, int reward, int penalty,
        double lambda, double k, double h)
    {
        var block = BlastUngappedKarlin.ComputeNucleotide(query, reward, penalty);

        Assert.That(block, Is.Not.Null);
        Assert.Multiple(() =>
        {
            Assert.That(block!.Value.Lambda, Is.EqualTo(lambda).Within(1e-12));
            Assert.That(block.Value.K, Is.EqualTo(k).Within(1e-12));
            Assert.That(block.Value.H, Is.EqualTo(h).Within(1e-12));
        });
    }

    [Test]
    public void ComputeNucleotide_NAndLowerCaseAreHandledAsBlastn()
    {
        var expected = BlastUngappedKarlin.ComputeNucleotide("ATCTCCACCACCTTCCGKCGCAGGYGGGTC", 4, -5);

        Assert.That(BlastUngappedKarlin.ComputeNucleotide("atctccaccaccttccgkcgcaggygggtcNNNNNN", 4, -5), Is.EqualTo(expected));
        Assert.That(BlastUngappedKarlin.ComputeNucleotide("NNNN", 2, -3), Is.Null);
    }

    [Test]
    public void ComputeFromScoreProbabilities_NoPositiveOrNegativeMean_IsNull()
    {
        Assert.Multiple(() =>
        {
            Assert.That(BlastUngappedKarlin.ComputeFromScoreProbabilities([1.0], -1), Is.Null);
            Assert.That(BlastUngappedKarlin.ComputeFromScoreProbabilities([0.25, 0.0, 0.75], -1), Is.Null);
            Assert.That(() => BlastUngappedKarlin.ComputeFromScoreProbabilities([-0.5, 1.5], -1), NUnit.Framework.Throws.ArgumentException);
        });
    }
}
