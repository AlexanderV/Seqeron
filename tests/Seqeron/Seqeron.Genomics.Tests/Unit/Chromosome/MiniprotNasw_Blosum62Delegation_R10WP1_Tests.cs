// B10 R10-WP1 (A22-14, F803): GenomeAssemblyAnalyzer.NsBlosum62 (miniprot ns_mat) is no longer a second literal copy of BLOSUM62; it is built
// from the canonical ProteinAligner.Score by residue remap. Differential against the previous literal 22 x 22 table, every cell.

using System.Reflection;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

[TestFixture]
public class MiniprotNasw_Blosum62Delegation_R10WP1_Tests
{
    private const string Residues = "ARNDCQEGHILKMFPSTWYV*X";

    private static readonly int[] MiniprotLiteral =
    [
         4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0,-4, 0,
        -1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3,-4,-1,
        -2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3,-4,-1,
        -2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3,-4,-1,
         0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1,-4,-2,
        -1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2,-4,-1,
        -1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2,-4,-1,
         0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3,-4,-1,
        -2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3,-4,-1,
        -1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3,-4,-1,
        -1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1,-4,-1,
        -1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2,-4,-1,
        -1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1,-4,-1,
        -2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1,-4,-1,
        -1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2,-4,-2,
         1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2,-4, 0,
         0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0,-4, 0,
        -3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3,-4,-2,
        -2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1,-4,-1,
         0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4,-4,-1,
        -4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4, 1,-4,
         0,-1,-1,-1,-2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-2, 0, 0,-2,-1,-1,-4,-1,
    ];

    [Test]
    public void NsBlosum62_EveryCell_EqualsTheLiteralMiniprotTable()
    {
        var f = typeof(GenomeAssemblyAnalyzer).GetField("NsBlosum62", BindingFlags.NonPublic | BindingFlags.Static)!;
        var got = (int[])f.GetValue(null)!;
        Assert.That(got, Has.Length.EqualTo(484));
        Assert.Multiple(() =>
        {
            for (int i = 0; i < 484; i++)
                Assert.That(got[i], Is.EqualTo(MiniprotLiteral[i]), $"{Residues[i / 22]}/{Residues[i % 22]}");
        });
    }

    [Test]
    public void NsScoringMatrix_StopRowAndColumn_StillOverrideTheCanonicalMatrix()
    {
        var m = GenomeAssemblyAnalyzer.NsScoringMatrix(7);
        Assert.Multiple(() =>
        {
            for (int i = 0; i < 22; i++)
                if (i != 20) { Assert.That(m[20 * 22 + i], Is.EqualTo(-7)); Assert.That(m[i * 22 + 20], Is.EqualTo(-7)); }
            Assert.That(m[20 * 22 + 20], Is.EqualTo(1));
            Assert.That(m[0], Is.EqualTo(4), "A/A");
        });
    }
}
