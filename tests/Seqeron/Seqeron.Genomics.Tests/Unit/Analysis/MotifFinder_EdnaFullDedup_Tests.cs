// MOTIF-CONS-001 / B05-R1 — the EMBOSS cons nucleotide matrix is the canonical EDNAFULL table of
// OverlapAlignment (the private copy in MotifFinder.AlignmentConsensus.cs was deleted after a
// differential test against it: same label order, 256/256 cells equal, upper and lower case).
// Source (opened): EMBOSS 6.6.0 data file data/EDNAFULL from the Ubuntu package
// emboss-data_6.6.0+dfsg-7ubuntu2_all.deb (archive.ubuntu.com, file sha256
// 12c70996191c165933008ba6cb5d08ce10a133849c62abc97b57710e057f7c47; "created by Todd Lowe 12/10/92").
// The literal rows below are copied from that file, in its label order.
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class MotifFinder_EdnaFullDedup_Tests
{
    internal const string EmbossLabels = "ATGCSWRYKMBVHDNU";

    internal static readonly int[][] EmbossEdnaFull =
    {
        new[] {  5, -4, -4, -4, -4,  1,  1, -4, -4,  1, -4, -1, -1, -1, -2, -4 }, // A
        new[] { -4,  5, -4, -4, -4,  1, -4,  1,  1, -4, -1, -4, -1, -1, -2,  5 }, // T
        new[] { -4, -4,  5, -4,  1, -4,  1, -4,  1, -4, -1, -1, -4, -1, -2, -4 }, // G
        new[] { -4, -4, -4,  5,  1, -4, -4,  1, -4,  1, -1, -1, -1, -4, -2, -4 }, // C
        new[] { -4, -4,  1,  1, -1, -4, -2, -2, -2, -2, -1, -1, -3, -3, -1, -4 }, // S
        new[] {  1,  1, -4, -4, -4, -1, -2, -2, -2, -2, -3, -3, -1, -1, -1,  1 }, // W
        new[] {  1, -4,  1, -4, -2, -2, -1, -4, -2, -2, -3, -1, -3, -1, -1, -4 }, // R
        new[] { -4,  1, -4,  1, -2, -2, -4, -1, -2, -2, -1, -3, -1, -3, -1,  1 }, // Y
        new[] { -4,  1,  1, -4, -2, -2, -2, -2, -1, -4, -1, -3, -3, -1, -1,  1 }, // K
        new[] {  1, -4, -4,  1, -2, -2, -2, -2, -4, -1, -3, -1, -1, -3, -1, -4 }, // M
        new[] { -4, -1, -1, -1, -1, -3, -3, -1, -1, -3, -1, -2, -2, -2, -1, -1 }, // B
        new[] { -1, -4, -1, -1, -1, -3, -1, -3, -3, -1, -2, -1, -2, -2, -1, -4 }, // V
        new[] { -1, -1, -4, -1, -3, -1, -3, -1, -3, -1, -2, -2, -1, -2, -1, -1 }, // H
        new[] { -1, -1, -1, -4, -3, -1, -1, -3, -1, -3, -2, -2, -2, -1, -1, -1 }, // D
        new[] { -2, -2, -2, -2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -2 }, // N
        new[] { -4,  5, -4, -4, -4,  1, -4,  1,  1, -4, -1, -4, -1, -1, -2,  5 }, // U
    };

    [Test]
    public void CanonicalAlphabet_IsEmbossLabelOrder()
    {
        Assert.That(OverlapAlignment.EdnaFullAlphabet, Is.EqualTo(EmbossLabels));
    }

    [Test]
    public void CanonicalScore_EqualsEmbossDataFile_EveryCell_BothCases()
    {
        Assert.Multiple(() =>
        {
            for (int i = 0; i < EmbossLabels.Length; i++)
                for (int j = 0; j < EmbossLabels.Length; j++)
                {
                    char x = EmbossLabels[i], y = EmbossLabels[j];
                    int expected = EmbossEdnaFull[i][j];
                    Assert.That(OverlapAlignment.EdnaFullMatrixScore(x, y), Is.EqualTo(expected), $"{x}{y}");
                    Assert.That(OverlapAlignment.EdnaFullMatrixScore(char.ToLowerInvariant(x), char.ToLowerInvariant(y)),
                        Is.EqualTo(expected), $"lower {x}{y}");
                    Assert.That(OverlapAlignment.Scoring.EdnaFull().Substitution(x, y), Is.EqualTo((double)expected), $"Scoring {x}{y}");
                }
        });
    }

    [TestCase('X'), TestCase('E'), TestCase('-'), TestCase('*'), TestCase('?'), TestCase('\u212A')]
    public void NonTableSymbol_IsNotInAlphabet_AndScoresMatrixMinimum(char c)
    {
        Assert.That(OverlapAlignment.EdnaFullAlphabet, Does.Not.Contain(c));
        Assert.That(OverlapAlignment.EdnaFullMatrixScore(c, 'A'), Is.EqualTo(-4));
        Assert.That(OverlapAlignment.EdnaFullMatrixScore('A', c), Is.EqualTo(-4));
    }
}
