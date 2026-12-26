// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
// (B05 test of master, moved here by B09 WP112h2: EMBOSS cons now lives in EmbossConsensus of this assembly and takes its matrices from SubstitutionMatrix.Blosum62 / EdnaFull.)
// MOTIF-CONS-001 / B05-R2 — the EMBOSS cons protein matrix is the canonical BLOSUM62 table of
// ProteinAligner (the private EBLOSUM62 copy in MotifFinder.AlignmentConsensus.cs was deleted after a
// differential test against it: same label order ARNDCQEGHILKMFPSTWYVBZX*, 576/576 cells equal in upper and
// lower case, incl. the B/Z/X/'*' rows and columns).
// Source (opened): EMBOSS 6.6.0 data file data/EBLOSUM62 from the Ubuntu package
// emboss-data_6.6.0+dfsg-7ubuntu2_all.deb (archive.ubuntu.com, file sha256
// 85510d3846ee6d5f4778e425cf8daf6e0dbb889b306f2d13434e1254780efb40; "Matrix made by matblas from
// blosum62.iij", "* column uses minimum score"). The literal rows below are copied from that file, in its
// label order.
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.Emboss.SequenceFormats;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class MotifFinder_EBlosum62Dedup_Tests
{
    internal const string EmbossLabels = "ARNDCQEGHILKMFPSTWYVBZX*";

    internal static readonly int[][] EmbossEBlosum62 =
    {
        new[] {  4, -1, -2, -2,  0, -1, -1,  0, -2, -1, -1, -1, -1, -2, -1,  1,  0, -3, -2,  0, -2, -1,  0, -4 }, // A
        new[] { -1,  5,  0, -2, -3,  1,  0, -2,  0, -3, -2,  2, -1, -3, -2, -1, -1, -3, -2, -3, -1,  0, -1, -4 }, // R
        new[] { -2,  0,  6,  1, -3,  0,  0,  0,  1, -3, -3,  0, -2, -3, -2,  1,  0, -4, -2, -3,  3,  0, -1, -4 }, // N
        new[] { -2, -2,  1,  6, -3,  0,  2, -1, -1, -3, -4, -1, -3, -3, -1,  0, -1, -4, -3, -3,  4,  1, -1, -4 }, // D
        new[] {  0, -3, -3, -3,  9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1, -3, -3, -2, -4 }, // C
        new[] { -1,  1,  0,  0, -3,  5,  2, -2,  0, -3, -2,  1,  0, -3, -1,  0, -1, -2, -1, -2,  0,  3, -1, -4 }, // Q
        new[] { -1,  0,  0,  2, -4,  2,  5, -2,  0, -3, -3,  1, -2, -3, -1,  0, -1, -3, -2, -2,  1,  4, -1, -4 }, // E
        new[] {  0, -2,  0, -1, -3, -2, -2,  6, -2, -4, -4, -2, -3, -3, -2,  0, -2, -2, -3, -3, -1, -2, -1, -4 }, // G
        new[] { -2,  0,  1, -1, -3,  0,  0, -2,  8, -3, -3, -1, -2, -1, -2, -1, -2, -2,  2, -3,  0,  0, -1, -4 }, // H
        new[] { -1, -3, -3, -3, -1, -3, -3, -4, -3,  4,  2, -3,  1,  0, -3, -2, -1, -3, -1,  3, -3, -3, -1, -4 }, // I
        new[] { -1, -2, -3, -4, -1, -2, -3, -4, -3,  2,  4, -2,  2,  0, -3, -2, -1, -2, -1,  1, -4, -3, -1, -4 }, // L
        new[] { -1,  2,  0, -1, -3,  1,  1, -2, -1, -3, -2,  5, -1, -3, -1,  0, -1, -3, -2, -2,  0,  1, -1, -4 }, // K
        new[] { -1, -1, -2, -3, -1,  0, -2, -3, -2,  1,  2, -1,  5,  0, -2, -1, -1, -1, -1,  1, -3, -1, -1, -4 }, // M
        new[] { -2, -3, -3, -3, -2, -3, -3, -3, -1,  0,  0, -3,  0,  6, -4, -2, -2,  1,  3, -1, -3, -3, -1, -4 }, // F
        new[] { -1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4,  7, -1, -1, -4, -3, -2, -2, -1, -2, -4 }, // P
        new[] {  1, -1,  1,  0, -1,  0,  0,  0, -1, -2, -2,  0, -1, -2, -1,  4,  1, -3, -2, -2,  0,  0,  0, -4 }, // S
        new[] {  0, -1,  0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1,  1,  5, -2, -2,  0, -1, -1,  0, -4 }, // T
        new[] { -3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1,  1, -4, -3, -2, 11,  2, -3, -4, -3, -2, -4 }, // W
        new[] { -2, -2, -2, -3, -2, -1, -2, -3,  2, -1, -1, -2, -1,  3, -3, -2, -2,  2,  7, -1, -3, -2, -1, -4 }, // Y
        new[] {  0, -3, -3, -3, -1, -2, -2, -3, -3,  3,  1, -2,  1, -1, -2, -2,  0, -3, -1,  4, -3, -2, -1, -4 }, // V
        new[] { -2, -1,  3,  4, -3,  0,  1, -1,  0, -3, -4,  0, -3, -3, -2,  0, -1, -4, -3, -3,  4,  1, -1, -4 }, // B
        new[] { -1,  0,  0,  1, -3,  3,  4, -2,  0, -3, -3,  1, -1, -3, -1,  0, -1, -3, -2, -2,  1,  4, -1, -4 }, // Z
        new[] {  0, -1, -1, -1, -2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -2,  0,  0, -2, -1, -1, -1, -1, -1, -4 }, // X
        new[] { -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4,  1 }, // *
    };

    [Test]
    public void CanonicalLabels_AreEmbossLabelOrder()
    {
        Assert.That(ProteinAligner.Labels, Is.EqualTo(EmbossLabels));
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
                    int expected = EmbossEBlosum62[i][j];
                    Assert.That(ProteinAligner.Score(x, y), Is.EqualTo(expected), $"{x}{y}");
                    Assert.That(ProteinAligner.Score(char.ToLowerInvariant(x), char.ToLowerInvariant(y)),
                        Is.EqualTo(expected), $"lower {x}{y}");
                }
        });
    }

    [Test]
    public void StarColumn_IsMatrixMinimum_AndStarStar_IsOne()
    {
        // EBLOSUM62 header: "* column uses minimum score" (−4); '*' vs '*' = 1.
        Assert.Multiple(() =>
        {
            foreach (char c in EmbossLabels.TrimEnd('*'))
            {
                Assert.That(ProteinAligner.Score(c, '*'), Is.EqualTo(-4), $"{c}*");
                Assert.That(ProteinAligner.Score('*', c), Is.EqualTo(-4), $"*{c}");
            }
            Assert.That(ProteinAligner.Score('*', '*'), Is.EqualTo(1));
        });
    }

    [TestCase('J'), TestCase('O'), TestCase('U'), TestCase('-')]
    public void NonLabel_IsUnscoredByCons(char c)
    {
        // Not an EBLOSUM62 label → EMBOSS code 0 in cons: no score, no positive match. A column of
        // three non-labels has no positive match, so with plurality 1 cons emits the no-consensus symbol,
        // lower-cased because positive matches 0 ≤ setcase (default 1.5); a scored column ('W') is kept.
        Assert.That(ProteinAligner.Labels.Contains(c), Is.False);
        string row = c.ToString();
        Assert.That(EmbossConsensus.GenerateEmbossConsensus(new[] { row, row, row }, ConsensusResidueType.Protein, plurality: 1f),
            Is.EqualTo("x"));
        Assert.That(EmbossConsensus.GenerateEmbossConsensus(new[] { "W", "W", "W" }, ConsensusResidueType.Protein, plurality: 1f),
            Is.EqualTo("W"));
    }
}
