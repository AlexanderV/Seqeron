// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.PairwiseAlignment, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using NUnit.Framework;
using Seqeron.Genomics.Emboss.PairwiseAlignment;
using Seqeron.Genomics.Emboss.SequenceFormats;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ALIGN-MULTI-001 (B09 WP112b, F445-F449, R15-11c): the nine files of the EMBOSS data directory that are no substitution matrices but that the matrix readers of EMBOSS 6.6.0 accept as
/// <c>-matrixfile</c> / <c>-datafile</c> / <c>-scorefile</c> / <c>-matrix</c> (Ehth.dat Ehth87.dat Esig.euk Esig.pro Matrices.proteinstructure SSSUB tp400_dna tp400_prot tp400_trans), read by the lenient
/// tokenizer of <c>ajMatrixNewFile</c> / <c>ajMatrixfNewFile</c>. The byte-for-byte equality with the installed programs (320 runs per program) is tested by <c>EmbossPrograms_Oracle_Tests</c>
/// (SequenceFormats.Tests, emboss_prog_*.datafiles_oracle); these tests lock values that can be checked by hand in the files.
/// </summary>
[TestFixture]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class EmbossDataMatrixFiles_Tests
{
    private static readonly IReadOnlyDictionary<string, string> NoFiles = new Dictionary<string, string>();

    private static readonly EmbossRunEnvironment Env = new(new DateTime(2002, 11, 15, 3, 26, 53, DateTimeKind.Utc));

    private static EmbossMatrix Int(string name) => EmbossMatrix.NewFile(name, NoFiles, _ => { }) ?? throw new InvalidOperationException(name);

    private static EmbossMatrixf Real(string name) => EmbossMatrixf.NewFile(name, NoFiles, _ => { }) ?? throw new InvalidOperationException(name);

    [Test]
    public void Sssub_IsAFourByFourMatrixOfTheSecondaryStructureStates()
    {
        // SSSUB: columns H E C *; the row H holds 2 -15 -4 -7, the row E -15 4 -4 -7, the row C -4 -4 2 -7, the row * -7 -7 -7 1
        var m = Int("SSSUB");
        Assert.Multiple(() =>
        {
            Assert.That(m.ColumnCount, Is.EqualTo(4));
            Assert.That(m.RowCount, Is.EqualTo(4));
            Assert.That(m.Codes, Is.EqualTo("HEC*"));
            Assert.That(m.Size, Is.EqualTo(5));
            Assert.That(m.Score(m.CodeK('H'), m.CodeK('H')), Is.EqualTo(2f));
            Assert.That(m.Score(m.CodeK('H'), m.CodeK('E')), Is.EqualTo(-15f));
            Assert.That(m.Score(m.CodeK('E'), m.CodeK('E')), Is.EqualTo(4f));
            Assert.That(m.Score(m.CodeK('C'), m.CodeK('*')), Is.EqualTo(-7f));
            Assert.That(m.Score(m.CodeK('*'), m.CodeK('*')), Is.EqualTo(1f));
            Assert.That(m.CodeK('h'), Is.EqualTo(m.CodeK('H')), "the conversion table holds both cases of the first character of a label");
            Assert.That(m.CodeK('A'), Is.EqualTo(0), "a character that is no label has code 0 (the padding row and column of zeros)");
            Assert.That(m.Score(0, m.CodeK('H')), Is.EqualTo(0f));
        });
    }

    [Test]
    public void Sssub_ReadAsRealMatrix_HoldsTheSameNumbers()
    {
        var f = Real("SSSUB");
        var m = Int("SSSUB");
        for (char r = 'A'; r <= 'Z'; r++)
            for (char c = 'A'; c <= 'Z'; c++)
                Assert.That(f.Score(f.CodeK(r), f.CodeK(c)), Is.EqualTo(m.Score(m.CodeK(r), m.CodeK(c))), $"{r}{c}");
    }

    [Test]
    public void EsigEuk_FirstLineOfTheDataIsTheLabelLine_FourColumnsAndTheLetterSIsTheLastOfThem()
    {
        // the first line after the comments is "Sample: 161 aligned sequences": four labels S 1 a s; S and s are both the code of the last (the later label overrides), A and a are the code 3.
        // The rows are placed by the position of their label in the file (the row labels are counted first: A is row 1, C row 2, D row 3 ...), the columns by the code of the label:
        // the line "A 16 13 14 15 20 ..." gives the integers 16 13 14 15 (the first four numbers after the label) to the row 1
        var m = Int("Esig.euk");
        Assert.Multiple(() =>
        {
            Assert.That(m.ColumnCount, Is.EqualTo(4));
            Assert.That(m.Codes, Is.EqualTo("S1as"));
            Assert.That(m.CodeK('S'), Is.EqualTo(4));
            Assert.That(m.CodeK('s'), Is.EqualTo(4));
            Assert.That(m.CodeK('A'), Is.EqualTo(3));
            Assert.That(m.CodeK('1'), Is.EqualTo(2));
            Assert.That(m.Score(1, 1), Is.EqualTo(16f));
            Assert.That(m.Score(1, 2), Is.EqualTo(13f));
            Assert.That(m.Score(1, 3), Is.EqualTo(14f));
            Assert.That(m.Score(1, 4), Is.EqualTo(15f));
            Assert.That(m.Score(2, 1), Is.EqualTo(3f), "the row C: 3 6 9 7");
            Assert.That(m.Score(m.CodeK('A'), m.CodeK('A')), Is.EqualTo(0f), "the code of A is 3: the row 3 is the row of D (0 0 0 0), the program looks the residues up the same way");
        });
    }

    [Test]
    public void TpFiles_HaveOneColumn_EveryLineAfterTheLabelLineIsARow()
    {
        // tp400_dna: the label line is " 0.250000" (one column labelled by the character 0); 820 lines "1 1 1.000000e+00" follow; tp400_prot and tp400_trans (label line "2.935000") have 9880 lines
        Assert.Multiple(() =>
        {
            foreach (var (name, rows, label) in new[] { ("tp400_dna", 820, "0"), ("tp400_prot", 9880, "2"), ("tp400_trans", 9880, "2") })
            {
                var m = Int(name);
                var f = Real(name);
                Assert.That((m.ColumnCount, m.RowCount, m.Codes), Is.EqualTo((1, rows, label)), name);
                Assert.That((f.ColumnCount, f.RowCount, f.Codes), Is.EqualTo((1, rows, label)), name);
            }
        });
    }

    [Test]
    public void EhthAndEsigFiles_ReadLikeEsigEuk_TheFirstDataLineIsTheLabelLine()
    {
        // "Sample: N aligned sequences" is the label line (four columns S N a s: the first character of the number), the 20 lines of the amino acids are the rows;
        // the line "A 2 1 3 14 ..." of Ehth.dat gives the row 1 the numbers 2 1 3 14
        foreach (var (name, codes) in new[] { ("Ehth.dat", "S9as"), ("Ehth87.dat", "S3as"), ("Esig.pro", "S3as"), ("Esig.euk", "S1as") })
        {
            var m = Int(name);
            Assert.Multiple(() =>
            {
                Assert.That((m.ColumnCount, m.RowCount, m.Codes), Is.EqualTo((4, 20, codes)), name);
                if (name == "Ehth.dat")
                    Assert.That(new[] { m.Score(1, 1), m.Score(1, 2), m.Score(1, 3), m.Score(1, 4) }, Is.EqualTo(new[] { 2f, 1f, 3f, 14f }));
            });
        }
    }

    [Test]
    public void MatricesProteinstructure_HasNoRows_TheLookupOfAResidueReadsPastTheArray()
    {
        // the file has four column labels and no row: the code of the letter S is 4, the program reads the row 4 of an array of one row (the padding row): a read past the array (valgrind: invalid read)
        var m = Int("Matrices.proteinstructure");
        Assert.Multiple(() =>
        {
            Assert.That(m.RowCount, Is.EqualTo(0));
            Assert.That(m.ColumnCount, Is.EqualTo(4));
            Assert.Throws<InvalidOperationException>(() => m.Score(m.CodeK('S'), m.CodeK('S')));
        });
    }

    [Test]
    public void Prettyplot_WithMatricesProteinstructureAndAProtein_IsRefusedLikeTheSegmentationFaultOfTheProgram()
    {
        var files = new Dictionary<string, string> { ["in.fa"] = ">a\nACDS\n>b\nACDS\n" };
        Assert.Throws<InvalidOperationException>(() => EmbossPairwiseProgramRunner.Run("prettyplot",
            ["-sequences", "in.fa", "-matrixfile", "Matrices.proteinstructure", "-graph", "none"], files, Env));
    }

    [Test]
    public void Cons_WithSssubAsDataFile_ScoresTheStatesWithTheMatrix()
    {
        // the results of the installed em_cons 6.6.0 on these alignments: HHH / HEH / HCH gives HnH (the column H E C has no consensus: n), with -plurality 1 HcH (C scores -4 against H and E -15, the
        // plurality 1 is reached by C alone); HEC / HEC / HEE with -plurality 3 gives HEX (the third column C C E does not reach the weight 3)
        string Cons(string alignment, params string[] more)
        {
            var r = EmbossPairwiseProgramRunner.Run("cons", ["-sequence", "in.fa", "-datafile", "SSSUB", "-outseq", "stdout", .. more], new Dictionary<string, string> { ["in.fa"] = alignment }, Env);
            Assert.That(r.ExitCode, Is.EqualTo(0), r.Stderr);
            return r.Stdout;
        }

        Assert.Multiple(() =>
        {
            Assert.That(Cons(">a\nHHH\n>b\nHEH\n>c\nHCH\n"), Is.EqualTo(">EMBOSS_001\nHnH\n"));
            Assert.That(Cons(">a\nHHH\n>b\nHEH\n>c\nHCH\n", "-plurality", "1"), Is.EqualTo(">EMBOSS_001\nHcH\n"));
            Assert.That(Cons(">a\nHEC\n>b\nHEC\n>c\nHEE\n", "-plurality", "3"), Is.EqualTo(">EMBOSS_001\nHEX\n"));
        });
    }
}
