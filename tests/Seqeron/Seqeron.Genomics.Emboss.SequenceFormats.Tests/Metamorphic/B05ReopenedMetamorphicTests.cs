// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
// (B05 test of master, moved here by the B09 merge of origin/master: EMBOSS cons now lives in EmbossConsensus of this assembly.)
using Seqeron.Genomics.Tests.Unit.Analysis;

namespace Seqeron.Genomics.Tests.Metamorphic;

/// <summary>
/// Heavy-tier metamorphic / differential relations for the B05 reopened pass (B05.md B05-R1, B05-R2, B05-R3):
/// EMBOSS <c>cons</c> now reads its EDNAFULL / EBLOSUM62 cells from the shared tables
/// (<see cref="OverlapAlignment.EdnaFullMatrixScore"/>, <see cref="ProteinAligner.Score"/>).
/// <list type="bullet">
/// <item>CONS-LITERAL  for random unit-weight alignments over the EMBOSS labels (and gaps), every column of
/// <see cref="EmbossConsensus.GenerateEmbossConsensus(IEnumerable{string}, ConsensusResidueType, float?, int, float?, IReadOnlyList{float}?)"/>
/// equals the <c>embConsCalc</c> rule evaluated on the LITERAL EMBOSS 6.6.0 data files (the rows copied into
/// <see cref="MotifFinder_EdnaFullDedup_Tests"/> / <see cref="MotifFinder_EBlosum62Dedup_Tests"/>): score_i =
/// Σ_{j≠i} M(r_i, r_j), first maximum (a gap incumbent displaced on ties), positive matches vs plurality /
/// setcase — so the shared lookups equal the literal cells on every cell the consensus reads.</item>
/// <item>CONS-PERMUTE  permuting rows leaves every column whose maximum-score rows all carry one residue unchanged
/// (EMBOSS breaks score ties by row order, so only such columns are order-free).</item>
/// <item>CONS-CASE     ASCII lower-casing the rows leaves the consensus unchanged; a non-ASCII look-alike
/// (U+017F, U+212A) is rejected, never read as S / K.</item>
/// </list>
/// Fixed seeds.
/// </summary>
[TestFixture]
[Category("Metamorphic")]
[Category("Matching")]
public class B05ReopenedMetamorphicTests
{
    private const int Seed = 20261223;

    private static char Oracle(IReadOnlyList<char> column, string labels, int[][] literal, char nocon, float plurality, float setcase)
    {
        int n = column.Count;
        int Code(char c) => labels.IndexOf(c); // -1 for gap
        var score = new int[n];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                if (i != j && Code(column[i]) >= 0 && Code(column[j]) >= 0)
                    score[i] += literal[Code(column[i])][Code(column[j])];
        int high = 0;
        for (int i = 1; i < n; i++)
            if (score[i] > score[high] || (score[i] == score[high] && column[high] == '-'))
                high = i;
        int hc = Code(column[high]);
        int matching = hc < 0 ? 0 : column.Count(r => Code(r) >= 0 && literal[hc][Code(r)] > 0);
        char res = nocon;
        if (matching >= plurality)
            res = column[high];
        if (matching <= setcase)
            res = SequenceCase.ToLowerAscii(res);
        return res;
    }

    private static (string Labels, int[][] Literal, ConsensusResidueType Type, char Nocon)[] Tables() => new[]
    {
        (MotifFinder_EdnaFullDedup_Tests.EmbossLabels, MotifFinder_EdnaFullDedup_Tests.EmbossEdnaFull, ConsensusResidueType.Nucleotide, 'N'),
        (MotifFinder_EBlosum62Dedup_Tests.EmbossLabels, MotifFinder_EBlosum62Dedup_Tests.EmbossEBlosum62, ConsensusResidueType.Protein, 'X'),
    };

    private static List<string> RandomRows(Random rng, string labels, int nseqs, int len)
    {
        // Bias toward a few residues per column so positive-match runs occur.
        var rows = Enumerable.Range(0, nseqs).Select(_ => new char[len]).ToList();
        for (int k = 0; k < len; k++)
        {
            string pool = new(Enumerable.Range(0, rng.Next(1, 4)).Select(_ => labels[rng.Next(labels.Length)]).ToArray());
            for (int s = 0; s < nseqs; s++)
                rows[s][k] = rng.Next(12) == 0 ? '-' : rng.Next(5) == 0 ? labels[rng.Next(labels.Length)] : pool[rng.Next(pool.Length)];
        }
        return rows.Select(r => new string(r)).ToList();
    }

    [Test]
    public void EmbossConsensus_EqualsEmbConsCalcOnLiteralEmbossTables()
    {
        var rng = new Random(Seed);
        int columns = 0;
        foreach (var (labels, literal, type, nocon) in Tables())
        {
            for (int trial = 0; trial < 400; trial++)
            {
                int nseqs = rng.Next(2, 9), len = rng.Next(1, 30);
                var rows = RandomRows(rng, labels, nseqs, len);
                float plurality = rng.Next(4) == 0 ? nseqs / 2f : rng.Next(-1, nseqs + 2);
                float setcase = rng.Next(3) switch { 0 => nseqs / 2f, 1 => -1f, _ => rng.Next(0, nseqs + 1) };
                string actual = EmbossConsensus.GenerateEmbossConsensus(rows, type, plurality, 0, setcase);
                var expected = new string(Enumerable.Range(0, len)
                    .Select(k => Oracle(rows.Select(r => r[k]).ToList(), labels, literal, nocon, plurality, setcase)).ToArray());
                Assert.That(actual, Is.EqualTo(expected), $"{type} trial {trial}: {string.Join("|", rows)} p={plurality} s={setcase}");
                columns += len;
            }
        }
        Assert.That(columns, Is.GreaterThan(10000));
    }

    [Test]
    public void EmbossConsensus_TwoRowColumns_EveryLabelPair_FollowLiteralCell()
    {
        // Two rows a, b: both score M(a, b); row 0 wins; positive matches = [M(a,a) > 0] + [M(a,b) > 0].
        foreach (var (labels, literal, type, nocon) in Tables())
            for (int i = 0; i < labels.Length; i++)
                for (int j = 0; j < labels.Length; j++)
                {
                    char a = labels[i], b = labels[j];
                    int pm = (literal[i][i] > 0 ? 1 : 0) + (literal[i][j] > 0 ? 1 : 0);
                    if (i == j) pm = literal[i][i] > 0 ? 2 : 0;
                    foreach (int p in new[] { 1, 2 })
                    {
                        string got = EmbossConsensus.GenerateEmbossConsensus(new[] { a.ToString(), b.ToString() }, type, p, 0, -1f);
                        Assert.That(got, Is.EqualTo((pm >= p ? a : nocon).ToString()), $"{type} {a}{b} p={p}");
                    }
                }
    }

    [Test]
    public void EmbossConsensus_RowPermutation_PreservesColumnsWithUniqueMaximumResidue()
    {
        var rng = new Random(Seed + 1);
        int checkedColumns = 0;
        foreach (var (labels, literal, type, _) in Tables())
        {
            for (int trial = 0; trial < 300; trial++)
            {
                int nseqs = rng.Next(2, 9), len = rng.Next(1, 25);
                var rows = RandomRows(rng, labels, nseqs, len);
                var perm = rows.OrderBy(_ => rng.Next()).ToList();
                string a = EmbossConsensus.GenerateEmbossConsensus(rows, type);
                string b = EmbossConsensus.GenerateEmbossConsensus(perm, type);
                for (int k = 0; k < len; k++)
                {
                    var col = rows.Select(r => r[k]).ToList();
                    var scores = col.Select((c, i) => !labels.Contains(c) ? 0 : col.Where((d, j) => j != i && labels.Contains(d))
                        .Sum(d => literal[labels.IndexOf(c)][labels.IndexOf(d)])).ToList();
                    int max = scores.Max();
                    // A gap incumbent is displaced by any later tied row, and a residue incumbent is never displaced,
                    // so the first maximum is order-free when the maximum rows carry at most one residue (gaps aside).
                    var top = col.Where((c, i) => scores[i] == max && c != '-').Distinct().ToList();
                    if (top.Count <= 1)
                    {
                        Assert.That(b[k], Is.EqualTo(a[k]), $"{type} col {k}: {string.Join("|", rows)}");
                        checkedColumns++;
                    }
                }
            }
        }
        Assert.That(checkedColumns, Is.GreaterThan(1000));
    }

    [Test]
    public void EmbossConsensus_AsciiLowerCase_Invariant_NonAsciiLookalikeRejected()
    {
        var rng = new Random(Seed + 2);
        foreach (var (labels, _, type, _) in Tables())
        {
            for (int trial = 0; trial < 200; trial++)
            {
                var rows = RandomRows(rng, labels, rng.Next(2, 7), rng.Next(1, 20));
                var lower = rows.Select(SequenceCase.ToLowerAscii).ToList();
                Assert.That(EmbossConsensus.GenerateEmbossConsensus(lower, type), Is.EqualTo(EmbossConsensus.GenerateEmbossConsensus(rows, type)));

                // Replace one residue by U+017F (invariant upper = 'S') or U+212A (invariant lower = 'k').
                var bad = rows.ToList();
                int s = rng.Next(bad.Count), k = rng.Next(bad[s].Length);
                char look = rng.Next(2) == 0 ? '\u017F' : '\u212A';
                bad[s] = bad[s].Remove(k, 1).Insert(k, look.ToString());
                Assert.Throws<ArgumentException>(() => EmbossConsensus.GenerateEmbossConsensus(bad, type));
            }
        }
    }
}
