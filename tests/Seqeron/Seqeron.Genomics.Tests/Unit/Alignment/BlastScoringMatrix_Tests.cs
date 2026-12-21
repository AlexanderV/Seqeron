using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// B09 WP114c (F496, R15-14b): the eight matrices of <c>blastp</c> (BLOSUM45 / 50 / 62 / 80 / 90, PAM30 / 70 / 250) as the installed BLAST+ 2.12.0 scores them
/// (27 x 27 table in the order ARNDCQEGHILKMFPSTWYVBZX*UOJ measured by <c>blastp -ungapped -comp_based_stats 0</c> with every residue pair; the NCBI BLOSUM62 differs from the
/// textbook table in its B, Z and X rows), the matrix-dependent default word threshold / two-hit window, and the erfc of the Spouge E-value.
/// The scores are also pinned end to end by the matrix oracle corpus (<see cref="AlignmentSignificance_BlastpOptions_Tests"/>).
/// </summary>
[TestFixture]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class BlastScoringMatrix_Tests
{
    private const string Letters = "ARNDCQEGHILKMFPSTWYVBZX*UOJ";

    [Test]
    public void Names_AreTheEightMatrices_AndBlosum62IsTheDefault()
    {
        Assert.That(BlastScoringMatrix.Names, Is.EqualTo(new[] { "BLOSUM45", "BLOSUM50", "BLOSUM62", "BLOSUM80", "BLOSUM90", "PAM30", "PAM70", "PAM250" }));
        Assert.That(BlastScoringMatrix.DefaultName, Is.EqualTo("BLOSUM62"));
        Assert.That(BlastScoringMatrix.Get(null).Name, Is.EqualTo("BLOSUM62"));
        Assert.That(BlastScoringMatrix.Get("pam30").Name, Is.EqualTo("PAM30"));
        Assert.Throws<ArgumentException>(() => BlastScoringMatrix.Get("PAM120"));
    }

    [TestCase("BLOSUM45", 14, 60)]
    [TestCase("BLOSUM50", 11, 40)]
    [TestCase("BLOSUM62", 11, 40)]
    [TestCase("BLOSUM80", 12, 25)]
    [TestCase("BLOSUM90", 11, 40)]
    [TestCase("PAM30", 16, 15)]
    [TestCase("PAM70", 14, 20)]
    [TestCase("PAM250", 11, 40)]
    public void DefaultThresholdAndWindow_AreThoseOfTheProgram(string name, int threshold, int window)
    {
        var m = BlastScoringMatrix.Get(name);
        Assert.That((m.SuggestedThreshold, m.SuggestedWindow), Is.EqualTo((threshold, window)));
    }

    [TestCase("BLOSUM62", 4, 11, 4, 4, -1, 1, 9, 9, -1, -1, 3, 3, 2, -1)]
    [TestCase("BLOSUM45", 5, 15, 5, 5, -1, 1, 12, 12, -1, -1, 4, 4, 2, -2)]
    [TestCase("BLOSUM50", 5, 15, 6, 5, -1, 1, 13, 13, -1, -1, 4, 4, 2, -2)]
    [TestCase("BLOSUM80", 5, 11, 5, 5, -1, 1, 9, 9, -1, -1, 3, 3, 2, -2)]
    [TestCase("BLOSUM90", 5, 11, 5, 5, -1, 1, 9, 9, -1, -1, 4, 3, 1, -2)]
    [TestCase("PAM30", 6, 13, 6, 6, -1, 1, 10, 10, -1, -1, 6, 5, 0, -7)]
    [TestCase("PAM70", 5, 13, 5, 5, -1, 1, 9, 9, -1, -1, 5, 4, 1, -4)]
    [TestCase("PAM250", 2, 17, 3, 3, -1, 1, 12, 12, -1, -1, 5, 3, 2, -2)]
    public void MeasuredCells_AreThoseOfTheInstalledBlastp(string name, int aa, int ww, int bb, int zz, int xx, int stop, int uu, int uc, int oo, int ox, int jj, int ji, int jv, int ar)
    {
        var m = BlastScoringMatrix.Get(name);
        int S(char a, char b) => m.ExtendedScores[Letters.IndexOf(a, StringComparison.Ordinal), Letters.IndexOf(b, StringComparison.Ordinal)];
        Assert.That(new[] { S('A', 'A'), S('W', 'W'), S('B', 'B'), S('Z', 'Z'), S('X', 'X'), S('*', '*'), S('U', 'U'), S('U', 'C'), S('O', 'O'), S('O', 'X'), S('J', 'J'), S('J', 'I'), S('J', 'V'), S('A', 'R') },
            Is.EqualTo(new[] { aa, ww, bb, zz, xx, stop, uu, uc, oo, ox, jj, ji, jv, ar }));
        Assert.That(m.Score('A', 'a'), Is.EqualTo(aa), "case-insensitive");
        Assert.That(m.Score('?', '?'), Is.EqualTo(xx), "unknown letters are X");
    }

    [Test]
    public void EveryMatrix_IsSymmetric_AndTheSelectedCornerIsTheMatrixOfTheFirst24Letters()
    {
        foreach (string name in BlastScoringMatrix.Names)
        {
            var m = BlastScoringMatrix.Get(name);
            Assert.That(m.ExtendedScores.GetLength(0), Is.EqualTo(27));
            for (int i = 0; i < 27; i++)
                for (int j = 0; j < 27; j++)
                {
                    Assert.That(m.ExtendedScores[i, j], Is.EqualTo(m.ExtendedScores[j, i]), $"{name} {Letters[i]}{Letters[j]}");
                    if (i < 24 && j < 24)
                        Assert.That(m.Score(Letters[i], Letters[j]), Is.EqualTo(m.ExtendedScores[i, j]), $"{name} {Letters[i]}{Letters[j]}");
                }
        }
    }

    [Test]
    public void NcbiBlosum62_DiffersFromTheTextbookTable_InBZXRows()
    {
        var m = BlastScoringMatrix.Get("BLOSUM62");
        // the textbook table has B:N 3, Z:Q 3 and B:Z 1; the matrix file of the program has 4, 4 and 0; X scores -1 against every residue, * scores -4 against the residues
        Assert.That((m.Score('B', 'D'), m.Score('B', 'N'), m.Score('Z', 'E'), m.Score('Z', 'Q'), m.Score('B', 'Z')), Is.EqualTo((4, 4, 4, 4, 0)));
        Assert.That(Enumerable.Range(0, 20).All(i => m.ExtendedScores[22, i] == -1), Is.True, "X row");
        Assert.That(m.Score('*', 'A'), Is.EqualTo(-4));
        Assert.That(m.Score('X', '*'), Is.EqualTo(-4));
    }

    [Test]
    public void FrequencyTables_AreProbabilityDistributions()
    {
        foreach (string name in BlastScoringMatrix.Names)
        {
            var m = BlastScoringMatrix.Get(name);
            Assert.That(m.Background.Sum(), Is.EqualTo(1.0).Within(2e-3), name + " background");
            Assert.That(m.JointProbabilities.Sum(), Is.EqualTo(1.0).Within(2e-3), name + " joint");
            Assert.That(m.FrequencyRatios, Is.All.GreaterThanOrEqualTo(0.0));
        }
    }

    [Test]
    public void BlastErfC_EqualsTheLibraryApproximation_AndDeviatesFromErfcOnlyBelowOnePointFive()
    {
        // values of BLAST+ 2.12's ErfC (a Boost-family rational approximation whose range [0.5, 1.5) has a degree-5 denominator)
        (double z, double expected)[] values =
        [
            (0.1, 0.8875370839817152), (0.49, 0.48833173881147696), (0.5, 0.4795001221869534), (0.75, 0.28884436633616256), (1.0, 0.1572992072281885),
            (1.25, 0.07709987330487111), (1.4, 0.04771488308586115), (1.49, 0.0351021387207834), (1.5, 0.03389485352468927), (2.0, 0.004677734981047265),
            (3.5, 7.430983723414126e-07), (4.5, 1.9661604415428876e-10), (6.0, 2.1519736712498916e-17),
        ];
        foreach (var (z, expected) in values)
            Assert.That(BlastErfC.ErfC(z), Is.EqualTo(expected).Within(Math.Abs(expected) * 1e-14), $"z={z}");
        Assert.That(BlastErfC.ErfC(1.25), Is.GreaterThan(0.07709987174354177 * (1 + 1.9e-8)), "above the true erfc(1.25) = 0.07709987174354177");
        Assert.That(BlastErfC.ErfC(-1.0), Is.EqualTo(2.0 - BlastErfC.ErfC(1.0)).Within(1e-15));
    }
}
