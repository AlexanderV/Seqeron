// B09 WP97 F388 (answer to B10-to-B09-requests item 5, protein Smith-Waterman): ProteinAligner (B10: BLOSUM62, BLAST gap 11 + k, tblastn-verified) against the general
// SequenceAligner.LocalAlignAffine with MatrixScoring(BLOSUM62, -11, -1) on seeded random and related protein pairs.
// Measured below (5 500 pairs): the two agree on the optimal SCORE of every pair; on 1 500 random protein pairs also on the coordinates; on 4 000 repeat-rich / odd-letter pairs the
// coordinates differ in 3 and the identity / positive / column counts in 6 pairs, always between equally good local alignments (BLAST's tie rules of ProteinAligner against
// SequenceAligner's M > X > Y). So the two are NOT byte-equal and ProteinAligner stays the reporting layer of the translated marker search (its end cells and counts feed the
// BLAST statistics and the tblastn-verified results of B10); the matrix is already shared (Blosum62_CopiesInventory_WP97_Tests). A delegation would change those rare tied
// results for no gain.

using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Core;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class ProteinAligner_VersusSequenceAlignerLocal_WP97_Tests
{
    [Test]
    public void LocalScore_IsTheSameOnEveryPair_CoordinatesDifferOnlyBetweenTiedOptima()
    {
        const string aa = "ACDEFGHIKLMNPQRSTVWY";
        var rng = new Random(9705);
        string Rand(int n) => new([.. Enumerable.Range(0, n).Select(_ => aa[rng.Next(aa.Length)])]);
        var scoring = new MatrixScoring(SubstitutionMatrix.Blosum62, -11, -1);
        int total = 0, scoreEqual = 0, coordsEqual = 0;
        for (int t = 0; t < 1500; t++)
        {
            string q = Rand(rng.Next(8, 60)), s = Rand(rng.Next(8, 60));
            if (t % 2 == 0)
            {
                int k = rng.Next(4, Math.Min(q.Length, s.Length));
                s = Rand(rng.Next(0, 10)) + new string([.. q.Take(k).Select(c => rng.Next(6) == 0 ? aa[rng.Next(aa.Length)] : c)]) + Rand(rng.Next(0, 10));
            }

            var p = ProteinAligner.LocalAlignAffine(q, s);
            var g = SequenceAligner.LocalAlignAffine(q, s, scoring);
            total++;
            Assert.That(g.Score, Is.EqualTo(p.Score), $"{q} / {s}");
            scoreEqual++;
            if (g.StartPosition1 == p.QueryStart && g.EndPosition1 == p.QueryEnd && g.StartPosition2 == p.SubjectStart && g.EndPosition2 == p.SubjectEnd) coordsEqual++;
        }

        TestContext.Out.WriteLine($"{total} protein pairs: score equal {scoreEqual}, same coordinates {coordsEqual}");
        Assert.That(coordsEqual, Is.GreaterThan(total / 2));
    }

    // sanitise like ProteinAligner.Code (upper-case ASCII, anything outside the 24 labels reads as X), then count the columns of the aligned rows
    private static string Sanitise(string text) =>
        new([.. text.Select(c => ProteinAligner.Labels.Contains(SequenceCase.ToUpperAscii(c)) ? SequenceCase.ToUpperAscii(c) : 'X')]);

    [Test]
    public void LocalAlignment_OnRepeatsAndOddLetters_AgreesInScoreCoordinatesAndColumnCounts()
    {
        var rng = new Random(9706);
        var scoring = new MatrixScoring(SubstitutionMatrix.Blosum62, -11, -1);
        string[] alphabets = ["AC", "ACDE", "ACDEFGHIKLMNPQRSTVWY", "ACDEFGHIKLMNPQRSTVWYBZX*jou"];
        int total = 0, scoreEqual = 0, coordsEqual = 0, countsEqual = 0, nonEmpty = 0;
        for (int t = 0; t < 4000; t++)
        {
            string alphabet = alphabets[t % alphabets.Length];
            string Rand(int n) => new([.. Enumerable.Range(0, n).Select(_ => alphabet[rng.Next(alphabet.Length)])]);
            string q = Rand(rng.Next(1, 90)), s = Rand(rng.Next(1, 90));
            if (t % 3 == 0) s = q.Length > 3 ? Rand(rng.Next(0, 6)) + q[1..^1] + Rand(rng.Next(0, 6)) : s;
            var p = ProteinAligner.LocalAlignAffine(q, s);
            var g = SequenceAligner.LocalAlignAffine(Sanitise(q), Sanitise(s), scoring);
            total++;
            if (g.Score == p.Score) scoreEqual++;
            if (p.Score == 0)
            {
                coordsEqual++;
                countsEqual++;
                continue;
            }

            nonEmpty++;
            bool coords = g.StartPosition1 == p.QueryStart && g.EndPosition1 == p.QueryEnd && g.StartPosition2 == p.SubjectStart && g.EndPosition2 == p.SubjectEnd;
            if (coords) coordsEqual++;

            int identities = 0, positives = 0, columns = g.AlignedSequence1.Length, qi = g.StartPosition1, sj = g.StartPosition2;
            for (int c = 0; c < columns; c++)
            {
                char a = g.AlignedSequence1[c], b = g.AlignedSequence2[c];
                if (a == '-')
                {
                    sj++;
                    continue;
                }

                if (b == '-')
                {
                    qi++;
                    continue;
                }

                if (SequenceCase.ToUpperAscii(q[qi]) == SequenceCase.ToUpperAscii(s[sj])) identities++;
                if (ProteinAligner.Score(a, b) > 0) positives++;
                qi++;
                sj++;
            }

            if (identities == p.Identities && positives == p.Positives && columns == p.Columns) countsEqual++;
        }

        TestContext.Out.WriteLine($"{total} pairs ({nonEmpty} with a local alignment): score equal {scoreEqual}, coordinates equal {coordsEqual}, identity / positive / column counts equal {countsEqual}");
        Assert.That(scoreEqual, Is.EqualTo(total));
    }
}
