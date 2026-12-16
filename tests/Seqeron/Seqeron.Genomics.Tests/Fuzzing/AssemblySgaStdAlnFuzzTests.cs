using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>Fuzz tests for the SGA aln_stdaln port (ASSEMBLY-STRINGGRAPH-001 R10, F816): never throws on non-empty sequences of any characters, consumes both sequences, its score is the
/// score of the alignment it prints (match +1, mismatch -3, N -2, gap run -(5 + 2 k)) and it is symmetric in score when the sequences are swapped.</summary>
[TestFixture]
public class AssemblySgaStdAlnFuzzTests
{
    private static int Score(string a, string b)
    {
        int score = 0;
        bool gapA = false, gapB = false;
        for (int i = 0; i < a.Length; i++)
        {
            if (a[i] == '-') { score -= gapA ? 2 : 7; gapA = true; gapB = false; continue; }
            if (b[i] == '-') { score -= gapB ? 2 : 7; gapB = true; gapA = false; continue; }
            gapA = gapB = false;
            bool n = !"ACGTacgt".Contains(a[i]) || !"ACGTacgt".Contains(b[i]);
            score += n ? -2 : char.ToUpperInvariant(a[i]) == char.ToUpperInvariant(b[i]) ? 1 : -3;
        }

        return score;
    }

    [Test]
    public void RandomPairs_ConsumeBothSequencesAndScoreTheirOwnAlignment()
    {
        var rng = new Random(20261215);
        for (int it = 0; it < 400; it++)
        {
            string alphabet = rng.Next(4) == 0 ? "ACGTNacgtn" : "ACGT";
            string s1 = new(Enumerable.Range(0, rng.Next(1, 160)).Select(_ => alphabet[rng.Next(alphabet.Length)]).ToArray());
            string s2 = rng.Next(3) == 0
                ? new string(Enumerable.Range(0, rng.Next(1, 220)).Select(_ => alphabet[rng.Next(alphabet.Length)]).ToArray())
                : Mutate(rng, s1, alphabet);
            if (s2.Length == 0) s2 = "A";
            SgaStdAlnResult a = null!, b = null!;
            Assert.DoesNotThrow(() => a = SequenceAssembler.SgaStdAlnGlobal(s1, s2), $"it {it}");
            Assert.That(a.AlignedFirst.Replace("-", ""), Is.EqualTo(s1), $"it {it}");
            Assert.That(a.AlignedSecond.Replace("-", ""), Is.EqualTo(s2), $"it {it}");
            Assert.That(a.AlignedFirst.Length, Is.EqualTo(a.Columns));
            Assert.That(a.AlignedFirst.Zip(a.AlignedSecond).Any(p => p.First == '-' && p.Second == '-'), Is.False, "no all-gap column");
            Assert.That(Score(a.AlignedFirst, a.AlignedSecond), Is.EqualTo(a.Score), $"it {it}: the printed alignment scores {a.Score}");
            Assert.That(a.MaxGapLength, Is.EqualTo(a.GapLength));
            b = SequenceAssembler.SgaStdAlnGlobal(s2, s1);
            Assert.That(b.Score, Is.EqualTo(a.Score), $"it {it}: swapping the sequences keeps the optimum score");
        }
    }

    private static string Mutate(Random rng, string s, string alphabet)
    {
        var sb = new System.Text.StringBuilder(s);
        for (int m = rng.Next(0, 8); m > 0 && sb.Length > 0; m--)
        {
            int p = rng.Next(sb.Length);
            switch (rng.Next(3))
            {
                case 0: sb[p] = alphabet[rng.Next(alphabet.Length)]; break;
                case 1: sb.Remove(p, Math.Min(sb.Length - p, rng.Next(1, 6))); break;
                default: sb.Insert(p, new string(Enumerable.Range(0, rng.Next(1, 6)).Select(_ => alphabet[rng.Next(alphabet.Length)]).ToArray())); break;
            }
        }

        return sb.ToString();
    }
}
