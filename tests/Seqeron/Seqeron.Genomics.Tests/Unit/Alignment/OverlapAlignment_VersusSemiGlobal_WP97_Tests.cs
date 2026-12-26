// B09 WP97 F388 (answer to B10-to-B09-requests item 2): OverlapAlignment (ABySS alignOverlap / EMBOSS merger alignment step, B10) against the ends-free
// semi-global alignment of SequenceAligner (EndGaps.OverlapSuffix1Prefix2 / EndGaps.All). Decision: the two stay separate, because they are NOT the same
// model. Measured here on seeded random DNA (ABySS scoring 5 / -4, gap k = -12 - 4 (k - 1), i.e. SequenceAligner GapOpen -8, GapExtend -4):
//   1. OverlapAlignment demands a NON-EMPTY overlap, the first aligned column a residue/residue column (ABySS "pinned" corner, EMBOSS border start);
//      SequenceAligner's ends-free search space also contains the empty overlap (score 0) and an alignment that opens with a (penalised) gap column.
//      So SequenceAligner's optimum is never below OverlapAlignment's, and it is strictly above it whenever the best forced overlap scores <= 0
//      (493 of 4000 suffix/prefix pairs, 70 of 4000 all-ends-free pairs) or when a leading gap pays (1 pair).
//   2. Where the scores agree the alignments still differ in 1.5 % (52 of 3507, suffix/prefix) and 2.2 % (87 of 3930, all ends free) of the pairs: the tie rules are those of the oracles
//      (longest overlap wins, diagonal before gap, a gap consuming B before one consuming A = EMBOSS compass order) and not SequenceAligner's M > X > Y.
// A fold would need a "non-empty overlap" constraint, a different end-cell rule and a different traceback order inside the SequenceAligner core: a second
// algorithm behind flags, on the oracle-locked ABySS / merger results of B10. What the two share already is shared: EDNAFULL (EmbossSubstitutionMatrices uses
// OverlapAlignment.EdnaFullScore), the IUPAC masks (Chromosome Dnadiff) and the ASCII-only fold (SequenceCase).

using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class OverlapAlignment_VersusSemiGlobal_WP97_Tests
{
    private static readonly ScoringMatrix Abyss = new(Match: 5, Mismatch: -4, GapOpen: -8, GapExtend: -4);

    private sealed record Stats(int Total, int ScoreEqual, int ScoreBelow, int RowsDiffer);

    private static Stats Compare(OverlapAlignment.OverlapMode mode, EndGaps ends, int seed)
    {
        var rng = new Random(seed);
        string Rand(int n) => new([.. Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)])]);
        int total = 0, equal = 0, below = 0, rowsDiffer = 0;
        for (int t = 0; t < 4000; t++)
        {
            string a = Rand(rng.Next(1, 22)), b = Rand(rng.Next(1, 22));
            if (t % 2 == 0)
            {
                int k = rng.Next(1, Math.Min(a.Length, b.Length) + 1);
                b = a[^k..] + Rand(rng.Next(0, 8));
            }

            var o = OverlapAlignment.Align(a, b, mode, OverlapAlignment.Scoring.Abyss)!;
            var s = SequenceAligner.SemiGlobalAlignAffine(a, b, Abyss, ends);
            total++;
            if (s.Score < o.Score)
                below++;
            if (s.Score != o.Score)
                continue;
            equal++;
            int lead = Math.Max(0, s.StartPosition1) + Math.Max(0, s.StartPosition2);
            int trail = a.Length - 1 - s.EndPosition1 + (b.Length - 1 - s.EndPosition2);
            string x = s.AlignedSequence1.Substring(lead, s.AlignedSequence1.Length - lead - trail);
            string y = s.AlignedSequence2.Substring(lead, s.AlignedSequence2.Length - lead - trail);
            if (x != o.AlignedA || y != o.AlignedB)
                rowsDiffer++;
        }

        return new Stats(total, equal, below, rowsDiffer);
    }

    [Test]
    public void SuffixPrefix_SemiGlobalOptimumIsNeverBelow_AndAgreesWhereAnOverlapPays()
    {
        var st = Compare(OverlapAlignment.OverlapMode.SuffixPrefix, EndGaps.OverlapSuffix1Prefix2, 12345);

        Assert.Multiple(() =>
        {
            Assert.That(st.ScoreBelow, Is.EqualTo(0), "the ends-free search space contains the forced-overlap one");
            Assert.That(st.ScoreEqual, Is.EqualTo(3507), "measured 3507 / 4000 equal scores; the other 493 are forced overlaps scoring <= 0 (or one leading-gap alignment)");
            Assert.That(st.RowsDiffer, Is.EqualTo(52), "equal score, other tie: longest overlap / compass order of the oracles");
        });
    }

    [Test]
    public void AllEndsFree_SemiGlobalOptimumIsNeverBelow_AndAgreesWhereAnOverlapPays()
    {
        var st = Compare(OverlapAlignment.OverlapMode.AllEndsFree, EndGaps.All, 12345);

        Assert.Multiple(() =>
        {
            Assert.That(st.ScoreBelow, Is.EqualTo(0));
            Assert.That(st.ScoreEqual, Is.EqualTo(3930), "measured 3930 / 4000");
            Assert.That(st.RowsDiffer, Is.EqualTo(87));
        });
    }

    // The two structural differences, one witness each.
    [Test]
    public void Witnesses_ForcedOverlapAndLeadingGap()
    {
        // 'G' against 'C...': the only suffix/prefix overlap is the pair G/C (-4); the ends-free optimum is the empty overlap (0).
        var forced = OverlapAlignment.Align("G", "CATTTGAAGTATATTTG", OverlapAlignment.OverlapMode.SuffixPrefix, OverlapAlignment.Scoring.Abyss)!;
        var empty = SequenceAligner.SemiGlobalAlignAffine("G", "CATTTGAAGTATATTTG", Abyss, EndGaps.OverlapSuffix1Prefix2);

        // a leading gap column pays (score 10, first column T against '-'), ABySS pins the first column to a residue pair (score 2)
        string a = "GCCAAACGTCCAGTCAG", b = "TGCGAAACCTCGGCTAAC";
        var pinned = OverlapAlignment.Align(a, b, OverlapAlignment.OverlapMode.SuffixPrefix, OverlapAlignment.Scoring.Abyss)!;
        var leadingGap = SequenceAligner.SemiGlobalAlignAffine(a, b, Abyss, EndGaps.OverlapSuffix1Prefix2);

        Assert.Multiple(() =>
        {
            Assert.That(forced.Score, Is.EqualTo(-4));
            Assert.That(forced.Columns, Is.EqualTo(1));
            Assert.That(empty.Score, Is.EqualTo(0));
            Assert.That(pinned.Score, Is.EqualTo(2));
            Assert.That(pinned.AlignedA, Is.EqualTo("TCAG"));
            Assert.That(leadingGap.Score, Is.EqualTo(10));
            Assert.That(leadingGap.AlignedSequence1, Does.StartWith("-"));
        });
    }
}
