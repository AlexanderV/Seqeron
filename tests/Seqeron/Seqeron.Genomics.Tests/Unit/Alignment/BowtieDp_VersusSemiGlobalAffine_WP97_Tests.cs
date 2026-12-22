// B09 WP97 F388 (answer to B10-to-B09-requests item 4): should SequenceAligner.SemiGlobalAlignAffine gain Bowtie 2's quality-aware mismatch penalty and gap barrier (--gbar)?
// Decision: NO - the engine stays in SequenceAssembler.GappedPlacement (AlignRead), because (measured below):
//   1. (1500 seeded reads: 1176 equal, 324 semi-global above Bowtie, all 324 with a gap in the barrier zone; 1127 optima without a barrier gap, all equal.) The scoring model is the same: Bowtie 2 end-to-end (match 0, mismatch 6 at Phred 40, rdg = rfg = 5 + 3 n, no N) equals SemiGlobalAlignAffine(Fitting) with
//      Match 0 / Mismatch -6 / GapOpen -5 / GapExtend -3 EXCEPT through the barrier: whenever the semi-global optimum has no gap inside the barrier zone the scores are equal,
//      and the semi-global score is never below the Bowtie score. So the only DP difference is the barrier (and the per-read-base mismatch penalty), both row-wise masks of the read.
//   2. The quality penalty is a per-READ-POSITION vector; ScoringMatrix / MatrixScoring score residue pairs only. A fold needs a new scoring type threaded through the 20+ public
//      entry points of the semi-global family (Banded, LinearSpace, CoOptimal, Cancellable, GapScoreProfile, protein / DNA overloads) for one consumer.
//   3. What Bowtie 2 oracle-locks is not the score but the traceback (diagonal / H-up / F-up / H-left / E-left order, random reseeded candidate order, core-diagonal rule, second best
//      by cell exclusion, local mode): none of it is shareable with SequenceAligner's M > X > Y traceback, so a fold would share only the ~30-line fill loop.
//   4. No oracle exists for a "SemiGlobalAlignAffine with quality / barrier" - the source is Bowtie 2 itself, which AlignRead reproduces (validated against bowtie2 in B10).

// WP112h2: since B10 R21b (F1520) AlignRead searches with the Bowtie 2 heuristic by default (it may return no alignment where the exhaustive DP finds one); these tests compare the exhaustive DP
// with SemiGlobalAlignAffine, so they select ReadPlacementOptions.ExhaustiveSearch = true (the model they were written for; no assertion changed).

using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class BowtieDp_VersusSemiGlobalAffine_WP97_Tests
{
    private static readonly ScoringMatrix BowtieLike = new(Match: 0, Mismatch: -6, GapOpen: -5, GapExtend: -3);

    // a gap column of the semi-global alignment (row 1 = read, row 2 = reference window) that Bowtie 2's --gbar 4 forbids
    private static bool HasBarrierGap(AlignmentResult a, int readLength, int gbar)
    {
        int consumed = 0; // read bases consumed before the column
        for (int c = 0; c < a.AlignedSequence1.Length; c++)
        {
            bool readGap = a.AlignedSequence1[c] == '-';      // D: reference base the read lacks, after `consumed` read bases
            bool refGap = a.AlignedSequence2[c] == '-';       // I: read base without reference, read index = consumed
            // leading / trailing '-' of the read row are the free reference overhang of Fitting, not gaps
            bool overhang = readGap && (consumed == 0 || a.AlignedSequence1[c..].All(x => x == '-'));
            if (readGap && !overhang && !(consumed - 1 >= gbar && consumed - 1 <= readLength - 1 - gbar)) return true;
            if (refGap && !(consumed >= gbar && consumed <= readLength - 1 - gbar)) return true;
            if (!readGap) consumed++;
        }

        return false;
    }

    [Test]
    public void BowtieEndToEnd_EqualsSemiGlobalFitting_WhenNoGapInBarrierZone_AndNeverAbove()
    {
        var rng = new Random(9704);
        string Rand(int n) => new([.. Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)])]);
        var options = new SequenceAssembler.ReadPlacementOptions { ScoreMin = new SequenceAssembler.BowtieFunction('C', -100000, 0), ExhaustiveSearch = true };
        int total = 0, equal = 0, semiGlobalHigher = 0, higherWithBarrierGap = 0, withoutBarrierGap = 0;
        for (int t = 0; t < 1500; t++)
        {
            string reference = Rand(rng.Next(34, 50));
            int len = rng.Next(14, 26), at = rng.Next(0, reference.Length - len + 1);
            var read = new System.Text.StringBuilder(reference.Substring(at, len));
            for (int e = rng.Next(0, 5); e > 0; e--)
            {
                int p = rng.Next(0, read.Length);
                switch (rng.Next(3))
                {
                    case 0: read[p] = "ACGT"[rng.Next(4)]; break;
                    case 1: read.Insert(p, "ACGT"[rng.Next(4)]); break;
                    default:
                        if (read.Length > 12)
                        {
                            read.Remove(p, 1);
                        }

                        break;
                }
            }

            string r = read.ToString();
            var bowtie = SequenceAssembler.AlignRead(reference, r, options, includeReverseComplement: false, quality: new string('I', r.Length));
            Assert.That(bowtie, Is.Not.Null);
            var sg = SequenceAligner.SemiGlobalAlignAffine(r, reference, BowtieLike, EndGaps.Fitting);
            total++;
            Assert.That(sg.Score, Is.GreaterThanOrEqualTo(bowtie!.Value.Score), $"{r} / {reference}");
            bool barrier = HasBarrierGap(sg, r.Length, gbar: 4);
            if (!barrier)
            {
                withoutBarrierGap++;
                Assert.That(sg.Score, Is.EqualTo(bowtie.Value.Score), $"{r} / {reference}");
            }

            if (sg.Score == bowtie.Value.Score) equal++;
            else
            {
                semiGlobalHigher++;
                if (barrier) higherWithBarrierGap++;
            }
        }

        TestContext.Out.WriteLine($"{total} reads: equal {equal}, semi-global above Bowtie {semiGlobalHigher} (all with a barrier-zone gap: {higherWithBarrierGap}); optimum without barrier gap {withoutBarrierGap}");
        Assert.That(higherWithBarrierGap, Is.EqualTo(semiGlobalHigher));
        Assert.That(equal, Is.GreaterThan(total / 2));
        Assert.That(semiGlobalHigher, Is.GreaterThan(0), "the barrier is a real constraint: the test data must hit it");
    }

    [Test]
    public void BowtieMismatchPenalty_DependsOnTheReadBaseQuality_SemiGlobalMatrixCannotExpressIt()
    {
        const string reference = "GATTACAGGCTAACGTTCAGGATCCATGCA";
        string read = "GATTACAGGCTTACGTTCAGGATCC"; // one substitution (A -> T at read index 11)
        var options = SequenceAssembler.ReadPlacementOptions.EndToEnd with { ExhaustiveSearch = true };
        var highQuality = SequenceAssembler.AlignRead(reference, read, options, false, quality: new string('I', read.Length));
        var lowQuality = SequenceAssembler.AlignRead(reference, read, options, false, quality: string.Concat(new string('I', 11), "#", new string('I', read.Length - 12)));
        Assert.That(highQuality!.Value.Score, Is.EqualTo(-6));
        Assert.That(lowQuality!.Value.Score, Is.EqualTo(-2)); // Phred 2: MN + floor((MX - MN) * 2 / 40) = 2
        // the same read against the same reference through the semi-global DP has one score (the matrix pair does not see the position)
        Assert.That(SequenceAligner.SemiGlobalAlignAffine(read, reference, BowtieLike, EndGaps.Fitting).Score, Is.EqualTo(-6));
    }
}
