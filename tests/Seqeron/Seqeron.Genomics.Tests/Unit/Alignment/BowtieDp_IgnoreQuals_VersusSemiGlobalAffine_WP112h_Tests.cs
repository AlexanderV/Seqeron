// B09 WP112h F450 (re-check of B10-to-B09-requests item 4 against the master code of B10 R7/R8): Bowtie 2 --ignore-quals (ReadPlacementOptions.IgnoreQualities, new in master) makes the mismatch penalty a
// constant (the maximum, 6), so the PER-READ-POSITION quality vector - the reason of WP97 for not folding AlignRead into SemiGlobalAlignAffine - is an option of the model, not a property of the DP.
// What is measured here (1 200 seeded reads with RANDOM Phred 2..40, ignoreQuals on):
//   1. the score of AlignRead equals the score of SemiGlobalAlignAffine(Fitting, 0 / -6 / -5 / -3) for every read whose semi-global optimum has no gap inside the --gbar zone, and is never above it;
//   2. the reads whose optimum has a barrier gap are exactly the reads where the semi-global score is higher (the barrier is the ONLY remaining difference of the score);
//   3. WITHOUT the option the same reads with low qualities score above the semi-global value (the quality is what the option removes).
// Decision of WP97 stays (no quality / barrier variant of SemiGlobalAlignAffine): the remaining difference is the barrier plus the traceback that Bowtie 2 oracle-locks (diagonal, H-up, F-up, H-left,
// E-left order, reseeded candidate order, core-diagonal rule, cell exclusion) - none of it shareable with the M > X > Y traceback - see BowtieDp_VersusSemiGlobalAffine_WP97_Tests.

// WP112h2: since B10 R21b (F1520) AlignRead searches with the Bowtie 2 heuristic by default (it may return no alignment where the exhaustive DP finds one); these tests compare the exhaustive DP
// with SemiGlobalAlignAffine, so they select ReadPlacementOptions.ExhaustiveSearch = true (the model they were written for; no assertion changed).

using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class BowtieDp_IgnoreQuals_VersusSemiGlobalAffine_WP112h_Tests
{
    private static readonly ScoringMatrix BowtieLike = new(Match: 0, Mismatch: -6, GapOpen: -5, GapExtend: -3);

    private static bool HasBarrierGap(AlignmentResult a, int readLength, int gbar)
    {
        int consumed = 0;
        for (int c = 0; c < a.AlignedSequence1.Length; c++)
        {
            bool readGap = a.AlignedSequence1[c] == '-';
            bool refGap = a.AlignedSequence2[c] == '-';
            bool overhang = readGap && (consumed == 0 || a.AlignedSequence1[c..].All(x => x == '-'));
            if (readGap && !overhang && !(consumed - 1 >= gbar && consumed - 1 <= readLength - 1 - gbar)) return true;
            if (refGap && !(consumed >= gbar && consumed <= readLength - 1 - gbar)) return true;
            if (!readGap) consumed++;
        }

        return false;
    }

    [Test]
    public void IgnoreQuals_ScoreEqualsSemiGlobalFitting_WhenNoGapInBarrierZone_AndTheBarrierIsTheOnlyDifference()
    {
        var rng = new Random(11205);
        string Rand(int n) => new([.. Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)])]);
        var plain = new SequenceAssembler.ReadPlacementOptions { ScoreMin = new SequenceAssembler.BowtieFunction('C', -100000, 0), IgnoreQualities = true, ExhaustiveSearch = true };
        var withQuals = new SequenceAssembler.ReadPlacementOptions { ScoreMin = new SequenceAssembler.BowtieFunction('C', -100000, 0), ExhaustiveSearch = true };
        int total = 0, equal = 0, higher = 0, higherWithBarrierGap = 0, withoutBarrierGap = 0, qualityRaisesScore = 0;
        for (int t = 0; t < 1200; t++)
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
            string quality = new([.. Enumerable.Range(0, r.Length).Select(_ => (char)(33 + rng.Next(2, 41)))]); // Phred 2..40
            var ignoring = SequenceAssembler.AlignRead(reference, r, plain, includeReverseComplement: false, quality: quality);
            var honouring = SequenceAssembler.AlignRead(reference, r, withQuals, includeReverseComplement: false, quality: quality);
            Assert.That(ignoring, Is.Not.Null);
            Assert.That(honouring, Is.Not.Null);
            var sg = SequenceAligner.SemiGlobalAlignAffine(r, reference, BowtieLike, EndGaps.Fitting);
            total++;
            Assert.That(sg.Score, Is.GreaterThanOrEqualTo(ignoring!.Value.Score), $"{r} / {reference}");
            bool barrier = HasBarrierGap(sg, r.Length, gbar: 4);
            if (!barrier)
            {
                withoutBarrierGap++;
                Assert.That(sg.Score, Is.EqualTo(ignoring.Value.Score), $"{r} / {reference}");
            }

            if (sg.Score == ignoring.Value.Score) equal++;
            else
            {
                higher++;
                if (barrier) higherWithBarrierGap++;
            }

            Assert.That(honouring!.Value.Score, Is.GreaterThanOrEqualTo(ignoring.Value.Score), "a lower quality never costs more than the maximum penalty");
            if (honouring.Value.Score > ignoring.Value.Score) qualityRaisesScore++;
        }

        TestContext.Out.WriteLine($"{total} reads: equal {equal}, semi-global above Bowtie {higher} (all with a barrier-zone gap: {higherWithBarrierGap}); optimum without barrier gap {withoutBarrierGap}; quality-aware score above the ignoring one in {qualityRaisesScore}");
        Assert.That(higherWithBarrierGap, Is.EqualTo(higher));
        Assert.That(higher, Is.GreaterThan(0), "the barrier is a real constraint: the test data must hit it");
        Assert.That(qualityRaisesScore, Is.GreaterThan(0), "--ignore-quals must change something on reads with low qualities");
    }

    [Test]
    public void IgnoreQuals_MakesTheLowQualityMismatchCostTheMaximum_AsTheSemiGlobalMatrixDoes()
    {
        const string reference = "GATTACAGGCTAACGTTCAGGATCCATGCA";
        string read = "GATTACAGGCTTACGTTCAGGATCC"; // one substitution at read index 11
        string lowQuality = string.Concat(new string('I', 11), "#", new string('I', read.Length - 12));
        var honouring = SequenceAssembler.AlignRead(reference, read, SequenceAssembler.ReadPlacementOptions.EndToEnd with { ExhaustiveSearch = true }, false, quality: lowQuality);
        var ignoring = SequenceAssembler.AlignRead(reference, read, new SequenceAssembler.ReadPlacementOptions { IgnoreQualities = true, ExhaustiveSearch = true }, false, quality: lowQuality);
        Assert.That(honouring!.Value.Score, Is.EqualTo(-2));
        Assert.That(ignoring!.Value.Score, Is.EqualTo(-6));
        Assert.That(SequenceAligner.SemiGlobalAlignAffine(read, reference, BowtieLike, EndGaps.Fitting).Score, Is.EqualTo(ignoring.Value.Score));
    }
}
