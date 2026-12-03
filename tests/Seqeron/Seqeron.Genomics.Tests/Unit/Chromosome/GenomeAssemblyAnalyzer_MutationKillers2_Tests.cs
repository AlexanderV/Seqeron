using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-STATS-001 mutation killers (batch 2): exact-value tests for the remaining uncovered
/// analysis methods — scaffold structure, k-mer completeness/error estimation, tandem-repeat finding,
/// local-quality (GC / N / linguistic-complexity) windows, BUSCO-like completeness, repetitive- and
/// suspicious-region detection.
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_MutationKillers2_Tests
{
    private const double Tol = 1e-9;

    #region AnalyzeScaffolds

    [Test]
    public void AnalyzeScaffolds_SplitsContigsAndGapsWithExactSums()
    {
        // 3 A · 10 N · 3 A: two contigs (len 3 each) separated by a 10-bp gap.
        var s = AnalyzeScaffolds(new[] { ("sc", "AAANNNNNNNNNNAAA") }, minGapLength: 10).Single();

        Assert.That(s.ScaffoldId, Is.EqualTo("sc"));
        Assert.That(s.Contigs.Count, Is.EqualTo(2));
        Assert.That(s.Contigs[0], Is.EqualTo(("sc_contig1", 0, 2)));
        Assert.That(s.Contigs[1], Is.EqualTo(("sc_contig2", 13, 15)));
        Assert.That(s.Gaps.Count, Is.EqualTo(1));
        Assert.That(s.Gaps[0].Length, Is.EqualTo(10));
        Assert.That(s.TotalLength, Is.EqualTo(16));
        Assert.That(s.ContigLength, Is.EqualTo(6));
        Assert.That(s.GapLength, Is.EqualTo(10));
    }

    #endregion

    #region EstimateCompletenessFromKmers

    [Test]
    public void EstimateCompletenessFromKmers_PeakErrorAndSize()
    {
        // Spectrum: AAA×4, CCC×4, GGG×2, TTT×1 ⇒ histogram 1:1, 2:1, 4:2. Slopes 0 then +1: the zero slope
        // never gives d·prevD < 0, so Merqury's kmerHistToPloidyDepth finds no valley (filt = 0): no error
        // k-mers ⇒ GenomeScope error 0; peak = mode 4; size = round(11/4) = 3 (oracle; B10 F44–F46).
        // Without an assembly there is no Merqury completeness (NaN).
        var (completeness, errorRate, size) = EstimateCompletenessFromKmers(new[]
        {
            ("AAA", 4), ("CCC", 4), ("GGG", 2), ("TTT", 1),
        });

        Assert.That(completeness, Is.NaN);
        Assert.That(errorRate, Is.EqualTo(0.0).Within(Tol));
        Assert.That(size, Is.EqualTo(3L));
    }

    #endregion

    #region FindTandemRepeats

    [Test]
    public void FindTandemRepeats_PerfectDinucleotideRepeat()
    {
        // (AT)×30 = 60 bp, perfect ⇒ TRF score 2·60 = 120 ≥ 50, 30 copies, purity 1.0
        // (an 8-bp (AT)×4 scores 16 < Minscore 50 and is not a TRF repeat).
        var r = FindTandemRepeats(new[] { ("s", string.Concat(Enumerable.Repeat("AT", 30))) }).Single();
        Assert.That(r.SequenceId, Is.EqualTo("s"));
        Assert.That(r.Start, Is.EqualTo(0));
        Assert.That(r.End, Is.EqualTo(59));
        Assert.That(r.Unit, Is.EqualTo("AT"));
        Assert.That(r.Copies, Is.EqualTo(30.0).Within(Tol));
        Assert.That(r.Purity, Is.EqualTo(1.0).Within(Tol));
    }

    #endregion

    #region CalculateLocalQuality (GC / N / linguistic complexity)

    [Test]
    public void CalculateLocalQuality_ExactWindowMetrics()
    {
        // "ACGTACGT": one window (len 8 < default 1000). GC = 4/8 = 0.5; N = 0;
        // canonical linguistic complexity (Troyanskaya 2002; m = min(10, 8) = 8, a = 4):
        // ΣV_i = 4+4+4+4+4+3+2+1 = 26, Σmin(4^i, 8−i+1) = 4+7+6+5+4+3+2+1 = 32 ⇒ 26/32.
        var q = CalculateLocalQuality(new[] { ("s", "ACGTACGT") }).Single();
        Assert.That(q.SequenceId, Is.EqualTo("s"));
        Assert.That(q.Position, Is.EqualTo(0));
        Assert.That(q.WindowSize, Is.EqualTo(8));
        Assert.That(q.GcContent, Is.EqualTo(0.5).Within(Tol));
        Assert.That(q.NCount, Is.EqualTo(0));
        Assert.That(q.Complexity, Is.EqualTo(26.0 / 32.0).Within(Tol));
    }

    #endregion

    #region AssessCompleteness (BUSCO-like)

    [Test]
    public void AssessCompleteness_CompleteAndMissingMarkers()
    {
        // One marker is present (its sequence is a substring of the assembly) and one is absent.
        string present = new string('A', 40) + new string('C', 40); // 80-bp marker, 80-bp kmers
        string assembly = present;                                    // identical ⇒ full coverage
        // Absent on both strands: (GT)40 and its reverse complement (AC)40 share no 28-mer with A40C40.
        // (G80 would not do: its reverse complement C80 shares C40 ⇒ Fragmented on the '-' strand.)
        string absent = string.Concat(Enumerable.Repeat("GT", 40));

        var r = AssessCompleteness(
            new[] { ("scaf", assembly) },
            new[] { ("g1", present), ("g2", absent) });

        Assert.That(r.TotalGenes, Is.EqualTo(2));
        Assert.That(r.Complete, Is.EqualTo(1));
        Assert.That(r.Missing, Is.EqualTo(1));
        Assert.That(r.CompletenessPercent, Is.EqualTo(50.0).Within(Tol));

        // Empty marker set ⇒ all-zero result.
        var none = AssessCompleteness(new[] { ("scaf", assembly) }, Array.Empty<(string, string)>());
        Assert.That(none.TotalGenes, Is.EqualTo(0));
    }

    #endregion

    #region Region detectors (behavioural coverage)

    [Test]
    public void FindRepetitiveRegions_DetectsHighCopyKmerRun()
    {
        // A long tandem (CAG)n produces many high-copy k-mers ⇒ at least one repetitive region.
        string seq = string.Concat(Enumerable.Repeat("CAG", 200));
        var regions = FindRepetitiveRegions(new[] { ("s", seq) }, kmerSize: 6, minCopies: 3, windowSize: 60).ToList();
        // (CAG)^200 = 600 bp has 3 distinct 6-mers; the first frame occurs at 0,3,...,594 = 199 times.
        Assert.That(regions, Is.EqualTo(new[] { ("s", 0, 599, 199) }));
    }

    [Test]
    public void FindSuspiciousRegions_FlagsLowComplexityHomopolymer()
    {
        // A 600-bp poly(A) run is low-complexity ⇒ a suspicious region citing "Low complexity".
        var regions = FindSuspiciousRegions(new[] { ("s", new string('A', 600)) }).ToList();
        // DUST (Morgulis 2006) of A^600: 598 identical triplets, score = C(598,2)/597 = 299.
        Assert.That(regions, Has.Count.EqualTo(1));
        Assert.That((regions[0].Start, regions[0].End, regions[0].Reason), Is.EqualTo((0, 599, "Low complexity")));
        Assert.That(regions[0].MaxDustScore, Is.EqualTo(299.0).Within(1e-12));
    }

    #endregion
}
