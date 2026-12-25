using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Analysis.ProteinMotifFinder;

namespace Seqeron.Genomics.Tests.Properties;

/// <summary>
/// PROTMOTIF-SP-001 / TM-001 / CC-001 / LC-001 — invariants of the option paths (<c>sigcleave</c> options, TopPred topology,
/// COILS, SEG settings) on seeded random sequences with hydrophobic and repetitive segments, and their argument contracts
/// for NaN and huge values.
/// </summary>
[TestFixture]
[Category("Property")]
[Category("Analysis")]
public class ProteinMotifScanOptionProperties
{
    private static IEnumerable<string> Sequences(int seed, int count)
    {
        string[] pools = ["ACDEFGHIKLMNPQRSTVWY", "LIVFAMLIVG", "KRKRDENQ", "LAELKELAEKLKELA", "PPPPSG", "Q", "BXZ*"];
        var random = new Random(seed);
        for (int n = 0; n < count; n++)
        {
            var text = new System.Text.StringBuilder();
            for (int block = random.Next(1, 9); block > 0; block--)
            {
                string pool = pools[random.Next(random.Next(5) == 0 ? pools.Length : pools.Length - 1)];
                for (int length = random.Next(1, 40); length > 0; length--)
                    text.Append(pool[random.Next(pool.Length)]);
            }

            yield return text.ToString();
        }
    }

    #region Signal peptide

    [Test]
    public void SignalPeptideOptions_FilterAndRankConsistently()
    {
        foreach (string sequence in Sequences(1431, 150))
        {
            foreach (bool prokaryote in new[] { false, true })
            {
                var options = new SignalPeptideScanOptions(Prokaryote: prokaryote, MinWeight: -100);
                var all = FindSignalPeptideCleavageSites(sequence, options);
                var above = FindSignalPeptideCleavageSites(sequence, options with { MinWeight = 3.5 });
                var near = FindSignalPeptideCleavageSites(sequence, options with { SearchLength = 40 });

                Assert.That(all.Select(s => s.Score), Is.Ordered.Descending);
                Assert.That(above.Select(s => (s.CleavagePosition, s.Score)),
                    Is.EqualTo(all.Where(s => s.Score >= 3.5).Select(s => (s.CleavagePosition, s.Score))));
                Assert.That(near.Select(s => (s.CleavagePosition, s.Score)),
                    Is.EqualTo(all.Where(s => s.CleavagePosition <= 40).Select(s => (s.CleavagePosition, s.Score))));
                Assert.That(all.All(s => s.CleavagePosition >= 14 && s.CleavagePosition <= sequence.Length), Is.True);

                var best = PredictSignalPeptide(sequence, options);
                Assert.That(best?.Score, Is.EqualTo(all.Count == 0 ? null : (double?)all[0].Score));

                // sigcleave's short upstream windows: every listed site is still inside the sequence.
                var truncated = FindSignalPeptideCleavageSites(sequence, options with { TruncatedWindows = true });
                Assert.That(truncated.All(s => s.CleavagePosition >= 1 && s.CleavagePosition <= sequence.Length), Is.True);
            }
        }
    }

    [Test]
    public void SignalPeptide_InvalidOptions_Throw()
    {
        const string sequence = "MKTLLLTLVVVTLVLSSQPVLSRELRCP";
        Assert.Throws<ArgumentOutOfRangeException>(() => PredictSignalPeptide(sequence, minWeight: double.NaN));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindSignalPeptideCleavageSites(sequence, new(MinWeight: double.NaN)));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindSignalPeptideCleavageSites(sequence, new(SearchLength: 0)));
        Assert.DoesNotThrow(() => FindSignalPeptideCleavageSites(sequence, new(SearchLength: int.MaxValue, MinWeight: double.NegativeInfinity)));
        Assert.That(FindSignalPeptideCleavageSites(sequence, new(MinWeight: double.PositiveInfinity)), Is.Empty);
    }

    #endregion

    #region Membrane topology

    [Test]
    public void MembraneTopology_SegmentsLoopsAndRanking_AreConsistent()
    {
        var options = MembraneTopologyOptions.Default;
        int window = options.CoreWindow + 2 * options.WedgeWindow;
        foreach (string sequence in Sequences(1432, 200))
        {
            var prediction = PredictMembraneTopology(sequence);
            var candidates = prediction.CandidateSegments;
            foreach (var s in candidates)
            {
                Assert.That(s.End - s.Start + 1, Is.EqualTo(window));
                Assert.That(s.Start >= 0 && s.End < sequence.Length, Is.True);
                Assert.That(s.Score, Is.GreaterThan(options.PutativeCutoff));
                Assert.That(s.IsCertain, Is.EqualTo(s.Score >= options.CertainCutoff));
                Assert.That(s.Probability, Is.InRange(0.0, 1.0));
            }

            for (int i = 1; i < candidates.Count; i++)
                Assert.That(candidates[i].Start - candidates[i - 1].End - 1, Is.GreaterThanOrEqualTo(options.MinSegmentSpacing));

            int putative = candidates.Count(s => !s.IsCertain);
            // Every subset of the putative segments on top of the certain ones; a choice without any segment is no topology.
            int expected = candidates.Count == 0 || putative > MaxPutativeMembraneSegments
                ? 0
                : (1 << putative) - (putative == candidates.Count ? 1 : 0);
            Assert.That(prediction.Topologies, Has.Count.EqualTo(expected));
            Assert.That(prediction.Topologies.Select(t => Math.Abs(t.ChargeBias)), Is.Ordered.Descending);
            foreach (var t in prediction.Topologies)
            {
                Assert.That(t.Segments, Is.SupersetOf(candidates.Where(s => s.IsCertain)));
                Assert.That(t.Segments, Is.SubsetOf(candidates));
                Assert.That(t.Loops.Sum(l => l.End - l.Start + 1) + t.Segments.Sum(s => s.End - s.Start + 1), Is.EqualTo(sequence.Length));
                Assert.That(Math.Sign(t.ChargeBias), Is.EqualTo(t.NTerminus switch
                {
                    MembraneSide.Cytoplasmic => 1,
                    MembraneSide.Extracytoplasmic => -1,
                    _ => 0,
                }));
                foreach (var loop in t.Loops)
                {
                    int before = t.Segments.Count(s => s.End < loop.Start);
                    var side = before % 2 == 0 ? t.NTerminus : Opposite(t.NTerminus);
                    Assert.That(loop.Side, Is.EqualTo(side), "sides alternate");
                }
            }

            var lower = PredictMembraneTopology(sequence.ToLowerInvariant());
            Assert.That(lower.CandidateSegments, Is.EqualTo(candidates));
        }

        static MembraneSide Opposite(MembraneSide side) => side switch
        {
            MembraneSide.Cytoplasmic => MembraneSide.Extracytoplasmic,
            MembraneSide.Extracytoplasmic => MembraneSide.Cytoplasmic,
            _ => MembraneSide.Undecided,
        };
    }

    [Test]
    public void MembraneTopology_HugeAndNaNParameters()
    {
        string sequence = new string('L', 40) + new string('K', 10);
        var d = MembraneTopologyOptions.Default;
        Assert.That(PredictMembraneTopology(sequence, d with { CoreWindow = int.MaxValue, WedgeWindow = int.MaxValue }).CandidateSegments, Is.Empty);
        Assert.DoesNotThrow(() => PredictMembraneTopology(sequence, d with { MinSegmentSpacing = int.MaxValue, CriticalLoopLength = int.MaxValue }));
        Assert.Throws<ArgumentOutOfRangeException>(() => PredictMembraneTopology(sequence, d with { CertainCutoff = double.NaN }));
        Assert.Throws<ArgumentOutOfRangeException>(() => PredictMembraneTopology(sequence, d with { PutativeCutoff = double.NaN }));
        Assert.Throws<ArgumentOutOfRangeException>(() => PredictTransmembraneHelices(sequence, threshold: double.NaN));
        Assert.That(PredictTransmembraneHelices(sequence, windowSize: int.MaxValue), Is.Empty);
    }

    #endregion

    #region Coiled coils

    [TestCase(CoiledCoilMatrix.Mtidk, 14, false, false)]
    [TestCase(CoiledCoilMatrix.Mtidk, 21, true, false)]
    [TestCase(CoiledCoilMatrix.Mtk, 28, false, true)]
    [TestCase(CoiledCoilMatrix.Mtk, 14, true, true)]
    public void CoiledCoils_AllOptions_ProfileAndRegionsAreConsistent(CoiledCoilMatrix matrix, int window, bool weighted, bool allRegisters)
    {
        var options = new CoiledCoilOptions { Matrix = matrix, WindowSize = window, WeightCorePositions = weighted, ScoreAllRegisters = allRegisters };
        foreach (string sequence in Sequences(1433, 60))
        {
            var profile = PredictCoiledCoilProfile(sequence, options);
            Assert.That(profile.Select(r => r.Position), Is.EqualTo(Enumerable.Range(0, sequence.Length)));
            Assert.That(profile.All(r => r.Probability is >= 0 and <= 1 && double.IsFinite(r.Score)), Is.True);
            Assert.That(PredictCoiledCoilProfile(sequence.ToLowerInvariant(), options), Is.EqualTo(profile));

            var loose = Covered(PredictCoiledCoils(sequence, options with { Threshold = 0.1 }));
            var strict = Covered(PredictCoiledCoils(sequence, options with { Threshold = 0.9 }));
            Assert.That(strict, Is.SubsetOf(loose));
            foreach (var (start, end, score) in PredictCoiledCoils(sequence, options))
            {
                Assert.That(start >= 0 && start <= end && end < sequence.Length, Is.True);
                Assert.That(score, Is.EqualTo(profile.Skip(start).Take(end - start + 1).Max(r => r.Probability)));
                Assert.That(profile.Skip(start).Take(end - start + 1).All(r => r.Probability >= options.Threshold), Is.True);
            }
        }

        static List<int> Covered(IEnumerable<(int Start, int End, double Score)> regions) =>
            regions.SelectMany(r => Enumerable.Range(r.Start, r.End - r.Start + 1)).ToList();
    }

    [Test]
    public void CoiledCoils_UnsupportedWindowOrNaN_Throws()
    {
        foreach (int window in new[] { int.MinValue, 0, 20, int.MaxValue })
            Assert.Throws<ArgumentOutOfRangeException>(() => PredictCoiledCoils("LAELKELAEKLKELA", window), $"window {window}");
        Assert.Throws<ArgumentOutOfRangeException>(() => PredictCoiledCoils("LAELKELAEKLKELA", threshold: double.NaN));
        Assert.Throws<ArgumentNullException>(() => PredictCoiledCoils("A", (CoiledCoilOptions)null!));
    }

    #endregion

    #region SEG

    private static HashSet<int> Residues(IEnumerable<(int Start, int End, double Complexity)> regions) =>
        regions.SelectMany(r => Enumerable.Range(r.Start, r.End - r.Start + 1)).ToHashSet();

    [TestCase(SegCompatibility.None)]
    [TestCase(SegCompatibility.BlastPlus)]
    [TestCase(SegCompatibility.NcbiSeg)]
    public void SegOptions_RegionsAreValid_AndMergingKeepsCoverage(SegCompatibility compatibility)
    {
        var options = new SegOptions { Compatibility = compatibility };
        foreach (string sequence in Sequences(1434, 150))
        {
            var merged = FindLowComplexityRegions(sequence, options).ToList();
            var unmerged = FindLowComplexityRegions(sequence, options with { MergeOverlaps = false }).ToList();

            foreach (var (start, end, complexity) in merged.Concat(unmerged))
            {
                Assert.That(start >= 0 && start <= end && end < sequence.Length, Is.True, sequence);
                Assert.That(complexity, Is.InRange(0.0, Math.Log2(20) + 1e-9));
            }

            for (int i = 1; i < merged.Count; i++)
                Assert.That(merged[i].Start, Is.GreaterThan(merged[i - 1].End), "merged regions are disjoint");

            // seg.c's own merge keeps the end of the later segment even if it is contained, so its coverage may shrink.
            if (compatibility != SegCompatibility.NcbiSeg)
            {
                Assert.That(Residues(merged).SetEquals(Residues(unmerged)), Is.True, sequence);
                Assert.That(Residues(merged), Is.SubsetOf(Residues(FindLowComplexityRegions(sequence, options with { MinHighComplexityLength = 10 }))));
            }
        }
    }

    [Test]
    public void SegOptions_HugeValues_DoNotOverflow_AndInvalidOnesThrowAtCallTime()
    {
        string sequence = "MKVLAAGHHRSTW" + new string('Q', 40) + "DEFGHIKLMNPRSTVWY";
        var huge = new SegOptions { MaxTrim = int.MaxValue, MaxNonStandardResidues = int.MaxValue, MinHighComplexityLength = int.MaxValue };
        var regions = FindLowComplexityRegions(sequence, huge).ToList();
        Assert.That(regions.All(r => r.Start >= 0 && r.End < sequence.Length), Is.True);
        Assert.That(FindLowComplexityRegions(sequence, new SegOptions { Window = int.MaxValue }), Is.Empty);
        Assert.That(FindLowComplexityRegions(sequence, windowSize: int.MaxValue), Is.Empty);

        Assert.Throws<ArgumentNullException>(() => FindLowComplexityRegions(sequence, (SegOptions)null!));
        foreach (var bad in new SegOptions[]
                 {
                     new() { Window = 0 }, new() { Locut = double.NaN }, new() { Hicut = double.NaN }, new() { MaxTrim = -1 },
                     new() { MaxNonStandardResidues = -1 }, new() { MinHighComplexityLength = -1 }, new() { Compatibility = (SegCompatibility)99 },
                 })
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => FindLowComplexityRegions(sequence, bad), bad.ToString());
        }
    }

    #endregion
}
