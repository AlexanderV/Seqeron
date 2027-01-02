// B10 audit p43: every numeric parameter / option property of the public assembly API was driven to int/long/double extremes
// by a reflection sweep (per-call time limit, heap cap) and a 1 000 000-versus-int.MaxValue differential. These tests pin
// the defects found: hangs, stack overflow, silent int wrap-around, huge up-front allocations and opaque errors.

using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Chromosome;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_ExtremeNumericArguments_P43_Tests
{
    private static string Dna(int n, int seed)
    {
        var r = new Random(seed);
        return new string(Enumerable.Range(0, n).Select(_ => "ACGT"[r.Next(4)]).ToArray());
    }

    private static readonly string Genome = Dna(1200, 7);
    private static readonly List<string> Reads = Enumerable.Range(0, 120).Select(i => Genome.Substring(i * 9, 80)).ToList();

    [Test]
    public void SpadesKmerCoverageHistogram_HugeK_IsEmpty_AndNegativeKThrows()
    {
        // was: stackalloc of k / 32 words -> process-killing stack overflow
        Assert.That(SequenceAssembler.SpadesKmerCoverageHistogram(Reads, int.MaxValue), Is.Empty);
        Assert.That(SequenceAssembler.SpadesKmerCoverageHistogram(Reads, 80), Is.Empty);
        Assert.That(SequenceAssembler.SpadesKmerCoverageHistogram(Reads, 79), Is.Not.Empty);
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.SpadesKmerCoverageHistogram(Reads, -1));
    }

    [Test, CancelAfter(60_000)]
    public void AlignReadPair_HugeSeedRounds_EqualsTheIntervalBoundedRun()
    {
        string r1 = Genome.Substring(100, 60);
        string r2 = new Seqeron.Genomics.Core.DnaSequence(Genome.Substring(300, 60)).ReverseComplement().Sequence;
        SequenceAssembler.ReadPlacementOptions With(int rounds) => new()
        {
            Heuristic = new SequenceAssembler.Bowtie2SearchOptions { Rounds = rounds },
        };
        // bt2_search.cpp: nrounds = min(-R, interval), so -R beyond the interval changes nothing
        var expected = SequenceAssembler.AlignReadPair(Genome, r1, r2, With(1000));
        Assert.That(SequenceAssembler.AlignReadPair(Genome, r1, r2, With(int.MaxValue))?.ToString(), Is.EqualTo(expected?.ToString()));
        Assert.That(expected, Is.Not.Null);
    }

    [Test]
    public void PlacementPenalties_ThatOverflowIntScores_AreRefused()
    {
        var options = new SequenceAssembler.ReadPlacementOptions { ReadGapOpen = int.MaxValue };
        Assert.Throws<ArgumentException>(() => SequenceAssembler.PlaceReadPairs([Genome], [(Reads[0], Reads[30])], options));
    }

    [Test, CancelAfter(60_000)]
    public void ProteinMarkerSearch_HugeTwoHitWindow_EqualsAnyWindowBeyondTheSubject()
    {
        const string protein = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSG";
        var codons = new Dictionary<char, string>
        {
            ['M'] = "ATG", ['K'] = "AAA", ['T'] = "ACC", ['A'] = "GCG", ['Y'] = "TAT", ['I'] = "ATT", ['Q'] = "CAG",
            ['R'] = "CGT", ['S'] = "AGC", ['F'] = "TTT", ['V'] = "GTG", ['H'] = "CAT", ['L'] = "CTG", ['E'] = "GAA",
            ['G'] = "GGC", ['P'] = "CCG", ['D'] = "GAT", ['N'] = "AAC",
        };
        string contig = Dna(90, 1) + string.Concat(protein.Select(c => codons[c])) + Dna(90, 2);
        string Run(int window) => string.Join("|", GenomeAssemblyAnalyzer.FindProteinMarkerHits(
            protein, [("c", contig)], twoHitWindow: window).Select(h => h.ToString()));

        string expected = Run(1_000_000);
        Assert.That(expected, Is.Not.Empty);
        Assert.Multiple(() =>
        {
            Assert.That(Run(1 << 30), Is.EqualTo(expected)); // was: endless diagonal-array sizing loop
            Assert.That(Run(int.MaxValue), Is.EqualTo(expected)); // was: sOff - (-window) wrapped and dropped hits
        });
    }

    [Test, CancelAfter(30_000)]
    public void VelvethHashLengths_HugeStep_GivesTheFirstLengthOnly()
        => Assert.That(SequenceAssembler.VelvethHashLengths(21, 31, int.MaxValue), Is.EqualTo(new[] { 21 }));

    [Test]
    public void FindOverlapsFmIndex_PrebuiltIndex_ChecksTheErrorRate()
    {
        var index = new SequenceAssembler.ReadFmIndex(Reads);
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.FindOverlapsFmIndex(index, Reads, 45, 1e18));
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.FindOverlapsFmIndex(index, Reads, 45, double.NaN));
    }

    [Test]
    public void ErrorCorrectReads_KmerLongerThanEveryRead_LeavesTheReads()
    {
        var options = new SequenceAssembler.ErrorCorrectionOptions();
        Assert.That(SequenceAssembler.ErrorCorrectReads(Reads, int.MaxValue, 2, options), Is.EqualTo(Reads));
    }

    [Test]
    public void EstimateQuakeCutoffPerAt_NoKmers_HugeK_ReportsTheEmptySample()
        => Assert.Throws<InvalidOperationException>(
            () => SequenceAssembler.EstimateQuakeCutoffPerAt(new Dictionary<string, double>(), int.MaxValue));

    [Test]
    public void ErrorCorrectReadsQuake_HugeTrimQuality_DoesNotWrap()
    {
        var quals = Reads.Select(r => new string('I', r.Length)).ToList();
        string Run(int t) => string.Join("|", SequenceAssembler.ErrorCorrectReadsQuake(Reads, quals, 11,
            new SequenceAssembler.QuakeOptions { Cutoff = 1.0, TrimQuality = t }).Reads.Select(x => x.ToString()));

        Assert.That(Run(int.MaxValue), Is.EqualTo(Run(1_000_000)));
    }

    [Test, CancelAfter(60_000)]
    public void ResolveRepeatsWithReadPairs_HugeMaxBranchLength_EqualsALimitBeyondTheGraph()
    {
        var pairs = Enumerable.Range(0, 40).Select(i => (i, i + 40)).ToList();
        IReadOnlyList<string> Run(int max) => SequenceAssembler.ResolveRepeatsWithReadPairs(
            Reads, pairs, 21, 300, 30, null, maxBranchLength: max);

        var expected = Run(5000);
        Assert.Multiple(() =>
        {
            Assert.That(Run(int.MaxValue), Is.EqualTo(expected));
            Assert.That(Run(1 << 30), Is.EqualTo(expected));
        });
    }

    [Test]
    public void WindowMasker_HugeUnitSizes()
    {
        var sequences = new[] { ("c", Genome) };
        Assert.Multiple(() =>
        {
            Assert.That(GenomeAssemblyAnalyzer.ComputeWindowMaskerThresholds(sequences, int.MaxValue).ToString(),
                Is.EqualTo(GenomeAssemblyAnalyzer.ComputeWindowMaskerThresholds(sequences, Genome.Length + 1).ToString()));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => GenomeAssemblyAnalyzer.WindowMaskerOptions.FromNcbiPattern(0, 1 << 30));
        });
    }

    [Test]
    public void SmallGuards_RefuseValuesThatOverflowOrAllocateWithoutBound()
    {
        var histogram = Enumerable.Range(1, 30).Select(i => (i, 100L)).Append((int.MaxValue / 2, 1L)).ToList();
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => GenomeAssemblyAnalyzer.PrintfF(1.5, int.MaxValue));
            Assert.Throws<ArgumentOutOfRangeException>(() => GenomeAssemblyAnalyzer.SketchMiniprotNucleotides(Genome, blockBits: int.MaxValue));
            Assert.Throws<ArgumentException>(() => GenomeAssemblyAnalyzer.FitGenomeScopeModel(histogram, 21));
            Assert.Throws<ArgumentOutOfRangeException>(() => GenomeAssemblyAnalyzer.FormatShowSnps(
                [], new GenomeAssemblyAnalyzer.ShowSnpsOptions { Context = int.MaxValue }));
            Assert.Throws<ArgumentOutOfRangeException>(() => GenomeAssemblyAnalyzer.ShowAligns(
                "/r /q\nNUCMER\n>c1 c1 20 20\n1 20 1 20 0 0 0\n0\n", "c1", "c1", [("c1", Genome[..20])], [("c1", Genome[..20])],
                new GenomeAssemblyAnalyzer.ShowAlignsOptions { ScreenWidth = 1 << 30 }));
        });
    }

    [Test]
    public void SelectMiniprotSecondary_AcceptsAnyRegionIds()
    {
        foreach (int id in new[] { -1, int.MaxValue, 1 << 30 })
        {
            // the weak second region is dropped, which renumbers the survivors (mp_sync_regs)
            List<GenomeAssemblyAnalyzer.MiniprotRegion> regions =
                [new() { Id = id, Parent = 0, ChainScore = 100 }, new() { Id = 1, Parent = 0, ChainScore = 1, QueryStart = 5 }];
            GenomeAssemblyAnalyzer.SelectMiniprotSecondary(regions, 0.5f, 10, 5);
            Assert.That(regions.Single().Id, Is.Zero);
        }
    }
}
