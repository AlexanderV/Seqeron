using NUnit.Framework;
using Seqeron.Genomics.Annotation;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

/// <summary>
/// B15 audit R3-A3 (F127-F135): MCP bindings of the MACS3 sibling sub-commands filterdup, randsample, predictd, pileup, bdgopt, cmbreps and bdgdiff.
/// The algorithms are locked against macs3 output in <c>EpigeneticsAnalyzer_MacsCommands_Tests</c>; here the bindings are checked with hand-derived values
/// and for delegation, option parsing and argument errors.
/// </summary>
[TestFixture]
public class MacsCommandToolsTests
{
    private static ReadIntervalDto[] Duplicates() =>
    [
        new("chr1", 100, 136), new("chr1", 100, 136), new("chr1", 100, 136),
        new("chr1", 200, 236, true), new("chr1", 200, 236, true),
    ];

    [Test]
    public void FilterDuplicateReads_KeepModes_AndBedText()
    {
        var reads = Duplicates();
        var one = AnnotationTools.FilterDuplicateReads(reads, keepDuplicates: "1");
        var two = AnnotationTools.FilterDuplicateReads(reads, keepDuplicates: "2");
        var all = AnnotationTools.FilterDuplicateReads(reads, keepDuplicates: "ALL");
        var zero = AnnotationTools.FilterDuplicateReads(reads, keepDuplicates: "0");
        var auto = AnnotationTools.FilterDuplicateReads(reads);

        Assert.Multiple(() =>
        {
            // + strand: 3 identical tags at 5' end 100; - strand: 2 at 5' end 236 (a - tag is written [end - size, end))
            Assert.That(one.Bed, Is.EqualTo("chr1\t100\t136\t.\t.\t+\nchr1\t200\t236\t.\t.\t-\n"));
            Assert.That((one.TotalBefore, one.TotalAfter, one.MaxDuplicates, one.TagSize), Is.EqualTo((5L, 2L, (long?)1, 36)));
            Assert.That(two.TotalAfter, Is.EqualTo(4));
            Assert.That(all.TotalAfter, Is.EqualTo(5));
            Assert.That(all.MaxDuplicates, Is.Null);
            Assert.That(zero.Bed, Is.EqualTo(one.Bed), "the first tag of a position is always kept");
            // 5 reads in the human genome: P(X <= 0) = 1 - 1.7e-9 > 1 - 1e-5, so the binomial maximum is 0 (MACS3 reports it unchanged); the first read of a position is kept regardless
            Assert.That(auto.MaxDuplicates, Is.EqualTo(0));
            Assert.That(auto.Bed, Is.EqualTo(one.Bed));
            Assert.That(auto.Reads.Select(r => (r.Start, r.End, r.ReverseStrand)), Is.EqualTo(new[] { (100, 136, false), (200, 236, true) }));
        });
    }

    [Test]
    public void FilterDuplicateReads_PairedEnd_CountsFragmentsWithEqualEnds()
    {
        var fragments = new ReadIntervalDto[] { new("chr1", 10, 210), new("chr1", 10, 210), new("chr1", 10, 300) };
        var result = AnnotationTools.FilterDuplicateReads(fragments, pairedEnd: true, keepDuplicates: "1");
        Assert.Multiple(() =>
        {
            Assert.That(result.Bed, Is.EqualTo("chr1\t10\t210\nchr1\t10\t300\n"));
            Assert.That(result.TotalAfter, Is.EqualTo(2));
            Assert.That(result.PairedEnd, Is.True);
        });
    }

    [Test]
    public void FilterDuplicateReads_InvalidArguments_Throw()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => AnnotationTools.FilterDuplicateReads(null!));
            Assert.Throws<ArgumentException>(() => AnnotationTools.FilterDuplicateReads([]));
            Assert.Throws<ArgumentException>(() => AnnotationTools.FilterDuplicateReads(Duplicates(), keepDuplicates: "-1"));
            Assert.Throws<ArgumentException>(() => AnnotationTools.FilterDuplicateReads(Duplicates(), keepDuplicates: "some"));
            Assert.Throws<ArgumentException>(() => AnnotationTools.FilterDuplicateReads(Duplicates(), pValue: 0));
            Assert.Throws<ArgumentException>(() => AnnotationTools.FilterDuplicateReads([new("chr1", 5, 5)]));
        });
    }

    [Test]
    public void RandomSampleReads_SeededRun_IsReproducibleAndCountsMatch()
    {
        var reads = Enumerable.Range(0, 100).Select(i => new ReadIntervalDto("chr1", i * 10, i * 10 + 36, i % 2 == 1)).ToArray();
        var a = AnnotationTools.RandomSampleReads(reads, percentage: 30, seed: 7);
        var b = AnnotationTools.RandomSampleReads(reads, percentage: 30, seed: 7);
        var byNumber = AnnotationTools.RandomSampleReads(reads, number: 30, seed: 7);

        Assert.Multiple(() =>
        {
            Assert.That(a.Reads, Is.EqualTo(b.Reads));
            // 50 + and 50 - tags, each strand cut to int(round(50 * 0.3, 5)) = 15
            Assert.That(a.Count, Is.EqualTo(30));
            Assert.That(a.Reads.Count(r => r.ReverseStrand), Is.EqualTo(15));
            Assert.That(byNumber.Reads, Is.EqualTo(a.Reads), "-n 30 of 100 is the same fraction as -p 30");
            Assert.That(a.TagSize, Is.EqualTo(36));
            Assert.Throws<ArgumentException>(() => AnnotationTools.RandomSampleReads(reads));
            Assert.Throws<ArgumentException>(() => AnnotationTools.RandomSampleReads(reads, 10, 10));
            Assert.Throws<ArgumentException>(() => AnnotationTools.RandomSampleReads(reads, percentage: 101));
            Assert.Throws<ArgumentException>(() => AnnotationTools.RandomSampleReads(reads, number: 101));
        });
    }

    [Test]
    public void PredictFragmentSize_PairedEnd_IsTheMeanFragmentLength()
    {
        var fragments = new ReadIntervalDto[] { new("chr1", 0, 200), new("chr1", 50, 350) };
        var p = AnnotationTools.PredictFragmentSize(fragments, pairedEnd: true);
        Assert.Multiple(() =>
        {
            Assert.That(p.FragmentSize, Is.EqualTo(250));
            Assert.That(p.TotalTags, Is.EqualTo(2));
            Assert.That(p.AlternativeFragmentSizes, Is.Empty);
        });
    }

    [Test]
    public void PredictFragmentSize_SingleEndWithoutEnoughPairs_Throws()
    {
        var reads = Duplicates();
        Assert.Throws<InvalidOperationException>(() => AnnotationTools.PredictFragmentSize(reads));
    }

    [Test]
    public void PileupReads_SingleRead_ExtendsFromTheFivePrimeEnd()
    {
        var plus = AnnotationTools.PileupReads([new("chr1", 100, 136)], extensionSize: 50);
        var minus = AnnotationTools.PileupReads([new("chr1", 100, 136, true)], extensionSize: 50);
        var both = AnnotationTools.PileupReads([new("chr1", 100, 136)], extensionSize: 20, bothDirections: true);

        Assert.Multiple(() =>
        {
            Assert.That(plus.Where(r => r.Value > 0).Select(r => (r.Start, r.End, r.Value)), Is.EqualTo(new[] { (100, 150, 1.0) }));
            Assert.That(minus.Where(r => r.Value > 0).Select(r => (r.Start, r.End, r.Value)), Is.EqualTo(new[] { (86, 136, 1.0) }));
            // -B: 2 * 20 = 40 bp centred on the 5' end
            Assert.That(both.Where(r => r.Value > 0).Select(r => (r.Start, r.End, r.Value)), Is.EqualTo(new[] { (80, 120, 1.0) }));
        });
    }

    [Test]
    public void PileupReads_PairedEnd_CoversTheFragments()
    {
        var track = AnnotationTools.PileupReads([new("chr1", 0, 100), new("chr1", 50, 150)], pairedEnd: true);
        Assert.That(track.Select(r => (r.Start, r.End, r.Value)), Is.EqualTo(new[] { (0, 50, 1.0), (50, 100, 2.0), (100, 150, 1.0) }));
    }

    private const string Track = "chr1\t0\t10\t1.5\nchr1\t10\t20\t2\n";

    [Test]
    public void BedGraphOperate_Arithmetic_DoesNotMergeRows_ButP2qDoes()
    {
        Assert.Multiple(() =>
        {
            Assert.That(AnnotationTools.BedGraphOperate(Track, "multiply", 2).Select(r => r.Value), Is.EqualTo(new[] { 3.0, 4.0 }));
            Assert.That(AnnotationTools.BedGraphOperate(Track, "add", -1).Select(r => r.Value), Is.EqualTo(new[] { 0.5, 1.0 }));
            // both rows become 2 but apply_func does not merge them
            var max = AnnotationTools.BedGraphOperate(Track, "MAX", 2);
            Assert.That(max.Select(r => (r.Start, r.End, r.Value)), Is.EqualTo(new[] { (0, 10, 2.0), (10, 20, 2.0) }));
            Assert.That(AnnotationTools.BedGraphOperate(Track, "min", 1.75).Select(r => r.Value), Is.EqualTo(new[] { 1.5, 1.75 }));
        });
    }

    [Test]
    public void BedGraphOperate_P2q_IsBenjaminiHochbergOverLengthWeightedScores()
    {
        // N = 20 bp; the p = 2 segment has rank 1: q = 2 - log10(20) = 0.69897; the p = 1 segment has rank 11 (10 bp above it, +1):
        // 1 + log10(11) - log10(20) = 0.74036 > 0.69897, and BH keeps q monotone, so both segments end at 0.69897 and merge into one row.
        var q = AnnotationTools.BedGraphOperate("chr1\t0\t10\t2\nchr1\t10\t20\t1\n", "p2q");
        Assert.Multiple(() =>
        {
            Assert.That(q, Has.Count.EqualTo(1));
            Assert.That((q[0].Start, q[0].End), Is.EqualTo((0, 20)));
            Assert.That(q[0].Value, Is.EqualTo(2 - Math.Log10(20)).Within(1e-5));
        });
    }

    [Test]
    public void BedGraphOperate_InvalidArguments_Throw()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => AnnotationTools.BedGraphOperate(null!, "add"));
            Assert.Throws<ArgumentException>(() => AnnotationTools.BedGraphOperate(Track, "divide"));
            Assert.Throws<ArgumentException>(() => AnnotationTools.BedGraphOperate("track name=x\n", "add"));
        });
    }

    [Test]
    public void CombineBedGraphReplicates_MaxMeanFisher_HandValues()
    {
        string[] replicates = ["chr1\t0\t10\t1\nchr1\t10\t20\t3\n", "chr1\t0\t20\t2\n"];
        var max = AnnotationTools.CombineBedGraphReplicates(replicates, "max");
        var mean = AnnotationTools.CombineBedGraphReplicates(replicates, "mean");
        // two -log10 p = 1 scores: X2 = -2 ln(0.1 * 0.1) = 9.2103 with 4 df, P = 0.01 * (1 + 4.60517) = 0.0560517
        var fisher = AnnotationTools.CombineBedGraphReplicates(["chr1\t0\t5\t1\n", "chr1\t0\t5\t1\n"]);

        Assert.Multiple(() =>
        {
            Assert.That(max.Select(r => (r.Start, r.End, r.Value)), Is.EqualTo(new[] { (0, 10, 2.0), (10, 20, 3.0) }));
            Assert.That(mean.Select(r => (r.Start, r.End, r.Value)), Is.EqualTo(new[] { (0, 10, 1.5), (10, 20, 2.5) }));
            Assert.That(fisher, Has.Count.EqualTo(1));
            Assert.That(fisher[0].Value, Is.EqualTo(-Math.Log10(0.01 * (1 + 2 * Math.Log(10)))).Within(1e-6), "the score is stored as float32");
        });
    }

    [Test]
    public void CombineBedGraphReplicates_InvalidArguments_Throw()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => AnnotationTools.CombineBedGraphReplicates([Track]));
            Assert.Throws<ArgumentException>(() => AnnotationTools.CombineBedGraphReplicates([Track, Track], "median"));
            Assert.Throws<ArgumentException>(() => AnnotationTools.CombineBedGraphReplicates([Track, "chr2\t0\t5\t1\n"]));
            Assert.Throws<ArgumentException>(() => AnnotationTools.CombineBedGraphReplicates([Track, null!]));
        });
    }

    [Test]
    public void DifferentialPeaks_DelegatesToCallDifferentialPeaks_AndFormatsTheTexts()
    {
        // condition 2 has a strong pileup block over a flat 1.0 lambda, condition 1 does not
        static string Rows(Func<int, double> value) =>
            string.Join('\n', Enumerable.Range(0, 60).Select(i => $"chr1\t{i * 10}\t{i * 10 + 10}\t{value(i).ToString(System.Globalization.CultureInfo.InvariantCulture)}")) + "\n";
        string flat = Rows(_ => 1), block = Rows(i => i is >= 20 and < 40 ? 40 : 1);

        var result = AnnotationTools.DifferentialPeaks(flat, flat, block, flat, cutoff: 3, minLength: 50, maxGap: 20, namePrefix: "run");
        var expected = EpigeneticsAnalyzer.CallDifferentialPeaks(
            EpigeneticsAnalyzer.ParseBedGraph(flat), EpigeneticsAnalyzer.ParseBedGraph(flat),
            EpigeneticsAnalyzer.ParseBedGraph(block), EpigeneticsAnalyzer.ParseBedGraph(flat), 3, 50, 20);

        Assert.Multiple(() =>
        {
            Assert.That(result.Condition2, Is.Not.Empty);
            Assert.That(result.Condition2.Select(p => (p.Chromosome, p.Start, p.End, p.Score)),
                Is.EqualTo(expected.Condition2.Select(p => (p.Chromosome, p.Start, p.End, (double)p.Score))));
            Assert.That(result.Condition1, Is.Empty);
            Assert.That(result.Condition2Text, Does.StartWith("chr1\t").And.Contain("\trun_cond2_1\t"));
            Assert.That(result.Condition1Text, Is.Empty);
            Assert.Throws<ArgumentException>(() => AnnotationTools.DifferentialPeaks(flat, flat, block, flat, minLength: 100, maxGap: 100));
            Assert.Throws<ArgumentException>(() => AnnotationTools.DifferentialPeaks(flat, flat, block, flat, depth1: 0));
            Assert.Throws<ArgumentNullException>(() => AnnotationTools.DifferentialPeaks(null!, flat, block, flat));
        });
    }
}
