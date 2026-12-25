using NUnit.Framework;
using Seqeron.Genomics.Core;
using Seqeron.Genomics.Metagenomics;
using static Seqeron.Genomics.Tests.Unit.Metagenomics.MetagenomicsAnalyzer_MetaBat2Binning_Tests;

namespace Seqeron.Genomics.Tests.Unit.Metagenomics;

/// <summary>
/// META-BIN-001. <c>BinContigs</c> (default binner: MetaBAT 2.15), its unbinned output, the MetaBAT depth file and the
/// marker-gene quality of bins. Expected partitions and unbinned lists: the <c>metabat2</c> 2.15 binary
/// (<c>tools/review/oracles/B17/binning_oracle.py</c>).
/// </summary>
[TestFixture]
public class MetagenomicsAnalyzer_GenomeBinning_Tests
{
    private static readonly double[][] FourSamples = [[10, 40, 5, 22], [60, 8, 30, 3]];
    private static readonly int[] MixedLengths = [3000, 5000, 4000, 6000, 1800];

    private static List<(string ContigId, string Sequence, double Coverage)> BothStrands()
    {
        // Two genomes with equal GC, every second contig reverse complemented.
        var rng = new Lcg(21);
        var contigs = new List<(string, string, double)>();
        foreach (var (genome, weights) in new[] { ("a", new[] { 400, 200, 300, 100 }), ("b", new[] { 300, 100, 400, 200 }) })
        {
            for (int i = 0; i < 20; i++)
            {
                string sequence = SkewedContig(rng, weights, 5000);
                if (i % 2 == 1)
                    sequence = DnaSequence.GetReverseComplementString(sequence);
                contigs.Add(($"{genome}{i}", sequence, 10.0));
            }
        }

        return contigs;
    }

    private static MetagenomicsAnalyzer.MetaBat2Options MinBin(long size) => new() { MinClusterSize = size };

    [Test]
    public void BinContigs_DefaultBinnerIsMetaBat2_MatchesReferenceBinary()
    {
        var bins = MetagenomicsAnalyzer.BinContigs(BothStrands(), MinBin(20000));

        Assert.Multiple(() =>
        {
            Assert.That(Partition(bins), Is.EqualTo(new[]
            {
                Join(Enumerable.Range(0, 20).Select(i => $"a{i}").ToArray()),
                Join(Enumerable.Range(0, 20).Except([2, 12]).Select(i => $"b{i}").ToArray()),
            }), "metabat2 2.15 --cvExt, one sample");
            Assert.That(bins.Select(b => b.BinId), Is.EqualTo(new[] { "bin.1", "bin.2" }));
            Assert.That(bins[0].TotalLength, Is.EqualTo(100_000));
            Assert.That(bins[0].Coverage, Is.EqualTo(10));
            // No genes: completeness and contamination are not estimated.
            Assert.That(bins.Select(b => b.Completeness), Is.All.Null);
            Assert.That(bins.Select(b => b.Contamination), Is.All.Null);
            Assert.That(bins.Select(b => b.PredictedTaxonomy), Is.All.Empty);
        });
    }

    [Test]
    public void BinContigs_EmptyAndDefaults()
    {
        Assert.Multiple(() =>
        {
            Assert.That(MetagenomicsAnalyzer.BinContigs([]), Is.Empty);
            // Below MinContig / MinClusterSize (metabat2 -s 200000).
            Assert.That(MetagenomicsAnalyzer.BinContigs([("a", "ACGT", 5.0)]), Is.Empty);
            Assert.That(MetagenomicsAnalyzer.BinContigs(BothStrands()), Is.Empty);
        });
    }

    [Test]
    public void BinContigs_InvalidInput_Throws()
    {
        var one = new[] { ("a", "ACGT", 1.0) };

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => MetagenomicsAnalyzer.BinContigs(null!));
            Assert.Throws<ArgumentNullException>(() => MetagenomicsAnalyzer.BinContigs([("a", null!, 1.0)]));
            Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.BinContigs([one[0], one[0]]));
            Assert.Throws<ArgumentOutOfRangeException>(() => MetagenomicsAnalyzer.BinContigs(one, MinBin(-1)));
            Assert.Throws<ArgumentOutOfRangeException>(() => MetagenomicsAnalyzer.BinContigs([("a", "ACGT", -1.0)]));
            Assert.Throws<ArgumentOutOfRangeException>(() => MetagenomicsAnalyzer.BinContigs([("a", "ACGT", double.NaN)]));
        });
    }

    /// <summary>
    /// Community of two genomes, four samples, plus a 999 bp and a low-depth contig, with its depth table in the
    /// layout of jgi_summarize_bam_contig_depths.
    /// </summary>
    [Test]
    public void DepthFileAndUnbinnedOutput_MatchReferenceBinary()
    {
        var contigs = Community(9, [30, 30], FourSamples, MixedLengths);
        var rng = new Lcg(3);
        contigs.Add(new("tiny", GenomeContig(rng, 0, 999), [10, 40, 5, 22]));
        contigs.Add(new("faint", GenomeContig(rng, 0, 4000), [0.5, 0.2, 0.9, 0.1]));
        var text = new System.Text.StringBuilder("contigName\tcontigLen\ttotalAvgDepth");
        for (int s = 0; s < 4; s++)
            text.Append($"\ts{s}.bam\ts{s}.bam-var");
        text.Append('\n');
        foreach (var c in contigs)
        {
            text.Append(string.Create(System.Globalization.CultureInfo.InvariantCulture, $"{c.ContigId}\t{c.Sequence.Length}\t{c.MeanDepths.Sum()}"));
            foreach (double mean in c.MeanDepths)
                text.Append(string.Create(System.Globalization.CultureInfo.InvariantCulture, $"\t{mean:R}\t{2 * mean:R}"));
            text.Append('\n');
        }

        var table = MetagenomicsAnalyzer.ParseMetaBatDepthTable(new StringReader(text.ToString()));
        var records = MetagenomicsAnalyzer.ToMetaBatContigs(contigs.Select(c => (c.ContigId + " len=1", c.Sequence)), table);
        var binning = MetagenomicsAnalyzer.BinContigsMetaBat2WithUnbinned(records, MinBin(20000));

        int[] inBin = [0, 1, 2, 3, 5, 6, 7, 8, 10, 11, 12, 13, 15, 16, 17, 18, 20, 21, 22, 23, 25, 26, 27, 28];
        int[] left = [4, 9, 14, 19, 24, 29];
        static string Name(string id) => id.Split(' ')[0];
        Assert.Multiple(() =>
        {
            Assert.That(table.SampleNames, Is.EqualTo(new[] { "s0.bam", "s1.bam", "s2.bam", "s3.bam" }));
            Assert.That(table.Rows, Has.Count.EqualTo(62));
            Assert.That(table.Rows[0].DepthVariances![1], Is.EqualTo(2 * table.Rows[0].MeanDepths[1]));
            Assert.That(binning.Bins.Select(b => string.Join(" ", b.ContigIds.Select(Name).Order(StringComparer.Ordinal))),
                Is.EqualTo(new[] { Join(Ids(0, inBin)), Join(Ids(1, inBin)) }));
            Assert.That(binning.Unbinned.Select(Name), Is.EqualTo(Ids(0, left).Concat(Ids(1, left))));
            Assert.That(binning.TooShort.Select(Name), Is.EqualTo(new[] { "tiny" }));
            Assert.That(binning.LowDepth.Select(Name), Is.EqualTo(new[] { "faint" }));
        });
    }

    [Test]
    public void ParseMetaBatDepthTable_MeanOnlyAndMissingContigs()
    {
        var table = MetagenomicsAnalyzer.ParseMetaBatDepthTable(
            new StringReader("contigName\ts0\ts1\r\nc1 extra\t2.5\t0\r\nc3\t1e1\t4\t"), meanOnly: true);
        var contigs = MetagenomicsAnalyzer.ToMetaBatContigs([("c3", "ACGT"), ("c2", "ACGT"), ("c1", "ACGT")], table);

        Assert.Multiple(() =>
        {
            Assert.That(table.Rows.Select(r => r.ContigId), Is.EqualTo(new[] { "c1", "c3" }));
            Assert.That(table.Rows[0].MeanDepths, Is.EqualTo(new[] { 2.5, 0 }));
            Assert.That(table.Rows[0].DepthVariances, Is.Null);
            // Assembly order; c2 has no depth line.
            Assert.That(contigs.Select(c => c.ContigId), Is.EqualTo(new[] { "c3", "c1" }));
            Assert.That(contigs[0].MeanDepths, Is.EqualTo(new[] { 10.0, 4 }));
        });
    }

    [TestCase("contigName\tcontigLen\ttotalAvgDepth\ta\ta-var\n", TestName = "no data line")]
    [TestCase("h\nc\t10\t1\t1\n", TestName = "unpaired variance column")]
    [TestCase("h\nc\t10\t1\t1\t1\nd\t10\t1\n", TestName = "other column count")]
    [TestCase("h\nc\t10\t1\t-1\t1\n", TestName = "negative depth")]
    [TestCase("h\nc\t10\t1\tx\t1\n", TestName = "not a number")]
    [TestCase("h\nc\t10\t1\t1\t1\nc\t10\t1\t1\t1\n", TestName = "repeated contig")]
    public void ParseMetaBatDepthTable_Malformed_Throws(string text)
        => Assert.Throws<FormatException>(() => MetagenomicsAnalyzer.ParseMetaBatDepthTable(new StringReader(text)));

    [Test]
    public void AssignBinQuality_FillsCheckMEstimatesFromTheBinsGenes()
    {
        const string uS8 =
            "MSMQDPIADMLTRIRNGQAANKAAVTMPSSKLKVAIANVLKEEGYIEDFKVEGDTKPELELTLKYFQGKAVVESIQRVSRPGLRIYKRKDELPKVMAGLGI" +
            "AVVSTSKGVMTDRAARQAGLGGEIICYVA";
        var bins = MetagenomicsAnalyzer.BinContigs([("long", GenomeContig(new Lcg(1), 0, 250_000), 5.0)]);
        var hmms = MetagenomicsAnalyzer.LoadBundledRibosomalMarkerHmms();
        var sets = MetagenomicsAnalyzer.BundledRibosomalMarkerSets();

        var assessed = MetagenomicsAnalyzer.AssignBinQuality(
            bins, [("long", "long_1", uS8), ("long", "long_7", uS8), ("other", "other_1", uS8)], sets, hmms).Single();

        // uS8 is one of the 9 single-marker sets, found twice on non-adjacent genes of the bin.
        Assert.Multiple(() =>
        {
            Assert.That(assessed.Completeness, Is.EqualTo(100.0 / 9).Within(1e-12));
            Assert.That(assessed.Contamination, Is.EqualTo(100.0 / 9).Within(1e-12));
            Assert.That(assessed.ContigIds, Is.EqualTo(bins.Single().ContigIds));
            Assert.That(MetagenomicsAnalyzer.AssignBinQuality(bins, [], sets, hmms).Single().Completeness, Is.Zero);
        });
    }
}
