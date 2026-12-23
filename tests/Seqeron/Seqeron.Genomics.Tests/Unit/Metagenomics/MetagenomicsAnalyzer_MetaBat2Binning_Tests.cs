using NUnit.Framework;
using Seqeron.Genomics.Core;
using Seqeron.Genomics.Metagenomics;

namespace Seqeron.Genomics.Tests.Unit.Metagenomics;

/// <summary>
/// META-BIN-001. BinContigsMetaBat2 (port of MetaBAT 2.15, Kang et al. 2019) and the sourced properties of the
/// default binner's TETRA signature distance. Expected values: <c>tools/review/oracles/B17/binning_oracle.py</c>
/// (same deterministic generator; partitions from the <c>metabat2</c> 2.15 binary). The broad differential check
/// is <c>tools/review/oracles/B17/metabat2_oracle.py</c>.
/// </summary>
[TestFixture]
public class MetagenomicsAnalyzer_MetaBat2Binning_Tests
{
    /// <summary>MINSTD generator, mirrored in the oracle.</summary>
    private sealed class Lcg(long seed)
    {
        private long _x = seed;

        public int Next(int n)
        {
            _x = _x * 48271 % 2147483647;
            return (int)(_x % n);
        }
    }

    private static string GenomeContig(Lcg rng, int genome, int length)
    {
        var chars = new char[length];
        int previous = 0;
        for (int i = 0; i < length; i++)
        {
            int r = rng.Next(10);
            previous = r < 5 ? (previous + genome + 1) % 4 : rng.Next(4);
            chars[i] = "ACGT"[previous];
        }

        return new string(chars);
    }

    private static string SkewedContig(Lcg rng, int[] perMille, int length)
    {
        var chars = new char[length];
        for (int k = 0; k < length; k++)
        {
            int r = rng.Next(1000), i = 0;
            while (r >= perMille[i]) r -= perMille[i++];
            chars[k] = "ACGT"[i];
        }

        return new string(chars);
    }

    private static List<MetagenomicsAnalyzer.MetaBatContig> Community(
        long seed, int[] sizes, double[][] depths, int[] lengths)
    {
        var rng = new Lcg(seed);
        var contigs = new List<MetagenomicsAnalyzer.MetaBatContig>();
        for (int g = 0; g < sizes.Length; g++)
        {
            for (int i = 0; i < sizes[g]; i++)
            {
                string sequence = GenomeContig(rng, g, lengths[i % lengths.Length]);
                var mean = depths[g].Select(d => d * (95 + rng.Next(11)) / 100).ToArray();
                contigs.Add(new($"g{g}_{i}", sequence, mean));
            }
        }

        return contigs;
    }

    private static string[] Partition(IEnumerable<MetagenomicsAnalyzer.GenomeBin> bins)
        => bins.Select(b => string.Join(" ", b.ContigIds.Order(StringComparer.Ordinal))).Order(StringComparer.Ordinal).ToArray();

    private static string[] Ids(int genome, IEnumerable<int> indices)
        => indices.Select(i => $"g{genome}_{i}").ToArray();

    private static string Join(string[] ids) => string.Join(" ", ids.Order(StringComparer.Ordinal));

    [Test]
    public void MetaBat2_CompositionOnly_MatchesReferenceBinary()
    {
        var contigs = Community(5, [8, 8, 8], [[], [], []], [3000, 6000, 12000]);

        var bins = MetagenomicsAnalyzer.BinContigsMetaBat2(
            contigs, new MetagenomicsAnalyzer.MetaBat2Options { MinClusterSize = 50000 });

        Assert.That(Partition(bins), Is.EqualTo(new[]
        {
            Join(Ids(0, Enumerable.Range(0, 8))),
            Join(Ids(1, Enumerable.Range(0, 8))),
        }), "metabat2 2.15 leaves genome 2 unbinned");
    }

    [Test]
    public void MetaBat2_FourSamples_MatchesReferenceBinary()
    {
        var contigs = Community(9, [30, 30], [[10, 40, 5, 22], [60, 8, 30, 3]], [3000, 5000, 4000, 6000, 1800]);

        var bins = MetagenomicsAnalyzer.BinContigsMetaBat2(
            contigs, new MetagenomicsAnalyzer.MetaBat2Options { MinClusterSize = 20000 });

        int[] genome0 = [0, 1, 2, 3, 5, 6, 7, 8, 10, 11, 12, 13, 15, 16, 17, 18, 20, 21, 22, 23, 25, 26, 27, 28];
        int[] genome1 = genome0;
        Assert.That(Partition(bins), Is.EqualTo(new[] { Join(Ids(0, genome0)), Join(Ids(1, genome1)) }));
        Assert.That(bins[0].Coverage, Is.EqualTo(contigs.Where(c => bins[0].ContigIds.Contains(c.ContigId))
            .Average(c => c.MeanDepths.Average())).Within(1e-12));
    }

    [Test]
    public void MetaBat2_WithoutDepths_SameSequences_MatchesReferenceBinary()
    {
        var contigs = Community(9, [30, 30], [[], []], [3000, 5000, 4000, 6000, 1800]);

        var bins = MetagenomicsAnalyzer.BinContigsMetaBat2(
            contigs, new MetagenomicsAnalyzer.MetaBat2Options { MinClusterSize = 20000 });

        Assert.That(Partition(bins), Is.EqualTo(new[]
        {
            Join(Ids(0, [0, 1, 2, 3, 6, 8, 10, 11, 12, 13, 15, 16, 18, 20, 21, 22, 23, 25, 26, 28])),
            Join(Ids(1, [0, 1, 2, 3, 5, 6, 7, 8, 10, 11, 12, 13, 15, 16, 17, 18, 20, 21, 22, 23, 25, 26, 27, 28])),
        }));
    }

    [Test]
    public void MetaBat2_DegenerateInputs()
    {
        var sequence = GenomeContig(new Lcg(1), 0, 250_000);

        Assert.That(MetagenomicsAnalyzer.BinContigsMetaBat2([]), Is.Empty);
        // A single long contig is rescued into its own bin; a short one below MinClusterSize is not reported.
        var bins = MetagenomicsAnalyzer.BinContigsMetaBat2(
            [new("long", sequence, [5.0]), new("short", sequence[..3000], [5.0]), new("tiny", "ACGT", [5.0])]);
        Assert.That(Partition(bins).Single(), Does.Contain("long"));
        // Contigs without usable depth are left out (minCVSum).
        Assert.That(MetagenomicsAnalyzer.BinContigsMetaBat2([new("long", sequence, [0.5])]), Is.Empty);
    }

    [Test]
    public void MetaBat2_InvalidInput_Throws()
    {
        MetagenomicsAnalyzer.MetaBatContig C(string id, double[] depth, double[]? variance = null)
            => new(id, "ACGT", depth, variance);

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => MetagenomicsAnalyzer.BinContigsMetaBat2(null!));
            Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.BinContigsMetaBat2([C("a", [1]), C("a", [1])]));
            Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.BinContigsMetaBat2([C("a", [1]), C("b", [1, 2])]));
            Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.BinContigsMetaBat2([C("a", [1], [1]), C("b", [1])]));
            Assert.Throws<ArgumentOutOfRangeException>(() => MetagenomicsAnalyzer.BinContigsMetaBat2([C("a", [-1])]));
            Assert.Throws<ArgumentOutOfRangeException>(() => MetagenomicsAnalyzer.BinContigsMetaBat2([C("a", [double.NaN])]));
            Assert.Throws<ArgumentOutOfRangeException>(() => MetagenomicsAnalyzer.BinContigsMetaBat2(
                [], new MetagenomicsAnalyzer.MetaBat2Options { MinContig = 1000 }));
        });
    }

    [Test]
    public void TetraZScores_WordsDoNotBridgeAmbiguousSymbols_MatchesOracle()
    {
        string sequence = string.Concat(Enumerable.Repeat("ACGTTGCAAGGCTNNACGATCGATTTACGGGATCCATGCARTTAGGC", 3));
        string other = string.Concat(Enumerable.Repeat("AAGGCCTTACGGATCCGATCGTACGATCAGGCTTAACCGGTTGCAGT", 3));

        var z = MetagenomicsAnalyzer.CalculateTetranucleotideZScores(sequence);

        Assert.Multiple(() =>
        {
            Assert.That(z["ACGT"], Is.EqualTo(0.19230769230769248).Within(1e-12));
            Assert.That(z["GCAA"], Is.EqualTo(1.409614481698094).Within(1e-12));
            Assert.That(z["CCGG"], Is.EqualTo(-0.6818181818181818).Within(1e-12));
            Assert.That(z["TTAC"], Is.EqualTo(2.0).Within(1e-12));
            Assert.That(MetagenomicsAnalyzer.TetranucleotideZScoreCorrelation(sequence, other),
                Is.EqualTo(0.17136349662287012).Within(1e-12));
        });
    }

    [Test]
    public void BinContigs_ContigsOfOneGenomeOnBothStrands_StayTogether()
    {
        // Two genomes with equal GC; the former strand-specific 4-mer distance was 0.76 between the two
        // strands of one genome and 0.25 between the genomes (oracle), so it grouped by strand.
        var rng = new Lcg(21);
        var contigs = new List<(string ContigId, string Sequence, double Coverage)>();
        foreach (var (genome, weights) in new[] { ("a", new[] { 400, 200, 300, 100 }), ("b", new[] { 300, 100, 400, 200 }) })
        {
            for (int i = 0; i < 6; i++)
            {
                string sequence = SkewedContig(rng, weights, 4000);
                if (i % 2 == 1)
                    sequence = DnaSequence.GetReverseComplementString(sequence);
                contigs.Add(($"{genome}{i}", sequence, 10.0));
            }
        }

        var bins = MetagenomicsAnalyzer.BinContigs(contigs, numBins: 2, minBinSize: 0).ToList();

        Assert.That(Partition(bins), Is.EqualTo(new[] { "a0 a1 a2 a3 a4 a5", "b0 b1 b2 b3 b4 b5" }));
    }

    [Test]
    public void BinContigs_InvalidInput_Throws()
    {
        var one = new[] { ("a", "ACGT", 1.0) };

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => MetagenomicsAnalyzer.BinContigs(null!).ToList());
            Assert.Throws<ArgumentNullException>(() => MetagenomicsAnalyzer.BinContigs([("a", null!, 1.0)]).ToList());
            Assert.Throws<ArgumentOutOfRangeException>(() => MetagenomicsAnalyzer.BinContigs(one, numBins: 0).ToList());
            Assert.Throws<ArgumentOutOfRangeException>(() => MetagenomicsAnalyzer.BinContigs(one, minBinSize: -1).ToList());
            Assert.Throws<ArgumentOutOfRangeException>(() => MetagenomicsAnalyzer.BinContigs(one, expectedGenomeSize: 0).ToList());
            Assert.Throws<ArgumentOutOfRangeException>(() => MetagenomicsAnalyzer.BinContigs([("a", "ACGT", -1.0)]).ToList());
            Assert.Throws<ArgumentOutOfRangeException>(() => MetagenomicsAnalyzer.BinContigs([("a", "ACGT", double.NaN)]).ToList());
        });
    }
}
