using NUnit.Framework;
using Seqeron.Genomics.Metagenomics;
using Contig = Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.ConcoctContig;
using Options = Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.ConcoctOptions;

namespace Seqeron.Genomics.Tests.Unit.Metagenomics;

/// <summary>
/// META-BIN-001. BinContigsConcoct (port of CONCOCT 1.1.0, Alneberg et al. 2014). Expected clusterings and PCA values:
/// output of the <c>concoct</c> 1.1.0 command (bioconda build, scikit-learn 1.1.3) on the same contigs,
/// <c>tools/review/oracles/B17/concoct_oracle.py ... fixture</c>; that script also runs the broad differential check.
/// </summary>
[TestFixture]
public class MetagenomicsAnalyzer_Concoct_Tests
{
    // 18 contigs of three genomes from the Park-Miller generator, mirrored in the oracle.
    private static List<Contig> Fixture(bool coverage = true)
    {
        int[][] weights = [[35, 15, 15, 35], [15, 35, 35, 15], [40, 30, 15, 15]];
        int[][] depth = [[30, 5], [8, 40], [20, 20]];
        long state = 1;
        var contigs = new List<Contig>();
        for (int i = 0; i < 18; i++)
        {
            int genome = i % 3;
            var bases = new char[1100 + 150 * i];
            for (int j = 0; j < bases.Length; j++)
            {
                state = state * 48271 % 2147483647;
                long roll = state % 100;
                int total = 0, b = 0;
                while (roll >= (total += weights[genome][b])) b++;
                bases[j] = "ACGT"[b];
            }

            contigs.Add(new Contig($"c{i}", new string(bases),
                coverage ? [depth[genome][0] + i % 4, depth[genome][1] + i % 5] : null));
        }

        return contigs;
    }

    private static int[] Labels(MetagenomicsAnalyzer.ConcoctBinning binning) =>
        binning.Assignments.Select(a => a.ClusterId).ToArray();

    [Test]
    public void Defaults_MatchReference()
    {
        var binning = MetagenomicsAnalyzer.BinContigsConcoct(Fixture());

        Assert.Multiple(() =>
        {
            Assert.That(Labels(binning), Is.EqualTo(new[] { 2, 3, 1, 1, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1 }));
            Assert.That(binning.TransformedData, Has.Count.EqualTo(18));
            Assert.That(binning.TransformedData[0], Has.Length.EqualTo(5)); // 90 % of the variance
            Assert.That(binning.TransformedData[0].Take(3),
                Is.EqualTo(new[] { -8.26001466, -2.28350475, 1.08207031 }).Within(1e-7));
            Assert.That(binning.Bins.Select(b => b.BinId), Is.EqualTo(new[] { "bin.0", "bin.1", "bin.2", "bin.3" }));
            Assert.That(binning.Bins[1].ContigIds, Has.Count.EqualTo(15));
            Assert.That(binning.TooShort, Is.Empty);
            Assert.That(binning.NoCoverage, Is.Empty);
        });
    }

    [Test]
    public void ThreeClusters_RecoverTheGenomes_AsReference()
    {
        var binning = MetagenomicsAnalyzer.BinContigsConcoct(Fixture(), new Options { Clusters = 3 });

        Assert.That(Labels(binning), Is.EqualTo(Enumerable.Range(0, 18).Select(i => i % 3).ToArray()));
    }

    [Test]
    public void CompositionOnly_MatchesReference()
    {
        var binning = MetagenomicsAnalyzer.BinContigsConcoct(Fixture(coverage: false), new Options { Clusters = 5 });

        Assert.Multiple(() =>
        {
            Assert.That(Labels(binning), Is.EqualTo(new[] { 1, 3, 0, 2, 3, 0, 2, 3, 0, 2, 3, 0, 2, 3, 0, 2, 3, 0 }));
            Assert.That(binning.TransformedData[0].Take(3),
                Is.EqualTo(new[] { -8.16836309, -2.24940658, 1.08024197 }).Within(1e-7));
        });
    }

    [Test]
    public void LengthThreshold_PcaPercentage_Seed_AndCoverageFlags_MatchReference()
    {
        var binning = MetagenomicsAnalyzer.BinContigsConcoct(Fixture(), new Options
        {
            Clusters = 6, LengthThreshold = 2000, TotalPercentagePca = 75, Seed = 7,
            NoCoverageNormalization = true, NoTotalCoverage = true,
        });

        Assert.Multiple(() =>
        {
            Assert.That(Labels(binning), Is.EqualTo(new[] { 0, 1, 1, 0, 1, 1, 0, 1, 1, 0, 1 }));
            Assert.That(binning.TransformedData[0], Has.Length.EqualTo(1));
            Assert.That(binning.TransformedData[0][0], Is.EqualTo(-10.5176425).Within(1e-6));
            // -l is exclusive: 2000 bp (c6) is not clustered.
            Assert.That(binning.TooShort, Is.EqualTo(new[] { "c0", "c1", "c2", "c3", "c4", "c5", "c6" }));
        });
    }

    [Test]
    public void ContigsWithoutCoverage_AreDroppedLikeTheInnerJoin()
    {
        var contigs = Fixture();
        contigs[4] = contigs[4] with { Coverage = null };

        var binning = MetagenomicsAnalyzer.BinContigsConcoct(contigs, new Options { Clusters = 3 });

        Assert.Multiple(() =>
        {
            Assert.That(binning.NoCoverage, Is.EqualTo(new[] { "c4" }));
            Assert.That(binning.Assignments, Has.Count.EqualTo(17));
        });
    }

    [Test]
    public void InvalidInput_Throws()
    {
        var contigs = Fixture();
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => MetagenomicsAnalyzer.BinContigsConcoct(null!));
            Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.BinContigsConcoct(contigs.Take(1)));
            Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.BinContigsConcoct(contigs.Append(contigs[0])));
            Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.BinContigsConcoct(
                contigs.Append(new Contig("x", contigs[0].Sequence, [1]))));
            Assert.Throws<ArgumentOutOfRangeException>(() => MetagenomicsAnalyzer.BinContigsConcoct(
                contigs.Append(new Contig("x", contigs[0].Sequence, [1, -1]))));
            Assert.Throws<ArgumentOutOfRangeException>(() =>
                MetagenomicsAnalyzer.BinContigsConcoct(contigs, new Options { Clusters = 0 }));
            Assert.Throws<ArgumentOutOfRangeException>(() =>
                MetagenomicsAnalyzer.BinContigsConcoct(contigs, new Options { TotalPercentagePca = 101 }));
            // All components need at least as many contigs as features (139 here).
            Assert.Throws<ArgumentException>(() =>
                MetagenomicsAnalyzer.BinContigsConcoct(contigs, new Options { TotalPercentagePca = 100 }));
        });
    }
}
