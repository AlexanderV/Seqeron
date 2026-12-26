using Seqeron.Genomics.Metagenomics;

namespace Seqeron.Genomics.Tests.Unit.Metagenomics;

/// <summary>
/// Bracken re-estimation (META-PROF-001, B17 A1-15). Expected values are the output of the unmodified
/// jenniferlu717/Bracken programs (kmer2read_distr, generate_kmer_distribution.py, est_abundance.py) on the same
/// inputs; the random-case cross-check is tools/review/oracles/B17/bracken_oracle.py.
/// </summary>
[TestFixture]
public class MetagenomicsAnalyzer_Bracken_Tests
{
    private static TaxonomyTree Tree() => new(new[]
    {
        new TaxonNode(1, "root", "no rank", 1),
        new TaxonNode(2, "Bacteria", "superkingdom", 1),
        new TaxonNode(10, "G", "genus", 2),
        new TaxonNode(100, "A", "species", 10),
        new TaxonNode(101, "B", "species", 10),
    });

    private static readonly MetagenomicsAnalyzer.BrackenKmerDistributionEntry[] Distribution =
    {
        new(10, 100, 20, 100), new(10, 101, 40, 100), new(100, 100, 80, 100), new(101, 101, 60, 100),
    };

    private static readonly Dictionary<int, long> Reads = new() { [10] = 100, [100] = 30, [101] = 10 };

    [Test]
    public void BuildBrackenKmerDistribution_MatchesKmer2ReadDistr()
    {
        var tree = Tree();
        var references = new[] { (100, "ACGGTCAGGCATAC"), (101, "ACGGTCAGTTGCAA") };
        var database = MetagenomicsAnalyzer.BuildKmerDatabase(references, tree, 4);

        var distribution = MetagenomicsAnalyzer.BuildBrackenKmerDistribution(references, database, tree, 4, 6);

        Assert.That(distribution, Is.EqualTo(new MetagenomicsAnalyzer.BrackenKmerDistributionEntry[]
        {
            new(10, 100, 3, 9), new(10, 101, 3, 9), new(100, 100, 6, 9), new(101, 101, 6, 9),
        }));
    }

    // Genus reads: P(A) ∝ 30/0.8, P(B) ∝ 10/0.6; P(genus | A) = 0.2, P(genus | B) = 0.4.
    [Test]
    public void EstimateBrackenAbundance_MatchesEstAbundance()
    {
        var result = MetagenomicsAnalyzer.EstimateBrackenAbundance(Reads, Tree(), Distribution);

        Assert.Multiple(() =>
        {
            Assert.That(result.Abundances.Select(a => (a.Name, a.TaxonId, a.KrakenAssignedReads, a.AddedReads, a.NewEstimatedReads)),
                Is.EqualTo(new[] { ("A", 100, 30L, 52L, 82L), ("B", 101, 10L, 47L, 57L) }));
            Assert.That(result.Abundances.Select(a => a.FractionTotalReads),
                Is.EqualTo(new[] { 82.0 / 140, 57.0 / 140 }).Within(1e-12));
            Assert.That(result.Report.Select(l => (l.Level, l.TaxonId, l.CladeReads, l.DirectReads)), Is.EqualTo(new[]
            {
                ("R", 1, 140L, 0L), ("D", 2, 140L, 0L), ("G", 10, 140L, 0L), ("S", 100, 82L, 82L), ("S", 101, 57L, 57L),
            }));
            Assert.That(result.DistributedReads, Is.EqualTo(100));
            Assert.That(result.UndistributedReads, Is.Zero);
        });
    }

    [Test]
    public void EstimateBrackenAbundance_ThresholdAndEstimatedLevel()
    {
        var tree = Tree();

        var strict = MetagenomicsAnalyzer.EstimateBrackenAbundance(Reads, tree, Distribution, "S", threshold: 11);
        var auto = MetagenomicsAnalyzer.EstimateBrackenAbundance(Reads, tree, Distribution, level: null);

        Assert.Multiple(() =>
        {
            Assert.That(strict.Abundances.Single().NewEstimatedReads, Is.EqualTo(130), "all genus reads go to A");
            Assert.That(strict.ReadsBelowThreshold, Is.EqualTo(10));
            Assert.That(auto.Level, Is.EqualTo("S"));
        });
    }

    [Test]
    public void ParseBrackenKmerDistribution_ReadsKmerDistribFile()
    {
        const string file = "mapped_taxid\tgenome_taxids:kmers_mapped:total_genome_kmers\n10\t100:20:100 101:40:100 \n0\t100:3:100\n";

        var entries = MetagenomicsAnalyzer.ParseBrackenKmerDistribution(new StringReader(file));

        Assert.That(entries, Is.EqualTo(new MetagenomicsAnalyzer.BrackenKmerDistributionEntry[]
        {
            new(10, 100, 20, 100), new(10, 101, 40, 100), new(0, 100, 3, 100),
        }));
    }

    [Test]
    public void Bracken_InvalidInput_Throws()
    {
        var tree = Tree();

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() =>
                MetagenomicsAnalyzer.EstimateBrackenAbundance(Reads, tree, Distribution, "X"));
            Assert.Throws<ArgumentException>(() =>
                MetagenomicsAnalyzer.EstimateBrackenAbundance(Reads, tree, Distribution, "S", threshold: 1000));
            Assert.Throws<ArgumentOutOfRangeException>(() => MetagenomicsAnalyzer.EstimateBrackenAbundance(
                new Dictionary<int, long> { [100] = -1 }, tree, Distribution));
            Assert.Throws<KeyNotFoundException>(() => MetagenomicsAnalyzer.EstimateBrackenAbundance(
                new Dictionary<int, long> { [999] = 1 }, tree, Distribution));
            Assert.Throws<ArgumentOutOfRangeException>(() => MetagenomicsAnalyzer.BuildBrackenKmerDistribution(
                new[] { (100, "ACGTACGT") }, new Dictionary<string, int>(), tree, 4, 3));
            Assert.Throws<FormatException>(() =>
                MetagenomicsAnalyzer.ParseBrackenKmerDistribution(new StringReader("h\n10 100:1:2\n")));
        });
    }

    // A value that does not fit its integer type is a malformed line, not an OverflowException (found by fuzzing).
    [TestCase("99999999999999999999\t100:3:100\n")]
    [TestCase("10\t2147483648:3:100\n")]
    [TestCase("10\t100:9223372036854775808:100\n")]
    [TestCase("10\t100:3:x\n")]
    public void ParseBrackenKmerDistribution_NumberOutOfRange_IsAFormatError(string line)
        => Assert.Throws<FormatException>(() => MetagenomicsAnalyzer.ParseBrackenKmerDistribution(new StringReader("h\n" + line)));
}
