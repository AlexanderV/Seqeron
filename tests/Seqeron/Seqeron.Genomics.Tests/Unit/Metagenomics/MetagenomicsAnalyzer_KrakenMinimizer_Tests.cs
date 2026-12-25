using NUnit.Framework;
using Seqeron.Genomics.Metagenomics;
using Seqeron.Genomics.Phylogenetics;
using Options = Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.KrakenMinimizerOptions;

namespace Seqeron.Genomics.Tests.Unit.Metagenomics;

/// <summary>
/// Kraken 2 minimizer / spaced-seed mode. All expected values come from kraken2 2.1.3: the minimizers from its
/// <c>mmscanner.cc</c>, the calls from <c>build_db</c> + <c>kraken2</c>
/// (tools/review/oracles/B17/kraken_minimizer_oracle.py).
/// </summary>
[TestFixture]
public class MetagenomicsAnalyzer_KrakenMinimizer_Tests
{
    private const string Scanned = "ACGTGGCTAAGCTTACGGATCGNATGCCGTAAGGCTTACG";

    private const string RefA =
        "CAGAGTATGTATACCACTGGGTAGGATACGGCGGAGGGCACGTCAATACGGTTCAATGCCGGATCACAGTCTACACTGCTCACTCCAACCCCGGCCCCTGAGTCCGAGGAGAGGGTGCTT";

    private const string RefB =
        "CTACTGCATGCTCTTGTGGTTCATCTGCATGGAGAGGGTGGGCATGGGTGGGGGTGCTGGGGATCACAGTCTACACTGCTCACTCCAACCCCGGCCCCTGAGTCCGAGGAGAGGGTGCTT";

    private static TaxonomyTree Tree() => new(new[]
    {
        new TaxonNode(1, "root", "no rank", 1),
        new TaxonNode(2, "genus", "genus", 1),
        new TaxonNode(3, "species A", "species", 2),
        new TaxonNode(4, "species B", "species", 2),
    });

    [TestCase(10, 6, "111101", Options.DefaultToggleMask,
        "2672 2672 2672 2672 2672 624 2545 2545 2545 2545 2545 3168 3168 3168A 3168A 3168A 3168A 3168A 3168A 914A 914A 2400A 2400 2400 2400 2400 2416 2416 2672 2672 2672")]
    [TestCase(10, 6, "111101", 0UL,
        "434 593 593 624 147 147 147 147 147 624 419 419 419 419A 419A 419A 419A 419A 419A 914A 416A 416A 416 416 416 1456 163 147 147 147 147")]
    [TestCase(8, 8, "11111111", Options.DefaultToggleMask,
        "7079 28316 47728 31892 40741 10185 2546 49788 2545 10182 23305 31848 13744 36204 6710 6710A 6710A 6710A 6710A 6710A 6710A 6710A 6710A 14700 58800 31849 23306 27689 9713 2428 2684 10737 27685")]
    public void EnumerateKrakenMinimizers_MatchesMmscanner(int k, int l, string template, ulong toggle, string expected)
    {
        var options = new Options { K = k, L = l, SpacedSeedTemplate = template, ToggleMask = toggle };

        var actual = string.Join(" ", MetagenomicsAnalyzer.EnumerateKrakenMinimizers(Scanned, options)
            .Select(m => m.Minimizer + (m.IsAmbiguous ? "A" : "")));

        Assert.That(actual, Is.EqualTo(expected));
    }

    [Test]
    public void DefaultOptions_AreKraken2NucleotideDefaults()
    {
        var options = new Options();

        Assert.Multiple(() =>
        {
            Assert.That((options.K, options.L, options.MinimizerSpaces), Is.EqualTo((35, 31, 7)));
            Assert.That(options.EffectiveSeedTemplate, Is.EqualTo("1111111111111111101010101010101"));
        });
    }

    private static MetagenomicsAnalyzer.KrakenMinimizerDatabase Database() =>
        MetagenomicsAnalyzer.BuildKmerDatabase(new[] { (3, RefA), (4, RefB) }, Tree(), new Options());

    [Test]
    public void BuildKmerDatabase_MinimizersPerTaxon_MatchKraken2Inspect()
    {
        var counts = Database().Minimizers.Values.GroupBy(v => v).ToDictionary(g => g.Key, g => g.Count());

        Assert.That(counts, Is.EquivalentTo(new Dictionary<int, int> { [2] = 10, [3] = 19, [4] = 19 }));
    }

    private static readonly string[] Reads =
    {
        "CAGAGTATGTATACCACTGGGTAGGATACGGCGGAGGGCACGTCAATACG",
        "ACAGTCTACACTGCTCACTCCAACCCCGGCCCCTGAGTCCGAGGAGAGGG",
        "CTCTTGTGGTTCATCTGCATGGAGAGGGTGGGCATGGGTGGGGGTGCTGG",
        "GTAGGATACGGCGGAGGGCACGTCAATACGGTTCAATGCCCTACTGCATGCTCTTGTGGT",
        "CCCGTGATCTGGACCTCCCATCCACAGCTCATTGTACCGAGTGTAGAGAG",
        "CAGAGTATGTATACCACTGGGTAGGATACGGCGGAG",
        "ATACCACTGGGTAGGATACGNCGGAGGGCACGTCAATACGGTTCAATGCC",
    };

    private static List<(int Call, int C, int Q)> Classify(double confidence, int groups) =>
        MetagenomicsAnalyzer.ClassifyReads(Reads.Select((r, i) => ("r" + i, r)), Database(), Tree(), confidence, groups)
            .Select(c => (c.MatchedKmers == 0 ? 0 : c.TaxonId, c.MatchedKmers, c.TotalKmers))
            .ToList();

    [Test]
    public void ClassifyReads_Defaults_MatchKraken2()
    {
        Assert.That(Classify(0, 2), Is.EqualTo(new[]
        {
            (3, 16, 16), (2, 16, 16), (4, 16, 16), (3, 6, 26), (0, 0, 16), (0, 0, 2), (0, 0, 16),
        }));
    }

    [TestCase(0.6, 2)] // confidence: 6 of 26 k-mers never reach 60%
    [TestCase(0.0, 3)] // minimum hit groups voids the two-taxon read
    public void ClassifyReads_ConfidenceAndHitGroups_MatchKraken2(double confidence, int groups)
    {
        Assert.That(Classify(confidence, groups), Is.EqualTo(new[]
        {
            (3, 16, 16), (2, 16, 16), (4, 16, 16), (0, 0, 26), (0, 0, 16), (0, 0, 2), (0, 0, 16),
        }));
    }

    [Test]
    public void ClassifyReadPairs_MatchesKraken2Paired()
    {
        var pairs = new[]
        {
            ("p0", Reads[0], "TCCTCGGACTCAGGGGCCGGGGTTGGAGTGAGCAGTGTAGACTGTGATCC"),
            ("p1", "CAGAGTATGTATACCACTGGGTAGGATACGGCGGAGGGCA", "CTACTGCATGCTCTTGTGGTTCATCTGCATGGAGAGGGTG"),
        };

        var calls = MetagenomicsAnalyzer.ClassifyReadPairs(pairs, Database(), Tree())
            .Select(c => (c.TaxonId, c.MatchedKmers, c.TotalKmers));

        Assert.That(calls, Is.EqualTo(new[] { (3, 16, 32), (2, 12, 12) }));
    }

    [Test]
    public void KrakenMinimizerDatabase_LmerTextRoundTrips()
    {
        var database = Database();

        Assert.That(database.Minimizers.Keys.Select(m =>
                MetagenomicsAnalyzer.KrakenMinimizerDatabase.EncodeLmer(
                    MetagenomicsAnalyzer.KrakenMinimizerDatabase.DecodeLmer(m, 31))),
            Is.EqualTo(database.Minimizers.Keys));
    }

    [Test]
    public void InvalidParameters_Throw()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(
                () => MetagenomicsAnalyzer.EnumerateKrakenMinimizers("A", new Options { L = 32, K = 35 }));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => MetagenomicsAnalyzer.EnumerateKrakenMinimizers("A", new Options { K = 30 }));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => MetagenomicsAnalyzer.EnumerateKrakenMinimizers("A", new Options { K = 15, L = 12 }));
            Assert.Throws<ArgumentException>(
                () => MetagenomicsAnalyzer.EnumerateKrakenMinimizers("A", new Options { SpacedSeedTemplate = "11" }));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => MetagenomicsAnalyzer.ClassifyReads(Array.Empty<(string, string)>(), Database(), Tree(), 2));
        });
    }
}
