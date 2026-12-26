using Seqeron.Genomics.Metagenomics;

namespace Seqeron.Genomics.Tests.Unit.Metagenomics;

/// <summary>
/// Bin taxonomy by BAT's weighted-LCA vote (CAT_pack <c>tax.py</c> <c>find_weighted_LCA</c>), META-BIN-001.
/// Differential check against that code: tools/review/oracles/B17/bin_taxonomy_oracle.py.
/// </summary>
[TestFixture]
public class MetagenomicsAnalyzer_BinTaxonomy_Tests
{
    // root(1) - Bacteria(2) - { G1(3) - { s1(5), s2(6) }, G2(4) - s3(7) }
    private static readonly TaxonomyTree Tree = new(new[]
    {
        new TaxonNode(1, "root", "no rank", 1),
        new TaxonNode(2, "Bacteria", "superkingdom", 1),
        new TaxonNode(3, "G1", "genus", 2),
        new TaxonNode(4, "G2", "genus", 2),
        new TaxonNode(5, "s1", "species", 3),
        new TaxonNode(6, "s2", "species", 3),
        new TaxonNode(7, "s3", "species", 4),
    });

    [Test]
    public void VoteBinTaxonomy_DefaultSupport_ReportsDeepestTaxaAboveCutoff()
    {
        // total 100, cutoff floor(30) = 30: s1 40 > 30, s3 35 > 30, s2 25 not; G1 (65) is an ancestor of s1.
        var result = MetagenomicsAnalyzer.VoteBinTaxonomy(
            new[] { (5, 40L), (6, 25L), (7, 35L), (7, 0L) }, Tree);

        Assert.Multiple(() =>
        {
            Assert.That(result.Select(a => a.TaxonId), Is.EqualTo(new[] { 5, 7 }));
            Assert.That(result.Select(a => a.Support), Is.EqualTo(new[] { 0.40, 0.35 }).Within(1e-15));
            Assert.That(result[0].Lineage, Is.EqualTo("Bacteria;G1;s1"));
        });
    }

    [TestCase(0.5, 3, 0.65)] // species all <= 50, genus G1 65 > 50
    [TestCase(0.7, 2, 1.0)]  // only Bacteria exceeds 70
    public void VoteBinTaxonomy_HigherSupport_MovesUpTheLineage(double f, int taxon, double support)
    {
        var result = MetagenomicsAnalyzer.VoteBinTaxonomy(new[] { (5, 40L), (6, 25L), (7, 35L) }, Tree, f);

        Assert.That(result, Has.Count.EqualTo(1));
        Assert.That(result[0].TaxonId, Is.EqualTo(taxon));
        Assert.That(result[0].Support, Is.EqualTo(support).Within(1e-15));
    }

    [Test]
    public void VoteBinTaxonomy_SupportEqualToCutoff_DoesNotQualify()
    {
        // total 10, floor(0.3 * 10) = 3: a support of exactly 3 is not enough (strictly greater, as CAT_pack).
        var result = MetagenomicsAnalyzer.VoteBinTaxonomy(new[] { (5, 3L), (7, 7L) }, Tree);

        Assert.That(result.Select(a => a.TaxonId), Is.EqualTo(new[] { 7 }));
    }

    [Test]
    public void VoteBinTaxonomy_NoVotes_IsEmpty_AndInvalidSupportThrows()
    {
        Assert.That(MetagenomicsAnalyzer.VoteBinTaxonomy(Array.Empty<(int, long)>(), Tree), Is.Empty);
        foreach (double f in new[] { -0.1, 1.0, double.NaN })
            Assert.Throws<ArgumentOutOfRangeException>(() =>
                MetagenomicsAnalyzer.VoteBinTaxonomy(new[] { (5, 1L) }, Tree, f));
    }

    private static MetagenomicsAnalyzer.GenomeBin Bin(string id, params string[] contigIds)
        => new(id, contigIds, 0, 0, 0, 0, 0, "");

    [Test]
    public void AssignBinTaxonomy_ClassifiesContigsAndVotes()
    {
        const int k = 8;
        const string refS1 = "ACGTTGCAAGGCTTACGATCGGATCCTAGA";
        const string refS3 = "TTTTCCCCAAAAGGGGTTTTCCACACACAC";
        var database = MetagenomicsAnalyzer.BuildKmerDatabase(new[] { (5, refS1), (7, refS3) }, Tree, k);
        var contigs = new[] { ("a", refS1), ("b", refS1[..20]), ("c", refS3[..12]), ("d", "GAGAGAGAGAGAGAGA") };

        var bins = MetagenomicsAnalyzer.AssignBinTaxonomy(
            new[] { Bin("bin.1", "a", "b", "c", "d"), Bin("bin.2", "d") }, contigs, database, Tree, k);

        // votes: a 23 k-mers and b 13 for s1 (36/41), c 5 for s3 (5/41 <= 0.3); d has no hit.
        Assert.That(bins.Select(b => b.PredictedTaxonomy), Is.EqualTo(new[] { "Bacteria;G1;s1", "" }));
    }

    [Test]
    public void AssignBinTaxonomy_UnknownOrDuplicateContig_Throws()
    {
        var database = new Dictionary<string, int>();
        Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.AssignBinTaxonomy(
            new[] { Bin("bin.1", "x") }, Array.Empty<(string, string)>(), database, Tree));
        Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.AssignBinTaxonomy(
            new[] { Bin("bin.1", "x") }, new[] { ("x", "A"), ("x", "C") }, database, Tree));
    }

    [Test]
    public void AssignBinTaxonomy_MinimizerDatabase_VotesOverTheMinimizerClassification()
    {
        var random = new Random(5);
        string Sequence(int length) => new(Enumerable.Range(0, length).Select(_ => "ACGT"[random.Next(4)]).ToArray());
        string s1 = Sequence(600), s3 = Sequence(600);
        var options = new MetagenomicsAnalyzer.KrakenMinimizerOptions { K = 20, L = 12, MinimizerSpaces = 2 };
        var database = MetagenomicsAnalyzer.BuildKmerDatabase(new[] { (5, s1), (7, s3) }, Tree, options);
        var contigs = new[] { ("a", s1[..400]), ("b", s1[300..]), ("c", s3[..100]) };

        var bins = MetagenomicsAnalyzer.AssignBinTaxonomy(new[] { Bin("bin.1", "a", "b", "c") }, contigs, database, Tree);

        var votes = MetagenomicsAnalyzer.ClassifyReads(contigs, database, Tree).Select(c => (c.TaxonId, (long)c.RtlScore)).ToList();
        Assert.Multiple(() =>
        {
            Assert.That(bins.Single().PredictedTaxonomy,
                Is.EqualTo(string.Join(" | ", MetagenomicsAnalyzer.VoteBinTaxonomy(votes, Tree).Select(v => v.Lineage))));
            Assert.That(bins.Single().PredictedTaxonomy, Is.EqualTo("Bacteria;G1;s1"));
        });
    }

    [Test]
    public void ExpectedValue_DatabaseLongerThanInt32_DoesNotOverflow()
    {
        // E = K m n exp(-lambda S), ungapped BLOSUM62 K = 0.134, lambda = 0.3176 (NCBI blast_stat.c).
        const long n = 3_000_000_000L;
        double expected = 0.134 * 3 * n * Math.Exp(-0.3176 * 33);

        Assert.That(MetagenomicsAnalyzer.ExpectedValue(33, 3, n), Is.EqualTo(expected).Within(expected * 1e-12));
        Assert.That(MetagenomicsAnalyzer.ExpectedValue(33, 3, 1000),
            Is.EqualTo(MetagenomicsAnalyzer.ExpectedValue(33, 3, 1000L)));
    }

    /// <summary>The Kraken loops count through KmerAnalyzer; per-window definition as the reference.</summary>
    [Test]
    public void KrakenDatabaseAndClassification_MatchPerWindowDefinition()
    {
        var random = new Random(41);
        const string alphabet = "ACGTACGTACGTacgtNRU-";
        string Sequence(int length) => new(Enumerable.Range(0, length).Select(_ => alphabet[random.Next(alphabet.Length)]).ToArray());
        static IEnumerable<string> Canonical(string s, int k)
        {
            string u = s.ToUpperInvariant();
            for (int i = 0; i + k <= u.Length; i++)
            {
                string w = u.Substring(i, k);
                if (!w.All("ACGT".Contains))
                    continue;
                string rc = new(w.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
                yield return string.CompareOrdinal(w, rc) <= 0 ? w : rc;
            }
        }

        for (int trial = 0; trial < 200; trial++)
        {
            int k = 1 + trial % 5;
            var references = new[] { (5, Sequence(random.Next(60))), (6, Sequence(random.Next(60))), (7, Sequence(random.Next(60))) };
            var expected = new Dictionary<string, int>();
            foreach (var (taxon, s) in references)
                foreach (var kmer in Canonical(s, k))
                    expected[kmer] = expected.TryGetValue(kmer, out int t) ? Tree.Lca(t, taxon) : taxon;

            var database = MetagenomicsAnalyzer.BuildKmerDatabase(references, Tree, k);
            Assert.That(database.ToList(), Is.EqualTo(expected.ToList()), "same entries in the same order");

            string read = Sequence(random.Next(80));
            var result = MetagenomicsAnalyzer.ClassifyReads(new[] { ("r", read) }, database, Tree, k).Single();
            var windows = Canonical(read, k).ToList();
            Assert.That(result.TotalKmers, Is.EqualTo(windows.Count));
            Assert.That(result.MatchedKmers, Is.EqualTo(windows.Count(w =>
                database.TryGetValue(w, out int t) && Tree.IsAncestorOf(result.TaxonId, t))));
        }
    }
}
