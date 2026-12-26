using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.Infrastructure;
using Seqeron.Genomics.Metagenomics;
using static Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer;
using PhyloNode = Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.PhyloNode;

namespace Seqeron.Genomics.Tests.Properties;

/// <summary>
/// Invariants of the paths added in the B17 review, on seeded random inputs: binners (F60, F78, F79), CONCOCT cut-up /
/// merge (F88), Kraken confidence and pairs (F46), compositional transforms (F63), q-values and one-sided tests (F48,
/// F49), the blastp options (F95-F97), the nucleotide Karlin-Altschul block (F98) and MurmurHash3 fmix64.
/// </summary>
[TestFixture]
[Category("Property")]
public class MetagenomicsB17NewPathsProperties
{
    private static string Dna(Random random, int length, string alphabet = "ACGT")
        => new([.. Enumerable.Range(0, length).Select(_ => alphabet[random.Next(alphabet.Length)])]);

    private static void AssertPartition(IEnumerable<string> all, params IEnumerable<string>[] parts)
        => Assert.That(parts.SelectMany(p => p).Order(StringComparer.Ordinal),
            Is.EqualTo(all.Order(StringComparer.Ordinal)), "every contig is in exactly one output");

    // ---- binners ----

    private static List<(string Id, string Sequence, double[] Depth)> Community(int seed, int length)
    {
        var random = new Random(seed);
        var genomes = new[] { ("AAAACCGGTTTT", 40.0), ("ACCCGGGGCCGT", 8.0), ("ACACGTGTACGT", 100.0) };
        var contigs = genomes.SelectMany((g, k) => Enumerable.Range(0, 6).Select(i =>
            ($"g{k}_{i}", Dna(random, length + random.Next(500), g.Item1),
                new[] { g.Item2 + random.NextDouble(), g.Item2 / 3 + random.NextDouble() }))).ToList();
        contigs.Add(("tiny", Dna(random, 300), [1.0, 1.0]));
        return contigs;
    }

    /// <summary>Every contig is assigned to exactly one of: a cluster, too short, without coverage; the bins are the
    /// clusters of the assignment table; a fixed seed makes the run repeatable.</summary>
    [TestCase(1)]
    [TestCase(2)]
    public void Concoct_PartitionsTheContigs_AndRepeatsWithTheSameSeed(int seed)
    {
        var community = Community(seed, 3000);
        var contigs = community.Select(c => new ConcoctContig(c.Id, c.Sequence, c.Id == "g1_3" ? null : c.Depth)).ToList();
        var options = new ConcoctOptions { Clusters = 5, Seed = seed + 10 };

        var binning = BinContigsConcoct(contigs, options);
        var again = BinContigsConcoct(contigs, options);

        AssertPartition(contigs.Select(c => c.ContigId), binning.Assignments.Select(a => a.ContigId), binning.TooShort, binning.NoCoverage);
        Assert.That(binning.TooShort, Is.EqualTo(new[] { "tiny" }));
        Assert.That(binning.NoCoverage, Is.EqualTo(new[] { "g1_3" }));
        Assert.That(binning.Assignments.Select(a => a.ClusterId), Has.All.InRange(0, 4));
        Assert.That(binning.Bins.Sum(b => b.ContigIds.Count), Is.EqualTo(binning.Assignments.Count));
        Assert.That(again.Assignments, Is.EqualTo(binning.Assignments));
    }

    [TestCase(3)]
    [TestCase(4)]
    public void MaxBin_PartitionsTheContigs_AndKeepsBinStatisticsInRange(int seed)
    {
        var community = Community(seed, 40000);
        var contigs = community.Select(c => new MaxBinContig(c.Id, c.Sequence, c.Depth)).ToList();
        var hits = new[] { "M1", "M2", "M3" }.SelectMany(marker => Enumerable.Range(0, 3).Select(k =>
            new MaxBinMarkerHit($"g{k}_0_1_300_+", marker, 100, 1, 100))).ToList();

        var binning = BinContigsMaxBin(contigs, hits);

        AssertPartition(contigs.Select(c => c.ContigId), binning.Bins.SelectMany(b => b.Bin.ContigIds), binning.Unbinned, binning.TooShort);
        Assert.That(binning.TooShort, Is.EqualTo(new[] { "tiny" }));
        Assert.That(binning.Bins, Is.Not.Empty);
        foreach (var bin in binning.Bins)
        {
            Assert.That(bin.MarkerCompleteness, Is.InRange(0.0, 1.0));
            Assert.That(bin.GcPercent, Is.InRange(0.0, 100.0));
            Assert.That(bin.GenomeSize, Is.GreaterThanOrEqualTo(new MaxBinOptions().MinBinSize));
            Assert.That(bin.Abundance, Has.Count.EqualTo(2));
        }
    }

    [TestCase(5)]
    [TestCase(6)]
    public void MetaBat2_WithUnbinned_PartitionsTheContigs(int seed)
    {
        var community = Community(seed, 25000);
        var contigs = community.Select(c => new MetaBatContig(c.Id, c.Sequence, c.Depth)).ToList();

        var binning = BinContigsMetaBat2WithUnbinned(contigs);

        var binned = binning.Bins.SelectMany(b => b.ContigIds).ToList();
        AssertPartition(contigs.Select(c => c.ContigId),
            [.. binned, .. binning.LowDepth, .. binning.TooShort, .. binning.Unbinned]);
    }

    // ---- cut-up and merge ----

    /// <summary>The parts of a contig start every chunk − overlap bases, are its substrings and cover it completely; a
    /// clustering that puts all parts of a contig into one cluster merges back to that cluster without conflicts.</summary>
    [Test]
    public void CutUpThenMerge_CoversEveryContig_AndRestoresItsCluster()
    {
        var random = new Random(7);
        for (int trial = 0; trial < 200; trial++)
        {
            int chunk = random.Next(1, 40), overlap = random.Next(0, chunk);
            bool mergeLast = trial % 2 == 0;
            var contigs = Enumerable.Range(0, 3).Select(i => ($"k{i}", Dna(random, random.Next(1, 150)))).ToList();

            var chunks = CutUpContigs(contigs, chunk, overlap, mergeLast).ToList();

            foreach (var (id, sequence) in contigs)
            {
                var parts = chunks.Where(c => c.OriginalContigId == id).ToList();
                Assert.That(parts.Select(p => p.Part), Is.EqualTo(Enumerable.Range(0, parts.Count)));
                Assert.That(parts.Select(p => p.Sequence), Is.EqualTo(parts.Select(p => sequence.Substring(p.Start, p.Sequence.Length))));
                Assert.That(parts[0].Start, Is.Zero);
                Assert.That(parts.Zip(parts.Skip(1)).All(z => z.Second.Start == z.First.Start + chunk - overlap), Is.True);
                Assert.That(parts.Max(p => p.Start + p.Sequence.Length), Is.EqualTo(sequence.Length),
                    $"chunk={chunk} overlap={overlap} mergeLast={mergeLast} length={sequence.Length}");
            }

            var merged = MergeCutupClustering(chunks.Select(c => new ConcoctAssignment(c.ContigId, c.OriginalContigId[1] - '0')));
            Assert.That(merged.Conflicts, Is.Empty);
            Assert.That(merged.Assignments, Is.EqualTo(contigs.Select(c => new ConcoctAssignment(c.Item1, c.Item1[1] - '0'))));
        }
    }

    // ---- Kraken confidence and pairs ----

    private static readonly TaxonomyTree Tree = new(
    [
        new TaxonNode(1, "root", "root", 1), new TaxonNode(2, "Bacteria", "domain", 1),
        new TaxonNode(3, "Genus", "genus", 2), new TaxonNode(4, "A", "species", 3), new TaxonNode(5, "B", "species", 3),
    ]);

    /// <summary>A higher confidence threshold can only move a label towards the root or to unclassified (kraken2
    /// ResolveTree); the order of the two mates of a pair does not matter.</summary>
    [Test]
    public void KrakenClassification_ConfidenceIsMonotone_AndMatesAreSymmetric()
    {
        var random = new Random(8);
        string shared = Dna(random, 200), a = shared + Dna(random, 200), b = shared + Dna(random, 200);
        var database = BuildKmerDatabase([(4, a), (5, b)], Tree, 21);
        var reads = Enumerable.Range(0, 80).Select(i =>
        {
            string source = i % 2 == 0 ? a : b;
            string read = source.Substring(random.Next(source.Length - 100), 100);
            int cut = random.Next(101);
            return ($"r{i}", read[..cut] + Dna(random, 100 - cut));
        }).ToList();

        var previous = ClassifyReads(reads, database, Tree, 21, 0.0).ToList();
        foreach (double threshold in new[] { 0.1, 0.3, 0.6, 0.9, 1.0 })
        {
            var current = ClassifyReads(reads, database, Tree, 21, threshold).ToList();
            for (int i = 0; i < reads.Count; i++)
            {
                // Unclassified is reported as the root, an ancestor of every taxon.
                Assert.That(Tree.IsAncestorOf(current[i].TaxonId, previous[i].TaxonId), Is.True,
                    $"read {i} threshold {threshold}: {previous[i].TaxonId} -> {current[i].TaxonId}");
            }
            previous = current;
        }

        var pairs = Enumerable.Range(0, 40).Select(i => ($"p{i}", reads[2 * i].Item2, reads[2 * i + 1].Item2)).ToList();
        var forward = ClassifyReadPairs(pairs, database, Tree, 21, 0.2).Select(c => (c.TaxonId, c.MatchedKmers, c.Confidence));
        var swapped = ClassifyReadPairs(pairs.Select(p => (p.Item1, p.Item3, p.Item2)), database, Tree, 21, 0.2)
            .Select(c => (c.TaxonId, c.MatchedKmers, c.Confidence));
        Assert.That(swapped, Is.EqualTo(forward));
    }

    // ---- compositional transforms, q-values, one-sided tests ----

    [Test]
    public void TransformAbundances_TssSumsToOne_ClrSumsToZero_AndClrIgnoresTheSampleScale()
    {
        var random = new Random(9);
        for (int trial = 0; trial < 100; trial++)
        {
            var profiles = Enumerable.Range(0, 3).Select(_ => (IReadOnlyDictionary<string, double>)Enumerable
                .Range(0, 2 + random.Next(6)).ToDictionary(i => $"t{i}", _ => 0.5 + 100 * random.NextDouble())).ToList();

            foreach (var sample in TransformAbundances(profiles, AbundanceTransform.TotalSumScaling))
                Assert.That(sample.Values.Sum(), Is.EqualTo(1.0).Within(1e-9));

            var clr = TransformAbundances(profiles, AbundanceTransform.CentredLogRatio);
            foreach (var sample in clr)
                Assert.That(sample.Values.Sum(), Is.EqualTo(0.0).Within(1e-9));

            // Scale invariance needs every taxon present and no pseudocount.
            var taxa = profiles.SelectMany(p => p.Keys).Distinct().ToList();
            var full = (IReadOnlyDictionary<string, double>)taxa.ToDictionary(t => t, _ => 1 + random.NextDouble());
            var scaled = (IReadOnlyDictionary<string, double>)full.ToDictionary(p => p.Key, p => 37.5 * p.Value);
            var pair = TransformAbundances([full, scaled], AbundanceTransform.CentredLogRatio, 0);
            foreach (var t in taxa)
                Assert.That(pair[1][t], Is.EqualTo(pair[0][t]).Within(1e-9));
        }
    }

    /// <summary>Storey q = π0·BH with π0 in (0, 1], so q ≤ BH; the adjusted values are never below the raw p.</summary>
    [Test]
    public void PathwayEnrichment_QValueIsAtMostBhAdjustedPValue()
    {
        var random = new Random(10);
        var genes = Enumerable.Range(0, 300).Select(i => $"g{i}").ToList();
        for (int trial = 0; trial < 50; trial++)
        {
            var pathways = Enumerable.Range(0, 20).ToDictionary(i => $"P{i:D2}",
                _ => (IReadOnlyCollection<string>)genes.OrderBy(_ => random.Next()).Take(5 + random.Next(40)).ToList());
            var query = genes.OrderBy(_ => random.Next()).Take(30).ToList();

            foreach (var row in FindPathwayEnrichment(query, pathways))
            {
                Assert.That(row.AdjustedPValue, Is.InRange(row.PValue - 1e-12, 1.0));
                if (row.QValue is double q && !double.IsNaN(q))
                    Assert.That(q, Is.InRange(0.0, row.AdjustedPValue + 1e-12));
            }
        }
    }

    /// <summary>The two one-sided Welch p-values sum to 1; the two one-sided exact Mann-Whitney p-values sum to
    /// 1 + P(U = u) and so to at least 1.</summary>
    [Test]
    public void OneSidedTests_ComplementEachOther()
    {
        var random = new Random(11);
        for (int trial = 0; trial < 300; trial++)
        {
            var x = Enumerable.Range(0, 3 + random.Next(6)).Select(_ => random.NextDouble() * 10).ToArray();
            var y = Enumerable.Range(0, 3 + random.Next(6)).Select(_ => random.NextDouble() * 10 + trial % 3).ToArray();

            double welchLess = StatisticsHelper.WelchTTestPValue(x, y, TestAlternative.Less);
            double welchGreater = StatisticsHelper.WelchTTestPValue(x, y, TestAlternative.Greater);
            Assert.That(welchLess + welchGreater, Is.EqualTo(1.0).Within(1e-9));

            var less = MannWhitneyU(x, y, TestAlternative.Less);
            var greater = MannWhitneyU(x, y, TestAlternative.Greater);
            Assert.That(less.PValue + greater.PValue, Is.InRange(1.0 - 1e-12, 2.0));
            Assert.That(MannWhitneyU(y, x, TestAlternative.Greater).PValue, Is.EqualTo(less.PValue).Within(1e-12));
        }
    }

    // ---- UniFrac ----

    /// <summary>UniFrac is symmetric, zero between a sample and itself and at most 1 for the unweighted and normalised
    /// forms; a non-root node without a branch length is rejected (F80).</summary>
    [Test]
    public void UniFrac_IsSymmetricAndBounded_AndNeedsEveryBranchLength()
    {
        var random = new Random(15);
        PhyloNode Leaf(int i) => new() { Name = $"t{i}", BranchLength = 0.1 + random.NextDouble() };
        for (int trial = 0; trial < 100; trial++)
        {
            var clades = Enumerable.Range(0, 3).Select(c => new PhyloNode
            {
                BranchLength = random.NextDouble(), Left = Leaf(2 * c), Right = Leaf(2 * c + 1),
            }).ToArray();
            var tree = new PhyloNode
            {
                Left = new PhyloNode { BranchLength = random.NextDouble(), Left = clades[0], Right = clades[1] },
                Right = clades[2],
            };
            Dictionary<string, double> Sample() => Enumerable.Range(0, 6).Where(i => i == 0 || random.Next(2) == 0)
                .ToDictionary(i => $"t{i}", _ => (double)(1 + random.Next(50)));
            var a = Sample();
            var b = Sample();

            var ab = CalculateBetaDiversity("a", a, "b", b, tree);
            var ba = CalculateBetaDiversity("b", b, "a", a, tree);
            Assert.That(ab.UniFracDistance, Is.InRange(0.0, 1.0).And.EqualTo(ba.UniFracDistance).Within(1e-12));
            Assert.That(ab.NormalizedWeightedUniFracDistance, Is.InRange(0.0, 1.0 + 1e-12)
                .And.EqualTo(ba.NormalizedWeightedUniFracDistance).Within(1e-12));
            Assert.That(ab.WeightedUniFracDistance, Is.EqualTo(ba.WeightedUniFracDistance).Within(1e-12));
            Assert.That(CalculateBetaDiversity("a", a, "a", a, tree).UniFracDistance, Is.Zero);
        }

        var missing = new PhyloNode { Left = new PhyloNode { Name = "t0" }, Right = Leaf(1) };
        Assert.Throws<ArgumentException>(() => CalculateBetaDiversity(
            "a", new Dictionary<string, double> { ["t0"] = 1 }, "b", new Dictionary<string, double> { ["t1"] = 1 }, missing));
    }

    // ---- blastp options ----

    private const string Amino = "ACDEFGHIKLMNPQRSTVWY";

    /// <summary>For every option combination: a planted copy of the query is found, coordinates and alignment rows are
    /// consistent, E-values are within the limit and subjects are ordered by their best E-value. Without composition-based
    /// statistics the reported score is the BLOSUM62 11/1 score of the reported alignment.</summary>
    [Test]
    public void BlastProteinSearch_Options_KeepTheHspInvariants(
        [Values(false, true)] bool seg, [Values(false, true)] bool softMasking, [Values(false, true)] bool smithWaterman,
        [Values(BlastCompositionAdjustment.Mode.None, BlastCompositionAdjustment.Mode.Conditional)] BlastCompositionAdjustment.Mode mode)
    {
        var random = new Random(12);
        var options = new BlastProteinSearch.Options
        {
            SegFilterQuery = seg, SoftMasking = softMasking, SmithWatermanTraceback = smithWaterman,
            CompositionBasedStatistics = mode,
        };
        for (int trial = 0; trial < 4; trial++)
        {
            string query = Dna(random, 60, Amino) + new string('P', 15) + Dna(random, 60, Amino);
            var mutated = query.ToCharArray();
            for (int i = 0; i < 20; i++)
                mutated[random.Next(mutated.Length)] = Amino[random.Next(20)];
            string[] database = [Dna(random, 150, Amino), Dna(random, 20, Amino) + new string(mutated).Remove(30, 4), query];

            var hits = BlastProteinSearch.Search(query, database, options);

            Assert.That(hits.Select(h => h.SubjectIndex), Does.Contain(1).And.Contain(2));
            var best = hits.GroupBy(h => h.SubjectIndex).Select(g => g.Min(h => h.EValue)).ToList();
            Assert.That(best, Is.Ordered);
            foreach (var h in hits)
            {
                string subject = database[h.SubjectIndex];
                Assert.That(h.EValue, Is.InRange(0.0, options.MaxEValue));
                Assert.That(h.AlignedQuery.Replace("-", ""), Is.EqualTo(query[h.QueryStart..(h.QueryEnd + 1)]));
                Assert.That(h.AlignedSubject.Replace("-", ""), Is.EqualTo(subject[h.SubjectStart..(h.SubjectEnd + 1)]));
                Assert.That(h.Columns, Is.EqualTo(h.AlignedQuery.Length).And.EqualTo(h.AlignedSubject.Length));
                Assert.That(h.Identities, Is.LessThanOrEqualTo(h.Positives));
                if (mode == BlastCompositionAdjustment.Mode.None && (!seg || softMasking))
                    Assert.That(h.Score, Is.EqualTo(AlignmentScore(h.AlignedQuery, h.AlignedSubject)));
            }
        }
    }

    private static int AlignmentScore(string a, string b)
    {
        int score = 0;
        for (int i = 0; i < a.Length; i++)
        {
            if (a[i] != '-' && b[i] != '-') score += ProteinAligner.Score(a[i], b[i]);
            else
            {
                string row = a[i] == '-' ? a : b;
                score -= i > 0 && row[i - 1] == '-' ? 1 : 12;
            }
        }

        return score;
    }

    // ---- Karlin-Altschul block of a nucleotide query ----

    /// <summary>λ, K, H are positive and depend on the composition only (order of the letters, case and U/T do not
    /// matter); λ solves Σ p(s)·e^(λs) = 1 for the +2/−3 scores of an unambiguous query.</summary>
    [Test]
    public void KarlinNucleotideBlock_SolvesTheLambdaEquation_AndDependsOnCompositionOnly()
    {
        var random = new Random(13);
        for (int trial = 0; trial < 100; trial++)
        {
            string query = Dna(random, 20 + random.Next(200));
            var block = BlastUngappedKarlin.ComputeNucleotide(query, 2, -3);
            Assert.That(block, Is.Not.Null);
            var b = block!.Value;
            Assert.That(b.Lambda, Is.GreaterThan(0));
            Assert.That(b.K, Is.GreaterThan(0));
            Assert.That(b.H, Is.GreaterThan(0));
            // Against a uniform background each query base matches with probability 1/4.
            Assert.That(0.25 * Math.Exp(2 * b.Lambda) + 0.75 * Math.Exp(-3 * b.Lambda), Is.EqualTo(1.0).Within(1e-4));

            string shuffled = new([.. query.OrderBy(_ => random.Next())]);
            Assert.That(BlastUngappedKarlin.ComputeNucleotide(shuffled.ToLowerInvariant().Replace('t', 'u'), 2, -3), Is.EqualTo(block));
        }
    }

    // ---- MurmurHash3 fmix64 ----

    /// <summary>fmix64 is a bijection of 64-bit words: xor-shifts by 33 are involutions and both multipliers are odd, so
    /// the inverse built from the modular inverses restores every input.</summary>
    [Test]
    public void MurmurHash3Fmix64_IsInvertible()
    {
        static ulong Inverse(ulong odd)
        {
            ulong x = odd;
            for (int i = 0; i < 6; i++) x *= unchecked(2 - odd * x);
            return x;
        }

        ulong first = Inverse(0xff51afd7ed558ccdUL), second = Inverse(0xc4ceb9fe1a85ec53UL);
        var random = new Random(14);
        Assert.That(KmerAnalyzer.MurmurHash3Fmix64(0), Is.Zero);
        for (int trial = 0; trial < 10_000; trial++)
        {
            ulong input = (ulong)random.NextInt64(long.MinValue, long.MaxValue);
            ulong k = KmerAnalyzer.MurmurHash3Fmix64(input);
            unchecked
            {
                k ^= k >> 33; k *= second; k ^= k >> 33; k *= first; k ^= k >> 33;
            }

            Assert.That(k, Is.EqualTo(input));
        }
    }
}
