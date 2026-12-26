namespace Seqeron.Genomics.Tests.Metamorphic;

/// <summary>
/// Metamorphic tests of nucleotide gene clustering on both strands (cd-hit-est <c>-r 1</c>), the presence/absence
/// shortcut and the default gene aligner.
/// </summary>
[TestFixture]
[Category("Metamorphic")]
public class PanGenomeStrandMetamorphicTests
{
    private static string Dna(Random random, int length) =>
        new(Enumerable.Range(0, length).Select(_ => "ACGT"[random.Next(4)]).ToArray());

    private static string ReverseComplement(string s) =>
        new(s.Reverse().Select(c => c switch { 'A' => 'T', 'T' => 'A', 'C' => 'G', 'G' => 'C', _ => c }).ToArray());

    // Unrelated families; each holds its longest gene (the representative) and shorter substituted copies.
    private static Dictionary<string, IReadOnlyList<(string GeneId, string Sequence)>> Families(Random random)
    {
        var genomes = Enumerable.Range(0, 3).Select(_ => new List<(string GeneId, string Sequence)>()).ToArray();
        for (int f = 0; f < 4; f++)
        {
            string ancestor = Dna(random, 120 + (10 * f));
            genomes[0].Add(($"f{f}rep", ancestor));
            for (int g = 1; g < 3; g++)
            {
                var copy = ancestor[..(ancestor.Length - g)].ToCharArray();
                int at = random.Next(copy.Length);
                copy[at] = copy[at] == 'A' ? 'C' : 'A';
                genomes[g].Add(($"f{f}m{g}", new string(copy)));
            }
        }

        return genomes.Select((genes, g) => (g, genes))
            .ToDictionary(x => $"g{x.g}", x => (IReadOnlyList<(string, string)>)x.genes);
    }

    private static List<string> Partition(Dictionary<string, IReadOnlyList<(string GeneId, string Sequence)>> genomes, bool emulate) =>
        PanGenomeAnalyzer.ClusterGenes(genomes, 0.9, PanGenomeAnalyzer.GeneSequenceType.Nucleotide, emulate)
            .Select(c => string.Join(",", c.GeneIds.OrderBy(x => x, StringComparer.Ordinal)))
            .OrderBy(x => x, StringComparer.Ordinal).ToList();

    [TestCase(false)]
    [TestCase(true)]
    public void ReverseComplementingNonRepresentatives_KeepsClusters_AndFlipsTheStrand(bool emulate)
    {
        var random = new Random(1830);
        for (int trial = 0; trial < 15; trial++)
        {
            var genomes = Families(random);
            var flipped = genomes.ToDictionary(
                p => p.Key,
                p => (IReadOnlyList<(string, string)>)p.Value
                    .Select(g => g.GeneId.EndsWith("rep", StringComparison.Ordinal)
                        ? g
                        : (g.GeneId, ReverseComplement(g.Sequence)))
                    .ToList());

            Partition(flipped, emulate).Should().Equal(Partition(genomes, emulate));
            var clusters = PanGenomeAnalyzer.ClusterGenes(flipped, 0.9, PanGenomeAnalyzer.GeneSequenceType.Nucleotide, emulate)
                .ToList();
            clusters.Should().HaveCount(4);
            foreach (var cluster in clusters)
            {
                cluster.GeneIds.Zip(cluster.GeneStrands!).Should().OnlyContain(
                    m => m.Second == (m.First.EndsWith("rep", StringComparison.Ordinal) ? '+' : '-'));
            }

            // Given strand only (-r 0): the flipped copies no longer join.
            PanGenomeAnalyzer.ClusterGenes(flipped, 0.9, PanGenomeAnalyzer.GeneSequenceType.Nucleotide, emulate,
                compareBothStrands: false).Should().HaveCountGreaterThan(4);
        }
    }

    [Test]
    public void ClusterPresenceAbsence_EqualsMatrixOfClusterGenes()
    {
        var random = new Random(1831);
        for (int trial = 0; trial < 10; trial++)
        {
            var genomes = Families(random);
            var shortcut = PanGenomeAnalyzer.ClusterPresenceAbsence(genomes);
            var full = PanGenomeAnalyzer.CreatePresenceAbsenceMatrix(genomes, PanGenomeAnalyzer.ClusterGenes(genomes)).ToList();

            shortcut.Select(r => r.GenomeId).Should().Equal(full.Select(r => r.GenomeId));
            foreach (var (first, second) in shortcut.Zip(full))
                first.GenePresence.Should().BeEquivalentTo(second.GenePresence);

            PanGenomeAnalyzer.EstimateGenomeFluidity(genomes).Should().Be(PanGenomeAnalyzer.EstimateGenomeFluidity(full));
        }

        PanGenomeAnalyzer.ClusterPresenceAbsence(null!).Should().BeEmpty();
        Action bad = () => PanGenomeAnalyzer.ClusterPresenceAbsence(Families(random), double.NaN);
        bad.Should().Throw<ArgumentOutOfRangeException>();
    }

    [Test]
    public void AlignGeneSequences_RowsKeepResidues_AndColumnCountIsRowOrderFree()
    {
        var random = new Random(1832);
        for (int trial = 0; trial < 40; trial++)
        {
            string ancestor = Dna(random, random.Next(1, 60));
            var sequences = Enumerable.Range(0, 2 + random.Next(4)).Select(_ =>
            {
                int cut = random.Next(ancestor.Length);
                return ancestor[..cut] + Dna(random, random.Next(3)) + ancestor[cut..];
            }).ToList();

            var rows = PanGenomeAnalyzer.AlignGeneSequences(sequences);
            rows.Should().HaveCount(sequences.Count);
            rows.Select(r => r.Length).Distinct().Should().ContainSingle();
            rows.Select(r => r.Replace("-", "")).Should().Equal(sequences);

            int sites = PanGenomeAnalyzer.CountParsimonyInformativeSites(rows);
            PanGenomeAnalyzer.CountParsimonyInformativeSites(rows.Reverse().ToList()).Should().Be(sites);
            PanGenomeAnalyzer.AlignGeneSequences([ancestor, ancestor]).Should().Equal(ancestor, ancestor);
        }

        PanGenomeAnalyzer.AlignGeneSequences([]).Should().BeEmpty();
        PanGenomeAnalyzer.AlignGeneSequences(["", "--"]).Should().Equal("", "");
    }
}
