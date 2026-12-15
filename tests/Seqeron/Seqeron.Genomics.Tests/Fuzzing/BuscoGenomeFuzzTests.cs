using NUnit.Framework;
using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.Chromosome;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>Fuzz tests of the BUSCO genome (Miniprot) pipeline (ASSEMBLY-COMPLETE-001, R10-WP5, F840-F859).</summary>
[TestFixture]
public class BuscoGenomeFuzzTests
{
    private static Plan7ProfileHmm Sh3()
    {
        using var s = typeof(Plan7ProfileHmm).Assembly.GetManifestResourceStream("Seqeron.Genomics.Analysis.Resources.PF00018_SH3_1.hmm")!;
        return Plan7ProfileHmm.Parse(new StreamReader(s).ReadToEnd());
    }

    [Test]
    public void AssessBuscoGenomeCompleteness_RandomGenomesAndProteins_CountsPartitionTheProfiles_GeneIdsConsistent()
    {
        var hmm = Sh3();
        var profiles = new List<BuscoProfile> { new("1at1", hmm, new(15, 48, 4)), new("2at1", hmm, new(15, 30, 2)), new("3at1", hmm, new(15, 60, 8)) };
        var rng = new Random(840);
        for (int t = 0; t < 8; t++)
        {
            string Dna(int n) => new(Enumerable.Range(0, n).Select(_ => "ACGTN"[rng.Next(t % 4 == 0 ? 5 : 4)]).ToArray());
            string Aa(int n) => new(Enumerable.Range(0, n).Select(_ => "ARNDCQEGHILKMFPSTWYV"[rng.Next(20)]).ToArray());
            var asm = Enumerable.Range(0, rng.Next(1, 3)).Select(i => ($"c{i}", Dna(rng.Next(0, 3000)))).ToList();
            var refs = Enumerable.Range(0, rng.Next(0, 6)).Select(i => ($"{rng.Next(1, 4)}at1_{i}", Aa(rng.Next(35, 120)))).ToList();
            var r = AssessBuscoGenomeCompleteness(asm, refs, profiles, new BuscoGenomeOptions { DatasetVersion = (BuscoDatasetVersion)(t % 3) });
            Assert.That(r.Summary.CompleteSingleCopy + r.Summary.CompleteDuplicated + r.Summary.Fragmented + r.Summary.Missing, Is.EqualTo(3));
            Assert.That(r.Summary.Complete, Is.EqualTo(r.Summary.CompleteSingleCopy + r.Summary.CompleteDuplicated));
            Assert.That(r.Calls.Select(c => c.ProfileId), Is.EqualTo(new[] { "1at1", "2at1", "3at1" }));
            Assert.That(r.StopCodonPercent, Is.InRange(0.0, 100.0));
            foreach (var g in r.Genes)
            {
                Assert.That(g.ContigEnd, Is.GreaterThan(g.ContigStart));
                Assert.That(g.Exons, Is.Not.Empty);
                Assert.That(g.GeneId, Is.EqualTo($"{g.TargetId}|{g.ContigId}:{g.ContigStart}-{g.ContigEnd}|{g.Strand}"));
            }
            foreach (var c in r.Calls.Where(c => c.Class != BuscoProfileClass.Missing))
                Assert.That(c.GeneIds, Is.Not.Empty);
        }
    }

    [Test]
    public void ClassifyBuscoGenomeRows_RandomRowsAndGenes_NeverThrowAndPartition()
    {
        var rng = new Random(841);
        for (int t = 0; t < 60; t++)
        {
            int nb = rng.Next(1, 5);
            var ids = Enumerable.Range(0, nb).Select(i => $"{i}at1").ToList();
            var cutoffs = ids.ToDictionary(i => i, _ => new BuscoProfileCutoff(20, 100, 10));
            var genes = new List<BuscoMiniprotGene>();
            var perProfile = new List<(string, IReadOnlyList<HmmerDomainRow>)>();
            foreach (var id in ids)
            {
                var rows = new List<HmmerDomainRow>();
                for (int k = rng.Next(0, 4); k > 0; k--)
                {
                    int start = rng.Next(0, 2000) * 3, len = 3 * rng.Next(20, 120);
                    string contig = "c" + rng.Next(2);
                    char strand = "+-"[rng.Next(2)];
                    string gid = $"{id}_{k}|{contig}:{start}-{start + len}|{strand}";
                    genes.Add(new BuscoMiniprotGene(gid, id, $"{id}_{k}", contig, start, start + len, strand,
                        [new MiniprotCds(start + 1, start + len / 2, 1, strand), new MiniprotCds(start + len / 2 + 50, start + len + 50, 1, strand)],
                        new string('A', len / 3), 0, 0, 0, rng.Next(0, 3), 0.8f, 1));
                    double score = 10 + rng.Next(0, 90);
                    for (int d = rng.Next(1, 3); d > 0; d--)
                    {
                        int hf = rng.Next(1, 90);
                        rows.Add(new HmmerDomainRow(gid, len / 3, 140, score, hf, hf + rng.Next(5, 40), rng.Next(1, 20), rng.Next(21, 21 + len / 3)));
                    }
                }
                perProfile.Add((id, rows));
            }
            var r = ClassifyBuscoGenomeRows(genes, perProfile, cutoffs, ids, (BuscoDatasetVersion)(t % 3));
            Assert.That(r.Summary.CompleteSingleCopy + r.Summary.CompleteDuplicated + r.Summary.Fragmented + r.Summary.Missing, Is.EqualTo(nb));
            Assert.That(r.Calls, Has.Count.EqualTo(nb));
        }
    }
}
