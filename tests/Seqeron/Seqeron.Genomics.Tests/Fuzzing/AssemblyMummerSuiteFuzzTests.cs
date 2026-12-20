using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests of the MUMmer tool chain on random related sequences (B10 R16-WP3): every show-coords / show-snps / show-aligns switch set runs without
/// throwing, delta text round-trips, the dnadiff files are self-consistent, and the 3.23 layouts keep their invariants (two decimals, no markers).
/// </summary>
[TestFixture]
[Category("Fuzzing")]
public class AssemblyMummerSuiteFuzzTests
{
    private static string Dna(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    private static string Mutate(Random rng, string s) => string.Concat(s.Select(c => rng.NextDouble() switch { < 0.03 => "ACGT"[rng.Next(4)].ToString(), < 0.04 => "", < 0.05 => c + "A", _ => c.ToString() }));

    [Test]
    public void OptionMatrices_RandomRelatedSequences_AreTotalAndConsistent()
    {
        var rng = new Random(20261220);
        int aligned = 0;
        for (int trial = 0; trial < 40; trial++)
        {
            string b1 = Dna(rng, 150), b2 = Dna(rng, 120);
            var refs = new[] { ("r0", b1 + Dna(rng, 30) + b2), ("r1", Dna(rng, 200)) };
            var qrys = new[] { ("q0", Mutate(rng, b2) + Dna(rng, 10) + Mutate(rng, b1)), ("q1", Dna(rng, 90)) };
            var alns = NucmerAlign(refs, qrys, new NucmerOptions { MinMatch = 12, MinCluster = 30, ShadowScanIncludesFirstAlignment = true });
            string delta = FormatDelta(alns);
            Assert.That(FormatDelta(ParseDeltaFile(delta).Records.SelectMany(r => r.Alignments.Select(a => new NucmerAlignment(r.Reference, r.Query,
                (int)r.ReferenceLength, (int)r.QueryLength, (int)a.ReferenceStart, (int)a.ReferenceEnd, (int)a.QueryStart, (int)a.QueryEnd,
                (int)a.Errors, (int)a.SimilarityErrors, (int)a.NonAlphas, a.Delta.Select(x => (int)x).ToArray())))), Is.EqualTo(delta), $"trial {trial}: delta round trip");
            if (alns.Count == 0) continue;
            aligned++;
            foreach (bool r in new[] { false, true })
                foreach (bool l in new[] { false, true })
                    Assert.DoesNotThrow(() => ShowCoords(delta, new ShowCoordsOptions { SortByReference = r, SortByQuery = !r, SequenceLengths = l, Coverage = !l, AnnotateOverlaps = r }));
            foreach (int x in new[] { 0, 3 })
            {
                var so = new ShowSnpsOptions { Context = x, ShowLength = x > 0, Tabular = x == 0 };
                Assert.DoesNotThrow(() => FormatShowSnps(ShowSnps(alns, refs, qrys, so), so, "reference.fa", "query.fa"));
            }

            var first = alns[0];
            foreach (bool v323 in new[] { false, true })
            {
                var res = ShowAligns(delta, first.Reference, first.Query, refs, qrys, new ShowAlignsOptions { Mummer323Layout = v323, ScreenWidth = 40 });
                Assert.That(res.Text.Split('\n').Any(line => !line.StartsWith("--") && line.Contains('|')), Is.EqualTo(!v323), $"trial {trial}: markers only in the 4.0.1 layout");
                Assert.That(res.Text.Split('\n').Where(line => !line.StartsWith("--")).All(line => line.Length <= 40), Is.True, $"trial {trial}: screen width");
            }

            var report = Dnadiff(alns, refs, qrys);
            string text4 = FormatDnadiffReport(report, "reference.fa", "query.fa"), text323 = FormatDnadiffReport(report, "reference.fa", "query.fa", mummer323Format: true);
            Assert.That(text323, Does.Match(@"AvgLength +\d+\.\d\d +\d+\.\d\d\n"));
            Assert.That(text4, Does.Match(@"AvgLength +\d+\.\d{4} +\d+\.\d{4}\n"));
        }

        Assert.That(aligned, Is.GreaterThan(25));
    }
}
