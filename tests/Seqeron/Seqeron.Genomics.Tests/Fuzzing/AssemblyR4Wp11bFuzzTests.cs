using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.Chromosome;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>Fuzz tests of R4-WP11b: HMMER filter cascade, BUSCO odb12 rules, OLC tip pruning (ASSEMBLY-COMPLETE-001 / ASSEMBLY-OLC-001).</summary>
[TestFixture]
public class AssemblyR4Wp11bFuzzTests
{
    private static Plan7ProfileHmm Sh3()
    {
        using var st = typeof(Plan7ProfileHmm).Assembly.GetManifestResourceStream("Seqeron.Genomics.Analysis.Resources.PF00018_SH3_1.hmm")!;
        return Plan7ProfileHmm.Parse(new StreamReader(st).ReadToEnd());
    }

    [Test]
    public void HmmerFilters_RandomProteins_ScoresFiniteOrderedAndCascadeMonotone()
    {
        var hmm = Sh3();
        var rng = new Random(6011);
        const string aa = "ACDEFGHIKLMNPQRSTVWYXBZ";
        for (int t = 0; t < 400; t++)
        {
            string seq = new(Enumerable.Range(0, rng.Next(1, 220)).Select(_ => aa[rng.Next(t % 4 == 0 ? aa.Length : 20)]).ToArray());
            double msv = hmm.MsvScore(seq), vit = hmm.LocalViterbiScore(seq), fwd = hmm.LocalForwardScore(seq), bias = hmm.BiasFilterScore(seq);
            Assert.That(double.IsNaN(msv) || double.IsNaN(vit) || double.IsNaN(bias) || double.IsPositiveInfinity(msv) || double.IsPositiveInfinity(vit), Is.False);
            Assert.That(vit, Is.LessThanOrEqualTo(fwd + 1e-9), "Viterbi <= Forward");
            Assert.That(double.IsFinite(bias));
            // a looser threshold set never rejects what a tighter one passes (the cascade is monotone in F1..F3)
            var tight = hmm.RunHmmerFilters(seq, new Plan7ProfileHmm.Plan7SearchOptions(true, 1e-3, 1e-5, 1e-7, true));
            var loose = hmm.RunHmmerFilters(seq, new Plan7ProfileHmm.Plan7SearchOptions(true, 0.3, 0.05, 1e-3, true));
            if (tight.Passed) Assert.That(loose.Passed, Is.True, seq);
            Assert.That(hmm.RunHmmerFilters(seq, Plan7ProfileHmm.Plan7SearchOptions.Max).Passed, Is.True);
            Assert.That(hmm.RunHmmerFilters(seq).FailedStage, Is.InRange(0, 4));
        }
    }

    [Test]
    public void BuscoDatasetVersions_RandomRows_CountsAlwaysPartitionTheProfiles()
    {
        var rng = new Random(6012);
        foreach (var version in new[] { GenomeAssemblyAnalyzer.BuscoDatasetVersion.Odb10, GenomeAssemblyAnalyzer.BuscoDatasetVersion.Odb12, GenomeAssemblyAnalyzer.BuscoDatasetVersion.Odb12_2 })
        {
            for (int t = 0; t < 120; t++)
            {
                int np = rng.Next(1, 5);
                var cut = new Dictionary<string, GenomeAssemblyAnalyzer.BuscoProfileCutoff>();
                var perProfile = new List<(string, IReadOnlyList<GenomeAssemblyAnalyzer.HmmerDomainRow>)>();
                for (int p = 0; p < np; p++)
                {
                    string id = "p" + p;
                    cut[id] = new(rng.Next(10, 60), rng.Next(50, 400), rng.Next(0, 30) + (version == GenomeAssemblyAnalyzer.BuscoDatasetVersion.Odb10 ? 1 : 0));
                    int q = rng.Next(60, 400);
                    var rows = Enumerable.Range(0, rng.Next(0, 6)).Select(_ =>
                    {
                        int from = rng.Next(1, q), to = rng.Next(from, q + 1);
                        int s = rng.Next(0, 3000);
                        return new GenomeAssemblyAnalyzer.HmmerDomainRow($"x|c{rng.Next(2)}:{s}-{s + rng.Next(30, 600)}|+", rng.Next(20, 700), q, rng.Next(0, 90), from, to, 1, 2);
                    }).ToList();
                    perProfile.Add((id, rows));
                }

                var rep = GenomeAssemblyAnalyzer.ClassifyProfileDomainRows(perProfile, cut, perProfile.Select(x => x.Item1).ToList(), false, version);
                var s2 = rep.Summary;
                Assert.That(s2.CompleteSingleCopy + s2.CompleteDuplicated + s2.Fragmented + s2.Missing, Is.EqualTo(np), $"{version} {t}");
                Assert.That(rep.Calls, Has.Count.EqualTo(np));
            }
        }
    }

    [Test]
    public void AssembleOlcPruneTips_RandomReads_NeverThrows_Deterministic_AssembledReadsNotAboveInput()
    {
        var rng = new Random(6013);
        for (int t = 0; t < 400; t++)
        {
            int n = rng.Next(0, 14);
            string g = new(Enumerable.Range(0, rng.Next(30, 120)).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
            var reads = Enumerable.Range(0, n).Select(_ =>
            {
                int len = rng.Next(8, 30), st = rng.Next(0, Math.Max(1, g.Length - len));
                string r = g.Substring(st, Math.Min(len, g.Length - st));
                if (rng.Next(4) == 0 && r.Length > 0) { var a = r.ToCharArray(); a[rng.Next(a.Length)] = "ACGT"[rng.Next(4)]; r = new string(a); }
                return rng.Next(3) == 0 ? DnaSequenceReverse(r) : r;
            }).ToList();
            bool ds = t % 2 == 0;
            var prm = new SequenceAssembler.AssemblyParameters(MinOverlap: 6, MinIdentity: 1.0, MinContigLength: 1);
            int tip = rng.Choice(new[] { 1, 10, 40, 300 });
            var a1 = SequenceAssembler.AssembleOLC(reads, prm, ds, false, null, true, tip);
            var a2 = SequenceAssembler.AssembleOLC(reads, prm, ds, false, null, true, tip);
            Assert.That(a1.Contigs, Is.EqualTo(a2.Contigs));
            Assert.That(a1.AssembledReads, Is.InRange(0, reads.Count));
            Assert.That(a1.AssembledReads, Is.LessThanOrEqualTo(SequenceAssembler.AssembleOLC(reads, prm, ds).AssembledReads));
        }
    }

    private static string DnaSequenceReverse(string s)
    {
        var map = new Dictionary<char, char> { ['A'] = 'T', ['C'] = 'G', ['G'] = 'C', ['T'] = 'A' };
        return new string(s.Reverse().Select(c => map.GetValueOrDefault(c, c)).ToArray());
    }
}

internal static class RandomExtensions
{
    public static T Choice<T>(this Random rng, T[] items) => items[rng.Next(items.Length)];
}
