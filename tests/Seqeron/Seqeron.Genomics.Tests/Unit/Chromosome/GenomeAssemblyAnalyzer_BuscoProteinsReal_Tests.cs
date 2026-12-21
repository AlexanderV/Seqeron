// ASSEMBLY-COMPLETE-001 (B10 R16-WP9, A23-6): BUSCO protein mode against real `busco -m proteins` 5.5.0 runs (apt busco 5.5.0-2, hmmer 3.4)
// on a profile subset of bacteria_odb10. Oracle: tools/review/oracles/B10/busco_proteins_real_oracle.py (generated proteomes, frozen
// full_table.tsv rows). Corpora: TestData/Profile/busco_proteins_real_profiles.jsonl.gz (HMM texts + cut-offs) and busco_proteins_real_oracle.jsonl.gz.

using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Analysis;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

[TestFixture]
public class GenomeAssemblyAnalyzer_BuscoProteinsReal_Tests
{
    private static IReadOnlyList<BuscoProfile>? _profiles;

    internal static IReadOnlyList<BuscoProfile> Profiles => _profiles ??= OracleData.ReadRows("busco_proteins_real_profiles.jsonl")
        .Select(r =>
        {
            var len = r.GetProperty("length").EnumerateArray().Select(x => double.Parse(x.GetString()!, System.Globalization.CultureInfo.InvariantCulture)).ToArray();
            return new BuscoProfile(r.GetProperty("id").GetString()!, Plan7ProfileHmm.Parse(r.GetProperty("hmm").GetString()!),
                new BuscoProfileCutoff(double.Parse(r.GetProperty("score").GetString()!, System.Globalization.CultureInfo.InvariantCulture), len[2], len[1] == 0 ? 1 : len[1]));
        }).ToList();

    private static BuscoProfileClass Map(string status) => status switch
    {
        "Complete" => BuscoProfileClass.Single, "Duplicated" => BuscoProfileClass.Duplicated, "Fragmented" => BuscoProfileClass.Fragmented, _ => BuscoProfileClass.Missing,
    };

    [TestCase(BuscoRelease.Busco5)]
    [TestCase(BuscoRelease.Busco6)]
    public void Explore(BuscoRelease release)
    {
        int bad = 0, total = 0;
        foreach (var c in OracleData.ReadRows("busco_proteins_real_oracle.jsonl"))
        {
            var prots = c.GetProperty("proteins").EnumerateArray().Select(p => (p[0].GetString()!, p[1].GetString()!)).ToList();
            var rep = AssessProfileProteinCompleteness(prots, Profiles, BuscoDatasetVersion.Odb10, release);
            var byId = rep.Calls.ToDictionary(x => x.ProfileId);
            var exp = c.GetProperty("full_table").EnumerateArray().GroupBy(r => r.GetProperty("busco").GetString()!)
                .ToDictionary(g => g.Key, g => g.ToList());
            foreach (var (id, rows) in exp)
            {
                total++;
                var want = Map(rows[0].GetProperty("status").GetString()!);
                var got = byId[id];
                var wantGenes = rows.Where(r => r.TryGetProperty("sequence", out var s) && s.ValueKind == JsonValueKind.String).Select(r => r.GetProperty("sequence").GetString()!).OrderBy(x => x, StringComparer.Ordinal).ToList();
                double wantScore = rows.Where(r => r.GetProperty("score").ValueKind == JsonValueKind.Number).Select(r => r.GetProperty("score").GetDouble()).DefaultIfEmpty(double.NaN).Max();
                if (got.Class != want || !got.GeneIds.OrderBy(x => x, StringComparer.Ordinal).SequenceEqual(wantGenes) || !(got.Class == BuscoProfileClass.Missing || Math.Abs(got.BestScore - wantScore) < 1e-9))
                {
                    bad++;
                    TestContext.Out.WriteLine($"case {c.GetProperty("case").GetInt32()} {id}: want {want} [{string.Join(",", wantGenes)}] got {got.Class} [{string.Join(",", got.GeneIds)}] score {got.BestScore}");
                }
            }
        }
        TestContext.Out.WriteLine($"{release}: {bad}/{total} mismatches");
        Assert.That(bad, Is.EqualTo(0));
    }
}
