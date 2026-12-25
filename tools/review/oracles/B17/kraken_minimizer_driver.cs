// C# side of kraken_minimizer_oracle.py. Run by the oracle from a directory outside the repository:
//   dotnet run -c Release kraken_minimizer_driver.cs -- cases.json results.json
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/Seqeron.Genomics.Metagenomics.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
using System.Text.Json;
using Seqeron.Genomics.Metagenomics;
using Seqeron.Genomics.Phylogenetics;

var root = JsonDocument.Parse(File.ReadAllText(args[0])).RootElement;

static MetagenomicsAnalyzer.KrakenMinimizerOptions Options(JsonElement e) => new()
{
    K = e.GetProperty("k").GetInt32(),
    L = e.GetProperty("l").GetInt32(),
    SpacedSeedTemplate = e.GetProperty("template").GetString(),
    ToggleMask = e.TryGetProperty("toggle", out var t) ? t.GetUInt64() : MetagenomicsAnalyzer.KrakenMinimizerOptions.DefaultToggleMask,
    MinimumAcceptableHashValue = e.TryGetProperty("minHash", out var h) ? h.GetUInt64() : 0,
};

var scans = root.GetProperty("scans").EnumerateArray().Select(c =>
    string.Join(" ", MetagenomicsAnalyzer.EnumerateKrakenMinimizers(c.GetProperty("seq").GetString()!, Options(c))
        .Select(m => m.Minimizer + (m.IsAmbiguous ? "A" : "")))).ToList();

var runs = root.GetProperty("runs").EnumerateArray().Select(c =>
{
    var tree = new TaxonomyTree(c.GetProperty("taxonomy").EnumerateArray()
        .Select(n => new TaxonNode(n[0].GetInt32(), "t" + n[0].GetInt32(), "no rank", n[1].GetInt32())));
    var database = MetagenomicsAnalyzer.BuildKmerDatabase(
        c.GetProperty("references").EnumerateArray().Select(r => (r[0].GetInt32(), r[1].GetString()!)), tree, Options(c));
    double confidence = c.GetProperty("confidence").GetDouble();
    int groups = c.GetProperty("groups").GetInt32();
    var reads = c.GetProperty("reads").EnumerateArray().Select(r => r.EnumerateArray().Select(m => m.GetString()!).ToArray()).ToList();
    var calls = (c.GetProperty("paired").GetBoolean()
            ? MetagenomicsAnalyzer.ClassifyReadPairs(reads.Select((r, i) => ("r" + i, r[0], r[1])), database, tree, confidence, groups)
            : MetagenomicsAnalyzer.ClassifyReads(reads.Select((r, i) => ("r" + i, r[0])), database, tree, confidence, groups))
        .Select(x => new[] { x.MatchedKmers == 0 ? 0 : x.TaxonId, x.MatchedKmers, x.TotalKmers }).ToList();
    var counts = database.Minimizers.Values.GroupBy(v => v).ToDictionary(g => g.Key.ToString(), g => g.Count());
    return new { calls, counts };
}).ToList();

File.WriteAllText(args[1], JsonSerializer.Serialize(new { scans, runs }));
