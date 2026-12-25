// C# side of checkm_oracle.py (META-CHECKM-001). Run by the oracle from a directory outside the repository:
//   dotnet run -c Release checkm_driver.cs -- cases.json results.json
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/Seqeron.Genomics.Metagenomics.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
using System.Text.Json;
using Seqeron.Genomics.Metagenomics;
using M = Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer;

var root = JsonDocument.Parse(File.ReadAllText(args[0])).RootElement;
var output = new Dictionary<string, object>();

output["counts"] = root.GetProperty("counts").EnumerateArray().Select(c =>
{
    var sets = c.GetProperty("sets").EnumerateArray()
        .Select(s => new M.MarkerSet(s.EnumerateArray().Select(x => x.GetString()!).ToList())).ToList();
    var counts = c.GetProperty("counts").EnumerateObject().ToDictionary(p => p.Name, p => p.Value.GetInt32());
    var q = M.EstimateBinQualityFromMarkerCounts(sets, counts, c.GetProperty("individual").GetBoolean());
    return new[] { q.Completeness, q.Contamination };
}).ToList();

output["bins"] = root.GetProperty("bins").EnumerateArray().Select(b =>
{
    var hmms = M.LoadMarkerHmms(b.GetProperty("hmms").EnumerateArray()
        .Select(h => (TextReader)new StringReader(File.ReadAllText(h.GetString()!))).ToList());
    var genes = b.GetProperty("genes").EnumerateArray().Select(g => (g[0].GetString()!, g[1].GetString()!)).ToList();
    var sets = b.GetProperty("sets").EnumerateArray()
        .Select(s => new M.MarkerSet(s.EnumerateArray().Select(x => x.GetString()!).ToList())).ToList();
    var clans = M.ParsePfamClans(new StringReader(b.GetProperty("clanFile").GetString()!));
    var options = new M.MarkerDetectionOptions(clans);
    var hits = M.FindMarkerGeneHits(genes, hmms, options);
    var q = M.EstimateBinQualityFromGenes(genes, sets, hmms, options);
    return new
    {
        hits = hits.ToDictionary(h => h.Key, h => h.Value
            .Select(x => $"{string.Join("&&", x.GeneIds)}:{x.AlignmentStart}-{x.AlignmentEnd}:{x.HmmFrom}-{x.HmmTo}")
            .OrderBy(x => x, StringComparer.Ordinal).ToList()),
        completeness = q.Completeness,
        contamination = q.Contamination,
        heterogeneity = q.StrainHeterogeneity,
    };
}).ToList();

File.WriteAllText(args[1], JsonSerializer.Serialize(output));
