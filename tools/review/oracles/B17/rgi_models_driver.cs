// C# side of rgi_models_oracle.py. Run by the oracle from a directory outside the repository:
//   dotnet run -c Release rgi_models_driver.cs -- cases.json results.json
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/Seqeron.Genomics.Metagenomics.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
using System.Text.Json;
using Seqeron.Genomics.Metagenomics;

var output = JsonDocument.Parse(File.ReadAllText(args[0])).RootElement.EnumerateArray().Select(c =>
{
    var models = c.GetProperty("models").EnumerateArray().Select(m => new MetagenomicsAnalyzer.RgiModel(
        (MetagenomicsAnalyzer.RgiModelType)m.GetProperty("type").GetInt32(), m.GetProperty("id").GetString()!,
        m.GetProperty("seq").GetString()!, "g", "a", m.GetProperty("cutoff").GetDouble())
    {
        Snps = m.GetProperty("snps").EnumerateArray().Select(s => s.GetString()!).ToList(),
    }).ToList();
    bool loose = c.GetProperty("loose").GetBoolean(), nudge = c.GetProperty("nudge").GetBoolean();
    List<(string, string)> Pairs(string name) => c.GetProperty(name).EnumerateArray()
        .Select(p => (p[0].GetString()!, p[1].GetString()!)).ToList();

    var proteinModels = models.Where(m => m.ModelType != MetagenomicsAnalyzer.RgiModelType.RrnaGeneVariant).ToList();
    var rrnaModels = models.Where(m => m.ModelType == MetagenomicsAnalyzer.RgiModelType.RrnaGeneVariant).ToList();
    var hits = MetagenomicsAnalyzer.FindResistanceGenesByProteinModels(Pairs("proteins"), proteinModels, loose, nudge)
        .Concat(MetagenomicsAnalyzer.FindResistanceGenesByRrnaModels(Pairs("contigs"), rrnaModels, loose, nudge));

    return hits.Select(h => new object?[]
    {
        h.QueryId, h.ModelId, (int)h.ModelType, h.Category.ToString(), h.Nudged, h.BitScore, h.EValue, h.QueryStart,
        h.ModelType == MetagenomicsAnalyzer.RgiModelType.RrnaGeneVariant ? h.QueryEnd : 0,
        h.ModelType == MetagenomicsAnalyzer.RgiModelType.RrnaGeneVariant ? h.SubjectStart : 0,
        h.Mutation is null ? null : h.Mutation.Original + h.Mutation.ReferencePosition + h.Mutation.Change,
        h.Mutation?.QueryPosition is int q ? h.Mutation.QueryOriginal + q + h.Mutation.QueryChange : null,
    }).ToList();
}).ToList();
File.WriteAllText(args[1], JsonSerializer.Serialize(output));
