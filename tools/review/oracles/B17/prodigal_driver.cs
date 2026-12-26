// C# side of prodigal_oracle.py. Run by the oracle from a directory outside the repository:
//   dotnet run -c Release prodigal_driver.cs -- cases.json results.json [models.txt]
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/Seqeron.Genomics.Annotation.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
using System.Text.Json;
using Seqeron.Genomics.Annotation;

var models = args.Length > 2 ? RbsModel.ParseModels(File.ReadLines(args[2])) : null;
var output = JsonDocument.Parse(File.ReadAllText(args[0])).RootElement.EnumerateArray().Select(c =>
{
    var records = c.GetProperty("records").EnumerateArray().Select(r => r.GetString()!).ToList();
    bool meta = c.GetProperty("meta").GetBoolean(), mask = c.GetProperty("mask").GetBoolean();
    var model = meta ? null : GenomeAnnotator.TrainRbsModel(records, c.GetProperty("nonsd").GetBoolean(), mask);
    return records.Select(seq => (meta
            ? GenomeAnnotator.PredictGenesMetagenomic(seq, mask, "g", models).Genes
            : GenomeAnnotator.PredictGenesProdigal(seq, model!, mask))
        .Select(g => new object[] { g.Start + 1, g.End, g.Strand == '+' ? 1 : -1, g.Attributes["partial"], g.Attributes["translation"] })
        .ToList()).ToList();
}).ToList();
File.WriteAllText(args[1], JsonSerializer.Serialize(output));
