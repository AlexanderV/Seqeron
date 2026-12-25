// C# side of goseq_oracle.R. Run by the oracle from a directory outside the repository:
//   dotnet goseq_driver.dll cases.json results.json   (or dotnet run -c Release goseq_driver.cs -- ...)
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/Seqeron.Genomics.Metagenomics.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
#:property JsonSerializerIsReflectionEnabledByDefault=true
using System.Text.Json;
using Seqeron.Genomics.Metagenomics;

var output = JsonDocument.Parse(File.ReadAllText(args[0])).RootElement.EnumerateArray().Select(c =>
{
    var lengths = new Dictionary<string, double>();
    var genes = c.GetProperty("genes").EnumerateArray().Select(g => g.GetString()!).ToArray();
    var values = c.GetProperty("lengths").EnumerateArray()
        .Select(v => v.ValueKind == JsonValueKind.Number ? v.GetDouble() : double.NaN).ToArray();
    for (int i = 0; i < genes.Length; i++) lengths.Add(genes[i], values[i]);
    var de = c.GetProperty("de").EnumerateArray().Select(g => g.GetString()!).ToList();
    var sets = c.GetProperty("sets").EnumerateObject().ToDictionary(
        s => s.Name, s => (IReadOnlyCollection<string>)s.Value.EnumerateArray().Select(g => g.GetString()!).ToList());
    try
    {
        var pwf = MetagenomicsAnalyzer.FitProbabilityWeightingFunction(de, lengths);
        object Run(MetagenomicsAnalyzer.LengthBiasMethod method, bool all) =>
            MetagenomicsAnalyzer.FindPathwayEnrichmentLengthBiased(de, sets, lengths,
                    new MetagenomicsAnalyzer.LengthBiasOptions
                    {
                        Method = method, UseGenesWithoutCategory = all, Replicates = c.GetProperty("repcnt").GetInt32()
                    })
                .ToDictionary(r => r.Pathway, r => new[]
                {
                    r.PValue, r.UnderRepresentedPValue, r.Overlap, r.PathwaySize, r.AdjustedPValue
                });
        return (object)new
        {
            pwf = pwf.Select(w => double.IsNaN(w.Weight) ? (double?)null : w.Weight),
            wallenius = Run(MetagenomicsAnalyzer.LengthBiasMethod.Wallenius, false),
            walleniusAll = Run(MetagenomicsAnalyzer.LengthBiasMethod.Wallenius, true),
            hypergeometric = Run(MetagenomicsAnalyzer.LengthBiasMethod.Hypergeometric, false),
            sampling = Run(MetagenomicsAnalyzer.LengthBiasMethod.Sampling, false),
        };
    }
    catch (ArgumentException e)
    {
        return new { error = e.Message };
    }
}).ToList();
File.WriteAllText(args[1], JsonSerializer.Serialize(output));
