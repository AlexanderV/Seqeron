// C# side of chao1_oracle.py. Run by the oracle from a directory outside the repository:
//   dotnet run -c Release chao1_driver.cs -- cases.json results.json
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/Seqeron.Genomics.Metagenomics.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
using System.Text.Json;
using Seqeron.Genomics.Metagenomics;

var output = JsonDocument.Parse(File.ReadAllText(args[0])).RootElement.EnumerateArray().Select(c =>
{
    var abundances = c.EnumerateArray().Select((v, i) => (i, v.GetDouble())).ToDictionary(p => "t" + p.i, p => p.Item2);
    var classic = MetagenomicsAnalyzer.CalculateAlphaDiversity(abundances);
    var corrected = MetagenomicsAnalyzer.CalculateAlphaDiversity(abundances, biasCorrectedChao1: true);
    return new[] { classic.ObservedSpecies, classic.Chao1Estimate, corrected.Chao1Estimate };
}).ToList();
File.WriteAllText(args[1], JsonSerializer.Serialize(output));
