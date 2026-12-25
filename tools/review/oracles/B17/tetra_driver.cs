// C# side of tetra_oracle.py (META-TETRA-001). Run by the oracle from a directory outside the repository:
//   dotnet run -c Release tetra_driver.cs -- cases.json results.json
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/Seqeron.Genomics.Metagenomics.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
using System.Text.Json;
using M = Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer;

var cases = JsonDocument.Parse(File.ReadAllText(args[0])).RootElement.EnumerateArray()
    .Select(c => (A: c[0].GetString()!, B: c[1].GetString()!)).ToList();
var output = cases.Select(c => new
{
    a = M.CalculateTetranucleotideZScores(c.A),
    b = M.CalculateTetranucleotideZScores(c.B),
    r = M.TetranucleotideZScoreCorrelation(c.A, c.B),
}).ToList();
File.WriteAllText(args[1], JsonSerializer.Serialize(output));
