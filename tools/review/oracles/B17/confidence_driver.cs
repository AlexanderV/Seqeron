// C# side of confidence_oracle.py. Run by the oracle from a directory outside the repository:
//   dotnet run -c Release confidence_driver.cs -- cases.json results.json
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/Seqeron.Genomics.Metagenomics.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
using System.Text.Json;
using Seqeron.Genomics.Metagenomics;

var output = JsonDocument.Parse(File.ReadAllText(args[0])).RootElement.EnumerateArray().Select(c =>
{
    var parent = c.GetProperty("parent").EnumerateArray().Select(p => p.GetInt32()).ToArray();
    var tree = new TaxonomyTree(Enumerable.Range(1, parent.Length - 1)
        .Select(i => new TaxonNode(i, "t" + i, "no rank", i == 1 ? 1 : parent[i])));
    var database = c.GetProperty("database").EnumerateObject().ToDictionary(p => p.Name, p => p.Value.GetInt32());
    var mate1 = c.GetProperty("mate1").GetString()!;
    var mate2 = c.GetProperty("mate2").GetString()!;
    double threshold = c.GetProperty("threshold").GetDouble();
    var single = MetagenomicsAnalyzer.ClassifyReads(new[] { ("r", mate1 + "N" + mate2) }, database, tree, 10, threshold).Single();
    var paired = MetagenomicsAnalyzer.ClassifyReadPairs(new[] { ("r", mate1, mate2) }, database, tree, 10, threshold).Single();
    var unfiltered = MetagenomicsAnalyzer.ClassifyReads(new[] { ("r", mate1 + "N" + mate2) }, database, tree, 10).Single();
    if (single != paired) throw new InvalidOperationException("paired != N-joined");
    int call = single.MatchedKmers == 0 ? 0 : single.TaxonId;
    return new { call, c = single.MatchedKmers, q = single.TotalKmers, unfiltered = unfiltered.MatchedKmers == 0 ? 0 : unfiltered.TaxonId };
}).ToList();
File.WriteAllText(args[1], JsonSerializer.Serialize(output));
