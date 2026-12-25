// C# side of bin_taxonomy_oracle.py (BAT vote). Run by the oracle from a directory outside the repository:
//   dotnet run -c Release bin_taxonomy_driver.cs -- cases.json results.json
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/Seqeron.Genomics.Metagenomics.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
using System.Globalization;
using System.Text.Json;
using Seqeron.Genomics.Metagenomics;

var output = JsonDocument.Parse(File.ReadAllText(args[0])).RootElement.EnumerateArray().Select(c =>
{
    var parent = c.GetProperty("parent").EnumerateArray().Select(p => p.GetInt32()).ToArray();
    var tree = new TaxonomyTree(Enumerable.Range(1, parent.Length - 1)
        .Select(i => new TaxonNode(i, "t" + i, "no rank", parent[i])));
    var votes = c.GetProperty("votes").EnumerateArray().Select(v => (v[0].GetInt32(), v[1].GetInt64())).ToList();
    double f = double.Parse(c.GetProperty("f").GetString()!, CultureInfo.InvariantCulture);
    return MetagenomicsAnalyzer.VoteBinTaxonomy(votes, tree, f).Select(a => new { t = a.TaxonId, s = a.Support }).ToList();
}).ToList();
File.WriteAllText(args[1], JsonSerializer.Serialize(output));
