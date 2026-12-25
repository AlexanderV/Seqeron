// C# side of profile_oracle.py. Run by the oracle from a directory outside the repository:
//   dotnet run -c Release profile_driver.cs -- cases.json results.json
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/Seqeron.Genomics.Metagenomics.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
using System.Text.Json;
using Seqeron.Genomics.Metagenomics;

var output = JsonDocument.Parse(File.ReadAllText(args[0])).RootElement.EnumerateArray().Select(c =>
{
    var tree = new TaxonomyTree(c.GetProperty("nodes").EnumerateArray().Select(n =>
        new TaxonNode(n[0].GetInt32(), n[1].GetString()!, n[2].GetString()!, n[3].GetInt32())));
    // One 1-mer-free classification per read: run the real classifier lineage via a one-k-mer database.
    var reads = c.GetProperty("reads").EnumerateArray().Select(r => r.GetInt32()).ToList();
    var database = new Dictionary<string, int>();
    var codes = new Dictionary<int, string>();
    foreach (int taxon in reads.Distinct())
    {
        int v = codes.Count;
        string kmer = "A" + string.Concat(Enumerable.Range(0, 8).Select(i => "ACGT"[(v >> (2 * i)) & 3])) + "A";
        codes[taxon] = kmer;
        database[kmer] = taxon;
    }
    var classified = MetagenomicsAnalyzer.ClassifyReads(
        reads.Select((t, i) => ("r" + i, codes[t])), database, tree, 10).ToList();
    if (!classified.Select(x => x.TaxonId).SequenceEqual(reads)) throw new InvalidOperationException("driver reads");
    var byId = MetagenomicsAnalyzer.GenerateTaxonomicProfile(classified, tree);
    var byName = MetagenomicsAnalyzer.GenerateTaxonomicProfile(classified);
    return new
    {
        classified = byId.ClassifiedReads,
        byId = byId.Clades.Select(x => new { l = x.Lineage, t = x.TaxonId, n = x.ReadCount }),
        byName = byName.Clades.Select(x => new { l = x.Lineage, n = x.ReadCount }),
        shannon = byId.ShannonDiversity,
    };
}).ToList();
File.WriteAllText(args[1], JsonSerializer.Serialize(output));
