// C# side of pointfinder_oracle.py. Run by the oracle from a directory outside the repository:
//   dotnet run -c Release pointfinder_driver.cs -- pointfinder_db resfinder_db cases.json results.json
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/Seqeron.Genomics.Metagenomics.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
using System.Text.Json;
using Seqeron.Genomics.Metagenomics;

string pointDb = args[0], classes = File.ReadAllText(Path.Combine(args[1], "antibiotic_classes.txt"));
var cache = new Dictionary<string, MetagenomicsAnalyzer.PointFinderDatabase>();

MetagenomicsAnalyzer.PointFinderDatabase Load(string species, bool correct)
{
    if (cache.TryGetValue(species, out var cached))
        return cached;
    string dir = Path.Combine(pointDb, species);
    string[] genes = File.ReadAllLines(Path.Combine(dir, "genes.txt")).Select(l => l.Trim()).Where(l => l.Length > 0).ToArray();
    var fasta = genes.Distinct().ToDictionary(g => g, g => File.ReadAllText(Path.Combine(dir, g + ".fsa")));
    string rna = Path.Combine(dir, "RNA_genes.txt");
    bool current = File.Exists(Path.Combine(dir, "phenotypes.txt"));
    return cache[species] = MetagenomicsAnalyzer.PointFinderDatabase.Parse(
        File.ReadAllText(Path.Combine(dir, "genes.txt")),
        File.ReadAllText(Path.Combine(dir, current ? "phenotypes.txt" : "resistens-overview.txt")),
        fasta, File.Exists(rna) ? File.ReadAllText(rna) : null, classes,
        current ? MetagenomicsAnalyzer.PointFinderTableFormat.Phenotypes : MetagenomicsAnalyzer.PointFinderTableFormat.ResistensOverview);
}

var output = JsonDocument.Parse(File.ReadAllText(args[2])).RootElement.EnumerateArray().Select(c =>
{
    try
    {
        bool correct = c.TryGetProperty("correct", out var cr) && cr.GetBoolean();
        var db = Load(c.GetProperty("species").GetString()!, correct);
        var contigs = c.GetProperty("contigs").EnumerateArray().Select(p => (p[0].GetString()!, p[1].GetString()!)).ToList();
        var options = new MetagenomicsAnalyzer.PointFinderOptions
        {
            IdentityThreshold = c.GetProperty("identity").GetDouble(),
            CoverageThreshold = c.GetProperty("coverage").GetDouble(),
            IncludeUnknownMutations = c.GetProperty("unknown").GetBoolean(),
            IgnoreIndels = c.GetProperty("ignoreIndels").GetBoolean(),
            IgnoreStopCodons = c.GetProperty("ignoreStops").GetBoolean(),
            Species = c.GetProperty("species").GetString()!,
            Genes = c.TryGetProperty("genes", out var g) && g.ValueKind == JsonValueKind.Array
                ? g.EnumerateArray().Select(x => x.GetString()!).ToList() : null,
            CorrectReferenceDefects = correct,
        };
        var r = MetagenomicsAnalyzer.FindPointMutations(contigs, db, options);
        return new
        {
            ok = true,
            err = (string?)null,
            variants = r.Variants.Select(v => new object?[] { v.ReferenceId, v.Name, v.ReferenceStart, v.ReferenceEnd, v.ReferenceCodon, v.VariantCodon, v.NucleotideChange, v.ReferenceAa, v.VariantAa }).ToList(),
            resistant = r.Phenotypes.Where(p => p.Resistant)
                .Select(p => $"{p.Antibiotic}|{string.Join(",", p.Classes)}|{string.Join(",", p.Variants.Distinct().Order(StringComparer.Ordinal))}")
                .OrderBy(x => x, StringComparer.Ordinal).ToList(),
            regions = r.Regions.Select(x => new object?[] { x.ReferenceId, x.ContigId, x.QueryStart, x.QueryEnd, x.ReferenceStart, x.ReferenceEnd }).ToList(),
            results = r.Results,
            table = r.Table,
        };
    }
    catch (Exception e)
    {
        return new { ok = false, err = e.GetType().Name + ": " + e.Message, variants = new List<object?[]>(), resistant = new List<string>(), regions = new List<object?[]>(), results = "", table = "" };
    }
}).ToList();
File.WriteAllText(args[3], JsonSerializer.Serialize(output));
