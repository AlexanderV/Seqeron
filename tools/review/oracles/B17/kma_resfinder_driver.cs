// C# side of kma_resfinder_oracle.py. Run by the oracle from a directory outside the repository:
//   dotnet run -c Release kma_resfinder_driver.cs -- pointfinder_db resfinder_db cases.json results.json
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/Seqeron.Genomics.Metagenomics.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
using System.Globalization;
using System.Text.Json;
using Seqeron.Genomics.Metagenomics;

CultureInfo.DefaultThreadCurrentCulture = CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;
string pointDb = args[0], resDb = args[1];
string classes = File.ReadAllText(Path.Combine(resDb, "antibiotic_classes.txt"));
var cache = new Dictionary<string, (MetagenomicsAnalyzer.PointFinderDatabase, List<(string, string)>)>();

static List<(string Name, string Sequence)> Fasta(string path)
{
    var records = new List<(string Name, string Sequence)>();
    foreach (var line in File.ReadAllLines(path))
    {
        if (line.StartsWith('>'))
            records.Add((line[1..].Trim(), string.Empty));
        else if (line.Trim().Length > 0)
            records[^1] = (records[^1].Name, records[^1].Sequence + line.Trim());
    }

    return records;
}

var acquired = File.ReadAllLines(Path.Combine(resDb, "config"))
    .Where(l => l.Trim().Length > 0 && !l.StartsWith('#'))
    .Select(l => l.Split('\t')[0].Trim())
    .SelectMany(c => Fasta(Path.Combine(resDb, c + ".fsa")).Select(r => (r.Name, r.Sequence, r.Name.Split('_')[0], c)))
    .ToList();

(MetagenomicsAnalyzer.PointFinderDatabase, List<(string, string)>) Load(string species)
{
    if (cache.TryGetValue(species, out var cached))
        return cached;
    string dir = Path.Combine(pointDb, species);
    string[] genes = File.ReadAllLines(Path.Combine(dir, "genes.txt")).Select(l => l.Trim()).Where(l => l.Length > 0).ToArray();
    var fasta = genes.Distinct().Where(g => File.Exists(Path.Combine(dir, g + ".fsa")))
        .ToDictionary(g => g, g => File.ReadAllText(Path.Combine(dir, g + ".fsa")));
    string rna = Path.Combine(dir, "RNA_genes.txt");
    var database = MetagenomicsAnalyzer.PointFinderDatabase.Parse(
        File.ReadAllText(Path.Combine(dir, "genes.txt")), File.ReadAllText(Path.Combine(dir, "phenotypes.txt")),
        fasta, File.Exists(rna) ? File.ReadAllText(rna) : null, classes,
        MetagenomicsAnalyzer.PointFinderTableFormat.Phenotypes);
    // The records INSTALL.py indexes: every *.fsa of the species directory in name order.
    var templates = Directory.GetFiles(dir, "*.fsa").OrderBy(Path.GetFileName, StringComparer.Ordinal)
        .SelectMany(Fasta).Select(r => (r.Name, r.Sequence)).ToList();
    return cache[species] = (database, templates);
}

static List<MetagenomicsAnalyzer.KmaRead> Reads(JsonElement list)
    => list.EnumerateArray().Select(r => new MetagenomicsAnalyzer.KmaRead(r[0].GetString()!, r[1].GetString())).ToList();

var output = JsonDocument.Parse(File.ReadAllText(args[2])).RootElement.EnumerateArray().Select(c =>
{
    try
    {
        var (database, templates) = Load(c.GetProperty("species").GetString()!);
        var reads = Reads(c.GetProperty("reads"));
        var mates = c.GetProperty("mates").ValueKind == JsonValueKind.Null ? null : Reads(c.GetProperty("mates"));
        var options = new MetagenomicsAnalyzer.PointFinderOptions
        {
            IdentityThreshold = c.GetProperty("identity").GetDouble(),
            IncludeUnknownMutations = c.GetProperty("unknown").GetBoolean(),
            IgnoreIndels = c.GetProperty("ignoreIndels").GetBoolean(),
            IgnoreStopCodons = c.GetProperty("ignoreStops").GetBoolean(),
            Species = c.GetProperty("species").GetString()!,
            Nanopore = c.GetProperty("nanopore").GetBoolean(),
        };
        var r = MetagenomicsAnalyzer.FindPointMutationsInReads(reads, mates, database, options, templates);
        var genes = MetagenomicsAnalyzer.FindAntibioticResistanceGenesInReads(reads, mates, acquired,
            c.GetProperty("acqIdentity").GetDouble(), c.GetProperty("acqCoverage").GetDouble(),
            new MetagenomicsAnalyzer.KmaOptions { Nanopore = c.GetProperty("nanopore").GetBoolean() });
        return new
        {
            ok = true,
            err = (string?)null,
            acquired = genes.Select(g => new object?[] { g.ReferenceId, Math.Round(g.PercentIdentity * 100, 6),
                Math.Round(g.Coverage * 100, 6), g.Depth, g.ReferenceStart, g.ReferenceEnd, g.AlignmentLength, g.ReferenceLength }).ToList(),
            variants = r.Variants.Select(v => new object?[] { v.ReferenceId, v.Name, v.ReferenceStart, v.ReferenceEnd, v.ReferenceCodon, v.VariantCodon, v.NucleotideChange, v.ReferenceAa, v.VariantAa }).ToList(),
            resistant = r.Phenotypes.Where(p => p.Resistant)
                .Select(p => $"{p.Antibiotic}|{string.Join(",", p.Variants.Distinct().Order(StringComparer.Ordinal))}")
                .OrderBy(x => x, StringComparer.Ordinal).ToList(),
            regions = r.Regions.Select(x => new object?[] { x.ReferenceId, Math.Round(x.PercentIdentity, 6), Math.Round(x.Coverage, 6),
                x.Depth, x.ReferenceStart, x.ReferenceEnd, x.AlignmentLength, x.ReferenceLength }).ToList(),
            results = r.Results,
            table = r.Table,
        };
    }
    catch (Exception e)
    {
        return new { ok = false, err = (string?)e.ToString(), acquired = new List<object?[]>(), variants = new List<object?[]>(), resistant = new List<string>(), regions = new List<object?[]>(), results = "", table = "" };
    }
}).ToList();
File.WriteAllText(args[3], JsonSerializer.Serialize(output));
