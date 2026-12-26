// C# side of resfinder_run_oracle.py. Run by the oracle from a directory outside the repository:
//   dotnet run -c Release resfinder_run_driver.cs -- cases.json results.json
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/Seqeron.Genomics.Metagenomics.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
using System.Text.Json;
using Seqeron.Genomics.Metagenomics;

static Dictionary<string, string> Fasta(string dir)
    => Directory.GetFiles(dir, "*.fsa").ToDictionary(f => Path.GetFileNameWithoutExtension(f), File.ReadAllText);

static string Read(string dir, string file) => File.ReadAllText(Path.Combine(dir, file));

var points = new Dictionary<string, MetagenomicsAnalyzer.PointFinderDatabase>();

MetagenomicsAnalyzer.PointFinderDatabase Point(string dir, string classes)
{
    if (points.TryGetValue(dir, out var cached))
        return cached;
    var fasta = File.ReadAllLines(Path.Combine(dir, "genes.txt")).Select(l => l.Trim()).Where(l => l.Length > 0).Distinct()
        .ToDictionary(g => g, g => Read(dir, g + ".fsa"));
    return points[dir] = MetagenomicsAnalyzer.PointFinderDatabase.Parse(
        Read(dir, "genes.txt"), Read(dir, "phenotypes.txt"), fasta,
        File.Exists(Path.Combine(dir, "RNA_genes.txt")) ? Read(dir, "RNA_genes.txt") : null, classes);
}

static IEnumerable<(string, string)> Records(string file)
{
    string? name = null;
    var sequence = new System.Text.StringBuilder();
    foreach (var raw in File.ReadLines(file))
    {
        string line = raw.Trim();
        if (line.StartsWith('>'))
        {
            if (name is not null)
                yield return (name, sequence.ToString());
            name = line[1..];
            sequence.Clear();
        }
        else
        {
            sequence.Append(line);
        }
    }

    if (name is not null)
        yield return (name, sequence.ToString());
}

var output = JsonDocument.Parse(File.ReadAllText(args[0])).RootElement.EnumerateArray().Select(c =>
{
    try
    {
        string res = c.GetProperty("resdb").GetString()!;
        string classes = Read(res, "antibiotic_classes.txt");
        MetagenomicsAnalyzer.DisinFinderDatabaseFiles? disinfectant = null;
        if (c.GetProperty("disdb").GetString() is { } dis)
        {
            disinfectant = new(Fasta(dis), Read(dis, "phenotypes.txt"), Read(dis, "disinfectant_classes.txt"), Read(dis, "config"));
        }

        var database = MetagenomicsAnalyzer.ResFinderDatabase.Parse(Fasta(res), Read(res, "phenotypes.txt"), classes,
            Read(res, "config"), Read(res, "phenotype_panels.txt"), disinfectant);
        string? pointDir = c.GetProperty("pointdb").GetString();
        var point = pointDir is null ? null : Point(pointDir, classes);
        var options = new MetagenomicsAnalyzer.ResFinderRunOptions
        {
            Acquired = c.GetProperty("acquired").GetBoolean(),
            IdentityThreshold = c.GetProperty("identity").GetDouble(),
            CoverageThreshold = c.GetProperty("coverage").GetDouble(),
            Species = c.GetProperty("species").GetString(),
            SampleName = c.GetProperty("sample").GetString()!,
            OutputAlignments = c.GetProperty("aln").GetBoolean(),
            PointFinder = new MetagenomicsAnalyzer.PointFinderOptions
            {
                IdentityThreshold = c.GetProperty("pointIdentity").GetDouble(),
                CoverageThreshold = c.GetProperty("pointCoverage").GetDouble(),
                IncludeUnknownMutations = c.GetProperty("unknown").GetBoolean(),
            },
        };

        MetagenomicsAnalyzer.ResFinderRunResult r;
        if (c.TryGetProperty("reads", out var reads))
        {
            r = MetagenomicsAnalyzer.RunResFinderOnReads(
                reads.EnumerateArray().Select(p => new MetagenomicsAnalyzer.KmaRead(p[0].GetString()!, p[1].GetString())).ToList(),
                null, database, options, point,
                pointDir is null ? null : Directory.GetFiles(pointDir, "*.fsa").Order(StringComparer.Ordinal).SelectMany(Records).ToList());
        }
        else
        {
            r = MetagenomicsAnalyzer.RunResFinder(
                c.GetProperty("contigs").EnumerateArray().Select(p => (p[0].GetString()!, p[1].GetString()!)).ToList(),
                database, options, point);
        }

        static string[]? Files(MetagenomicsAnalyzer.ResFinderTextFiles? f)
            => f is null ? null : [f.ResultsTab, f.ResultsTable, f.Results, f.ResistanceGeneSequences, f.HitInGenomeSequences];

        return (object)new
        {
            ok = true, json = r.Json, pheno = r.PhenotypeTable, panel = r.SpeciesPhenotypeTable,
            res = Files(r.ResFinderFiles), dis = Files(r.DisinFinderFiles),
        };
    }
    catch (Exception e)
    {
        return new { ok = false, err = e.GetType().Name + ": " + e.Message + "\n" + e.StackTrace };
    }
}).ToList();
File.WriteAllText(args[1], JsonSerializer.Serialize(output));
