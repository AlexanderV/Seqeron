// C# side of amrfinder_oracle.py. Run from a directory outside the repository:
//   dotnet run -c Release amrfinder_driver.cs -- <db dir> <work dir>/cases_<mode>.txt files|search
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/Seqeron.Genomics.Metagenomics.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
using System.Globalization;
using Seqeron.Genomics.Metagenomics;

string dbDir = args[0], mode = args[2];
var database = MetagenomicsAnalyzer.AmrFinderDatabase.Parse(
    File.ReadAllText(Path.Combine(dbDir, "fam.tsv")),
    File.ReadAllText(Path.Combine(dbDir, "AMRProt.fa")),
    File.ReadAllText(Path.Combine(dbDir, "AMR.LIB")));

int failed = 0, total = 0, rows = 0;
var methods = new SortedDictionary<string, int>();
foreach (string dir in File.ReadAllLines(args[1]))
{
    total++;
    var options = Options(File.ReadAllText(Path.Combine(dir, "args.txt")), out bool printNode);
    var proteins = Fasta(Path.Combine(dir, "prot.fa"));
    var contigs = Fasta(Path.Combine(dir, "dna.fa"));
    var loci = File.Exists(Path.Combine(dir, "loci.tsv"))
        ? File.ReadAllLines(Path.Combine(dir, "loci.tsv")).Select(l => l.Split('\t'))
            .Select(f => new MetagenomicsAnalyzer.AmrCodingSequence(f[0], f[1], int.Parse(f[2]), int.Parse(f[3]), f[4] == "+")).ToList()
        : null;
    IReadOnlyList<MetagenomicsAnalyzer.AmrFinderHit> hits;
    if (mode == "files")
    {
        hits = MetagenomicsAnalyzer.ClassifyAmrHits(database,
            proteins is null ? null : Blast(Path.Combine(dir, "blastp")),
            contigs is null ? null : Blast(Path.Combine(dir, "tblastn")),
            proteins is null ? null : Hmm(dir),
            options, loci, contigs?.ToDictionary(c => c.Id, c => c.Sequence.Length));
    }
    else
    {
        hits = MetagenomicsAnalyzer.FindAmrElements(database, proteins, contigs, loci, options);
    }

    string expected = File.ReadAllText(Path.Combine(dir, "expected.tsv"));
    string actual = MetagenomicsAnalyzer.ToAmrFinderTsv(hits, contigs is not null || loci is not null, printNode: true);
    rows += expected.Count(c => c == '\n') - 1;
    int method = contigs is null && loci is null ? 8 : 12;
    foreach (string line in expected.Split('\n').Skip(1).Where(l => l.Length > 0))
        methods[line.Split('\t')[method]] = methods.GetValueOrDefault(line.Split('\t')[method]) + 1;
    if (expected != actual)
    {
        failed++;
        File.WriteAllText(Path.Combine(dir, "actual.tsv"), actual);
        Console.WriteLine($"DIFFER {dir}");
    }
}

Console.WriteLine($"{total} cases, {rows} reference rows, {failed} differ");
Console.WriteLine(string.Join(" ", methods.Select(m => $"{m.Key}={m.Value}")));

static MetagenomicsAnalyzer.AmrFinderOptions Options(string text, out bool printNode)
{
    printNode = true;
    var o = new MetagenomicsAnalyzer.AmrFinderOptions();
    var a = text.Split(' ', StringSplitOptions.RemoveEmptyEntries);
    for (int i = 0; i < a.Length; i++)
    {
        o = a[i] switch
        {
            "--plus" => o with { Plus = true },
            "--ident_min" => o with { MinIdentity = double.Parse(a[++i], CultureInfo.InvariantCulture) },
            "--coverage_min" => o with { MinPartialCoverage = double.Parse(a[++i], CultureInfo.InvariantCulture) },
            "--report_all_equal" => o with { ReportAllEqual = true },
            _ => throw new ArgumentException(a[i]),
        };
    }

    return o;
}

static List<(string Id, string Sequence)>? Fasta(string path)
{
    if (!File.Exists(path))
        return null;
    var result = new List<(string, string)>();
    var lines = File.ReadAllLines(path);
    for (int i = 0; i + 1 < lines.Length; i += 2)
        result.Add((lines[i][1..], lines[i + 1]));
    return result;
}

static IEnumerable<MetagenomicsAnalyzer.AmrAlignment> Blast(string path)
    => File.ReadLines(path).Select(l => l.Split('\t')).Select(f => new MetagenomicsAnalyzer.AmrAlignment(
        f[0], f[1], int.Parse(f[2]), int.Parse(f[3]), int.Parse(f[4]), int.Parse(f[5]), int.Parse(f[6]), int.Parse(f[7]), f[8], f[9]));

static List<MetagenomicsAnalyzer.AmrHmmHit> Hmm(string dir)
{
    var domains = new Dictionary<(string, string), (double Score, int Length, int From, int To)>();
    foreach (var f in Table(Path.Combine(dir, "dom")))
    {
        var key = (f[0], f[4]);
        double score = double.Parse(f[13], CultureInfo.InvariantCulture);
        if (!domains.TryGetValue(key, out var d) || d.Score <= score)
            domains[key] = (score, int.Parse(f[2]), int.Parse(f[17]), int.Parse(f[18]));
    }

    return Table(Path.Combine(dir, "hmmsearch")).Select(f =>
    {
        var d = domains.GetValueOrDefault((f[0], f[3]));
        return new MetagenomicsAnalyzer.AmrHmmHit(f[0], f[3], double.Parse(f[5], CultureInfo.InvariantCulture),
            double.Parse(f[8], CultureInfo.InvariantCulture), d.Length, d.From, d.To);
    }).ToList();

    static IEnumerable<string[]> Table(string path)
        => File.ReadLines(path).Where(l => l.Length > 0 && l[0] != '#').Select(l => l.Split(' ', StringSplitOptions.RemoveEmptyEntries));
}
