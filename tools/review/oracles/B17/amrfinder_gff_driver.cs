// C# side of amrfinder_gff_oracle.py. Run from a directory outside the repository:
//   dotnet run -c Release amrfinder_gff_driver.cs -- <db dir> <work dir>/cases.txt
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/Seqeron.Genomics.Metagenomics.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
using Seqeron.Genomics.Metagenomics;

string db = args[0];
if (db == "organisms")
{
    int bad = 0;
    var dirs = File.ReadAllLines(args[1]);
    foreach (string dir in dirs)
    {
        string expected = File.ReadAllText(Path.Combine(dir, "expected_organisms.txt")).Trim('\n');
        string actual = MetagenomicsAnalyzer.AmrOrganismData.ReadDirectory(dir).ToOrganismList();
        if (expected != actual)
        {
            bad++;
            Console.WriteLine($"DIFFER {dir}: [{expected}] [{actual}]");
        }
    }

    Console.WriteLine($"{dirs.Length} databases, {bad} differ");
    return;
}

var database = MetagenomicsAnalyzer.AmrFinderDatabase.Parse(File.ReadAllText(Path.Combine(db, "fam.tsv")),
    File.ReadAllText(Path.Combine(db, "AMRProt.fa")), File.ReadAllText(Path.Combine(db, "AMR.LIB")));
int total = 0, differ = 0, errors = 0, rows = 0;
foreach (string dir in File.ReadAllLines(args[1]))
{
    total++;
    var proteins = Fasta(Path.Combine(dir, "prot.fa"));
    var contigs = File.Exists(Path.Combine(dir, "protein_only")) ? null : Fasta(Path.Combine(dir, "dna.fa"));
    string[] a = File.ReadAllText(Path.Combine(dir, "args.txt")).Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
    string expected = File.ReadAllText(Path.Combine(dir, "expected.tsv")), actual, message = "";
    try
    {
        var annotation = MetagenomicsAnalyzer.ReadAmrGff(File.ReadAllText(Path.Combine(dir, "annot.gff")), proteins, contigs,
            MetagenomicsAnalyzer.ParseAmrAnnotationFormat(a[0]), a.Contains("--pgap"));
        static List<(string, string)>? Ids(List<(string Header, string Sequence)>? r)
            => r?.Select(x => (x.Header.Split(' ')[0], x.Sequence)).ToList();
        var report = MetagenomicsAnalyzer.FindAmrReport(database, Ids(proteins), Ids(contigs), annotation);
        actual = MetagenomicsAnalyzer.ToAmrFinderTsv(report.Hits, true, printNode: true);
    }
    catch (Exception e) when (e is ArgumentException or FormatException)
    {
        actual = "ERROR\n";
        message = e.Message;
    }

    if (expected == "ERROR\n") errors++;
    else rows += expected.Count(c => c == '\n') - 1;
    if (expected != actual)
    {
        differ++;
        File.WriteAllText(Path.Combine(dir, "actual.tsv"), actual + message);
        Console.WriteLine($"DIFFER {dir} {message}");
    }
}

Console.WriteLine($"{total} cases, {errors} reference errors, {rows} reference rows, {differ} differ");

static List<(string Header, string Sequence)> Fasta(string path)
{
    var lines = File.ReadAllLines(path);
    var result = new List<(string, string)>();
    for (int i = 0; i + 1 < lines.Length; i += 2)
        result.Add((lines[i][1..], lines[i + 1]));
    return result;
}
