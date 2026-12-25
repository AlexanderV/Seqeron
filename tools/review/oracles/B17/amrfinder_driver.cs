// C# side of amrfinder_oracle.py. Run from a directory outside the repository:
//   dotnet run -c Release amrfinder_driver.cs -- <db dir> <work dir>/cases_<mode>.txt files|search
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/Seqeron.Genomics.Metagenomics.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
using System.Globalization;
using Seqeron.Genomics.Metagenomics;

string dbDir = args[0], mode = args[2];
if (mode == "stxblast")
{
    // the tblastn of StxTyper as the library runs it: columns qseqid sseqid qstart qend qlen sstart send slen qseq sseq
    var refs = new List<(string Id, string Sequence)>();
    foreach (string record in File.ReadAllText(Path.Combine(dbDir, "stx.prot")).Split('>', StringSplitOptions.RemoveEmptyEntries))
    {
        var lines = record.Split('\n', StringSplitOptions.RemoveEmptyEntries);
        refs.Add((lines[0].Trim(), string.Concat(lines.Skip(1).Select(l => l.Trim()))));
    }

    foreach (string dir in File.ReadAllLines(args[1]))
    {
        var cs = Fasta(Path.Combine(dir, "dna.fa"))!;
        var hits = Seqeron.Genomics.Alignment.BlastTranslatedSearch.Search([.. refs.Select(r => r.Sequence)], [.. cs.Select(c => c.Sequence)],
            new Seqeron.Genomics.Alignment.BlastTranslatedSearch.Options { MaxEValue = 1e-10, EffectiveDatabaseLength = 10000, MaxTargetSequences = 10000, GapExtend = 2, GeneticCodeTable = 11 });
        File.WriteAllLines(Path.Combine(dir, "stxblast_lib.tsv"), hits.Select(h => string.Join('\t', refs[h.QueryIndex].Id, cs[h.SubjectIndex].Id,
            h.QueryStart + 1, h.QueryEnd + 1, refs[h.QueryIndex].Sequence.Length, h.SubjectStart, h.SubjectEnd, cs[h.SubjectIndex].Sequence.Length, h.AlignedQuery, h.AlignedSubject)));
    }

    return;
}

if (mode == "stx")
{
    // StxTyper alone: <dbDir>/stx.prot against dna.fa, rows compared with the stxtyper.tsv of each case
    string stxFasta = File.ReadAllText(Path.Combine(dbDir, "stx.prot"));
    int stxFailed = 0, stxTotal = 0, stxRows = 0;
    foreach (string dir in File.ReadAllLines(args[1]))
    {
        stxTotal++;
        var stxContigs = Fasta(Path.Combine(dir, "dna.fa"))!;
        string actualStx = MetagenomicsAnalyzer.ToAmrFinderTsv(MetagenomicsAnalyzer.FindStxTyperHits(stxContigs, stxFasta), true, printNode: true);
        string expectedStx = File.ReadAllText(Path.Combine(dir, "stxtyper.tsv"));
        stxRows += expectedStx.Count(c => c == '\n') - 1;
        // the header of stxtyper names the first column "Protein identifier"
        string[] e = expectedStx.Split('\n').Skip(1).ToArray(), a = actualStx.Split('\n').Skip(1).ToArray();
        if (!e.SequenceEqual(a))
        {
            stxFailed++;
            File.WriteAllText(Path.Combine(dir, "actual_stx.tsv"), actualStx);
            Console.WriteLine($"DIFFER {dir}");
        }
    }

    Console.WriteLine($"{stxTotal} cases, {stxRows} reference rows, {stxFailed} differ");
    return;
}

var nucleotides = new Dictionary<string, (string Fasta, string Table)>();
foreach (string fasta in Directory.GetFiles(dbDir, "AMR_DNA-*.fa"))
{
    string organism = Path.GetFileNameWithoutExtension(fasta)["AMR_DNA-".Length..];
    nucleotides[organism] = (File.ReadAllText(fasta), File.ReadAllText(Path.ChangeExtension(fasta, ".tsv")));
}

var organisms = MetagenomicsAnalyzer.AmrOrganismData.Parse(
    File.ReadAllText(Path.Combine(dbDir, "taxgroup.tsv")),
    File.ReadAllText(Path.Combine(dbDir, "AMRProt-mutation.tsv")),
    File.ReadAllText(Path.Combine(dbDir, "AMRProt-susceptible.tsv")),
    File.ReadAllText(Path.Combine(dbDir, "AMRProt-suppress.tsv")),
    File.ReadAllText(Path.Combine(dbDir, "AMRProt-susceptible.fa")),
    nucleotides, Environment.GetEnvironmentVariable("STX_PROT") is { } stxProt ? File.ReadAllText(stxProt) : null);
var database = MetagenomicsAnalyzer.AmrFinderDatabase.Parse(
    File.ReadAllText(Path.Combine(dbDir, "fam.tsv")),
    File.ReadAllText(Path.Combine(dbDir, "AMRProt.fa")),
    File.ReadAllText(Path.Combine(dbDir, "AMR.LIB")),
    organisms);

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
    MetagenomicsAnalyzer.AmrFinderReport report;
    if (mode == "files")
    {
        string slow = Path.Combine(dir, "tblastn_slow"), nucleotide = Path.Combine(dir, "blastn");
        var translated = contigs is null ? null : Blast(Path.Combine(dir, "tblastn")).Concat(File.Exists(slow) ? Blast(slow) : []).ToList();
        string stx = Path.Combine(dir, "stxtyper.tsv");
        report = MetagenomicsAnalyzer.ClassifyAmrReport(database,
            proteins is null ? null : Blast(Path.Combine(dir, "blastp")),
            translated,
            proteins is null ? null : Hmm(dir),
            options, loci, contigs?.ToDictionary(c => c.Id, c => c.Sequence.Length),
            File.Exists(nucleotide) ? Blast(nucleotide) : null, contigs,
            // amrfinder runs StxTyper for Escherichia with --plus on nucleotides (the stxtyper search is compared in mode stx)
            options.Organism == "Escherichia" && options.Plus && contigs is not null && Environment.GetEnvironmentVariable("STX_PROT") is { } stxFile
                ? MetagenomicsAnalyzer.FindStxTyperHits(contigs, File.ReadAllText(stxFile))
                : null);
    }
    else
    {
        report = MetagenomicsAnalyzer.FindAmrReport(database, proteins, contigs, loci, options);
    }

    var hits = report.Hits;
    string expected = File.ReadAllText(Path.Combine(dir, "expected.tsv"));
    bool withContigs = contigs is not null || loci is not null;
    string actual = MetagenomicsAnalyzer.ToAmrFinderTsv(hits, withContigs, printNode: true);
    string allFile = Path.Combine(dir, "expected_all.tsv");
    if (File.Exists(allFile) && File.ReadAllText(allFile) != MetagenomicsAnalyzer.ToAmrFinderTsv(report.AllMutations, withContigs, printNode: true))
    {
        failed++;
        File.WriteAllText(Path.Combine(dir, "actual_all.tsv"), MetagenomicsAnalyzer.ToAmrFinderTsv(report.AllMutations, withContigs, printNode: true));
        Console.WriteLine($"DIFFER (mutation_all) {dir}");
    }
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
            "-O" => o with { Organism = a[++i].Replace('~', ' ') },
            "--gpipe_org" => o with { GpipeOrganism = true },
            "--report_common" => o with { ReportCommon = true },
            "--mutation_all" => o with { MutationAll = true },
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
