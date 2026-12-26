// C# side of prodigal_truncation_oracle.py. Run from a directory outside the repository:
//   dotnet run -c Release prodigal_truncation_driver.cs -- <work dir>/cases.tsv
//   dotnet run -c Release prodigal_truncation_driver.cs -- genes <work dir>/big.fa <work dir>/ref.tsv
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/Seqeron.Genomics.Annotation.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
using System.Globalization;
using System.Reflection;
using System.Text;
using Seqeron.Genomics.Annotation;

if (args[0] == "genes")
{
    var contigs = File.ReadAllText(args[1]).Split('>', StringSplitOptions.RemoveEmptyEntries)
        .Select(r => string.Concat(r.Split('\n', StringSplitOptions.RemoveEmptyEntries).Skip(1))).ToList();
    var model = GenomeAnnotator.TrainRbsModel(contigs, true, true, 11, 70);
    var found = Enumerable.Range(contigs.Count - 6, 6)
        .SelectMany(i => GenomeAnnotator.PredictGenesProdigal(contigs[i], model, maskNRuns: true).Select(g => $"c{i}\t{g.Start + 1}\t{g.End}\t{g.Strand}"))
        .ToHashSet();
    var reference = File.ReadAllLines(args[2]).Where(l => l.Length > 0).ToHashSet();
    int diff = reference.Except(found).Count() + found.Except(reference).Count();
    Console.WriteLine($"{reference.Count} reference genes, {found.Count} library genes, {diff} differ");
    return;
}

var method = typeof(GenomeAnnotator).Assembly.GetType("Seqeron.Genomics.Annotation.ProdigalEngine")!
    .GetMethod("TrainingInput", BindingFlags.NonPublic | BindingFlags.Static)!;
int total = 0, differ = 0;
foreach (string line in File.ReadAllLines(args[0]))
{
    string[] f = line.Split('\t');
    var lengths = f[0].Split(',').Select(int.Parse).ToArray();
    int width = int.Parse(f[1]), seed = int.Parse(f[2]);
    var records = lengths.Select((length, r) => Record(seed + r, length)).ToList();
    var (sequence, _) = ((string, IReadOnlyList<string>))method.Invoke(null, [records, width])!;
    int gc = 0;
    foreach (char c in sequence)
        if (c is 'G' or 'C')
            gc++;
    string actual = $"{sequence.Length}\t{(100.0 * gc / sequence.Length).ToString("F2", CultureInfo.InvariantCulture)}";
    total++;
    if (actual != $"{f[3]}\t{f[4]}")
    {
        differ++;
        Console.WriteLine($"DIFFER {f[0][..Math.Min(80, f[0].Length)]} width {width}: prodigal {f[3]} {f[4]}, library {actual}");
    }
}

Console.WriteLine($"{total} cases, {differ} differ");

static string Record(int seed, int length)
{
    long state = seed;
    var unit = new char[4099];
    for (int i = 0; i < unit.Length; i++)
    {
        state = (state * 1103515245 + 12345) % (1L << 31);
        unit[i] = "ACGT"[(int)((state >> 16) % 4)];
    }

    var sb = new StringBuilder(length);
    while (sb.Length < length)
        sb.Append(unit, 0, Math.Min(unit.Length, length - sb.Length));
    return sb.ToString();
}
