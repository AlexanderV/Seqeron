// C# side of rgi_bwa_sam_oracle.py. Run from a directory outside the repository:
//   dotnet run -c Release rgi_bwa_sam_driver.cs -- <work dir>/cases.txt
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/Seqeron.Genomics.Metagenomics.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
using Seqeron.Genomics.Metagenomics;

foreach (string dir in File.ReadAllLines(args[0]))
{
    var database = File.ReadAllText(Path.Combine(dir, "reference.fasta")).Split('>', StringSplitOptions.RemoveEmptyEntries)
        .Select(record => record.Split('\n', 2))
        .Select(p => (p[0], p[1].Replace("\n", ""))).ToList();
    List<MetagenomicsAnalyzer.KmaRead>? Reads(string name)
    {
        if (!File.Exists(Path.Combine(dir, name)))
            return null;
        var lines = File.ReadAllLines(Path.Combine(dir, name));
        bool fasta = lines.Length > 0 && lines[0].StartsWith('>');
        int step = fasta ? 2 : 4;
        return Enumerable.Range(0, lines.Length / step)
            .Select(i => new MetagenomicsAnalyzer.KmaRead(lines[step * i + 1], fasta ? null : lines[step * i + 3])
            { Name = lines[step * i][1..] })
            .ToList();
    }

    int threads = int.Parse(File.ReadAllText(Path.Combine(dir, "options.txt")).Trim().Split('=')[1]);
    File.WriteAllText(Path.Combine(dir, "actual.sam"),
        MetagenomicsAnalyzer.BwaMapReadsToSam(database, Reads("r1.fq")!, Reads("r2.fq"), threads));
}
