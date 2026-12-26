// C# side of rgi_bwt_oracle.py. Run from a directory outside the repository:
//   dotnet run -c Release rgi_bwt_driver.cs -- <work dir>/cases.txt
// Each case directory holds card.json, out.temp.sam, options.txt (aligner, include_other_models, wildcard, baits) and the
// files those options name; the reports are written next to them as actual.<name>.
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/Seqeron.Genomics.Metagenomics.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
using Seqeron.Genomics.Metagenomics;

foreach (string dir in File.ReadAllLines(args[0]))
{
    string Text(string name) => File.ReadAllText(Path.Combine(dir, name));
    var o = Text("options.txt").Split('\n', StringSplitOptions.RemoveEmptyEntries)
        .Select(l => l.Split('=', 2)).ToDictionary(p => p[0], p => p[1]);
    var aligner = Enum.Parse<MetagenomicsAnalyzer.RgiBwtAligner>(o["aligner"], ignoreCase: true);
    var kma = aligner == MetagenomicsAnalyzer.RgiBwtAligner.Kma
        ? new MetagenomicsAnalyzer.RgiBwtKmaFiles(Text("kma.res"), Text("kma.fsa"), Text("kma.vcf"))
        : null;
    var options = new MetagenomicsAnalyzer.RgiBwtOptions
    {
        Aligner = aligner,
        IncludeOtherModels = o["other"] == "1",
        WildcardIndex = o["wildcard"] == "1" ? Text("index-for-model-sequences.txt") : null,
        Baits = o["baits"] == "1"
            ? new MetagenomicsAnalyzer.RgiBwtBaits(Text("baits_genes.sam"), Text("reads_baits.sam"))
            : null,
    };
    var sam = Text("out.temp.sam");
    if (aligner == MetagenomicsAnalyzer.RgiBwtAligner.Bwa && File.Exists(Path.Combine(dir, "reference.fasta")))
    {
        // In-process rgi bwt -a bwa: map the reads, keep the SAM for --compare and report from it.
        var database = Text("reference.fasta").Split('>', StringSplitOptions.RemoveEmptyEntries)
            .Select(record => record.Split('\n', 2))
            .Select(p => (p[0].TrimEnd('\r'), p[1].Replace("\n", "").Replace("\r", ""))).ToList();
        List<MetagenomicsAnalyzer.KmaRead>? Fastq(string name)
        {
            if (!File.Exists(Path.Combine(dir, name)))
                return null;
            var lines = File.ReadAllLines(Path.Combine(dir, name));
            return Enumerable.Range(0, lines.Length / 4)
                .Select(i => new MetagenomicsAnalyzer.KmaRead(lines[4 * i + 1], lines[4 * i + 3]) { Name = lines[4 * i][1..] })
                .ToList();
        }

        int threads = int.Parse(o.GetValueOrDefault("threads", "1"));
        sam = MetagenomicsAnalyzer.BwaMapReadsToSam(database, Fastq("r1.fq")!, Fastq("r2.fq"), threads);
        File.WriteAllText(Path.Combine(dir, "actual.sam"), sam);
    }

    var r = MetagenomicsAnalyzer.RgiBwtReport(sam, Text("card.json"), kma, options);
    void Write(string name, string? content)
    {
        if (content is not null)
            File.WriteAllText(Path.Combine(dir, "actual." + name), content);
    }

    Write("allele_mapping_data.json", r.AlleleMappingJson);
    Write("allele_mapping_data.txt", r.AlleleMappingData);
    Write("gene_mapping_data.txt", r.GeneMappingData);
    Write("reference_mapping_stats.txt", r.ReferenceMappingStats);
    Write("overall_mapping_stats.txt", r.OverallMappingStats);
    Write("artifacts_mapping_stats.txt", r.ArtifactsMappingStats);
    Write("baits_mapping_stats.txt", r.BaitsMappingStats);
}
