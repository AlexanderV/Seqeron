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
    var r = MetagenomicsAnalyzer.RgiBwtReport(Text("out.temp.sam"), Text("card.json"), kma, options);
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
