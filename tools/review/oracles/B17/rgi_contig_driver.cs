// C# side of rgi_contig_oracle.py. Run by the oracle from a directory outside the repository:
//   dotnet run -c Release rgi_contig_driver.cs -- cases.json results.json models.txt
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/Seqeron.Genomics.Metagenomics.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
using System.Text.Json;
using Seqeron.Genomics.Annotation;
using Seqeron.Genomics.Metagenomics;

var metaModels = RbsModel.ParseModels(File.ReadLines(args[2]));
var output = JsonDocument.Parse(File.ReadAllText(args[0])).RootElement.EnumerateArray().Select(c =>
{
    var models = c.GetProperty("models").EnumerateArray().Select(m => new MetagenomicsAnalyzer.RgiModel(
        (MetagenomicsAnalyzer.RgiModelType)m.GetProperty("type").GetInt32(), m.GetProperty("id").GetString()!,
        m.GetProperty("seq").GetString()!, "g", "a", m.GetProperty("cutoff").GetDouble())
    {
        Snps = m.GetProperty("snps").EnumerateArray().Select(s => s.GetString()!).ToList(),
        DnaSequence = m.GetProperty("dna").GetString(),
        IsPartial = m.GetProperty("partial").GetString() != "0",
    }).ToList();
    var contigs = c.GetProperty("contigs").EnumerateArray().Select(p => (p[0].GetString()!, p[1].GetString()!)).ToList();
    var result = MetagenomicsAnalyzer.FindResistanceGenesInContigs(contigs, models, new MetagenomicsAnalyzer.RgiContigOptions
    {
        IncludeLoose = c.GetProperty("loose").GetBoolean(), IncludeNudge = c.GetProperty("nudge").GetBoolean(),
        LowQuality = c.GetProperty("low_quality").GetBoolean(), MetagenomicModels = metaModels,
    });
    var protein = result.ProteinHits.Select(h => new object?[]
    {
        h.Orf.OrfId, h.Hit.ModelId, (int)h.Hit.ModelType, h.Hit.Category.ToString(), h.Hit.Nudged,
        h.Hit.Mutation is null ? "" : h.Hit.Mutation.Original + h.Hit.Mutation.ReferencePosition + h.Hit.Mutation.Change,
        h.ContigQueryStart, h.ContigQueryEnd, h.Orf.Start, h.Orf.End, h.Orf.Strand.ToString(), h.HitStart, h.HitEnd,
        h.Orf.DnaSequence, h.OrfProteinSequence, h.Note ?? "", h.PossibleStart, h.PossibleEnd,
        h.PossibleDnaSequence, h.PossibleProteinSequence, h.MissedBases, h.Hit.BitScore, h.Hit.EValue,
    });
    var rrna = result.RrnaHits.Select(h => new object?[] { h.QueryId, h.ModelId, h.Category.ToString(), h.BitScore });
    return new { protein = protein.ToList(), rrna = rrna.ToList() };
}).ToList();
File.WriteAllText(args[1], JsonSerializer.Serialize(output));
