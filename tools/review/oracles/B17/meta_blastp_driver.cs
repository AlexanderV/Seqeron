// C# side of functional_prediction_oracle.py ("func") and resistance_oracle.py checkrgi ("rgi") / check ("resfinder"):
//   dotnet run -c Release meta_blastp_driver.cs -- func|rgi|resfinder cases.jsonl results.jsonl
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/Seqeron.Genomics.Metagenomics.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
using System.Text.Json;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Metagenomics;

var results = File.ReadLines(args[1]).Select(line =>
{
    var c = JsonDocument.Parse(line).RootElement;
    if (args[0] == "resfinder")
    {
        var contigs = c.GetProperty("contigs").EnumerateArray().Select(q => (q[0].GetString()!, q[1].GetString()!)).ToList();
        var genes = c.GetProperty("genes").EnumerateArray()
            .Select(g => (g[0].GetString()!, g[1].GetString()!, g[0].GetString()!, g.GetArrayLength() > 2 ? g[2].GetString()! : "")).ToList();
        return JsonSerializer.Serialize(new
        {
            hits = MetagenomicsAnalyzer.FindAntibioticResistanceGenes(contigs, genes,
                    c.GetProperty("identity").GetDouble(), c.GetProperty("coverage").GetDouble())
                .Select(h => new object[] { h.ContigId, h.ResistanceGene, h.QueryStart, h.QueryEnd, h.PercentIdentity, h.Coverage, h.ReferenceStart, h.ReferenceEnd }),
        });
    }

    var queries = c.GetProperty("queries").EnumerateArray().Select(q => (q[0].GetString()!, q[1].GetString()!)).ToList();
    if (args[0] == "func")
    {
        var references = c.GetProperty("refs").EnumerateArray()
            .Select(r => new MetagenomicsAnalyzer.FunctionalReference(r[0].GetString()!, r[1].GetString()!, r[0].GetString()!, "", ""))
            .ToList();
        var hits = MetagenomicsAnalyzer.PredictFunctionsByAlignment(queries, references,
                compositionBasedStatistics: (BlastCompositionAdjustment.Mode)c.GetProperty("cbs").GetInt32(),
                segFilterQuery: c.GetProperty("seg").GetBoolean())
            .ToDictionary(a => a.GeneId, a => new object[] { a.Function, a.EValue, a.BitScore });
        return JsonSerializer.Serialize(new { hits });
    }

    var models = c.GetProperty("models").EnumerateArray()
        .Select(m => new MetagenomicsAnalyzer.ResistanceModel(m[0].GetString()!, m[1].GetString()!, m[0].GetString()!, "", m[2].GetDouble()))
        .ToList();
    return JsonSerializer.Serialize(new
    {
        hits = MetagenomicsAnalyzer.FindResistanceGenesByProteinHomology(queries, models, includeLoose: true)
            .Select(h => new object[] { h.GeneId, h.ModelId, h.Category.ToString(), h.BitScore, h.QueryStart, h.QueryEnd, h.SubjectStart, h.SubjectEnd }),
    });
}).ToList();
File.WriteAllLines(args[2], results);
