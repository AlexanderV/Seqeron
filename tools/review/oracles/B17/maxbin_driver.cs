// C# side of maxbin_oracle.py. Run by the oracle:
//   dotnet run -c Release maxbin_driver.cs -- cases.json results.json
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/Seqeron.Genomics.Metagenomics.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
using System.Text.Json;
using Seqeron.Genomics.Metagenomics;

var cases = JsonDocument.Parse(File.ReadAllText(args[0])).RootElement;
var results = new List<object>();
foreach (var c in cases.EnumerateArray())
{
    try
    {
        if (c.TryGetProperty("hmm", out var hmm))
        {
            var genes = c.GetProperty("genes").EnumerateArray()
                .Select(g => (g[0].GetString()!, g[1].GetString()!)).ToList();
            var profiles = Seqeron.Genomics.Analysis.Plan7ProfileHmm.ParseAll(new StringReader(File.ReadAllText(hmm.GetString()!))).ToList();
            results.Add(new
            {
                hits = MetagenomicsAnalyzer.FindMaxBinMarkerHits(genes, profiles)
                    .Select(h => $"{h.GeneName} {h.MarkerName} {h.ModelLength} {h.HmmFrom} {h.HmmTo}"),
            });
            continue;
        }

        var contigs = c.GetProperty("contigs").EnumerateArray().Select(e => new MetagenomicsAnalyzer.MaxBinContig(
            e.GetProperty("id").GetString()!, e.GetProperty("seq").GetString()!,
            e.GetProperty("abund").EnumerateArray().Select(v => v.GetDouble()).ToList()));
        var hits = MetagenomicsAnalyzer.ParseHmmsearchDomtblout(c.GetProperty("domtblout").GetString()!);
        var binning = MetagenomicsAnalyzer.BinContigsMaxBin(contigs, hits, new MetagenomicsAnalyzer.MaxBinOptions
        {
            MinContigLength = c.GetProperty("min_length").GetInt32(),
            MaxIterations = c.GetProperty("iterations").GetInt32(),
            ProbabilityThreshold = c.GetProperty("threshold").GetDouble(),
        });
        results.Add(new
        {
            bins = binning.Bins.Select(b => new
            {
                ids = b.Bin.ContigIds, abundance = b.Abundance, completeness = b.MarkerCompleteness,
                size = b.GenomeSize, gc = b.GcPercent,
            }),
            unbinned = binning.Unbinned,
            tooshort = binning.TooShort,
        });
    }
    catch (InvalidOperationException e)
    {
        results.Add(new { error = e.Message });
    }
}

File.WriteAllText(args[1], JsonSerializer.Serialize(results));
