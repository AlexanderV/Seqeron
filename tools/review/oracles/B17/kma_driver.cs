// C# side of kma_oracle.py. Run by the oracle from a directory outside the repository:
//   dotnet run -c Release kma_driver.cs -- cases.json results.json
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/Seqeron.Genomics.Metagenomics.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
using System.Globalization;
using System.Text.Json;
using Seqeron.Genomics.Metagenomics;

CultureInfo.DefaultThreadCurrentCulture = CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;

static List<MetagenomicsAnalyzer.KmaRead> Reads(JsonElement list)
    => list.EnumerateArray().Select(r => new MetagenomicsAnalyzer.KmaRead(r[0].GetString()!, r[1].GetString())).ToList();

var output = JsonDocument.Parse(File.ReadAllText(args[0])).RootElement.EnumerateArray().Select(c =>
{
    try
    {
        var database = c.GetProperty("database").EnumerateArray().Select(p => (p[0].GetString()!, p[1].GetString()!)).ToList();
        var mates = c.GetProperty("mates");
        var hits = MetagenomicsAnalyzer.KmaMapReads(database, Reads(c.GetProperty("reads")),
            mates.ValueKind == JsonValueKind.Null ? null : Reads(mates),
            new MetagenomicsAnalyzer.KmaOptions
            {
                EValue = c.GetProperty("evalue").GetDouble(),
                Nanopore = c.GetProperty("nanopore").GetBoolean(),
                MinimumDepth = c.GetProperty("md").ValueKind == JsonValueKind.Null ? null : c.GetProperty("md").GetDouble(),
            });
        return (object)hits.Select(h => new
        {
            res = string.Join('\t', h.Template, h.Score.ToString(), h.Expected.ToString(), h.TemplateLength.ToString(),
                h.TemplateIdentity.ToString("F2"), h.TemplateCoverage.ToString("F2"), h.QueryIdentity.ToString("F2"),
                h.QueryCoverage.ToString("F2"), h.Depth.ToString("F2"), h.QValue.ToString("F2"), h.PValue.ToString("0.0e+00")),
            t = h.AlignedTemplate,
            s = h.AlignmentMarkers,
            q = h.AlignedQuery,
        }).ToList();
    }
    catch (Exception e)
    {
        return new { error = e.ToString() };
    }
}).ToList();

File.WriteAllText(args[1], JsonSerializer.Serialize(output));
