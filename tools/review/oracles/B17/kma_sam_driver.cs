// C# side of kma_sam_oracle.py. Run by the oracle from a directory outside the repository:
//   dotnet run -c Release kma_sam_driver.cs -- cases.json results.json
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/Seqeron.Genomics.Metagenomics.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
using System.Globalization;
using System.Text.Json;
using Seqeron.Genomics.Metagenomics;

CultureInfo.DefaultThreadCurrentCulture = CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;

static List<MetagenomicsAnalyzer.KmaRead> Reads(JsonElement list, string mate)
    => list.EnumerateArray()
        .Select((r, i) => new MetagenomicsAnalyzer.KmaRead(r[0].GetString()!, r[1].GetString()) { Name = $"r{i}{mate}" })
        .ToList();

static string[] Lines(string text, string skip)
    => text.Split('\n').Where(l => l.Length > 0 && !l.StartsWith(skip, StringComparison.Ordinal)).ToArray();

var output = JsonDocument.Parse(File.ReadAllText(args[0])).RootElement.EnumerateArray().Select(c =>
{
    try
    {
        var database = c.GetProperty("database").EnumerateArray().Select(p => (p[0].GetString()!, p[1].GetString()!)).ToList();
        var mates = c.GetProperty("mates");
        bool interleaved = mates.ValueKind == JsonValueKind.Null;
        var result = MetagenomicsAnalyzer.KmaMapReadsToSam(database, Reads(c.GetProperty("reads"), interleaved ? "" : "/1"),
            interleaved ? null : Reads(mates, "/2"));
        return (object)new
        {
            sam = Lines(result.Sam, "@PG"),
            res = Lines(result.Res, "#"),
            fsa = Lines(result.Fsa, "#"),
            vcf = Lines(result.Vcf, "#"),
        };
    }
    catch (Exception e)
    {
        return new { error = e.ToString() };
    }
}).ToList();

File.WriteAllText(args[1], JsonSerializer.Serialize(output));
