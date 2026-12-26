// C# side of blastp_oracle.py. Run by the oracle:  dotnet run -c Release blastp_driver.cs -- cases.json results.json
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/Seqeron.Genomics.Alignment.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
using System.Text.Json;
using Seqeron.Genomics.Alignment;

var cases = JsonDocument.Parse(File.ReadAllText(args[0])).RootElement;
var output = cases.EnumerateArray().Select(c =>
{
    var database = new BlastProteinSearch.Database(c.GetProperty("db").EnumerateArray().Select(x => x.GetString()!).ToList());
    var options = new BlastProteinSearch.Options
    {
        CompositionBasedStatistics = (BlastCompositionAdjustment.Mode)c.GetProperty("cbs").GetInt32(),
        Seg = c.GetProperty("seg").GetBoolean() ? new SegOptions() : null,
        MaxEValue = c.GetProperty("evalue").GetDouble(),
    };
    return c.GetProperty("queries").EnumerateArray().Select(q => database.Search(q.GetString()!, options)
        .Select(h => new object[] { h.SubjectIndex, h.Score, h.BitScore, h.EValue, h.QueryStart, h.QueryEnd, h.SubjectStart, h.SubjectEnd, h.Identities, h.Positives, h.Gaps, h.Columns })
        .ToList()).ToList();
}).ToList();
File.WriteAllText(args[1], JsonSerializer.Serialize(output));
