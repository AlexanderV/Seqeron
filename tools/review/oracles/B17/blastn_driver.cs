// C# side of blastn_oracle.py:
//   dotnet run -c Release blastn_driver.cs -- cases.jsonl results.jsonl
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/Seqeron.Genomics.Alignment.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
using System.Text.Json;
using Seqeron.Genomics.Alignment;
File.WriteAllLines(args[1], File.ReadLines(args[0]).Select(line =>
{
    var c = JsonDocument.Parse(line).RootElement;
    var subjects = c.GetProperty("subjects").EnumerateArray().Select(x => x.GetString()!).ToList();
    var db = new BlastNucleotideSearch.Database(subjects, c.GetProperty("word").GetInt32());
    var hits = db.Search(c.GetProperty("query").GetString()!, new BlastNucleotideSearch.Options
        { MaxEValue = c.GetProperty("evalue").GetDouble(), PercentIdentity = c.GetProperty("pid").GetDouble() });
    return JsonSerializer.Serialize(hits.Select(h => new object[] { h.SubjectIndex, h.IsReverseStrand ? 1 : 0, h.Score,
        h.QueryStart, h.QueryEnd, h.SubjectStart, h.SubjectEnd, h.Identities, h.Gaps, h.Columns, h.BitScore, h.EValue }));
}));
