// B10 F4300 driver for blast_special_residues_oracle.py: build it as the Program.cs of a console project that references
// Seqeron.Genomics.Alignment, then pass the built DLL to the oracle.  Usage: driver IN.jsonl OUT.jsonl
using System.Text.Json;
using Seqeron.Genomics.Alignment;

using var writer = new StreamWriter(args[1]);
foreach (string line in File.ReadLines(args[0]))
{
    var root = JsonDocument.Parse(line).RootElement;
    string query = root.GetProperty("query").GetString()!;
    var subjects = root.GetProperty("subjects").EnumerateArray().Select(s => s.GetString()!).ToList();
    int word = root.GetProperty("word").GetInt32();
    double evalue = root.GetProperty("evalue").GetDouble();
    if (root.GetProperty("program").GetString() == "tblastn")
    {
        var options = new BlastTranslatedSearch.Options
        {
            WordSize = word,
            WordRules = BlastLongWordRules.BlastPlus212,
            MaxEValue = evalue,
            EffectiveDatabaseLength = root.TryGetProperty("dbsize", out var size) ? size.GetInt64() : 1_000_000,
        };
        writer.WriteLine(JsonSerializer.Serialize(BlastTranslatedSearch.Search([query], subjects, options).Select(h => new object[]
        {
            $"c{h.SubjectIndex}", h.Frame > 0 ? "+" : "-", Math.Min(h.SubjectStart, h.SubjectEnd) - 1,
            Math.Max(h.SubjectStart, h.SubjectEnd) - 1, h.QueryStart, h.QueryEnd, h.BitScore, h.EValue,
            h.AlignedQuery.Zip(h.AlignedSubject).Count(p => p.First == p.Second) / (double)h.AlignedQuery.Length, 0,
        })));
        continue;
    }

    var search = new BlastProteinSearch.Options
    {
        WordSize = word,
        WordRules = BlastLongWordRules.BlastPlus212,
        MaxEValue = evalue,
        CompositionBasedStatistics = (BlastCompositionAdjustment.Mode)root.GetProperty("cbs").GetInt32(),
        SegFilterQuery = root.GetProperty("seg").GetString() == "yes",
    };
    writer.WriteLine(JsonSerializer.Serialize(BlastProteinSearch.Search(query, subjects, search).Select(h => new object[]
    {
        $"c{h.SubjectIndex}", "+", h.SubjectStart, h.SubjectEnd, h.QueryStart, h.QueryEnd, h.BitScore, h.EValue,
        h.Identities / (double)h.Columns, h.Positives,
    })));
}
