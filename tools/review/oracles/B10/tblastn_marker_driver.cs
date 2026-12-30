// B10 P2 driver for tblastn_marker_words_oracle.py: build it as the Program.cs of a console project that references
// Seqeron.Genomics.Chromosome (it brings Seqeron.Genomics.Alignment), then pass the built DLL to the oracle.  Usage: driver IN.jsonl OUT.jsonl
using System.Text.Json;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Chromosome;

using var writer = new StreamWriter(args[1]);
foreach (string line in File.ReadLines(args[0]))
{
    var root = JsonDocument.Parse(line).RootElement;
    var contigs = root.GetProperty("contigs").EnumerateArray().Select((c, i) => ($"c{i}", c.GetString()!)).ToList();
    if (root.TryGetProperty("mode", out var mode))
    {
        // BlastTranslatedSearch: tblastn -subject -dbsize, word size 3 (mode 3, -threshold 13) or 5 (mode 5, tblastn-fast)
        int word = mode.GetInt32();
        var found = BlastTranslatedSearch.Search([root.GetProperty("marker").GetString()!], contigs.Select(c => c.Item2).ToList(),
            new BlastTranslatedSearch.Options
            {
                WordSize = word,
                Threshold = word == 3 ? 13 : 19.3,
                WordRules = BlastLongWordRules.BlastPlus212, // the oracle program is BLAST+ 2.12.0
                MaxEValue = root.GetProperty("evalue").GetDouble(),
                EffectiveDatabaseLength = 1_000_000,
            });
        writer.WriteLine(JsonSerializer.Serialize(found.Select(h => new object[]
        {
            $"c{h.SubjectIndex}", h.Frame > 0 ? "+" : "-", Math.Min(h.SubjectStart, h.SubjectEnd) - 1,
            Math.Max(h.SubjectStart, h.SubjectEnd) - 1, h.QueryStart, h.QueryEnd, h.BitScore, h.EValue,
            h.AlignedQuery.Zip(h.AlignedSubject).Count(p => p.First == p.Second) / (double)h.AlignedQuery.Length,
        })));
        continue;
    }

    var hits = GenomeAssemblyAnalyzer.FindProteinMarkerHits(root.GetProperty("marker").GetString()!, contigs,
        maxEValue: root.GetProperty("evalue").GetDouble(), sumStatistics: root.GetProperty("sum").GetBoolean(),
        compositionBasedStatistics: (GenomeAssemblyAnalyzer.CompositionBasedStatistics)root.GetProperty("cbs").GetInt32());
    writer.WriteLine(JsonSerializer.Serialize(hits.Select(h => new object[]
        { h.SequenceId, h.Strand.ToString(), h.Start, h.End, h.MarkerStart, h.MarkerEnd, h.BitScore, h.EValue, h.Identity })));
}
