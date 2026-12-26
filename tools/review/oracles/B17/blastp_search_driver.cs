// Driver of blastp_search_oracle.py: BlastProteinSearch on the sets of SETS with one configuration.
// usage: <exe> SETS OUT EVALUE CBS(0..3) SEG(0|1) [SOFT(0|1)] [SW(0|1)]
using System.Text.Json;
using Seqeron.Genomics.Alignment;

var evalue = double.Parse(args[2], System.Globalization.CultureInfo.InvariantCulture);
var options = new BlastProteinSearch.Options
{
    MaxEValue = evalue,
    CompositionBasedStatistics = (BlastCompositionAdjustment.Mode)int.Parse(args[3]),
    SegFilterQuery = args[4] == "1",
    SoftMasking = args.Length > 5 && args[5] == "1",
    SmithWatermanTraceback = args.Length > 6 && args[6] == "1",
    MaxTargetSequences = 100000,
};
using var output = new StreamWriter(args[1]);
foreach (var line in File.ReadLines(args[0]))
{
    var j = JsonDocument.Parse(line).RootElement;
    string[] Read(string n) => j.GetProperty(n).EnumerateArray().Select(e => e.GetString()!).ToArray();
    var database = new BlastProteinSearch.Database(Read("b"));
    var queries = Read("a");
    var rows = new List<object[]>();
    for (int q = 0; q < queries.Length; q++)
        foreach (var h in database.Search(queries[q], options))
            rows.Add([q, h.SubjectIndex, h.Score, h.EValue, h.QueryStart, h.QueryEnd, h.SubjectStart, h.SubjectEnd, h.Columns, h.Identities]);
    output.WriteLine(JsonSerializer.Serialize(rows));
}
