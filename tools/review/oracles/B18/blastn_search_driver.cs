// Driver of blastn_search_oracle.py (B18, B17 request 2): "SETS OUT" writes, per set, the HSPs of
// ComparativeGenomics.SearchNucleotideHits (gapped, DUST) and of the ungapped search of ANIb (private SearchBlastn).
using System.Reflection;
using System.Text.Json;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Analysis;
using static Seqeron.Genomics.Analysis.ComparativeGenomics;

var type = typeof(ComparativeGenomics);
var search = type.GetMethod("SearchBlastn", BindingFlags.NonPublic | BindingFlags.Static)!;
var subjectType = type.GetNestedType("BlastnSubject", BindingFlags.NonPublic)!;
var optionsType = type.GetNestedType("BlastnOptions", BindingFlags.NonPublic)!;
var statistics = BlastStatistics.GetBlastnGappedParameters(SequenceAligner.BlastDna);

using var writer = new StreamWriter(args[1]);
foreach (var line in File.ReadLines(args[0]))
{
    var j = JsonDocument.Parse(line).RootElement;
    Gene[] Read(string n) => j.GetProperty(n).EnumerateArray()
        .Select((e, i) => new Gene($"{n}{i}", "g", 0, 1, '+', e.GetString()!)).ToArray();
    var q = Read("q");
    var d = Read("d");

    var evalue = j.TryGetProperty("e", out var e0) ? e0.GetDouble() : 10;
    var gapped = SearchNucleotideHits(q, d, evalue)
        .Select(h => new object[] { h.QueryId, h.SubjectId, h.BitScore, h.QueryMatchSpan, h.SubjectMatchSpan, h.AlignmentColumns, h.Identities })
        .ToArray();

    var subjects = (System.Collections.IList)Activator.CreateInstance(typeof(List<>).MakeGenericType(subjectType))!;
    foreach (var g in d)
        subjects.Add(Activator.CreateInstance(subjectType, BindingFlags.Instance | BindingFlags.Public | BindingFlags.NonPublic,
            null, [g.Sequence!], null));
    long length = d.Sum(g => (long)g.Sequence!.Length);
    // BlastnOptions(MaxEValue, FinalXDropBits, Dust)
    var options = Activator.CreateInstance(optionsType, BindingFlags.Instance | BindingFlags.Public | BindingFlags.NonPublic,
        null, [10.0, 100.0, false], null);
    var ungapped = new List<object[]>();
    foreach (var query in q)
    {
        var hits = (System.Collections.IEnumerable)search.Invoke(null, [query.Sequence!, subjects, length, false, options])!;
        foreach (var h in hits)
        {
            int Get(string name) => (int)h.GetType().GetProperty(name)!.GetValue(h)!;
            ungapped.Add([query.Id, $"d{Get("Subject")}", Get("Score"), Get("QuerySpan"), Get("SubjectSpan"), Get("Columns"), Get("Identities")]);
        }
    }

    writer.WriteLine(JsonSerializer.Serialize(new { gapped, ungapped }));
}
