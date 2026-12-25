// Driver of protein_search_oracle.py (B18 R2-WP3/4): "hits SETS OUT [algorithms]" writes hits, RBH pairs and timings;
// "inparanoid SETS IPHITS" compares FindInParanoidGroups with the groups built from blastp hits.
using System.Diagnostics;
using System.Text.Json;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Analysis.ComparativeGenomics;

if (args[0] == "hits")
{
    var algos = args.Length > 3 ? args[3].Split(',').Select(Enum.Parse<ProteinSearchAlgorithm>).ToArray()
        : Enum.GetValues<ProteinSearchAlgorithm>();
    var times = new Dictionary<string, double>();
    using var w = new StreamWriter(args[2]);
    foreach (var line in File.ReadLines(args[1]))
    {
        var j = JsonDocument.Parse(line).RootElement;
        Gene[] Read(string n) => j.GetProperty(n).EnumerateArray().Select((e, i) => new Gene($"{n}{i}", "g", 0, 1, '+', e.GetString()!)).ToArray();
        var a = Read("a"); var b = Read("b");
        var res = new Dictionary<string, object>();
        foreach (var alg in algos)
        {
            var sw = Stopwatch.StartNew();
            var hits = SearchProteinHits(a, b, 10, BlastCompositionAdjustment.Mode.Conditional, alg);
            times[alg + " search10"] = times.GetValueOrDefault(alg + " search10") + sw.Elapsed.TotalSeconds;
            sw.Restart();
            var rbh = FindOrthologsByAlignment(a, b, algorithm: alg).Select(p => new object[] { p.Gene1Id, p.Gene2Id }).ToArray();
            times[alg + " rbh"] = times.GetValueOrDefault(alg + " rbh") + sw.Elapsed.TotalSeconds;
            res[alg + "_hits"] = hits.Select(h => new object[] { h.QueryId, h.SubjectId, h.BitScore, h.EValue, h.QueryStart, h.QueryStart + h.QueryMatchSpan - 1, h.SubjectStart, h.SubjectStart + h.SubjectMatchSpan - 1, h.AlignmentColumns, h.Identities }).ToArray();
            res[alg + "_rbh"] = rbh;
        }
        var s2 = Stopwatch.StartNew();
        var groups = FindInParanoidGroups(a, b);
        times["inparanoid"] = times.GetValueOrDefault("inparanoid") + s2.Elapsed.TotalSeconds;
        res["groups"] = groups.Count;
        w.WriteLine(JsonSerializer.Serialize(res));
    }
    foreach (var t in times) Console.WriteLine($"{t.Key}: {t.Value:F2} s");
}
else
{
    var sets = File.ReadAllLines(args[1]); var hits = File.ReadAllLines(args[2]);
    int gb = 0, gm = 0, same = 0, seedsSame = 0, members = 0;
    for (int i = 0; i < sets.Length; i++)
    {
        var j = JsonDocument.Parse(sets[i]).RootElement; var h = JsonDocument.Parse(hits[i]).RootElement;
        Gene[] Read(string n) => j.GetProperty(n).EnumerateArray().Select((e, k) => new Gene($"{n}{k}", "g", 0, 1, '+', e.GetString()!)).ToArray();
        var a = Read("a"); var b = Read("b");
        HomologyHit[] Hits(string n) => h.GetProperty(n).EnumerateArray().Select(e => new HomologyHit(e[0].GetString(), e[1].GetString(), e[2].GetDouble(), e[3].GetDouble(), e[4].GetInt32(), e[5].GetInt32(), e[6].GetInt32(), e[7].GetInt32(), e[6].GetInt32(), e[7].GetInt32(), e[8].GetInt32(), e[9].GetInt32()) { QueryStart = e[10].GetInt32(), SubjectStart = e[11].GetInt32() }).ToArray();
        var mine = FindInParanoidGroups(a, b);
        var theirs = FindInParanoidGroupsFromHits(a.Select(g => g.Id).ToList(), b.Select(g => g.Id).ToList(), Hits("ab"), Hits("ba"), Hits("aa"), Hits("bb"));
        string Key(InParanoidGroup g) => $"{g.Score}|{string.Join(",", g.MembersA.Select(m => $"{m.GeneId}:{m.Confidence:F4}").Order())}|{string.Join(",", g.MembersB.Select(m => $"{m.GeneId}:{m.Confidence:F4}").Order())}";
        string Mem(InParanoidGroup g) => $"{string.Join(",", g.MembersA.Select(m => m.GeneId).Order())}|{string.Join(",", g.MembersB.Select(m => m.GeneId).Order())}";
        gb += theirs.Count; gm += mine.Count;
        same += mine.Select(Key).Intersect(theirs.Select(Key)).Count();
        members += mine.Select(Mem).Intersect(theirs.Select(Mem)).Count();
    }
    Console.WriteLine($"groups blastp-fed {gb}, built-in {gm}, same members {members}, identical (score+confidence) {same}");
}
