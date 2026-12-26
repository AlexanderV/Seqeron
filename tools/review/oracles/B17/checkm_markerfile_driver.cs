// C# side of checkm_markerfile_oracle.py: parse each marker file and assess the given hit counts.
using System.Text.Json;
using Seqeron.Genomics.Metagenomics;

var options = new JsonSerializerOptions { PropertyNameCaseInsensitive = true };
foreach (var casePath in File.ReadAllLines(args[0]))
{
    var c = JsonSerializer.Deserialize<Case>(File.ReadAllText(casePath), options)!;
    IReadOnlyDictionary<string, string>? selected = null;
    if (c.Selected is not null)
    {
        using var reader = new StreamReader(c.Selected);
        selected = MetagenomicsAnalyzer.ParseCheckMSelectedMarkerSets(reader);
    }
    object result;
    try
    {
        var file = MetagenomicsAnalyzer.LoadCheckMMarkerFile(c.MarkerFile, selected, c.Exclude);
        result = file.Bins.ToDictionary(b => b.BinId, b => new
        {
            Selected = b.Selected?.Uid,
            Sets = b.MarkerSets.Select(m => new
            {
                m.Uid,
                m.Lineage,
                m.NumGenomes,
                Sets = m.Sets.Select(s => s.MarkerIds),
                Quality = new[] { false, true }.Select(individual =>
                {
                    var q = MetagenomicsAnalyzer.EstimateBinQualityFromMarkerCounts(m.Sets, c.Hits, individual);
                    return new[] { q.Completeness, q.Contamination };
                }),
            }),
        });
    }
    catch (FormatException e)
    {
        result = new { Error = e.Message };
    }
    File.WriteAllText(casePath + ".out", JsonSerializer.Serialize(result));
}

record Case(string MarkerFile, string? Selected, string[] Exclude, Dictionary<string, int> Hits);
