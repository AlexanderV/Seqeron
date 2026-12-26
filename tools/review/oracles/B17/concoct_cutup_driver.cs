// C# side of concoct_cutup_oracle.py. Run by the oracle:
//   dotnet run -c Release concoct_cutup_driver.cs -- cases.json results.json
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/Seqeron.Genomics.Metagenomics.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
using System.Text;
using System.Text.Json;
using Seqeron.Genomics.Metagenomics;

var cases = JsonDocument.Parse(File.ReadAllText(args[0])).RootElement;
var results = new List<object>();
foreach (var c in cases.EnumerateArray())
{
    try
    {
        if (c.TryGetProperty("lines", out var lines))
        {
            var merge = MetagenomicsAnalyzer.MergeCutupClustering(lines.EnumerateArray().Select(l =>
                new MetagenomicsAnalyzer.ConcoctAssignment(l[0].GetString()!, l[1].GetInt32())).ToList());
            results.Add(new
            {
                csv = "contig_id,cluster_id\n" + string.Concat(merge.Assignments.Select(a => $"{a.ContigId},{a.ClusterId}\n")),
                conflicts = merge.Conflicts.Select(x => new object[]
                {
                    x.ContigId, x.Votes.Select(v => new[] { v.ClusterId, v.Parts }).ToArray(), x.ChosenClusterId,
                }).ToArray(),
            });
            continue;
        }

        var chunks = MetagenomicsAnalyzer.CutUpContigs(
            c.GetProperty("contigs").EnumerateArray().Select(e => (e[0].GetString()!, e[1].GetString()!)),
            c.GetProperty("chunk").GetInt32(), c.GetProperty("overlap").GetInt32(), c.GetProperty("merge").GetBoolean()).ToList();
        var fasta = new StringBuilder();
        foreach (var chunk in chunks)
        {
            fasta.Append('>').Append(chunk.ContigId).Append('\n').Append(chunk.Sequence).Append('\n');
        }

        var original = c.GetProperty("contigs").EnumerateArray().ToDictionary(e => e[0].GetString()!, e => e[1].GetString()!);
        results.Add(new
        {
            fasta = fasta.ToString(),
            bed = MetagenomicsAnalyzer.ToCutUpBed(chunks),
            starts = chunks.All(x => original[x.OriginalContigId].AsSpan(x.Start, x.Sequence.Length).SequenceEqual(x.Sequence)),
        });
    }
    catch (Exception e)
    {
        results.Add(new { error = e.GetType().Name });
    }
}

File.WriteAllText(args[1], JsonSerializer.Serialize(results));
