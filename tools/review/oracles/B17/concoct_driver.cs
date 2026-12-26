// C# side of concoct_oracle.py. Run by the oracle from a directory outside the repository:
//   dotnet run -c Release concoct_driver.cs -- cases.json results.json
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/Seqeron.Genomics.Metagenomics.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
using System.Reflection;
using System.Text.Json;
using Seqeron.Genomics.Metagenomics;

var cases = JsonDocument.Parse(File.ReadAllText(args[0])).RootElement;
var fit = typeof(MetagenomicsAnalyzer).GetMethod("FitConcoctVbgmm", BindingFlags.NonPublic | BindingFlags.Static)!;
var results = new List<object>();
foreach (var c in cases.EnumerateArray())
{
    try
    {
        if (c.TryGetProperty("matrix", out var matrix))
        {
            var x = matrix.EnumerateArray().Select(r => r.EnumerateArray().Select(v => v.GetDouble()).ToArray()).ToArray();
            var labels = (int[])fit.Invoke(null,
                [x, c.GetProperty("clusters").GetInt32(), (uint)c.GetProperty("seed").GetInt32(), c.GetProperty("iterations").GetInt32(), CancellationToken.None])!;
            results.Add(new { labels });
            continue;
        }

        var contigs = c.GetProperty("contigs").EnumerateArray().Select(e => new MetagenomicsAnalyzer.ConcoctContig(
            e.GetProperty("id").GetString()!, e.GetProperty("seq").GetString()!,
            e.TryGetProperty("cov", out var cov) && cov.ValueKind == JsonValueKind.Array
                ? cov.EnumerateArray().Select(v => v.GetDouble()).ToList() : null)).ToList();
        var o = c.GetProperty("options");
        var options = new MetagenomicsAnalyzer.ConcoctOptions
        {
            Clusters = o.GetProperty("clusters").GetInt32(),
            KmerLength = o.GetProperty("k").GetInt32(),
            LengthThreshold = o.GetProperty("length").GetInt32(),
            ReadLength = o.GetProperty("read").GetInt32(),
            TotalPercentagePca = o.GetProperty("pca").GetInt32(),
            Seed = o.GetProperty("seed").GetInt32(),
            Iterations = o.GetProperty("iterations").GetInt32(),
            NoCoverageNormalization = o.GetProperty("nonorm").GetBoolean(),
            NoTotalCoverage = o.GetProperty("nototal").GetBoolean(),
        };
        var r = MetagenomicsAnalyzer.BinContigsConcoct(contigs, options);
        results.Add(new
        {
            assign = r.Assignments.ToDictionary(a => a.ContigId, a => a.ClusterId),
            pca = r.TransformedData,
        });
    }
    catch (Exception e)
    {
        results.Add(new { error = (e.InnerException ?? e).Message });
    }
}

File.WriteAllText(args[1], JsonSerializer.Serialize(results));
