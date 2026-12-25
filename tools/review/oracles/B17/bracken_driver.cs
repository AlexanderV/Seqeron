// C# side of bracken_oracle.py. Run by the oracle from a directory outside the repository:
//   dotnet run -c Release bracken_driver.cs -- cases.json results.json
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/Seqeron.Genomics.Metagenomics.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
using System.Globalization;
using System.Text.Json;
using Seqeron.Genomics.Metagenomics;

var output = JsonDocument.Parse(File.ReadAllText(args[0])).RootElement.EnumerateArray().Select(c =>
{
    var tree = new TaxonomyTree(c.GetProperty("nodes").EnumerateArray().Select(n =>
        new TaxonNode(n[0].GetInt32(), n[1].GetString()!, n[2].GetString()!, n[3].GetInt32())));
    var refs = c.GetProperty("refs").EnumerateArray().Select(r => (r[0].GetInt32(), r[1].GetString()!)).ToList();
    int k = c.GetProperty("k").GetInt32();
    int readLength = c.GetProperty("readLength").GetInt32();
    var database = MetagenomicsAnalyzer.BuildKmerDatabase(refs, tree, k);
    var built = MetagenomicsAnalyzer.BuildBrackenKmerDistribution(refs, database, tree, k, readLength);
    var runs = c.GetProperty("runs").EnumerateArray().Select(run =>
    {
        using var reader = new StreamReader(run.GetProperty("distribution").GetString()!);
        var distribution = MetagenomicsAnalyzer.ParseBrackenKmerDistribution(reader);
        var reads = run.GetProperty("reads").EnumerateArray().ToDictionary(p => p[0].GetInt32(), p => p[1].GetInt64());
        var level = run.GetProperty("level").GetString();
        long threshold = run.GetProperty("threshold").GetInt64();
        try
        {
            var r = MetagenomicsAnalyzer.EstimateBrackenAbundance(reads, tree, distribution, level, threshold);
            string F(double v, string format) => v.ToString(format, CultureInfo.InvariantCulture);
            return (object)new
            {
                table = r.Abundances.Select(a => string.Join('\t', a.Name, a.TaxonId, a.Level, a.KrakenAssignedReads,
                    a.AddedReads, a.NewEstimatedReads, F(a.FractionTotalReads, "F5"))).ToList(),
                report = r.Report.Select(l => string.Join('\t', F(l.Percent, "F2"), l.CladeReads, l.DirectReads,
                    l.Level, l.TaxonId, new string(' ', 2 * l.Depth) + l.Name)).ToList(),
                distributed = r.DistributedReads, undistributed = r.UndistributedReads,
            };
        }
        catch (ArgumentException)
        {
            return new { failed = true };
        }
    }).ToList();
    return new
    {
        distribution = built.Select(e => new long[] { e.MappedTaxonId, e.GenomeTaxonId, e.MappedKmers, e.TotalKmers }),
        runs,
    };
}).ToList();
File.WriteAllText(args[1], JsonSerializer.Serialize(output));
