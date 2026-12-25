// C# side of multiple_testing_oracle.py. Run by the oracle from a directory outside the repository:
//   dotnet run -c Release multiple_testing_driver.cs -- cases.json results.json
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/Seqeron.Genomics.Metagenomics.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
#:property JsonSerializerIsReflectionEnabledByDefault=true
using System.Text.Json;
using Seqeron.Genomics.Infrastructure;
using Seqeron.Genomics.Metagenomics;

var root = JsonDocument.Parse(File.ReadAllText(args[0])).RootElement;
double[] Doubles(JsonElement e) => e.EnumerateArray().Select(x => x.GetDouble()).ToArray();
string[] Strings(JsonElement e) => e.EnumerateArray().Select(x => x.GetString()!).ToArray();
double? Safe(Func<double> f) { try { var v = f(); return double.IsNaN(v) ? null : v; } catch (InvalidOperationException) { return null; } }

var pvalues = root.GetProperty("pvalues").EnumerateArray().Select(e =>
{
    var p = Doubles(e);
    return new { lambda = Safe(() => StatisticsHelper.StoreyPi0AtLambda(p, 0.05)), lambda5 = Safe(() => StatisticsHelper.StoreyPi0AtLambda(p, 0.5)),
                 boot = Safe(() => StatisticsHelper.StoreyPi0Bootstrap(p)) };
}).ToList();

var tests = root.GetProperty("tests").EnumerateArray().Select(c =>
{
    var x = Doubles(c.GetProperty("x"));
    var y = Doubles(c.GetProperty("y"));
    var alt = Enum.Parse<TestAlternative>(c.GetProperty("alternative").GetString()!);
    var method = Enum.Parse<StatisticsHelper.RankTestMethod>(c.GetProperty("method").GetString()!);
    var r = MetagenomicsAnalyzer.MannWhitneyU(x, y, alt, c.GetProperty("continuity").GetBoolean(), method);
    var welch = StatisticsHelper.WelchTTestPValue(x, y, alt);
    return new { p = r.PValue, u1 = r.U1, welch = double.IsNaN(welch) ? (double?)null : welch };
}).ToList();

var pathways = root.GetProperty("pathways").EnumerateArray().Select(c =>
{
    var db = c.GetProperty("db").EnumerateObject().ToDictionary(p => p.Name, p => (IReadOnlyCollection<string>)Strings(p.Value));
    var options = new MetagenomicsAnalyzer.PathwayEnrichmentOptions(CorrectOverAllPathways: c.GetProperty("all").GetBoolean())
    {
        PAdjustMethod = Enum.Parse<PAdjustMethod>(c.GetProperty("adjust").GetString()!),
        Pi0Method = Enum.Parse<MetagenomicsAnalyzer.PathwayPi0Method>(c.GetProperty("pi0").GetString()!)
    };
    return MetagenomicsAnalyzer.FindPathwayEnrichment(Strings(c.GetProperty("query")), db, Strings(c.GetProperty("background")), options)
        .Where(r => c.GetProperty("all").GetBoolean() || r.Overlap > 0)
        .Select(r => new object?[] { r.Pathway, r.PValue, r.AdjustedPValue, double.IsNaN(r.QValue) ? null : r.QValue }).ToList();
}).ToList();

File.WriteAllText(args[1], JsonSerializer.Serialize(new { pvalues, tests, pathways }));
