// C# side of aldex2_oracle.R (run by the oracle from a directory outside the repository).
// "instances": R's Dirichlet instances go through the port's denominator selection, log-ratio, tests and effect sizes
// (private members, called by reflection); "full": the public API with its own Monte-Carlo draws.
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/Seqeron.Genomics.Metagenomics.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
#:property JsonSerializerIsReflectionEnabledByDefault=true
using System.Reflection;
using System.Text.Json;
using Seqeron.Genomics.Metagenomics;

object Invoke(string name, params object[] arguments)
{
    var method = typeof(MetagenomicsAnalyzer).GetMethod(name, BindingFlags.NonPublic | BindingFlags.Static)!;
    try { return method.Invoke(null, arguments)!; }
    catch (TargetInvocationException e) { throw e.InnerException!; }
}

var output = JsonDocument.Parse(File.ReadAllText(args[0])).RootElement.EnumerateArray().Select(c =>
{
    var taxa = c.GetProperty("taxa").EnumerateArray().Select(t => t.GetString()!).ToArray();
    int first = c.GetProperty("first").GetInt32();
    var samples = c.GetProperty("counts").EnumerateArray().Select(s => (IReadOnlyDictionary<string, double>)
        s.EnumerateArray().Select((v, f) => (f, v: v.GetDouble())).ToDictionary(p => taxa[p.f], p => p.v)).ToList();
    var options = new MetagenomicsAnalyzer.Aldex2Options
    {
        Denominator = Enum.Parse<MetagenomicsAnalyzer.Aldex2Denominator>(c.GetProperty("denom").GetString()!),
        Paired = c.GetProperty("paired").GetBoolean(),
        MonteCarloSamples = c.GetProperty("mc").GetInt32(),
        Gamma = c.GetProperty("gamma").ValueKind == JsonValueKind.Number ? c.GetProperty("gamma").GetDouble() : null,
        Seed = c.TryGetProperty("seed", out var seed) ? seed.GetInt32() : 1,
        ScaleSamples = c.TryGetProperty("scale", out var w) && w.ValueKind == JsonValueKind.Array
            ? w.EnumerateArray().Select(s => (IReadOnlyList<double>)s.EnumerateArray().Select(v => v.GetDouble()).ToList()).ToList()
            : null,
        DenominatorTaxa = c.GetProperty("user").GetArrayLength() > 0
            ? c.GetProperty("user").EnumerateArray().Select(t => t.GetString()!).ToList() : null
    };
    var c1 = samples.Take(first).ToList();
    var c2 = samples.Skip(first).ToList();
    try
    {
        var full = MetagenomicsAnalyzer.AnalyzeDifferentialAbundanceAldex2(c1, c2, options);
        object? fromInstances = null;
        if (c.TryGetProperty("dirichlet", out var d) && options.Gamma is null)
        {
            var proportions = d.EnumerateArray().Select(s => s.EnumerateArray()
                .Select(m => m.EnumerateArray().Select(v => v.GetDouble()).ToArray()).ToArray()).ToArray();
            var data = Invoke("PrepareAldex2", c1, c2, options);
            var logRatios = options.ScaleSamples is { } scales
                ? Invoke("GivenScaleLogRatios", proportions, scales)
                : Invoke("LogRatios", proportions, data);
            var kept = data.GetType().GetProperty("Taxa")!.GetValue(data)!;
            fromInstances = new
            {
                logRatios,
                rows = Invoke("SummariseAldex2", kept, logRatios, first, options.Paired, new Random(1))
            };
        }
        return (object)new { full, fromInstances };
    }
    catch (ArgumentException e)
    {
        return new { error = e.Message };
    }
}).ToList();
File.WriteAllText(args[1], JsonSerializer.Serialize(output,
    new JsonSerializerOptions { NumberHandling = System.Text.Json.Serialization.JsonNumberHandling.AllowNamedFloatingPointLiterals }));
