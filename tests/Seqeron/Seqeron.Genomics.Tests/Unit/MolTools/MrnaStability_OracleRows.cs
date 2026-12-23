// MRNA-STABILITY-001 - shared reader of the independent oracle corpus (original eternagame/DegScore 2.1 code + ViennaRNA 2.8.0 + Wayment-Steele 2021 Table 1).
// Oracle: tools/review/oracles/B32/mrna_stability_oracle.py -> TestData/MrnaStability/mrna_stability_oracle.jsonl.gz
// Research-grade, alpha, not for clinical or diagnostic use.

using System.Text.Json;
using Seqeron.Genomics.Tests.Helpers;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

internal static class MrnaStability_OracleRows
{
    internal const string Corpus = "mrna_stability_oracle.jsonl";

    private static readonly Lazy<List<JsonElement>> Rows = new(() => OracleData.ReadRows(Corpus));

    internal static List<JsonElement> OfKind(string kind) =>
        Rows.Value.Where(r => r.GetProperty("kind").GetString() == kind).ToList();

    internal static string Str(JsonElement row, string name) => row.GetProperty(name).GetString()!;

    internal static double Num(JsonElement row, string name) => row.GetProperty(name).GetDouble();

    internal static int Int(JsonElement row, string name) => row.GetProperty(name).GetInt32();

    /// <summary>Descends a path of object properties (for example <c>Node(row, "vienna", "plain")</c>).</summary>
    internal static JsonElement Node(JsonElement row, params string[] path)
    {
        var e = row;
        foreach (string p in path) e = e.GetProperty(p);
        return e;
    }

    internal static double[] Doubles(JsonElement array) => array.EnumerateArray().Select(x => x.GetDouble()).ToArray();

    internal static double[] Doubles(JsonElement row, params string[] path) => Doubles(Node(row, path));

    /// <summary>The 20 tool unit-test rows (EternaFold structure given) as (row, sequence, structure).</summary>
    internal static List<JsonElement> Units() => OfKind("unit");

    internal static string Title(JsonElement construct) => Str(construct, "title");
}
