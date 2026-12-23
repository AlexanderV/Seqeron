// MRNA-IVT-001 - shared reader of the independent oracle corpus (Biopython 1.89, ViennaRNA 2.8.0, RefSeq NC_001604.1).
// Oracle: tools/review/oracles/B32/mrna_ivt_template_oracle.py -> TestData/Biopython/mrna_ivt_template_oracle.jsonl.gz
// Research-grade, alpha, not for clinical or diagnostic use.

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

internal static class MrnaIvtTemplate_OracleRows
{
    internal const string Corpus = "mrna_ivt_template_oracle.jsonl";

    private static readonly Lazy<List<JsonElement>> Rows = new(() => OracleData.ReadRows(Corpus));

    internal static IEnumerable<JsonElement> OfKind(string kind) =>
        Rows.Value.Where(r => r.GetProperty("kind").GetString() == kind);

    internal static JsonElement Meta => OfKind("meta").Single();

    internal static JsonElement Named(string kind, string name) =>
        OfKind(kind).Single(r => r.GetProperty("name").GetString() == name);

    /// <summary>The 8 restriction templates T1..T8 (rows of kind restriction_template).</summary>
    internal static IReadOnlyList<JsonElement> Templates => OfKind("restriction_template").ToList();

    internal static JsonElement Template(string prefix) =>
        Templates.Single(r => r.GetProperty("name").GetString()!.StartsWith(prefix, StringComparison.Ordinal));

    internal static string Seq(JsonElement t) => t.GetProperty("sequence").GetString()!;

    internal static int PolyAEnd(JsonElement t) => t.GetProperty("polya_end0").GetInt32();

    /// <summary>Unique (circular) cutters of a template: enzyme, run-off end, extra in the supplied numbering, extra measured from +1 around the circle.</summary>
    internal static IReadOnlyList<(string Enzyme, int RunOffEnd, int Extra, int ExtraFromPlusOne)> UniqueCutters(JsonElement t) =>
        t.GetProperty("unique_cutters_circular").EnumerateArray()
            .Select(u => (u.GetProperty("enzyme").GetString()!, u.GetProperty("runoff_end").GetInt32(), u.GetProperty("extra").GetInt32(), u.GetProperty("extra_from_plus1").GetInt32()))
            .ToList();

    internal static string ReverseComplement(string dna)
    {
        var chars = new char[dna.Length];
        for (int i = 0; i < dna.Length; i++)
        {
            chars[dna.Length - 1 - i] = char.ToUpperInvariant(dna[i]) switch
            {
                'A' => 'T',
                'C' => 'G',
                'G' => 'C',
                'T' => 'A',
                _ => throw new ArgumentException("ACGT only")
            };
        }
        return new string(chars);
    }
}
