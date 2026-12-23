// MRNA-MODNUC-001 - shared reader of the independent oracle corpus (Hudson 2013 Tables 1 and 3 transcription + ViennaRNA 2.8.0 modified-base engine).
// Oracle: tools/review/oracles/B32/mrna_modnuc_oracle.py -> TestData/MrnaModNuc/mrna_modnuc_oracle.jsonl.gz
// Research-grade, alpha, not for clinical or diagnostic use.

using System.Text.Json;
using Seqeron.Genomics.MolTools;
using Seqeron.Genomics.Tests.Helpers;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

internal static class MrnaModifiedNucleosides_OracleRows
{
    internal const string Corpus = "mrna_modnuc_oracle.jsonl";

    private static readonly Lazy<List<JsonElement>> Rows = new(() => OracleData.ReadRows(Corpus));

    internal static List<JsonElement> OfKind(string kind) =>
        Rows.Value.Where(r => r.GetProperty("kind").GetString() == kind).ToList();

    internal static string Str(JsonElement row, string name) => row.GetProperty(name).GetString()!;

    internal static double Num(JsonElement row, string name) => row.GetProperty(name).GetDouble();

    /// <summary>0-based Psi sites of an oracle row as pseudouridine modifications (ViennaRNA's 1-based sites are converted by the oracle).</summary>
    internal static List<NucleosideModification> PsiMods(JsonElement row) =>
        row.GetProperty("sites").EnumerateArray()
            .Select(s => new NucleosideModification(s.GetInt32(), ModifiedNucleoside.Pseudouridine)).ToList();

    internal static List<NucleosideModification> PsiMods(params int[] sites) =>
        sites.Select(s => new NucleosideModification(s, ModifiedNucleoside.Pseudouridine)).ToList();

    /// <summary>The structure rows whose engine terminal rule equals the exterior/multiloop rule of the unit (assumption A3).</summary>
    internal static List<JsonElement> ComparableStructureRows() =>
        OfKind("structure").Where(r => r.GetProperty("engine_rule_equals_exml_rule").GetBoolean()).ToList();

    internal static string RowName(JsonElement r) =>
        $"{Str(r, "seq")}[{string.Join(",", r.GetProperty("sites").EnumerateArray().Select(s => s.GetInt32()))}]";
}
