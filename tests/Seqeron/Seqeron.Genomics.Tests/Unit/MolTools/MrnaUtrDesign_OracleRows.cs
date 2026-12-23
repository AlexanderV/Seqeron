// MRNA-UTR-001 - shared reader of the independent oracle corpus (WHO INN 11889, Moderna 3.2.S.1.2, RefSeq, GenBank, miRBase, ViennaRNA 2.8.0).
// Oracle: tools/review/oracles/B32/mrna_utr_oracle.py -> TestData/MrnaUtr/mrna_utr_oracle.jsonl.gz
// Research-grade, alpha, not for clinical or diagnostic use.

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

internal static class MrnaUtrDesign_OracleRows
{
    internal const string Corpus = "mrna_utr_oracle.jsonl";

    private static readonly Lazy<List<JsonElement>> Rows = new(() => OracleData.ReadRows(Corpus));

    internal static IEnumerable<JsonElement> OfKind(string kind) =>
        Rows.Value.Where(r => r.GetProperty("kind").GetString() == kind);

    internal static JsonElement ById(string kind, string id) =>
        OfKind(kind).Single(r => r.GetProperty("id").GetString() == id);

    internal static string Str(JsonElement row, string name) => row.GetProperty(name).GetString()!;

    /// <summary>The oracle element sequence (DNA alphabet) of a library id.</summary>
    internal static string ElementSeq(string id) => Str(ById("element", id), "seq");

    internal static readonly string[] FivePrimeIds =
        ["BNT162b2_5UTR", "mRNA-1273_5UTR", "HBA1_5UTR", "HBA2_5UTR", "HBB_5UTR"];

    internal static readonly string[] ThreePrimeIds =
        ["BNT162b2_3UTR", "mRNA-1273_3UTR", "HBA1_3UTR", "HBA2_3UTR", "HBB_3UTR"];

    /// <summary>The miRBase mature miRNA rows as MiRna records (RNA alphabet).</summary>
    internal static IReadOnlyList<MiRnaAnalyzer.MiRna> MiRnas =>
        OfKind("mirna").Select(r => MiRnaAnalyzer.CreateMiRna(Str(r, "name"), Str(r, "seq"))).ToList();

    internal static MiRnaAnalyzer.MiRna MiRna(string name) => MiRnas.Single(m => m.Name == name);

    internal static string ToRna(string s) => s.Replace('T', 'U');

    internal static KozakStrength Strength(string cls) => cls switch
    {
        "strong" => KozakStrength.Strong,
        "adequate" => KozakStrength.Adequate,
        "weak" => KozakStrength.Weak,
        _ => throw new ArgumentException("oracle class " + cls)
    };

    internal static UpstreamAugKind Kind(string kind) => kind switch
    {
        "uORF" => UpstreamAugKind.UpstreamOrf,
        "oORF" => UpstreamAugKind.OverlappingOrf,
        "inframe_extension" => UpstreamAugKind.InFrameExtension,
        _ => throw new ArgumentException("oracle kind " + kind)
    };

    internal static MiRnaAnalyzer.TargetSiteType SiteType(string t) => t switch
    {
        "8mer" => MiRnaAnalyzer.TargetSiteType.Seed8mer,
        "7mer-m8" => MiRnaAnalyzer.TargetSiteType.Seed7merM8,
        "7mer-A1" => MiRnaAnalyzer.TargetSiteType.Seed7merA1,
        "6mer" => MiRnaAnalyzer.TargetSiteType.Seed6mer,
        _ => throw new ArgumentException("oracle site type " + t)
    };
}
