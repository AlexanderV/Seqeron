// MRNA-ASSEMBLE-001 - shared reader of the independent oracle corpus (Biopython 1.89 re-assembly, WHO INN 11889, GenBank PP544446.1,
// UniProt P06725 / P03485 / P00750, Nature 2026 Methods, Schubert & Kohlbacher 2016).
// Oracle: tools/review/oracles/B32/mrna_assemble_oracle.py -> TestData/MrnaAssemble/mrna_assemble_oracle.jsonl.gz
// Research-grade, alpha, not for clinical or diagnostic use.

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

internal static class MrnaConstructAssembler_OracleRows
{
    internal const string Corpus = "mrna_assemble_oracle.jsonl";

    internal const string W1 = "schubert_dataset_a_tpa_mitd";
    internal const string W2 = "cassette_27mers_sec_mitd_arca";
    internal const string W3 = "single_epitope_two_stops";
    internal const string W4 = "no_spacer_junction_recreates_epitope";
    internal const string Wb = "bnt162b2_supplied_cds";

    private static readonly Lazy<List<JsonElement>> Rows = new(() => OracleData.ReadRows(Corpus));

    internal static IEnumerable<JsonElement> OfKind(string kind) =>
        Rows.Value.Where(r => r.GetProperty("kind").GetString() == kind);

    internal static JsonElement Worked(string name) =>
        OfKind("worked_example").Single(r => r.GetProperty("name").GetString() == name);

    internal static JsonElement Bnt => OfKind("bnt162b2_reference").Single();

    internal static string Str(JsonElement row, string name) => row.GetProperty(name).GetString()!;

    internal static List<string> Strs(JsonElement row, string name) =>
        row.GetProperty(name).EnumerateArray().Select(e => e.GetString()!).ToList();

    internal static List<(int Start, int End)> Spans(JsonElement row, string name) =>
        row.GetProperty(name).EnumerateArray()
            .Select(e => (e[0].GetInt32(), e[1].GetInt32())).ToList();

    internal static (int Start, int End) Rng(JsonElement row, string name) =>
        (row.GetProperty(name)[0].GetInt32(), row.GetProperty(name)[1].GetInt32());

    /// <summary>Signal element named by its amino acids: the three library signals, else a custom element (the BNT162b2 S signal).</summary>
    internal static SignalElement? SignalOf(JsonElement row)
    {
        string aa = Str(row, "signal");
        if (aa.Length == 0) return null;
        return MrnaSignal.SignalPeptides.FirstOrDefault(s => s.AminoAcids == aa)
               ?? new SignalElement("custom", aa, "oracle row " + Str(row, "name"));
    }

    internal static UtrElement Utr5Of(JsonElement row) =>
        new("oracle-5UTR", UtrPart.FivePrime, Str(row, "utr5"), "oracle row " + Str(row, "name"), Array.Empty<UtrSegment>());

    internal static UtrElement Utr3Of(JsonElement row) =>
        new("oracle-3UTR", UtrPart.ThreePrime, Str(row, "utr3"), "oracle row " + Str(row, "name"), Array.Empty<UtrSegment>());

    internal static CapAnalogue CapOf(JsonElement row) => Str(row, "initiator") switch
    {
        "AG" => MrnaTailCap.Bnt162b2Analogue,
        "G" => MrnaTailCap.Arca,
        var other => throw new ArgumentException("oracle initiator " + other)
    };

    /// <summary>Inputs of an oracle worked example. The CDS is the oracle's explicit (arbitrary, deterministic) back-translation, supplied WITHOUT its stop codons.</summary>
    internal static MrnaConstructOptions SuppliedOptions(JsonElement row) => new()
    {
        Linkers = Strs(row, "linkers"),
        SignalPeptide = SignalOf(row),
        AddMitd = Str(row, "mitd").Length > 0,
        FivePrimeUtr = Utr5Of(row),
        ThreePrimeUtr = Utr3Of(row),
        Cap = CapOf(row),
        PolyATail = Str(row, "polyARna"),
        StopCodons = Strs(row, "stops"),
        CodonMode = CodonMode.Supplied,
        SuppliedCds = Str(row, "cdsBody"),
    };

    /// <summary>The same inputs with the designed-codon path (CodonOptimizer) instead of the supplied CDS.</summary>
    internal static MrnaConstructOptions DesignedOptions(JsonElement row) =>
        SuppliedOptions(row) with { CodonMode = CodonMode.Optimizer, SuppliedCds = null };

    internal static MrnaConstruct AssembleSupplied(string name)
    {
        var row = Worked(name);
        return MrnaConstructAssembler.Assemble(Strs(row, "epitopes"), SuppliedOptions(row));
    }

    internal static MrnaConstruct AssembleDesigned(string name)
    {
        var row = Worked(name);
        return MrnaConstructAssembler.Assemble(Strs(row, "epitopes"), DesignedOptions(row));
    }

    internal static int Count(string text, string pattern)
    {
        int n = 0;
        for (int i = text.IndexOf(pattern, StringComparison.Ordinal); i >= 0; i = text.IndexOf(pattern, i + 1, StringComparison.Ordinal)) n++;
        return n;
    }

    internal static string Rc(string dna) => DnaSequence.GetReverseComplementString(dna);

    internal static string Protein(string cds, bool toFirstStop) =>
        Translator.Translate(cds, toFirstStop: toFirstStop).Sequence;

    internal static (int Start, int End) Tup((int Start, int End) s) => (s.Start, s.End);
}
