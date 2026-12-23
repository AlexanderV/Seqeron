// NEO-PROCESS-001 — shared oracle readers of the antigen-processing tests (test-only, no production logic).
// Evidence: docs/Evidence/NEO-PROCESS-001-Evidence.md (Test Datasets)
// Oracles: tools/review/oracles/B31/neo_process_oracle.py (NetCTL 1.1 / NetCTLpan 1.1 / NetChop 3.1 / IEDB processing API / epytope 4.0.1)
//          tools/review/oracles/B31/neo_process_mhcflurry_oracle.py (mhcflurry 2.5.45, torch 2.16.0+cpu)
// Research-grade, alpha, not for clinical or diagnostic use.

using System.Text.Json;
using Seqeron.Genomics.Oncology;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

internal static class AntigenProcessingOracle
{
    internal const string NetCtlCorpus = "neo_process_oracle.jsonl";
    internal const string MhcflurryCorpus = "neo_process_mhcflurry_oracle.jsonl";

    private static readonly Lazy<List<JsonElement>> NetCtlRows = new(() => OracleData.ReadRows(NetCtlCorpus));
    private static readonly Lazy<List<JsonElement>> MhcflurryRows = new(() => OracleData.ReadRows(MhcflurryCorpus));

    internal const string Alphabet = "ACDEFGHIKLMNPQRSTVWY";

    internal static List<JsonElement> NetCtl(string kind) =>
        NetCtlRows.Value.Where(r => r.GetProperty("kind").GetString() == kind).ToList();

    internal static List<JsonElement> Mhcflurry(string kind) =>
        MhcflurryRows.Value.Where(r => r.GetProperty("kind").GetString() == kind).ToList();

    /// <summary>The 97-residue M2 protein of the corpus (UniProt Q1WPY8 sequence used by the IEDB example).</summary>
    internal static string M2 => NetCtl("proteins").Single().GetProperty("m2").GetString()!;

    /// <summary>The 123-residue protein AAQ10915 of the NetCTL 1.1 shipped example.</summary>
    internal static string NetCtlExampleProtein => NetCtl("proteins").Single().GetProperty("netctl_test").GetString()!;

    internal static string Protein(string key) => key == "m2" ? M2 : NetCtlExampleProtein;

    internal static double Num(JsonElement row, string name) => row.GetProperty(name).GetDouble();

    internal static string Str(JsonElement row, string name) => row.GetProperty(name).GetString()!;

    internal static int Int(JsonElement row, string name) => row.GetProperty(name).GetInt32();

    /// <summary>The matrix of the oracle `matrices` row: position -> residue -> value.</summary>
    internal static JsonElement Matrix(string name) => NetCtl("matrices").Single().GetProperty(name);

    /// <summary>Builds a network from a `synthetic` row (weights in Keras order, hyperparameters of the tool).</summary>
    internal static MhcflurryProcessingNetwork BuildSynthetic(JsonElement row) =>
        MhcflurryProcessingNetwork.Create(SyntheticConfig(row), SyntheticWeights(row));

    internal static ProcessingNetworkConfig SyntheticConfig(JsonElement row)
    {
        JsonElement h = row.GetProperty("hyperparameters");
        return new ProcessingNetworkConfig(
            h.GetProperty("n_flank_length").GetInt32(),
            h.GetProperty("c_flank_length").GetInt32(),
            h.GetProperty("peptide_max_length").GetInt32(),
            h.GetProperty("flanking_averages").GetBoolean(),
            h.GetProperty("convolutional_activation").GetString() == "tanh" ? ProcessingActivation.Tanh : ProcessingActivation.Relu);
    }

    internal static List<ProcessingArray> SyntheticWeights(JsonElement row) =>
        row.GetProperty("weights").EnumerateArray()
            .Select(w => new ProcessingArray(
                w.GetProperty("shape").EnumerateArray().Select(x => x.GetInt32()).ToArray(),
                w.GetProperty("data").EnumerateArray().Select(x => (float)x.GetDouble()).ToArray()))
            .ToList();
}
