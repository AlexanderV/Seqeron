// MHC-WEIGHTS-001 — MHCflurry weight pack: config_json architecture validation (M6, M7, M8)
// Evidence: docs/Evidence/MHC-WEIGHTS-001-Evidence.md (S2 point 5 make_network, S4 point 3, Stage A findings
//           A2, A3, A4, A6, A7, A8, A9, A10)
// TestSpec: tests/TestSpecs/MHC-WEIGHTS-001.md (M6, M7, M8)
// Source: MHCflurry 2.5.45 / 2.0.6 (Apache-2.0) class1_neural_network.py make_network (peptide‖allele concatenate,
//         tanh hidden, sigmoid output, Dropout only when dropout_probability > 0, densenet skip topology)
//         https://pypi.org/project/mhcflurry/ ; released hyperparameters of models_class1_pan.selected.20200610
//         (S4 point 3: activation tanh, output_activation sigmoid, batch_normalization false, empty
//         locally_connected/peptide_dense/allele_dense, merge concatenate, left_pad_centered_right_pad max 15,
//         BLOSUM62, num_outputs 1).
// Oracle: tools/review/oracles/B29/mhc_weights_oracle.py synthetic
//         (TestData/Mhcflurry/mhc_weights_synthetic_oracle.jsonl.gz, rows kind="config_case": 3 accept, 21 reject,
//          each with the exact config_json and the reason in `why`).
// Research-grade, alpha, not for clinical or diagnostic use.
//
// Every architecture that the `MHCF` v1 pack cannot represent must be refused loudly: a silent mis-conversion
// (Evidence "Known Failure Modes" 1) would produce plausible but wrong affinities.

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class MhcflurryWeightPack_ParseArchitecture_Tests
{
    private static readonly Dictionary<string, JsonElement> Cases = MhcflurryPackTestData
        .Rows(MhcflurryPackTestData.SyntheticOracle, "config_case")
        .ToDictionary(r => r.GetProperty("name").GetString()!, r => r);

    private static string ConfigJson(string caseName) => Cases[caseName].GetProperty("config_json").GetString()!;

    private static string Why(string caseName) => Cases[caseName].GetProperty("why").GetString()!;

    #region ParseArchitecture(string)

    // M6 — the three accepted oracle cases: the 2020 pan feedforward and with-skip-connections baselines, plus
    // dropout_probability = 0 (make_network adds a Dropout layer only when the probability is > 0, S2 point 5, so a
    // network_json without Dropout layers is the same architecture). Hidden sizes come out in layer order.
    [TestCase("ff_ok", false, Description = "feedforward [3,2] baseline")]
    [TestCase("skip_ok", true, Description = "with-skip-connections [3,2] baseline")]
    [TestCase("dropout_zero_ok", false, Description = "dropout_probability 0 -> no Dropout layers")]
    public void ParseArchitecture_SupportedConfigurations_ReturnTopologyAndHiddenSizes(string caseName, bool skip)
    {
        Assert.That(Cases[caseName].GetProperty("expect").GetString(), Is.EqualTo("accept"),
            $"Oracle case '{caseName}' is an accept case.");

        var architecture = MhcflurryWeightPack.ParseArchitecture(ConfigJson(caseName));

        Assert.Multiple(() =>
        {
            Assert.That(architecture.WithSkipConnections, Is.EqualTo(skip),
                $"'{caseName}': hyperparameters.topology 'with-skip-connections' maps to the densenet wiring (S2 point 5).");
            Assert.That(architecture.HiddenLayerSizes, Is.EqualTo(new[] { 3, 2 }),
                $"'{caseName}': hidden layer sizes are hyperparameters.layer_sizes in order (S4 point 3).");
        });
    }

    // M7 — the 19 unsupported-but-well-formed oracle cases. A hyperparameter or network_json layer the pack cannot
    // represent is a NotSupportedException (TestSpec §2: well-formed but not representable in pack v1), and the
    // message must name the offending key or layer so a mis-conversion cannot pass silently (Stage A A2-A15).
    [TestCase("batch_norm", "batch_normalization", Description = "A4: pack has no gamma/beta/mean/var")]
    [TestCase("relu", "activation", Description = "A2: the pack hard-codes tanh")]
    [TestCase("output_linear", "output_activation", Description = "A3: the pack hard-codes sigmoid")]
    [TestCase("locally_connected", "locally_connected_layers", Description = "A6")]
    [TestCase("peptide_dense", "peptide_dense_layer_sizes", Description = "A6")]
    [TestCase("allele_dense", "allele_dense_layer_sizes", Description = "A6")]
    [TestCase("merge_multiply", "peptide_allele_merge_method", Description = "A8: only concatenate")]
    [TestCase("merge_activation", "peptide_allele_merge_activation", Description = "A8")]
    [TestCase("pad_middle", "alignment_method", Description = "A10: left_pad_centered_right_pad only")]
    [TestCase("max_length_12", "max_length", Description = "A10: max_length 15 fixes the 945-wide peptide block")]
    [TestCase("one_hot_peptide", "vector_encoding_name", Description = "A10: BLOSUM62 only")]
    [TestCase("one_hot_allele", "allele_amino_acid_encoding", Description = "A9: BLOSUM62 only")]
    [TestCase("two_outputs", "num_outputs", Description = "A3: a single sigmoid output")]
    [TestCase("unknown_topology", "topology", Description = "A7: feedforward / with-skip-connections only")]
    [TestCase("no_layers", "layer_sizes", Description = "the pack needs at least one hidden layer")]
    [TestCase("batch_norm_layer_only", "BatchNormalization", Description = "network_json carries a BatchNormalization layer")]
    [TestCase("conv1d_layer", "Conv1D", Description = "A6: Conv1D is not a dense pack layer")]
    [TestCase("units_mismatch", "units", Description = "network_json Dense units disagree with layer_sizes")]
    [TestCase("hidden_activation_in_json", "activation", Description = "network_json Dense activation relu")]
    public void ParseArchitecture_UnsupportedArchitecture_ThrowsNotSupportedNamingTheOffender(
        string caseName, string offender)
    {
        Assert.That(Cases[caseName].GetProperty("expect").GetString(), Is.EqualTo("reject"),
            $"Oracle case '{caseName}' is a reject case ({Why(caseName)}).");

        var ex = Assert.Throws<NotSupportedException>(
            () => MhcflurryWeightPack.ParseArchitecture(ConfigJson(caseName)),
            $"'{caseName}' is well formed but not representable in pack v1: {Why(caseName)}.");

        Assert.That(ex!.Message, Does.Contain(offender),
            $"'{caseName}': the message must name the offending key/layer '{offender}' (Evidence 'Known Failure Modes' 1).");
    }

    // M7 — the whole reject set of the oracle is covered: 21 reject rows, of which the two malformed ones are M8's.
    // This guards against an oracle case silently losing its test.
    [Test]
    public void ParseArchitecture_EveryOracleRejectCase_IsRefused()
    {
        var rejects = Cases.Values
            .Where(c => c.GetProperty("expect").GetString() == "reject")
            .Select(c => c.GetProperty("name").GetString()!)
            .ToList();

        Assert.That(rejects, Has.Count.EqualTo(21),
            "The oracle records 21 reject cases (19 unsupported architectures + 2 malformed).");

        Assert.Multiple(() =>
        {
            foreach (string name in rejects)
            {
                Assert.That(() => MhcflurryWeightPack.ParseArchitecture(ConfigJson(name)),
                    NUnit.Framework.Throws.TypeOf<NotSupportedException>().Or.TypeOf<InvalidDataException>(),
                    $"Oracle reject case '{name}' must not be converted: {Why(name)}.");
            }
        });
    }

    // M8 — malformed input is InvalidDataException, not NotSupportedException: 'malformed_network_json' carries the
    // text "{not json" in place of the Keras model and 'missing_topology' has no topology hyperparameter at all, so
    // neither describes an architecture that could be judged representable.
    [TestCase("malformed_network_json", Description = "network_json is not JSON")]
    [TestCase("missing_topology", Description = "required hyperparameter absent")]
    public void ParseArchitecture_MalformedConfig_ThrowsInvalidData(string caseName)
    {
        Assert.Throws<InvalidDataException>(
            () => MhcflurryWeightPack.ParseArchitecture(ConfigJson(caseName)),
            $"'{caseName}' is malformed input, not an unsupported architecture: {Why(caseName)}.");
    }

    // M8 — argument contracts: null is ArgumentNullException; an empty or non-JSON config string is malformed data;
    // a JSON document without the hyperparameters object cannot be validated against network_json (S2 point 4).
    [Test]
    public void ParseArchitecture_NullEmptyOrNonObject_ThrowArgumentOrInvalidData()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => MhcflurryWeightPack.ParseArchitecture(null!),
                "A null config_json is an argument error.");
            Assert.Throws<InvalidDataException>(() => MhcflurryWeightPack.ParseArchitecture(string.Empty),
                "An empty config_json is malformed (TestSpec M8: 'also null/empty string').");
            Assert.Throws<InvalidDataException>(() => MhcflurryWeightPack.ParseArchitecture("not json at all"),
                "A non-JSON config_json is malformed.");
            Assert.Throws<InvalidDataException>(() => MhcflurryWeightPack.ParseArchitecture("""{"fit_info": []}"""),
                "config_json must carry hyperparameters AND network_json (S2 point 4, TestSpec §2).");
        });
    }

    #endregion
}
