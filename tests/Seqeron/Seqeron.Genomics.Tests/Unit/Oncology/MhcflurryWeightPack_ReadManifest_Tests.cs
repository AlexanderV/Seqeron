// MHC-WEIGHTS-001 — MHCflurry weight pack: manifest.csv reader (M5, S6)
// Evidence: docs/Evidence/MHC-WEIGHTS-001-Evidence.md (S2 points 2 and 4, S4 points 1 and 3)
// TestSpec: tests/TestSpecs/MHC-WEIGHTS-001.md (M5, S6)
// Source: MHCflurry 2.5.45 / 2.0.6 (Apache-2.0) class1_affinity_predictor.py save/load — manifest columns
//         model_name,allele,config_json; pan models carry allele == "pan-class1". https://pypi.org/project/mhcflurry/
//         RFC 4180 (quoted CSV fields may contain commas; a quote inside a quoted field is doubled).
//         Released archive models_class1_pan.selected.20200610 (S4 point 1: 10 rows, all allele = pan-class1).
// Oracle: tools/review/oracles/B29/mhc_weights_oracle.py synthetic (TestData/Mhcflurry/mhcflurry_tiny_model_dir.zip
//         manifest.csv, written by Python's csv.writer; rows kind="network" give the layer_sizes per model).
// Research-grade, alpha, not for clinical or diagnostic use.

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class MhcflurryWeightPack_ReadManifest_Tests
{
    private const string Header = "model_name,allele,config_json";

    private static IReadOnlyList<MhcflurryWeightPack.ManifestEntry> Parse(string csv)
    {
        using var reader = new StringReader(csv);
        return MhcflurryWeightPack.ReadManifest(reader);
    }

    #region ReadManifest(TextReader)

    // M5 — the synthetic manifest.csv (csv.writer output, config_json quoted because it contains commas and
    // doubled quotes): three rows in file order, every allele "pan-class1" (S2 point 4), and each config_json is
    // valid JSON whose hyperparameters.layer_sizes is the oracle's layer_sizes for that model.
    [Test]
    public void ReadManifest_TinyModelDirectory_ThreePanRowsInOrderWithParsableConfig()
    {
        var networkRows = MhcflurryPackTestData.Rows(MhcflurryPackTestData.SyntheticOracle, "network");
        using var dir = MhcflurryPackTestData.ExtractTinyModelDirectory();

        var entries = Parse(dir.ManifestText);

        Assert.Multiple(() =>
        {
            Assert.That(entries, Has.Count.EqualTo(3), "The synthetic release carries three models (oracle meta.model_names).");
            Assert.That(entries.Select(e => e.ModelName), Is.EqualTo(MhcflurryPackTestData.TinyModelNames),
                "Manifest order is the ensemble order and must be preserved (S4 point 3).");
            for (int i = 0; i < entries.Count; i++)
            {
                Assert.That(entries[i].Allele, Is.EqualTo("pan-class1"),
                    $"Row {i}: pan-allele models carry allele 'pan-class1' (S2 point 4).");
                using var doc = JsonDocument.Parse(entries[i].ConfigJson);
                int[] layerSizes = MhcflurryPackTestData.Integers(
                    doc.RootElement.GetProperty("hyperparameters").GetProperty("layer_sizes"));
                Assert.That(layerSizes, Is.EqualTo(MhcflurryPackTestData.Integers(networkRows[i].GetProperty("layer_sizes"))),
                    $"Row {i}: config_json must survive CSV unquoting and expose hyperparameters.layer_sizes (oracle layer_sizes).");
            }
        });
    }

    // M5 — RFC 4180 unquoting: a quoted field keeps its embedded commas, and a doubled quote ("") decodes to one
    // quote. This is exactly how csv.writer stores config_json (a JSON object full of commas and quotes).
    [Test]
    public void ReadManifest_QuotedFields_DecodeCommasAndDoubledQuotes()
    {
        // The field is quoted and every inner quote is doubled, exactly as Python's csv.writer stores it.
        const string csv = """
            model_name,allele,config_json
            MODEL-1,pan-class1,"{""hyperparameters"": {""layer_sizes"": [3, 2], ""topology"": ""feedforward""}}"

            """;

        var entries = Parse(csv);

        Assert.Multiple(() =>
        {
            Assert.That(entries, Has.Count.EqualTo(1), "One data row follows the header.");
            Assert.That(entries[0].ConfigJson,
                Is.EqualTo("""{"hyperparameters": {"layer_sizes": [3, 2], "topology": "feedforward"}}"""),
                "A quoted field keeps its commas and un-doubles \"\" to \" (RFC 4180).");
            using var doc = JsonDocument.Parse(entries[0].ConfigJson);
            Assert.That(doc.RootElement.GetProperty("hyperparameters").GetProperty("topology").GetString(),
                Is.EqualTo("feedforward"), "The decoded field must be parsable JSON.");
        });
    }

    // S6 — extra columns are tolerated: the 2026 manifest adds checkpoint_* columns next to the three required ones
    // (S2 point 4), so a reader keyed on the header names must ignore unknown columns instead of failing.
    [Test]
    public void ReadManifest_ExtraColumns_AreIgnored()
    {
        const string csv = """
            model_name,allele,config_json,checkpoint_name,fit_info
            MODEL-1,pan-class1,"{""hyperparameters"": {}}",ckpt-1,abc
            MODEL-2,pan-class1,"{""hyperparameters"": {}}",ckpt-2,def

            """;

        var entries = Parse(csv);

        Assert.Multiple(() =>
        {
            Assert.That(entries.Select(e => e.ModelName), Is.EqualTo(new[] { "MODEL-1", "MODEL-2" }),
                "Unknown trailing columns (2026 checkpoint_* fields, S2 point 4) must not break the reader.");
            Assert.That(entries[1].ConfigJson, Is.EqualTo("""{"hyperparameters": {}}"""),
                "config_json must still be taken from its own column, not from the last column.");
        });
    }

    // M5 — a header other than model_name,allele,config_json is not an MHCflurry manifest (S2 point 4); a file with
    // only a header (or no row at all) describes no model and cannot produce an ensemble.
    [Test]
    public void ReadManifest_WrongOrMissingHeaderAndNoRows_ThrowInvalidData()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<InvalidDataException>(() => Parse("name,allele,config\nMODEL-1,pan-class1,{}\n"),
                "The required header is exactly model_name,allele,config_json (S2 point 4).");
            Assert.Throws<InvalidDataException>(() => Parse("model_name,config_json\nMODEL-1,{}\n"),
                "A manifest without the allele column cannot be classified as pan-class1 or allele-specific.");
            Assert.Throws<InvalidDataException>(() => Parse(Header + "\n"),
                "A header-only manifest declares no model (M5/S6: no data rows).");
            Assert.Throws<InvalidDataException>(() => Parse(string.Empty),
                "An empty file is not a manifest.");
            Assert.Throws<ArgumentNullException>(() => MhcflurryWeightPack.ReadManifest(null!),
                "A null reader is an argument error.");
        });
    }

    // S6 — a duplicate model_name would make weights_<name>.npz ambiguous (one file for two rows), and a blank
    // config_json carries no hyperparameters/network_json at all: both are malformed manifests.
    [Test]
    public void ReadManifest_DuplicateModelNameOrBlankConfig_ThrowInvalidData()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<InvalidDataException>(
                () => Parse(Header + "\nMODEL-1,pan-class1,{}\nMODEL-1,pan-class1,{}\n"),
                "Two rows with the same model_name point at one weights_<name>.npz file (S2 point 2).");
            Assert.Throws<InvalidDataException>(
                () => Parse(Header + "\nMODEL-1,pan-class1,\n"),
                "A blank config_json has neither hyperparameters nor network_json (S2 point 4).");
            Assert.Throws<InvalidDataException>(
                () => Parse(Header + "\nMODEL-1,pan-class1\n"),
                "A row with fewer fields than the header is malformed CSV (RFC 4180).");
        });
    }

    #endregion
}
