// NEO-PROCESS-001 — MHCflurry processing predictor: model-directory loader and real-weights hand-off
// Evidence: docs/Evidence/NEO-PROCESS-001-Evidence.md (S9 pt 1-4, dataset D-MHCF `real` rows)
// TestSpec: tests/TestSpecs/NEO-PROCESS-001.md (M20, S12)
// Source: mhcflurry 2.5.45 (Apache-2.0) class1_processing_predictor.py; models_class1_presentation.20200611
//         (sha256 6193efee43e768c605b1869b1a7da2b8b89a31140f49cf45449fae17b5b7102e). Weights are NOT committed:
//         M20 needs SEQERON_MHCFLURRY_PROCESSING_DIR (the unpacked archive's `models` directory holding
//         processing_predictor_with_flanks and processing_predictor_without_flanks).
// Research-grade, alpha, not for clinical or diagnostic use.

using System.Text.Json;
using Seqeron.Genomics.Oncology;
using static Seqeron.Genomics.Tests.Unit.Oncology.AntigenProcessingOracle;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class MhcflurryProcessingPredictor_Load_Tests
{
    private const string EnvironmentVariable = "SEQERON_MHCFLURRY_PROCESSING_DIR";

    #region M20 - real weights (hand-off)

    [TestCase("with_flanks")]
    [TestCase("without_flanks")]
    public void M20_RealWeights_ReproduceTheToolOutputs(string variant)
    {
        string? root = Environment.GetEnvironmentVariable(EnvironmentVariable);
        if (string.IsNullOrWhiteSpace(root))
        {
            Assert.Inconclusive($"Hand-off test: set {EnvironmentVariable} to the unpacked models_class1_presentation.20200611 'models' directory " +
                "(135 MB archive, Apache-2.0, sha256 6193efee43e768c605b1869b1a7da2b8b89a31140f49cf45449fae17b5b7102e; weights are not committed). " +
                "The expected values are the committed oracle `real` rows.");
        }
        string directory = Path.Combine(root!, $"processing_predictor_{variant}");
        Assert.That(Directory.Exists(directory), Is.True, $"{directory} must exist");

        var real = Mhcflurry("real").Single(r => Str(r, "variant") == variant);
        var files = real.GetProperty("network_files").EnumerateArray().Select(x => x.GetString()!).ToList();
        Assert.That(Int(real, "n_networks"), Is.EqualTo(8), "S8 pt 4: the final ensemble has 8 models");

        var predictor = MhcflurryProcessingPredictor.Load(directory);
        Assert.That(predictor.NetworkCount, Is.EqualTo(8));

        // Individual networks (same hyperparameters from manifest.csv, own weights file) and the ensemble.
        string[] names = files.Select(f => f["weights_".Length..^".npz".Length]).ToArray();
        var networks = names.Select(name => LoadSingle(directory, name)).ToList(); // one-network ensembles: the mean of one value is the network output
        foreach (var c in real.GetProperty("cases").EnumerateArray())
        {
            string peptide = Str(c, "peptide"), n = Str(c, "n_flank"), cf = Str(c, "c_flank");
            double[] perNetwork = c.GetProperty("per_network_tool").EnumerateArray().Select(x => x.GetDouble()).ToArray();
            for (int i = 0; i < networks.Count; i++)
            {
                Assert.That(networks[i].Predict(peptide, n, cf), Is.EqualTo(perNetwork[i]).Within(2e-6),
                    $"{variant} network {names[i]} on ({peptide}, {n}, {cf}) vs mhcflurry 2.5.45 (S9 pt 1-3)");
            }
            Assert.That(predictor.Predict(peptide, n, cf), Is.EqualTo(Num(c, "ensemble_tool")).Within(2e-6),
                $"{variant} ensemble on ({peptide}, {n}, {cf}) vs mhcflurry 2.5.45 (S9 pt 4)");
        }
    }

    private static MhcflurryProcessingPredictor LoadSingle(string directory, string modelName)
    {
        // Reads one model through a one-row copy of the directory's manifest, so that the per-network value is checked on its own.
        string temp = Path.Combine(Path.GetTempPath(), "seqeron-proc-" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(temp);
        try
        {
            string[] lines = File.ReadAllLines(Path.Combine(directory, "manifest.csv"));
            string row = lines.Single(l => l.StartsWith(modelName + ",", StringComparison.Ordinal));
            File.WriteAllLines(Path.Combine(temp, "manifest.csv"), new[] { lines[0], row });
            File.Copy(Path.Combine(directory, $"weights_{modelName}.npz"), Path.Combine(temp, $"weights_{modelName}.npz"));
            return MhcflurryProcessingPredictor.Load(temp);
        }
        finally
        {
            Directory.Delete(temp, recursive: true);
        }
    }

    #endregion

    #region S12 - manifest reader (synthetic model directory written from the NumPy format specification)

    private static string ConfigJson(JsonElement syntheticRow)
    {
        JsonElement h = syntheticRow.GetProperty("hyperparameters");
        // The released manifest.csv has the columns model_name,config_json (no allele column) and extra hyperparameters.
        return "{\"hyperparameters\": " + h.GetRawText() + ", \"network_json\": \"{}\"}";
    }

    private static byte[] Npz(JsonElement syntheticRow) => MhcflurryPackTestData.NpzOfMembers(
        SyntheticWeights(syntheticRow).Select((w, i) => ($"array_{i}.npy", MhcflurryPackTestData.Npy(w.Shape, w.Data))).ToList());

    private static string Quote(string field) => "\"" + field.Replace("\"", "\"\"") + "\"";

    private static MhcflurryPackTestData.TempModelDirectory WriteDirectory(IReadOnlyList<JsonElement> rows, string manifestHeader = "model_name,config_json")
    {
        var dir = MhcflurryPackTestData.EmptyTempDirectory();
        var lines = new List<string> { manifestHeader };
        foreach (var row in rows)
        {
            string name = Str(row, "name");
            lines.Add($"{name},{Quote(ConfigJson(row))}");
            dir.WriteWeights(name, Npz(row));
        }
        dir.WriteManifest(string.Join("\n", lines) + "\n");
        return dir;
    }

    [Test]
    public void S12_Load_ReadsPerNetworkHyperparametersFromTheManifest()
    {
        var rows = Mhcflurry("synthetic").Where(r => Str(r, "name") is "syn_relu_5_5" or "syn_tanh_5_5" or "syn_noflank" or "syn_3_2").ToList();
        using var dir = WriteDirectory(rows);
        var predictor = MhcflurryProcessingPredictor.Load(dir.ModelDirectory);
        Assert.That(predictor.NetworkCount, Is.EqualTo(4), "one network per manifest row, in file order");
        var cases = rows[0].GetProperty("cases").EnumerateArray().Count();
        for (int i = 0; i < cases; i++)
        {
            double expected = rows.Average(r => Num(r.GetProperty("cases")[i], "tool"));
            var c = rows[0].GetProperty("cases")[i];
            Assert.That(predictor.Predict(Str(c, "peptide"), Str(c, "n_flank"), Str(c, "c_flank")), Is.EqualTo(expected).Within(1e-6),
                "S9 pt 2: a heterogeneous ensemble (relu/tanh, flank 5/5, 0/0, 3/2) read from manifest.csv equals the mean of the tool values");
        }
    }

    [Test]
    public void S12_Load_RejectsMalformedDirectories()
    {
        Assert.Throws<ArgumentNullException>(() => MhcflurryProcessingPredictor.Load(null!));
        Assert.Throws<DirectoryNotFoundException>(() => MhcflurryProcessingPredictor.Load(Path.Combine(Path.GetTempPath(), "seqeron-missing-" + Guid.NewGuid().ToString("N"))));

        var row = Mhcflurry("synthetic").Single(r => Str(r, "name") == "syn_relu_5_5");
        using (var noManifest = MhcflurryPackTestData.EmptyTempDirectory())
        {
            Assert.Throws<InvalidDataException>(() => MhcflurryProcessingPredictor.Load(noManifest.ModelDirectory), "manifest.csv missing");
        }
        using (var wrongHeader = WriteDirectory(new[] { row }, "name,config"))
        {
            Assert.Throws<InvalidDataException>(() => MhcflurryProcessingPredictor.Load(wrongHeader.ModelDirectory), "required columns missing");
        }
        using (var noWeights = WriteDirectory(new[] { row }))
        {
            File.Delete(noWeights.WeightsPath("syn_relu_5_5"));
            Assert.Throws<InvalidDataException>(() => MhcflurryProcessingPredictor.Load(noWeights.ModelDirectory), "weights file missing");
        }
        using (var traversal = WriteDirectory(new[] { row }))
        {
            traversal.WriteManifest("model_name,config_json\n../evil," + Quote(ConfigJson(row)) + "\n");
            Assert.Throws<InvalidDataException>(() => MhcflurryProcessingPredictor.Load(traversal.ModelDirectory), "model name must be a plain file name");
        }
        using (var badConfig = WriteDirectory(new[] { row }))
        {
            badConfig.WriteManifest("model_name,config_json\nsyn_relu_5_5," + Quote("{\"hyperparameters\": {\"n_flank_length\": 5}}") + "\n");
            Assert.Throws<InvalidDataException>(() => MhcflurryProcessingPredictor.Load(badConfig.ModelDirectory), "hyperparameters incomplete");
        }
        using (var notJson = WriteDirectory(new[] { row }))
        {
            notJson.WriteManifest("model_name,config_json\nsyn_relu_5_5,notjson\n");
            Assert.Throws<InvalidDataException>(() => MhcflurryProcessingPredictor.Load(notJson.ModelDirectory), "config_json is not JSON");
        }
        using (var swish = WriteDirectory(new[] { row }))
        {
            string config = ConfigJson(row).Replace("\"relu\"", "\"swish\"");
            swish.WriteManifest("model_name,config_json\nsyn_relu_5_5," + Quote(config) + "\n");
            Assert.Throws<NotSupportedException>(() => MhcflurryProcessingPredictor.Load(swish.ModelDirectory), "unsupported activation");
        }
        using (var mismatch = WriteDirectory(new[] { row }))
        {
            // weights of the 5/5 network declared as a 0/0 network: wrong array count
            string config = ConfigJson(row).Replace("\"n_flank_length\":5", "\"n_flank_length\":0").Replace("\"c_flank_length\":5", "\"c_flank_length\":0");
            mismatch.WriteManifest("model_name,config_json\nsyn_relu_5_5," + Quote(config) + "\n");
            Assert.Throws<InvalidDataException>(() => MhcflurryProcessingPredictor.Load(mismatch.ModelDirectory), "arrays do not fit the declared configuration");
        }
    }

    #endregion
}
