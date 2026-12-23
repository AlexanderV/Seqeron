// MHC-WEIGHTS-001 — MHCflurry weight pack: model-directory -> `MHCF` v1 converter (M9-M12, S1, S2, S4, S5, S9, S10)
// Evidence: docs/Evidence/MHC-WEIGHTS-001-Evidence.md (S4 points 1-4, S5 points 1-3, S6, Stage A A1/A7/A15,
//           "U2 addendum" 6, assumption register ASM-1)
// TestSpec: tests/TestSpecs/MHC-WEIGHTS-001.md (M9, M10, M11, M12, S1, S2, S4, S5, S9, S10; INV-2, INV-5, INV-6)
// Source: MHCflurry 2.5.45 / 2.0.6 (Apache-2.0) class1_affinity_predictor.py, class1_neural_network.py make_network,
//         common.py https://pypi.org/project/mhcflurry/ ; released archives
//         models_class1_pan.selected.20200610 (S4: Keras kernel orientation (in,out), 37-residue pseudosequences,
//         percent_ranks.csv) and models_class1_pan.selected.20260928 (S5: torch orientation (out,in), 39-residue
//         pseudosequences = 1764 inputs, percent_ranks.json -> needs pack v2, out of scope per TestSpec §7 item 1);
//         `MHCF` v1 layout from the MhcflurryAffinityPredictor.LoadWeightPack format documentation;
//         FIPS 180-4 SHA-256 https://csrc.nist.gov/pubs/fips/180-4/upd1/final.
// Oracle: tools/review/oracles/B29/mhc_weights_oracle.py synthetic — TestData/Mhcflurry/mhcflurry_tiny_pack.bin
//         (69,112 B, written by struct.pack from the format specification), mhcflurry_tiny_model_dir.zip, and
//         mhc_weights_synthetic_oracle.jsonl.gz rows kind="meta" / "network" / "config_case".
// Research-grade, alpha, not for clinical or diagnostic use.
//
// Out of this unit (TestSpec §4.3 and §7): C1 percent_ranks.json reader, C2 Conv1D processing network and the
// presentation percentile, C3 the 2.3.0 end-to-end numbers, C4 the MCP workspace-handle variant — all need pack v2.
// C5 (.npy/CSV fuzzing) and C6 (random-pack round-trip property) belong to the heavy tier written once at batch end.

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class MhcflurryWeightPack_ConvertModelDirectory_Tests
{
    private static JsonElement Meta => MhcflurryPackTestData.Row(MhcflurryPackTestData.SyntheticOracle, "meta");

    private static readonly byte[] ExpectedPackPrefix =
    [
        0x4D, 0x48, 0x43, 0x46, // "MHCF"
        0x01, 0x00, 0x00, 0x00, // int32 version = 1
        0x03, 0x00, 0x00, 0x00, // int32 networkCount = 3
    ];

    /// <summary>
    /// Mutates a fresh copy of the synthetic directory and asserts that neither reading nor converting it yields a
    /// pack, and that nothing at all was written to the destination (INV-6).
    /// </summary>
    private static void AssertConversionRefused<TException>(
        Action<MhcflurryPackTestData.TempModelDirectory> mutate, string because)
        where TException : Exception
    {
        using var dir = MhcflurryPackTestData.ExtractTinyModelDirectory();
        mutate(dir);
        using var destination = new MemoryStream();

        Assert.Multiple(() =>
        {
            Assert.Throws<TException>(() => MhcflurryWeightPack.ReadModelDirectory(dir.ModelDirectory), because);
            Assert.Throws<TException>(
                () => MhcflurryWeightPack.ConvertModelDirectory(dir.ModelDirectory, destination), because);
            Assert.That(destination.Length, Is.Zero,
                "INV-6: the exception must be raised before any byte reaches the destination.");
        });
    }

    #region ReadModelDirectory(string)

    // M9 — layer mapping of the synthetic directory: the (0,777) embedding is dropped, the remaining npz arrays pair
    // up as (kernel, bias) per Dense layer in manifest order, and the dimensions follow INV-2 — first input 1722,
    // feedforward in_i = out_{i-1}, skip in_1 = 1722 + out_0 = 1725, output layer (out_last, 1).
    [Test]
    public void ReadModelDirectory_TinyDirectory_MapsLayersInManifestOrder()
    {
        var networkRows = MhcflurryPackTestData.Rows(MhcflurryPackTestData.SyntheticOracle, "network");
        using var dir = MhcflurryPackTestData.ExtractTinyModelDirectory();

        var networks = MhcflurryWeightPack.ReadModelDirectory(dir.ModelDirectory);

        Assert.Multiple(() =>
        {
            Assert.That(networks, Has.Count.EqualTo(3), "Three manifest rows produce three networks, in order.");
            for (int n = 0; n < networks.Count; n++)
            {
                JsonElement row = networkRows[n];
                int[][] expectedShapes = row.GetProperty("layer_shapes").EnumerateArray()
                    .Select(MhcflurryPackTestData.Integers).ToArray();
                double[] kernelSums = MhcflurryPackTestData.Numbers(row.GetProperty("kernel_sum"));
                double[] biasSums = MhcflurryPackTestData.Numbers(row.GetProperty("bias_sum"));

                Assert.That(networks[n].WithSkipConnections, Is.EqualTo(row.GetProperty("skip").GetBoolean()),
                    $"Network {n}: topology comes from hyperparameters.topology (oracle 'skip'; S4 point 3).");
                Assert.That(networks[n].Layers, Has.Count.EqualTo(expectedShapes.Length),
                    $"Network {n}: array_0 (the cleared embedding) is not a layer (S4 point 2); "
                        + $"{expectedShapes.Length} dense layers remain.");

                for (int li = 0; li < expectedShapes.Length; li++)
                {
                    var layer = networks[n].Layers[li];
                    Assert.That(new[] { layer.InDim, layer.OutDim }, Is.EqualTo(expectedShapes[li]),
                        $"Network {n} layer {li}: Keras kernel shape is (in, out) (S4 points 2-4, INV-2).");
                    Assert.That(layer.Kernel, Has.Length.EqualTo(layer.InDim * layer.OutDim),
                        $"Network {n} layer {li}: the kernel is inDim*outDim float32 values, row-major.");
                    Assert.That(layer.Bias, Has.Length.EqualTo(layer.OutDim),
                        $"Network {n} layer {li}: bias length equals outDim (INV-2).");
                    Assert.That(layer.Kernel.Sum(v => (double)v), Is.EqualTo(kernelSums[li]).Within(1e-9),
                        $"Network {n} layer {li}: kernel values must be the npz values (oracle kernel_sum).");
                    Assert.That(layer.Bias.Sum(v => (double)v), Is.EqualTo(biasSums[li]).Within(1e-9),
                        $"Network {n} layer {li}: bias values must be the npz values (oracle bias_sum).");
                }

                Assert.That(networks[n].Layers[0].InDim, Is.EqualTo(MhcflurryAffinityPredictor.NetworkInputLength),
                    $"Network {n}: the first dense layer consumes 945 + 777 = 1722 inputs (S4 point 4).");
                Assert.That(networks[n].Layers[^1].OutDim, Is.EqualTo(1),
                    $"Network {n}: num_outputs = 1, so the output layer is (out_last, 1) (S4 point 3).");
            }
        });
    }

    // M10 (a)-(e) — shape-rule violations in a hand-built npz (written from the NumPy specification, S6). Each is a
    // corrupt/implausible weights file for the declared architecture and must be refused, not reinterpreted:
    //   (a) a with-skip-connections layer 1 whose input is 3 rather than 1722 + 3 = 1725;
    //   (b) a first layer that consumes 1721 instead of 1722 values;
    //   (c) an output kernel (2,2) — num_outputs is 1;
    //   (d) a bias whose length is not outDim;
    //   (e) an odd number of arrays after array_0 (a kernel without its bias).
    [Test]
    public void ReadModelDirectory_ShapeRuleViolations_ThrowInvalidDataAndWriteNothing()
    {
        const string feedForward = "PAN-CLASS1-1-00000000a11ce000";
        const string skip = "PAN-CLASS1-1-00000000a11ce001";

        // (a) skip layer 1 must consume 1722 + 3 = 1725 values (S4 point 4: 1978 = 1722 + 256 in the real models).
        AssertConversionRefused<InvalidDataException>(
            d => d.WriteWeights(skip, MhcflurryPackTestData.NpzOfShapes(
                MhcflurryPackTestData.ModelShapes((1722, 3), (3, 2), (2, 1)))),
            "(a) a with-skip-connections layer 1 with inDim 3 breaks in_1 = 1722 + out_0 (INV-2).");

        // (b) the merged peptide‖allele input is exactly 945 + 777 = 1722 wide.
        AssertConversionRefused<InvalidDataException>(
            d => d.WriteWeights(feedForward, MhcflurryPackTestData.NpzOfShapes(
                MhcflurryPackTestData.ModelShapes((1721, 3), (3, 2), (2, 1)))),
            "(b) a first layer with inDim 1721 cannot consume the 1722-wide input (S4 point 4).");

        // (c) the final Dense has num_outputs = 1 (S4 point 3).
        AssertConversionRefused<InvalidDataException>(
            d => d.WriteWeights(feedForward, MhcflurryPackTestData.NpzOfShapes(
                MhcflurryPackTestData.ModelShapes((1722, 3), (3, 2), (2, 2)))),
            "(c) an output kernel (2,2) contradicts the single sigmoid output (INV-2).");

        // (d) bias length must equal outDim.
        AssertConversionRefused<InvalidDataException>(
            d => d.WriteWeights(feedForward, MhcflurryPackTestData.NpzOfShapes(
                [[0, 777], [1722, 3], [2], [3, 2], [2], [2, 1], [1]])),
            "(d) a bias of length 2 cannot belong to a (1722,3) kernel (INV-2).");

        // (e) Keras get_weights order is kernel-then-bias per layer, so the count after array_0 is even (S2 point 3).
        AssertConversionRefused<InvalidDataException>(
            d => d.WriteWeights(feedForward, MhcflurryPackTestData.NpzOfShapes(
                [[0, 777], [1722, 3], [3], [3, 2], [2], [2, 1]])),
            "(e) an odd number of arrays after array_0 leaves a kernel without its bias (S2 point 3).");
    }

    // M10 (f) — a manifest row whose weights_<model_name>.npz is absent describes a model that cannot be converted
    // (weights_path = join(models_dir, "weights_%s.npz" % model_name), S2 point 2).
    [Test]
    public void ReadModelDirectory_MissingWeightsFileForManifestRow_ThrowsInvalidData()
    {
        AssertConversionRefused<InvalidDataException>(
            d => File.Delete(d.WeightsPath("PAN-CLASS1-1-00000000a11ce002")),
            "(f) a manifest row without its weights npz is an inconsistent model directory.");
    }

    // M10 (g) — the hyperparameters declare with-skip-connections while the stored kernels are feedforward: the
    // declared topology and the shapes must agree, otherwise the forward pass would silently read wrong inputs
    // (Evidence "Known Failure Modes" 1). The feedforward weights of model 0 are paired with the skip config.
    [Test]
    public void ReadModelDirectory_TopologyDisagreesWithKernelShapes_ThrowsInvalidData()
    {
        AssertConversionRefused<InvalidDataException>(
            d => d.WriteManifest(MhcflurryPackTestData.ManifestCsv(
                ("PAN-CLASS1-1-00000000a11ce000", "pan-class1", MhcflurryPackTestData.ConfigCase("skip_ok")))),
            "(g) with-skip-connections requires in_1 = 1725; the feedforward npz stores (3,2) (INV-2).");
    }

    // M10 (h) — allele-specific (pre-2.0) releases mix `pan-class1` with real allele names in the manifest's allele
    // column (S2 point 4, Evidence corner case 7). They are a different model family, out of scope here, so the
    // directory is well formed but not representable: NotSupportedException.
    [Test]
    public void ReadModelDirectory_NonPanClass1Allele_ThrowsNotSupported()
    {
        AssertConversionRefused<NotSupportedException>(
            d => d.WriteManifest(MhcflurryPackTestData.ManifestCsv(
                ("PAN-CLASS1-1-00000000a11ce000", "HLA-A*02:01", MhcflurryPackTestData.ConfigCase("ff_ok")))),
            "(h) an allele-specific manifest row is not a pan-class1 model (S2 point 4).");
    }

    // S5 — two models with an identical architecture but different weights are legitimate (the real release has
    // three [1024,512] models, Evidence corner case 8): both must be kept, in manifest order.
    [Test]
    public void ReadModelDirectory_DuplicateArchitectureDifferentWeights_KeepsBothInOrder()
    {
        using var dir = MhcflurryPackTestData.ExtractTinyModelDirectory();
        var shapes = MhcflurryPackTestData.ModelShapes((1722, 3), (3, 2), (2, 1));
        var first = new List<int[]>(shapes);
        var second = new List<int[]>(shapes);
        dir.WriteManifest(MhcflurryPackTestData.ManifestCsv(
            ("DUP-A", "pan-class1", MhcflurryPackTestData.ConfigCase("ff_ok")),
            ("DUP-B", "pan-class1", MhcflurryPackTestData.ConfigCase("ff_ok"))));
        dir.WriteWeights("DUP-A", MhcflurryPackTestData.NpzOfShapes(first));
        // Different values in the same shapes: scale every weight of the second model.
        var members = new List<(string Name, byte[] Bytes)>();
        for (int i = 0; i < second.Count; i++)
        {
            int count = second[i].Aggregate(1, (a, b) => a * b);
            float[] data = MhcflurryPackTestData.Filler(count, i + 1);
            for (int k = 0; k < data.Length; k++) { data[k] *= 2f; }
            members.Add(($"array_{i}.npy", MhcflurryPackTestData.Npy(second[i], data)));
        }
        dir.WriteWeights("DUP-B", MhcflurryPackTestData.NpzOfMembers(members));

        var networks = MhcflurryWeightPack.ReadModelDirectory(dir.ModelDirectory);

        Assert.Multiple(() =>
        {
            Assert.That(networks, Has.Count.EqualTo(2),
                "Duplicate hyperparameter sets are legitimate and must not be de-duplicated (Evidence corner case 8).");
            Assert.That(networks[0].Layers[0].Kernel.Sum(v => (double)v) * 2.0,
                Is.EqualTo(networks[1].Layers[0].Kernel.Sum(v => (double)v)).Within(1e-6),
                "The second model's weights are twice the first's, so order and identity are preserved.");
        });
    }

    // S10 — directory-level I/O errors: a missing directory, a directory without manifest.csv, and a weights file
    // that is not a zip at all. Nothing may be written to the destination (INV-6).
    [Test]
    public void ConvertModelDirectory_IoErrors_ThrowAndLeaveDestinationUntouched()
    {
        using var destination = new MemoryStream();
        string missing = Path.Combine(Path.GetTempPath(), "seqeron-mhc-weights-absent-" + Guid.NewGuid().ToString("N"));

        Assert.Multiple(() =>
        {
            Assert.Throws<DirectoryNotFoundException>(
                () => MhcflurryWeightPack.ConvertModelDirectory(missing, destination),
                "A model directory that does not exist must be reported as such.");
            Assert.That(destination.Length, Is.Zero, "INV-6: nothing is written for a missing directory.");
        });

        AssertConversionRefused<FileNotFoundException>(
            d => File.Delete(d.ManifestPath),
            "Without manifest.csv there is no model list (S2 point 2).");

        AssertConversionRefused<InvalidDataException>(
            d => d.WriteWeights("PAN-CLASS1-1-00000000a11ce000", [0x00, 0x01, 0x02, 0x03]),
            "A weights file that is not a zip is malformed data (S6 point 1).");
    }

    #endregion

    #region ConvertModelDirectory(string, Stream, bool)

    // M11 — the converter must reproduce, byte for byte, the independent pack that the oracle wrote with struct.pack
    // from the `MHCF` v1 format specification: 69,112 B, sha256 ee656c75...776e, prefix "MHCF" | 01 00 00 00 |
    // 03 00 00 00. The summary reports the same count, size and body digest.
    [Test]
    public void ConvertModelDirectory_TinyDirectory_ReproducesTheOraclePackByteForByte()
    {
        byte[] expected = MhcflurryPackTestData.TinyPack();
        using var dir = MhcflurryPackTestData.ExtractTinyModelDirectory();
        using var destination = new MemoryStream();

        var summary = MhcflurryWeightPack.ConvertModelDirectory(dir.ModelDirectory, destination, appendChecksum: false);
        byte[] actual = destination.ToArray();

        Assert.Multiple(() =>
        {
            Assert.That(expected, Has.Length.EqualTo(Meta.GetProperty("pack_bytes").GetInt32()),
                "The committed pack is the oracle's 69,112-byte artefact.");
            Assert.That(actual[..12], Is.EqualTo(ExpectedPackPrefix),
                "Pack header: magic 'MHCF', int32 version 1, int32 networkCount 3 (little-endian).");
            Assert.That(actual, Is.EqualTo(expected),
                "Conversion must reproduce the independently written `MHCF` v1 pack byte for byte (INV-1).");
            Assert.That(MhcflurryPackTestData.Sha256Hex(actual),
                Is.EqualTo(Meta.GetProperty("pack_sha256").GetString()),
                "sha256 of the body equals the oracle meta.pack_sha256 (FIPS 180-4).");
            Assert.That(summary.NetworkCount, Is.EqualTo(3), "Three networks were converted.");
            Assert.That(summary.Bytes, Is.EqualTo(69112L), "PackSummary.Bytes is the body length in bytes.");
            Assert.That(summary.BodySha256, Is.EqualTo(Meta.GetProperty("pack_sha256").GetString()),
                "PackSummary.BodySha256 is the sha256 of the bytes written (oracle meta.pack_sha256).");
            Assert.That(summary.ModelNames, Is.EqualTo(MhcflurryPackTestData.TinyModelNames),
                "PackSummary.ModelNames lists the manifest model names in pack order (oracle meta.model_names).");
        });
    }

    // M12 — with appendChecksum the body is followed by the 36-byte ASM-1 trailer "MHCS" ‖ SHA-256(body): the exact
    // hex tail recorded by the oracle (hashlib), total 69,112 + 36 = 69,148 B. LoadWeightPack of the predictor
    // ignores trailing bytes, so the trailer is backward compatible.
    [Test]
    public void ConvertModelDirectory_WithChecksum_AppendsMhcsTrailerOfTheBodyDigest()
    {
        string trailerHex = Meta.GetProperty("checksum_trailer_hex").GetString()!;
        using var dir = MhcflurryPackTestData.ExtractTinyModelDirectory();
        using var destination = new MemoryStream();

        var summary = MhcflurryWeightPack.ConvertModelDirectory(dir.ModelDirectory, destination, appendChecksum: true);
        byte[] actual = destination.ToArray();

        Assert.Multiple(() =>
        {
            Assert.That(trailerHex, Has.Length.EqualTo(72), "The trailer is 4 + 32 = 36 bytes (ASM-1).");
            Assert.That(actual, Has.Length.EqualTo(69148),
                "69,112 body bytes plus the 36-byte trailer (ASM-1).");
            Assert.That(actual[..69112], Is.EqualTo(MhcflurryPackTestData.TinyPack()),
                "The body is unchanged by the trailer.");
            Assert.That(Convert.ToHexStringLower(actual[69112..]), Is.EqualTo(trailerHex),
                "The trailer is exactly the oracle's 'MHCS' ‖ sha256(body) (oracle meta.checksum_trailer_hex).");
            Assert.That(summary.Bytes, Is.EqualTo(69148L),
                "PackSummary.Bytes counts everything written, trailer included.");
            Assert.That(summary.BodySha256, Is.EqualTo(Meta.GetProperty("pack_sha256").GetString()),
                "BodySha256 stays the digest of the body only (it is the digest the trailer carries).");
        });
    }

    // S4 / INV-5 — conversion is a pure function of the inputs: converting twice gives identical bytes, and a
    // trailing newline in manifest.csv (pure whitespace, no model change) does not alter the output.
    [Test]
    public void ConvertModelDirectory_RepeatedAndWhitespaceVariedManifest_AreByteIdentical()
    {
        using var first = MhcflurryPackTestData.ExtractTinyModelDirectory();
        using var second = MhcflurryPackTestData.ExtractTinyModelDirectory();
        using var a = new MemoryStream();
        using var b = new MemoryStream();
        using var c = new MemoryStream();

        MhcflurryWeightPack.ConvertModelDirectory(first.ModelDirectory, a, appendChecksum: false);
        MhcflurryWeightPack.ConvertModelDirectory(first.ModelDirectory, b, appendChecksum: false);
        second.WriteManifest(second.ManifestText + "\n");
        MhcflurryWeightPack.ConvertModelDirectory(second.ModelDirectory, c, appendChecksum: false);

        Assert.Multiple(() =>
        {
            Assert.That(b.ToArray(), Is.EqualTo(a.ToArray()),
                "INV-5: two conversions of the same directory produce identical bytes.");
            Assert.That(c.ToArray(), Is.EqualTo(a.ToArray()),
                "INV-5: manifest whitespace is not part of the model and must not change the pack.");
        });
    }

    // S1 — the 2.3.0 (2026) weight release must be detected and refused, never mis-read: its pseudosequences are 39
    // residues (S5 point 1), its percent ranks are percent_ranks.json in the compact-log-survival-linear-v1 format
    // (S5 point 3) and its kernels are torch-oriented (out,in) with 1764 inputs (S5 point 2, Stage A A15/A16).
    // Converting it needs a pack v2 (TestSpec §7 item 1).
    [Test]
    public void ConvertModelDirectory_Release230Markers_ThrowNotSupportedNamingPackV2()
    {
        const string thirtyNine = "HLA-A*01:01,YFGERAMPYQENMAHTDANTLYGIIYRDYTWVARVYRGY";

        AssertNotSupportedPackV2(
            d => File.WriteAllText(Path.Combine(d.ModelDirectory, "allele_sequences.csv"),
                "allele,sequence\n" + thirtyNine + "\n"),
            "a 39-residue pseudosequence is the 2.3.0 table (S5 point 1)");

        AssertNotSupportedPackV2(
            d =>
            {
                File.Delete(Path.Combine(d.ModelDirectory, "percent_ranks.csv"));
                File.WriteAllText(Path.Combine(d.ModelDirectory, "percent_ranks.json"),
                    """{"format": "mhcflurry-percent-ranks-v1", "transforms": {}}""");
            },
            "percent_ranks.json replaces the 2020 histogram CSV in 2.3.0 (S5 point 3)");

        AssertNotSupportedPackV2(
            d => d.WriteWeights("PAN-CLASS1-1-00000000a11ce000", MhcflurryPackTestData.NpzOfMembers(
            [
                ("array_0.npy", MhcflurryPackTestData.Npy([1, 819], new float[819])),
                ("array_1.npy", MhcflurryPackTestData.NpyRaw(
                    "<f4", fortranOrder: false, [1024, 1764], new byte[1024 * 1764 * 4], major: 1)),
                ("array_2.npy", MhcflurryPackTestData.Npy([1024], new float[1024])),
                ("array_3.npy", MhcflurryPackTestData.Npy([1, 1024], new float[1024])),
                ("array_4.npy", MhcflurryPackTestData.Npy([1], new float[1])),
            ], System.IO.Compression.CompressionLevel.Optimal)),
            "a (1024,1764) first kernel is the torch (out,in) orientation of 2.3.0 (S5 point 2)");
    }

    private static void AssertNotSupportedPackV2(
        Action<MhcflurryPackTestData.TempModelDirectory> mutate, string because)
    {
        using var dir = MhcflurryPackTestData.ExtractTinyModelDirectory();
        mutate(dir);
        using var destination = new MemoryStream();

        var ex = Assert.Throws<NotSupportedException>(
            () => MhcflurryWeightPack.ConvertModelDirectory(dir.ModelDirectory, destination),
            $"The 2.3.0 release is out of scope for pack v1: {because}.");

        bool named = ex!.Message.Contains("pack v2", StringComparison.OrdinalIgnoreCase)
            || ex.Message.Contains("2.3.0", StringComparison.Ordinal);
        Assert.Multiple(() =>
        {
            Assert.That(named, Is.True,
                $"The message must say that this release needs pack v2 / is 2.3.0 ({because}); actual: {ex.Message}");
            Assert.That(destination.Length, Is.Zero, "INV-6: nothing is written for an unsupported release.");
        });
    }

    // S2 — info.txt provenance: tab-separated "trained on" / "package" / "hostname" / "user" lines (S2 point 2,
    // S4 point 1). The keys are padded with spaces in the released file, so they must be trimmed, and the values
    // are carried into PackSummary.Provenance.
    [Test]
    public void ReadInfo_AndPackSummaryProvenance_CarryTrainedOnAndPackage()
    {
        string realInfo = MhcflurryPackTestData
            .Row(MhcflurryPackTestData.RealOracle, "meta").GetProperty("info_txt").GetString()!;
        using var dir = MhcflurryPackTestData.ExtractTinyModelDirectory();
        using var destination = new MemoryStream();

        using var realReader = new StringReader(realInfo);
        var real = MhcflurryWeightPack.ReadInfo(realReader);
        using var tinyReader = new StringReader(File.ReadAllText(Path.Combine(dir.ModelDirectory, "info.txt")));
        var tiny = MhcflurryWeightPack.ReadInfo(tinyReader);
        var summary = MhcflurryWeightPack.ConvertModelDirectory(dir.ModelDirectory, destination, appendChecksum: false);

        Assert.Multiple(() =>
        {
            Assert.That(real["trained on"], Is.EqualTo("Wed Jun 10 06:40:35 2020"),
                "The 2020 pan release records its training date in info.txt (S4 point 1, oracle meta.info_txt).");
            Assert.That(real["package"], Is.EqualTo("mhcflurry 1.7.0"),
                "The 2020 pan release was produced by mhcflurry 1.7.0 (S4 point 1).");
            Assert.That(tiny["package"], Is.EqualTo("mhcflurry 1.7.0 (layout only)"),
                "The synthetic directory carries the same key layout with a synthetic value.");
            Assert.That(tiny.ContainsKey("trained on"), Is.True, "'trained on' is a key of info.txt (S2 point 2).");
            Assert.That(summary.Provenance["package"], Is.EqualTo(tiny["package"]),
                "PackSummary.Provenance carries the directory's info.txt (TestSpec S2).");
            Assert.That(summary.Provenance["trained on"], Is.EqualTo(tiny["trained on"]),
                "PackSummary.Provenance carries the training date as well.");
        });
    }

    #endregion

    #region WritePack(Stream, IReadOnlyList<PackNetwork>, bool)

    // M12 — writing the records that ReadModelDirectory produced must give the same bytes as converting the
    // directory in one step (the converter is read-then-write), both without and with the ASM-1 trailer.
    [Test]
    public void WritePack_RecordsFromTheDirectory_EqualTheConvertedPack()
    {
        using var dir = MhcflurryPackTestData.ExtractTinyModelDirectory();
        var networks = MhcflurryWeightPack.ReadModelDirectory(dir.ModelDirectory);
        using var plain = new MemoryStream();
        using var checksummed = new MemoryStream();

        MhcflurryWeightPack.WritePack(plain, networks, appendChecksum: false);
        MhcflurryWeightPack.WritePack(checksummed, networks, appendChecksum: true);

        Assert.Multiple(() =>
        {
            Assert.That(plain.ToArray(), Is.EqualTo(MhcflurryPackTestData.TinyPack()),
                "WritePack of the parsed records reproduces the oracle pack byte for byte.");
            Assert.That(checksummed.ToArray(), Is.EqualTo(MhcflurryPackTestData.TinyPackWithChecksum()),
                "With appendChecksum the body is followed by 'MHCS' ‖ sha256(body) (ASM-1).");
        });
    }

    // M12 — hand-built records are serialised exactly as the `MHCF` v1 specification prescribes: per network an
    // int32 topology (0 feedforward / 1 with-skip-connections) and int32 layer count, then per layer int32 inDim,
    // int32 outDim, inDim*outDim row-major float32 kernel values and outDim float32 bias values.
    [Test]
    public void WritePack_HandBuiltRecords_MatchTheDocumentedByteLayout()
    {
        const int input = MhcflurryAffinityPredictor.NetworkInputLength;
        var hidden = new MhcflurryWeightPack.PackLayer(input, 1, new float[input], [0.5f]);
        var output = new MhcflurryWeightPack.PackLayer(1, 1, [2.0f], [-0.25f]);
        var network = new MhcflurryWeightPack.PackNetwork(false, [hidden, output]);
        using var ms = new MemoryStream();

        MhcflurryWeightPack.WritePack(ms, [network], appendChecksum: false);
        byte[] bytes = ms.ToArray();

        // 4 magic + 4 version + 4 count + 4 topology + 4 layers + (4+4 + 1722*4 + 4) + (4+4 + 4 + 4)
        int expectedLength = 12 + 8 + (8 + (input * 4) + 4) + (8 + 4 + 4);
        Assert.Multiple(() =>
        {
            Assert.That(bytes, Has.Length.EqualTo(expectedLength),
                "The pack holds only the documented fields, with no padding.");
            Assert.That(bytes[..4], Is.EqualTo(new byte[] { 0x4D, 0x48, 0x43, 0x46 }), "Magic is the ASCII 'MHCF'.");
            Assert.That(BitConverter.ToInt32(bytes, 4), Is.EqualTo(1), "int32 version = 1.");
            Assert.That(BitConverter.ToInt32(bytes, 8), Is.EqualTo(1), "int32 networkCount = 1.");
            Assert.That(BitConverter.ToInt32(bytes, 12), Is.EqualTo(0), "topology code 0 = feedforward.");
            Assert.That(BitConverter.ToInt32(bytes, 16), Is.EqualTo(2), "Two dense layers: one hidden plus output.");
            Assert.That(BitConverter.ToInt32(bytes, 20), Is.EqualTo(input), "Layer 0 inDim = 1722.");
            Assert.That(BitConverter.ToInt32(bytes, 24), Is.EqualTo(1), "Layer 0 outDim = 1.");
            Assert.That(BitConverter.ToSingle(bytes, 28 + (input * 4)), Is.EqualTo(0.5f),
                "The hidden bias follows the kernel values.");
            Assert.That(BitConverter.ToSingle(bytes, expectedLength - 8), Is.EqualTo(2.0f),
                "The output kernel is the penultimate float.");
            Assert.That(BitConverter.ToSingle(bytes, expectedLength - 4), Is.EqualTo(-0.25f),
                "The output bias is the last float.");
        });
    }

    // S9 — argument contracts of the public surface: null streams / readers / paths and an empty network list.
    [Test]
    public void WritePackAndConvert_NullOrEmptyArguments_Throw()
    {
        using var destination = new MemoryStream();
        var networks = new List<MhcflurryWeightPack.PackNetwork>();

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => MhcflurryWeightPack.WritePack(null!, networks),
                "A null destination stream is an argument error.");
            Assert.Throws<ArgumentNullException>(() => MhcflurryWeightPack.WritePack(destination, null!),
                "A null network list is an argument error.");
            Assert.Throws<ArgumentException>(() => MhcflurryWeightPack.WritePack(destination, networks),
                "An empty ensemble cannot be written: LoadWeightPack rejects networkCount <= 0.");
            Assert.Throws<ArgumentNullException>(() => MhcflurryWeightPack.ConvertModelDirectory(null!, destination),
                "A null model-directory path is an argument error.");
            Assert.Throws<ArgumentNullException>(() => MhcflurryWeightPack.ConvertModelDirectory("dir", null!),
                "A null destination stream is an argument error.");
            Assert.Throws<ArgumentNullException>(() => MhcflurryWeightPack.ReadModelDirectory(null!),
                "A null model-directory path is an argument error.");
            Assert.Throws<ArgumentNullException>(() => MhcflurryWeightPack.ReadInfo(null!),
                "A null info.txt reader is an argument error.");
            Assert.Throws<ArgumentException>(() => MhcflurryWeightPack.ConvertModelDirectory(string.Empty, destination),
                "An empty model-directory path is an argument error.");
        });
    }

    #endregion
}
