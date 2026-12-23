// MHC-WEIGHTS-001 — external data: the released MHCflurry 2020 pan models (M26, M27, M28, M29, M30)
// Evidence: docs/Evidence/MHC-WEIGHTS-001-Evidence.md ("Oracle probe results", S4 points 1-5, "U2 addendum" 1, 3,
//           5, 6; assumption register ASM-5)
// TestSpec: tests/TestSpecs/MHC-WEIGHTS-001.md (M26-M30; §7 item 8 hand-off package)
// Source: MHCflurry 2.5.45 (Apache-2.0) https://pypi.org/project/mhcflurry/ ; release archive
//         https://github.com/openvax/mhcflurry/releases/download/pre-2.0/models_class1_pan.selected.20200610.tar.bz2
//         (164,078,746 B, sha256 8ad0f8ca09945889a1772f482f01d0500b6a8e38142a1882d0280c6fbc1aac61).
// Oracle: tools/review/oracles/B29/mhc_weights_oracle.py real (TestData/Mhcflurry/mhc_weights_real_oracle.jsonl.gz:
//         105 kind="affinity" rows of 7 alleles x 15 peptides with per-model IC50s, 10 kind="real_model" rows,
//         kind="percent_table" / "percent_rank" / "percent_fallback" / "allele_table" and kind="meta" with the
//         independently written pack digest).
// Research-grade, alpha, not for clinical or diagnostic use.
//
// HAND-OFF (TestSpec §7 item 8): these tests need the 164 MB release, which is never committed. Download and
// extract it, then
//     export SEQERON_MHCFLURRY_PAN_DIR=<...>/models.combined
//     dotnet test --filter "Category=RequiresExternalData&FullyQualifiedName~Mhcflurry"
// Without the variable every test here is reported INCONCLUSIVE through Assume.That (never Assert.Ignore, never a
// silent pass).

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
[Category("RequiresExternalData")]
public class MhcflurryWeightPack_RealWeights_Tests
{
    // torch float32 inference vs .NET double over float32 kernels: the oracle measured <= 3.2e-6 relative per model
    // and <= 2e-7 for the geometric mean (U2 addendum 5), so 1e-5 is the TestSpec tolerance.
    private const double RelTol = 1e-5;

    // The percentile is a table lookup; the smallest relative distance of any oracle IC50 to a bin edge is 3.0e-5,
    // far above RelTol, so the selected bin is stable and the percentile itself is compared tightly (U2 addendum 5).
    private const double PercentileTol = 1e-9;

    private static JsonElement RealMeta =>
        MhcflurryPackTestData.Row(MhcflurryPackTestData.RealOracle, "meta");

    /// <summary>ASM-5: the external directory is located through SEQERON_MHCFLURRY_PAN_DIR.</summary>
    private static string RequirePanDirectory()
    {
        string? directory = Environment.GetEnvironmentVariable(MhcflurryPackTestData.PanDirVariable);
        Assume.That(string.IsNullOrEmpty(directory), Is.False, MhcflurryPackTestData.ExternalDataReason);
        Assume.That(Directory.Exists(directory!), Is.True, MhcflurryPackTestData.ExternalDataReason);
        Assume.That(File.Exists(Path.Combine(directory!, "manifest.csv")), Is.True,
            MhcflurryPackTestData.ExternalDataReason);
        return directory!;
    }

    private static void AssertRelClose(double actual, double expected, double relTol, string because)
    {
        double rel = Math.Abs(actual - expected) / Math.Abs(expected);
        Assert.That(rel, Is.LessThanOrEqualTo(relTol),
            $"{because} (expected {expected}, actual {actual}, rel {rel:G4}).");
    }

    #region M26 — end-to-end ensemble on the real pan release

    // M26 — all 105 oracle affinity rows (7 alleles x 15 peptides) through MhcflurryModelSet: the ensemble IC50
    // must match the reference tool within 1e-5 relative and the percentile within 1e-9 absolute. Named values for
    // HLA-A*02:01: SIINFEKL 11927.16048 (percentile 6.296), SLLMWITQC 332.123124, NLVPMVATV 16.570968
    // (percentile 0.06075), GILGFVFTL 19.955123, KLVALGINAV 33.406513; HLA-A*24:02 SIINFEKL percentile 9.652375
    // comes from the equal-pseudosequence donor HLA-A*24:01 (U2 addendum 3).
    [Test]
    public void Predict_RealPanRelease_MatchesTheReferenceEnsembleAndPercentile()
    {
        string directory = RequirePanDirectory();
        var rows = MhcflurryPackTestData.Rows(MhcflurryPackTestData.RealOracle, "affinity");
        var modelSet = MhcflurryModelSet.Load(directory);

        Assert.Multiple(() =>
        {
            Assert.That(rows, Has.Count.EqualTo(105), "The oracle scored 7 alleles x 15 peptides.");
            foreach (JsonElement row in rows)
            {
                string peptide = row.GetProperty("peptide").GetString()!;
                string allele = row.GetProperty("allele").GetString()!;
                double expectedIc50 = row.GetProperty("ic50").GetDouble();
                double expectedPercentile = MhcflurryPackTestData.NumberOrNaN(row.GetProperty("percentile"));

                var prediction = modelSet.Predict(peptide, allele);

                AssertRelClose(prediction.Ic50Nm, expectedIc50, RelTol,
                    $"{peptide}/{allele}: ensemble IC50 must match mhcflurry 2.5.45");
                if (double.IsNaN(expectedPercentile))
                {
                    Assert.That(prediction.Percentile, Is.NaN,
                        $"{peptide}/{allele}: the reference returned no percentile.");
                }
                else
                {
                    Assert.That(prediction.Percentile, Is.EqualTo(expectedPercentile).Within(PercentileTol),
                        $"{peptide}/{allele}: percentile must match the reference ({expectedPercentile}).");
                }
            }
        });
    }

    // M26 / U2 addendum 3 — HLA-A*24:02 is one of the 6,417 percent-rank columns' gaps: the oracle recorded that it
    // borrows HLA-A*24:01's transform and both give percentile 9.652375 for SIINFEKL.
    [Test]
    public void Predict_RealPanRelease_PercentileFallsBackToTheEqualPseudosequenceDonor()
    {
        string directory = RequirePanDirectory();
        var rows = MhcflurryPackTestData.Rows(MhcflurryPackTestData.RealOracle, "percent_fallback");
        var modelSet = MhcflurryModelSet.Load(directory);

        Assert.Multiple(() =>
        {
            Assert.That(rows, Is.Not.Empty, "The oracle recorded at least one fallback allele.");
            foreach (JsonElement row in rows)
            {
                string allele = row.GetProperty("allele").GetString()!;
                string donor = row.GetProperty("donor").GetString()!;
                string peptide = row.GetProperty("peptide").GetString()!;
                double expected = row.GetProperty("percentile").GetDouble();

                Assert.That(modelSet.Predict(peptide, allele).Percentile, Is.EqualTo(expected).Within(PercentileTol),
                    $"{allele} must borrow {donor}'s percent-rank transform ({expected}) (S2 point 11).");
                Assert.That(modelSet.Predict(peptide, donor).Percentile,
                    Is.EqualTo(row.GetProperty("donor_percentile").GetDouble()).Within(PercentileTol),
                    $"{donor}'s own percentile is the same value.");
            }
        });
    }

    #endregion

    #region M27 — per-model agreement and manifest order

    // M27 — the 10 individual networks for SIINFEKL / HLA-A*02:01, in manifest order:
    // 11518.736361, 11800.173399, 13246.904605, 6859.731723, 13493.186448, 19375.910671, 6951.94963,
    // 16710.110501, 11483.193759, 13524.791642 (oracle 'affinity'.per_model). The pack is written to a temporary
    // file and read back, so this also proves the round trip on the real weights (INV-1).
    [Test]
    public void LoadWeightPack_RealPanRelease_PerModelIc50MatchesTheReferenceInManifestOrder()
    {
        string directory = RequirePanDirectory();
        JsonElement row = MhcflurryPackTestData.Rows(MhcflurryPackTestData.RealOracle, "affinity")
            .Single(r => r.GetProperty("allele").GetString() == "HLA-A*02:01"
                && r.GetProperty("peptide").GetString() == "SIINFEKL");
        double[] expected = MhcflurryPackTestData.Numbers(row.GetProperty("per_model"));

        using var temp = MhcflurryPackTestData.EmptyTempDirectory();
        string packPath = Path.Combine(temp.Root, "pan.pack");
        using (var destination = File.Create(packPath))
        {
            MhcflurryWeightPack.ConvertModelDirectory(directory, destination, appendChecksum: false);
        }

        using var pack = File.OpenRead(packPath);
        var networks = MhcflurryWeightPack.LoadWeightPack(pack);

        Assert.Multiple(() =>
        {
            Assert.That(networks, Has.Count.EqualTo(10), "The 2020 pan release ships 10 selected models (S4 point 1).");
            Assert.That(expected, Has.Length.EqualTo(10), "The oracle recorded 10 per-model predictions.");
            for (int n = 0; n < expected.Length; n++)
            {
                AssertRelClose(networks[n].PredictIc50("SIINFEKL", MhcflurryPackTestData.A0201), expected[n], RelTol,
                    $"Model {n} (manifest order) IC50 for SIINFEKL/HLA-A*02:01");
            }
        });
    }

    #endregion

    #region M28 — converting the real directory

    // M28 — streamed conversion of the ~80 MB directory into a hashing sink (no buffering): 10 networks,
    // 80,029,068 bytes and sha256 23268304339134557388f0e787c9431194c770e07830379ccc1c0276131056d3, the pack the
    // oracle wrote independently from the format specification (U2 addendum 6).
    [Test]
    public void ConvertModelDirectory_RealPanRelease_ReproducesTheOraclePackDigest()
    {
        string directory = RequirePanDirectory();
        using var sink = new MhcflurryPackTestData.Sha256Sink();

        var summary = MhcflurryWeightPack.ConvertModelDirectory(directory, sink, appendChecksum: false);

        Assert.Multiple(() =>
        {
            Assert.That(summary.NetworkCount, Is.EqualTo(10), "10 pan models are converted (S4 point 1).");
            Assert.That(summary.Bytes, Is.EqualTo(RealMeta.GetProperty("pack_bytes").GetInt64()),
                "The pack is 80,029,068 bytes (oracle meta.pack_bytes).");
            Assert.That(sink.Length, Is.EqualTo(summary.Bytes), "PackSummary.Bytes counts what reached the stream.");
            Assert.That(sink.Hex, Is.EqualTo(RealMeta.GetProperty("pack_sha256").GetString()),
                "The written bytes must hash to the oracle's independently produced pack digest (U2 addendum 6).");
            Assert.That(summary.BodySha256, Is.EqualTo(RealMeta.GetProperty("pack_sha256").GetString()),
                "PackSummary.BodySha256 reports the same digest.");
            Assert.That(summary.ModelNames,
                Is.EqualTo(RealMeta.GetProperty("model_names").EnumerateArray().Select(x => x.GetString()).ToArray()),
                "Model names are reported in manifest order (oracle meta.model_names).");
        });
    }

    // M28 — topologies, hidden layer sizes and npz shapes of all 10 real models (oracle 'real_model' rows): 6
    // feedforward and 4 with-skip-connections, the latter confirming the concat rule — [256,512,512] has kernels
    // (1722,256) (1978,512) (768,512) (512,1) with 1978 = 1722 + 256 and 768 = 256 + 512 (S4 point 4). Every model
    // starts with the cleared (0,777) embedding, which the converter drops (S4 point 2).
    [Test]
    public void ReadModelDirectory_RealPanRelease_TopologiesAndShapesMatchTheReleasedModels()
    {
        string directory = RequirePanDirectory();
        var rows = MhcflurryPackTestData.Rows(MhcflurryPackTestData.RealOracle, "real_model");

        var networks = MhcflurryWeightPack.ReadModelDirectory(directory);

        Assert.Multiple(() =>
        {
            Assert.That(rows, Has.Count.EqualTo(10), "The oracle described 10 models.");
            Assert.That(networks, Has.Count.EqualTo(10), "The converter must keep all 10, in manifest order.");
            int skipCount = 0;
            for (int n = 0; n < rows.Count; n++)
            {
                string topology = rows[n].GetProperty("topology").GetString()!;
                int[] layerSizes = MhcflurryPackTestData.Integers(rows[n].GetProperty("layer_sizes"));
                int[][] npzShapes = rows[n].GetProperty("npz_shapes").EnumerateArray()
                    .Select(MhcflurryPackTestData.Integers).ToArray();
                bool skip = topology == "with-skip-connections";
                if (skip) { skipCount++; }

                Assert.That(networks[n].WithSkipConnections, Is.EqualTo(skip),
                    $"Model {n} ({rows[n].GetProperty("model_name").GetString()}) is '{topology}' (S4 point 3).");
                Assert.That(npzShapes[0], Is.EqualTo(new[] { 0, 777 }),
                    $"Model {n}: array_0 is the cleared (0,777) embedding (S4 point 2).");
                Assert.That(networks[n].Layers, Has.Count.EqualTo(layerSizes.Length + 1),
                    $"Model {n}: {layerSizes.Length} hidden layers plus the single output layer.");
                for (int li = 0; li < layerSizes.Length; li++)
                {
                    Assert.That(networks[n].Layers[li].OutDim, Is.EqualTo(layerSizes[li]),
                        $"Model {n} layer {li}: hidden width from hyperparameters.layer_sizes.");
                }
                // The npz kernels (every other array after array_0) must be the pack layers, shape for shape.
                for (int li = 0; li < networks[n].Layers.Count; li++)
                {
                    Assert.That(new[] { networks[n].Layers[li].InDim, networks[n].Layers[li].OutDim },
                        Is.EqualTo(npzShapes[1 + (2 * li)]),
                        $"Model {n} layer {li}: the pack layer is the Keras kernel (in,out) (S4 points 2-4).");
                }
                Assert.That(networks[n].Layers[^1].OutDim, Is.EqualTo(1),
                    $"Model {n}: num_outputs = 1 (S4 point 3).");
            }
            Assert.That(skipCount, Is.EqualTo(4),
                "The release holds 6 feedforward and 4 with-skip-connections models (S4 point 3).");
        });
    }

    #endregion

    #region M29 — the real percent-rank table

    // M29 — the released percent_ranks.csv (83 MB, streamed): 6,417 allele columns and 1,000 bin edges from 1.0 to
    // 50000.0 (S4 point 5). Probes from the oracle: HLA-A*02:01 11927.16048 -> 6.296000000000002,
    // 332.123124 -> 1.1306249999999993, 16.570968 -> 0.06075000000000004, 19.955123 -> 0.09700000000000007,
    // 33.406513 -> 0.2229999999999999, 49461.39154905531 and 50000.0 -> 100, 0.5 and 2.5 -> 0, NaN -> NaN;
    // HLA-B*07:02 11927.16048 -> 4.280875000000001 and 50000.0 -> 99.99999999999996 (U2 addendum 1: the last edge
    // does NOT have to give 100, and the stored value must never be returned above 100).
    [Test]
    public void Read_RealPercentRanksCsv_EdgesAlleleCountAndProbesMatchTheReference()
    {
        string directory = RequirePanDirectory();
        JsonElement table = MhcflurryPackTestData.Row(MhcflurryPackTestData.RealOracle, "percent_table");

        PercentRankTable percentRanks;
        using (var reader = new StreamReader(Path.Combine(directory, "percent_ranks.csv")))
        {
            percentRanks = PercentRankTable.Read(reader);
        }

        Assert.Multiple(() =>
        {
            Assert.That(percentRanks.Alleles, Has.Count.EqualTo(table.GetProperty("alleles").GetInt32()),
                "The released table has 6,417 allele columns (S4 point 1).");
            Assert.That(percentRanks.Edges, Has.Count.EqualTo(table.GetProperty("edges").GetInt32()),
                "1,000 bin edges (default bins to_ic50(linspace(1,0,1000)), S2 point 10).");
            Assert.That(percentRanks.Edges[0], Is.EqualTo(table.GetProperty("edge_first").GetDouble()).Within(1e-12),
                "The first edge is 1.0 nM.");
            Assert.That(percentRanks.Edges[^1], Is.EqualTo(table.GetProperty("edge_last").GetDouble()).Within(1e-12),
                "The last edge is 50000.0 nM.");

            foreach (JsonElement row in MhcflurryPackTestData.Rows(MhcflurryPackTestData.RealOracle, "percent_rank"))
            {
                string allele = row.GetProperty("allele").GetString()!;
                foreach (JsonElement probe in row.GetProperty("probes").EnumerateArray())
                {
                    double x = MhcflurryPackTestData.NumberOrNaN(probe.GetProperty("x"));
                    double expected = MhcflurryPackTestData.NumberOrNaN(probe.GetProperty("pct"));
                    double actual = percentRanks.Transform(allele, x);

                    if (double.IsNaN(expected))
                    {
                        Assert.That(actual, Is.NaN, $"{allele}: NaN in -> NaN out (S2 point 10).");
                    }
                    else
                    {
                        Assert.That(actual, Is.EqualTo(expected).Within(PercentileTol),
                            $"{allele}: percentile of IC50 {x} must be {expected} (oracle 'percent_rank').");
                        Assert.That(actual, Is.LessThanOrEqualTo(100.0),
                            $"{allele}: the clip at 100 must hold for IC50 {x} (corner case 6).");
                    }
                }
            }
        });
    }

    #endregion

    #region M30 — the real allele table

    // M30 — the released allele_sequences.csv: 14,993 rows of which 11,609 are HLA-, every sequence 37 residues,
    // HLA-A*02:01 -> YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWYA (S4 point 1), and HLA-A*24:02 shares the pseudosequence
    // of HLA-A*24:01 — which is what licenses the percent-rank fallback of M26 (U2 addendum 3).
    [Test]
    public void ReadAlleleSequences_RealPanRelease_RowCountsLengthsAndTheFallbackPairMatch()
    {
        string directory = RequirePanDirectory();
        JsonElement expected = MhcflurryPackTestData.Row(MhcflurryPackTestData.RealOracle, "allele_table");

        IReadOnlyDictionary<string, string> sequences;
        using (var reader = new StreamReader(Path.Combine(directory, "allele_sequences.csv")))
        {
            sequences = MhcflurryWeightPack.ReadAlleleSequences(reader);
        }

        int hlaRows = sequences.Keys.Count(k => k.StartsWith("HLA-", StringComparison.Ordinal));

        Assert.Multiple(() =>
        {
            Assert.That(sequences, Has.Count.EqualTo(expected.GetProperty("rows").GetInt32()),
                "The released table has 14,993 data rows (S4 point 1).");
            Assert.That(hlaRows, Is.EqualTo(expected.GetProperty("hla_rows").GetInt32()),
                "11,609 of them are HLA- alleles (S4 point 1).");
            Assert.That(sequences["HLA-A*02:01"], Is.EqualTo(expected.GetProperty("A0201").GetString()),
                "HLA-A*02:01 -> YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWYA (S4 point 1).");
            Assert.That(sequences["HLA-B*07:02"], Is.EqualTo(expected.GetProperty("B0702").GetString()),
                "HLA-B*07:02 -> YYSEYRNIYAQTDESNLYGLSYDDYYTWAERAYEWYA (S4 point 1).");
            Assert.That(sequences.Values.Select(v => v.Length).Distinct().ToArray(), Is.EqualTo(new[] { 37 }),
                "Every 2020-release pseudosequence is 37 residues long (S4 point 1; the 2.3.0 table has 39).");
            Assert.That(sequences["HLA-A*24:02"], Is.EqualTo(sequences["HLA-A*24:01"]),
                "HLA-A*24:02 shares HLA-A*24:01's pseudosequence (U2 addendum 3).");
            Assert.That(sequences.ContainsKey(MhcflurryWeightPack.NormalizeAlleleName("A*02:01")!), Is.True,
                "Normalisation must produce keys that resolve against the released table (A12; oracle names row).");
            Assert.That(sequences.ContainsKey(MhcflurryWeightPack.NormalizeAlleleName("HLA-Cw0702")!), Is.True,
                "HLA-Cw0702 -> HLA-C*07:02 must be a key of the released table (oracle names row).");
        });
    }

    #endregion
}
