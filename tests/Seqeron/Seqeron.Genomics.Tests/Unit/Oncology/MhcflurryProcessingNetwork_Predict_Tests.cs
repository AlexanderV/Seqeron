// NEO-PROCESS-001 — MHCflurry 2.0 antigen-processing network (Conv1D, caller-supplied weights)
// Evidence: docs/Evidence/NEO-PROCESS-001-Evidence.md (S8 pt 1-4, S9 pt 1-6; corner cases 8-11)
// TestSpec: tests/TestSpecs/NEO-PROCESS-001.md (M15-M19, S8-S11, C4, INV-6, INV-7)
// Source: O'Donnell TJ, Rubinsteyn A, Laserson U (2020). Cell Syst 11:42-48.e7. https://doi.org/10.1016/j.cels.2020.06.010
//         mhcflurry 2.5.45 (Apache-2.0) class1_processing_neural_network.py, flanking_encoding.py, amino_acid.py (run as the oracle)
//         Oracle corpus: neo_process_mhcflurry_oracle.jsonl (tools/review/oracles/B31/neo_process_mhcflurry_oracle.py;
//         synthetic random-weight networks, the weights of the released archive are NOT committed)
// Research-grade, alpha, not for clinical or diagnostic use.

using System.Text.Json;
using Seqeron.Genomics.Oncology;
using static Seqeron.Genomics.Tests.Unit.Oncology.AntigenProcessingOracle;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class MhcflurryProcessingNetwork_Predict_Tests
{
    #region M15 - encoding table

    [Test]
    public void M15_Blosum62WithX_EqualsOracle()
    {
        var row = Mhcflurry("blosum").Single();
        string order = Str(row, "order");
        Assert.That(order, Is.EqualTo("ACDEFGHIKLMNPQRSTVWYX"));
        var matrix = row.GetProperty("matrix").EnumerateArray().Select(r => r.EnumerateArray().Select(x => x.GetInt32()).ToArray()).ToArray();
        Assert.That(matrix, Has.Length.EqualTo(21));
        for (int i = 0; i < 21; i++)
        {
            for (int j = 0; j < 21; j++)
            {
                Assert.That(MhcflurryProcessingNetwork.EncodingScore(order[i], order[j]), Is.EqualTo(matrix[i][j]),
                    $"BLOSUM62 + X entry ({order[i]},{order[j]}) of mhcflurry amino_acid.py (S9 pt 1; X row/column 0 except X,X = 1 as recorded in the oracle)");
            }
        }
    }

    [Test]
    public void EncodingScore_UnknownLettersAndCase_ReadAsX()
    {
        Assert.That(MhcflurryProcessingNetwork.EncodingScore('B', 'A'), Is.EqualTo(0), "unknown letter encodes as X (S9 pt 1)");
        Assert.That(MhcflurryProcessingNetwork.EncodingScore('a', 'A'), Is.EqualTo(4), "lower case accepted: BLOSUM62 A/A = 4");
        Assert.That(MhcflurryProcessingNetwork.EncodingScore('*', '*'), Is.EqualTo(1), "X/X");
    }

    #endregion

    #region M16 - layout

    [Test]
    public void M16_EncodeLayout_Matches13OracleRows()
    {
        var rows = Mhcflurry("encoding");
        Assert.That(rows, Has.Count.EqualTo(13));
        foreach (var row in rows)
        {
            string layout = MhcflurryProcessingNetwork.EncodeLayout(Str(row, "peptide"), Str(row, "n_flank"), Str(row, "c_flank"),
                Int(row, "n_flank_length"), Int(row, "c_flank_length"), Int(row, "peptide_max_length"));
            Assert.That(layout, Is.EqualTo(Str(row, "layout")), $"layout of ({Str(row, "peptide")}, {Str(row, "n_flank")}, {Str(row, "c_flank")}) (S9 pt 1)");
            Assert.That(layout, Has.Length.EqualTo(25), "INV-7: nFlank + peptideMax + cFlank");
        }
    }

    [Test]
    public void M16_EncodeLayout_Example()
    {
        Assert.That(MhcflurryProcessingNetwork.EncodeLayout("SIINFEKL", "MKT", "LLA", 5, 5, 15), Is.EqualTo("XXMKTSIINFEKLLLAXXXXXXXXX"),
            "S9 pt 1: N flank right-aligned, X-padded left; C flank and tail X-padded");
    }

    #endregion

    #region M17 - forward pass

    public static IEnumerable<TestCaseData> SyntheticNetworks() =>
        Mhcflurry("synthetic").Select(r => new TestCaseData(r).SetArgDisplayNames(Str(r, "name")));

    [TestCaseSource(nameof(SyntheticNetworks))]
    public void M17_Predict_MatchesToolOnSyntheticNetwork(JsonElement row)
    {
        var network = BuildSynthetic(row);
        var cases = row.GetProperty("cases").EnumerateArray().ToList();
        Assert.That(cases, Has.Count.EqualTo(13));
        foreach (var c in cases)
        {
            double actual = network.Predict(Str(c, "peptide"), Str(c, "n_flank"), Str(c, "c_flank"));
            Assert.That(actual, Is.EqualTo(Num(c, "tool")).Within(1e-6),
                $"{Str(row, "name")}: mhcflurry 2.5.45 output for ({Str(c, "peptide")}, {Str(c, "n_flank")}, {Str(c, "c_flank")}); float32 network vs double reference (S8 pt 1-3, S9 pt 1-3)");
            Assert.That(actual, Is.GreaterThan(0).And.LessThan(1), "INV-6: sigmoid output");
        }
    }

    [TestCaseSource(nameof(SyntheticNetworks))]
    public void C4_PredictBatch_EqualsPredict_And_IsDeterministic(JsonElement row)
    {
        var network = BuildSynthetic(row);
        var inputs = row.GetProperty("cases").EnumerateArray().Select(c => (Str(c, "peptide"), Str(c, "n_flank"), Str(c, "c_flank"))).ToList();
        double[] batch = network.PredictBatch(inputs);
        for (int i = 0; i < inputs.Count; i++)
        {
            Assert.That(batch[i], Is.EqualTo(network.Predict(inputs[i].Item1, inputs[i].Item2, inputs[i].Item3)), "batch == single");
            Assert.That(network.Predict(inputs[i].Item1, inputs[i].Item2, inputs[i].Item3), Is.EqualTo(batch[i]), "repeatable");
        }
    }

    #endregion

    #region M18 - input contract

    [Test]
    public void M18_PeptideLength_OutsideRange_Throws()
    {
        var network = BuildSynthetic(Mhcflurry("synthetic")[0]);
        foreach (var row in Mhcflurry("error"))
        {
            Assert.That(row.GetProperty("raised").GetBoolean(), Is.True, "oracle: the tool raises EncodingError for this peptide");
            Assert.Throws<ArgumentOutOfRangeException>(() => network.Predict(Str(row, "peptide")), $"peptide of length {Str(row, "peptide").Length} (S9 pt 1)");
        }
        Assert.Throws<ArgumentNullException>(() => network.Predict(null!));
        Assert.Throws<ArgumentNullException>(() => network.Predict("SIINFEKL", null!, ""));
        Assert.Throws<ArgumentNullException>(() => network.Predict("SIINFEKL", "", null!));
    }

    #endregion

    #region M19 / S11 - ensemble

    [Test]
    public void M19_Ensemble_IsTheArithmeticMean()
    {
        var rows = Mhcflurry("synthetic").Take(3).ToList();
        var networks = rows.Select(BuildSynthetic).ToList();
        var predictor = new MhcflurryProcessingPredictor(networks);
        Assert.That(predictor.NetworkCount, Is.EqualTo(3));
        foreach (var c in rows[0].GetProperty("cases").EnumerateArray())
        {
            string peptide = Str(c, "peptide"), n = Str(c, "n_flank"), cf = Str(c, "c_flank");
            double mean = networks.Average(net => net.Predict(peptide, n, cf));
            Assert.That(predictor.Predict(peptide, n, cf), Is.EqualTo(mean).Within(1e-12), "S9 pt 4: ensemble = arithmetic mean of the networks");
        }
    }

    // S11 heterogeneous: relu/tanh, kernel 5/3, dense 3/2 networks in one ensemble; mean of the tool outputs of each.
    [Test]
    public void S11_HeterogeneousEnsemble_IsTheMeanOfTheToolValues()
    {
        var rows = Mhcflurry("synthetic").Where(r => Str(r, "name") is "syn_relu_5_5" or "syn_tanh_5_5").ToList();
        Assert.That(rows, Has.Count.EqualTo(2));
        var predictor = new MhcflurryProcessingPredictor(rows.Select(BuildSynthetic).ToList());
        var casesA = rows[0].GetProperty("cases").EnumerateArray().ToList();
        var casesB = rows[1].GetProperty("cases").EnumerateArray().ToList();
        for (int i = 0; i < casesA.Count; i++)
        {
            double expected = (Num(casesA[i], "tool") + Num(casesB[i], "tool")) / 2;
            Assert.That(predictor.Predict(Str(casesA[i], "peptide"), Str(casesA[i], "n_flank"), Str(casesA[i], "c_flank")), Is.EqualTo(expected).Within(1e-6),
                "S9 pt 2 / Evidence corner 11: each network keeps its own hyperparameters; ensemble = mean of the tool outputs");
        }
    }

    [Test]
    public void Ensemble_Validation()
    {
        Assert.Throws<ArgumentNullException>(() => new MhcflurryProcessingPredictor(null!));
        Assert.Throws<ArgumentException>(() => new MhcflurryProcessingPredictor(Array.Empty<MhcflurryProcessingNetwork>()));
        Assert.Throws<ArgumentNullException>(() => new MhcflurryProcessingPredictor(new MhcflurryProcessingNetwork[] { null! }));
    }

    #endregion

    #region SHOULD

    [Test]
    public void S8_ShapeValidation()
    {
        var row = Mhcflurry("synthetic").Single(r => Str(r, "name") == "syn_relu_5_5");
        var config = SyntheticConfig(row);
        var weights = SyntheticWeights(row);
        Assert.That(weights, Has.Count.EqualTo(16), "10 + 2 average pairs + output = 16 arrays");

        Assert.DoesNotThrow(() => MhcflurryProcessingNetwork.Create(config, weights), "the oracle weights are valid");
        Assert.Throws<ArgumentNullException>(() => MhcflurryProcessingNetwork.Create(null!, weights));
        Assert.Throws<ArgumentNullException>(() => MhcflurryProcessingNetwork.Create(config, null!));
        Assert.Throws<ArgumentException>(() => MhcflurryProcessingNetwork.Create(config, weights.Take(15).ToList()), "missing array");
        Assert.Throws<ArgumentException>(() => MhcflurryProcessingNetwork.Create(config, weights.Append(weights[0]).ToList()), "extra array");

        // convolution kernel not 21 wide
        var wrongWidth = weights.ToList();
        wrongWidth[0] = new ProcessingArray(new[] { 5, 20, 6 }, new float[5 * 20 * 6]);
        Assert.Throws<ArgumentException>(() => MhcflurryProcessingNetwork.Create(config, wrongWidth), "conv kernel must be (K, 21, F)");

        // inconsistent filter count: bias of the first convolution
        var wrongBias = weights.ToList();
        wrongBias[1] = new ProcessingArray(new[] { 5 }, new float[5]);
        Assert.Throws<ArgumentException>(() => MhcflurryProcessingNetwork.Create(config, wrongBias), "bias length != filters");

        // output layer length != number of features (6 expected: 4 + 2 averages)
        var wrongOutput = weights.ToList();
        wrongOutput[14] = new ProcessingArray(new[] { 5, 1 }, new float[5]);
        Assert.Throws<ArgumentException>(() => MhcflurryProcessingNetwork.Create(config, wrongOutput), "output kernel must be (features, 1)");

        // data length != shape product
        var wrongData = weights.ToList();
        wrongData[1] = new ProcessingArray(new[] { 6 }, new float[5]);
        Assert.Throws<ArgumentException>(() => MhcflurryProcessingNetwork.Create(config, wrongData), "data length must equal the shape product");

        // flank configuration must agree with the arrays: no averages configured but average arrays supplied
        Assert.Throws<ArgumentException>(() => MhcflurryProcessingNetwork.Create(config with { FlankingAverages = false }, weights), "array count depends on the average branches");

        Assert.Throws<ArgumentOutOfRangeException>(() => MhcflurryProcessingNetwork.Create(config with { NFlankLength = -1 }, weights));
        Assert.Throws<NotSupportedException>(() => MhcflurryProcessingNetwork.Create(config with { Activation = (ProcessingActivation)9 }, weights), "unknown activation");
    }

    [Test]
    public void S8_EvenKernel_IsNotSupported()
    {
        // Evidence S9 pt 5: TF and torch 'same' padding disagree for even kernels. Arrays of a valid K = 4 network (K != F).
        var row = Mhcflurry("synthetic").Single(r => Str(r, "name") == "syn_noflank");
        var config = SyntheticConfig(row);
        var weights = SyntheticWeights(row);
        int filters = weights[0].Shape[2];
        weights[0] = new ProcessingArray(new[] { 4, 21, filters }, new float[4 * 21 * filters]);
        Assert.Throws<NotSupportedException>(() => MhcflurryProcessingNetwork.Create(config, weights), "S9 pt 5 / assumption 6: even kernel refused");
    }

    // S9: flank truncation - N flank keeps the LAST nl residues, C flank the FIRST cl residues.
    [Test]
    public void S9_FlankTruncation()
    {
        var net = BuildSynthetic(Mhcflurry("synthetic").Single(r => Str(r, "name") == "syn_relu_5_5"));
        double reference = net.Predict("SIINFEKL", "MKTAB", "LLAGS");
        Assert.That(net.Predict("SIINFEKL", "WWWWWMKTAB", "LLAGSWWWWW"), Is.EqualTo(reference), "S9 pt 1: only the last 5 N-flank and first 5 C-flank residues matter (INV-6)");
        Assert.That(net.Predict("SIINFEKL", "MKTAB", "LLAGS"), Is.Not.EqualTo(net.Predict("SIINFEKL", "MKTAW", "LLAGS")), "the last N-flank residue matters");
        Assert.That(net.Predict("SIINFEKL", "MKTAB", "LLAGS"), Is.Not.EqualTo(net.Predict("SIINFEKL", "MKTAB", "WLAGS")), "the first C-flank residue matters");
        Assert.That(net.Predict("SIINFEKL", "", ""), Is.EqualTo(net.Predict("SIINFEKL", "XXXXX", "XXXXX")), "empty flank = X padding (S9 pt 1)");
    }

    [Test]
    public void S10_PeptideLengthOne_MatchesOracleCase()
    {
        foreach (var row in Mhcflurry("synthetic"))
        {
            var c = row.GetProperty("cases").EnumerateArray().Single(x => Str(x, "peptide") == "A" && Str(x, "n_flank") == "K" && Str(x, "c_flank") == "L");
            Assert.That(BuildSynthetic(row).Predict("A", "K", "L"), Is.EqualTo(Num(c, "tool")).Within(1e-6),
                $"{Str(row, "name")}: length-1 peptide, empty interior max-pool = +1 feature (Evidence corner 10)");
        }
    }

    // INV-7
    [Test]
    public void Inv7_CaseAndUnknownLetters()
    {
        var net = BuildSynthetic(Mhcflurry("synthetic").Single(r => Str(r, "name") == "syn_tanh_5_5"));
        Assert.That(net.Predict("siinfekl", "mkt", "lla"), Is.EqualTo(net.Predict("SIINFEKL", "MKT", "LLA")), "INV-7: lower and upper case agree");
        Assert.That(net.Predict("SIINFEBL", "MKT", "LLA"), Is.EqualTo(net.Predict("SIINFEXL", "MKT", "LLA")), "INV-7: unknown letter encodes as X (S9 pt 1)");
        Assert.That(net.Predict("SIINFEKL", "M1T", "LLA"), Is.EqualTo(net.Predict("SIINFEKL", "MXT", "LLA")), "INV-7: digits in a flank encode as X");
        Assert.That(net.LayoutLength, Is.EqualTo(25), "INV-7: layout length of the 5/5 network");
        Assert.That(net.PeptideMaxLength, Is.EqualTo(15));
    }

    #endregion
}
