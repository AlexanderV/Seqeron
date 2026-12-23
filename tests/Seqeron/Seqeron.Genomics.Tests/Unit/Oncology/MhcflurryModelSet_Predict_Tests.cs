// MHC-WEIGHTS-001 — model-set entry point and the presentation combiner (M23, M24, S8)
// Evidence: docs/Evidence/MHC-WEIGHTS-001-Evidence.md (S2 points 7-12, S4 point 6, "Oracle probe results" hand check,
//           "U2 addendum" 2 and 7)
// TestSpec: tests/TestSpecs/MHC-WEIGHTS-001.md (M23, M24, S8; INV-10; §7 item 3 and item 4)
// Source: MHCflurry 2.5.45 / 2.0.6 (Apache-2.0) regression_target.py
//         from_ic50(x) = clip(1 - log(max(x, 1e-12))/log(50000), 0, 1), to_ic50(x) = 50000^(1-x);
//         class1_presentation_predictor.py — weights.csv rows without_flanks / with_flanks, columns
//         intercept, affinity_score, processing_score; presentation_score =
//         sigmoid(intercept + w_a*from_ic50(affinity) + w_p*processing_score) https://pypi.org/project/mhcflurry/
//         models_class1_presentation.20200611 weights.csv (S4 point 6).
// Oracle: tools/review/oracles/B29/mhc_weights_oracle.py — synthetic rows kind="predict" (ensemble IC50 and
//         percentile for 7 peptides x 2 alleles on the committed tiny model directory) and real rows
//         kind="presentation_weights" / kind="presentation" (the combiner needs no model files; the reference tool
//         and plain NumPy agree to 2e-16, U2 addendum 7).
// Research-grade, alpha, not for clinical or diagnostic use.
//
// Out of scope here (TestSpec §7 item 3): the Conv1D processing network and the presentation percentile
// (100 - transform(score)); only the logistic combiner is in this unit.

using System.Globalization;
using System.Text;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class MhcflurryModelSet_Predict_Tests
{
    private const double RelTol = 1e-9;    // float32 kernels identical; double vs NumPy float64 accumulation
    private const double AbsTol = 1e-12;   // percentile / combiner: table lookup and a closed-form sigmoid

    /// <summary>The allele spellings the model set must normalise before the pseudosequence lookup (M23).</summary>
    private static string Spelling(string allele) => allele switch
    {
        "HLA-A*02:01" => "HLA-A0201",
        "HLA-B*07:02" => "B0702",
        _ => allele,
    };

    private static List<JsonElement> PredictRows() =>
        MhcflurryPackTestData.Rows(MhcflurryPackTestData.SyntheticOracle, "predict");

    private static void AssertRelClose(double actual, double expected, double relTol, string because)
    {
        double rel = Math.Abs(actual - expected) / Math.Abs(expected);
        Assert.That(rel, Is.LessThanOrEqualTo(relTol),
            $"{because} (expected {expected}, actual {actual}, rel {rel:G4}).");
    }

    /// <summary>
    /// The 2020 presentation weights.csv as pandas writes/reads it (index_col=0, so the first header cell names no
    /// column): rows without_flanks / with_flanks, columns intercept, affinity_score, processing_score (S4 point 6).
    /// The numbers come from the oracle row 'presentation_weights', not from this repository.
    /// </summary>
    private static string WeightsCsv(string firstHeaderCell)
    {
        JsonElement weights = MhcflurryPackTestData.Row(MhcflurryPackTestData.RealOracle, "presentation_weights");
        var sb = new StringBuilder(firstHeaderCell).Append(",intercept,affinity_score,processing_score\n");
        foreach (string row in new[] { "without_flanks", "with_flanks" })
        {
            JsonElement r = weights.GetProperty(row);
            sb.Append(row);
            foreach (string column in new[] { "intercept", "affinity_score", "processing_score" })
            {
                sb.Append(',').Append(r.GetProperty(column).GetDouble().ToString("R", CultureInfo.InvariantCulture));
            }
            sb.Append('\n');
        }
        return sb.ToString();
    }

    private static MhcflurryWeightPack.PresentationWeights ReadWeights(bool withFlanks, string firstHeaderCell = "")
    {
        using var reader = new StringReader(WeightsCsv(firstHeaderCell));
        return MhcflurryWeightPack.ReadPresentationWeights(reader, withFlanks);
    }

    #region MhcflurryModelSet.Load(string) + Predict(string, string)

    // M23 — end-to-end on the committed synthetic directory: the ensemble IC50 is the oracle's geometric mean and
    // the percentile is the oracle's histogram lookup, for all 14 peptide x allele rows. The allele is passed in a
    // non-canonical spelling (HLA-A0201 / B0702) so that normalisation feeds the pseudosequence lookup (A12).
    // Named values: SIINFEKL/HLA-A*02:01 percentile 3.0; NLVPMVATV/HLA-A*02:01 0.3333333333333333;
    // ACDEFGHIKLMNPQR/HLA-A*02:01 11.666666666666666.
    [Test]
    public void Predict_TinyModelDirectory_MatchesOracleEnsembleAndPercentile()
    {
        using var dir = MhcflurryPackTestData.ExtractTinyModelDirectory();
        var modelSet = MhcflurryModelSet.Load(dir.ModelDirectory);

        Assert.Multiple(() =>
        {
            foreach (JsonElement row in PredictRows())
            {
                string peptide = row.GetProperty("peptide").GetString()!;
                string allele = row.GetProperty("allele").GetString()!;
                double expectedIc50 = row.GetProperty("ensemble_ic50").GetDouble();
                double expectedPercentile = MhcflurryPackTestData.NumberOrNaN(row.GetProperty("percentile"));

                var prediction = modelSet.Predict(peptide, Spelling(allele));

                AssertRelClose(prediction.Ic50Nm, expectedIc50, RelTol,
                    $"{peptide}/{allele}: Ic50Nm must equal the oracle ensemble_ic50");
                Assert.That(prediction.Percentile, Is.EqualTo(expectedPercentile).Within(AbsTol),
                    $"{peptide}/{allele}: Percentile must equal the oracle histogram lookup {expectedPercentile}.");
            }
        });
    }

    // M23 — the input contract of the reference predictor is enforced at the entry point: a peptide outside
    // 5..15 or with a non-standard residue is rejected (S2 point 9; the oracle returns NaN for SIINFEKLX, Stage A
    // A11), lowercase is accepted and equal to its upper-case form (U2 addendum 2), an unknown allele raises
    // KeyNotFoundException (throw=True semantics, TestSpec §7 item 4) and TryPredict never throws.
    [Test]
    public void PredictAndTryPredict_InvalidInputs_FollowTheReferenceModes()
    {
        using var dir = MhcflurryPackTestData.ExtractTinyModelDirectory();
        var modelSet = MhcflurryModelSet.Load(dir.ModelDirectory);

        var lower = modelSet.Predict("siinfekl", "HLA-A*02:01");
        var upper = modelSet.Predict("SIINFEKL", "HLA-A*02:01");

        Assert.Multiple(() =>
        {
            Assert.That(lower.Ic50Nm, Is.EqualTo(upper.Ic50Nm),
                "Peptides are upper-cased before encoding, so 'siinfekl' scores exactly as 'SIINFEKL' (U2 addendum 2).");
            Assert.That(lower.Percentile, Is.EqualTo(upper.Percentile), "The percentile follows the same IC50.");

            Assert.That(modelSet.TryPredict("SIIN", "HLA-A*02:01", out _), Is.False,
                "Length 4 is below the supported range 5..15 (S2 point 9; oracle NaN).");
            Assert.That(modelSet.TryPredict("ACDEFGHIKLMNPQRS", "HLA-A*02:01", out _), Is.False,
                "Length 16 is above the supported range (oracle NaN).");
            Assert.That(modelSet.TryPredict("SIINFEKLX", "HLA-A*02:01", out _), Is.False,
                "'X' is not in [ACDEFGHIKLMNPQRSTVWY] (oracle NaN, Stage A A11).");
            Assert.That(modelSet.TryPredict("SIINFEKL", "HLA-A*68:01", out _), Is.False,
                "An allele with no pseudosequence cannot be scored (throw=False mode).");

            Assert.Throws<ArgumentException>(() => modelSet.Predict("SIINFEKLX", "HLA-A*02:01"),
                "Predict follows throw=True: a non-standard residue is a ValueError in the reference.");
            Assert.Throws<ArgumentException>(() => modelSet.Predict("SIIN", "HLA-A*02:01"),
                "Predict rejects a peptide shorter than 5 residues.");
            Assert.Throws<KeyNotFoundException>(() => modelSet.Predict("SIINFEKL", "HLA-A*68:01"),
                "An unknown allele is 'No sequences for allele(s)' in the reference (S2 point 9).");
            Assert.Throws<ArgumentNullException>(() => modelSet.Predict(null!, "HLA-A*02:01"),
                "A null peptide is an argument error.");
            Assert.Throws<ArgumentNullException>(() => modelSet.Predict("SIINFEKL", null!),
                "A null allele is an argument error.");
            Assert.Throws<ArgumentNullException>(() => MhcflurryModelSet.Load(null!),
                "A null model-directory path is an argument error.");
            Assert.Throws<DirectoryNotFoundException>(
                () => MhcflurryModelSet.Load(Path.Combine(dir.Root, "no-such-directory")),
                "A model directory that does not exist must be reported as such.");
        });
    }

    #endregion

    #region FromIc50(double) + PresentationScore(double, double, PresentationWeights)

    // M24 — from_ic50 is clip(1 - ln(max(ic50, 1e-12))/ln(50000), 0, 1): 1 nM -> 1, 50000 nM -> 0, and the clip
    // handles both tails (1e-300 -> 1 through the 1e-12 floor, 1e9 -> 0). The Evidence hand check for SIINFEKL
    // quotes 0.13247 to five digits; the closed form is 0.13246157317712703 (the Evidence value is that figure
    // rounded up in the 5th decimal), so the exact assertion uses the closed form.
    [Test]
    public void FromIc50_MatchesTheClippedLogTransform()
    {
        double closedForm = 1.0 - (Math.Log(11927.16) / Math.Log(50000.0));

        Assert.Multiple(() =>
        {
            Assert.That(MhcflurryWeightPack.FromIc50(1.0), Is.EqualTo(1.0).Within(1e-15),
                "ln(1) = 0, so from_ic50(1 nM) = 1 (S2 point 7).");
            Assert.That(MhcflurryWeightPack.FromIc50(50000.0), Is.EqualTo(0.0).Within(1e-15),
                "from_ic50(50000 nM) = 0: the ceiling of the regression target.");
            Assert.That(MhcflurryWeightPack.FromIc50(1e-300), Is.EqualTo(1.0),
                "max(ic50, 1e-12) and the upper clip give exactly 1 for arbitrarily small IC50s.");
            Assert.That(MhcflurryWeightPack.FromIc50(1e9), Is.EqualTo(0.0),
                "The lower clip gives exactly 0 above the 50000 nM ceiling.");
            Assert.That(closedForm, Is.EqualTo(0.13246157317712703).Within(1e-15),
                "1 - ln(11927.16)/ln(50000) computed here, from the published formula.");
            Assert.That(MhcflurryWeightPack.FromIc50(11927.16), Is.EqualTo(closedForm).Within(1e-15),
                "from_ic50(11927.16) must equal the closed form (S2 point 7).");
            Assert.That(MhcflurryWeightPack.FromIc50(11927.16), Is.EqualTo(0.13247).Within(1e-4),
                "It agrees with the Evidence hand check 0.13247 at the five digits that check quotes.");
            Assert.That(
                MhcflurryAffinityPredictor.ToIc50(MhcflurryWeightPack.FromIc50(332.123124)),
                Is.EqualTo(332.123124).Within(1e-9),
                "from_ic50 is the inverse of to_ic50 inside [1, 50000] (S2 point 7).");
        });
    }

    // M24 — the presentation weights of the 2020 release: rows without_flanks / with_flanks with the coefficients
    // S4 point 6 records (without_flanks -6.185912508465581 / 10.509826677443527 / 3.538129433173566;
    // with_flanks -6.36100196056382 / 10.535335602782537 / 3.8024391032192715). pandas writes the index column with
    // an empty header cell, so the reader must accept both an empty and a named first header cell.
    [Test]
    public void ReadPresentationWeights_BothRows_ExposeTheReleasedCoefficients()
    {
        var withoutFlanks = ReadWeights(withFlanks: false);
        var withFlanks = ReadWeights(withFlanks: true);
        var named = ReadWeights(withFlanks: false, firstHeaderCell: "model_name");

        Assert.Multiple(() =>
        {
            Assert.That(withoutFlanks.Intercept, Is.EqualTo(-6.185912508465581).Within(1e-15),
                "without_flanks intercept (S4 point 6).");
            Assert.That(withoutFlanks.AffinityScore, Is.EqualTo(10.509826677443527).Within(1e-15),
                "without_flanks affinity_score (S4 point 6).");
            Assert.That(withoutFlanks.ProcessingScore, Is.EqualTo(3.538129433173566).Within(1e-15),
                "without_flanks processing_score (S4 point 6).");
            Assert.That(withFlanks.Intercept, Is.EqualTo(-6.36100196056382).Within(1e-15),
                "with_flanks intercept (S4 point 6).");
            Assert.That(withFlanks.AffinityScore, Is.EqualTo(10.535335602782537).Within(1e-15),
                "with_flanks affinity_score (S4 point 6).");
            Assert.That(withFlanks.ProcessingScore, Is.EqualTo(3.8024391032192715).Within(1e-15),
                "with_flanks processing_score (S4 point 6).");
            Assert.That(named.Intercept, Is.EqualTo(withoutFlanks.Intercept),
                "A named first header cell must select the same row (pandas index_col=0, S2 point 12).");
            Assert.Throws<ArgumentNullException>(
                () => MhcflurryWeightPack.ReadPresentationWeights(null!, withFlanks: false),
                "A null reader is an argument error.");
            Assert.Throws<InvalidDataException>(
                () => MhcflurryWeightPack.ReadPresentationWeights(
                    new StringReader(",intercept,affinity_score\nwithout_flanks,-6.1,10.5\n"), withFlanks: false),
                "A weights file without the processing_score column is malformed (S4 point 6).");
            Assert.Throws<InvalidDataException>(
                () => MhcflurryWeightPack.ReadPresentationWeights(
                    new StringReader(WeightsCsv(string.Empty).Replace("with_flanks", "with_flank", StringComparison.Ordinal)),
                    withFlanks: true),
                "The requested row must exist: 'with_flanks' is selected when n_flanks is supplied (S2 point 12).");
        });
    }

    // M24 — the logistic combiner on the oracle's five reference rows (no model files needed): sigmoid(intercept +
    // affinity_score*from_ic50(affinity) + processing_score*processing_score). Named values: SIINFEKL
    // (11927.164294664875, 0.26470959186553955) -> 0.020690199901107573; SLLMWITQC -> 0.21597140727156725;
    // NLVPMVATV -> 0.9701869575715699; GILGFVFTL -> 0.8976783957944487; KLVALGINAV -> 0.8125816781237513.
    [Test]
    public void PresentationScore_OracleRows_MatchTheReferenceCombiner()
    {
        var rows = MhcflurryPackTestData.Rows(MhcflurryPackTestData.RealOracle, "presentation");
        var weights = ReadWeights(withFlanks: false);

        Assert.Multiple(() =>
        {
            Assert.That(rows, Has.Count.EqualTo(5), "The oracle records five presentation rows.");
            foreach (JsonElement row in rows)
            {
                string peptide = row.GetProperty("peptide").GetString()!;
                double affinity = row.GetProperty("affinity").GetDouble();
                double processing = row.GetProperty("processing_score").GetDouble();
                double expected = row.GetProperty("presentation_score").GetDouble();

                double actual = MhcflurryWeightPack.PresentationScore(affinity, processing, weights);

                Assert.That(actual, Is.EqualTo(expected).Within(AbsTol),
                    $"{peptide}: presentation_score must equal the reference tool's {expected} (S2 point 12).");
                Assert.That(actual, Is.EqualTo(row.GetProperty("presentation_score_numpy").GetDouble()).Within(AbsTol),
                    $"{peptide}: it must also equal the independent NumPy evaluation of the same formula.");
            }
        });
    }

    // M24 — selecting with_flanks changes the coefficients and therefore the score: the same inputs must not give
    // the same number through both rows (otherwise the row selection is not wired up).
    [Test]
    public void PresentationScore_WithFlanksRow_UsesTheOtherCoefficients()
    {
        var withoutFlanks = ReadWeights(withFlanks: false);
        var withFlanks = ReadWeights(withFlanks: true);

        double a = MhcflurryWeightPack.PresentationScore(11927.164294664875, 0.26470959186553955, withoutFlanks);
        double b = MhcflurryWeightPack.PresentationScore(11927.164294664875, 0.26470959186553955, withFlanks);

        Assert.Multiple(() =>
        {
            Assert.That(a, Is.EqualTo(0.020690199901107573).Within(AbsTol),
                "without_flanks reproduces the reference value for SIINFEKL (S4 point 6).");
            Assert.That(b, Is.Not.EqualTo(a).Within(1e-6),
                "with_flanks has different coefficients, so the score differs (S2 point 12).");
            Assert.That(b, Is.InRange(0.0, 1.0), "A logistic score is a probability.");
        });
    }

    // S8 / INV-10 — monotonicity of the combiner on a deterministic grid: both coefficients of both 2020 rows are
    // positive, and from_ic50 is decreasing in IC50, so the score strictly decreases in IC50, strictly increases in
    // the processing score, and stays inside (0,1).
    [Test]
    public void PresentationScore_Grid_IsStrictlyMonotonicAndInsideTheUnitInterval()
    {
        double[] ic50 = [1.0, 5.0, 25.0, 150.0, 900.0, 5000.0, 20000.0, 50000.0];
        double[] processing = [0.0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0];

        Assert.Multiple(() =>
        {
            foreach (bool withFlanks in new[] { false, true })
            {
                var weights = ReadWeights(withFlanks);
                string label = withFlanks ? "with_flanks" : "without_flanks";

                foreach (double p in processing)
                {
                    for (int i = 1; i < ic50.Length; i++)
                    {
                        double stronger = MhcflurryWeightPack.PresentationScore(ic50[i - 1], p, weights);
                        double weaker = MhcflurryWeightPack.PresentationScore(ic50[i], p, weights);
                        Assert.That(weaker, Is.LessThan(stronger),
                            $"{label}: a higher IC50 ({ic50[i]} vs {ic50[i - 1]}) must lower the presentation score (INV-10).");
                        Assert.That(stronger, Is.InRange(double.Epsilon, 1.0 - 1e-12),
                            $"{label}: a logistic score lies strictly inside (0,1) (IC50 {ic50[i - 1]}, proc {p}).");
                    }
                }

                foreach (double x in ic50)
                {
                    for (int j = 1; j < processing.Length; j++)
                    {
                        Assert.That(
                            MhcflurryWeightPack.PresentationScore(x, processing[j], weights),
                            Is.GreaterThan(MhcflurryWeightPack.PresentationScore(x, processing[j - 1], weights)),
                            $"{label}: a higher processing score must raise the presentation score (INV-10).");
                    }
                }
            }
        });
    }

    #endregion
}
