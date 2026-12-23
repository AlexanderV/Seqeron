// MCP-ONCO-001 - the Moderate-mode NUMERIC delegation rows of the six guarded tools (TestSpec D061, D062,
// D063, D081, D161, D162, D163). Under the server default Strict these calls return the structured limitation
// error (LimitationErrorTests); at SEQERON_LIMITATION_MODE=moderate - the MinimumMode of both guards - the
// number is allowed through, and these are the values the published sources give.
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (ASM-1, ASM-2, limitation rows L-1..L-4)
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows D061-D063, D081, D161-D163
// Backing units: ONCO-MHC-001 (docs/Evidence/ONCO-MHC-001-Evidence.md) and ONCO-IMMUNE-001
//   (docs/Evidence/ONCO-IMMUNE-001-Evidence.md)
// Source: BIMAS - "Information & background on the HLA peptide motif searches" (NIH/CIT/CBEL; Taylor & Parker),
//   the product rule T-half = finalConstant * PRODUCT(coefficients) with an unlisted residue contributing
//   exactly 1.00; http://www-bimas.cit.nih.gov/molbio/hla_bind/hla_motif_search_info.html (archived
//   https://web.archive.org/web/20041016022153/http://www-bimas.cit.nih.gov/molbio/hla_bind/hla_motif_search_info.html)
// Source: Peters B & Sette A (2005), BMC Bioinformatics 6:132 (SMM) and the IEDB mhc_i reference implementation
//   (seqpredictor.py, SMMMatrix.load_text_file / predict_peptide_list: score = pow(10, score), unit IC50 nM) -
//   the additive matrix is fitted to log10(IC50); https://doi.org/10.1186/1471-2105-6-132
// Source: Yoshihara K et al. (2013), Nature Communications 4:2612 (ESTIMATE) - tumour purity =
//   cos(0.6049872018 + 0.0001467884 * ESTIMATE score), with a negative cosine out of the calibrated domain;
//   https://doi.org/10.1038/ncomms3612
// Source: Newman AM et al. (2015), Nature Methods 12(5):453-457 (CIBERSORT) - the linear mixture model
//   m = B*f behind the deconvolution; https://doi.org/10.1038/nmeth.3337
// Source: scikit-learn 1.6.1 NuSVR(kernel='linear', nu, C=1.0) (libsvm), the cross-implementation reference of
//   ONCO-IMMUNE-001 Dataset 5; https://scikit-learn.org
// The matrices here are CALLER-SUPPLIED by design (ONCO-MHC-001 assumption 1, ONCO-IMMUNE-001 assumption 1: no
// redistributable trained HLA matrix and no LM22), so every number below is either a published worked example of
// the scoring rule, the documented synthetic IEDB-format oracle of ONCO-MHC-001 (cell (residue i of
// ACDEFGHIKLMNPQRSTVWY, position j) = (((7i + 3j) mod 11) - 5)/20, offset 2.5), or the scikit-learn reference of
// ONCO-IMMUNE-001 Dataset 5 - never this library's output.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using System.Text.Json;
using ModelContextProtocol.Client;
using ModelContextProtocol.Protocol;
using NUnit.Framework;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class GuardedModerateModeValuesTests
{
    private const string IedbSmmResidues = "ACDEFGHIKLMNPQRSTVWY";

    private static async Task<McpClient> StartModerateServerAsync()
    {
        var dll = Path.Combine(AppContext.BaseDirectory, "Seqeron.Mcp.Oncology.dll");
        Assert.That(File.Exists(dll), Is.True, $"server assembly not found: {dll}");
        var options = new StdioClientTransportOptions
        {
            Name = "Seqeron.Mcp.Oncology",
            Command = "dotnet",
            Arguments = [dll],
            EnvironmentVariables = new Dictionary<string, string?> { ["SEQERON_LIMITATION_MODE"] = "moderate" },
        };
        using var timeout = new CancellationTokenSource(TimeSpan.FromSeconds(60));
        return await McpClient.CreateAsync(new StdioClientTransport(options), cancellationToken: timeout.Token);
    }

    private static async Task<JsonElement> CallAsync(McpClient client, string tool, object arguments)
    {
        var args = JsonSerializer.SerializeToElement(arguments)
            .EnumerateObject()
            .ToDictionary(p => p.Name, p => (object?)p.Value);
        using var timeout = new CancellationTokenSource(TimeSpan.FromSeconds(60));
        var result = await client.CallToolAsync(tool, args, cancellationToken: timeout.Token);
        var text = result.Content.OfType<TextContentBlock>().FirstOrDefault()?.Text;
        Assert.That(result.IsError, Is.Not.True,
            $"{tool}: MinimumMode = Moderate, so SEQERON_LIMITATION_MODE=moderate allows the call, got: {text}");
        Assert.That(text, Is.Not.Null.And.Not.Empty, $"{tool}: the text block must repeat the JSON result");
        return JsonDocument.Parse(text!).RootElement.Clone();
    }

    #region predict_binding_half_life_bimas (D061)

    // D061 - ONCO-MHC-001 "BIMAS product rule" dataset: with the final constant 10.0 and the coefficients
    // L = 2.0 (position 1), M = 3.0 (position 2) and V = 1.5 (position 3), the peptide LMV has
    // T-half = 10.0 * 2.0 * 3.0 * 1.5 = 90.0, while AAA matches no listed residue, so every coefficient is the
    // neutral 1.00 and T-half is the final constant 10.0.
    [TestCase("LMV", 90.0, TestName = "PredictBindingHalfLifeBimas_UnderModerate_ProductRule")]
    [TestCase("AAA", 10.0, TestName = "PredictBindingHalfLifeBimas_UnderModerate_UnlistedResiduesAreNeutral")]
    public async Task PredictBindingHalfLifeBimas_UnderModerate_MatchesTheBimasProductRule(
        string peptide, double expectedHalfLife)
    {
        await using var client = await StartModerateServerAsync();

        var result = await CallAsync(client, "predict_binding_half_life_bimas", new
        {
            peptide,
            matrixLines = new[] { "CONST=10.0", "L=2.0", "M=3.0", "V=1.5" },
        });

        Assert.That(result.GetProperty("halfLife").GetDouble(), Is.EqualTo(expectedHalfLife).Within(1e-12),
            $"ONCO-MHC-001: BIMAS T-half of {peptide} = finalConstant * PRODUCT(coefficients), unlisted = 1.00 " +
            "(BIMAS scoring documentation)");
    }

    #endregion

    #region predict_ic50_smm (D062)

    // D062 - ONCO-MHC-001 "synthetic IEDB-format 9-mer matrix" oracle (a verbatim port of the IEDB mhc_i code,
    // tools/review/oracles/B26/mhc_smm_oracle.py): with cell (residue i, position j) = (((7i + 3j) mod 11) - 5)/20
    // and the intercept 2.5, GILGFVFTL scores 2.0 and so predicts 100 nM, SLYNTVATL 316.22776601683796 nM,
    // AAAAAAAAA 223.87211385683401 nM and WWWWWWWWW 251.18864315095797 nM (IC50 = 10^score).
    [TestCase("GILGFVFTL", 100.0, TestName = "PredictIc50Smm_UnderModerate_Oracle_GILGFVFTL")]
    [TestCase("SLYNTVATL", 316.22776601683796, TestName = "PredictIc50Smm_UnderModerate_Oracle_SLYNTVATL")]
    [TestCase("AAAAAAAAA", 223.87211385683401, TestName = "PredictIc50Smm_UnderModerate_Oracle_polyA")]
    [TestCase("WWWWWWWWW", 251.18864315095797, TestName = "PredictIc50Smm_UnderModerate_Oracle_polyW")]
    public async Task PredictIc50Smm_UnderModerate_MatchesTheIedbSmmOracle(string peptide, double expectedIc50)
    {
        await using var client = await StartModerateServerAsync();

        var result = await CallAsync(client, "predict_ic50_smm", new
        {
            peptide,
            matrixLines = SyntheticIedbMatrix(offset: 2.5),
        });

        Assert.That(result.GetProperty("ic50Nm").GetDouble(), Is.EqualTo(expectedIc50).Within(1e-9),
            $"ONCO-MHC-001: IC50 = 10^(offset + SUM contributions) for {peptide} " +
            "(IEDB mhc_i SMMMatrix; Peters & Sette 2005)");
    }

    #endregion

    #region predict_and_classify_smm (D063)

    // D063 - ONCO-MHC-001: the same oracle with the IEDB affinity tiers - SYFPEITHI predicts
    // 501.18723362727246 nM, just above the 500 nM cut-off, so it is a non-binder, while the same GILGFVFTL
    // matrix shifted to the intercept 1.2 predicts 5.0118723362727193 nM, a strong binder.
    [Test]
    public async Task PredictAndClassifySmm_UnderModerate_MatchesTheIedbSmmOracleAndTiers()
    {
        await using var client = await StartModerateServerAsync();

        var nonBinder = await CallAsync(client, "predict_and_classify_smm", new
        {
            peptide = "SYFPEITHI",
            matrixLines = SyntheticIedbMatrix(offset: 2.5),
        });
        var strong = await CallAsync(client, "predict_and_classify_smm", new
        {
            peptide = "GILGFVFTL",
            matrixLines = SyntheticIedbMatrix(offset: 1.2),
        });

        Assert.Multiple(() =>
        {
            Assert.That(nonBinder.GetProperty("ic50Nm").GetDouble(),
                Is.EqualTo(501.18723362727246).Within(1e-9),
                "ONCO-MHC-001: SYFPEITHI scores 2.7 on the oracle matrix (IEDB mhc_i SMMMatrix)");
            Assert.That(nonBinder.GetProperty("strength").GetString(), Is.EqualTo("NonBinder"),
                "ONCO-MHC-001: 501.19 nM is above the 500 nM IEDB affinity cut-off (MCP-ONCO-001 INV-6: " +
                "the enum reaches the model as an exact string)");
            Assert.That(strong.GetProperty("ic50Nm").GetDouble(),
                Is.EqualTo(5.0118723362727193).Within(1e-9),
                "ONCO-MHC-001: GILGFVFTL at the intercept 1.2 scores 0.7 (IEDB mhc_i SMMMatrix)");
            Assert.That(strong.GetProperty("strength").GetString(), Is.EqualTo("Strong"),
                "ONCO-MHC-001: 5.01 nM is a strong binder on the IEDB tiers (INV-6)");
        });
    }

    #endregion

    #region estimate_tumor_purity_from_estimate_score (D081)

    // D081 - ONCO-IMMUNE-001 (Yoshihara et al. 2013, reproduced verbatim by hacksig::hack_estimate and
    // tidyestimate): purity = cos(0.6049872018 + 0.0001467884 * score). The values below are that published
    // formula evaluated in IEEE double; a score of 7000 puts the argument past pi/2, where the cosine turns
    // negative and the reference implementation reports NA - INV-7 sends it to the model as JSON null.
    [TestCase(0.0, 0.8225093766958238, TestName = "EstimateTumorPurityFromEstimateScore_UnderModerate_Score0")]
    [TestCase(2000.0, 0.622734183008311, TestName = "EstimateTumorPurityFromEstimateScore_UnderModerate_Score2000")]
    [TestCase(4000.0, 0.36967156815819274, TestName = "EstimateTumorPurityFromEstimateScore_UnderModerate_Score4000")]
    [TestCase(6000.0, 0.08497612331129345, TestName = "EstimateTumorPurityFromEstimateScore_UnderModerate_Score6000")]
    public async Task EstimateTumorPurityFromEstimateScore_UnderModerate_MatchesTheEstimateCosine(
        double estimateScore, double expectedPurity)
    {
        await using var client = await StartModerateServerAsync();

        var result = await CallAsync(client, "estimate_tumor_purity_from_estimate_score", new { estimateScore });

        Assert.That(result.GetProperty("purity").GetDouble(), Is.EqualTo(expectedPurity).Within(1e-12),
            $"ONCO-IMMUNE-001: cos(0.6049872018 + 0.0001467884 * {estimateScore}) " +
            "(Yoshihara et al. 2013)");
    }

    // D081 - out of the calibrated domain: the reference implementation sets a negative cosine to NA.
    [Test]
    public async Task EstimateTumorPurityFromEstimateScore_UnderModerate_OutOfDomainIsNull()
    {
        await using var client = await StartModerateServerAsync();

        var result = await CallAsync(client, "estimate_tumor_purity_from_estimate_score",
            new { estimateScore = 7000.0 });

        Assert.That(result.GetProperty("purity").ValueKind, Is.EqualTo(JsonValueKind.Null),
            "ONCO-IMMUNE-001: cos(0.6049872018 + 0.0001467884 * 7000) is negative, which tidyestimate reports " +
            "as NA (MCP-ONCO-001 INV-7: an undefined statistic reaches the model as JSON null)");
    }

    #endregion

    #region deconvolute_immune_cells (D161) and deconvolute_immune_cells_nusvr (D162, D163)

    // D161 - ONCO-IMMUNE-001 Datasets 1 and 2 (Newman et al. 2015 linear mixture m = B*f): on a signature whose
    // three cell types have disjoint markers, the bulk profile of a pure population is recovered as that type at
    // fraction 1 and the bulk of a 50:50 mixture as 0.5 each.
    [Test]
    public async Task DeconvoluteImmuneCells_UnderModerate_RecoversThePlantedMixture()
    {
        await using var client = await StartModerateServerAsync();

        var pure = await CallAsync(client, "deconvolute_immune_cells", new
        {
            expressionProfile = Bulk(1.0, 0.0, 0.0),
            signatureMatrix = DisjointMarkerSignature,
        });
        var halfAndHalf = await CallAsync(client, "deconvolute_immune_cells", new
        {
            expressionProfile = Bulk(0.5, 0.5, 0.0),
            signatureMatrix = DisjointMarkerSignature,
        });

        Assert.Multiple(() =>
        {
            Assert.That(pure.GetProperty("cellFractions").GetProperty("TypeA").GetDouble(),
                Is.EqualTo(1.0).Within(0.01),
                "ONCO-IMMUNE-001 Dataset 1: the bulk of a pure population is that population " +
                "(Newman et al. 2015)");
            Assert.That(halfAndHalf.GetProperty("cellFractions").GetProperty("TypeA").GetDouble(),
                Is.EqualTo(0.5).Within(0.01),
                "ONCO-IMMUNE-001 Dataset 2: a 50:50 mixture recovers 0.5 (Newman et al. 2015)");
            Assert.That(halfAndHalf.GetProperty("cellFractions").GetProperty("TypeB").GetDouble(),
                Is.EqualTo(0.5).Within(0.01),
                "ONCO-IMMUNE-001 Dataset 2: and 0.5 for the other half (Newman et al. 2015)");
            Assert.That(
                halfAndHalf.GetProperty("cellFractions").EnumerateObject().Sum(p => p.Value.GetDouble()),
                Is.EqualTo(1.0).Within(1e-9),
                "ONCO-IMMUNE-001: CIBERSORT fractions are normalised to 1 (Newman et al. 2015)");
        });
    }

    // D162 / D163 - ONCO-IMMUNE-001 Dataset 5 (scikit-learn 1.6.1 NuSVR, linear kernel, C = 1.0, the nu with the
    // lowest RMSE): on the three-type disjoint-marker signature with planted fractions 0.5 / 0.2 / 0.3, the
    // normalised sklearn fractions are TypeA 0.508497, TypeB 0.179491 and TypeC 0.312012, which the unit's
    // cross-implementation check reproduces to better than 2e-3.
    [Test]
    public async Task DeconvoluteImmuneCellsNuSvr_UnderModerate_MatchesScikitLearnNuSvr()
    {
        await using var client = await StartModerateServerAsync();

        var result = await CallAsync(client, "deconvolute_immune_cells_nusvr", new
        {
            expressionProfile = Bulk(0.5, 0.2, 0.3),
            signatureMatrix = DisjointMarkerSignature,
        });
        var fractions = result.GetProperty("cellFractions");

        Assert.Multiple(() =>
        {
            Assert.That(fractions.GetProperty("TypeA").GetDouble(), Is.EqualTo(0.508497).Within(2e-3),
                "ONCO-IMMUNE-001 Dataset 5: sklearn NuSVR TypeA (scikit-learn 1.6.1, libsvm)");
            Assert.That(fractions.GetProperty("TypeB").GetDouble(), Is.EqualTo(0.179491).Within(2e-3),
                "ONCO-IMMUNE-001 Dataset 5: sklearn NuSVR TypeB (scikit-learn 1.6.1, libsvm)");
            Assert.That(fractions.GetProperty("TypeC").GetDouble(), Is.EqualTo(0.312012).Within(2e-3),
                "ONCO-IMMUNE-001 Dataset 5: sklearn NuSVR TypeC (scikit-learn 1.6.1, libsvm)");
            Assert.That(fractions.EnumerateObject().Sum(p => p.Value.GetDouble()), Is.EqualTo(1.0).Within(1e-9),
                "ONCO-IMMUNE-001: the nu-SVR fractions are normalised to 1 (Newman et al. 2015)");
        });
    }

    #endregion

    // ONCO-MHC-001 "synthetic IEDB-format 9-mer matrix": the IEDB SMM file layout - "NumCols: 9", then one row
    // per standard amino acid in the order ACDEFGHIKLMNPQRSTVWY with nine values, then the intercept.
    private static string[] SyntheticIedbMatrix(double offset)
    {
        var lines = new List<string> { "NumCols: 9" };
        for (int i = 0; i < IedbSmmResidues.Length; i++)
        {
            var values = Enumerable.Range(0, 9)
                .Select(j => (((((7 * i) + (3 * j)) % 11) - 5) / 20.0).ToString("0.00", System.Globalization.CultureInfo.InvariantCulture));
            lines.Add($"{IedbSmmResidues[i]} {string.Join(' ', values)}");
        }

        lines.Add(offset.ToString("0.0#", System.Globalization.CultureInfo.InvariantCulture));
        return [.. lines];
    }

    // ONCO-IMMUNE-001 Dataset 5: three cell types with three disjoint markers each.
    private static readonly Dictionary<string, Dictionary<string, double>> DisjointMarkerSignature = new()
    {
        ["TypeA"] = new() { ["a1"] = 10, ["a2"] = 8, ["a3"] = 6 },
        ["TypeB"] = new() { ["b1"] = 9, ["b2"] = 7, ["b3"] = 5 },
        ["TypeC"] = new() { ["c1"] = 11, ["c2"] = 4, ["c3"] = 8 },
    };

    // The bulk profile m = B*f of that signature for the planted fractions.
    private static Dictionary<string, double> Bulk(double a, double b, double c) => new()
    {
        ["a1"] = 10 * a, ["a2"] = 8 * a, ["a3"] = 6 * a,
        ["b1"] = 9 * b, ["b2"] = 7 * b, ["b3"] = 5 * b,
        ["c1"] = 11 * c, ["c2"] = 4 * c, ["c3"] = 8 * c,
    };
}
