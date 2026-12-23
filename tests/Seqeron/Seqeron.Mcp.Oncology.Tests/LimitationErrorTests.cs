// MCP-ONCO-001 - structured limitation error of the guarded oncology units (ONCO-MHC-001, ONCO-IMMUNE-001).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md ("Limitation-error contract", dataset D6, ASM-1/ASM-2)
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md M10, M11, M12, M13, M15, M16, S-5 (INV-5, INV-9)
// Source: MCP specification 2025-11-25 - schema reference, CallToolResult.isError: "Any errors that
//   originate from the tool SHOULD be reported inside the result object, with isError set to true, *not* as
//   an MCP protocol-level error response. Otherwise, the LLM would not be able to see that an error
//   occurred and self-correct." https://modelcontextprotocol.io/specification/2025-11-25/schema
// Source: MCP specification 2025-11-25 - "Tools", two error channels (protocol errors vs tool execution
//   errors) https://modelcontextprotocol.io/specification/2025-11-25/server/tools
// Source: ModelContextProtocol C# SDK v1.0.0 McpServerImpl.cs - user CallToolFilters run inside the
//   call-tool try/catch and may return their own CallToolResult; SeqeronLimitationException derives from
//   InvalidOperationException and would otherwise be masked by the SDK's generic text.
// Source (in-repo, authority rank 3): src/Seqeron/Algorithms/Seqeron.Genomics.Core/LimitationPolicy.cs
//   (LimitationMode Strict < Moderate < Permissive; SeqeronLimitationException carries LimitationId,
//   Category, MinimumMode, Branch, RelatedTo, Workaround, ReportPath) and docs/Validation/LIMITATIONS.md
//   rows ONCO-MHC-001 and ONCO-IMMUNE-001 (both MinimumMode = Moderate, i.e. blocked in Strict only).
//
// Research-grade, alpha, not for clinical or diagnostic use.
using System.Text.Json;
using ModelContextProtocol.Client;
using ModelContextProtocol.Protocol;
using NUnit.Framework;

namespace Seqeron.Mcp.Oncology.Tests;

/// <summary>
/// A guarded call never returns a number when the effective <c>LimitationPolicy</c> mode forbids it: the
/// model receives a tool execution error whose <c>structuredContent.error</c> names the limitation, the
/// mode that would allow it and the workaround. The server runs in <c>Strict</c> by default (Evidence
/// ASM-1); the operator relaxes it with <c>SEQERON_LIMITATION_MODE</c>, the model cannot (INV-9).
/// </summary>
[TestFixture]
public sealed class LimitationErrorTests
{
    // Evidence "Limitation-error contract": the six members that call LimitationPolicy.Enforce.
    private static readonly string[] GuardedTools =
    {
        "predict_binding_half_life_bimas",
        "predict_ic50_smm",
        "predict_and_classify_smm",
        "estimate_tumor_purity_from_estimate_score",
        "deconvolute_immune_cells",
        "deconvolute_immune_cells_nusvr",
    };

    // A two-position caller matrix for the BIMAS tool (TestSpec M11 "a two-position caller matrix"), in the
    // documented generic matrix format: one line per peptide position, RESIDUE=VALUE tokens, optional
    // CONST=VALUE (OncologyAnalyzer.LoadScoringMatrix, src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/
    // OncologyAnalyzer.Neoantigen.cs; BIMAS HLA peptide motif search documentation).
    // U5 correction (B34): the previous value - a three-line TSV "Pos<TAB>A<TAB>C" / "1<TAB>0.0<TAB>0.0" /
    // "2<TAB>0.0<TAB>0.0" - is accepted by NEITHER documented loader (the generic loader needs RESIDUE=VALUE
    // tokens and rejects the token 'Pos'; the IEDB loader needs a 'NumCols: k' header plus 20 residue rows
    // and an intercept), so the call failed with a FormatException from the matrix parse and never reached
    // the ONCO-MHC-001 guard this fixture is about. The replacement is still a two-position matrix and the
    // assertions are unchanged.
    private static readonly string[] BimasTwoPositionMatrixLines =
    {
        "CONST=1.0",
        "A=1.0",
        "A=1.0",
    };

    // The same two positions in the IEDB mhc_i SMM format the SMM tools read (OncologyAnalyzer
    // .LoadIedbSmmMatrix): the 'NumCols' header, one row of two values per standard amino acid in the
    // IEDB residue order, and the intercept on the last line (Peters & Sette 2005, BMC Bioinformatics 6:132).
    private static readonly string[] SmmTwoPositionMatrixLines =
        [
            "NumCols: 2",
            .. "ACDEFGHIKLMNPQRSTVWY".Select(residue => $"{residue} 0.0 0.0"),
            "0.0",
        ];

    private static object ArgumentsFor(string tool) => tool switch
    {
        "predict_binding_half_life_bimas" => new { peptide = "AA", matrixLines = BimasTwoPositionMatrixLines },
        "predict_ic50_smm" => new { peptide = "AA", matrixLines = SmmTwoPositionMatrixLines },
        "predict_and_classify_smm" => new { peptide = "AA", matrixLines = SmmTwoPositionMatrixLines },
        "estimate_tumor_purity_from_estimate_score" => new { estimateScore = 0.5 },
        "deconvolute_immune_cells" => new
        {
            expressionProfile = new Dictionary<string, double>(),
            signatureMatrix = new Dictionary<string, Dictionary<string, double>>(),
        },
        "deconvolute_immune_cells_nusvr" => new
        {
            expressionProfile = new Dictionary<string, double>(),
            signatureMatrix = new Dictionary<string, Dictionary<string, double>>(),
        },
        _ => throw new ArgumentOutOfRangeException(nameof(tool), tool, "not a guarded tool"),
    };

    private static async Task<McpClient> StartServerAsync(string? limitationMode)
    {
        var dll = Path.Combine(AppContext.BaseDirectory, "Seqeron.Mcp.Oncology.dll");
        Assert.That(File.Exists(dll), Is.True, $"server assembly not found: {dll}");
        var options = new StdioClientTransportOptions
        {
            Name = "Seqeron.Mcp.Oncology",
            Command = "dotnet",
            Arguments = [dll],
        };
        if (limitationMode is not null)
            options.EnvironmentVariables = new Dictionary<string, string?> { ["SEQERON_LIMITATION_MODE"] = limitationMode };
        using var timeout = new CancellationTokenSource(TimeSpan.FromSeconds(60));
        return await McpClient.CreateAsync(new StdioClientTransport(options), cancellationToken: timeout.Token);
    }

    private static async Task<CallToolResult> CallRawAsync(McpClient client, string tool, object arguments)
    {
        var args = JsonSerializer.SerializeToElement(arguments)
            .EnumerateObject()
            .ToDictionary(p => p.Name, p => (object?)p.Value);
        using var timeout = new CancellationTokenSource(TimeSpan.FromSeconds(60));
        return await client.CallToolAsync(tool, args, cancellationToken: timeout.Token);
    }

    private static JsonElement ErrorObject(CallToolResult result, string tool)
    {
        var text = result.Content.OfType<TextContentBlock>().FirstOrDefault()?.Text;
        Assert.That(result.IsError, Is.True,
            $"{tool} must report the limitation as a tool execution error (MCP CallToolResult.isError), got: {text}");
        Assert.That(result.StructuredContent, Is.Not.Null,
            $"{tool}: the limitation error must be structured so the vaccine flow can stop on it (ASM-2)");
        var structured = JsonSerializer.SerializeToElement(result.StructuredContent);
        Assert.That(structured.TryGetProperty("error", out var error), Is.True,
            $"{tool}: structuredContent must carry an 'error' object");

        // MCP spec: "For backwards compatibility, a tool that returns structured content SHOULD also return
        // the serialized JSON in a TextContent block."
        Assert.That(text, Is.Not.Null.And.Not.Empty, $"{tool}: the text block must repeat the JSON");
        using var fromText = JsonDocument.Parse(text!);
        Assert.That(fromText.RootElement.GetProperty("error").GetProperty("limitationId").GetString(),
            Is.EqualTo(error.GetProperty("limitationId").GetString()),
            $"{tool}: the text block and structuredContent must be the same object");
        return error;
    }

    // M10 / D6 L-1 - ONCO-IMMUNE-001 under the server default Strict: the ESTIMATE absolute-purity
    // transform is blocked and the model is told which limitation stopped it and what to do.
    // Every field below is copied from LimitationPolicy.cs / LIMITATIONS.md (Evidence S6), not from a run.
    [Test]
    public async Task EstimateTumorPurityFromEstimateScore_UnderStrict_ReturnsTheStructuredLimitationError()
    {
        await using var client = await StartServerAsync(limitationMode: null);

        var error = ErrorObject(
            await CallRawAsync(client, "estimate_tumor_purity_from_estimate_score", ArgumentsFor("estimate_tumor_purity_from_estimate_score")),
            "estimate_tumor_purity_from_estimate_score");

        Assert.Multiple(() =>
        {
            Assert.That(error.GetProperty("code").GetString(), Is.EqualTo("limitation"),
                "the stable machine-readable code of a limitation error (Evidence 'Limitation-error contract')");
            Assert.That(error.GetProperty("limitationId").GetString(), Is.EqualTo("ONCO-IMMUNE-001"),
                "LIMITATIONS.md row of the ESTIMATE purity transform / CIBERSORT deconvolution");
            Assert.That(error.GetProperty("category").GetString(), Is.EqualTo("DataBlocked"),
                "LimitationCatalog category of ONCO-IMMUNE-001 (LimitationPolicy.cs)");
            Assert.That(error.GetProperty("minimumMode").GetString(), Is.EqualTo("Moderate"),
                "ONCO-IMMUNE-001 MinimumMode = Moderate: blocked in Strict only (LimitationPolicy.cs)");
            Assert.That(error.GetProperty("effectiveMode").GetString(), Is.EqualTo("Strict"),
                "the server default is Strict (ASM-1): a guarded number never reaches the model unasked");
            Assert.That(error.GetProperty("reportPath").GetString(),
                Is.EqualTo("docs/Validation/reports/ONCO-IMMUNE-001.md"),
                "LimitationCatalog ReportPath of ONCO-IMMUNE-001");
            Assert.That(error.GetProperty("stop").GetBoolean(), Is.True,
                "stop = true is the signal for the vaccine flow's stop rule at a guarded unit");
            Assert.That(error.GetProperty("workaround").GetString(), Is.Not.Null.And.Not.Empty,
                "the exception message already names the workaround (LimitationPolicy.cs)");
            Assert.That(error.GetProperty("researchGrade").GetString(),
                Is.EqualTo("research-grade, alpha, not for clinical or diagnostic use"));
        });
    }

    // M11 / D6 L-2 - ONCO-MHC-001 under Strict: the matrix-based (SMM / BIMAS) branch is blocked.
    [Test]
    public async Task PredictIc50Smm_UnderStrict_ReturnsTheMhcLimitationError()
    {
        await using var client = await StartServerAsync(limitationMode: null);

        var error = ErrorObject(
            await CallRawAsync(client, "predict_ic50_smm", ArgumentsFor("predict_ic50_smm")),
            "predict_ic50_smm");

        Assert.Multiple(() =>
        {
            Assert.That(error.GetProperty("code").GetString(), Is.EqualTo("limitation"));
            Assert.That(error.GetProperty("limitationId").GetString(), Is.EqualTo("ONCO-MHC-001"),
                "LIMITATIONS.md row of the matrix (SMM / BIMAS) pMHC binding branch");
            Assert.That(error.GetProperty("branch").GetString(), Does.StartWith("matrix (SMM / BIMAS)"),
                "LimitationCatalog branch text of ONCO-MHC-001 (LimitationPolicy.cs)");
            Assert.That(error.GetProperty("minimumMode").GetString(), Is.EqualTo("Moderate"));
            Assert.That(error.GetProperty("effectiveMode").GetString(), Is.EqualTo("Strict"));
            Assert.That(error.GetProperty("reportPath").GetString(),
                Is.EqualTo("docs/Validation/reports/ONCO-MHC-001.md"));
            Assert.That(error.GetProperty("stop").GetBoolean(), Is.True);
        });
    }

    // M12 / D6 L-3 / INV-5 - all six guarded tools: a limitation error and NO numeric field in the result.
    [Test]
    public async Task EveryGuardedTool_UnderStrict_ReturnsALimitationErrorWithoutANumber()
    {
        await using var client = await StartServerAsync(limitationMode: null);

        foreach (var tool in GuardedTools)
        {
            var result = await CallRawAsync(client, tool, ArgumentsFor(tool));
            var error = ErrorObject(result, tool);
            var structured = JsonSerializer.SerializeToElement(result.StructuredContent);

            Assert.Multiple(() =>
            {
                Assert.That(error.GetProperty("code").GetString(), Is.EqualTo("limitation"), tool);
                Assert.That(structured.EnumerateObject().Select(p => p.Name), Is.EqualTo(new[] { "error" }),
                    $"{tool}: a blocked call returns the error only - no partial result beside it");
                foreach (var member in error.EnumerateObject())
                    Assert.That(member.Value.ValueKind, Is.Not.EqualTo(JsonValueKind.Number),
                        $"{tool}.error.{member.Name}: a guarded call must not carry a number (INV-5)");
            });
        }
    }

    // M13 / D6 L-4 - both guards have MinimumMode = Moderate, so the operator's SEQERON_LIMITATION_MODE
    // =moderate lets the call through. Value: ONCO-IMMUNE-001 TestSpec M1 "empty expression profile ->
    // zero scores / zero fractions" (Newman et al. 2015 CIBERSORT, https://doi.org/10.1038/nmeth.3337:
    // the fractions of a profile that overlaps no signature gene are all zero).
    [Test]
    public async Task DeconvoluteImmuneCells_UnderModerate_ReturnsAResultNotAnError()
    {
        await using var client = await StartServerAsync(limitationMode: "moderate");

        var result = await CallRawAsync(client, "deconvolute_immune_cells", ArgumentsFor("deconvolute_immune_cells"));
        var text = result.Content.OfType<TextContentBlock>().FirstOrDefault()?.Text;

        Assert.That(result.IsError, Is.Not.True,
            $"ONCO-IMMUNE-001 MinimumMode = Moderate: the guard allows Moderate and Permissive, got: {text}");
        using var json = JsonDocument.Parse(text!);
        Assert.Multiple(() =>
        {
            Assert.That(json.RootElement.GetProperty("overlappingGenes").GetInt32(), Is.EqualTo(0),
                "no gene overlaps an empty signature matrix (ONCO-IMMUNE-001 M1)");
            Assert.That(json.RootElement.GetProperty("cellFractions").EnumerateObject().Select(p => p.Value.GetDouble()),
                Is.All.EqualTo(0.0).Within(1e-12),
                "an expression profile with no overlapping gene gives zero fractions (ONCO-IMMUNE-001 M1)");
        });
    }

    // S-5 - the environment override is parsed case-insensitively; an unknown value must stop the server
    // with a message instead of silently falling back to the library default Moderate (ASM-1: the operator
    // must not believe a mode is in force that is not).
    [TestCase("strict", "Strict")]
    [TestCase("MODERATE", "Moderate")]
    [TestCase("Permissive", "Permissive")]
    public async Task LimitationModeEnvironmentOverride_IsCaseInsensitive(string value, string expectedEffectiveMode)
    {
        await using var client = await StartServerAsync(value);

        var result = await CallRawAsync(client, "estimate_tumor_purity_from_estimate_score",
            ArgumentsFor("estimate_tumor_purity_from_estimate_score"));

        if (expectedEffectiveMode == "Strict")
        {
            Assert.That(ErrorObject(result, "estimate_tumor_purity_from_estimate_score")
                    .GetProperty("effectiveMode").GetString(),
                Is.EqualTo("Strict"), $"SEQERON_LIMITATION_MODE={value} must select Strict");
        }
        else
        {
            Assert.That(result.IsError, Is.Not.True,
                $"SEQERON_LIMITATION_MODE={value} is at or above MinimumMode = Moderate, so the call is allowed");
        }
    }

    // M15 - an unguarded member of the same unit must not be blocked: MhcflurryAffinityPredictor contains
    // no LimitationPolicy.Enforce call (Evidence S6.2), so the pseudosequence lookup answers under Strict.
    // Value: ONCO-MHC-001 TestSpec MF3 (bundled MHCflurry allele -> 37-residue pseudosequence table,
    // models_class1_pan 20200610).
    [Test]
    public async Task UnguardedMhcflurryLookup_UnderStrict_ReturnsAResult()
    {
        await using var client = await StartServerAsync(limitationMode: null);

        var result = await CallRawAsync(client, "mhcflurry_pseudosequence", new { allele = "HLA-A*02:01" });
        var text = result.Content.OfType<TextContentBlock>().FirstOrDefault()?.Text;

        Assert.That(result.IsError, Is.Not.True,
            $"mhcflurry_pseudosequence is not a guarded call (Evidence S6.2, OQ-2), got: {text}");
        using var json = JsonDocument.Parse(text!);
        Assert.That(json.RootElement.GetProperty("pseudosequence").GetString(),
            Is.EqualTo("YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWYA"),
            "ONCO-MHC-001 TestSpec MF3: bundled pseudosequence of HLA-A*02:01 (37 residues)");
    }

    // M16 / D6 L-6 / finding F-1 (open question OQ-6) - ImmuneAnalyzer.EstimateInfiltration returns the
    // ESTIMATE-transformed TumorPurity WITHOUT LimitationPolicy.Enforce("ONCO-IMMUNE-001"), although
    // EstimateTumorPurity - the same transform - is guarded. The roadmap requires that a guarded number
    // never reaches the model as a value under Strict, so the contract is: no tumourPurity number here.
    // The MCP tool adds no logic, so the fix belongs in the library: this test is EXPECTED RED until
    // ONCO-IMMUNE-001 enforces in EstimateInfiltration or splits the purity field out. It is reported red,
    // not skipped and not weakened.
    [Test]
    public async Task EstimateImmuneInfiltration_UnderStrict_DoesNotLeakTheEstimateTransformedPurity()
    {
        await using var client = await StartServerAsync(limitationMode: null);

        var result = await CallRawAsync(client, "estimate_immune_infiltration",
            new { expressionProfile = new Dictionary<string, double>() });
        var text = result.Content.OfType<TextContentBlock>().FirstOrDefault()?.Text;

        if (result.IsError is true)
        {
            Assert.That(ErrorObject(result, "estimate_immune_infiltration").GetProperty("limitationId").GetString(),
                Is.EqualTo("ONCO-IMMUNE-001"),
                "if the library guards the ESTIMATE transform here, it is the ONCO-IMMUNE-001 guard");
            return;
        }

        using var json = JsonDocument.Parse(text!);
        Assert.That(json.RootElement.TryGetProperty("tumorPurity", out var purity) &&
                    purity.ValueKind == JsonValueKind.Number,
            Is.False,
            "F-1 / OQ-6: under Strict the ESTIMATE absolute-purity transform (ONCO-IMMUNE-001) must not " +
            "reach the model as a number through the unguarded EstimateInfiltration member");
    }
}
