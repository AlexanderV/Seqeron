// MCP-ONCO-001 - real-server (stdio) contract of Seqeron.Mcp.Oncology.
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (S1 points 1-4, S3, "Corner Cases")
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md M4, M5, M6, M7, M8, M9, S-6
// Source: MCP specification 2025-11-25 - "Tools": "Tool Execution Errors: Reported in tool results with
//   isError: true: API failures; Input validation errors (e.g., date in wrong format, value out of range);
//   Business logic errors" and "If an output schema is provided: Servers MUST provide structured results
//   that conform to this schema" - https://modelcontextprotocol.io/specification/2025-11-25/server/tools
// Source: ModelContextProtocol C# SDK v1.0.0 McpServerImpl.cs (the call-tool pipeline sends the message of
//   an McpException and replaces every other exception message with "An error occurred invoking '<tool>'.")
//   https://raw.githubusercontent.com/modelcontextprotocol/csharp-sdk/v1.0.0/src/ModelContextProtocol.Core/Server/McpServerImpl.cs
// Source: ONCO-TMB-001 Evidence / TestSpec - TMB = mutations / Mb, Chalmers et al. 2017, Genome Medicine
//   9:34, https://doi.org/10.1186/s13073-017-0424-2 (targetRegionMb must be positive).
//
// Research-grade, alpha, not for clinical or diagnostic use.
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Mcp.Tests.Contracts;

namespace Seqeron.Mcp.Oncology.Tests;

/// <summary>
/// End-to-end contract over the real MCP protocol: the server starts on stdio, lists exactly the
/// documented 187 tools with the documented inputs, and every example of
/// <c>docs/mcp/tools/oncology/*.mcp.json</c> returns a result conforming to its <c>outputSchema</c>
/// (inherited tests of <see cref="StdioServerContractTestsBase"/>, M4-M6). The tests added here pin the
/// wire form of an input error (M7, M8, S-6) and of an undefined statistic (M9, INV-7).
/// </summary>
[TestFixture]
public sealed class StdioServerContractTests : StdioServerContractTestsBase
{
    protected override string ServerAssemblyName => "Seqeron.Mcp.Oncology";

    protected override string DocsFolder => "oncology";

    // M7 - an input validation error is a TOOL EXECUTION error carrying the library's own message, not a
    // protocol error and not the SDK's generic text (MCP spec "Error Handling" point 1; SDK McpException
    // path). TMB is mutations per megabase, so a non-positive denominator is out of range
    // (ONCO-TMB-001: Chalmers et al. 2017, Genome Medicine 9:34).
    [Test]
    public async Task InputValidationError_ReachesTheModelWithTheLibraryMessage()
    {
        var zeroDenominator = await CallForErrorAsync("calculate_tmb",
            new { mutationCount = 11, targetRegionMb = 0.0 });
        var negativeCount = await CallForErrorAsync("calculate_tmb",
            new { mutationCount = -1, targetRegionMb = 1.1 });

        Assert.Multiple(() =>
        {
            Assert.That(zeroDenominator, Does.Not.Contain("An error occurred invoking"),
                "the SDK generic text hides the reason; validation errors are re-thrown as McpException");
            Assert.That(zeroDenominator, Does.Contain("targetRegionMb"),
                "the message must name the offending argument (ONCO-TMB-001: TMB = mutations / Mb)");
            Assert.That(negativeCount, Does.Contain("mutationCount"),
                "a negative mutation count is out of range (ONCO-TMB-001)");
        });
    }

    // M8 - an unknown enumeration string is rejected and the message lists the allowed names, so the model
    // can self-correct (MCP spec: "Tool Execution Errors contain actionable feedback that language models
    // can use to self-correct and retry with adjusted parameters"). MhcClass has exactly two members
    // (ONCO-MHC-001: NetMHCpan class I / class II length and threshold tables).
    [Test]
    public async Task UnknownEnumString_IsRejectedAndListsTheAllowedNames()
    {
        var error = await CallForErrorAsync("classify_mhc_binding",
            new { peptideLength = 9, ic50Nm = 10.0, mhcClass = "ClassIII" });

        Assert.Multiple(() =>
        {
            Assert.That(error, Does.Contain("ClassI"), "the allowed enum names must be listed (INV-8)");
            Assert.That(error, Does.Contain("ClassII"), "the allowed enum names must be listed (INV-8)");
        });
    }

    // M9 / INV-7 - JSON has no NaN or Infinity: a statistic the backing unit leaves undefined reaches the
    // model as an explicit null. A GIV score with read-1 support and no read-2 support is +infinity in the
    // backing unit ("+∞ when only r2Count is 0" - ONCO-ARTIFACT-001, GIV is an R1/R2 ratio, Chen et al.
    // 2017), which has no JSON number, so the tool reports null.
    //
    // NOTE: three values that look like candidates are NOT undefined, because their backing units define or
    // reject them: a zero-coverage VAF is "treated as 0 (no coverage)" (tests/TestSpecs/ONCO-VAF-001.md
    // section 1.3), a zero-norm cosine similarity is 0.0 by convention (tests/TestSpecs/ONCO-SIG-002.md S2),
    // and a zero-variance expression cohort is rejected as invalid input rather than reported as NA
    // (tests/TestSpecs/ONCO-EXPR-001.md section 1.3). Each is asserted in its own fixture.
    [Test]
    public async Task UndefinedStatistics_AreExplicitNulls()
    {
        var giv = await CallAsync("giv_score", new { r1Count = 50, r2Count = 0 });

        Assert.That(giv.GetProperty("score").ValueKind, Is.EqualTo(JsonValueKind.Null),
            "50 read-1 observations against no read-2 observation have no finite ratio "
            + "(ONCO-ARTIFACT-001); JSON has no Infinity");
    }
}
