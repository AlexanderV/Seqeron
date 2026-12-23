// MCP-ONCO-001 - per-tool Schema contract of the Seqeron.Mcp.Oncology server, one NUnit test case per
// tool (187 cases), driven by the documented tool-name set of ToolRegistrationContractTests.
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (D-1, D-3, D-5, D-6, D-7; ASM-3, ASM-7)
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md M2, M3, M14, M17 (schema half), S-1, C-2
// Source: Model Context Protocol specification 2025-11-25 - "Tools" (servers MUST validate all tool
//   inputs) https://modelcontextprotocol.io/specification/2025-11-25/server/tools
// Source: MCP specification 2025-11-25 - schema reference, ToolAnnotations: readOnlyHint "If true, the
//   tool does not modify its environment. Default: false"; openWorldHint "If true, this tool may interact
//   with an 'open world' of external entities ... Default: true"
//   https://modelcontextprotocol.io/specification/2025-11-25/schema
// Source: ModelContextProtocol 1.0.0 ModelContextProtocol.Core.xml - McpServerToolAttribute members
//   Name, Title, ReadOnly, Destructive, Idempotent, OpenWorld, UseStructuredContent (local NuGet cache).
// Source: docs/mcp/MCP_STATUS.md - gold-standard tool definition.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using System.ComponentModel;
using System.Reflection;
using ModelContextProtocol.Server;
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

// NUnit.Framework also defines a DescriptionAttribute, so the bare name is ambiguous in this file.
using DescriptionAttribute = System.ComponentModel.DescriptionAttribute;

namespace Seqeron.Mcp.Oncology.Tests;

/// <summary>
/// The schema half of the per-tool MUST row M17: every one of the 187 documented tools exists on
/// <see cref="OncologyTools"/>, is annotated as the gold standard requires, carries the research-grade
/// statement, declares every parameter with a description, exposes no limitation-policy switch to the
/// model, and - where the library default is the wall clock - requires an explicit integer seed.
/// The delegation half (M18) is in the per-tool <c>&lt;Tool&gt;Tests.cs</c> fixtures.
/// </summary>
[TestFixture]
public sealed class ToolSurfaceContractTests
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

    // Evidence D-5 / ASM-7: library parameters whose default is the wall clock
    // (AscatMaleXGenotyping.DefaultSeed(), seed: null of SegmentAlleleSpecificAspcfSamples) become a
    // REQUIRED integer seed of the tool, so that a tool result is a pure function of its arguments.
    private static readonly string[] SeedRequiredTools =
    {
        "segment_allele_specific_aspcf",
        "segment_allele_specific_aspcf_samples",
        "fit_subclonal_copy_number_bootstrap",
        "call_battenberg_subclones",
        "fit_binomial_mixture",
    };

    private static string[] ToolNames => ToolRegistrationContractTests.DocumentedToolNames;

    private static MethodInfo Method(string toolName)
    {
        var method = typeof(OncologyTools)
            .GetMethods(BindingFlags.Public | BindingFlags.Static)
            .FirstOrDefault(m => m.GetCustomAttribute<McpServerToolAttribute>()?.Name == toolName);
        Assert.That(method, Is.Not.Null, $"no [McpServerTool(Name = \"{toolName}\")] method on OncologyTools");
        return method!;
    }

    // M2 - gold standard per tool: explicit Name, non-empty Title, ReadOnly = true (MCP ToolAnnotations
    // readOnlyHint defaults to false, so it must be stated; every oncology tool is a pure computation).
    [TestCaseSource(nameof(ToolNames))]
    public void Tool_Schema_IsGoldStandardAnnotated(string toolName)
    {
        var attribute = Method(toolName).GetCustomAttribute<McpServerToolAttribute>()!;

        Assert.Multiple(() =>
        {
            Assert.That(attribute.Name, Is.EqualTo(toolName),
                "MCP spec 2025-11-25 'Tools': tool names are unique within a server and case-sensitive");
            Assert.That(attribute.Title, Is.Not.Null.And.Not.Empty,
                $"{toolName}: MCP_STATUS.md gold standard requires an explicit Title");
            Assert.That(attribute.ReadOnly, Is.True,
                $"{toolName}: readOnlyHint defaults to false (MCP schema reference); every oncology tool is read-only");
            // ASM-3 (Evidence): openWorldHint defaults to true in the specification; these tools are pure
            // computations over supplied data, so the server states the closed world explicitly.
            Assert.That(attribute.OpenWorld, Is.False,
                $"{toolName}: openWorldHint must be false - the tool touches no external entity (ASM-3)");
        });
    }

    // M3 - every description carries the research-grade statement (campaign rule 4: every README, doc and
    // XML summary of a unit states "research-grade, alpha, not for clinical or diagnostic use").
    [TestCaseSource(nameof(ToolNames))]
    public void Tool_Schema_DescriptionCarriesTheResearchGradeStatement(string toolName)
    {
        var description = Method(toolName).GetCustomAttribute<DescriptionAttribute>()?.Description;

        Assert.That(description, Is.Not.Null.And.Not.Empty, $"{toolName} must have a [Description]");
        Assert.Multiple(() =>
        {
            Assert.That(description, Does.Contain("research-grade"),
                $"{toolName}: the description must state the research-grade status");
            Assert.That(description, Does.Contain("not for clinical or diagnostic use"),
                $"{toolName}: the description must state that the result is not for clinical or diagnostic use");
        });
    }

    // M17 (schema) - the model can only call a tool it understands: every parameter is documented, and the
    // MCP spec's requirement that servers validate all tool inputs is met per parameter in the
    // <Tool>Tests fixtures. Enumerations are strings (Evidence D-3), never the CLR enum type.
    [TestCaseSource(nameof(ToolNames))]
    public void Tool_Schema_EveryParameterIsDocumentedAndEnumsAreStrings(string toolName)
    {
        var parameters = Method(toolName).GetParameters();

        Assert.Multiple(() =>
        {
            foreach (var parameter in parameters)
            {
                Assert.That(parameter.GetCustomAttribute<DescriptionAttribute>()?.Description,
                    Is.Not.Null.And.Not.Empty,
                    $"{toolName}.{parameter.Name} must carry a [Description] so the model sees the input schema");
                var type = Nullable.GetUnderlyingType(parameter.ParameterType) ?? parameter.ParameterType;
                Assert.That(type.IsEnum, Is.False,
                    $"{toolName}.{parameter.Name}: every enumeration is a case-insensitive string (Evidence D-3)");
            }
        });
    }

    // D-6 (Evidence) - a workspace handle is a string parameter whose name ends in "Handle"
    // (MCP-WORKSPACE-001); it is never a file path or a byte payload. The handle form is additive to an
    // inline form and therefore optional, with the ONE exception D-6 itself names: "Required handle:
    // mhcflurry_predict_ic50 takes weightPackHandle (the MHCflurry weight pack is a multi-MB binary;
    // LoadWeightPack(Stream) is fed from the handle)" - that tool has no inline form at all, so its handle
    // is required (Evidence D-6 and Evidence line "4 handle-dependent in their file-based variant";
    // TestSpec section 5.5 row mhcflurry_predict_ic50 "the tool takes a REQUIRED weightPackHandle").
    private static readonly (string Tool, string Parameter) RequiredHandle =
        ("mhcflurry_predict_ic50", "weightPackHandle");

    [TestCaseSource(nameof(ToolNames))]
    public void Tool_Schema_HandleParametersAreOptionalStrings(string toolName)
    {
        Assert.Multiple(() =>
        {
            foreach (var parameter in Method(toolName).GetParameters()
                         .Where(p => p.Name!.EndsWith("Handle", StringComparison.Ordinal)))
            {
                Assert.That(parameter.ParameterType, Is.EqualTo(typeof(string)),
                    $"{toolName}.{parameter.Name}: a workspace handle is a string (Evidence D-6)");
                bool requiredByEvidence = (toolName, parameter.Name) == RequiredHandle;
                Assert.That(parameter.IsOptional, Is.EqualTo(!requiredByEvidence),
                    requiredByEvidence
                        ? $"{toolName}.{parameter.Name}: Evidence D-6 declares this handle REQUIRED - the "
                          + "weight pack is a multi-MB binary with no inline form"
                        : $"{toolName}.{parameter.Name}: the handle form is additive to the inline form (Evidence D-6)");
            }
        });
    }

    // M14 / INV-9 - the model must not be able to relax the limitation policy: no guarded tool (and in
    // fact no tool at all) exposes a mode / policy / limitation parameter. The operator sets
    // SEQERON_LIMITATION_MODE at server launch (ASM-1).
    [TestCaseSource(nameof(ToolNames))]
    public void Tool_Schema_ExposesNoLimitationPolicySwitch(string toolName)
    {
        var offending = Method(toolName).GetParameters()
            .Select(p => p.Name!)
            .Where(n => n.Contains("policy", StringComparison.OrdinalIgnoreCase)
                        || n.Contains("limitation", StringComparison.OrdinalIgnoreCase)
                        || n.Equals("mode", StringComparison.OrdinalIgnoreCase))
            .ToArray();

        Assert.That(offending, Is.Empty,
            $"{toolName}: INV-9 - no tool parameter may change LimitationPolicy (Evidence ASM-1)");
    }

    // S-1 / ASM-7 - the five tools whose library default is the wall clock take a REQUIRED int seed.
    [TestCaseSource(nameof(SeedRequiredTools))]
    public void SeedTool_Schema_RequiresAnExplicitIntegerSeed(string toolName)
    {
        var seed = Method(toolName).GetParameters().FirstOrDefault(p => p.Name == "seed");

        Assert.That(seed, Is.Not.Null, $"{toolName} must take a seed (library default is the wall clock, Evidence D-5)");
        Assert.Multiple(() =>
        {
            Assert.That(seed!.ParameterType, Is.EqualTo(typeof(int)), $"{toolName}.seed must be an integer");
            Assert.That(seed.IsOptional, Is.False,
                $"{toolName}.seed must be required so two identical calls give identical results (INV-6)");
        });
    }

    // INV-5 (schema side) - the guarded tools exist and are read-only like every other tool; their
    // runtime behaviour under Strict is pinned by LimitationErrorTests (M10-M12).
    [TestCaseSource(nameof(GuardedTools))]
    public void GuardedTool_Schema_IsRegistered(string toolName)
    {
        Assert.That(Method(toolName).GetCustomAttribute<McpServerToolAttribute>()!.ReadOnly, Is.True,
            $"{toolName} is a guarded but still read-only computation (Evidence S6)");
    }
}
