// MCP-ONCO-001 - MCP tool `mhcflurry_predict_ic50` (delegates to MhcflurryAffinityPredictor.LoadWeightPack + PredictIc50 / PredictIc50WithPseudosequence / PredictAndClassify; no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (inventory rows 11-15, dataset D-6, limitation row L-5)
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S153 / D153, section 5.5, case C-4
// Backing unit: ONCO-MHC-001 - docs/Evidence/ONCO-MHC-001-Evidence.md, tests/TestSpecs/ONCO-MHC-001.md
// Source: O'Donnell TJ et al. (2020), Cell Systems 11(1):42-48 (MHCflurry 2.0) - the network output x is
//   turned into an affinity by IC50 = 50000^(1 - x); https://doi.org/10.1016/j.cels.2020.06.010
//
// CONTRACT-ONLY FIXTURE. This tool needs the MHCflurry weight pack, a multi-megabyte binary that the library
// reads with LoadWeightPack(Stream). In the MCP layer the pack arrives as the REQUIRED `weightPackHandle`
// parameter of MCP-WORKSPACE-001, which is being specified in parallel and is not on the branch yet
// (MCP-ONCO-001 Evidence dataset D-6, TestSpec case C-4, both marked WAITING ON MCP-WORKSPACE-001). No
// stand-in path is built, so no numeric delegation value can be exercised here: the ONCO-MHC-001 oracle
// IC50 = 50000^(1 - x) is pinned by the library test MhcflurryAffinityPredictor_PredictIc50_Tests.cs, and
// the MCP row D153 stays open until the handle helper exists (recorded in the Evidence assumption register).
// Until then this fixture pins the argument contract only: never an expected value read off this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using System.ComponentModel;
using System.Reflection;
using ModelContextProtocol.Server;
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

// NUnit.Framework also defines a DescriptionAttribute, so the bare name is ambiguous in this file
// (the same alias the Contracts fixtures use).
using DescriptionAttribute = System.ComponentModel.DescriptionAttribute;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class MhcflurryPredictIc50Tests
{
    // A peptide of a valid class I length and a well-formed allele name, used only to reach the handle check.
    private const string Peptide = "SLYNTVATL";
    private const string Allele = "HLA-A*02:01";

    #region mhcflurry_predict_ic50 (contract only - WAITING ON MCP-WORKSPACE-001)

    // S153 - schema: the weight-pack handle and the peptide are required, the allele and the pseudosequence
    // are mutually exclusive (exactly one must be given), and the peptide must be an amino-acid string of a
    // supported length.
    [Test]
    public void MhcflurryPredictIc50_Schema_ValidatesCorrectly()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.MhcflurryPredictIc50(null!, Peptide, allele: Allele));
            Assert.Throws<ArgumentNullException>(() => OncologyTools.MhcflurryPredictIc50("wp", null!, allele: Allele));
            Assert.Throws<ArgumentException>(() => OncologyTools.MhcflurryPredictIc50("  ", Peptide, allele: Allele),
                "a blank workspace handle names no weight pack");
            Assert.Throws<ArgumentException>(() => OncologyTools.MhcflurryPredictIc50("wp", Peptide),
                "MCP-ONCO-001 Evidence row 13: allele XOR pseudosequence - one of them is required");
            Assert.Throws<ArgumentException>(() => OncologyTools.MhcflurryPredictIc50(
                "wp", Peptide, allele: Allele, pseudosequence: "YFAMYQENMAHTDANTLYIIYRDYTWVARVYRGY"),
                "MCP-ONCO-001 Evidence row 13: allele and pseudosequence are mutually exclusive");
            Assert.Throws<ArgumentException>(() => OncologyTools.MhcflurryPredictIc50("wp", "SLYNTVATLZ", allele: Allele),
                "Z is not an amino acid");
            Assert.Throws<ArgumentException>(() => OncologyTools.MhcflurryPredictIc50("wp", "SLYNTVA", allele: Allele),
                "ONCO-MHC-001: a 7-mer is outside the supported class I peptide window");
        });
    }

    // D153 - contract only: a handle that names no weight pack in the caller's workspace is an argument error
    // at the tool (INV-4), never a silent prediction. The numeric delegation row stays open until
    // MCP-WORKSPACE-001 provides the handle helper (TestSpec case C-4).
    [Test]
    public void MhcflurryPredictIc50_Binding_UnknownHandleIsAnArgumentError()
    {
        // U5 (B34): Assert.Catch, as in the 216 other argument-contract assertions of this project, because
        // the workspace layer reports a handle that names no file, or one outside the root, as its own
        // MCP-WORKSPACE-001 WorkspaceException, which DERIVES from ArgumentException (see
        // src/Seqeron/Mcp/Seqeron.Mcp.Workspace/WorkspaceException.cs) - so it is an argument error for
        // INV-4 and for the server's error filter, while Assert.Throws would demand the exact base type.
        Assert.Catch<ArgumentException>(
            () => OncologyTools.MhcflurryPredictIc50("not-a-handle", Peptide, allele: Allele),
            "MCP-ONCO-001 D-6 / INV-4: an invalid or out-of-root weight-pack handle must be reported as an " +
            "argument error, not answered with a prediction");
    }

    // ASM-5 / limitation row L-5: this tool is an affinity predictor only - MHCflurry's presentation and
    // antigen-processing models are not implemented in the library - so its description must say so. It is
    // not a guarded call, so it raises no structured limitation error.
    [Test]
    public void MhcflurryPredictIc50_Schema_DescriptionStatesAffinityOnlyScope()
    {
        string? description = typeof(OncologyTools)
            .GetMethods(BindingFlags.Public | BindingFlags.Static)
            .Single(m => m.GetCustomAttribute<McpServerToolAttribute>()?.Name == "mhcflurry_predict_ic50")
            .GetCustomAttribute<DescriptionAttribute>()?.Description;

        Assert.Multiple(() =>
        {
            Assert.That(description, Does.Contain("affinity"),
                "MCP-ONCO-001 ASM-5: the description states the affinity-only scope");
            Assert.That(description, Does.Contain("presentation"),
                "MCP-ONCO-001 ASM-5 / L-5: the description says the presentation model is not implemented");
            Assert.That(description, Does.Contain("research-grade"),
                "MCP-ONCO-001: every tool description carries the research-grade notice");
        });
    }

    #endregion
}
