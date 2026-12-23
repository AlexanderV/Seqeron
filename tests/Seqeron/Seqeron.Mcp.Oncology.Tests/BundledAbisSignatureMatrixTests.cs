// MCP-ONCO-001 - MCP tool `bundled_abis_signature_matrix` (delegates to ImmuneAnalyzer.LoadBundledAbisSignatureMatrix(); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (inventory row 6; scope notice ASM-5 "ABIS signature, not CIBERSORT-LM22")
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S022 / D022 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-IMMUNE-001 - docs/Evidence/ONCO-IMMUNE-001-Evidence.md, tests/TestSpecs/ONCO-IMMUNE-001.md ABIS-B1, ABIS-B2
// Source: Monaco G et al. (2019), Cell Reports 26(6):1627-1640.e7 (ABIS), Table S5 sheet "ABIS-Seq"
//   (PMC6367568 supplementary mmc6.xlsx, CC BY 4.0) - 1296 signature genes x 17 immune cell types;
//   https://doi.org/10.1016/j.celrep.2019.01.041
// The dimensions, cell-type names and the four reference values below are copied from that supplementary
// matrix (ONCO-IMMUNE-001 ABIS-B1 / ABIS-B2), not read off this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using System.ComponentModel;
using System.Reflection;
using ModelContextProtocol.Server;
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class BundledAbisSignatureMatrixTests
{
    // The 17 ABIS-Seq cell types of Monaco et al. (2019) Table S5.
    private static readonly string[] AbisCellTypes =
    [
        "Monocytes C", "NK", "T CD8 Memory", "T CD4 Naive", "T CD8 Naive", "B Naive",
        "T CD4 Memory", "MAIT", "T gd Vd2", "Neutrophils LD", "T gd non-Vd2", "Basophils LD",
        "Monocytes NC+I", "B Memory", "mDCs", "pDCs", "Plasmablasts",
    ];

    #region bundled_abis_signature_matrix

    // S022 - schema: the tool takes no argument (the matrix is bundled with the library) and its description
    // carries the ABIS scope notice of ASM-5, so the model is never told this is CIBERSORT's LM22.
    [Test]
    public void BundledAbisSignatureMatrix_Schema_ValidatesCorrectly()
    {
        var method = typeof(OncologyTools)
            .GetMethods(BindingFlags.Public | BindingFlags.Static)
            .Single(m => m.GetCustomAttribute<McpServerToolAttribute>()?.Name == "bundled_abis_signature_matrix");

        Assert.Multiple(() =>
        {
            Assert.That(method.GetParameters(), Is.Empty,
                "MCP-ONCO-001: the ABIS matrix is bundled, so the tool takes no argument");
            // Qualified: NUnit.Framework also defines a DescriptionAttribute, so the bare name is ambiguous.
            Assert.That(
                method.GetCustomAttribute<System.ComponentModel.DescriptionAttribute>()?.Description,
                Does.Contain("ABIS"),
                "MCP-ONCO-001 ASM-5: the description names the ABIS signature, not CIBERSORT-LM22");
        });
    }

    // D022 - ONCO-IMMUNE-001 ABIS-B1 (Monaco et al. 2019, Table S5 sheet "ABIS-Seq"): the bundled matrix has
    // the published dimensions - 17 immune cell types with those exact names, over 1296 signature genes.
    [Test]
    public void BundledAbisSignatureMatrix_Binding_InvokesSuccessfully()
    {
        var matrix = OncologyTools.BundledAbisSignatureMatrix().Matrix;
        var genes = matrix.Values.SelectMany(cellType => cellType.Keys).Distinct().ToList();

        Assert.Multiple(() =>
        {
            Assert.That(matrix, Has.Count.EqualTo(17),
                "ONCO-IMMUNE-001 ABIS-B1: ABIS-Seq has 17 immune cell types (Monaco et al. 2019, Table S5)");
            Assert.That(genes, Has.Count.EqualTo(1296),
                "ONCO-IMMUNE-001 ABIS-B1: ABIS-Seq has 1296 signature genes (Monaco et al. 2019, Table S5)");
            Assert.That(matrix.Keys, Is.EquivalentTo(AbisCellTypes),
                "ONCO-IMMUNE-001 ABIS-B1: the cell-type names must match Table S5 exactly");
        });
    }

    // D022 / ONCO-IMMUNE-001 ABIS-B2: four values copied verbatim from mmc6.xlsx sheet "ABIS-Seq" reach the
    // model unchanged - the lineage markers CD8A and MS4A1 are high in their own lineage, and S1PR3 separates
    // classical monocytes from myeloid dendritic cells.
    [Test]
    public void BundledAbisSignatureMatrix_Binding_PublishedReferenceValues()
    {
        var matrix = OncologyTools.BundledAbisSignatureMatrix().Matrix;

        Assert.Multiple(() =>
        {
            Assert.That(matrix["Monocytes C"]["S1PR3"], Is.EqualTo(45.720735005602499).Within(1e-9),
                "ONCO-IMMUNE-001 ABIS-B2: S1PR3 in Monocytes C (Monaco et al. 2019, Table S5)");
            Assert.That(matrix["T CD8 Memory"]["CD8A"], Is.EqualTo(1060.1507652944399).Within(1e-9),
                "ONCO-IMMUNE-001 ABIS-B2: CD8A in T CD8 Memory (Monaco et al. 2019, Table S5)");
            Assert.That(matrix["B Naive"]["MS4A1"], Is.EqualTo(3220.5650656491198).Within(1e-9),
                "ONCO-IMMUNE-001 ABIS-B2: MS4A1/CD20 in B Naive (Monaco et al. 2019, Table S5)");
            Assert.That(matrix["mDCs"]["S1PR3"], Is.EqualTo(3.9962058331855701).Within(1e-9),
                "ONCO-IMMUNE-001 ABIS-B2: S1PR3 in mDCs (Monaco et al. 2019, Table S5)");
        });
    }

    #endregion
}
