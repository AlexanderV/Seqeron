// MCP-ONCO-001 - MCP tool `mhcflurry_pseudosequence` (delegates to MhcflurryAffinityPredictor.GetPseudosequence(string); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S154 / D154 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-MHC-001 - docs/Evidence/ONCO-MHC-001-Evidence.md, tests/TestSpecs/ONCO-MHC-001.md
// Source: MHCflurry 2.0 bundled allele-sequence data (O'Donnell et al. 2020, Cell Systems 11(1):42-48) - the 37-residue pseudosequence of the MHC class I binding groove for each allele; https://doi.org/10.1016/j.cels.2020.06.010
// Source: Marsh et al. (2010), Nomenclature for factors of the HLA system, Tissue Antigens 75(4):291-455 and the IPD-IMGT/HLA nomenclature pages - an allele name is HLA-<gene>*<field>:<field>[:<field>[:<field>]] with an optional expression suffix (N null, L low, S secreted, C cytoplasm, A aberrant, Q questionable), and at least two fields; https://hla.alleles.org/nomenclature/naming.html
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class MhcflurryPseudosequenceTests
{
    #region mhcflurry_pseudosequence

    // S154 - schema: the allele name is required and must be a valid IPD-IMGT/HLA class I allele name.
    [Test]
    public void MhcflurryPseudosequence_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.MhcflurryPseudosequence("HLA-A*02:01"));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => OncologyTools.MhcflurryPseudosequence(""));
            Assert.Throws<FormatException>(() => OncologyTools.MhcflurryPseudosequence("A*02:01"),
                "the HLA- prefix is part of the allele name (Marsh et al. 2010)");
        });
    }

    // D154 - ONCO-MHC-001 MF3: the MHCflurry 2.0 bundled allele-sequence table gives HLA-A*02:01 the 37-residue
    // pseudosequence YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWYA and HLA-B*07:02 the pseudosequence
    // YYSEYRNIYAQTDESNLYGLSYDDYYTWAERAYEWYA.
    [TestCase("HLA-A*02:01", "YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWYA")]
    [TestCase("HLA-B*07:02", "YYSEYRNIYAQTDESNLYGLSYDDYYTWAERAYEWYA")]
    public void MhcflurryPseudosequence_Binding_InvokesSuccessfully(string allele, string expected)
    {
        var result = OncologyTools.MhcflurryPseudosequence(allele);

        Assert.Multiple(() =>
        {
            Assert.That(result.Pseudosequence, Is.EqualTo(expected),
                $"ONCO-MHC-001 MF3: MHCflurry 2.0 bundled pseudosequence of {allele}");
            Assert.That(result.Pseudosequence, Has.Length.EqualTo(37),
                "ONCO-MHC-001 MF3: the MHCflurry pseudosequence is 37 residues (O'Donnell et al. 2020)");
        });
    }

    #endregion
}
