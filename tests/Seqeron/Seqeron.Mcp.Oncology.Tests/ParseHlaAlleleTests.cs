// MCP-ONCO-001 - MCP tool `parse_hla_allele` (delegates to OncologyAnalyzer.ParseHlaAllele(string); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S158 / D158 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-HLA-001 - docs/Evidence/ONCO-HLA-001-Evidence.md, tests/TestSpecs/ONCO-HLA-001.md
// Source: Marsh et al. (2010), Nomenclature for factors of the HLA system, Tissue Antigens 75(4):291-455 and the IPD-IMGT/HLA nomenclature pages - an allele name is HLA-<gene>*<field>:<field>[:<field>[:<field>]] with an optional expression suffix (N null, L low, S secreted, C cytoplasm, A aberrant, Q questionable), and at least two fields; https://hla.alleles.org/nomenclature/naming.html
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class ParseHlaAlleleTests
{
    #region parse_hla_allele

    // S158 - schema: the allele name is required; a name without the HLA- prefix or with fewer than two
    // fields is not a valid IPD-IMGT/HLA allele name (ONCO-HLA-001 M5/M6).
    [Test]
    public void ParseHlaAllele_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ParseHlaAllele("HLA-A*02:01"));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => OncologyTools.ParseHlaAllele(""));

            // U5 correction (B34): the HLA- prefix MAY be left out for the genes of the IPD-IMGT/HLA
            // database, whose release files write A*02:01, and the parsed name carries it - ONCO-HLA-001
            // TestSpec M5 ("Prefix left out ... equals the prefixed name; Name has HLA-", sourced to
            // IPD-IMGT/HLA 3.66.0 Allelelist.txt) and the XML contract of OncologyAnalyzer.ParseHlaAllele
            // (hla.alleles.org "Naming Alleles"; Marsh et al. 2010, Tissue Antigens 75(4):291-455). The
            // replaced assertion demanded a FormatException for exactly that documented form.
            Assert.That(OncologyTools.ParseHlaAllele("A*02:01").Name, Is.EqualTo("HLA-A*02:01"),
                "ONCO-HLA-001 M5: an unprefixed database-gene name equals the prefixed name (Marsh et al. 2010)");
            Assert.Throws<FormatException>(() => OncologyTools.ParseHlaAllele("HLA-A*02"),
                "ONCO-HLA-001 M6: an allele name has at least two fields");
        });
    }

    // D158 - ONCO-HLA-001 M1/M4: HLA-A*02:01 parses to gene A with fields 02 and 01 and no expression suffix;
    // HLA-A*24:02:01:02L parses to fields 24/02/01/02 with the low-expression suffix L.
    [Test]
    public void ParseHlaAllele_Binding_InvokesSuccessfully()
    {
        var twoField = OncologyTools.ParseHlaAllele("HLA-A*02:01");
        var suffixed = OncologyTools.ParseHlaAllele("HLA-A*24:02:01:02L");

        Assert.Multiple(() =>
        {
            Assert.That(twoField.Gene, Is.EqualTo("A"), "ONCO-HLA-001 M1: the gene of HLA-A*02:01");
            Assert.That(twoField.Fields, Is.EqualTo(new[] { "02", "01" }),
                "ONCO-HLA-001 M1: two fields (Marsh et al. 2010)");
            Assert.That(twoField.Suffix, Is.EqualTo("None"), "ONCO-HLA-001 M1: no expression suffix");
            Assert.That(suffixed.Fields, Is.EqualTo(new[] { "24", "02", "01", "02" }),
                "ONCO-HLA-001 M4: four fields");
            Assert.That(suffixed.Suffix, Is.EqualTo("Low"),
                "ONCO-HLA-001 M4: the L suffix means low cell-surface expression (IPD-IMGT/HLA)");
        });
    }

    #endregion
}
