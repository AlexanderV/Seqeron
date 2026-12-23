// MCP-ONCO-001 - MCP tool `parse_hla_allele_group` (delegates to OncologyAnalyzer.ParseHlaAlleleGroup(string); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S159 / D159 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-HLA-001 - docs/Evidence/ONCO-HLA-001-Evidence.md, tests/TestSpecs/ONCO-HLA-001.md M19
// Source: WHO Nomenclature Committee for Factors of the HLA System, "P Groups" and "G Groups"
//   (hla.alleles.org): a P group name is a two-field allele name followed by the letter P and a G group name a
//   three-field allele name followed by the letter G; https://hla.alleles.org/pages/nomenclature/naming_alleles/
// Source: Marsh SGE et al. (2010), Tissue Antigens 75(4):291-455 - the allele name grammar
//   HLA-<Gene>*F1:F2[:F3[:F4]]; https://doi.org/10.1111/j.1399-0039.2010.01466.x
// The group names below are taken from the IPD-IMGT/HLA hla_nom_p.txt / hla_nom_g.txt release 3.66.0
// (ONCO-HLA-001 M19), not from a run of this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class ParseHlaAlleleGroupTests
{
    #region parse_hla_allele_group

    // S159 - schema: the group name is required and must not be blank; a malformed name is a documented
    // FormatException, which the MCP layer surfaces as an argument error (INV-4).
    [Test]
    public void ParseHlaAlleleGroup_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ParseHlaAlleleGroup("HLA-A*01:01P"));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.ParseHlaAlleleGroup(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.ParseHlaAlleleGroup(" "));
        });
    }

    // D159 - ONCO-HLA-001 M19: HLA-A*01:01P is a two-field P group of gene A and HLA-A*01:01:01G a
    // three-field G group of the same gene; the parsed name round-trips unchanged (hla.alleles.org
    // "P Groups" / "G Groups", names from hla_nom_p.txt / hla_nom_g.txt 3.66.0).
    [TestCase("HLA-A*01:01P", "P", 2, TestName = "ParseHlaAlleleGroup_Binding_PGroupHasTwoFields")]
    [TestCase("HLA-A*01:01:01G", "G", 3, TestName = "ParseHlaAlleleGroup_Binding_GGroupHasThreeFields")]
    public void ParseHlaAlleleGroup_Binding_InvokesSuccessfully(string name, string kind, int fieldCount)
    {
        var group = OncologyTools.ParseHlaAlleleGroup(name);

        Assert.Multiple(() =>
        {
            Assert.That(group.Kind, Is.EqualTo(kind),
                $"ONCO-HLA-001 M19: {name} is a {kind} group (WHO Nomenclature Committee, hla.alleles.org)");
            Assert.That(group.Gene, Is.EqualTo("A"),
                "ONCO-HLA-001 M19: the gene is the part before '*' (Marsh et al. 2010)");
            Assert.That(group.Fields, Has.Count.EqualTo(fieldCount),
                $"ONCO-HLA-001 M19: a {kind} group name carries {fieldCount} colon-separated fields");
            Assert.That(group.Name, Is.EqualTo(name),
                "ONCO-HLA-001 M19: the group name round-trips unchanged");
        });
    }

    // D159 / ONCO-HLA-001 M19 corner cases: the field count of each suffix is fixed (P follows two fields, G
    // three), the suffix letter is upper case, a name without a suffix is not a group name, an expression
    // suffix (N) is not a group suffix, and the HLA- prefix is required.
    [TestCase("HLA-A*01:01:01P", TestName = "ParseHlaAlleleGroup_Binding_Rejects_PGroupWithThreeFields")]
    [TestCase("HLA-A*01:01G", TestName = "ParseHlaAlleleGroup_Binding_Rejects_GGroupWithTwoFields")]
    [TestCase("HLA-A*01:01:01:01G", TestName = "ParseHlaAlleleGroup_Binding_Rejects_GGroupWithFourFields")]
    [TestCase("HLA-A*01:01:01g", TestName = "ParseHlaAlleleGroup_Binding_Rejects_LowerCaseSuffix")]
    [TestCase("HLA-A*01:01", TestName = "ParseHlaAlleleGroup_Binding_Rejects_PlainAlleleName")]
    [TestCase("HLA-A*01:01N", TestName = "ParseHlaAlleleGroup_Binding_Rejects_ExpressionSuffix")]
    public void ParseHlaAlleleGroup_Binding_MalformedNamesAreRejected(string name)
    {
        Assert.Throws<ArgumentException>(() => OncologyTools.ParseHlaAlleleGroup(name),
            $"ONCO-HLA-001 M19: '{name}' is not a valid P or G group name (WHO Nomenclature Committee; " +
            "the library's FormatException is normalized to an argument error at the tool, INV-4)");
    }

    // U5 correction (B34): "A*01:01P" was listed above as malformed, but the prefix rules of a group code
    // are those of an allele name, so a group code of a database gene may be written without the HLA-
    // prefix and denotes the prefixed code - ONCO-HLA-001 TestSpec M19b ("Group codes without prefix:
    // A*01:01P, DRB1*01:01P, A*01:01:01G, DPB1*01:01:01G -> equals the prefixed code", sourced to
    // hla_nom_p.txt / hla_nom_g.txt 3.66.0) and the XML contract of OncologyAnalyzer.ParseHlaAlleleGroup.
    [TestCase("A*01:01P", "HLA-A*01:01P", TestName = "ParseHlaAlleleGroup_Binding_PGroupWithoutPrefix")]
    [TestCase("A*01:01:01G", "HLA-A*01:01:01G", TestName = "ParseHlaAlleleGroup_Binding_GGroupWithoutPrefix")]
    public void ParseHlaAlleleGroup_Binding_UnprefixedGroupCodesEqualThePrefixedCode(string name, string expected)
    {
        Assert.That(OncologyTools.ParseHlaAlleleGroup(name).Name, Is.EqualTo(expected),
            $"ONCO-HLA-001 M19b: '{name}' is the group code '{expected}' (hla_nom_p.txt / hla_nom_g.txt 3.66.0)");
    }

    #endregion
}
