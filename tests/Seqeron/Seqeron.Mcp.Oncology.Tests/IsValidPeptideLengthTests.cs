// MCP-ONCO-001 - MCP tool `is_valid_peptide_length` (delegates to OncologyAnalyzer.IsValidPeptideLength(int, MhcClass); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S144 / D144a (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-MHC-001 - docs/Evidence/ONCO-MHC-001-Evidence.md, tests/TestSpecs/ONCO-MHC-001.md M14-M19, S5
// Source: Reynisson B et al. (2020), Nucleic Acids Res 48(W1):W449-W454 (NetMHCpan-4.1) - the class I
//   peptide-length window is 8-14 residues; https://doi.org/10.1093/nar/gkaa379
// Source: the IEDB MHC class II tool description - peptide lengths of 13-25 residues;
//   https://help.iedb.org/
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class IsValidPeptideLengthTests
{
    #region is_valid_peptide_length

    // S144 - schema: the MHC class must be one of the documented enum names; a non-positive length is simply
    // not a valid peptide length rather than an error.
    [Test]
    public void IsValidPeptideLength_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.IsValidPeptideLength(9, "ClassI"));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => OncologyTools.IsValidPeptideLength(9, "ClassIII"));
            Assert.Throws<ArgumentNullException>(() => OncologyTools.IsValidPeptideLength(9, null!));
            Assert.That(OncologyTools.IsValidPeptideLength(0, "ClassI").IsValidPeptideLength, Is.False,
                "ONCO-MHC-001 S5: a non-positive length is never a valid peptide length");
            Assert.That(OncologyTools.IsValidPeptideLength(-1, "ClassII").IsValidPeptideLength, Is.False,
                "ONCO-MHC-001 S5: a non-positive length is never a valid peptide length");
        });
    }

    // D144a - ONCO-MHC-001 M14-M19: the class I window is 8-14 inclusive (NetMHCpan-4.1) and the class II
    // window 13-25 inclusive (IEDB class II tool description).
    [TestCase(8, "ClassI", true, TestName = "IsValidPeptideLength_Binding_NetMhcPan_ClassIMinimum")]
    [TestCase(9, "ClassI", true, TestName = "IsValidPeptideLength_Binding_NetMhcPan_ClassINineMer")]
    [TestCase(11, "ClassI", true, TestName = "IsValidPeptideLength_Binding_NetMhcPan_ClassIElevenMer")]
    [TestCase(14, "ClassI", true, TestName = "IsValidPeptideLength_Binding_NetMhcPan_ClassIMaximum")]
    [TestCase(7, "ClassI", false, TestName = "IsValidPeptideLength_Binding_NetMhcPan_ClassIBelowWindow")]
    [TestCase(15, "ClassI", false, TestName = "IsValidPeptideLength_Binding_NetMhcPan_ClassIAboveWindow")]
    [TestCase(13, "ClassII", true, TestName = "IsValidPeptideLength_Binding_Iedb_ClassIIMinimum")]
    [TestCase(15, "ClassII", true, TestName = "IsValidPeptideLength_Binding_Iedb_ClassIIFifteenMer")]
    [TestCase(25, "ClassII", true, TestName = "IsValidPeptideLength_Binding_Iedb_ClassIIMaximum")]
    [TestCase(12, "ClassII", false, TestName = "IsValidPeptideLength_Binding_Iedb_ClassIIBelowWindow")]
    [TestCase(26, "ClassII", false, TestName = "IsValidPeptideLength_Binding_Iedb_ClassIIAboveWindow")]
    public void IsValidPeptideLength_Binding_InvokesSuccessfully(int length, string mhcClass, bool expected)
    {
        Assert.That(OncologyTools.IsValidPeptideLength(length, mhcClass).IsValidPeptideLength, Is.EqualTo(expected),
            $"ONCO-MHC-001: a {length}-mer under MHC {mhcClass} (class I window 8-14, NetMHCpan-4.1; " +
            "class II window 13-25, IEDB class II tool description)");
    }

    #endregion
}
