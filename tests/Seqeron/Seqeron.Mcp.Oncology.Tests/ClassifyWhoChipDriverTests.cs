// MCP-ONCO-001 - MCP tool `classify_who_chip_driver` (delegates to OncologyAnalyzer.ClassifyWhoChipDriver(string?, ChipMutation); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S052 / D052 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-CHIP-001 - docs/Evidence/ONCO-CHIP-001-Evidence.md, tests/TestSpecs/ONCO-CHIP-001.md W1 / W2
// Source: Khoury et al. (2022), Leukemia 36:1703-1719 and its Supplementary Table S1 (the WHO 5th-edition CH
//   driver-mutation criteria: per gene a residue range, a truncating / in-frame / exon restriction or an exact
//   substitution list); https://doi.org/10.1038/s41375-022-01613-1
// The per-gene criteria rows below are transcribed from that supplement (ONCO-CHIP-001 W1 / W2), not from a
// run of this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class ClassifyWhoChipDriverTests
{
    #region classify_who_chip_driver

    // S052 - schema: the mutation is required and its residue range must be ordered; the gene symbol is
    // optional (a variant without a gene cannot meet any criterion) and the mutation class must be one of
    // the documented enum names.
    [Test]
    public void ClassifyWhoChipDriver_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ClassifyWhoChipDriver("DNMT3A", Substitution("R882H")));
        Assert.DoesNotThrow(() => OncologyTools.ClassifyWhoChipDriver(null, new ChipMutationItem("Frameshift")));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.ClassifyWhoChipDriver("DNMT3A", null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.ClassifyWhoChipDriver(
                "SRSF2", new ChipMutationItem("InFrameDeletion", FirstResidue: 102, LastResidue: 95)),
                "an inverted residue range is invalid");
            Assert.Throws<ArgumentException>(() => OncologyTools.ClassifyWhoChipDriver(
                "DNMT3A", new ChipMutationItem("Nonsynonymous")),
                "the mutation class must be one of the documented names");
        });
    }

    // D052 - ONCO-CHIP-001 W1 (Khoury et al. 2022 Suppl. Table S1 residue ranges and substitution lists):
    //   DNMT3A R882H (in 634-912)        -> Driver
    //   DNMT3A A351V (in 292-350 only)   -> NotDriver
    //   TET2   I1873T (in 1843-2002)     -> Driver
    //   TET2   I1762V (outside both)     -> NotDriver (a known germline polymorphism)
    //   JAK2   V617F (listed)            -> Driver
    //   JAK2   V617L (not listed)        -> NotDriver
    //   ASXL1  G646W (truncating only)   -> NotDriver for a missense change
    //   EGFR   L858R (gene not in S1)    -> NotDriver
    [TestCase("DNMT3A", "R882H", "Driver", TestName = "ClassifyWhoChipDriver_Binding_Who_Dnmt3aR882H")]
    [TestCase("DNMT3A", "A351V", "NotDriver", TestName = "ClassifyWhoChipDriver_Binding_Who_Dnmt3aA351V")]
    [TestCase("TET2", "I1873T", "Driver", TestName = "ClassifyWhoChipDriver_Binding_Who_Tet2I1873T")]
    [TestCase("TET2", "I1762V", "NotDriver", TestName = "ClassifyWhoChipDriver_Binding_Who_Tet2I1762V")]
    [TestCase("JAK2", "V617F", "Driver", TestName = "ClassifyWhoChipDriver_Binding_Who_Jak2V617F")]
    [TestCase("JAK2", "V617L", "NotDriver", TestName = "ClassifyWhoChipDriver_Binding_Who_Jak2V617L")]
    [TestCase("ASXL1", "G646W", "NotDriver", TestName = "ClassifyWhoChipDriver_Binding_Who_Asxl1G646W")]
    [TestCase("EGFR", "L858R", "NotDriver", TestName = "ClassifyWhoChipDriver_Binding_Who_EgfrL858R")]
    public void ClassifyWhoChipDriver_Binding_InvokesSuccessfully(string gene, string change, string expected)
    {
        Assert.That(OncologyTools.ClassifyWhoChipDriver(gene, Substitution(change)).Status, Is.EqualTo(expected),
            $"ONCO-CHIP-001 W1: WHO CH driver criteria for {gene} {change} (Khoury et al. 2022 Suppl. Table S1)");
    }

    // D052 / ONCO-CHIP-001 W2: the non-substitution criteria - a truncating change in TET2 is a driver, a
    // nonsense change in SF3B1 is not (SF3B1 is substitution-restricted), an ASXL1 frameshift needs the exon
    // to decide (exon 12 driver, exon 4 not, no exon given leaves it Undetermined), and a gene the table
    // does not list is never a driver.
    [TestCase("TET2", "Frameshift", null, null, "Driver", TestName = "ClassifyWhoChipDriver_Binding_Who_Tet2Frameshift")]
    [TestCase("DNMT3A", "SpliceSite", null, null, "Driver", TestName = "ClassifyWhoChipDriver_Binding_Who_Dnmt3aSpliceSite")]
    [TestCase("SF3B1", "Nonsense", 700, null, "NotDriver", TestName = "ClassifyWhoChipDriver_Binding_Who_Sf3b1Nonsense")]
    [TestCase("ASXL1", "Frameshift", 646, 12, "Driver", TestName = "ClassifyWhoChipDriver_Binding_Who_Asxl1Exon12")]
    [TestCase("ASXL1", "Nonsense", 100, 4, "NotDriver", TestName = "ClassifyWhoChipDriver_Binding_Who_Asxl1Exon4")]
    [TestCase("ASXL1", "Frameshift", 646, null, "Undetermined", TestName = "ClassifyWhoChipDriver_Binding_Who_Asxl1NoExon")]
    [TestCase("ZBTB33", "Missense", 400, null, "Undetermined", TestName = "ClassifyWhoChipDriver_Binding_Who_UnlistedResidueRange")]
    public void ClassifyWhoChipDriver_Binding_NonSubstitutionCriteria(
        string gene, string mutationClass, int? firstResidue, int? exon, string expected)
    {
        var mutation = new ChipMutationItem(mutationClass, FirstResidue: firstResidue, Exon: exon);

        Assert.That(OncologyTools.ClassifyWhoChipDriver(gene, mutation).Status, Is.EqualTo(expected),
            $"ONCO-CHIP-001 W2: WHO CH driver criteria for a {mutationClass} in {gene} (Khoury et al. 2022 Suppl. Table S1)");
    }

    // D052 / ONCO-CHIP-001 W2: a variant without a gene symbol cannot meet any per-gene criterion.
    [Test]
    public void ClassifyWhoChipDriver_Binding_MissingGeneIsNotADriver()
    {
        Assert.That(OncologyTools.ClassifyWhoChipDriver(null, new ChipMutationItem("Frameshift")).Status,
            Is.EqualTo("NotDriver"),
            "ONCO-CHIP-001 W2: the WHO criteria are per gene, so a variant without a gene is not a driver");
    }

    // A missense substitution written as in the WHO supplement (reference residue, position, alternate
    // residue), e.g. "R882H".
    private static ChipMutationItem Substitution(string change) =>
        new(
            "Missense",
            FirstResidue: int.Parse(change[1..^1], System.Globalization.CultureInfo.InvariantCulture),
            ReferenceResidue: change[..1],
            AlternateResidues: change[^1..]);

    #endregion
}
