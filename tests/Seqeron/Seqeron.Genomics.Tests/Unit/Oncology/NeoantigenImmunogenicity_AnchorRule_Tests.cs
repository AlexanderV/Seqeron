// ONCO-IMMUNOGEN-001 — anchor rule (Luksza 2017: non-hydrophobic wild-type residue at position 2 or 9 is excluded)
// Evidence: docs/Evidence/ONCO-IMMUNOGEN-001-Evidence.md  TestSpec: tests/TestSpecs/ONCO-IMMUNOGEN-001.md
// Oracle: rows `anchor` (NeoPredPipe getWeight run: identical weights 6 of 6 + 2).

using System.Text.Json;
using Seqeron.Genomics.Oncology;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class NeoantigenImmunogenicity_AnchorRule_Tests
{
    // M16 — 8 oracle rows: weight 0 <=> excluded.
    [Test]
    public void IsAnchorExcluded_OracleRows_WeightZeroMeansExcluded()
    {
        var rows = ImmunogenicityOracle.Rows("anchor").ToList();
        Assert.That(rows, Has.Count.EqualTo(8));
        foreach (JsonElement r in rows)
        {
            string wt = r.GetProperty("wt").GetString()!, mut = r.GetProperty("mut").GetString()!;
            Assert.That(NeoantigenImmunogenicity.IsAnchorExcluded(wt, mut), Is.EqualTo(r.GetProperty("weight").GetInt32() == 0),
                $"{wt}->{mut}: excluded iff NeoPredPipe weight 0 (Luksza 2017 anchor rule)");
        }
    }

    [Test]
    public void IsAnchorExcluded_NonHydrophobicWildTypeAtPosition2Or9_IsExcluded()
    {
        Assert.That(NeoantigenImmunogenicity.IsAnchorExcluded("GDLGFVFTL", "GALGFVFTL"), Is.True, "WT D at position 2 is non-hydrophobic (S2.5)");
        Assert.That(NeoantigenImmunogenicity.IsAnchorExcluded("GILGFVFTD", "GILGFVFTL"), Is.True, "WT D at position 9");
    }

    // INV-11.
    [Test]
    public void IsAnchorExcluded_HydrophobicWildTypeOrOtherPosition_IsKept()
    {
        Assert.That(NeoantigenImmunogenicity.IsAnchorExcluded("GILGFVFTL", "GDLGFVFTL"), Is.False, "WT I at position 2 is hydrophobic (AILMFWYV)");
        Assert.That(NeoantigenImmunogenicity.IsAnchorExcluded("GILGFVFTL", "GILGFVFTM"), Is.False, "WT L at position 9 is hydrophobic");
        Assert.That(NeoantigenImmunogenicity.IsAnchorExcluded("GDLGFVFTL", "GDLGAVFTL"), Is.False, "mutation at position 5: only positions 2 and 9 carry the rule");
        Assert.That(NeoantigenImmunogenicity.IsAnchorExcluded("DDLGFVFTL", "AALGFVFTL"), Is.False, "first mismatch is position 1 (not an anchor); first mismatch decides (A5)");
    }

    [TestCase('A')] [TestCase('I')] [TestCase('L')] [TestCase('M')] [TestCase('F')] [TestCase('W')] [TestCase('Y')] [TestCase('V')]
    public void IsAnchorExcluded_EachHydrophobicResidue_IsKept(char residue)
    {
        string wt = "G" + residue + "LGFVFTL";
        Assert.That(NeoantigenImmunogenicity.IsAnchorExcluded(wt, "GDLGFVFTL"), Is.False, $"{residue} is in HydrophobicResidues (NeoPredPipe HYDROPHOBIC_RESIDUES)");
    }

    [Test]
    public void IsAnchorExcluded_FirstMismatchDecides_OnMultiSubstitution()
    {
        Assert.That(NeoantigenImmunogenicity.IsAnchorExcluded("GDLGFVFTL", "GALGFVFAL"), Is.True, "first mismatch at 2 with WT D -> excluded although a later mismatch exists (ASSUMPTION A5)");
        Assert.That(NeoantigenImmunogenicity.IsAnchorExcluded("GILGFVFDL", "GILGAVFTL"), Is.False, "first mismatch at 5 -> kept");
    }

    // S8 — input contract.
    [Test]
    public void IsAnchorExcluded_InvalidInputs_Throw()
    {
        Assert.Throws<ArgumentException>(() => NeoantigenImmunogenicity.IsAnchorExcluded("GILGFVFTL", "GILGFVFTL"), "equal peptides have no mutation (A5)");
        Assert.Throws<ArgumentException>(() => NeoantigenImmunogenicity.IsAnchorExcluded("GILGFVFTL", "GILGFVFT"), "different lengths (indel): no rule (S7)");
        Assert.Throws<ArgumentNullException>(() => NeoantigenImmunogenicity.IsAnchorExcluded(null!, "GILGFVFTL"));
        Assert.Throws<ArgumentNullException>(() => NeoantigenImmunogenicity.IsAnchorExcluded("GILGFVFTL", null!));
        Assert.Throws<ArgumentException>(() => NeoantigenImmunogenicity.IsAnchorExcluded("", "A"));
        Assert.Throws<ArgumentException>(() => NeoantigenImmunogenicity.IsAnchorExcluded("GILGFVFTL", "GXLGFVFTL"));
        Assert.That(NeoantigenImmunogenicity.IsAnchorExcluded("gdlgfvftl", "galgfvftl"), Is.True, "lower case accepted");
    }

    // M19 (part) / A6.
    [Test]
    public void HydrophobicResidues_IsNeoPredPipeSet()
    {
        Assert.That(NeoantigenImmunogenicity.HydrophobicResidues, Is.EqualTo("AILMFWYV"), "NeoPredPipe HYDROPHOBIC_RESIDUES (ASSUMPTION A6)");
    }
}
