// MCP-ONCO-001 - MCP tool `identify_who_chip_drivers` (delegates to OncologyAnalyzer.IdentifyWhoChipDrivers(IEnumerable<(ChipVariant, ChipMutation)>, bool); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S133 / D133 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-CHIP-001 - docs/Evidence/ONCO-CHIP-001-Evidence.md, tests/TestSpecs/ONCO-CHIP-001.md W3
// Source: Khoury et al. (2022), Leukemia 36:1703-1719 - the WHO 5th-edition CHIP definition is a CH driver
//   mutation at a variant allele fraction of at least 2 %, raised to 4 % for an X-linked gene in a male (one
//   active X chromosome); https://doi.org/10.1038/s41375-022-01613-1
// Source: Steensma et al. (2015), Blood 126(1):9-16 ("the mutant allele fraction must be >= 2% in the
//   peripheral blood"); https://doi.org/10.1182/blood-2015-03-631747
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class IdentifyWhoChipDriversTests
{
    #region identify_who_chip_drivers

    // S133 - schema: the variant/mutation pairs are required, every pair carries both halves, and each
    // variant's allele fraction is a fraction in [0, 1].
    [Test]
    public void IdentifyWhoChipDrivers_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.IdentifyWhoChipDrivers(WhoPanel(), isMale: true));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.IdentifyWhoChipDrivers(null!, true));
            Assert.Throws<ArgumentException>(() => OncologyTools.IdentifyWhoChipDrivers(
                [new WhoChipCandidateItem(Variant("DNMT3A", 1.5, "chr2", 1), Substitution("R882H"))], true),
                "an allele fraction above 1 is invalid");
            Assert.Throws<ArgumentNullException>(() => OncologyTools.IdentifyWhoChipDrivers(
                [new WhoChipCandidateItem(Variant("DNMT3A", 0.05, "chr2", 1), null!)], true));
        });
    }

    // D133 - ONCO-CHIP-001 W3 (Khoury et al. 2022): of the five candidates only those with a WHO driver
    // mutation AND a sufficient allele fraction remain - DNMT3A R882H at 0.02 (exactly the 2 % threshold)
    // and the X-linked STAG2 frameshift at 0.04 (exactly the male 4 % threshold). DNMT3A R882H at 0.019 is
    // below the threshold and DNMT3A A351V is not a WHO driver mutation at all. The X-linked BCOR
    // frameshift at 0.03 clears 2 % but not the male 4 % threshold, so it is reported for a female sample
    // only.
    [Test]
    public void IdentifyWhoChipDrivers_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.IdentifyWhoChipDrivers(WhoPanel(), isMale: true).Variants.Select(v => v.Position),
                Is.EqualTo(new[] { 1, 5 }),
                "ONCO-CHIP-001 W3: in a male the X-linked threshold is 4 %, so BCOR at 0.03 drops out " +
                "(Khoury et al. 2022)");
            Assert.That(OncologyTools.IdentifyWhoChipDrivers(WhoPanel(), isMale: false).Variants.Select(v => v.Position),
                Is.EqualTo(new[] { 1, 4, 5 }),
                "ONCO-CHIP-001 W3: in a female every X-linked variant uses the 2 % threshold (Khoury et al. 2022)");
        });
    }

    // ONCO-CHIP-001 W3 dataset: position 1 DNMT3A R882H at the 2 % threshold, 2 the same change just below
    // it, 3 a non-driver DNMT3A missense at high VAF, 4 an X-linked frameshift at 3 %, 5 an X-linked
    // frameshift at 4 %.
    private static WhoChipCandidateItem[] WhoPanel() =>
    [
        new(Variant("DNMT3A", 0.02, "chr2", 1), Substitution("R882H")),
        new(Variant("DNMT3A", 0.019, "chr2", 2), Substitution("R882H")),
        new(Variant("DNMT3A", 0.30, "chr2", 3), Substitution("A351V")),
        new(Variant("BCOR", 0.03, "chrX", 4), new ChipMutationItem("Frameshift")),
        new(Variant("STAG2", 0.04, "X", 5), new ChipMutationItem("Frameshift")),
    ];

    private static ChipVariantItem Variant(string gene, double vaf, string chromosome, int position) =>
        new(chromosome, position, "A", "T", gene, vaf);

    private static ChipMutationItem Substitution(string change) =>
        new(
            "Missense",
            FirstResidue: int.Parse(change[1..^1], System.Globalization.CultureInfo.InvariantCulture),
            ReferenceResidue: change[..1],
            AlternateResidues: change[^1..]);

    #endregion
}
