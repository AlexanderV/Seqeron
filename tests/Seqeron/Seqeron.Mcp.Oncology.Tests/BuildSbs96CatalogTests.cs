// MCP-ONCO-001 - MCP tool `build_sbs96_catalog` (delegates to OncologyAnalyzer.Build96ContextCatalog(IEnumerable<(char, char, char, char)>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (inventory row 211)
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S019 / D019 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-SIG-001 - docs/Evidence/ONCO-SIG-001-Evidence.md, tests/TestSpecs/ONCO-SIG-001.md M9, M10, S1, S2
// Source: Alexandrov LB et al. (2013), Nature 500(7463):415-421 - the 96 single-base-substitution channels are
//   the six pyrimidine substitutions in their 16 trinucleotide contexts, a purine-reference variant being
//   folded onto the pyrimidine strand; https://www.nature.com/articles/nature12477
// Source: COSMIC SBS96 channel definition; https://cancer.sanger.ac.uk/signatures/sbs/sbs96/
// Source: Bergstrom EN et al. (2019), BMC Genomics 20:685 (SigProfilerMatrixGenerator), which builds the same
//   96-channel matrix; https://doi.org/10.1186/s12864-019-6041-2
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class BuildSbs96CatalogTests
{
    #region build_sbs96_catalog

    // S019 - schema: the variant list is required and each variant carries four single-character bases; a
    // base outside A/C/G/T, or a substitution to the reference base, cannot be classified into a channel.
    [Test]
    public void BuildSbs96Catalog_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.BuildSbs96Catalog(HandCountedVariants()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.BuildSbs96Catalog(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.BuildSbs96Catalog(
                [new TrinucleotideVariantItem("A", "C", "A", "N")]),
                "N is not one of the four bases");
            Assert.Throws<ArgumentException>(() => OncologyTools.BuildSbs96Catalog(
                [new TrinucleotideVariantItem("A", "C", "C", "A")]),
                "a substitution to the reference base is not a substitution");
            Assert.Throws<ArgumentException>(() => OncologyTools.BuildSbs96Catalog(
                [new TrinucleotideVariantItem("A", "CG", "A", "A")]),
                "each position is a single base");
        });
    }

    // D019 - ONCO-SIG-001 M9: the catalog always carries all 96 channels, the counts tally the input, and a
    // purine-reference variant is folded onto the pyrimidine strand - here two A[C>A]A, one T[C>T]G and a
    // G>T that folds into T[C>A]A, so three channels are populated and the counts sum to four.
    [Test]
    public void BuildSbs96Catalog_Binding_InvokesSuccessfully()
    {
        var catalog = OncologyTools.BuildSbs96Catalog(HandCountedVariants()).Catalog;

        Assert.Multiple(() =>
        {
            Assert.That(catalog, Has.Count.EqualTo(96),
                "ONCO-SIG-001 M9: the spectrum always has the full fixed shape of 96 channels (COSMIC SBS96)");
            Assert.That(catalog["A[C>A]A"], Is.EqualTo(2),
                "ONCO-SIG-001 M9: two variants fall in A[C>A]A (Alexandrov et al. 2013)");
            Assert.That(catalog["T[C>T]G"], Is.EqualTo(1),
                "ONCO-SIG-001 M9: one variant falls in T[C>T]G");
            Assert.That(catalog["T[C>A]A"], Is.EqualTo(1),
                "ONCO-SIG-001 M9: the purine G>T in a T_A context folds to T[C>A]A (pyrimidine-strand folding)");
            Assert.That(catalog.Values.Sum(), Is.EqualTo(4),
                "ONCO-SIG-001 M9 (INV-3): the channel counts sum to the number of classifiable variants");
            Assert.That(catalog.Values.Count(v => v != 0), Is.EqualTo(3),
                "ONCO-SIG-001 M9: exactly three channels are populated by this input");
        });
    }

    // D019 / ONCO-SIG-001 M10 (INV-4): a purine variant and its pyrimidine-strand equivalent are the same
    // mutation and must co-count in one channel.
    [Test]
    public void BuildSbs96Catalog_Binding_PurineAndPyrimidineFormsCoCount()
    {
        var catalog = OncologyTools.BuildSbs96Catalog(
        [
            new TrinucleotideVariantItem("T", "G", "T", "A"),
            new TrinucleotideVariantItem("T", "C", "A", "A"),
        ]).Catalog;

        Assert.Multiple(() =>
        {
            Assert.That(catalog["T[C>A]A"], Is.EqualTo(2),
                "ONCO-SIG-001 M10 (INV-4): G>T and its reverse complement C>A are one channel " +
                "(Alexandrov et al. 2013; COSMIC SBS96)");
            Assert.That(catalog.Values.Sum(), Is.EqualTo(2),
                "ONCO-SIG-001 M10: each variant is counted exactly once");
        });
    }

    // D019 / ONCO-SIG-001 S2: an empty cohort still yields all 96 channels, every count zero.
    [Test]
    public void BuildSbs96Catalog_Binding_EmptyInputYieldsAllChannelsAtZero()
    {
        var catalog = OncologyTools.BuildSbs96Catalog(Array.Empty<TrinucleotideVariantItem>()).Catalog;

        Assert.Multiple(() =>
        {
            Assert.That(catalog, Has.Count.EqualTo(96),
                "ONCO-SIG-001 S2: the channel set is fixed, not derived from the data (COSMIC SBS96)");
            Assert.That(catalog.Values, Is.All.Zero, "ONCO-SIG-001 S2: no variant, no count");
        });
    }

    // ONCO-SIG-001 M9 dataset: A[C>A]A twice, T[C>T]G once, and a purine G>T that folds to T[C>A]A.
    private static TrinucleotideVariantItem[] HandCountedVariants() =>
    [
        new("A", "C", "A", "A"),
        new("A", "C", "A", "A"),
        new("T", "C", "T", "G"),
        new("T", "G", "T", "A"),
    ];

    #endregion
}
