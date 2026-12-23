// MCP-ONCO-001 - MCP tool `classify_gene` (delegates to OncologyAnalyzer.ClassifyGene(IEnumerable<GeneMutation>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S043 / D043 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-DRIVER-001 - docs/Evidence/ONCO-DRIVER-001-Evidence.md, tests/TestSpecs/ONCO-DRIVER-001.md
// Source: Vogelstein et al. (2013), Cancer Genome Landscapes, Science 339(6127):1546-1558 - the 20/20 rule: an oncogene has >20% of its mutations at recurrent missense positions, a tumour suppressor >20% truncating (inactivating) mutations; https://doi.org/10.1126/science.1235122
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class ClassifyGeneTests
{
    #region classify_gene

    // S043 - schema: the mutation list is required, gene names are non-empty, protein positions are
    // positive and the consequence is a case-insensitive enum name.
    [Test]
    public void ClassifyGene_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ClassifyGene(RecurrentMissense()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.ClassifyGene(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.ClassifyGene(
                new[] { new GeneMutationItem("", 132, "Missense") }));
            Assert.Throws<ArgumentException>(() => OncologyTools.ClassifyGene(
                new[] { new GeneMutationItem("IDH1", 0, "Missense") }));
            Assert.Throws<ArgumentException>(() => OncologyTools.ClassifyGene(
                new[] { new GeneMutationItem("IDH1", 132, "Inversion") }),
                "an unknown MutationConsequence name must list the allowed names (INV-8)");
        });
    }

    // D043 - ONCO-DRIVER-001 M1: ten missense mutations all at codon 132 give a recurrent-missense fraction of
    // 1.00 and no truncating mutations, so the 20/20 rule classifies the gene as an oncogene.
    [Test]
    public void ClassifyGene_Binding_InvokesSuccessfully()
    {
        var classification = OncologyTools.ClassifyGene(RecurrentMissense());

        Assert.Multiple(() =>
        {
            Assert.That(classification.Role, Is.EqualTo("Oncogene"),
                "ONCO-DRIVER-001 M1: >20% recurrent missense (Vogelstein et al. 2013 20/20 rule)");
            Assert.That(classification.RecurrentMissenseFraction, Is.EqualTo(1.00).Within(1e-10),
                "ONCO-DRIVER-001 M1: all ten mutations are at the same codon");
            Assert.That(classification.TruncatingFraction, Is.EqualTo(0.00).Within(1e-10), "ONCO-DRIVER-001 M1");
            Assert.That(classification.MutationCount, Is.EqualTo(10), "the denominator is the mutation count");
        });
    }

    // D043 - ONCO-DRIVER-001 M2/M3/M4: the tumour-suppressor side of the 20/20 rule is strict > 0.20, so 8 of 10
    // truncating (0.80) is a tumour suppressor, exactly 0.20 is not, and 0.30 is.
    [Test]
    public void ClassifyGene_Binding_EdgeCases()
    {
        Assert.Multiple(() =>
        {
            var tsg = OncologyTools.ClassifyGene(DispersedTruncating());
            Assert.That(tsg.Role, Is.EqualTo("TumorSuppressor"),
                "ONCO-DRIVER-001 M2: 8 truncating of 10 (Vogelstein et al. 2013)");
            Assert.That(tsg.TruncatingFraction, Is.EqualTo(0.80).Within(1e-10), "ONCO-DRIVER-001 M2");
            Assert.That(OncologyTools.ClassifyGene(Truncating(2, 8)).Role, Is.Not.EqualTo("TumorSuppressor"),
                "ONCO-DRIVER-001 M3: exactly 0.20 fails the strict \"> 20%\" rule");
            Assert.That(OncologyTools.ClassifyGene(Truncating(3, 7)).Role, Is.EqualTo("TumorSuppressor"),
                "ONCO-DRIVER-001 M4: 0.30 is above the 20% rule");
        });
    }

    // ONCO-DRIVER-001 M1 dataset: ten IDH1 missense mutations, all at codon 132.
    private static GeneMutationItem[] RecurrentMissense() =>
        Enumerable.Range(0, 10).Select(_ => new GeneMutationItem("IDH1", 132, "Missense")).ToArray();

    // ONCO-DRIVER-001 M2 dataset: 5 nonsense + 2 frameshift + 1 splice site (distinct positions) and 2 missense
    // at distinct positions -> truncating fraction 8/10 = 0.80.
    private static GeneMutationItem[] DispersedTruncating() =>
    [
        new("TP53", 10, "Nonsense"), new("TP53", 20, "Nonsense"), new("TP53", 30, "Nonsense"),
        new("TP53", 40, "Nonsense"), new("TP53", 50, "Nonsense"),
        new("TP53", 60, "Frameshift"), new("TP53", 70, "Frameshift"),
        new("TP53", 80, "SpliceSite"),
        new("TP53", 90, "Missense"), new("TP53", 100, "Missense"),
    ];

    // Boundary datasets of ONCO-DRIVER-001 M3/M4: n truncating and m distinct-position missense mutations.
    private static GeneMutationItem[] Truncating(int truncating, int missense) =>
    [
        .. Enumerable.Range(0, truncating).Select(i => new GeneMutationItem("GENE", 10 + i, "Nonsense")),
        .. Enumerable.Range(0, missense).Select(i => new GeneMutationItem("GENE", 100 + i, "Missense")),
    ];

    #endregion
}
