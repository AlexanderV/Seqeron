// MCP-ONCO-001 - MCP tool `identify_driver_mutations` (delegates to OncologyAnalyzer.IdentifyDriverMutations(IEnumerable<GeneMutation>, IReadOnlySet<(string Gene, int ProteinPosition)>, DriverGeneRuleOptions); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (inventory rows 155 / 156: the second parameter is the caller-supplied hotspot set, the two overloads are folded by naming the option counts)
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S130 / D130 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-DRIVER-001 - docs/Evidence/ONCO-DRIVER-001-Evidence.md, tests/TestSpecs/ONCO-DRIVER-001.md M7
// Source: Vogelstein et al. (2013), Cancer Genome Landscapes, Science 339(6127):1546-1558 - the 20/20 rule: an oncogene has >20% of its mutations at recurrent missense positions, a tumour suppressor >20% truncating (inactivating) mutations; a driver gene also carries passenger mutations; https://doi.org/10.1126/science.1235122
// Source: Pereira et al. (2016), Nature Communications 7:11479 - only the "functional" mutations that make up a gene's driver score are drivers; https://doi.org/10.1038/ncomms11479
// Source: Chang et al. (2016), Nature Biotechnology 34(2):155-163 - a known hotspot codon is a driver signal independent of the gene-level call; https://doi.org/10.1038/nbt.3391
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class IdentifyDriverMutationsTests
{
    #region identify_driver_mutations

    // S130 - schema: the mutation list is required; the hotspot set is optional (the library treats a missing
    // set as empty) and every mutation record is validated as for classify_gene.
    [Test]
    public void IdentifyDriverMutations_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.IdentifyDriverMutations(MixedPanel()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.IdentifyDriverMutations(null!));
            Assert.DoesNotThrow(() => OncologyTools.IdentifyDriverMutations(MixedPanel(), null),
                "ONCO-DRIVER-001: a missing hotspot set is treated as empty");
            Assert.Throws<ArgumentException>(() => OncologyTools.IdentifyDriverMutations(
                [new GeneMutationItem("IDH1", 132, "Inversion")]),
                "an unknown MutationConsequence name must list the allowed names (INV-8)");
        });
    }

    // D130 - ONCO-DRIVER-001 M7 (INV-1): each gene is classified from its own mutation spectrum by the 20/20
    // rule, and only the mutations that make up that gene's score are returned - IDH1's ten recurrent missense
    // mutations and TP53's eight inactivating ones, 18 in all. TP53's two singleton missense mutations are
    // passengers in a driver gene, and the gene PASS is Ambiguous, so neither appears. The result is a subset
    // of the input, in input order.
    [Test]
    public void IdentifyDriverMutations_Binding_InvokesSuccessfully()
    {
        var drivers = OncologyTools.IdentifyDriverMutations(MixedPanel()).Mutations;

        Assert.Multiple(() =>
        {
            Assert.That(drivers, Has.Count.EqualTo(18),
                "ONCO-DRIVER-001 M7: 10 IDH1 recurrent missense + 8 TP53 inactivating mutations "
                + "(Vogelstein et al. 2013; Pereira et al. 2016)");
            Assert.That(drivers.Select(m => m.Gene), Is.All.AnyOf("IDH1", "TP53"),
                "ONCO-DRIVER-001 M7: the Ambiguous gene PASS contributes no driver");
            Assert.That(drivers.Select(m => (m.Gene, m.ProteinPosition, m.Consequence)),
                Is.SubsetOf(MixedPanel().Select(m => (m.Gene, m.ProteinPosition, m.Consequence))),
                "ONCO-DRIVER-001 M7 / INV-1: the result is a subset of the input");
        });
    }

    // D130 - ONCO-DRIVER-001 M5/M6 integration: a mutation on a caller-supplied hotspot is a driver even when
    // its gene is Ambiguous, which is what the second argument is for (Chang et al. 2016).
    [Test]
    public void IdentifyDriverMutations_Binding_AHotspotRescuesAMutationInANonDriverGene()
    {
        GeneMutationItem[] mutations =
        [
            new("PASS", 10, "Missense"), new("PASS", 11, "Missense"), new("PASS", 12, "Missense"),
            new("PASS", 13, "Missense"), new("PASS", 14, "Missense"),
            new("PASS", 600, "Missense"),
        ];

        var drivers = OncologyTools
            .IdentifyDriverMutations(mutations, [new HotspotItem("PASS", 600)])
            .Mutations;

        Assert.Multiple(() =>
        {
            Assert.That(drivers, Has.Count.EqualTo(1),
                "ONCO-DRIVER-001 M5: only the hotspot mutation is a driver (Chang et al. 2016)");
            Assert.That(drivers[0].ProteinPosition, Is.EqualTo(600),
                "ONCO-DRIVER-001 M6: the hotspot is a specific codon, not the gene");
        });
    }

    // ONCO-DRIVER-001 M7 dataset: IDH1 -> Oncogene (ten missense at codon 132), TP53 -> TumorSuppressor
    // (8 of 10 truncating), PASS -> Ambiguous (five missense at distinct positions).
    private static GeneMutationItem[] MixedPanel() =>
    [
        .. Enumerable.Range(0, 10).Select(_ => new GeneMutationItem("IDH1", 132, "Missense")),
        new GeneMutationItem("TP53", 10, "Nonsense"), new GeneMutationItem("TP53", 20, "Nonsense"),
        new GeneMutationItem("TP53", 30, "Nonsense"), new GeneMutationItem("TP53", 40, "Nonsense"),
        new GeneMutationItem("TP53", 50, "Nonsense"),
        new GeneMutationItem("TP53", 60, "Frameshift"), new GeneMutationItem("TP53", 70, "Frameshift"),
        new GeneMutationItem("TP53", 80, "SpliceSite"),
        new GeneMutationItem("TP53", 90, "Missense"), new GeneMutationItem("TP53", 100, "Missense"),
        .. Enumerable.Range(0, 5).Select(i => new GeneMutationItem("PASS", 10 + i, "Missense")),
    ];

    #endregion
}
