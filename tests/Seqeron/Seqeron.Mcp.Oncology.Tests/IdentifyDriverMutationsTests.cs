// MCP-ONCO-001 - MCP tool `identify_driver_mutations` (delegates to OncologyAnalyzer.IdentifyDriverMutations(IEnumerable<GeneMutation>, IReadOnlyCollection<string>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S130 / D130 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-DRIVER-001 - docs/Evidence/ONCO-DRIVER-001-Evidence.md, tests/TestSpecs/ONCO-DRIVER-001.md
// Source: Vogelstein et al. (2013), Cancer Genome Landscapes, Science 339(6127):1546-1558 - the 20/20 rule: an oncogene has >20% of its mutations at recurrent missense positions, a tumour suppressor >20% truncating (inactivating) mutations; https://doi.org/10.1126/science.1235122
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class IdentifyDriverMutationsTests
{
    #region identify_driver_mutations

    // S130 - schema: the mutation list and the driver-gene set are required.
    [Test]
    public void IdentifyDriverMutations_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.IdentifyDriverMutations(Mutations(), DriverGenes()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.IdentifyDriverMutations(null!, DriverGenes()));
            Assert.Throws<ArgumentNullException>(() => OncologyTools.IdentifyDriverMutations(Mutations(), null!));
        });
    }

    // D130 - ONCO-DRIVER-001 M7 (INV-1): the result contains only mutations in a driver gene and is a subset of
    // the input, in input order.
    [Test]
    public void IdentifyDriverMutations_Binding_InvokesSuccessfully()
    {
        var drivers = OncologyTools.IdentifyDriverMutations(Mutations(), DriverGenes()).Mutations;

        Assert.Multiple(() =>
        {
            Assert.That(drivers.Select(m => m.Gene), Is.EqualTo(new[] { "BRAF", "TP53" }),
                "ONCO-DRIVER-001 M7: only mutations in a curated driver gene (Vogelstein et al. 2013)");
            Assert.That(drivers.Select(m => (m.Gene, m.ProteinPosition, m.Consequence)),
                Is.SubsetOf(Mutations().Select(m => (m.Gene, m.ProteinPosition, m.Consequence))),
                "ONCO-DRIVER-001 M7 / INV-1: the result is a subset of the input");
        });
    }

    private static GeneMutationItem[] Mutations() =>
    [
        new("BRAF", 600, "Missense"),
        new("OR4F5", 12, "Missense"),
        new("TP53", 273, "Missense"),
    ];

    private static string[] DriverGenes() => ["BRAF", "TP53", "IDH1"];

    #endregion
}
