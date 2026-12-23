using NUnit.Framework;
using Seqeron.Mcp.Metagenomics.Tools;

namespace Seqeron.Mcp.Metagenomics.Tests;

// Wraps MetagenomicsAnalyzer.DifferentialAbundance (Welch's t-test).
// The reported FoldChange field is the log2 fold-change log2(mean2/mean1); a taxon is
// Significant when p < threshold AND |log2FC| > 1. Reference values hand-derived from the
// algorithm: zero-variance groups with differing means give an exact p = 0.
[TestFixture]
public class DifferentialAbundanceTests
{
    private static AbundanceSample Sample(params (string Name, double Fraction)[] items)
        => new(items.Select(t => new AbundanceItem(t.Name, t.Fraction)).ToArray());

    [Test]
    public void DifferentialAbundance_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => MetagenomicsTools.DifferentialAbundance(
            new[] { Sample(("T", 1)), Sample(("T", 1)) },
            new[] { Sample(("T", 4)), Sample(("T", 4)) }));

        // Empty condition -> defined (no items yielded), not an error.
        Assert.DoesNotThrow(() => MetagenomicsTools.DifferentialAbundance(
            Array.Empty<AbundanceSample>(),
            new[] { Sample(("T", 4)) }));
    }

    [Test]
    public void DifferentialAbundance_Binding_InvokesSuccessfully()
    {
        // Taxon T: condition1 mean = 1, condition2 mean = 4 across 3 zero-variance replicates.
        // foldChange = 4; log2FC = 2; Welch p = 0 (differing means, zero variance) -> significant.
        var result = MetagenomicsTools.DifferentialAbundance(
            new[] { Sample(("T", 1)), Sample(("T", 1)), Sample(("T", 1)) },
            new[] { Sample(("T", 4)), Sample(("T", 4)), Sample(("T", 4)) },
            pValueThreshold: 0.05);

        var t = result.Items.Single(i => i.Taxon == "T");
        Assert.Multiple(() =>
        {
            Assert.That(t.FoldChange, Is.EqualTo(2.0).Within(1e-10),
                "log2(mean2/mean1) = log2(4/1) = 2.");
            Assert.That(t.PValue, Is.EqualTo(0.0).Within(1e-12),
                "Zero within-group variance with differing means -> Welch p = 0.");
            Assert.That(t.Significant, Is.True, "p < 0.05 AND |log2FC| = 2 > 1 -> significant.");
        });

        // Identical samples: log2FC = 0, p = 1.0 -> not significant.
        var same = MetagenomicsTools.DifferentialAbundance(
            new[] { Sample(("T", 2)), Sample(("T", 2)) },
            new[] { Sample(("T", 2)), Sample(("T", 2)) });
        var st = same.Items.Single(i => i.Taxon == "T");
        Assert.Multiple(() =>
        {
            Assert.That(st.FoldChange, Is.EqualTo(0.0).Within(1e-10), "Equal means -> log2FC 0.");
            Assert.That(st.PValue, Is.EqualTo(1.0).Within(1e-12));
            Assert.That(st.Significant, Is.False);
        });
    }

    // A taxon absent from a condition has log2FC ±∞; the JSON result must still serialize.
    // Welch p = scipy ttest_ind([0,0,0],[4,5,6], equal_var=False); BH over the two taxa = scipy false_discovery_control.
    [Test]
    public void AbsentTaxon_SerializesInfiniteFoldChange_WithAdjustedPValue()
    {
        var result = MetagenomicsTools.DifferentialAbundance(
            new[] { Sample(("T", 0), ("U", 1)), Sample(("T", 0), ("U", 2)), Sample(("T", 0), ("U", 3)) },
            new[] { Sample(("T", 4), ("U", 1)), Sample(("T", 5), ("U", 2)), Sample(("T", 6), ("U", 3)) },
            pValueThreshold: 0.02, useAdjustedPValue: true);

        var t = result.Items.Single(i => i.Taxon == "T");
        Assert.Multiple(() =>
        {
            Assert.That(t.PValue, Is.EqualTo(0.013072457560346515).Within(1e-12));
            Assert.That(t.AdjustedPValue, Is.EqualTo(0.02614491512069303).Within(1e-12));
            Assert.That(t.Significant, Is.False, "raw p < 0.02 but adjusted p >= 0.02");
            Assert.That(System.Text.Json.JsonSerializer.Serialize(result), Does.Contain("\"Infinity\""));
        });
    }

    // R t.test(c(19,22,16,29,24), c(20,11,17,12), alternative = "greater")$p.value.
    [Test]
    public void DifferentialAbundance_Alternative_MatchesR()
    {
        static AbundanceSample[] S(params double[] v)
            => v.Select(x => new AbundanceSample(new[] { new AbundanceItem("T", x) })).ToArray();

        var r = MetagenomicsTools.DifferentialAbundance(S(19, 22, 16, 29, 24), S(20, 11, 17, 12), alternative: "greater");

        Assert.That(r.Items.Single().PValue, Is.EqualTo(0.02837546296093785).Within(1e-12));
    }
}
