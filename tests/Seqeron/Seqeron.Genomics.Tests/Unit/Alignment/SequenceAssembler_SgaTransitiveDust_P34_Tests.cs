// ASSEMBLY-STRINGGRAPH-001 p34: `sga assemble --transitive-reduction` (SGVisitors.cpp SGTransitiveReductionVisitor, assemble.cpp step order) and
// `sga preprocess --dust-threshold` without `--dust` (preprocess.cpp: the option sets bDustFilter). Sources read as text.
// Oracle: apt sga 0.10.15: tools/review/oracles/B10/sga_p34_tr_real_oracle.py -> TestData/Assembly/sga_p34_tr_real.jsonl.gz; the dust values are from direct runs.

using System.Text.Json;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SgaTransitiveDust_P34_Tests
{
    private static readonly JsonElement[] Rows = OracleData.ReadRows("sga_p34_tr_real.jsonl").ToArray();

    private static SgaAssembleResult Run(JsonElement r, bool transitiveReduction) => AssembleSgaAsqg(
        r.GetProperty("asqg").GetString()!, r.GetProperty("m").GetInt32(), trimRounds: r.GetProperty("x").GetInt32(), trimLength: r.GetProperty("l").GetInt32(),
        smoothingRounds: r.GetProperty("b").GetInt32(), maxBubbleIndelLength: r.GetProperty("indel").GetInt32(), resolveSmallRepeatLength: r.GetProperty("r").GetInt32(),
        transitiveReduction: transitiveReduction);

    [Test]
    public void AssembleSgaAsqg_TransitiveReduction_EqualsRealSga()
    {
        Assert.That(Rows, Has.Length.GreaterThanOrEqualTo(40));
        int changed = 0, resolved = 0;
        Assert.Multiple(() =>
        {
            foreach (var r in Rows)
            {
                string name = r.GetProperty("name").GetString()!;
                var got = Run(r, true);
                Assert.That(got.ContigsFasta, Is.EqualTo(r.GetProperty("contigs").GetString()), name + " contigs");
                Assert.That(got.VariantsFasta, Is.EqualTo(r.GetProperty("variants").GetString()), name + " variants");
                Assert.That(got.GraphAsqg, Is.EqualTo(r.GetProperty("graph").GetString()), name + " graph");
                Assert.That(Run(r, false).ContigsFasta, Is.EqualTo(r.GetProperty("contigsWithoutTr").GetString()), name + " without the switch");
                if (r.GetProperty("contigs").GetString() != r.GetProperty("contigsWithoutTr").GetString()) changed++;
                if (r.GetProperty("r").GetInt32() > 0) resolved++;
            }
        });
        Assert.That(changed, Is.GreaterThanOrEqualTo(25));
        Assert.That(resolved, Is.GreaterThanOrEqualTo(15));
    }

    // Three reads of one 24-base sequence: a->c is implied by a->b->c.
    private const string Triangle = "HT\tVN:i:1\tER:f:0\tOL:i:8\tTE:i:1\n" +
        "VT\ta\tACGGTCATTGCA\nVT\tb\tTCATTGCAGGAT\nVT\tc\tTGCAGGATCCAA\n" +
        "ED\ta b 4 11 12 0 7 12 0 0\nED\tb c 4 11 12 0 7 12 0 0\nED\ta c 8 11 12 0 3 12 0 0\n";

    [Test]
    public void ProcessSgaAsqg_TransitiveReduction_RemovesTheImpliedEdgeAndClearsTheFlag()
    {
        var kept = ProcessSgaAsqg(Triangle, fullAssemble: false, simplify: false, smoothingRounds: 0);
        var reduced = ProcessSgaAsqg(Triangle, fullAssemble: false, simplify: false, smoothingRounds: 0, transitiveReduction: true);
        Assert.Multiple(() =>
        {
            Assert.That(kept.Graph.Vertices.Sum(v => v.Edges.Count), Is.EqualTo(6));
            Assert.That(kept.Asqg, Does.Contain("TE:i:1"));
            Assert.That(reduced.Graph.Vertices.Sum(v => v.Edges.Count), Is.EqualTo(4));
            Assert.That(reduced.Asqg, Does.Contain("TE:i:0"));
            Assert.That(reduced.Asqg, Does.Not.Contain("ED\ta c"));
        });
    }

    [Test]
    public void ProcessSgaAsqg_TransitiveReductionWithContainments_Throws() =>
        // SGTransitiveReductionVisitor::previsit: assert(!pGraph->hasContainment())
        Assert.Throws<InvalidOperationException>(() => ProcessSgaAsqg(Triangle, removeContained: false, fullAssemble: false, simplify: false, smoothingRounds: 0, transitiveReduction: true));

    // (AG)x25: dust score (24*23/2 + 23*22/2) / 48 = 11.02
    [TestCase(false, null, true)]
    [TestCase(true, null, false)]
    [TestCase(false, 2.0, false)]
    [TestCase(false, 4.0, false)]
    [TestCase(false, 0.0, false)]
    [TestCase(false, -1.0, false)]
    [TestCase(false, 100.0, true)]
    [TestCase(true, 100.0, true)]
    public void SgaPreprocess_DustThresholdGiven_SwitchesTheFilterOnAsSga(bool dust, double? threshold, bool keptByRealSga)
    {
        var reads = new[] { new SgaRead("a", string.Concat(Enumerable.Repeat("AG", 25))) };
        var got = SgaPreprocess(reads, new SgaPreprocessOptions { PrimerCheck = false, DustFilter = dust, DustThreshold = threshold });
        Assert.That(got, Has.Count.EqualTo(keptByRealSga ? 1 : 0));
    }
}
