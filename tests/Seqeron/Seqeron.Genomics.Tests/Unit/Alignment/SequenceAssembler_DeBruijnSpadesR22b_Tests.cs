// ASSEMBLY-DBG-001 R22b (F1840-F1869, F2120-F2139) - SPAdes leftovers (real spades 3.15.5 as oracle).
//  F1840: use_coordinated_coverage (MakeCoordCoverageExtender: CoverageAwareIdealInfoProvider, IdealBasedExtensionChooser joined with the CoordinatedCoverageExtensionChooser).
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R22b addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: ablab/spades tag v3.15.5 assembler/src (common/modules/path_extend/{pipeline/{launcher.cpp,extenders_logic.cpp},extension_chooser.hpp,weight_counter.hpp,path_extenders.cpp},
//         common/assembly_graph/components/graph_component.hpp, common/assembly_graph/paths/bidirectional_path.hpp), read as text.
// Oracle: the real spades 3.15.5 binary (tools/review/oracles/B10/spades_coord_real.py: `spades.py --only-assembler -t 1`, then `spades-core` again on the patched
//         K*/configs/pe_params.info with use_coordinated_coverage true). Rows: a short repeat (140-290 bases) between long flanks of different coverage, one paired library whose insert does not span the repeat.

using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;
using R11 = Seqeron.Genomics.Tests.Unit.Alignment.SequenceAssembler_DeBruijnSpadesR11_Tests;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_DeBruijnSpadesR22b_Tests
{
    private static string Canonical(string s) => string.CompareOrdinal(s, R11.Rc(s)) <= 0 ? s : R11.Rc(s);

    private static List<string> CanonicalSorted(IEnumerable<string> seqs) => seqs.Select(Canonical).OrderBy(x => x, StringComparer.Ordinal).ToList();

    private static readonly SpadesSimplificationOptions KmerIndexOptions = new() { CorrectMismatches = true, EdgeIdOrder = SpadesEdgeIdOrder.KmerIndex };

    private static List<string> Want(System.Text.Json.JsonElement row, string variant, string what)
        => CanonicalSorted(row.GetProperty("variants").GetProperty(variant).GetProperty(what).EnumerateArray().Select(x => x.GetString()!));

    [Test]
    public void CoordinatedCoverage_RealBinaryRows_ContigsAndScaffoldsEqual_AndTheOptionChangesRows()
    {
        int rows = 0, changed = 0, multiRepeat = 0;
        foreach (var row in R11.ResourceRows("spades_r22b_coord_real.jsonl"))
        {
            string id = $"row {row.GetProperty("id").GetInt32()} ({row.GetProperty("mode").GetString()}, seed corpus)";
            var dist = AssembleDeBruijnSpadesDistances(R11.Reads(row), R11.Ks(row), R11.Libraries(row), null, null, false, KmerIndexOptions);
            var baseRes = ExtendSpadesPaths(dist);
            var coord = ExtendSpadesPaths(dist, new SpadesPathExtendOptions { UseCoordinatedCoverage = true });
            Assert.That(CanonicalSorted(baseRes.Contigs.Select(c => c.Sequence)), Is.EqualTo(Want(row, "base", "contigs")), id + " base contigs");
            Assert.That(CanonicalSorted(baseRes.Scaffolds.Select(c => c.Sequence)), Is.EqualTo(Want(row, "base", "scaffolds")), id + " base scaffolds");
            Assert.That(CanonicalSorted(coord.Contigs.Select(c => c.Sequence)), Is.EqualTo(Want(row, "coord", "contigs")), id + " coord contigs");
            Assert.That(CanonicalSorted(coord.Scaffolds.Select(c => c.Sequence)), Is.EqualTo(Want(row, "coord", "scaffolds")), id + " coord scaffolds");
            if (!Want(row, "base", "contigs").SequenceEqual(Want(row, "coord", "contigs")) || !Want(row, "base", "scaffolds").SequenceEqual(Want(row, "coord", "scaffolds"))) changed++;
            if (row.GetProperty("mode").GetString() == "multi") multiRepeat++;
            rows++;
        }

        Assert.That(rows, Is.GreaterThanOrEqualTo(200), "corpus guard");
        Assert.That(changed, Is.GreaterThanOrEqualTo(40), "corpus guard: rows where the real binary output changes with use_coordinated_coverage");
        Assert.That(multiRepeat, Is.GreaterThanOrEqualTo(80), "corpus guard: three-copy rows");
    }

    [Test]
    public void CoordinatedCoverage_Defaults_AreThoseOfPeParamsInfo()
    {
        var o = new SpadesPathExtendOptions();
        Assert.That(o.UseCoordinatedCoverage, Is.False, "use_coordinated_coverage false");
        Assert.That(o.CoordinatedCoverageMaxEdgeLength, Is.EqualTo(300));
        Assert.That(o.CoordinatedCoverageDelta, Is.EqualTo(0.5));
        Assert.That(o.CoordinatedCoverageMinPathLength, Is.EqualTo(1000));
    }
}
