using NUnit.Framework;
using Seqeron.Mcp.Metagenomics.Tools;

namespace Seqeron.Mcp.Metagenomics.Tests;

// Wraps MetagenomicsAnalyzer.CutUpContigs / MergeCutupClustering (values: cut_up_fasta.py and merge_cutup_clustering.py
// of CONCOCT 1.1.0; partitions in Seqeron.Genomics.Tests MetagenomicsAnalyzer_CutUp_Tests).
[TestFixture]
public class CutUpContigsTests
{
    [Test]
    public void CutUpContigs_ReturnsPartsAndBed()
    {
        var result = MetagenomicsTools.CutUpContigs(
            new[] { new ContigSequenceInput("c3", "GGGGGGGGGGG") }, chunkSize: 5, overlapSize: 0, mergeLast: true);

        Assert.Multiple(() =>
        {
            Assert.That(result.Items.Select(p => (p.ContigId, p.Sequence)),
                Is.EqualTo(new[] { ("c3.concoct_part_0", "GGGGG"), ("c3.concoct_part_1", "GGGGGG") }));
            Assert.That(result.Bed, Is.EqualTo("c3\t0\t5\tc3.concoct_part_0\nc3\t5\t11\tc3.concoct_part_1\n"));
        });
        Assert.Throws<ArgumentOutOfRangeException>(() => MetagenomicsTools.CutUpContigs(
            new[] { new ContigSequenceInput("c", "A") }, chunkSize: 5, overlapSize: 5));
    }

    [Test]
    public void MergeCutupClustering_TakesTheMajorityCluster()
    {
        var result = MetagenomicsTools.MergeCutupClustering(new[]
        {
            new ContigClusterInput("a.concoct_part_0", 3), new ContigClusterInput("a.concoct_part_1", 5),
            new ContigClusterInput("a.concoct_part_2", 5), new ContigClusterInput("b", 1),
        });

        Assert.Multiple(() =>
        {
            Assert.That(result.Items.Select(a => (a.ContigId, a.ClusterId)), Is.EqualTo(new[] { ("a", 5), ("b", 1) }));
            Assert.That(result.Conflicts.Single().ContigId, Is.EqualTo("a"));
        });
    }
}
