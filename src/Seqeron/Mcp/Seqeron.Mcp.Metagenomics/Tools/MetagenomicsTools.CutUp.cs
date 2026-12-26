using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Metagenomics;

namespace Seqeron.Mcp.Metagenomics.Tools;

// CONCOCT's cut_up_fasta.py and merge_cutup_clustering.py: bindings only.
public partial class MetagenomicsTools
{
    /// <summary>Cuts contigs into parts (CONCOCT <c>cut_up_fasta.py</c>).</summary>
    [McpServerTool(Name = "cut_up_contigs", Title = "Metagenomics — Cut Up Contigs (CONCOCT)", ReadOnly = true)]
    [Description("Cut contigs into parts of equal length before CONCOCT binning, as CONCOCT 1.1.0 cut_up_fasta.py does. Parts are named <contig>.concoct_part_<n>; also returns the BED file of the script (input of concoct_coverage_table.py). Defaults are those of the script (chunkSize 1999, overlapSize 1900); the CONCOCT manual bins with chunkSize 10000, overlapSize 0, mergeLast true. Merge the clustering of the parts back with merge_cutup_clustering.")]
    public static CutUpContigsResult CutUpContigs(
        [Description("Contigs (contigId, sequence).")] IReadOnlyList<ContigSequenceInput> contigs,
        [Description("Part length (-c, default 1999).")] int chunkSize = 1999,
        [Description("Overlap of consecutive parts (-o, default 1900), less than chunkSize.")] int overlapSize = 1900,
        [Description("Append the remainder to the last part (-m); only contigs of at least 2*chunkSize are then cut.")] bool mergeLast = false)
    {
        ArgumentNullException.ThrowIfNull(contigs);
        var parts = MetagenomicsAnalyzer.CutUpContigs(
            contigs.Select(c => (c.ContigId, c.Sequence)), chunkSize, overlapSize, mergeLast).ToList();
        return new CutUpContigsResult(parts, MetagenomicsAnalyzer.ToCutUpBed(parts));
    }

    /// <summary>Merges the clustering of contig parts (CONCOCT <c>merge_cutup_clustering.py</c>).</summary>
    [McpServerTool(Name = "merge_cutup_clustering", Title = "Metagenomics — Merge Cut-up Clustering (CONCOCT)", ReadOnly = true)]
    [Description("Merge the clustering of cut up contigs back to the original contigs, as CONCOCT 1.1.0 merge_cutup_clustering.py does: each contig takes the most frequent cluster of its parts <contig>.concoct_part_<n> (tie: the one seen first). Also returns the contigs whose parts disagreed.")]
    public static MergeCutupClusteringResult MergeCutupClustering(
        [Description("Cluster of every contig part (contigId, clusterId), the lines of clustering_gt<L>.csv.")] IReadOnlyList<ContigClusterInput> assignments)
    {
        ArgumentNullException.ThrowIfNull(assignments);
        var merge = MetagenomicsAnalyzer.MergeCutupClustering(
            assignments.Select(a => new MetagenomicsAnalyzer.ConcoctAssignment(a.ContigId, a.ClusterId)));
        return new MergeCutupClusteringResult(merge.Assignments, merge.Conflicts);
    }
}
