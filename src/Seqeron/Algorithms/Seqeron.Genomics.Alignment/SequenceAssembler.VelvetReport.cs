namespace Seqeron.Genomics.Alignment;

/// <summary>The <c>velvetg -clean</c> / <c>-very_clean</c> switches (<c>run2.c</c>: which files are left in the directory; the graph and the contigs do not change).</summary>
public enum VelvetCleanup
{
    /// <summary>Both off (default).</summary>
    None,

    /// <summary><c>-clean yes</c>: <c>Roadmaps</c> and <c>LastGraph</c> are removed.</summary>
    Clean,

    /// <summary><c>-very_clean yes</c>: also <c>Sequences</c>, <c>Graph2</c> and <c>Graph</c> are removed.</summary>
    VeryClean,
}

/// <summary>
/// The export-only outputs of a <c>velvetg</c> run on the Velvet node graph (opt-in: <c>ResolveRepeatsWithLibraries(..., report:)</c> fills it): the contig files of <c>-exportFiltered yes</c>
/// (<c>lowCoverageContigs.fa</c>, <c>highCoverageContigs.fa</c>: the nodes the cut-offs remove, longer than the minimum contig k-mer length, as <c>exportLongNodeSequence</c> prints them, gaps as N,
/// in node orientation) and the read usage of <c>-unused_reads yes</c> / the "using u/n reads" log line (<c>usedReads</c>, <c>exportUnusedReads</c>).
/// Read ids are 1-based in Velvet's read-set order: the references, then the short reads (the order of the read list), then the long reads.
/// </summary>
public sealed class VelvetRunReport
{
    /// <summary>Opt-in (F1252): also fill <see cref="StatsText"/>, <see cref="LastGraphText"/>, <see cref="Graph2Text"/>, <see cref="AmosText"/> and <see cref="AlignmentsText"/>, the texts of <c>stats.txt</c>, <c>LastGraph</c>, <c>Graph2</c>, <c>velvet_asm.afg</c> (<c>-amos_file yes</c>) and <c>contig-alignments.psa</c> (<c>-alignments yes</c>).</summary>
    public bool ExportFiles { get; init; }

    /// <summary><c>-clean</c> / <c>-very_clean</c>: with <see cref="ExportFiles"/>, the texts of the files the run would remove stay null (<see cref="LastGraphText"/>; with
    /// <see cref="VelvetCleanup.VeryClean"/> also <see cref="Graph2Text"/>). <c>stats.txt</c>, <c>contigs.fa</c>, the AMOS and alignment files are kept, as <c>velvetg</c> keeps them.</summary>
    public VelvetCleanup Cleanup { get; init; }

    /// <summary>The FASTA header lines (with or without the '&gt;') of the <c>-reference</c> sequences, for <see cref="AlignmentsText"/> (the coordinate table of <c>exportLongNodeMappings</c>); null = no alignment file.</summary>
    public IReadOnlyList<string>? ReferenceHeaders { get; init; }

    /// <summary><c>stats.txt</c> (<c>displayGeneralStatistics</c>).</summary>
    public string? StatsText { get; internal set; }

    /// <summary><c>LastGraph</c> (<c>exportGraph</c> at the end of the run).</summary>
    public string? LastGraphText { get; internal set; }

    /// <summary><c>Graph2</c> (<c>exportGraph</c> after <c>correctGraph</c>; read tracking; only when the graph is cleaned, <c>cleanGraph</c>).</summary>
    public string? Graph2Text { get; internal set; }

    /// <summary><c>velvet_asm.afg</c> (<c>exportAMOSContigs</c>).</summary>
    public string? AmosText { get; internal set; }

    /// <summary><c>contig-alignments.psa</c> (<c>exportLongNodeMappings</c>; needs references and <see cref="ReferenceHeaders"/>).</summary>
    public string? AlignmentsText { get; internal set; }

    /// <summary>The sequences of <c>lowCoverageContigs.fa</c>: nodes removed by <c>-cov_cutoff</c> (the first pass over all nodes, the second after <c>concatenateGraph</c>) and by <c>-long_cov_cutoff</c>, in removal order.</summary>
    public List<string> LowCoverageContigs { get; } = [];

    /// <summary>The sequences of <c>highCoverageContigs.fa</c>: nodes removed by <c>-max_coverage</c>.</summary>
    public List<string> HighCoverageContigs { get; } = [];

    /// <summary>Number of sequences in the run (<c>sequenceCount(graph)</c>: references, short reads, long reads).</summary>
    public int ReadCount { get; internal set; }

    /// <summary>Reads that lie on a node of the final graph that is at least the minimum contig length (<c>usedReads</c>: long-read / reference markers and the read starts of the node and its twin).</summary>
    public int UsedReadCount { get; internal set; }

    /// <summary>The 1-based ids of the reads that no contig node uses, ascending (<c>UnusedReads.fa</c>).</summary>
    public List<int> UnusedReadIds { get; } = [];
}

public static partial class SequenceAssembler
{
    /// <summary><c>usedReads</c> / <c>exportUnusedReads</c> (<c>graphStats.c</c>) on the final graph: fills <paramref name="report"/> from the nodes of at least <paramref name="minKmers"/> k-mers.</summary>
    internal static void CollectVelvetReadUsage(VelvetGraph graph, int minKmers, int readCount, VelvetRunReport report)
    {
        var used = new bool[readCount + 1];
        foreach (var node in graph.LiveNodes())
        {
            if (node.Length < minKmers)
                continue;
            for (var marker = node.Marker; marker != null; marker = marker.NextInNode)
                used[Math.Abs(marker.SequenceId)] = true;
            foreach (var n in new[] { node, node.Twin })
                if (graph.GetNodeReads(n) is { } array)
                    foreach (var read in array)
                        used[Math.Abs(read.ReadId)] = true;
        }

        report.ReadCount = readCount;
        report.UnusedReadIds.Clear();
        for (int id = 1; id <= readCount; id++)
        {
            if (used[id])
                report.UsedReadCount++;
            else
                report.UnusedReadIds.Add(id);
        }
    }
}
