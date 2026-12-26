// Port of CONCOCT 1.1.0 scripts/cut_up_fasta.py and scripts/merge_cutup_clustering.py (BinPro/CONCOCT).
// CONCOCT is distributed under the FreeBSD licence, Copyright (c) 2013, the CONCOCT authors
// (J. Alneberg, B. S. Bjarnason, I. de Bruijn, M. Schirmer, J. Quick, U. Z. Ijaz, L. Lahti, N. J. Loman,
// A. F. Andersson, C. Quince).

using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Metagenomics;

public static partial class MetagenomicsAnalyzer
{
    /// <summary>One part of a cut up contig.</summary>
    /// <param name="ContigId">Id of the part, <c>&lt;contig&gt;.concoct_part_&lt;n&gt;</c>.</param>
    /// <param name="OriginalContigId">Id of the contig the part comes from.</param>
    /// <param name="Part">Number of the part, from 0.</param>
    /// <param name="Sequence">Sequence of the part.</param>
    /// <param name="Start">0-based position of <paramref name="Sequence"/> in the contig.</param>
    /// <param name="BedStart">
    /// Start column of <c>--bedfile</c>: <c>chunk_size · part</c>, as <c>cut_up_fasta.py</c> writes it. It equals
    /// <paramref name="Start"/> only when the overlap is 0.
    /// </param>
    /// <param name="BedEnd">End column of <c>--bedfile</c>: <paramref name="BedStart"/> plus the length of the part.</param>
    public sealed record ContigChunk(
        string ContigId, string OriginalContigId, int Part, string Sequence, int Start, long BedStart, long BedEnd);

    /// <summary>The parts of one original contig that were clustered differently (<c>merge_cutup_clustering.py</c> warns).</summary>
    /// <param name="ContigId">Original contig id.</param>
    /// <param name="Votes">Cluster ids and the number of parts in each, in order of first appearance.</param>
    /// <param name="ChosenClusterId">The most frequent cluster; on a tie the one that appeared first.</param>
    public sealed record CutupClusterConflict(
        string ContigId, IReadOnlyList<CutupClusterVote> Votes, int ChosenClusterId);

    /// <summary>Number of parts of a contig in one cluster.</summary>
    public readonly record struct CutupClusterVote(int ClusterId, int Parts);

    /// <summary>Result of <see cref="MergeCutupClustering"/>.</summary>
    /// <param name="Assignments">One cluster per original contig, in order of first appearance.</param>
    /// <param name="Conflicts">The contigs whose parts disagreed.</param>
    public sealed record CutupClusteringMerge(
        IReadOnlyList<ConcoctAssignment> Assignments, IReadOnlyList<CutupClusterConflict> Conflicts);

    private static readonly Regex CutupPartName = new(
        @"^(.*)\.concoct_part_([0-9]*)", RegexOptions.CultureInvariant | RegexOptions.Compiled, TimeSpan.FromSeconds(5));

    /// <summary>
    /// Cuts contigs into parts of equal length, as CONCOCT's <c>cut_up_fasta.py</c> does before binning. Without
    /// <paramref name="mergeLast"/> a contig longer than <paramref name="chunkSize"/> is cut every
    /// <c>chunkSize − overlapSize</c> bases, the last parts being shorter; with it (<c>--merge_last</c>) a contig of at
    /// least <c>2 · chunkSize</c> bases is cut and the remainder is appended to the last part. Other contigs are kept
    /// whole as part 0. The defaults are those of the script.
    /// </summary>
    /// <param name="contigs">Contig ids and sequences; the sequences are copied unchanged.</param>
    /// <param name="chunkSize">Part length (<c>-c</c>), at least 1.</param>
    /// <param name="overlapSize">Overlap of consecutive parts (<c>-o</c>), less than <paramref name="chunkSize"/>; negative leaves gaps.</param>
    /// <param name="mergeLast">Append the remainder to the last part (<c>-m</c>).</param>
    /// <returns>The parts in input order, produced lazily.</returns>
    /// <exception cref="ArgumentNullException">A null argument, id or sequence.</exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// <paramref name="chunkSize"/> &lt; 1 or <paramref name="overlapSize"/> ≥ <paramref name="chunkSize"/> (the
    /// script's assertion).
    /// </exception>
    public static IEnumerable<ContigChunk> CutUpContigs(
        IEnumerable<(string ContigId, string Sequence)> contigs,
        int chunkSize = 1999,
        int overlapSize = 1900,
        bool mergeLast = false)
    {
        ArgumentNullException.ThrowIfNull(contigs);
        ArgumentOutOfRangeException.ThrowIfLessThan(chunkSize, 1);
        ArgumentOutOfRangeException.ThrowIfGreaterThanOrEqual(overlapSize, chunkSize);
        return Iterate();

        IEnumerable<ContigChunk> Iterate()
        {
            long step = (long)chunkSize - overlapSize;
            foreach (var (contigId, sequence) in contigs)
            {
                ArgumentNullException.ThrowIfNull(contigId);
                ArgumentNullException.ThrowIfNull(sequence);
                int length = sequence.Length;
                bool cut = mergeLast ? length >= 2L * chunkSize : length > chunkSize;
                if (!cut)
                {
                    yield return Chunk(contigId, 0, sequence, 0, 0);
                    continue;
                }

                long end = mergeLast ? length - chunkSize + 1L : length;
                int part = 0;
                for (long start = 0; start < end; start += step, part++)
                {
                    int from = (int)start;
                    int take = mergeLast && start + chunkSize + step > length
                        ? length - from
                        : Math.Min(chunkSize, length - from);
                    yield return Chunk(contigId, part, sequence.Substring(from, take), from, (long)chunkSize * part);
                }
            }
        }

        static ContigChunk Chunk(string id, int part, string sequence, int start, long bedStart) => new(
            string.Create(CultureInfo.InvariantCulture, $"{id}.concoct_part_{part}"),
            id, part, sequence, start, bedStart, bedStart + sequence.Length);
    }

    /// <summary>
    /// The <c>--bedfile</c> of <c>cut_up_fasta.py</c>: <c>contig, start, end, part id</c>, tab separated, one line per
    /// part (the input of <c>concoct_coverage_table.py</c>). See <see cref="ContigChunk.BedStart"/>.
    /// </summary>
    public static string ToCutUpBed(IEnumerable<ContigChunk> chunks)
    {
        ArgumentNullException.ThrowIfNull(chunks);
        var bed = new StringBuilder();
        foreach (var chunk in chunks)
        {
            bed.Append(CultureInfo.InvariantCulture,
                $"{chunk.OriginalContigId}\t{chunk.BedStart}\t{chunk.BedEnd}\t{chunk.ContigId}\n");
        }

        return bed.ToString();
    }

    /// <summary>
    /// Merges the clustering of cut up contigs back to the original contigs, as CONCOCT's
    /// <c>merge_cutup_clustering.py</c> does: every original contig takes the most frequent cluster of its parts (on a
    /// tie the one seen first). An id without <c>.concoct_part_</c> is its own contig; a repeated part id replaces the
    /// earlier line.
    /// </summary>
    /// <param name="assignments">Cluster of every part, the lines of <c>clustering_gt&lt;L&gt;.csv</c>.</param>
    /// <exception cref="ArgumentNullException">A null argument or contig id.</exception>
    public static CutupClusteringMerge MergeCutupClustering(IEnumerable<ConcoctAssignment> assignments)
    {
        ArgumentNullException.ThrowIfNull(assignments);

        // Both levels keep the insertion order of the Python dictionaries. A null part is the script's integer 0 of an
        // id without a part suffix, which is a different key from the text "0".
        var order = new List<string>();
        var originals = new Dictionary<string, (List<int> Clusters, Dictionary<(bool, string), int> Parts)>(StringComparer.Ordinal);
        foreach (var (contigId, clusterId) in assignments.Select(a => (a.ContigId, a.ClusterId)))
        {
            if (contigId is null)
                throw new ArgumentNullException(nameof(assignments), "A contig id is null.");
            var match = CutupPartName.Match(contigId);
            string original = match.Success ? match.Groups[1].Value : contigId;
            var part = match.Success ? (true, match.Groups[2].Value) : (false, string.Empty);
            if (!originals.TryGetValue(original, out var entry))
            {
                entry = ([], []);
                originals.Add(original, entry);
                order.Add(original);
            }

            if (entry.Parts.TryGetValue(part, out int index))
            {
                entry.Clusters[index] = clusterId;
            }
            else
            {
                entry.Parts.Add(part, entry.Clusters.Count);
                entry.Clusters.Add(clusterId);
            }
        }

        var merged = new List<ConcoctAssignment>(order.Count);
        var conflicts = new List<CutupClusterConflict>();
        foreach (var original in order)
        {
            // GroupBy keeps the order of first appearance and MaxBy the first maximum (Counter.most_common).
            var votes = originals[original].Clusters
                .GroupBy(c => c)
                .Select(g => new CutupClusterVote(g.Key, g.Count()))
                .ToList();
            int chosen = votes.MaxBy(v => v.Parts).ClusterId;
            if (votes.Count > 1)
                conflicts.Add(new CutupClusterConflict(original, votes, chosen));
            merged.Add(new ConcoctAssignment(original, chosen));
        }

        return new CutupClusteringMerge(merged, conflicts);
    }
}
