using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Analysis;

/// <summary>
/// Long database records in the BLASTN search, a port of NCBI BLAST+ (public domain): the merge of the HSP lists of
/// successive subject chunks (<c>Blast_HSPListsMerge</c>, <c>s_BlastMergeTwoHSPs</c> in <c>blast_hits.c</c>).
/// </summary>
public static partial class ComparativeGenomics
{
    /// <summary><c>MAX_DBSEQ_LEN</c> (<c>blast_gapalign.h</c>): the longest subject piece searched at once.</summary>
    private const int BlastnMaxSubjectChunk = 5_000_000;

    /// <summary><c>DBSEQ_CHUNK_OVERLAP</c> (<c>blast_hits.h</c>).</summary>
    private const int BlastnChunkOverlap = 100;

    /// <summary><c>OVERLAP_DIAG_CLOSE</c> (<c>blast_hits.c</c>): HSPs of two chunks this close in diagonal merge.</summary>
    private const int BlastnMergeDiagonalDistance = 10;

    /// <summary>
    /// An HSP before the traceback: the preliminary gapped alignment (in an ungapped search the ungapped segment) and
    /// the point the traceback starts from.
    /// </summary>
    private readonly record struct BlastnCandidate(BlastnExtent Extent, int QueryAnchor, int SubjectAnchor)
    {
        /// <summary>The same HSP in the coordinates of the record, for a chunk starting at <paramref name="offset"/>.</summary>
        public BlastnCandidate Shift(int offset) => new(
            Extent with { SubjectStart = Extent.SubjectStart + offset, SubjectEnd = Extent.SubjectEnd + offset },
            QueryAnchor, SubjectAnchor + offset);
    }

    /// <summary>The order of <c>ScoreCompareHSPs</c>.</summary>
    private static List<BlastnCandidate> SortBlastnCandidates(IEnumerable<BlastnCandidate> candidates) => candidates
        .OrderByDescending(h => h.Extent.Score)
        .ThenBy(h => h.Extent.SubjectStart).ThenByDescending(h => h.Extent.SubjectEnd)
        .ThenBy(h => h.Extent.QueryStart).ThenByDescending(h => h.Extent.QueryEnd)
        .ToList();

    /// <summary>
    /// Adds the HSPs of the chunk starting at <paramref name="chunkStart"/> to those of the chunks before it (one
    /// query strand): an HSP of each side reaching into the overlap, on close diagonals and with one end of the new one
    /// inside the old one, become one.
    /// </summary>
    private static List<BlastnCandidate> MergeBlastnChunk(
        List<BlastnCandidate> combined, List<BlastnCandidate> added, int chunkStart, bool gapped)
    {
        if (added.Count == 0)
            return combined;
        if (combined.Count == 0)
            return added;

        var overlapping = Enumerable.Range(0, added.Count)
            .Where(j => added[j].Extent.SubjectStart < chunkStart + BlastnChunkOverlap)
            .ToList();
        var merged = new bool[added.Count];
        for (int i = 0; i < combined.Count; i++)
        {
            if (combined[i].Extent.SubjectEnd <= chunkStart)
                continue;

            foreach (int j in overlapping)
            {
                var first = combined[i].Extent;
                var second = added[j].Extent;
                int endDiagonal = first.QueryEnd - first.SubjectEnd;
                int startDiagonal = second.QueryStart - second.SubjectStart;
                if (!merged[j] && Math.Abs(endDiagonal - startDiagonal) < BlastnMergeDiagonalDistance
                    && TryMergeBlastnCandidates(combined[i], added[j], gapped, out var joined))
                {
                    combined[i] = joined;
                    merged[j] = true;
                }
            }
        }

        return SortBlastnCandidates(combined.Concat(added.Where((_, j) => !merged[j])));
    }

    /// <summary>
    /// <c>s_BlastMergeTwoHSPs</c>: the union of the two extents, with the better traceback start and the larger of the
    /// two scores and the score density times the merged query length. Ungapped HSPs merge on one diagonal only.
    /// </summary>
    private static bool TryMergeBlastnCandidates(
        BlastnCandidate first, BlastnCandidate second, bool gapped, out BlastnCandidate merged)
    {
        var a = first.Extent;
        var b = second.Extent;
        merged = first;
        if (!gapped && a.SubjectStart - b.SubjectStart - a.QueryStart + b.QueryStart != 0)
            return false;

        bool Contains(int query, int subject) =>
            a.QueryStart <= query && a.QueryEnd >= query && a.SubjectStart <= subject && a.SubjectEnd >= subject;
        if (!Contains(b.QueryStart, b.SubjectStart) && !Contains(b.QueryEnd, b.SubjectEnd))
            return false;

        double density = (a.Score + b.Score) * 1.0 / (a.QueryEnd - a.QueryStart + (b.QueryEnd - b.QueryStart));
        var best = b.Score > a.Score ? second : first;
        int queryStart = Math.Min(a.QueryStart, b.QueryStart), queryEnd = Math.Max(a.QueryEnd, b.QueryEnd);
        var extent = new BlastnExtent(
            Math.Max((int)(density * (queryEnd - queryStart)), best.Extent.Score),
            queryStart, queryEnd,
            Math.Min(a.SubjectStart, b.SubjectStart), Math.Max(a.SubjectEnd, b.SubjectEnd));
        merged = best with { Extent = extent };
        return true;
    }
}
