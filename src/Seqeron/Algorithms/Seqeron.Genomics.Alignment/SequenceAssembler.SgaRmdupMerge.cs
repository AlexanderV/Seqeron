using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>A read written by <see cref="SequenceAssembler.SgaRmdup"/>.</summary>
/// <param name="Id">Read identifier of the input.</param>
/// <param name="Sequence">Read sequence (upper case).</param>
/// <param name="Rank">Index of the read in the input.</param>
/// <param name="NumDuplicates">Number of index reads the read was matched to, itself included (the <c>NumDuplicates=</c> header of the program).</param>
public sealed record SgaRmdupRead(string Id, string Sequence, int Rank, int NumDuplicates);

/// <summary>Result of <see cref="SequenceAssembler.SgaRmdup"/>.</summary>
/// <param name="Reads">Reads kept, in input order (the <c>.rmdup.fa</c> file).</param>
/// <param name="Duplicates">Reads removed, in input order (the <c>.rmdup.dups.fa</c> file).</param>
/// <param name="SubstringRemoved">Reads removed because they lie inside another read.</param>
/// <param name="IdenticalRemoved">Reads removed as full-length duplicates of another read (either strand).</param>
/// <param name="Fasta">Text of the <c>.rmdup.fa</c> file.</param>
/// <param name="DuplicateFasta">Text of the <c>.rmdup.dups.fa</c> file.</param>
public sealed record SgaRmdupResult(
    IReadOnlyList<SgaRmdupRead> Reads, IReadOnlyList<SgaRmdupRead> Duplicates, int SubstringRemoved, int IdenticalRemoved, string Fasta, string DuplicateFasta);

/// <summary>Result of <see cref="SequenceAssembler.SgaFmMerge"/>.</summary>
/// <param name="Sequences">Merged sequences in output order (<c>merged-0</c>, <c>merged-1</c>, ...).</param>
/// <param name="Fasta">Text of the <c>.merged.fa</c> file.</param>
/// <param name="ReadCount">Reads processed.</param>
public sealed record SgaFmMergeResult(IReadOnlyList<string> Sequences, string Fasta, int ReadCount);

public static partial class SequenceAssembler
{
    #region sga rmdup / sga fm-merge

    private static string[] SgaValidateReads(IReadOnlyList<SgaRead> reads, string paramName)
    {
        if (reads is null)
            throw new ArgumentNullException(paramName);
        var seqs = new string[reads.Count];
        for (int i = 0; i < reads.Count; i++)
        {
            var r = reads[i];
            if (r.Id is null || r.Sequence is null)
                throw new ArgumentException($"Read {i} has a null id or sequence.", paramName);
            if (r.Sequence.Length == 0)
                throw new ArgumentException($"Read {i} is empty.", paramName);
            seqs[i] = Infrastructure.SequenceCase.ToUpperAscii(r.Sequence);
            foreach (char c in seqs[i])
                if (c is not ('A' or 'C' or 'G' or 'T'))
                    throw new ArgumentException($"Read '{r.Id}' contains '{c}': sga works on A, C, G, T reads (run sga preprocess first).", paramName);
        }

        return seqs;
    }

    /// <summary>
    /// <c>sga rmdup</c> (SGA 0.10.15, <c>SGA/rmdup.cpp</c>, <c>OverlapAlgorithm::alignReadDuplicate</c>): every read is aligned over its full length to the FM-index of the read set
    /// (both strands, with <paramref name="errorRate"/> mismatches, <c>-e</c>). A read that lies inside a longer read is removed (<c>isSubstring</c>); a read that matches another read over its whole length is
    /// removed when the other read comes first in SGA's order, which compares the decimal indices as strings (so read 10 comes before read 2).
    /// </summary>
    /// <param name="reads">Reads in file order (A, C, G, T only, either case).</param>
    /// <param name="errorRate"><c>-e</c>: fraction of mismatches allowed between duplicates (0 = exact, the default).</param>
    /// <exception cref="ArgumentException">A read is null, empty or contains a base other than A, C, G, T.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="errorRate"/> is outside [0, 1).</exception>
    public static SgaRmdupResult SgaRmdup(IReadOnlyList<SgaRead> reads, double errorRate = 0.0)
    {
        var seqs = SgaValidateReads(reads, nameof(reads));
        if (double.IsNaN(errorRate) || errorRate < 0 || errorRate >= 1)
            throw new ArgumentOutOfRangeException(nameof(errorRate), errorRate, "The error rate must be in [0, 1).");

        var kept = new List<SgaRmdupRead>();
        var removed = new List<SgaRmdupRead>();
        var fasta = new StringBuilder();
        var dups = new StringBuilder();
        int substring = 0, identical = 0;
        if (seqs.Length > 0)
        {
            var index = new ReadFmIndex(seqs);
            var working = new List<FmBlock>();
            var contain = new List<FmBlock>();
            for (int q = 0; q < seqs.Length; q++)
            {
                int[] w = FmCodes(seqs[q]);
                var comp = new int[w.Length];
                for (int i = 0; i < w.Length; i++)
                    comp[i] = FmComplement(w[i]);
                working.Clear();
                contain.Clear();
                bool isSubstring = false;
                FmFindOverlapBlocksInexact(w, index.Forward, index.Reverse, false, false, false, w.Length, errorRate, 0, 0, -1, working, contain, ref isSubstring);
                FmFindOverlapBlocksInexact(comp, index.Reverse, index.Forward, false, true, true, w.Length, errorRate, 0, 0, -1, working, contain, ref isSubstring);

                int copies = 0;
                bool contained = false;
                string qid = q.ToString(CultureInfo.InvariantCulture);
                foreach (var b in contain)
                {
                    var primary = b.TargetRev ? index.Reverse : index.Forward;
                    for (int k = b.Ranges.L.Lo; k <= b.Ranges.L.Hi; k++)
                    {
                        copies++;
                        int t = primary.ReadOfRank(k);
                        if (t != q && !b.QueryRev && string.CompareOrdinal(qid, t.ToString(CultureInfo.InvariantCulture)) > 0)
                            contained = true;
                    }
                }

                if (isSubstring)
                {
                    substring++;
                    contained = true;
                }
                else if (contained)
                {
                    identical++;
                }

                var read = new SgaRmdupRead(reads[q].Id, seqs[q], q, copies);
                string meta = " " + read.Id + " NumDuplicates=" + copies.ToString(CultureInfo.InvariantCulture);
                if (contained)
                {
                    removed.Add(read);
                    dups.Append('>').Append(read.Id).Append(",seqrank=").Append(qid).Append(meta).Append('\n').Append(read.Sequence).Append('\n');
                }
                else
                {
                    kept.Add(read);
                    fasta.Append('>').Append(read.Id).Append(meta).Append('\n').Append(read.Sequence).Append('\n');
                }
            }
        }

        return new SgaRmdupResult(kept, removed, substring, identical, fasta.ToString(), dups.ToString());
    }

    /// <summary>
    /// <c>sga fm-merge</c> (SGA 0.10.15, <c>SGA/fm-merge.cpp</c>, <c>Algorithm/FMMergeProcess.cpp</c>): for every read not used yet, the reads that can be joined to it unambiguously (one irreducible overlap in the
    /// direction of the join, both ways) are collected with the FM-index overlapper, the small string graph is simplified and its vertex sequences are written as <c>merged-N</c>.
    /// As the program states, run <c>sga filter</c> before it and <c>sga rmdup</c> after it: a substring read makes the irreducible-overlap search stop.
    /// </summary>
    /// <param name="reads">Reads in file order (A, C, G, T only, either case).</param>
    /// <param name="minOverlap"><c>-m</c> (default 45).</param>
    /// <exception cref="ArgumentException">A read is null, empty or contains a base other than A, C, G, T.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="minOverlap"/> &lt; 2.</exception>
    /// <exception cref="InvalidOperationException">A substring read is met during the irreducible-overlap search (the program asserts).</exception>
    public static SgaFmMergeResult SgaFmMerge(IReadOnlyList<SgaRead> reads, int minOverlap = 45)
    {
        var seqs = SgaValidateReads(reads, nameof(reads));
        ArgumentOutOfRangeException.ThrowIfLessThan(minOverlap, 2);
        var merged = new List<string>();
        var fasta = new StringBuilder();
        if (seqs.Length > 0)
        {
            var index = new ReadFmIndex(seqs);
            var marked = new bool[seqs.Length];
            var overlapCache = new Dictionary<string, List<FmBlock>>(StringComparer.Ordinal);
            foreach (string read in seqs)
                SgaFmMergeRead(index, read, minOverlap, marked, overlapCache, merged, fasta);
        }

        return new SgaFmMergeResult(merged, fasta.ToString(), seqs.Length);
    }

    /// <summary><c>OverlapAlgorithm::overlapRead</c> (exact, irreducible) without the containment blocks (<c>removeContainmentBlocks</c>).</summary>
    private static List<FmBlock> SgaFmMergeOverlaps(ReadFmIndex index, string seq, int minOverlap, Dictionary<string, List<FmBlock>> cache)
    {
        if (cache.TryGetValue(seq, out var cached))
            return cached;
        List<FmBlock> blocks;
        if (seq.Length < minOverlap)
        {
            blocks = new List<FmBlock>();
        }
        else
        {
            bool isSubstring = false;
            blocks = FmOverlapReadExact(FmCodes(seq), index.Forward, index.Reverse, minOverlap, irreducible: true, bothStrands: true, ref isSubstring);
            blocks.RemoveAll(b => b.OverlapLen == seq.Length);
        }

        cache[seq] = blocks;
        return blocks;
    }

    /// <summary><c>OverlapBlock::getFullString</c> of an exact block: the whole target read in the frame of the query.</summary>
    private static string SgaBlockFullString(FmBlock block, string original)
    {
        var history = new StringBuilder(block.Forward.Count);
        foreach (var (_, code) in block.Forward)
            history.Append("$ACGT"[code]);
        string overlap = block.QueryRev ? original[..block.OverlapLen] : original[^block.OverlapLen..];
        string full;
        if (!block.QueryRev)
        {
            full = overlap + history;
        }
        else
        {
            var reversed = history.ToString().ToCharArray();
            Array.Reverse(reversed);
            full = new string(reversed) + overlap;
        }

        return block.QueryRev != block.TargetRev ? ReverseComplement(full) : full;
    }

    private static void SgaFmMergeRead(ReadFmIndex index, string read, int minOverlap, bool[] marked, Dictionary<string, List<FmBlock>> cache, List<string> merged, StringBuilder fasta)
    {
        // findInterval + updateInterval('$'): the rows of the '$' block that stand for the copies of this read
        var iv = new FmIv();
        int[] codes = FmCodes(read);
        FmInitInterval(ref iv, codes[^1], index.Forward);
        for (int j = codes.Length - 2; j >= 0 && iv.IsValid; j--)
            FmUpdateInterval(ref iv, codes[j], index.Forward);
        FmUpdateInterval(ref iv, 0, index.Forward);
        for (int i = iv.Lo; i <= iv.Hi; i++)
            if (marked[i])
                return;

        var graph = new SgaGraph(new SgaGraphOptions(MinOverlap: minOverlap, HasContainmentHeader: false));
        string rootId = "IDX-" + iv.Lo.ToString(CultureInfo.InvariantCulture);
        graph.AddVertex(new SgaVertexInput(rootId, read));
        var used = new List<(int Lo, int Hi)> { (iv.Lo, iv.Hi) };
        var queue = new Queue<(SgaVertex Vertex, SgaEdge Edge, int Lo, int Hi)>();

        graph.FmMergeAddCandidates(graph.Vertex(rootId)!, null, SgaFmMergeOverlaps(index, read, minOverlap, cache), queue);
        while (queue.Count > 0)
        {
            var (vertex, edge, lo, hi) = queue.Dequeue();
            var blocks = SgaFmMergeOverlaps(index, vertex.Seq, minOverlap, cache);
            bool mergeDir = edge.Twin.Antisense;
            int count = 0;
            foreach (var b in blocks)
                if (b.QueryRev == mergeDir)
                    count++;
            if (count == 0)
                throw new InvalidOperationException("SGA assertion mergeDirCount > 0 failed (FMMergeProcess::checkCandidate).");
            if (count == 1)
            {
                graph.FmMergeAddCandidates(vertex, edge, blocks, queue);
                used.Add((lo, hi));
            }
            else
            {
                vertex.Color = SgColor.Black;
            }
        }

        graph.FmMergeFinish();

        int lowest = int.MaxValue;
        foreach (var (lo, _) in used)
            lowest = Math.Min(lowest, lo);
        if (marked[lowest])
            return;
        foreach (var (lo, hi) in used)
            for (int i = lo; i <= hi; i++)
                marked[i] = true;

        foreach (var (_, seq, _) in graph.Contigs())
        {
            fasta.Append(">merged-").Append(merged.Count.ToString(CultureInfo.InvariantCulture)).Append('\n').Append(seq).Append('\n');
            merged.Add(seq);
        }
    }

    private sealed partial class SgaGraph
    {
        public SgaVertex? Vertex(string id) => Get(id);

        /// <summary><c>FMMergeProcess::addCandidates</c>: a direction with exactly one block gives a new candidate vertex (not back towards the vertex it came from).</summary>
        public void FmMergeAddCandidates(SgaVertex x, SgaEdge? edgeToX, List<FmBlock> blocks, Queue<(SgaVertex, SgaEdge, int, int)> queue)
        {
            int numAnti = 0, numSense = 0;
            foreach (var b in blocks)
            {
                if (b.QueryRev)
                    numAnti++;
                else
                    numSense++;
            }

            foreach (var block in blocks)
            {
                bool antisense = block.QueryRev;
                if ((antisense ? numAnti : numSense) != 1)
                    continue;
                if (edgeToX != null && edgeToX.Twin.Antisense == antisense)
                    continue;

                var canonical = block.TargetRev ? block.Ranges.R : block.Ranges.L;
                string id = "IDX-" + canonical.Lo.ToString(CultureInfo.InvariantCulture);
                string seq = SgaBlockFullString(block, x.Seq);
                int ovl = block.OverlapLen;
                var c0 = new SgaCoord(x.Seq.Length - ovl, x.Seq.Length - 1, x.Seq.Length);
                var c1 = new SgaCoord(0, ovl - 1, seq.Length);
                if (block.QueryRev)
                    c0.Flip();
                if (block.TargetRev)
                    c1.Flip();
                var overlap = new SgaOverlap(x.Id, id, new SgaMatch(c0, c1, block.QueryRev != block.TargetRev, 0));

                var y = Get(id);
                if (y == null)
                {
                    AddVertex(new SgaVertexInput(id, seq));
                    y = Get(id)!;
                }

                var desc = OverlapToEdgeDesc(y, overlap);
                bool has = false;
                foreach (var e in x.Edges)
                    has |= e.Desc.SameAs(desc);
                if (has)
                    continue;

                int before = x.Edges.Count;
                CreateEdgesFromOverlap(overlap, false, int.MaxValue);
                if (x.Edges.Count > before)
                    queue.Enqueue((y, x.Edges[before], canonical.Lo, canonical.Hi));
            }
        }

        /// <summary><c>sweepVertices(GC_RED)</c> of the rejected candidates, <c>SGDuplicateVisitor</c>, <c>simplify</c>.</summary>
        public void FmMergeFinish()
        {
            SweepVertices();
            DuplicateVisitor();
            Simplify();
        }
    }

    #endregion
}
