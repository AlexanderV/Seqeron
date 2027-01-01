namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    #region IDBA-UD contig-graph iteration and LocalAssembler

    /// <summary>One k iteration of the contig-graph pipeline: the contig graph before and after the coverage iteration (<c>graph-k.fa</c>, <c>contig-k.fa</c>), the contigs' k-mer count sums, the corrected contigs and the local contigs of the next step.</summary>
    internal sealed record IdbaTraceStep(
        int K, List<string> Graph, List<string> Contigs, List<long> Counts, List<string>? CorrectedContigs, bool? Valid, List<List<string>> Local);

    /// <summary>
    /// <c>idba_ud.cpp Assemble(HashGraph&amp;)</c> on the unitigs of the hash graph: <c>ContigGraph</c> → <c>RemoveDeadEnd(min_contig)</c> → [<c>RemoveBubble</c>, <c>MergeSimilarPath</c>] →
    /// [<c>RemoveLocalLowCoverage(min_cover, min_contig, 0.1)</c>] → <c>SortVertices</c> (= <c>graph-k.fa</c>) → [<c>IterateLocalCoverage(min_contig, ratio, min_cover, 1e100, 1.1)</c>,
    /// <c>MergeSimilarPath</c>] → <c>SortVertices</c> (= <c>contig-k.fa</c>); <c>min_cover = max(1, k == mink ? min_count : min_support)</c>,
    /// <c>ratio = max(k &lt; maxk ? 0.5 : 0.2, 2 / expected_coverage)</c>.
    /// </summary>
    private static (List<string> Graph, List<string> Contigs, List<long> Counts) IdbaAssembleStage(
        List<IdbaUnitigRecord> records, double expectedCoverage, int k, int maxK, bool first, int minCount, int minSupport, int minContig, IdbaContigGraphOptions cg)
    {
        double minCover = Math.Max(1, first ? minCount : minSupport);
        var contigs = records.Select(r => r.Contig).ToList();
        var infos = records.Select(r => new IdbaCgInfo { KmerSize = k, KmerCount = r.Counts.Sum(c => (long)c), Counts = r.Counts.ToList(), In = r.In, Out = r.Out }).ToList();
        var g = new IdbaContigGraph(k, contigs, infos);
        g.RemoveDeadEnd(minContig);
        if (cg.Bubble)
        {
            g.RemoveBubble();
            g.MergeSimilarPath();
        }

        if (cg.Coverage)
            g.RemoveLocalLowCoverage(minCover, minContig, 0.1);
        g.SortVertices();
        var graph = g.GetContigs().Contigs;
        if (cg.Coverage)
        {
            double ratio = k < maxK ? 0.5 : 0.2;
            double r2 = 2.0 / expectedCoverage;
            if (ratio < r2)
                ratio = r2;
            g.IterateLocalCoverage(minContig, ratio, minCover, 1e100, 1.1);
            g.MergeSimilarPath();
        }

        g.SortVertices();
        var (c, i) = g.GetContigs();
        return (graph, c, i.Select(x => x.KmerCount).ToList());
    }

    /// <summary>The contig graph of <c>idba_ud.cpp Assemble</c> before any cleaning: <c>BuildHashGraph</c> unitigs of the (folded) reads as <c>ContigGraph</c> vertices (test and stage-level entry).</summary>
    internal static IdbaContigGraph IdbaFirstContigGraph(IReadOnlyList<string> foldedReads, int k, int minCount)
    {
        var records = IdbaBuildHashGraphRecords(foldedReads, k, minCount, out _);
        return new IdbaContigGraph(k, records.Select(r => r.Contig).ToList(),
            records.Select(r => new IdbaCgInfo { KmerSize = k, KmerCount = r.Counts.Sum(c => (long)c), Counts = r.Counts.ToList(), In = r.In, Out = r.Out }).ToList());
    }

    /// <summary><c>Histgram::percentile(p)</c> (<c>unsigned half = size() * p</c>; gcc/x86-64 truncates through int64 and keeps the low 32 bits, so a negative p ≤ −1/size gives a huge half and 0 is returned).</summary>
    internal static int IdbaPercentile(IReadOnlyCollection<int> counts, double p)
    {
        double x = counts.Count * p;
        uint half = double.IsNaN(x) ? 0u : unchecked((uint)(long)x);
        uint sum = 0;
        foreach (var group in counts.GroupBy(c => c).OrderBy(g => g.Key))
        {
            sum += (uint)group.Count();
            if (sum > half)
                return group.Key;
        }

        return 0;
    }

    private static int IdbaMatch(string a, string b)
    {
        int m = 0;
        for (int i = 0; i < a.Length && i < b.Length; i++)
            if (a[i] == b[i])
                m++;
        return m;
    }

    /// <summary>
    /// <c>LocalAssembler::IterativeAssemble</c>: for k = inner_mink, +inner_step, … ≤ min(new k, read length) the k-mers of the selected mate reads (counted) and of the contig tail
    /// (counted) and of the previous round's contigs (uncounted) form a hash graph that is assembled into unitigs and cleaned by <c>RemoveDeadEnd(2k)</c>, <c>RemoveBubble</c>,
    /// <c>IterateCoverage(2k, 1, threshold)</c> where the threshold is the (1 − local range / #vertices) percentile of the read k-mer counts; stops when one contig is left.
    /// Contigs longer than min_contig are returned.
    /// </summary>
    private static List<string> IdbaIterativeAssemble(
        List<string> reads, string tail, int maxK, int readLength, double localRange, int minContig, IdbaContigGraphOptions cg)
    {
        var contigs = new List<string>();
        // one HashGraph for all k (clear() keeps the bucket count, which fixes the unitig order)
        var hg = new IdbaHashGraph(cg.InnerMinK);
        hg.Reserve((long)(localRange * 4));
        for (int kk = cg.InnerMinK; kk <= Math.Min(maxK, readLength); kk += cg.InnerStep)
        {
            hg.SetKmerSize(kk);
            hg.Clear();
            foreach (string r in reads)
                hg.InsertKmers(r, counted: true);
            int nv = (int)hg.Size;
            int threshold = nv == 0 ? 0 : IdbaPercentile(hg.Counts(), 1 - 1.0 * localRange / nv);
            hg.InsertKmers(tail, counted: true);
            foreach (string c in contigs)
                hg.InsertKmers(c, counted: false);
            var records = hg.Assemble();
            var g = new IdbaContigGraph(kk, records.Select(r => r.Contig).ToList(),
                records.Select(r => new IdbaCgInfo { KmerSize = kk, KmerCount = r.Counts.Sum(c => (long)c), Counts = r.Counts.ToList(), In = r.In, Out = r.Out }).ToList());
            g.RemoveDeadEnd(kk * 2);
            g.RemoveBubble();
            g.IterateCoverage(kk * 2, 1, threshold);
            contigs = g.Assemble().Contigs;
            if (contigs.Count == 1)
                break;
        }

        return contigs.Where(c => c.Length > minContig).ToList();
    }

    /// <summary>
    /// <c>idba_ud.cpp LocalAssembly</c> + <c>LocalAssembler</c> (<c>assembly/local_assembler.cpp</c>, opened as text), single-threaded. Every read with a unique alignment whose
    /// reference start lies within the local range of a contig end (<c>AddReadByHashAlignerRecord</c>: <c>ref_from ≥ ref_length − local_range</c>, local range =
    /// min(2·median, median + 3·sd) of the insert size) contributes its <b>mate</b> (read id xor 1) to that end (forward alignments to the out end, reverse ones to the in end,
    /// keyed by <c>(ref_length − ref_from) &lt;&lt; 4 | mismatches</c>). Per contig (≥ min_contig) and strand, when more than ⌊median / read length⌋ mates were collected, at most three per
    /// key in sorted order are assembled by <see cref="IdbaIterativeAssemble"/> against the first ⌊local range⌋ bases of the (strand-oriented) contig. The local contigs of a strand are
    /// returned as pieces; a piece of at least the tail length whose last tail-length bases match the tail in ≥ 95 % (also after a reverse complement, which stays applied to the piece)
    /// ends the extension search as in the reference (the extended contigs themselves are not an output of idba_ud).
    /// </summary>
    private static List<List<string>> IdbaLocalAssembly(
        string[] reads, IReadOnlyList<string> contigsIn, IdbaAlignment?[] alignments, int newK, int minContig, IdbaContigGraphOptions cg,
        double median, double sd, int readLength)
    {
        double localRange = Math.Min(median * 2, median + 3 * sd);
        int n = contigsIn.Count;
        var inReads = new List<ulong>[n];
        var outReads = new List<ulong>[n];
        for (int i = 0; i < n; i++)
        {
            inReads[i] = new List<ulong>();
            outReads[i] = new List<ulong>();
        }

        for (int idx = 0; idx < alignments.Length; idx++)
        {
            if (alignments[idx] is not { } rec || (idx ^ 1) >= reads.Length)
                continue;
            if (rec.RefFrom >= rec.ContigLength - localRange)
            {
                int offset = ((rec.ContigLength - rec.RefFrom) << 4) | (reads[idx].Length - rec.MatchLength);
                ulong val = ((ulong)offset << 32) | (uint)(idx ^ 1);
                (rec.IsReverse ? inReads : outReads)[rec.ContigId].Add(val);
            }
        }

        var contigs = contigsIn.ToArray();
        var result = new List<List<string>>(2 * n);
        for (int i = 0; i < 2 * n; i++)
            result.Add(new List<string>());
        int minNumReads = (int)(median / readLength);
        for (int i = 0; i < n; i++)
        {
            if (contigs[i].Length < minContig)
                continue;
            for (int strand = 0; strand < 2; strand++)
            {
                var localReads = strand == 0 ? inReads[i] : outReads[i];
                var oneRound = new List<string>();
                if (localReads.Count > minNumReads)
                {
                    localReads.Sort();
                    var selected = new List<string>();
                    int last = -1, count = 0;
                    foreach (ulong val in localReads)
                    {
                        int off = (int)(val >> 36);
                        count = off == last ? count + 1 : 1;
                        last = off;
                        if (count <= 3)
                            selected.Add(reads[(int)(val & 0xFFFFFFFFUL)]);
                    }

                    string tail = contigs[i];
                    if (tail.Length > localRange)
                        tail = tail.Substring(0, (int)localRange);
                    oneRound = IdbaIterativeAssemble(selected, tail, newK, readLength, localRange, minContig, cg);
                }

                string prefix = contigs[i];
                if (prefix.Length > localRange)
                    prefix = prefix.Substring(0, (int)localRange);
                for (int j = 0; j < oneRound.Count; j++)
                {
                    if (oneRound[j].Length < prefix.Length)
                        continue;
                    int m = IdbaMatch(prefix, oneRound[j].Substring(oneRound[j].Length - prefix.Length));
                    if (m < prefix.Length * 0.95)
                    {
                        oneRound[j] = ReverseComplement(oneRound[j]);
                        m = IdbaMatch(prefix, oneRound[j].Substring(oneRound[j].Length - prefix.Length));
                    }

                    if (m >= prefix.Length * 0.95)
                        break;
                }

                result[2 * i + strand] = oneRound;
                contigs[i] = ReverseComplement(contigs[i]);
            }
        }

        return result;
    }

    /// <summary>
    /// The <c>idba_ud</c> main loop with the contig graph (<c>Assemble</c> per k) and the <c>LocalAssembler</c>: first k = <c>BuildHashGraph</c>, later k = <c>Iterate</c> (hash graph of the previous
    /// contigs + local contigs + the pre-coverage graph contigs), between the iterations <c>AlignReads</c> (once, on the contigs of the iteration), <c>EstimateDistance</c>, <c>CorrectReads</c> and
    /// <c>LocalAssembly</c> (skipped when the insert distance is invalid).
    /// </summary>
    internal static (List<string> Contigs, List<IdbaTraceStep> Trace) AssembleIdbaContigGraphMultiK(
        IReadOnlyList<string> folded, IReadOnlyList<int> ks, int minContig, int minSupport, int minCount, bool correct,
        IdbaCorrectionOptions? correctionOptions, IdbaContigGraphOptions cg, IReadOnlyList<string>? longReads = null)
    {
        var o = correctionOptions ?? new IdbaCorrectionOptions();
        var reads = folded.ToArray();
        // long reads (idba_ud -l and --read_level_2..5): k-mer sources of every hash graph, never aligned or corrected
        var longs = longReads == null ? Array.Empty<string>() : longReads.Select(IdbaLongRead).ToArray();
        string[] GraphReads() => longs.Length == 0 ? reads : reads.Concat(longs).ToArray();
        int readLength = reads.Length == 0 ? 0 : reads.Select(r => r.Length).Order().ElementAt(reads.Length / 2);
        var contigs = new List<string>();
        var graph = new List<string>();
        var extra = new List<string>();
        var trace = new List<IdbaTraceStep>();
        if (cg.PreCorrection && correct)
        {
            // idba_ud.cpp: kmer_size = (maxk + mink) / 2; BuildHashGraph(kmer_size); AlignReads; CorrectReads(kmer_size)
            int preK = (ks[^1] + ks[0]) / 2;
            var preRecords = IdbaBuildHashGraphRecords(GraphReads(), preK, minCount, out double preExpected);
            var (_, preContigs, _) = IdbaAssembleStage(preRecords, preExpected, preK, ks[^1], preK == ks[0], minCount, minSupport, minContig, cg);
            var fpre = preContigs.ToArray();
            reads = CorrectReadsIdbaCore(reads, fpre, AlignReadsIdba(reads, fpre, minContig, o), o).Reads.ToArray();
        }

        int oldK = 0;
        for (int idx = 0; idx < ks.Count; idx++)
        {
            int k = ks[idx];
            List<IdbaUnitigRecord> records;
            double expected;
            if (idx == 0)
                records = IdbaBuildHashGraphRecords(GraphReads(), k, minCount, out expected);
            else
                records = IdbaIterateHashGraphRecords(
                    GraphReads(), contigs.Concat(extra).Concat(graph).ToList(), contigs.Sum(c => (long)c.Length), oldK, k, minSupport, out expected);
            List<long> counts;
            (graph, contigs, counts) = IdbaAssembleStage(records, expected, k, ks[^1], idx == 0, minCount, minSupport, minContig, cg);
            var step = new IdbaTraceStep(k, graph.ToList(), contigs.ToList(), counts, null, null, new List<List<string>>());
            if (idx < ks.Count - 1)
            {
                var fc = contigs.ToArray();
                var alignments = AlignReadsIdba(reads, fc, minContig, o);
                var insert = IdbaInsertDistanceFromAlignments(reads, alignments);
                if (correct)
                {
                    var res = CorrectReadsIdbaCore(reads, fc, alignments, o);
                    reads = res.Reads.ToArray();
                    contigs = res.Contigs.ToList();
                }

                extra = new List<string>();
                var local = new List<List<string>>();
                if (insert.IsValid && cg.LocalAssembly)
                {
                    local = IdbaLocalAssembly(reads, contigs, alignments, ks[idx + 1], minContig, cg, insert.Mean, insert.StdDev, readLength);
                    extra = local.SelectMany(p => p).ToList();
                }

                step = step with { CorrectedContigs = contigs.ToList(), Valid = insert.IsValid, Local = local };
            }

            trace.Add(step);
            oldK = k;
        }

        return (contigs.Where(c => c.Length >= minContig).ToList(), trace);
    }

    #endregion
}
