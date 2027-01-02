using System.Globalization;
using System.Text;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Chromosome;

// MUMmer 4 show-snps (src/tigr/show-snps.cc FindSNPs / CheckSNPs / PrintHuman / PrintTabular, include/mummer/delta.hh SNP_t,
// src/tigr/delta.cc DeltaGraph_t::build): decodes the delta-encoded alignments of nucmer into per-base SNP / insertion /
// deletion records with the sort order, the [BUFF] / [DIST] distances, the [R] / [Q] multiple-coverage counters and the
// surrounding context, and prints them in the two text layouts of the tool. QUAST (quast_4.6.3 align_contigs.py:255
// `show-snps -S -T -H`; contigs_analyzer.py SNP loading) and dnadiff (`show-snps -rlTHC`) consume exactly these records.
public static partial class GenomeAssemblyAnalyzer
{
    #region show-snps

    /// <summary>Largest <see cref="ShowSnpsOptions.Context"/>: the context is built and padded symbol by symbol, <c>2·context + 1</c> per row.</summary>
    private const int MaxShowSnpsContext = 1 << 20;

    /// <summary>
    /// <c>show-snps</c> options (flags of <c>show-snps.cc</c> <c>ParseArgs</c>): defaults = no flag (sorted by reference as with
    /// <c>-r</c>, conflicts and indels reported, no context, header printed, human layout).
    /// </summary>
    public sealed record ShowSnpsOptions
    {
        /// <summary><c>-q</c>: sort by query id and query position (and compute [BUFF] on the query); default (and <c>-r</c>) sorts by reference.</summary>
        public bool SortByQuery { get; init; }
        /// <summary><c>-C</c>: report only SNPs of unique alignment regions (both [R] and [Q] counters 0) and drop the [R]/[Q] columns.</summary>
        public bool OmitAmbiguous { get; init; }
        /// <summary><c>-I</c>: do not report indels.</summary>
        public bool OmitIndels { get; init; }
        /// <summary><c>-x</c>: characters of surrounding context on each side (0..1048576).</summary>
        public int Context { get; init; }
        /// <summary><c>-l</c>: print the sequence lengths ([LEN R] [LEN Q]).</summary>
        public bool ShowLength { get; init; }
        /// <summary><c>-T</c>: tab-delimited layout.</summary>
        public bool Tabular { get; init; }
        /// <summary><c>-H</c>: do not print the header (default prints it).</summary>
        public bool NoHeader { get; init; }
        /// <summary>
        /// The delta file is a PROMER delta (<c>graph.datatype == PROMER_DATA</c>): the alignment coordinates are nucleotide coordinates of a reading frame, the
        /// deltas count amino acids, and the records are the amino acid differences of the translated frames (<see cref="PromerTranslate"/>; no IUPAC
        /// compatibility rule); [P1] / [P2] are nucleotide positions of the codon start (<c>Norm</c>), [FRM] is 1..3 / -1..-3.
        /// </summary>
        public bool Promer { get; init; }
    }

    /// <summary>
    /// One <c>show-snps</c> record (<c>SNP_t</c>): a substitution, or an indel when one base is <c>'.'</c>.
    /// Positions are 1-based forward-strand coordinates of the original sequences.
    /// </summary>
    /// <param name="Reference">Reference record id (tag column).</param>
    /// <param name="Query">Query record id.</param>
    /// <param name="ReferencePosition">[P1] (<c>pR</c>).</param>
    /// <param name="ReferenceBase">[SUB] reference symbol (upper case); <c>'.'</c> = insertion in the query.</param>
    /// <param name="QueryBase">[SUB] query symbol; <c>'.'</c> = deletion in the query.</param>
    /// <param name="QueryPosition">[P2] (<c>pQ</c>).</param>
    /// <param name="Buffer">[BUFF]: distance to the nearest other event or alignment end in the sorted sequence (<c>buff</c>).</param>
    /// <param name="Distance">[DIST]: distance to the nearest sequence end.</param>
    /// <param name="ConflictReference">[R]: number of other alignments covering the reference position (<c>conR</c>; −1 when the position is outside the sequence).</param>
    /// <param name="ConflictQuery">[Q]: same for the query.</param>
    /// <param name="ReferenceLength">[LEN R].</param>
    /// <param name="QueryLength">[LEN Q].</param>
    /// <param name="ContextReference">[CTX R] (2·context+1 symbols for a substitution, 2·context+1 around an indel, <c>'-'</c> beyond a sequence end).</param>
    /// <param name="ContextQuery">[CTX Q].</param>
    /// <param name="FrameReference">[FRM] reference frame: 1 forward, −1 reverse-complemented alignment.</param>
    /// <param name="FrameQuery">[FRM] query frame.</param>
    public sealed record SnpRecord(
        string Reference, string Query, long ReferencePosition, char ReferenceBase, char QueryBase, long QueryPosition,
        long Buffer, long Distance, int ConflictReference, int ConflictQuery, long ReferenceLength, long QueryLength,
        string ContextReference, string ContextQuery, int FrameReference, int FrameQuery)
    {
        /// <summary>An insertion or deletion record (<c>'.'</c> on one side).</summary>
        public bool IsIndel => ReferenceBase == '.' || QueryBase == '.';
        /// <summary>The query has an extra base (reference column <c>'.'</c>); QUAST type <c>I</c>.</summary>
        public bool IsInsertion => ReferenceBase == '.';
        /// <summary>The query lacks a reference base (query column <c>'.'</c>); QUAST type <c>D</c>.</summary>
        public bool IsDeletion => QueryBase == '.';
    }

    private sealed class ShowSnpsRow
    {
        public long PR, PQ, Buff;
        public int ConR, ConQ;
        public char CR, CQ;
        public string CtxR = "", CtxQ = "";
        public NucmerAlignment A = null!;
        public int FrmR, FrmQ;
    }

    /// <summary>
    /// <c>show-snps</c> on nucmer alignments (nucmer data type): decodes every delta into SNPs and indels (IUPAC-compatible
    /// differences and the N/X wildcards are no SNP), counts for each position how many alignments cover it
    /// ([R] / [Q], <c>CheckSNPs</c>), orders the records and returns them.
    /// </summary>
    /// <remarks>
    /// Literal port of <c>show-snps.cc</c> <c>FindSNPs</c> (delta walk: a delta of ±d means d−1 equal-length stretch
    /// positions and then a deletion (+, reference base without query base) or an insertion (−) record; the [BUFF] column
    /// is the distance to the nearest neighbouring record of the same alignment in the sorted sequence, bounded by the
    /// alignment ends) and <c>CheckSNPs</c> (a coverage counter per reference/query position, saturating at 255, over every
    /// alignment of the input). <c>-S</c> (select alignments from stdin) is the caller choosing the alignments passed in.
    /// Not reproduced: the value of the uninitialised <c>ref_cov[0]</c> that C++ reads for an indel record at position 0 (here −1);
    /// <c>std::sort</c> instability for records equal in all four sort keys (none can occur within one alignment).
    /// <para>Sequences are matched case-insensitively (<c>Read_String</c> lower-cases); reverse alignments are
    /// reverse-complemented with the tigrinc.cc IUPAC table.</para>
    /// </remarks>
    /// <exception cref="ArgumentException">An alignment names an unknown sequence or its length disagrees with the sequence
    /// ("Reference input does not match delta file"), or the delta runs outside the sequences.</exception>
    public static IReadOnlyList<SnpRecord> ShowSnps(
        IReadOnlyList<NucmerAlignment> alignments,
        IEnumerable<(string Id, string Sequence)> reference,
        IEnumerable<(string Id, string Sequence)> query,
        ShowSnpsOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(alignments);
        ArgumentNullException.ThrowIfNull(reference);
        ArgumentNullException.ThrowIfNull(query);
        var o = options ?? new ShowSnpsOptions();
        ArgumentOutOfRangeException.ThrowIfNegative(o.Context);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(o.Context, MaxShowSnpsContext);
        var refSeqs = reference.ToDictionary(e => e.Id, e => e.Sequence, StringComparer.Ordinal);
        var qrySeqs = query.ToDictionary(e => e.Id, e => e.Sequence, StringComparer.Ordinal);
        return ShowSnpsCore(alignments, refSeqs, qrySeqs, o);
    }

    /// <summary>The alignments of a parsed delta file as <see cref="NucmerAlignment"/> records (nucmer coordinates, or the nucleotide frame coordinates of a PROMER delta).</summary>
    /// <param name="delta">Parsed delta file.</param>
    /// <returns>One record per alignment, in file order.</returns>
    public static IReadOnlyList<NucmerAlignment> DeltaAlignments(DeltaFile delta)
    {
        ArgumentNullException.ThrowIfNull(delta);
        return delta.Records.SelectMany(r => r.Alignments.Select(a => new NucmerAlignment(
            r.Reference, r.Query, checked((int)r.ReferenceLength), checked((int)r.QueryLength), checked((int)a.ReferenceStart), checked((int)a.ReferenceEnd),
            checked((int)a.QueryStart), checked((int)a.QueryEnd), checked((int)a.Errors), checked((int)a.SimilarityErrors), checked((int)a.NonAlphas),
            a.Delta.Select(x => checked((int)x)).ToArray()))).ToList();
    }

    /// <summary>
    /// <c>show-snps</c> of a parsed delta file: the data type (<c>NUCMER</c> / <c>PROMER</c>) is taken from the delta header, so a PROMER delta reports the
    /// amino acid substitutions of the translated frames (<see cref="ShowSnpsOptions.Promer"/>), and the text carries the two paths of the delta header.
    /// </summary>
    /// <param name="delta">Parsed delta file.</param>
    /// <param name="reference">Reference sequences (id, DNA).</param>
    /// <param name="query">Query sequences (id, DNA).</param>
    /// <param name="options">Switches (<see cref="ShowSnpsOptions.Promer"/> is overridden by the delta header).</param>
    /// <returns>The records and the text of the tool.</returns>
    public static (IReadOnlyList<SnpRecord> Snps, string Text) ShowSnpsOfDelta(
        DeltaFile delta, IEnumerable<(string Id, string Sequence)> reference, IEnumerable<(string Id, string Sequence)> query, ShowSnpsOptions? options)
    {
        ArgumentNullException.ThrowIfNull(delta);
        var o = (options ?? new ShowSnpsOptions()) with { Promer = delta.IsPromer };
        var snps = ShowSnps(DeltaAlignments(delta), reference, query, o);
        return (snps, FormatShowSnps(snps, o, delta.ReferencePath, delta.QueryPath));
    }

    private static List<SnpRecord> ShowSnpsCore(
        IReadOnlyList<NucmerAlignment> alignments, Dictionary<string, string> refSeqs, Dictionary<string, string> qrySeqs,
        ShowSnpsOptions o)
    {
        bool promer = o.Promer;
        var promerSeqs = new Dictionary<(bool IsReference, string Id, int Frame), char[]>();
        var forwardR = new Dictionary<string, char[]>(StringComparer.Ordinal);
        var forwardQ = new Dictionary<string, char[]>(StringComparer.Ordinal);
        var reverseR = new Dictionary<string, char[]>(StringComparer.Ordinal);
        var reverseQ = new Dictionary<string, char[]>(StringComparer.Ordinal);
        var perAlignment = new List<(NucmerAlignment A, List<ShowSnpsRow> Snps)>();
        int ctx = o.Context;

        static long RevC(long c, long l) => l - c + 1;
        long Norm(long c, long l, int f)
        {
            long v = promer ? c * 3 - (3 - Math.Abs(f)) : c;
            return f < 0 ? RevC(v, l) : v;
        }

        foreach (var a in alignments)
        {
            if (!refSeqs.TryGetValue(a.Reference, out string? rs) || rs.Length != a.ReferenceLength)
                throw new ArgumentException($"Reference input does not match delta file ('{a.Reference}').");
            if (!qrySeqs.TryGetValue(a.Query, out string? qs) || qs.Length != a.QueryLength)
                throw new ArgumentException($"Query input does not match delta file ('{a.Query}').");

            long lenR = a.ReferenceLength, lenQ = a.QueryLength;
            bool dirR = a.ReferenceEnd < a.ReferenceStart, dirQ = a.QueryEnd < a.QueryStart;
            long loR = Math.Min(a.ReferenceStart, a.ReferenceEnd), hiR = Math.Max(a.ReferenceStart, a.ReferenceEnd);
            long loQ = Math.Min(a.QueryStart, a.QueryEnd), hiQ = Math.Max(a.QueryStart, a.QueryEnd);

            long sR, eR, sQ;
            int frameR = 1, frameQ = 1;
            if (dirR) { sR = RevC(hiR, lenR); eR = RevC(loR, lenR); frameR = -1; } else { sR = loR; eR = hiR; }
            if (dirQ) { sQ = RevC(hiQ, lenQ); frameQ = -1; } else { sQ = loQ; }
            long alenR = lenR, alenQ = lenQ;
            char[] R, Q;
            if (promer)
            {
                // FindSNPs: frame = 1 (+3 for a reverse alignment) + (s + 2) % 3 of the forward-strand start; coordinates become amino acid positions
                alenR /= 3;
                alenQ /= 3;
                int fr = (dirR ? 4 : 1) + (int)((sR + 2) % 3), fq = (dirQ ? 4 : 1) + (int)((sQ + 2) % 3);
                sR = (sR + 2) / 3;
                eR /= 3;
                sQ = (sQ + 2) / 3;
                frameR = fr > 3 ? -(fr - 3) : fr;
                frameQ = fq > 3 ? -(fq - 3) : fq;
                R = PromerFrame(promerSeqs, true, a.Reference, rs, fr);
                Q = PromerFrame(promerSeqs, false, a.Query, qs, fq);
            }
            else
            {
                var dr = dirR ? reverseR : forwardR;
                if (!dr.TryGetValue(a.Reference, out R!))
                    dr[a.Reference] = R = DnadiffLoad(rs, dirR);
                var dq = dirQ ? reverseQ : forwardQ;
                if (!dq.TryGetValue(a.Query, out Q!))
                    dq[a.Query] = Q = DnadiffLoad(qs, dirQ);
            }

            var snps = new List<ShowSnpsRow>();
            long rpos = sR, qpos = sQ, remain = eR - sR + 1;

            // A delta that runs past a sequence end would read out of the C array; reject it instead.
            void Check(long rp, long qp)
            {
                if (rp < 1 || rp > R.Length - 2 || qp < 1 || qp > Q.Length - 2)
                    throw new ArgumentException($"Delta of alignment {a.Reference}/{a.Query} leaves the sequences.");
            }

            string CtxAround(char[] S, long center, long alen, char c)
            {
                var sb = new StringBuilder();
                for (long x = center - ctx - 1; x < center + ctx; x++)
                    {
                    if (x < 1 || x > alen) sb.Append('-');
                    else sb.Append(x == center - 1 ? c : SequenceCase.ToUpperAscii(S[x]));
                }
                return sb.ToString();
            }

            ShowSnpsRow Sub()
            {
                char cr = SequenceCase.ToUpperAscii(R[rpos - 1]), cq = SequenceCase.ToUpperAscii(Q[qpos - 1]);
                return new ShowSnpsRow
                {
                    A = a, FrmR = frameR, FrmQ = frameQ,
                    PR = Norm(rpos - 1, lenR, frameR), PQ = Norm(qpos - 1, lenQ, frameQ), CR = cr, CQ = cq,
                    CtxR = CtxAround(R, rpos, alenR, cr), CtxQ = CtxAround(Q, qpos, alenQ, cq),
                };
            }

            foreach (int d in a.Delta)
            {
                int sign = d > 0 ? 1 : -1;
                long delta = Math.Abs(d);
                long i;
                for (i = 1; i < delta; i++)
                {
                    Check(rpos, qpos);
                    if (R[rpos++] != Q[qpos++] && (promer || !CompareIupac(R[rpos - 1], Q[qpos - 1])))
                        snps.Add(Sub());
                }

                var snp = new ShowSnpsRow { A = a, FrmR = frameR, FrmQ = frameQ };
                var cr = new StringBuilder();
                var cq = new StringBuilder();
                long rctx, qctx;
                for (rctx = rpos - ctx; rctx < rpos; rctx++)
                    cr.Append(rctx < 1 ? '-' : SequenceCase.ToUpperAscii(R[rctx]));
                for (qctx = qpos - ctx; qctx < qpos; qctx++)
                    cq.Append(qctx < 1 ? '-' : SequenceCase.ToUpperAscii(Q[qctx]));

                if (sign > 0)
                {
                    Check(rpos, Math.Max(qpos - 1, 1));
                    snp.PR = Norm(rpos, lenR, frameR);
                    snp.PQ = frameQ > 0 ? Norm(qpos - 1, lenQ, frameQ) : Norm(qpos, lenQ, frameQ);
                    snp.CR = SequenceCase.ToUpperAscii(R[rpos++]);
                    snp.CQ = '.';
                    remain -= i;
                    rctx++;
                }
                else
                {
                    Check(Math.Max(rpos - 1, 1), qpos);
                    snp.PQ = Norm(qpos, lenQ, frameQ);
                    snp.PR = frameR > 0 ? Norm(rpos - 1, lenR, frameR) : Norm(rpos, lenR, frameR);
                    snp.CR = '.';
                    snp.CQ = SequenceCase.ToUpperAscii(Q[qpos++]);
                    remain -= i - 1;
                    qctx++;
                }
                cr.Append(snp.CR);
                for (; rctx < rpos + ctx; rctx++)
                    cr.Append(rctx > alenR ? '-' : SequenceCase.ToUpperAscii(R[rctx]));
                cq.Append(snp.CQ);
                for (; qctx < qpos + ctx; qctx++)
                    cq.Append(qctx > alenQ ? '-' : SequenceCase.ToUpperAscii(Q[qctx]));
                snp.CtxR = cr.ToString();
                snp.CtxQ = cq.ToString();
                snps.Add(snp);
            }

            for (long i = 0; i < remain; i++)
            {
                Check(rpos, qpos);
                if (R[rpos++] != Q[qpos++] && (promer || !CompareIupac(R[rpos - 1], Q[qpos - 1])))
                    snps.Add(Sub());
            }

            // Sort (SNP_R_Sort / SNP_Q_Sort within one alignment) and set the buffers.
            if (!o.SortByQuery)
            {
                snps = snps.OrderBy(s => s.PR).ThenBy(s => s.PQ).ToList();
                for (int k = 0; k < snps.Count; k++)
                {
                    var s = snps[k];
                    s.Buff = 1 + Math.Min(s.PR - loR, hiR - s.PR);
                    if (k > 0 && s.PR - snps[k - 1].PR < s.Buff) s.Buff = s.PR - snps[k - 1].PR;
                    if (k + 1 < snps.Count && snps[k + 1].PR - s.PR < s.Buff) s.Buff = snps[k + 1].PR - s.PR;
                }
            }
            else
            {
                snps = snps.OrderBy(s => s.PQ).ThenBy(s => s.PR).ToList();
                for (int k = 0; k < snps.Count; k++)
                {
                    var s = snps[k];
                    s.Buff = 1 + Math.Min(s.PQ - loQ, hiQ - s.PQ);
                    if (k > 0 && s.PQ - snps[k - 1].PQ < s.Buff) s.Buff = s.PQ - snps[k - 1].PQ;
                    if (k + 1 < snps.Count && snps[k + 1].PQ - s.PQ < s.Buff) s.Buff = snps[k + 1].PQ - s.PQ;
                }
            }
            perAlignment.Add((a, snps));
        }

        // CheckSNPs: how many alignments cover each reference / query position.
        var refCov = new Dictionary<string, byte[]>(StringComparer.Ordinal);
        var qryCov = new Dictionary<string, byte[]>(StringComparer.Ordinal);
        foreach (var a in alignments)
        {
            if (!refCov.TryGetValue(a.Reference, out var rc))
                refCov[a.Reference] = rc = new byte[a.ReferenceLength + 2];
            if (!qryCov.TryGetValue(a.Query, out var qc))
                qryCov[a.Query] = qc = new byte[a.QueryLength + 2];
            for (long i = Math.Min(a.ReferenceStart, a.ReferenceEnd); i <= Math.Max(a.ReferenceStart, a.ReferenceEnd); i++)
                if (rc[i] < byte.MaxValue) rc[i]++;
            for (long i = Math.Min(a.QueryStart, a.QueryEnd); i <= Math.Max(a.QueryStart, a.QueryEnd); i++)
                if (qc[i] < byte.MaxValue) qc[i]++;
        }

        // main(): the SNPs are collected in graph order (reference nodes by id, the edges and edgelets in delta order) and sorted with std::sort, so equal keys
        // (the same position in two alignments, e.g. two frames of a promer delta) keep the libstdc++ order.
        var rows = new List<ShowSnpsRow>();
        foreach (var (a, snps) in perAlignment.Select((x, i) => (x, i)).OrderBy(x => x.x.A.Reference, StringComparer.Ordinal).ThenBy(x => x.i).Select(x => x.x))
            foreach (var s in snps)
            {
                var rc = refCov[a.Reference];
                var qc = qryCov[a.Query];
                s.ConR = s.PR >= 1 && s.PR < rc.Length ? rc[s.PR] - 1 : -1;
                s.ConQ = s.PQ >= 1 && s.PQ < qc.Length ? qc[s.PQ] - 1 : -1;
                if ((!o.OmitAmbiguous || (s.ConR == 0 && s.ConQ == 0)) && (!o.OmitIndels || (s.CR != '.' && s.CQ != '.')))
                    rows.Add(s);
            }

        if (o.SortByQuery)
            LibstdcxxSort.Sort(rows, (x, y) =>
            {
                int c = string.CompareOrdinal(x.A.Query, y.A.Query);
                if (c != 0) return c < 0;
                if (x.PQ != y.PQ) return x.PQ < y.PQ;
                c = string.CompareOrdinal(x.A.Reference, y.A.Reference);
                return c != 0 ? c < 0 : x.PR < y.PR;
            });
        else
            LibstdcxxSort.Sort(rows, (x, y) =>
            {
                int c = string.CompareOrdinal(x.A.Reference, y.A.Reference);
                if (c != 0) return c < 0;
                if (x.PR != y.PR) return x.PR < y.PR;
                c = string.CompareOrdinal(x.A.Query, y.A.Query);
                return c != 0 ? c < 0 : x.PQ < y.PQ;
            });
        IEnumerable<ShowSnpsRow> sorted = rows;

        return sorted.Select(s =>
        {
            long lenR = s.A.ReferenceLength, lenQ = s.A.QueryLength;
            long distR = Math.Min(s.PR, lenR - s.PR + 1), distQ = Math.Min(s.PQ, lenQ - s.PQ + 1);
            return new SnpRecord(s.A.Reference, s.A.Query, s.PR, s.CR, s.CQ, s.PQ, s.Buff, Math.Min(distR, distQ),
                s.ConR, s.ConQ, lenR, lenQ, CStr(s.CtxR), CStr(s.CtxQ), s.FrmR, s.FrmQ);
        }).ToList();
    }

    /// <summary><c>std::string::c_str()</c> as printed: a translated frame shorter than the sequence length / 3 leaves a NUL that ends the context text.</summary>
    private static string CStr(string s)
    {
        int n = s.IndexOf('\0');
        return n < 0 ? s : s[..n];
    }

    /// <summary>One translated frame (1-based, like <c>Translate_DNA</c> output) of a sequence of a PROMER delta, cached per sequence and frame.</summary>
    private static char[] PromerFrame(Dictionary<(bool, string, int), char[]> cache, bool isReference, string id, string sequence, int frame)
    {
        if (cache.TryGetValue((isReference, id, frame), out var cached))
            return cached;
        var lower = DnadiffLoad(sequence, false);
        string aa = PromerTranslate(new string(lower, 1, sequence.Length), frame);
        var arr = new char[aa.Length + 2];
        aa.CopyTo(0, arr, 1, aa.Length);
        return cache[(isReference, id, frame)] = arr;
    }

    /// <summary>
    /// Prints <see cref="SnpRecord"/>s in the layout of <c>show-snps</c> (<c>PrintHuman</c>, or <c>PrintTabular</c> with
    /// <see cref="ShowSnpsOptions.Tabular"/>): header unless <see cref="ShowSnpsOptions.NoHeader"/>, [R]/[Q] unless
    /// <see cref="ShowSnpsOptions.OmitAmbiguous"/>, [LEN R]/[LEN Q] with <see cref="ShowSnpsOptions.ShowLength"/>, context columns
    /// when <see cref="ShowSnpsOptions.Context"/> &gt; 0.
    /// </summary>
    /// <param name="snps">Records returned by <see cref="ShowSnps"/>.</param>
    /// <param name="options">The options used for <see cref="ShowSnps"/> (layout flags).</param>
    /// <param name="referencePath">First header line, reference path as in the delta header.</param>
    /// <param name="queryPath">First header line, query path.</param>
    public static string FormatShowSnps(IReadOnlyList<SnpRecord> snps, ShowSnpsOptions? options = null,
        string referencePath = "", string queryPath = "")
    {
        ArgumentNullException.ThrowIfNull(snps);
        var o = options ?? new ShowSnpsOptions();
        ArgumentOutOfRangeException.ThrowIfGreaterThan(o.Context, MaxShowSnpsContext);
        var ci = CultureInfo.InvariantCulture;
        var sb = new StringBuilder();
        bool conflict = !o.OmitAmbiguous;
        int ctxw = 2 * o.Context + 1, ctxc = Math.Max(ctxw, 7);
        static string R(string s, int w) => s.PadLeft(w);
        static string L(string s, int w) => s.PadRight(w);

        if (!o.NoHeader)
        {
            sb.Append(referencePath).Append(' ').Append(queryPath).Append(o.Promer ? "\nPROMER\n\n" : "\nNUCMER\n\n");
            if (o.Tabular)
            {
                sb.Append("[P1]\t[SUB]\t[SUB]\t[P2]\t[BUFF]\t[DIST]\t");
                if (conflict) sb.Append("[R]\t[Q]\t");
                if (o.ShowLength) sb.Append("[LEN R]\t[LEN Q]\t");
                if (o.Context > 0) sb.Append("[CTX R]\t[CTX Q]\t");
                sb.Append("[FRM]\t[TAGS]\n");
            }
            else
            {
                sb.Append(R("[P1]", 8)).Append("  ").Append(R("[SUB]", 5)).Append("  ").Append(L("[P2]", 8)).Append("  | ");
                sb.Append(R("[BUFF]", 8)).Append(' ').Append(R("[DIST]", 8)).Append("  | ");
                if (conflict) sb.Append(R("[R]", 4)).Append(' ').Append(R("[Q]", 4)).Append("  | ");
                if (o.ShowLength) sb.Append(R("[LEN R]", 8)).Append(' ').Append(R("[LEN Q]", 8)).Append("  | ");
                if (o.Context > 0)
                {
                    sb.Append(' ', ctxc - 7).Append(" [CTX R]  ").Append(' ', ctxc - 7).Append("[CTX Q]  | ");
                }
                sb.Append(R("[FRM]", 5)).Append("  ").Append("[TAGS]\n");
                if (conflict) sb.Append("=============");
                if (o.ShowLength) sb.Append("=====================");
                if (o.Context > 0) sb.Append('=', 2 * ctxc + 7);
                sb.Append('=', 33).Append('=', 34).Append('\n');
            }
        }

        foreach (var s in snps)
        {
            if (o.Tabular)
            {
                sb.Append(s.ReferencePosition.ToString(ci)).Append('\t').Append(s.ReferenceBase).Append('\t').Append(s.QueryBase).Append('\t')
                  .Append(s.QueryPosition.ToString(ci)).Append('\t').Append(s.Buffer.ToString(ci)).Append('\t').Append(s.Distance.ToString(ci)).Append('\t');
                if (conflict) sb.Append(s.ConflictReference.ToString(ci)).Append('\t').Append(s.ConflictQuery.ToString(ci)).Append('\t');
                if (o.ShowLength) sb.Append(s.ReferenceLength.ToString(ci)).Append('\t').Append(s.QueryLength.ToString(ci)).Append('\t');
                if (o.Context > 0) sb.Append(s.ContextReference).Append('\t').Append(s.ContextQuery).Append('\t');
                sb.Append(s.FrameReference.ToString(ci)).Append('\t').Append(s.FrameQuery.ToString(ci)).Append('\t')
                  .Append(s.Reference).Append('\t').Append(s.Query).Append('\n');
                continue;
            }
            sb.Append(R(s.ReferencePosition.ToString(ci), 8)).Append("   ").Append(s.ReferenceBase).Append(' ').Append(s.QueryBase).Append("   ")
              .Append(L(s.QueryPosition.ToString(ci), 8)).Append("  | ");
            sb.Append(R(s.Buffer.ToString(ci), 8)).Append(' ').Append(R(s.Distance.ToString(ci), 8)).Append("  | ");
            if (conflict) sb.Append(R(s.ConflictReference.ToString(ci), 4)).Append(' ').Append(R(s.ConflictQuery.ToString(ci), 4)).Append("  | ");
            if (o.ShowLength) sb.Append(R(s.ReferenceLength.ToString(ci), 8)).Append(' ').Append(R(s.QueryLength.ToString(ci), 8)).Append("  | ");
            if (o.Context > 0)
            {
                sb.Append(' ', ctxc - ctxw).Append(' ').Append(s.ContextReference).Append("  ");
                sb.Append(' ', ctxc - ctxw).Append(s.ContextQuery).Append("  | ");
            }
            sb.Append(R(s.FrameReference.ToString(ci), 2)).Append(' ').Append(R(s.FrameQuery.ToString(ci), 2)).Append("  ");
            sb.Append(s.Reference).Append('\t').Append(s.Query).Append('\n');
        }
        return sb.ToString();
    }

    #endregion
}
