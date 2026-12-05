using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Chromosome;

// MUMmer 4 dnadiff statistics (A13-5).
// Sources opened: mummer4/mummer scripts/dnadiff.pl (MakeReport), src/tigr/show-coords.cc (parseDelta, PrintTabular),
//   src/tigr/show-snps.cc (FindSNPs, CheckSNPs, PrintTabular), src/tigr/show-diff.cc (PrintDiff),
//   src/tigr/tigrinc.cc (CompareIUPAC, Complement, Read_String), src/tigr/delta.cc (DeltaGraph_t::flagMtoM).
public static partial class GenomeAssemblyAnalyzer
{
    #region Dnadiff records

    /// <summary><see cref="Dnadiff(IEnumerable{ValueTuple{string, string}}, IEnumerable{ValueTuple{string, string}}, DnadiffOptions?)"/> options.</summary>
    public sealed record DnadiffOptions
    {
        /// <summary>nucmer options used by the reference/query overload (nucmer defaults as <c>dnadiff</c> runs <c>nucmer</c> with none).</summary>
        public NucmerOptions? Nucmer { get; init; }

        /// <summary><c>$SNPBuff</c> of dnadiff.pl (20): a SNP/indel is "good" when its buffer to the alignment end / neighbour variant is at least this.</summary>
        public int GoodVariantBuffer { get; init; } = 20;
    }

    /// <summary>One alignment of the M-to-M set with the <c>show-diff</c> cover flags.</summary>
    /// <param name="Alignment">The alignment.</param>
    /// <param name="IsReferenceLis">Member of the reference-based LIS (<c>isRLIS</c>).</param>
    /// <param name="IsQueryLis">Member of the query-based LIS (<c>isQLIS</c>).</param>
    public sealed record DnadiffAlignment(NucmerAlignment Alignment, bool IsReferenceLis, bool IsQueryLis);

    /// <summary>
    /// One <c>show-diff</c> feature line (<c>BRK</c>, <c>GAP</c>, <c>DUP</c>, <c>JMP</c>, <c>INV</c>, <c>SEQ</c>); positions refer
    /// to <see cref="Sequence"/>.
    /// </summary>
    /// <param name="Sequence">Reference (or query) record id.</param>
    /// <param name="Type"><c>BRK</c>, <c>GAP</c>, <c>DUP</c>, <c>JMP</c>, <c>INV</c> or <c>SEQ</c>.</param>
    /// <param name="Start">Feature start (1-based).</param>
    /// <param name="End">Feature end.</param>
    /// <param name="Length">Fifth column: feature length (GAP: gap length on this sequence; negative = overlapping blocks).</param>
    /// <param name="GapOther">GAP only: gap length on the other sequence (column 6), else 0.</param>
    /// <param name="GapDifference">GAP only: Length − GapOther (column 7), else 0.</param>
    /// <param name="PreviousSequence">SEQ only: previous partner record.</param>
    /// <param name="NextSequence">SEQ only: next partner record.</param>
    public sealed record DnadiffFeature(
        string Sequence, string Type, long Start, long End, long Length,
        long GapOther = 0, long GapDifference = 0, string? PreviousSequence = null, string? NextSequence = null);

    /// <summary>Alignment block summary of the report ([Alignments] 1-to-1 or M-to-M).</summary>
    /// <param name="Count">Number of alignments.</param>
    /// <param name="ReferenceTotalLength">Sum of reference spans.</param>
    /// <param name="QueryTotalLength">Sum of query spans.</param>
    /// <param name="ReferenceAverageLength">Mean reference span (0 when none).</param>
    /// <param name="QueryAverageLength">Mean query span.</param>
    /// <param name="AverageIdentity">Σ(idy/100·(lenR+lenQ)) / Σ(lenR+lenQ) · 100 with idy as printed by show-coords (2 decimals, ≤ 99.99 unless 100).</param>
    public sealed record DnadiffAlignmentSummary(
        int Count, long ReferenceTotalLength, long QueryTotalLength,
        double ReferenceAverageLength, double QueryAverageLength, double AverageIdentity);

    /// <summary>Per-side [Feature Estimates] counts of the report.</summary>
    /// <param name="Breakpoints">Alignment ends that are not the sequence ends (M-to-M).</param>
    /// <param name="Relocations"><c>JMP</c> features.</param>
    /// <param name="Translocations"><c>SEQ</c> features.</param>
    /// <param name="Inversions"><c>INV</c> features.</param>
    /// <param name="Insertions">Features with inserted length &gt; 0.</param>
    /// <param name="InsertionSum">Total inserted length.</param>
    /// <param name="TandemInsertions">GAP features with both gaps ≤ 0 and positive difference.</param>
    /// <param name="TandemInsertionSum">Total tandem-insertion length.</param>
    public sealed record DnadiffSideCounts(
        int Breakpoints, int Relocations, int Translocations, int Inversions,
        int Insertions, long InsertionSum, int TandemInsertions, long TandemInsertionSum)
    {
        /// <summary>InsertionSum / Insertions (0 when none).</summary>
        public double InsertionAverage => Insertions > 0 ? (double)InsertionSum / Insertions : 0.0;

        /// <summary>TandemInsertionSum / TandemInsertions (0 when none).</summary>
        public double TandemInsertionAverage => TandemInsertions > 0 ? (double)TandemInsertionSum / TandemInsertions : 0.0;
    }

    /// <summary>The typed content of a <c>dnadiff</c> <c>.report</c>.</summary>
    /// <param name="ReferenceSequences">[Sequences] TotalSeqs of the reference.</param>
    /// <param name="QuerySequences">TotalSeqs of the query.</param>
    /// <param name="ReferenceAlignedSequences">Reference records with at least one M-to-M alignment.</param>
    /// <param name="QueryAlignedSequences">Query records with at least one M-to-M alignment.</param>
    /// <param name="ReferenceBases">TotalBases of the reference.</param>
    /// <param name="QueryBases">TotalBases of the query.</param>
    /// <param name="ReferenceAlignedBases">AlignedBases: length of aligned records minus every positive show-diff feature length except DUP (dnadiff.pl accounting).</param>
    /// <param name="QueryAlignedBases">AlignedBases of the query.</param>
    /// <param name="OneToOne">[Alignments] 1-to-1 (<c>delta-filter -1</c>).</param>
    /// <param name="ManyToMany">[Alignments] M-to-M (<c>delta-filter -m</c>).</param>
    /// <param name="Reference">Reference-side [Feature Estimates].</param>
    /// <param name="Query">Query-side [Feature Estimates].</param>
    /// <param name="TotalSnps">TotalSNPs (substitutions of the 1-to-1 set, unambiguous positions).</param>
    /// <param name="TotalIndels">TotalIndels.</param>
    /// <param name="TotalGoodSnps">TotalGSNPs (buffer ≥ <see cref="DnadiffOptions.GoodVariantBuffer"/>).</param>
    /// <param name="TotalGoodIndels">TotalGIndels.</param>
    /// <param name="VariantCounts">Count per upper-case reference+query symbol pair ("AG"; "A." = deletion of a reference base A in the query, ".A" = insertion).</param>
    /// <param name="GoodVariantCounts">Same for the good variants.</param>
    /// <param name="ReferenceFeatures"><c>show-diff -r</c> lines of the M-to-M set.</param>
    /// <param name="QueryFeatures"><c>show-diff -q</c> lines.</param>
    /// <param name="OneToOneAlignments">The 1-to-1 alignments (delta-filter order).</param>
    /// <param name="ManyToManyAlignments">The M-to-M alignments with cover flags.</param>
    /// <param name="UnalignedReferences">Reference records without an M-to-M alignment (<c>.unref</c>).</param>
    /// <param name="UnalignedQueries">Query records without an M-to-M alignment (<c>.unqry</c>).</param>
    public sealed record DnadiffReport(
        int ReferenceSequences, int QuerySequences,
        int ReferenceAlignedSequences, int QueryAlignedSequences,
        long ReferenceBases, long QueryBases,
        long ReferenceAlignedBases, long QueryAlignedBases,
        DnadiffAlignmentSummary OneToOne, DnadiffAlignmentSummary ManyToMany,
        DnadiffSideCounts Reference, DnadiffSideCounts Query,
        int TotalSnps, int TotalIndels, int TotalGoodSnps, int TotalGoodIndels,
        IReadOnlyDictionary<string, int> VariantCounts, IReadOnlyDictionary<string, int> GoodVariantCounts,
        IReadOnlyList<DnadiffFeature> ReferenceFeatures, IReadOnlyList<DnadiffFeature> QueryFeatures,
        IReadOnlyList<NucmerAlignment> OneToOneAlignments, IReadOnlyList<DnadiffAlignment> ManyToManyAlignments,
        IReadOnlyList<string> UnalignedReferences, IReadOnlyList<string> UnalignedQueries)
    {
        /// <summary>AlignedBases / TotalBases · 100 of the reference (0 when empty).</summary>
        public double ReferenceAlignedPercent => ReferenceBases > 0 ? (double)ReferenceAlignedBases / ReferenceBases * 100.0 : 0.0;

        /// <summary>AlignedBases / TotalBases · 100 of the query.</summary>
        public double QueryAlignedPercent => QueryBases > 0 ? (double)QueryAlignedBases / QueryBases * 100.0 : 0.0;
    }

    #endregion

    #region Dnadiff (public API)

    /// <summary>
    /// <c>dnadiff</c> on two assemblies: <see cref="NucmerAlign"/> (nucmer defaults) then
    /// <see cref="Dnadiff(IEnumerable{NucmerAlignment}, IEnumerable{ValueTuple{string, string}}, IEnumerable{ValueTuple{string, string}}, DnadiffOptions?)"/>.
    /// </summary>
    /// <param name="reference">Reference records (id, sequence).</param>
    /// <param name="query">Query records.</param>
    /// <param name="options">Options (nucmer options, good-variant buffer).</param>
    /// <returns>The report.</returns>
    public static DnadiffReport Dnadiff(
        IEnumerable<(string Id, string Sequence)> reference,
        IEnumerable<(string Id, string Sequence)> query,
        DnadiffOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(reference);
        ArgumentNullException.ThrowIfNull(query);
        var refList = reference.ToList();
        var qryList = query.ToList();
        var alignments = NucmerAlign(refList, qryList, options?.Nucmer);
        return Dnadiff(alignments, refList, qryList, options);
    }

    /// <summary>
    /// <c>dnadiff</c> statistics (MUMmer 4 <c>dnadiff.pl</c> <c>MakeReport</c>) from raw nucmer alignments.
    /// </summary>
    /// <remarks>
    /// <para>As dnadiff the alignments are filtered twice with <see cref="DeltaFilter"/>: <c>-1</c> (1-to-1) and <c>-m</c>
    /// (M-to-M). <c>show-coords -rclTH</c> gives lengths and the identity printed with two decimals (capped at 99.99 unless
    /// 100); AvgIdentity is the (lenR+lenQ)-weighted mean of those printed values. Breakpoints are the M-to-M alignment ends
    /// that are not a sequence end. <c>show-diff -r/-q</c> on the M-to-M set (RLIS/QLIS cover walk) gives the
    /// BRK/GAP/DUP/JMP/INV/SEQ features: relocations = JMP, translocations = SEQ, inversions = INV, insertions = positive
    /// feature length (GAP: max(gap, gap difference)); aligned bases = lengths of aligned records minus the positive
    /// feature lengths except DUP. <c>show-snps -rlTHC</c> on the 1-to-1 set lists substitutions and indels
    /// (IUPAC-compatible differences and <c>N</c>/<c>X</c> are no SNPs) whose reference and query position are covered by
    /// one alignment only; "good" ones have buffer ≥ 20.</para>
    /// <para>Differences: std::sort of show-diff is not stable in C++; ties (equal start) keep input order here. The
    /// partner order of SEQ rows across query records follows ordinal id order (C++ orders them by node address).
    /// Sequences are matched case-insensitively, non-letters read as <c>x</c> (MUMmer <c>Read_String</c>).</para>
    /// </remarks>
    /// <param name="alignments">Raw nucmer alignments (e.g. <see cref="NucmerAlign"/> output).</param>
    /// <param name="reference">Reference records (all of them, aligned or not).</param>
    /// <param name="query">Query records.</param>
    /// <param name="options">Options.</param>
    /// <returns>The report.</returns>
    /// <exception cref="ArgumentException">Duplicate record ids, or an alignment refers to an unknown record / wrong length.</exception>
    public static DnadiffReport Dnadiff(
        IEnumerable<NucmerAlignment> alignments,
        IEnumerable<(string Id, string Sequence)> reference,
        IEnumerable<(string Id, string Sequence)> query,
        DnadiffOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(alignments);
        ArgumentNullException.ThrowIfNull(reference);
        ArgumentNullException.ThrowIfNull(query);
        var o = options ?? new DnadiffOptions();
        var refSeqs = DnadiffRecords(reference, "reference");
        var qrySeqs = DnadiffRecords(query, "query");
        var raw = alignments.ToList();
        foreach (var a in raw)
        {
            if (!refSeqs.TryGetValue(a.Reference, out var rs) || rs.Length != a.ReferenceLength)
                throw new ArgumentException($"Alignment reference '{a.Reference}' is not a reference record of that length.", nameof(alignments));
            if (!qrySeqs.TryGetValue(a.Query, out var qs) || qs.Length != a.QueryLength)
                throw new ArgumentException($"Alignment query '{a.Query}' is not a query record of that length.", nameof(alignments));
        }

        var one = DeltaFilter(raw, new DeltaFilterOptions { OneToOne = true });
        var many = DeltaFilter(raw, new DeltaFilterOptions { ManyToMany = true });

        // show-diff: flagMtoM of the M-to-M set. flagRLIS then flagQLIS share one rand() stream in one graph; the
        // RLIS-only graph reproduces the first draw sequence, the second graph (RLIS unflagged-bad, then QLIS) the
        // continuation, so both flag sets equal those of one flagMtoM run.
        var rGraph = new DeltaGraph(many.ToList());
        rGraph.FlagRLis(-1f, 100f, true);
        var rSet = new HashSet<NucmerAlignment>(rGraph.Output(), ReferenceEqualityComparer.Instance);
        var qGraph = new DeltaGraph(many.ToList());
        qGraph.FlagRLis(-1f, 100f, false);
        qGraph.FlagQLis(-1f, 100f, true);
        var qSet = new HashSet<NucmerAlignment>(qGraph.Output(), ReferenceEqualityComparer.Instance);
        var manyFlagged = many.Select(a => new DnadiffAlignment(a, rSet.Contains(a), qSet.Contains(a))).ToList();

        var (oneSummary, _) = DnadiffCoords(one);
        var (manySummary, manyCoords) = DnadiffCoords(many);

        long refBases = refSeqs.Values.Sum(s => (long)s.Length);
        long qryBases = qrySeqs.Values.Sum(s => (long)s.Length);

        long rABases = 0, qABases = 0;
        var rAligned = new HashSet<string>(StringComparer.Ordinal);
        var qAligned = new HashSet<string>(StringComparer.Ordinal);
        int rBrk = 0, qBrk = 0;
        foreach (var c in manyCoords)
        {
            var a = c.A;
            if (refSeqs[a.Reference].Length > 0 && rAligned.Add(a.Reference))
                rABases += a.ReferenceLength;
            if (qrySeqs[a.Query].Length > 0 && qAligned.Add(a.Query))
                qABases += a.QueryLength;
            long loR = Math.Min(a.ReferenceStart, a.ReferenceEnd), hiR = Math.Max(a.ReferenceStart, a.ReferenceEnd);
            if (loR != 1) rBrk++;
            if (hiR != a.ReferenceLength) rBrk++;
            long loQ = Math.Min(a.QueryStart, a.QueryEnd), hiQ = Math.Max(a.QueryStart, a.QueryEnd);
            if (loQ != 1) qBrk++;
            if (hiQ != a.QueryLength) qBrk++;
        }

        var (rFeatures, qFeatures) = DnadiffFeatures(manyFlagged, refSeqs, qrySeqs);
        var rSide = DnadiffSide(rFeatures, rBrk, ref rABases);
        var qSide = DnadiffSide(qFeatures, qBrk, ref qABases);

        var snps = DnadiffSnps(one, refSeqs, qrySeqs);
        var counts = new SortedDictionary<string, int>(StringComparer.Ordinal);
        var good = new SortedDictionary<string, int>(StringComparer.Ordinal);
        int nSnps = 0, nIndels = 0, nGSnps = 0, nGIndels = 0;
        foreach (var (r, q, buff) in snps)
        {
            string key = string.Concat(r, q);
            counts[key] = counts.GetValueOrDefault(key) + 1;
            bool indel = r == '.' || q == '.';
            if (indel) nIndels++; else nSnps++;
            if (buff >= o.GoodVariantBuffer)
            {
                good[key] = good.GetValueOrDefault(key) + 1;
                if (indel) nGIndels++; else nGSnps++;
            }
        }

        return new DnadiffReport(
            refSeqs.Count, qrySeqs.Count, rAligned.Count, qAligned.Count,
            refBases, qryBases, rABases, qABases,
            oneSummary, manySummary, rSide, qSide,
            nSnps, nIndels, nGSnps, nGIndels, counts, good,
            rFeatures, qFeatures, one, manyFlagged,
            refSeqs.Keys.Where(k => !rAligned.Contains(k)).ToList(),
            qrySeqs.Keys.Where(k => !qAligned.Contains(k)).ToList());
    }

    /// <summary>
    /// Writes alignments as a MUMmer <c>.delta</c> text (NUCMER): header paths, one <c>&gt;ref qry lenR lenQ</c> record per run
    /// of consecutive alignments of the same pair, the 7-column alignment line and the delta lines ended by 0.
    /// </summary>
    /// <param name="alignments">The alignments.</param>
    /// <param name="referencePath">Reference path of the first header line.</param>
    /// <param name="queryPath">Query path.</param>
    /// <returns>The delta file text.</returns>
    public static string FormatDelta(IEnumerable<NucmerAlignment> alignments, string referencePath = "reference.fa", string queryPath = "query.fa")
    {
        ArgumentNullException.ThrowIfNull(alignments);
        var sb = new StringBuilder();
        sb.Append(referencePath).Append(' ').Append(queryPath).Append('\n').Append("NUCMER\n");
        NucmerAlignment? prev = null;
        foreach (var a in alignments)
        {
            if (prev == null || prev.Reference != a.Reference || prev.Query != a.Query)
                sb.Append('>').Append(a.Reference).Append(' ').Append(a.Query).Append(' ')
                  .Append(a.ReferenceLength.ToString(CultureInfo.InvariantCulture)).Append(' ')
                  .Append(a.QueryLength.ToString(CultureInfo.InvariantCulture)).Append('\n');
            prev = a;
            sb.Append(string.Join(' ', a.ReferenceStart, a.ReferenceEnd, a.QueryStart, a.QueryEnd, a.Errors, a.SimilarityErrors, a.NonAlphas)).Append('\n');
            foreach (var d in a.Delta)
                sb.Append(d.ToString(CultureInfo.InvariantCulture)).Append('\n');
            sb.Append("0\n");
        }
        return sb.ToString();
    }

    #endregion

    #region Dnadiff internals

    private static Dictionary<string, string> DnadiffRecords(IEnumerable<(string Id, string Sequence)> records, string what)
    {
        var d = new Dictionary<string, string>(StringComparer.Ordinal);
        foreach (var (id, seq) in records)
        {
            ArgumentNullException.ThrowIfNull(id);
            if (!d.TryAdd(id, seq ?? string.Empty))
                throw new ArgumentException($"Duplicate {what} record id '{id}'.");
        }
        return d;
    }

    /// <summary>show-coords -rclTH: sort (reference id, start), lengths and the printed identity; then the dnadiff sums.</summary>
    private static (DnadiffAlignmentSummary Summary, List<(NucmerAlignment A, double Idy)> Rows) DnadiffCoords(IReadOnlyList<NucmerAlignment> alignments)
    {
        var rows = alignments
            .Select(a => (A: a, Idy: PrintedIdentity(a)))
            .OrderBy(x => x.A.Reference, StringComparer.Ordinal).ThenBy(x => x.A.ReferenceStart)
            .ThenBy(x => x.A.Query, StringComparer.Ordinal).ThenBy(x => x.A.QueryStart)
            .ToList();
        long rSum = 0, qSum = 0, rqSum = 0;
        double idySum = 0;
        foreach (var (a, idy) in rows)
        {
            long lr = Math.Abs(a.ReferenceEnd - a.ReferenceStart) + 1, lq = Math.Abs(a.QueryEnd - a.QueryStart) + 1;
            rSum += lr;
            qSum += lq;
            idySum += idy / 100.0 * (lr + lq);
            rqSum += lr + lq;
        }
        int n = rows.Count;
        return (new DnadiffAlignmentSummary(n, rSum, qSum, n > 0 ? (double)rSum / n : 0, n > 0 ? (double)qSum / n : 0,
            rqSum > 0 ? idySum / rqSum * 100.0 : 0), rows);
    }

    /// <summary>The "%.2f" identity show-coords prints (capped at 99.99 unless exactly 100), read back as dnadiff.pl does.</summary>
    private static double PrintedIdentity(NucmerAlignment a)
    {
        double idy = (float)a.Identity;
        if (idy > 99.99 && idy != 100)
            idy = 99.99;
        return double.Parse(idy.ToString("F2", CultureInfo.InvariantCulture), CultureInfo.InvariantCulture);
    }

    private sealed class DiffEdgelet
    {
        public object? Edge;           // pair identity (null for the pads)
        public string RefId = "", QryId = "";
        public bool IsR = true, IsQ = true;
        public bool DirR, DirQ;        // true = reverse
        public long LoR, HiR, LoQ, HiQ;
        public long Stpc;
        public int Slope => DirR == DirQ ? 1 : -1;
        public bool IsPositive => DirR == DirQ;
    }

    private static (List<DnadiffFeature> Ref, List<DnadiffFeature> Qry) DnadiffFeatures(
        IReadOnlyList<DnadiffAlignment> m, Dictionary<string, string> refSeqs, Dictionary<string, string> qrySeqs)
    {
        // Graph structure of DeltaGraph_t::build: an edge per run of consecutive alignments of one (ref, qry) pair.
        var items = new List<DiffEdgelet>();
        object? edge = null;
        NucmerAlignment? prev = null;
        foreach (var da in m)
        {
            var a = da.Alignment;
            if (edge == null || prev!.Reference != a.Reference || prev.Query != a.Query)
                edge = new object();
            prev = a;
            var e = new DiffEdgelet
            {
                Edge = edge, RefId = a.Reference, QryId = a.Query, IsR = da.IsReferenceLis, IsQ = da.IsQueryLis,
                DirR = a.ReferenceEnd < a.ReferenceStart, DirQ = a.QueryEnd < a.QueryStart,
                LoR = Math.Min(a.ReferenceStart, a.ReferenceEnd), HiR = Math.Max(a.ReferenceStart, a.ReferenceEnd),
                LoQ = Math.Min(a.QueryStart, a.QueryEnd), HiQ = Math.Max(a.QueryStart, a.QueryEnd),
            };
            items.Add(e);
        }

        var rf = new List<DnadiffFeature>();
        foreach (var id in items.Select(i => i.RefId).Distinct(StringComparer.Ordinal).OrderBy(x => x, StringComparer.Ordinal))
            DiffWalk(items.Where(i => i.RefId == id).ToList(), id, refSeqs[id].Length, refPass: true, rf);
        var qf = new List<DnadiffFeature>();
        foreach (var id in items.Select(i => i.QryId).Distinct(StringComparer.Ordinal).OrderBy(x => x, StringComparer.Ordinal))
            DiffWalk(items.Where(i => i.QryId == id).ToList(), id, qrySeqs[id].Length, refPass: false, qf);
        return (rf, qf);
    }

    /// <summary>One sequence of <c>PrintDiff</c>: <paramref name="refPass"/> = the -r walk (the sequence is a reference), else -q.</summary>
    private static void DiffWalk(List<DiffEdgelet> real, string id, long len, bool refPass, List<DnadiffFeature> output)
    {
        // Own coordinate accessors so that the two passes are the same code with R and Q swapped ("same code as above").
        long Lo(DiffEdgelet e) => refPass ? e.LoR : e.LoQ;
        long Hi(DiffEdgelet e) => refPass ? e.HiR : e.HiQ;
        long OLo(DiffEdgelet e) => refPass ? e.LoQ : e.LoR;
        long OHi(DiffEdgelet e) => refPass ? e.HiQ : e.HiR;
        bool Own(DiffEdgelet e) => refPass ? e.IsR : e.IsQ;      // covers this sequence (RLIS for -r)
        bool Other(DiffEdgelet e) => refPass ? e.IsQ : e.IsR;
        string OtherId(DiffEdgelet e) => refPass ? e.QryId : e.RefId;

        var lpad = new DiffEdgelet { LoR = 0, HiR = 0, LoQ = 0, HiQ = 0 };
        var rpad = new DiffEdgelet();
        if (refPass) { rpad.LoR = rpad.HiR = len + 1; rpad.LoQ = rpad.HiQ = long.MaxValue; }
        else { rpad.LoQ = rpad.HiQ = len + 1; rpad.LoR = rpad.HiR = long.MaxValue; }

        var aligns = new List<DiffEdgelet>(real) { lpad, rpad };

        // stpc override: order by (null edge first, other-sequence id, lo of the other sequence), numbering the Other-LIS ones.
        var byOther = aligns.OrderBy(e => e.Edge == null ? 0 : 1)
            .ThenBy(e => e.Edge == null ? "" : OtherId(e), StringComparer.Ordinal)
            .ThenBy(e => OLo(e)).ToList();
        long j = 0;
        foreach (var e in byOther)
            e.Stpc = Other(e) ? j++ : -1;

        var sorted = aligns.OrderBy(e => Lo(e)).ToList();
        var pa = sorted[0];
        var pga = sorted[0];
        long n = sorted.Count;
        for (int i = 1; i < n; i++)
        {
            var a = sorted[i];
            if (!Own(a))
                continue;
            long gap = Lo(a) - Hi(pa) - 1;
            if (a.Edge == null)
                Brk(id, Hi(pa) + 1, Lo(a) - 1);
            else if (Other(a) && a.Edge == pga.Edge)
            {
                if (a.Slope != pga.Slope || a.Stpc != pga.Stpc + pga.Slope)
                {
                    if (a.Slope == pga.Slope)
                        Feature(id, "JMP", Hi(pa) + 1, Lo(a) - 1);
                    else
                        Feature(id, "INV", Hi(pa) + 1, Lo(a) - 1);
                }
                else if (pa == pga)
                {
                    long gapOther = a.IsPositive ? OLo(a) - OHi(pga) - 1 : OLo(pga) - OHi(a) - 1;
                    output.Add(new DnadiffFeature(id, "GAP", Hi(pa) + 1, Lo(a) - 1, gap, gapOther, gap - gapOther));
                }
                else
                    Brk(id, Hi(pa) + 1, Lo(a) - 1);
            }
            else if (!Other(a))
            {
                Brk(id, Hi(pa) + 1, Lo(a) - 1);
                Feature(id, "DUP", Lo(a), Hi(a));
            }
            else if (pga.Edge != null)
            {
                // -r: previous = PGA's query, next = A's query; -q: previous = PA's reference (sic), next = A's reference.
                string prevId = refPass ? OtherId(pga) : OtherId(pa);
                output.Add(new DnadiffFeature(id, "SEQ", Hi(pa) + 1, Lo(a) - 1, Lo(a) - 1 - (Hi(pa) + 1) + 1,
                    PreviousSequence: prevId, NextSequence: OtherId(a)));
            }
            else
                Brk(id, Hi(pa) + 1, Lo(a) - 1);

            if (Other(a))
                pga = a;
            pa = a;
        }

        void Brk(string seq, long s, long e)
        {
            if (e - s + 1 <= 0)
                return;
            output.Add(new DnadiffFeature(seq, "BRK", s, e, e - s + 1));
        }

        void Feature(string seq, string type, long s, long e) => output.Add(new DnadiffFeature(seq, type, s, e, e - s + 1));
    }

    /// <summary>dnadiff.pl accounting of one side's show-diff rows (insertions, tandem insertions, rearrangements, aligned bases).</summary>
    private static DnadiffSideCounts DnadiffSide(IReadOnlyList<DnadiffFeature> features, int breakpoints, ref long alignedBases)
    {
        int nIns = 0, nTIns = 0, rel = 0, trn = 0, inv = 0;
        long sumIns = 0, sumTIns = 0;
        foreach (var f in features)
        {
            long gap = f.Length, ins = gap;
            if (f.Type == "GAP")
            {
                if (f.GapDifference > gap)
                    ins = f.GapDifference;
                if (f.Length <= 0 && f.GapOther <= 0 && f.GapDifference > 0)
                {
                    nTIns++;
                    sumTIns += f.GapDifference;
                }
            }
            if (f.Type != "DUP" && gap > 0)
                alignedBases -= gap;
            if (ins > 0)
            {
                nIns++;
                sumIns += ins;
            }
            if (f.Type == "INV") inv++;
            if (f.Type == "JMP") rel++;
            if (f.Type == "SEQ") trn++;
        }
        return new DnadiffSideCounts(breakpoints, rel, trn, inv, nIns, sumIns, nTIns, sumTIns);
    }

    /// <summary>
    /// Lower-case IUPAC complement of tigrinc.cc (A↔T, C↔G, R↔Y, S, W, M↔K, B↔V, D↔H); every other symbol is only
    /// ASCII-lower-cased (N stays n, '*' and a non-ASCII symbol are unchanged). Shared by <c>Dnadiff</c> and the nucmer
    /// <c>postnuc</c> <c>Reverse_Complement</c>: with ASCII folding the two literal ports' default branches
    /// (<c>other</c> after lower-casing; <c>A-Z</c> lower-cased else unchanged) coincide. U+212A (Kelvin sign) is not k.
    /// </summary>
    private static char IupacComplementLower(char c)
    {
        char lower = SequenceCase.ToLowerAscii(c);
        // tigrinc.cc has no 'u': it stays 'u' (the canonical GetComplementBase maps U -> A). Canonical IUPAC table otherwise
        // (SequenceExtensions.GetComplementBase, non-IUPAC symbols unchanged), folded back to lower case.
        return lower == 'u' ? lower : SequenceCase.ToLowerAscii(SequenceExtensions.GetComplementBase(lower));
    }

    /// <summary>Read_String normalisation: lower case, anything but a letter or '*' becomes 'x'. Index 0 is a sentinel.</summary>
    private static char[] DnadiffLoad(string s, bool reverse)
    {
        var a = new char[s.Length + 2];
        for (int i = 0; i < s.Length; i++)
        {
            char c = 'x';
            if (char.IsAsciiLetter(s[i]))
                c = SequenceCase.ToLowerAscii(s[i]);
            else if (s[i] == '*')
                c = '*';
            a[i + 1] = c;
        }
        if (reverse)
        {
            for (int lo = 1, hi = s.Length; lo <= hi; lo++, hi--)
            {
                char t = a[hi];
                a[hi] = IupacComplementLower(a[lo]);
                a[lo] = IupacComplementLower(t);
            }
        }
        return a;
    }

    /// <summary>
    /// tigrinc.cc IUPAC set mask of a lower-case symbol: the shared <see cref="OverlapAlignment.IupacMask"/> minus the two symbols
    /// the literal table lacks (n and u read 0; N/X wildcards are handled before in <see cref="CompareIupac"/>).
    /// </summary>
    private static int IupacMask(char c) => c is 'n' or 'u' or 'N' or 'U' ? 0 : OverlapAlignment.IupacMask(c);

    /// <summary><c>CompareIUPAC</c> (tigrinc.cc): N/X wildcards, otherwise the IUPAC sets must intersect.</summary>
    private static bool CompareIupac(char x, char y)
    {
        x = SequenceCase.ToLowerAscii(x);
        y = SequenceCase.ToLowerAscii(y);
        if (x == 'n' || x == 'x' || y == 'n' || y == 'x')
            return true;
        return (IupacMask(x) & IupacMask(y)) != 0;
    }

    private sealed class SnpRow
    {
        public long PR, PQ;
        public char CR, CQ;
        public long Buff;
        public string RefId = "", QryId = "";
    }

    /// <summary>show-snps -rlTHC on the 1-to-1 alignments: (ref symbol, query symbol, buffer) of the unambiguous SNPs and indels.</summary>
    private static List<(char R, char Q, long Buff)> DnadiffSnps(
        IReadOnlyList<NucmerAlignment> alignments, Dictionary<string, string> refSeqs, Dictionary<string, string> qrySeqs)
    {
        var forwardR = new Dictionary<string, char[]>(StringComparer.Ordinal);
        var forwardQ = new Dictionary<string, char[]>(StringComparer.Ordinal);
        var reverseR = new Dictionary<string, char[]>(StringComparer.Ordinal);
        var reverseQ = new Dictionary<string, char[]>(StringComparer.Ordinal);
        var perAlignment = new List<(NucmerAlignment A, List<SnpRow> Snps)>();

        static long RevC(long c, long l) => l - c + 1;
        static long Norm(long c, long l, int f) => f < 0 ? RevC(c, l) : c;

        foreach (var a in alignments)
        {
            long lenR = a.ReferenceLength, lenQ = a.QueryLength;
            bool dirR = a.ReferenceEnd < a.ReferenceStart, dirQ = a.QueryEnd < a.QueryStart;
            long loR = Math.Min(a.ReferenceStart, a.ReferenceEnd), hiR = Math.Max(a.ReferenceStart, a.ReferenceEnd);
            long loQ = Math.Min(a.QueryStart, a.QueryEnd), hiQ = Math.Max(a.QueryStart, a.QueryEnd);

            long sR, eR, sQ;
            int frameR = 1, frameQ = 1;
            if (dirR) { sR = RevC(hiR, lenR); eR = RevC(loR, lenR); frameR = -1; } else { sR = loR; eR = hiR; }
            if (dirQ) { sQ = RevC(hiQ, lenQ); frameQ = -1; } else { sQ = loQ; }

            var dr = dirR ? reverseR : forwardR;
            if (!dr.TryGetValue(a.Reference, out var R))
                dr[a.Reference] = R = DnadiffLoad(refSeqs[a.Reference], dirR);
            var dq = dirQ ? reverseQ : forwardQ;
            if (!dq.TryGetValue(a.Query, out var Q))
                dq[a.Query] = Q = DnadiffLoad(qrySeqs[a.Query], dirQ);

            var snps = new List<SnpRow>();
            long rpos = sR, qpos = sQ, remain = eR - sR + 1;

            SnpRow Sub()
            {
                return new SnpRow
                {
                    PR = Norm(rpos - 1, lenR, frameR), PQ = Norm(qpos - 1, lenQ, frameQ),
                    CR = SequenceCase.ToUpperAscii(R[rpos - 1]), CQ = SequenceCase.ToUpperAscii(Q[qpos - 1]),
                    RefId = a.Reference, QryId = a.Query,
                };
            }

            foreach (int d in a.Delta)
            {
                int sign = d > 0 ? 1 : -1;
                long delta = Math.Abs(d);
                long i;
                for (i = 1; i < delta; i++)
                    if (R[rpos++] != Q[qpos++] && !CompareIupac(R[rpos - 1], Q[qpos - 1]))
                        snps.Add(Sub());

                var snp = new SnpRow { RefId = a.Reference, QryId = a.Query };
                if (sign > 0)
                {
                    snp.PR = Norm(rpos, lenR, frameR);
                    snp.PQ = frameQ > 0 ? Norm(qpos - 1, lenQ, frameQ) : Norm(qpos, lenQ, frameQ);
                    snp.CR = SequenceCase.ToUpperAscii(R[rpos++]);
                    snp.CQ = '.';
                    remain -= i;
                }
                else
                {
                    snp.PQ = Norm(qpos, lenQ, frameQ);
                    snp.PR = frameR > 0 ? Norm(rpos - 1, lenR, frameR) : Norm(rpos, lenR, frameR);
                    snp.CR = '.';
                    snp.CQ = SequenceCase.ToUpperAscii(Q[qpos++]);
                    remain -= i - 1;
                }
                snps.Add(snp);
            }

            for (long i = 0; i < remain; i++)
                if (R[rpos++] != Q[qpos++] && !CompareIupac(R[rpos - 1], Q[qpos - 1]))
                    snps.Add(Sub());

            // Sort (pR, pQ) and set the buffers (reference-sorted branch).
            snps = snps.OrderBy(s => s.PR).ThenBy(s => s.PQ).ToList();
            for (int k = 0; k < snps.Count; k++)
            {
                var s = snps[k];
                s.Buff = 1 + Math.Min(s.PR - loR, hiR - s.PR);
                if (k > 0 && s.PR - snps[k - 1].PR < s.Buff)
                    s.Buff = s.PR - snps[k - 1].PR;
                if (k + 1 < snps.Count && snps[k + 1].PR - s.PR < s.Buff)
                    s.Buff = snps[k + 1].PR - s.PR;
            }
            perAlignment.Add((a, snps));
        }

        // CheckSNPs: coverage of every alignment (1-to-1 set) over each reference / query record.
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

        var result = new List<(char, char, long)>();
        foreach (var (a, snps) in perAlignment)
            foreach (var s in snps)
            {
                var rc = refCov[a.Reference];
                var qc = qryCov[a.Query];
                int conR = s.PR >= 0 && s.PR < rc.Length ? rc[s.PR] - 1 : -1;
                int conQ = s.PQ >= 0 && s.PQ < qc.Length ? qc[s.PQ] - 1 : -1;
                if (conR == 0 && conQ == 0)
                    result.Add((s.CR, s.CQ, s.Buff));
            }
        return result;
    }

    #endregion
}
