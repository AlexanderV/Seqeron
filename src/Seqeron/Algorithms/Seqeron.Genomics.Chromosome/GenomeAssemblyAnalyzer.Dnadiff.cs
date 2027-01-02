using System.Globalization;
using System.Text;
using Seqeron.Genomics.Alignment;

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
        /// <summary>The <c>.report</c> text (<see cref="FormatDnadiffReport"/>) when requested by a caller (MCP <c>reportText</c>); <c>null</c> otherwise.</summary>
        public string? ReportText { get; init; }

        /// <summary>AlignedBases / TotalBases · 100 of the reference (0 when empty).</summary>
        public double ReferenceAlignedPercent => ReferenceBases > 0 ? (double)ReferenceAlignedBases / ReferenceBases * 100.0 : 0.0;

        /// <summary>AlignedBases / TotalBases · 100 of the query.</summary>
        public double QueryAlignedPercent => QueryBases > 0 ? (double)QueryAlignedBases / QueryBases * 100.0 : 0.0;
    }

    #endregion

    #region Dnadiff .report text

    /// <summary>
    /// The text of dnadiff's <c>.report</c> file: the <c>printf</c> layout of <c>MakeReport</c> in <c>mummer4/mummer scripts/dnadiff.pl</c>
    /// — the two delta header lines and a blank line, the <c>%-15s %20s %20s</c> column header <c>[REF]</c>/<c>[QRY]</c>, the sections
    /// <c>[Sequences]</c>, <c>[Bases]</c>, <c>[Alignments]</c> (1-to-1 and M-to-M), <c>[Feature Estimates]</c> and <c>[SNPs]</c>
    /// (TotalSNPs, TotalGSNPs, TotalIndels, TotalGIndels with the per-pair rows), counts as <c>%20d</c>, averages as <c>%20.4f</c>
    /// and percentages as <c>%10d(%.4f%%)</c> in a <c>%20s</c> column; every line ends with <c>\n</c>. Numbers are formatted as C's
    /// <c>printf</c> does (exact binary value, round-half-even), independent of the culture.
    /// </summary>
    /// <remarks>
    /// The delta header of the report is the first two lines of the delta file (<c>&lt;reference path&gt; &lt;query path&gt;</c> and <c>NUCMER</c>);
    /// the typed report holds no paths, so they are parameters. dnadiff.pl iterates <c>keys %rqSNPs</c>, whose order Perl leaves undefined
    /// (it varies per run); the rows are emitted here in the fixed order of the hash literal in the script: reference symbols
    /// <c>. A C G T</c>, query symbols likewise (a pair with equal symbols does not exist). The query column of
    /// <c>AlignedSeqs</c> divides by the query count but is guarded by the reference count (a typo preserved from the script): a
    /// non-empty reference with an empty query dies in Perl with a division by zero and throws here.
    /// </remarks>
    /// <param name="report">The report of <see cref="Dnadiff(IEnumerable{ValueTuple{string, string}}, IEnumerable{ValueTuple{string, string}}, DnadiffOptions?)"/>.</param>
    /// <param name="referencePath">First word of the delta header line (nucmer's reference file argument).</param>
    /// <param name="queryPath">Second word of the delta header line.</param>
    /// <param name="mummer323Format">
    /// false (default) = the MUMmer 4 layout (<c>%20.4f</c> averages, <c>%.4f%%</c> percentages); true = the layout of the MUMmer 3.23 <c>dnadiff</c> script, which prints
    /// every average and percentage with two decimals (<c>%20.2f</c>, <c>%.2f%%</c>). 3.23 emits the SNP pair rows in Perl hash order (different on every run);
    /// the fixed order described above is kept.
    /// </param>
    /// <returns>The <c>.report</c> text.</returns>
    /// <exception cref="InvalidOperationException">Non-empty reference but no query records (Perl: illegal division by zero).</exception>
    public static string FormatDnadiffReport(DnadiffReport report, string referencePath = "reference", string queryPath = "query", bool mummer323Format = false)
    {
        ArgumentNullException.ThrowIfNull(report);
        ArgumentNullException.ThrowIfNull(referencePath);
        ArgumentNullException.ThrowIfNull(queryPath);
        if (report.ReferenceSequences != 0 && report.QuerySequences == 0)
            throw new InvalidOperationException("Illegal division by zero (dnadiff.pl AlignedSeqs query percentage).");

        var sb = new StringBuilder();
        int dec = mummer323Format ? 2 : 4;
        string Pair(long n, double pct) => PrintfD(n, 10) + "(" + PrintfF(pct, dec) + "%)";
        void Row(string label, string a, string b) =>
            sb.Append(label.PadRight(15)).Append(' ').Append(a.PadLeft(20)).Append(' ').Append(b.PadLeft(20)).Append('\n');
        void RowD(string label, long a, long b) => Row(label, a.ToString(CultureInfo.InvariantCulture), b.ToString(CultureInfo.InvariantCulture));
        void RowF(string label, double a, double b) => Row(label, PrintfF(a, dec), PrintfF(b, dec));
        static double Pc(long part, long whole) => whole != 0 ? (double)part / whole * 100.0 : 0.0;

        sb.Append(referencePath).Append(' ').Append(queryPath).Append('\n').Append("NUCMER\n").Append('\n');
        Row("", "[REF]", "[QRY]");
        sb.Append("[Sequences]\n");
        RowD("TotalSeqs", report.ReferenceSequences, report.QuerySequences);
        Row("AlignedSeqs",
            Pair(report.ReferenceAlignedSequences, Pc(report.ReferenceAlignedSequences, report.ReferenceSequences)),
            Pair(report.QueryAlignedSequences, report.ReferenceSequences != 0 ? (double)report.QueryAlignedSequences / report.QuerySequences * 100.0 : 0.0));
        Row("UnalignedSeqs",
            Pair(report.ReferenceSequences - report.ReferenceAlignedSequences, Pc(report.ReferenceSequences - report.ReferenceAlignedSequences, report.ReferenceSequences)),
            Pair(report.QuerySequences - report.QueryAlignedSequences, Pc(report.QuerySequences - report.QueryAlignedSequences, report.QuerySequences)));

        sb.Append("\n[Bases]\n");
        RowD("TotalBases", report.ReferenceBases, report.QueryBases);
        Row("AlignedBases",
            Pair(report.ReferenceAlignedBases, Pc(report.ReferenceAlignedBases, report.ReferenceBases)),
            Pair(report.QueryAlignedBases, Pc(report.QueryAlignedBases, report.QueryBases)));
        Row("UnalignedBases",
            Pair(report.ReferenceBases - report.ReferenceAlignedBases, Pc(report.ReferenceBases - report.ReferenceAlignedBases, report.ReferenceBases)),
            Pair(report.QueryBases - report.QueryAlignedBases, Pc(report.QueryBases - report.QueryAlignedBases, report.QueryBases)));

        sb.Append("\n[Alignments]\n");
        void Alignments(string label, DnadiffAlignmentSummary a)
        {
            RowD(label, a.Count, a.Count);
            RowD("TotalLength", a.ReferenceTotalLength, a.QueryTotalLength);
            RowF("AvgLength", a.ReferenceAverageLength, a.QueryAverageLength);
            RowF("AvgIdentity", a.AverageIdentity, a.AverageIdentity);
        }

        Alignments("1-to-1", report.OneToOne);
        sb.Append('\n');
        Alignments("M-to-M", report.ManyToMany);

        sb.Append("\n[Feature Estimates]\n");
        RowD("Breakpoints", report.Reference.Breakpoints, report.Query.Breakpoints);
        RowD("Relocations", report.Reference.Relocations, report.Query.Relocations);
        RowD("Translocations", report.Reference.Translocations, report.Query.Translocations);
        RowD("Inversions", report.Reference.Inversions, report.Query.Inversions);
        sb.Append('\n');
        RowD("Insertions", report.Reference.Insertions, report.Query.Insertions);
        RowD("InsertionSum", report.Reference.InsertionSum, report.Query.InsertionSum);
        RowF("InsertionAvg", report.Reference.InsertionAverage, report.Query.InsertionAverage);
        sb.Append('\n');
        RowD("TandemIns", report.Reference.TandemInsertions, report.Query.TandemInsertions);
        RowD("TandemInsSum", report.Reference.TandemInsertionSum, report.Query.TandemInsertionSum);
        RowF("TandemInsAvg", report.Reference.TandemInsertionAverage, report.Query.TandemInsertionAverage);

        sb.Append("\n[SNPs]\n");
        AppendSnpRows(sb, "TotalSNPs", report.TotalSnps, report.VariantCounts, Row, RowD, Pair);
        sb.Append('\n');
        AppendSnpRows(sb, "TotalGSNPs", report.TotalGoodSnps, report.GoodVariantCounts, Row, RowD, Pair);
        sb.Append('\n');
        AppendIndelRows(sb, "TotalIndels", report.TotalIndels, report.VariantCounts, Row, RowD, Pair);
        sb.Append('\n');
        AppendIndelRows(sb, "TotalGIndels", report.TotalGoodIndels, report.GoodVariantCounts, Row, RowD, Pair);
        return sb.ToString();
    }

    private static readonly string[] DnadiffSymbolOrder = [".", "A", "C", "G", "T"];

    private static string[] DnadiffSymbols(IReadOnlyDictionary<string, int> counts)
    {
        // keys of the Perl hash: the literal symbols plus any other symbol that occurred (sorted for determinism)
        var extra = counts.Keys.SelectMany(k => k.Select(c => c.ToString())).Distinct()
            .Where(c => !DnadiffSymbolOrder.Contains(c)).OrderBy(c => c, StringComparer.Ordinal);
        return [.. DnadiffSymbolOrder, .. extra];
    }

    /// <summary>
    /// A key of the Perl hash <c>%rqSNPs</c>: the literal 5x5 table (<c>. A C G T</c>, different symbols) plus every observed pair and its reverse
    /// (<c>$rqSNPs{$q}{$r} = 0</c>); a pair of an IUPAC symbol with a base outside those does not exist and prints no row.
    /// </summary>
    private static bool DnadiffPairExists(IReadOnlyDictionary<string, int> counts, string r, string q) =>
        (DnadiffSymbolOrder.Contains(r) && DnadiffSymbolOrder.Contains(q)) || counts.ContainsKey(r + q) || counts.ContainsKey(q + r);

    private static void AppendVariantRows(
        StringBuilder sb, string label, int total, IReadOnlyDictionary<string, int> counts, Func<string, string, bool> select,
        Action<string, string, string> row, Action<string, long, long> rowD, Func<long, double, string> pair)
    {
        int Count(string first, string second) => counts.TryGetValue(first + second, out int v) ? v : 0;
        double Pc(int part) => total != 0 ? (double)part / total * 100.0 : 0.0;
        var symbols = DnadiffSymbols(counts);
        rowD(label, total, total);
        foreach (string r in symbols)
            foreach (string q in symbols)
                if (r != q && select(r, q) && DnadiffPairExists(counts, r, q))
                    row(r + q, pair(Count(r, q), Pc(Count(r, q))), pair(Count(q, r), Pc(Count(q, r))));
    }

    /// <summary>TotalSNPs / TotalGSNPs and the pair rows with both symbols a base.</summary>
    private static void AppendSnpRows(StringBuilder sb, string label, int total, IReadOnlyDictionary<string, int> counts,
        Action<string, string, string> row, Action<string, long, long> rowD, Func<long, double, string> pair) =>
        AppendVariantRows(sb, label, total, counts, (r, q) => r != "." && q != ".", row, rowD, pair);

    /// <summary>TotalIndels / TotalGIndels: the rows <c>X.</c> then the rows <c>.X</c> (dnadiff.pl's two loops).</summary>
    private static void AppendIndelRows(StringBuilder sb, string label, int total, IReadOnlyDictionary<string, int> counts,
        Action<string, string, string> row, Action<string, long, long> rowD, Func<long, double, string> pair)
    {
        AppendVariantRows(sb, label, total, counts, (_, q) => q == ".", row, rowD, pair);
        int Count(string first, string second) => counts.TryGetValue(first + second, out int v) ? v : 0;
        double Pc(int part) => total != 0 ? (double)part / total * 100.0 : 0.0;
        var symbols = DnadiffSymbols(counts);
        foreach (string q in symbols)
            if (q != "." && DnadiffPairExists(counts, ".", q))
                row("." + q, pair(Count(".", q), Pc(Count(".", q))), pair(Count(q, "."), Pc(Count(q, "."))));
    }

    private static string PrintfD(long v, int width) => v.ToString(CultureInfo.InvariantCulture).PadLeft(width);

    /// <summary>C <c>printf("%.{digits}f")</c> of a finite or special double: the exact binary value rounded half-to-even in decimal (culture-independent).</summary>
    public static string PrintfF(double v, int digits)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(digits);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(digits, 1100); // a double has at most 1074 fraction digits
        if (double.IsNaN(v)) return "nan";
        if (double.IsInfinity(v)) return v > 0 ? "inf" : "-inf";
        bool neg = v < 0 || (v == 0 && double.IsNegative(v));
        long bits = BitConverter.DoubleToInt64Bits(Math.Abs(v));
        int exp = (int)((bits >> 52) & 0x7FF);
        long frac = bits & 0xFFFFFFFFFFFFFL;
        if (exp == 0) exp++; else frac |= 1L << 52;
        exp -= 1075; // value = frac * 2^exp
        var num = new System.Numerics.BigInteger(frac) * System.Numerics.BigInteger.Pow(10, digits);
        System.Numerics.BigInteger q;
        if (exp >= 0) q = num << exp;
        else
        {
            var den = System.Numerics.BigInteger.One << -exp;
            q = System.Numerics.BigInteger.DivRem(num, den, out var rem);
            var twice = rem * 2;
            int cmp = twice.CompareTo(den);
            if (cmp > 0 || (cmp == 0 && !q.IsEven)) q += 1;
        }

        string digitsStr = q.ToString(CultureInfo.InvariantCulture);
        if (digitsStr.Length <= digits) digitsStr = new string('0', digits - digitsStr.Length + 1) + digitsStr;
        string res = digits == 0 ? digitsStr : digitsStr[..^digits] + "." + digitsStr[^digits..];
        return neg ? "-" + res : res;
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
    /// <para>Differences: std::sort of show-diff is the libstdc++ introsort (<see cref="LibstdcxxSort"/>) applied in turn to the same vector, as in the binary. The
    /// partner order of SEQ rows across query records follows the first appearance of the node in the delta (C++ orders the nodes by address, i.e. allocation order).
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

        // The show-diff sorts compare node POINTERS (EdgeletIdQLoQCmp_t / EdgeletIdRLoRCmp_t); the nodes are allocated while the delta is read, so the
        // pointer order is the order of first appearance in the delta file (reference nodes and query nodes separately), not the ordinal id order.
        var refRank = new Dictionary<string, int>(StringComparer.Ordinal);
        var qryRank = new Dictionary<string, int>(StringComparer.Ordinal);
        foreach (var i in items)
        {
            refRank.TryAdd(i.RefId, refRank.Count);
            qryRank.TryAdd(i.QryId, qryRank.Count);
        }

        var rf = new List<DnadiffFeature>();
        foreach (var id in items.Select(i => i.RefId).Distinct(StringComparer.Ordinal).OrderBy(x => x, StringComparer.Ordinal))
            DiffWalk(items.Where(i => i.RefId == id).ToList(), id, refSeqs[id].Length, refPass: true, rf, qryRank);
        var qf = new List<DnadiffFeature>();
        foreach (var id in items.Select(i => i.QryId).Distinct(StringComparer.Ordinal).OrderBy(x => x, StringComparer.Ordinal))
            DiffWalk(items.Where(i => i.QryId == id).ToList(), id, qrySeqs[id].Length, refPass: false, qf, refRank);
        return (rf, qf);
    }

    /// <summary>One sequence of <c>PrintDiff</c>: <paramref name="refPass"/> = the -r walk (the sequence is a reference), else -q.</summary>
    private static void DiffWalk(List<DiffEdgelet> real, string id, long len, bool refPass, List<DnadiffFeature> output, Dictionary<string, int> otherRank)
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
        // EdgeletIdQLoQCmp_t / EdgeletIdRLoRCmp_t (node pointer order = first appearance in the delta), then EdgeletLoRCmp_t / EdgeletLoQCmp_t on the SAME vector.
        LibstdcxxSort.Sort(aligns, (x, y) =>
        {
            if (x.Edge != null && y.Edge != null)
            {
                int c = otherRank[OtherId(x)].CompareTo(otherRank[OtherId(y)]);
                if (c != 0)
                    return c < 0;
            }
            else if (x.Edge == null && y.Edge != null)
                return true;
            else if (x.Edge != null && y.Edge == null)
                return false;
            return OLo(x) < OLo(y);
        });
        long j = 0;
        foreach (var e in aligns)
            e.Stpc = Other(e) ? j++ : -1;

        LibstdcxxSort.Sort(aligns, (x, y) => Lo(x) < Lo(y));
        var sorted = aligns;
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

    /// <summary>show-snps -rlTHC on the 1-to-1 alignments: (ref symbol, query symbol, buffer) of the unambiguous SNPs and indels (<see cref="ShowSnps"/>).</summary>
    private static List<(char R, char Q, long Buff)> DnadiffSnps(
        IReadOnlyList<NucmerAlignment> alignments, Dictionary<string, string> refSeqs, Dictionary<string, string> qrySeqs)
        => ShowSnpsCore(alignments, refSeqs, qrySeqs, new ShowSnpsOptions { OmitAmbiguous = true })
            .Select(s => (s.ReferenceBase, s.QueryBase, s.Buffer)).ToList();

    #endregion
}
