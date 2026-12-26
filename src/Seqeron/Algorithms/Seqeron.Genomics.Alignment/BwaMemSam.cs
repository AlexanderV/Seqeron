using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>A read handed to <c>bwa mem</c>: the name (a trailing <c>/digit</c> is removed), the bases, the Phred+33 qualities (<c>null</c> for FASTA) and the FASTA/FASTQ comment.</summary>
public sealed record BwaMemRead(string Name, string Sequence, string? Quality = null, string? Comment = null);

/// <summary>A user-given insert-size distribution (<c>bwa mem -I mean[,std[,max[,min]]]</c>, FR orientation only).</summary>
public sealed record BwaMemInsertSize(double Mean, double? StandardDeviation = null, int? Max = null, int? Min = null);

/// <summary>The output switches of <c>bwa mem</c>.</summary>
public sealed record BwaMemSamOptions
{
    /// <summary><c>-a</c>: output all alignments, secondary ones as separate records (flag 0x100).</summary>
    public bool AllAlignments { get; init; }

    /// <summary><c>-Y</c>: soft clipping also for supplementary alignments (default: hard clipping).</summary>
    public bool SoftClipSupplementary { get; init; }

    /// <summary><c>-M</c>: mark shorter split hits as secondary (0x100) instead of supplementary (0x800).</summary>
    public bool MarkSplitAsSecondary { get; init; }

    /// <summary><c>-5</c>: for a split alignment take the one with the smallest read coordinate as primary (implies <see cref="KeepSupplementaryMapq"/>).</summary>
    public bool PrimaryIsLeftmost { get; init; }

    /// <summary><c>-q</c>: do not lower the MAPQ of supplementary alignments to that of the primary.</summary>
    public bool KeepSupplementaryMapq { get; init; }

    /// <summary><c>-P</c>: skip pairing (mate rescue is still done unless <see cref="NoRescue"/>).</summary>
    public bool NoPairing { get; init; }

    /// <summary><c>-S</c>: skip mate rescue.</summary>
    public bool NoRescue { get; init; }

    /// <summary><c>-R</c>: the <c>@RG</c> header line (tabs may be written as <c>\t</c>); its ID becomes the <c>RG</c> tag.</summary>
    public string? ReadGroupLine { get; init; }

    /// <summary><c>-C</c>: append the read comment to every record.</summary>
    public bool AppendComment { get; init; }

    /// <summary><c>-V</c>: the FASTA header comment of the reference sequence in an <c>XR</c> tag (tabs become spaces).</summary>
    public bool ReferenceCommentTag { get; init; }

    /// <summary><c>-H</c>: header lines to insert, one entry per <c>-H</c> argument (or per line of a <c>-H</c> file, see <see cref="ReadHeaderFile"/>). As in <c>bwa</c>, an entry not starting with
    /// <c>@</c> is ignored, <c>\t \n \r \\</c> escapes are expanded, and when a line starts with <c>@SQ</c> the <c>@SQ</c> lines of the index are not written.</summary>
    public IReadOnlyList<string>? HeaderLines { get; init; }

    /// <summary>The lines of a <c>-H FILE</c>, for <see cref="HeaderLines"/>.</summary>
    public static IReadOnlyList<string> ReadHeaderFile(string path) => File.ReadAllText(path).Split('\n', StringSplitOptions.RemoveEmptyEntries);

    /// <summary>The <c>CL</c> field of the <c>@PG</c> header line, e.g. <c>bwa mem ref.fa reads.fq</c> (<c>bwa</c> writes its own command line; <c>null</c> = no <c>CL</c> field).</summary>
    public string? CommandLine { get; init; }

    /// <summary>Do not write the <c>@PG</c> header line (the header of the library before <c>@PG</c> was ported).</summary>
    public bool OmitProgramLine { get; init; }

    /// <summary><c>-K</c>: bases per batch (10000000 = the default of one thread); the insert-size distribution of paired reads is estimated per batch.</summary>
    public long BatchBases { get; init; } = 10_000_000;

    /// <summary><c>-I</c>: fixed insert-size distribution instead of the estimate.</summary>
    public BwaMemInsertSize? InsertSize { get; init; }

    internal static BwaMemSamOptions Default { get; } = new();
}

/// <summary>One SAM alignment record written by <c>bwa mem</c>.</summary>
/// <param name="ReadName">QNAME.</param>
/// <param name="Flag">FLAG.</param>
/// <param name="ReferenceName">RNAME (<c>*</c> without coordinate).</param>
/// <param name="Position">POS, 1-based (0 without coordinate).</param>
/// <param name="MapQ">MAPQ.</param>
/// <param name="Cigar">CIGAR (<c>*</c> when unaligned).</param>
/// <param name="MateReferenceName">RNEXT (<c>=</c>, <c>*</c> or a name).</param>
/// <param name="MatePosition">PNEXT.</param>
/// <param name="TemplateLength">TLEN.</param>
/// <param name="Sequence">SEQ (<c>*</c> for secondary records).</param>
/// <param name="Quality">QUAL.</param>
/// <param name="Tags">The optional fields in output order, e.g. <c>NM:i:0</c>.</param>
public sealed record BwaMemSamRecord(
    string ReadName, int Flag, string ReferenceName, long Position, int MapQ, string Cigar, string MateReferenceName, long MatePosition, long TemplateLength,
    string Sequence, string Quality, IReadOnlyList<string> Tags)
{
    /// <summary>The value of the optional field <paramref name="name"/> (the text after <c>XX:t:</c>), or <c>null</c>.</summary>
    public string? Tag(string name)
    {
        foreach (string t in Tags)
            if (t.Length >= 5 && t.AsSpan(0, 2).SequenceEqual(name)) return t[5..];
        return null;
    }

    private int? IntTag(string name) => Tag(name) is { } v ? int.Parse(v, CultureInfo.InvariantCulture) : null;

    /// <summary><c>NM</c>: edit distance.</summary>
    public int? EditDistance => IntTag("NM");

    /// <summary><c>MD</c>: mismatching positions.</summary>
    public string? MismatchString => Tag("MD");

    /// <summary><c>AS</c>: alignment score.</summary>
    public int? AlignmentScore => IntTag("AS");

    /// <summary><c>XS</c>: suboptimal score.</summary>
    public int? SuboptimalScore => IntTag("XS");

    /// <summary>The SAM line without the newline.</summary>
    public string ToSamLine()
    {
        var sb = new StringBuilder();
        sb.Append(ReadName).Append('\t').Append(Flag).Append('\t').Append(ReferenceName).Append('\t').Append(Position).Append('\t').Append(MapQ).Append('\t').Append(Cigar)
            .Append('\t').Append(MateReferenceName).Append('\t').Append(MatePosition).Append('\t').Append(TemplateLength).Append('\t').Append(Sequence).Append('\t').Append(Quality);
        foreach (string t in Tags) sb.Append('\t').Append(t);
        return sb.ToString();
    }

    /// <inheritdoc />
    public override string ToString() => ToSamLine();
}

public sealed partial class BwaMemIndex
{
    private const int FlagSecondary = 0x100, FlagSupplementary = 0x800, FlagSplitAsSecondary = 0x10000;

    /// <summary><c>mem_aln_t</c>.</summary>
    private sealed class Aln
    {
        public int Rid = -1, Flag, MapQ, NM, Score, Sub;
        public long Pos = -1;
        public bool IsRev;
        public List<(int Length, int Op)> Cigar = new();   // 0 M, 1 I, 2 D, 3 S, 4 H
        public string Md = "";
        public string? Xa;
        public bool IsAlt;
        public int AltSc;

        public Aln Copy() => (Aln)MemberwiseClone();
    }

    /// <summary>A read with its 2-bit encoding and its name as <c>bwa</c> sees it.</summary>
    private sealed record Query(string Name, byte[] Seq, string? Qual, string? Comment);

    private static Query Prepare(BwaMemRead read)
    {
        ArgumentNullException.ThrowIfNull(read);
        ArgumentNullException.ThrowIfNull(read.Name);
        ArgumentNullException.ThrowIfNull(read.Sequence);
        if (read.Quality != null && read.Quality.Length != read.Sequence.Length)
            throw new ArgumentException($"Read '{read.Name}': quality and sequence lengths differ.");
        string name = read.Name;
        if (name.Length > 2 && name[^2] == '/' && char.IsAsciiDigit(name[^1])) name = name[..^2];        // trim_readno
        return new Query(name, Encode(read.Sequence), string.IsNullOrEmpty(read.Quality) ? null : read.Quality, read.Comment);
    }

    /// <summary>
    /// The SAM header of <c>bwa mem</c> (<c>bwa_print_sam_hdr</c>): the <c>@SQ</c> lines of the index (<c>AH:*</c> for ALT contigs) unless <c>-H</c> gives <c>@SQ</c> lines, then the
    /// <c>-H</c> lines, then the <c>@RG</c> line, then <c>@PG</c> (<c>ID:bwa PN:bwa VN:0.7.17-r1188</c>, with <c>CL</c> when <see cref="BwaMemSamOptions.CommandLine"/> is given).
    /// </summary>
    public IReadOnlyList<string> SamHeader(BwaMemSamOptions? samOptions = null)
    {
        var inserted = new List<string>();
        foreach (string h in samOptions?.HeaderLines ?? Array.Empty<string>())
            if (h.StartsWith('@')) inserted.AddRange(Unescape(h).Split('\n'));
        if (samOptions?.ReadGroupLine is { } rg) inserted.AddRange(Unescape(Unescape(rg)).Split('\n'));       // bwa_set_rg, then bwa_insert_header
        var lines = new List<string>(_names.Length + inserted.Count);
        if (!inserted.Exists(l => l.StartsWith("@SQ\t", StringComparison.Ordinal)))
            for (int i = 0; i < _names.Length; i++) lines.Add($"@SQ\tSN:{_names[i]}\tLN:{_lengths[i]}{(_isAlt[i] ? "\tAH:*" : "")}");
        lines.AddRange(inserted);
        if (samOptions?.OmitProgramLine != true) lines.Add(ProgramLine(samOptions?.CommandLine));
        return lines;
    }

    private static string ProgramLine(string? commandLine) =>
        "@PG\tID:bwa\tPN:bwa\tVN:0.7.17-r1188" + (string.IsNullOrEmpty(commandLine) ? "" : "\tCL:" + commandLine);

    /// <summary><c>bwa_escape</c>: <c>\t</c>, <c>\n</c>, <c>\r</c> and <c>\\</c>; a backslash before any other character drops both.</summary>
    private static string Unescape(string s)
    {
        if (!s.Contains('\\')) return s;
        var sb = new StringBuilder(s.Length);
        bool escaped = false;
        foreach (char c in s)
        {
            if (escaped)
            {
                escaped = false;
                if (c == 't') sb.Append('\t');
                else if (c == 'n') sb.Append('\n');
                else if (c == 'r') sb.Append('\r');
                else if (c == '\\') sb.Append('\\');
            }
            else if (c == '\\')
            {
                escaped = true;
            }
            else
            {
                sb.Append(c);
            }
        }

        return sb.ToString();
    }

    private static string? ReadGroupId(BwaMemSamOptions sam)
    {
        if (sam.ReadGroupLine == null) return null;
        string line = Unescape(sam.ReadGroupLine);
        if (!line.StartsWith("@RG", StringComparison.Ordinal)) throw new ArgumentException("The read group line must start with @RG.");
        int at = line.IndexOf("\tID:", StringComparison.Ordinal);
        if (at < 0) throw new ArgumentException("The @RG line has no ID field.");
        int end = line.IndexOfAny(new[] { '\t', '\n' }, at + 4);
        return line[(at + 4)..(end < 0 ? line.Length : end)];
    }

    /// <summary>
    /// Single-end <c>bwa mem</c>: the SAM records of every read, in read order. Read <c>i</c> seeds the tie-breaking hash with <c>i</c>, as the program does.
    /// </summary>
    /// <param name="reads">The reads.</param>
    /// <param name="options">Alignment options (<c>null</c> = defaults; see <see cref="BwaMemOptions.ForReadType"/> for <c>-x</c>).</param>
    /// <param name="samOptions">Output switches.</param>
    public IReadOnlyList<IReadOnlyList<BwaMemSamRecord>> AlignSingleEnd(IReadOnlyList<BwaMemRead> reads, BwaMemOptions? options = null, BwaMemSamOptions? samOptions = null)
    {
        ArgumentNullException.ThrowIfNull(reads);
        var opt = options ?? BwaMemOptions.Default;
        var sam = samOptions ?? BwaMemSamOptions.Default;
        var mat = opt.GetMatrix();
        string? rg = ReadGroupId(sam);
        var result = new List<IReadOnlyList<BwaMemSamRecord>>(reads.Count);
        for (int i = 0; i < reads.Count; i++) result.Add(AlignOne(opt, sam, mat, rg, Prepare(reads[i]), i));
        return result;
    }

    /// <summary>One single-end read with the read number <paramref name="id"/> (<c>worker2</c> without <c>MEM_F_PE</c>).</summary>
    private List<BwaMemSamRecord> AlignOne(BwaMemOptions opt, BwaMemSamOptions sam, sbyte[] mat, string? rg, Query q, long id)
    {
        var regs = AlignCore(opt, mat, q.Seq);
        MarkPrimary(opt, regs.Length, regs, id);
        if (sam.PrimaryIsLeftmost) ReorderPrimary5(opt.MinOutputScore, regs);
        return Reg2Sam(opt, sam, mat, rg, q, regs, 0, null);
    }

    /// <summary><c>mem_reorder_primary5</c>.</summary>
    private static void ReorderPrimary5(int t, IList<Reg> a)
    {
        int nPri = 0, leftStart = int.MaxValue, leftK = -1;
        foreach (var p in a)
            if (p.Secondary < 0 && !p.IsAlt && p.Score >= t) ++nPri;
        if (nPri <= 1) return;
        for (int k = 0; k < a.Count; ++k)
        {
            var p = a[k];
            if (p.Secondary >= 0 || p.IsAlt || p.Score < t) continue;
            if (p.Qb < leftStart) { leftStart = p.Qb; leftK = k; }
        }

        if (leftK == 0) return;
        (a[0], a[leftK]) = (a[leftK], a[0]);
        for (int k = 1; k < a.Count; ++k)
        {
            var p = a[k];
            if (p.Secondary == 0) p.Secondary = leftK;
            else if (p.Secondary == leftK) p.Secondary = 0;
            if (p.SecondaryAll == 0) p.SecondaryAll = leftK;
            else if (p.SecondaryAll == leftK) p.SecondaryAll = 0;
        }
    }

    private static int InferBandWidth(int l1, int l2, int score, int a, int q, int r)
    {
        if (l1 == l2 && l1 * a - score < (q + r - a) << 1) return 0;
        int w = (int)((double)((l1 < l2 ? l1 : l2) * a - score - q) / r + 2.0);
        if (w < Math.Abs(l1 - l2)) w = Math.Abs(l1 - l2);
        return w;
    }

    /// <summary>
    /// <c>bwa_gen_cigar2</c>: the banded global alignment of query[qb, qb + lQuery) and the reference [rb, re) (both reversed on the reverse strand so that indels are leftmost).
    /// With <paramref name="cigar"/> also the CIGAR, <c>NM</c> and <c>MD</c>; without it only the score.
    /// </summary>
    private void GenCigar(BwaMemOptions opt, sbyte[] mat, int w0, int lQuery, byte[] query, int qb, long rb, long re, List<(int Length, int Op)>? cigar,
        out int score, out int nm, out string md)
    {
        cigar?.Clear();
        score = 0;
        nm = -1;
        md = "";
        if (lQuery <= 0 || rb >= re || (rb < _lPac && re > _lPac)) return;
        var rseq = GetSeq(rb, re);
        long rlen = rseq.Length;
        if (re - rb != rlen) return;
        var q = new byte[lQuery];
        Array.Copy(query, qb, q, 0, lQuery);
        if (rb >= _lPac)
        {
            Array.Reverse(q);
            Array.Reverse(rseq);
        }

        if (lQuery == re - rb && w0 == 0)
        {
            cigar?.Add((lQuery, 0));
            for (int i = 0; i < lQuery; ++i) score += mat[rseq[i] * 5 + q[i]];
        }
        else
        {
            int maxIns = (int)((double)(((lQuery + 1) >> 1) * mat[0] - opt.GapOpenInsertion) / opt.GapExtendInsertion + 1.0);
            int maxDel = (int)((double)(((lQuery + 1) >> 1) * mat[0] - opt.GapOpenDeletion) / opt.GapExtendDeletion + 1.0);
            int maxGap = maxIns > maxDel ? maxIns : maxDel;
            maxGap = maxGap > 1 ? maxGap : 1;
            int w = (maxGap + Math.Abs((int)rlen - lQuery) + 1) >> 1;
            w = w < w0 ? w : w0;
            int minW = Math.Abs((int)rlen - lQuery) + 3;
            w = w > minW ? w : minW;
            score = cigar == null
                ? BwaMemKsw.GlobalScore(lQuery, q, (int)rlen, rseq, 5, mat, opt.GapOpenDeletion, opt.GapExtendDeletion, opt.GapOpenInsertion, opt.GapExtendInsertion, w)
                : BwaMemKswAlign.Global(lQuery, q, (int)rlen, rseq, 5, mat, opt.GapOpenDeletion, opt.GapExtendDeletion, opt.GapOpenInsertion, opt.GapExtendInsertion, w, cigar);
        }

        if (cigar == null) return;
        string bases = rb < _lPac ? "ACGTN" : "TGCAN";
        var sb = new StringBuilder();
        int x = 0, y = 0, u = 0, mismatches = 0, gaps = 0;
        for (int k = 0; k < cigar.Count; ++k)
        {
            var (len, op) = cigar[k];
            if (op == 0)
            {
                for (int i = 0; i < len; ++i)
                {
                    if (q[x + i] != rseq[y + i])
                    {
                        sb.Append(u).Append(bases[rseq[y + i]]);
                        ++mismatches;
                        u = 0;
                    }
                    else
                    {
                        ++u;
                    }
                }

                x += len;
                y += len;
            }
            else if (op == 2)
            {
                if (k > 0 && k < cigar.Count - 1)
                {
                    sb.Append(u).Append('^');
                    for (int i = 0; i < len; ++i) sb.Append(bases[rseq[y + i]]);
                    u = 0;
                    gaps += len;
                }

                y += len;
            }
            else
            {
                x += len;
                gaps += len;
            }
        }

        sb.Append(u);
        md = sb.ToString();
        nm = mismatches + gaps;
    }

    /// <summary><c>mem_reg2aln</c>: CIGAR, position, MAPQ and scores of a region; <c>null</c> gives the unmapped record.</summary>
    private Aln Reg2Aln(BwaMemOptions opt, sbyte[] mat, byte[] query, Reg? ar)
    {
        var a = new Aln();
        if (ar == null || ar.Rb < 0 || ar.Re < 0) { a.Flag |= 0x4; return a; }
        int lQuery = query.Length;
        int qb = ar.Qb, qe = ar.Qe;
        long rb = ar.Rb, re = ar.Re;
        a.MapQ = ar.Secondary < 0 ? ApproximateMapq(ToRegion(ar), opt) : 0;
        if (ar.Secondary >= 0) a.Flag |= FlagSecondary;
        int tmp = InferBandWidth(qe - qb, (int)(re - rb), ar.Truesc, opt.MatchScore, opt.GapOpenDeletion, opt.GapExtendDeletion);
        int w2 = InferBandWidth(qe - qb, (int)(re - rb), ar.Truesc, opt.MatchScore, opt.GapOpenInsertion, opt.GapExtendInsertion);
        w2 = w2 > tmp ? w2 : tmp;
        if (w2 > opt.BandWidth) w2 = w2 < ar.W ? w2 : ar.W;
        int attempt = 0, lastScore = -(1 << 30), score, nm;
        string md;
        var cigar = new List<(int Length, int Op)>();
        do
        {
            w2 = w2 < opt.BandWidth << 2 ? w2 : opt.BandWidth << 2;
            GenCigar(opt, mat, w2, qe - qb, query, qb, rb, re, cigar, out score, out nm, out md);
            if (score == lastScore || w2 == opt.BandWidth << 2) break;
            lastScore = score;
            w2 <<= 1;
        }
        while (++attempt < 3 && score < ar.Truesc - opt.MatchScore);

        a.NM = nm;
        a.Md = md;
        long pos = Depos(rb < _lPac ? rb : re - 1, out bool isRev);
        a.IsRev = isRev;
        if (cigar.Count > 0)
        {
            // squeeze out leading or trailing deletions
            if (cigar[0].Op == 2) { pos += cigar[0].Length; cigar.RemoveAt(0); }
            else if (cigar[^1].Op == 2) cigar.RemoveAt(cigar.Count - 1);
        }

        if (qb != 0 || qe != lQuery)
        {
            int clip5 = isRev ? lQuery - qe : qb;
            int clip3 = isRev ? qb : lQuery - qe;
            if (clip5 != 0) cigar.Insert(0, (clip5, 3));
            if (clip3 != 0) cigar.Add((clip3, 3));
        }

        a.Cigar = cigar;
        a.Rid = Pos2Rid(pos);
        a.Pos = pos - _offsets[a.Rid];
        a.Score = ar.Score;
        a.Sub = ar.Sub > ar.Csub ? ar.Sub : ar.Csub;
        a.IsAlt = ar.IsAlt;
        a.AltSc = ar.AltSc;
        return a;
    }

    private static int PrimaryIndex(double dropRatio, IReadOnlyList<Reg> a, int i)
    {
        int k = a[i].SecondaryAll;
        return k >= 0 && a[i].Score >= a[k].Score * dropRatio ? k : -1;
    }

    /// <summary><c>mem_gen_alt</c>: the <c>XA</c> value of every primary region that has few enough near-best secondary hits.</summary>
    private string?[] GenerateAlternativeHits(BwaMemOptions opt, sbyte[] mat, byte[] query, IReadOnlyList<Reg> a)
    {
        var result = new string?[a.Count];
        var count = new int[a.Count];
        var hasAlt = new bool[a.Count];
        int total = 0;
        double dropRatio = opt.XaDropRatio;
        for (int i = 0; i < a.Count; ++i)
        {
            int r = PrimaryIndex(dropRatio, a, i);
            if (r >= 0) { ++count[r]; ++total; if (a[i].IsAlt) hasAlt[r] = true; }
        }

        if (total == 0) return result;
        for (int i = 0; i < a.Count; ++i)
        {
            int r = PrimaryIndex(dropRatio, a, i);
            if (r < 0 || count[r] > opt.EffectiveMaxXaHitsAlt || (!hasAlt[r] && count[r] > opt.MaxXaHits)) continue;
            var t = Reg2Aln(opt, mat, query, a[i]);
            var sb = new StringBuilder(result[r]);
            sb.Append(_names[t.Rid]).Append(',').Append(t.IsRev ? '-' : '+').Append(t.Pos + 1).Append(',');
            AppendCigar(sb, t.Cigar);
            sb.Append(',').Append(t.NM).Append(';');
            result[r] = sb.ToString();
        }

        return result;
    }

    private static void AppendCigar(StringBuilder sb, List<(int Length, int Op)> cigar)
    {
        foreach (var (len, op) in cigar) sb.Append(len).Append("MIDSH"[op]);
    }

    private static int ReferenceSpan(List<(int Length, int Op)> cigar)
    {
        int l = 0;
        foreach (var (len, op) in cigar)
            if (op is 0 or 2) l += len;
        return l;
    }

    private static void AppendRecordCigar(StringBuilder sb, BwaMemSamOptions sam, bool isAlt, List<(int Length, int Op)> cigar, int which)
    {
        if (cigar.Count == 0) { sb.Append('*'); return; }
        foreach (var (len, op) in cigar)
        {
            int c = op;
            if (!sam.SoftClipSupplementary && !isAlt && (c == 3 || c == 4)) c = which != 0 ? 4 : 3;
            sb.Append(len).Append("MIDSH"[c]);
        }
    }

    /// <summary><c>mem_reg2sam</c>.</summary>
    private List<BwaMemSamRecord> Reg2Sam(BwaMemOptions opt, BwaMemSamOptions sam, sbyte[] mat, string? rg, Query s, IReadOnlyList<Reg> a, int extraFlag, Aln? mate)
    {
        string?[]? xa = sam.AllAlignments ? null : GenerateAlternativeHits(opt, mat, s.Seq, a);
        var aa = new List<Aln>();
        int l = 0;
        for (int k = 0; k < a.Count; ++k)
        {
            var p = a[k];
            if (p.Secondary >= 0 && !sam.AllAlignments) continue;
            int primaryScore = p.Secondary >= 0 && p.Secondary < int.MaxValue ? a[p.Secondary].Score : 0;
            if (!BwaMemIndex.IsReportedRegion(opt, p.Score, p.Secondary, p.IsAlt, primaryScore)) continue;
            var q = Reg2Aln(opt, mat, s.Seq, p);
            q.Xa = xa?[k];
            q.Flag |= extraFlag;
            if (p.Secondary >= 0) q.Sub = -1;
            if (l != 0 && p.Secondary < 0) q.Flag |= sam.MarkSplitAsSecondary ? FlagSplitAsSecondary : FlagSupplementary;
            if (!(sam.KeepSupplementaryMapq || sam.PrimaryIsLeftmost) && l != 0 && !p.IsAlt && q.MapQ > aa[0].MapQ) q.MapQ = aa[0].MapQ;
            ++l;
            aa.Add(q);
        }

        var records = new List<BwaMemSamRecord>(Math.Max(aa.Count, 1));
        if (aa.Count == 0)
        {
            var t = Reg2Aln(opt, mat, s.Seq, null);
            t.Flag |= extraFlag;
            records.Add(ToRecord(sam, rg, s, new[] { t }, 0, mate));
        }
        else
        {
            for (int k = 0; k < aa.Count; ++k) records.Add(ToRecord(sam, rg, s, aa, k, mate));
        }

        return records;
    }

    /// <summary><c>printf("%.3f")</c> of a non-negative value: an exact tie (a multiple of 1/16 with odd numerator) goes to the even digit.</summary>
    private static string Fixed3(double v)
    {
        double sixteenths = v * 16;
        bool tie = sixteenths == Math.Floor(sixteenths) && ((long)sixteenths & 1) == 1;
        return tie
            ? Math.Round((decimal)v, 3, MidpointRounding.ToEven).ToString("F3", CultureInfo.InvariantCulture)
            : v.ToString("F3", CultureInfo.InvariantCulture);
    }

    /// <summary><c>mem_aln2sam</c>.</summary>
    private BwaMemSamRecord ToRecord(BwaMemSamOptions sam, string? rg, Query s, IReadOnlyList<Aln> list, int which, Aln? mate)
    {
        var p = list[which].Copy();
        var m = mate?.Copy();
        p.Flag |= m != null ? 0x1 : 0;
        p.Flag |= p.Rid < 0 ? 0x4 : 0;
        p.Flag |= m != null && m.Rid < 0 ? 0x8 : 0;
        if (p.Rid < 0 && m != null && m.Rid >= 0) { p.Rid = m.Rid; p.Pos = m.Pos; p.IsRev = m.IsRev; p.Cigar = new(); }
        if (m != null && m.Rid < 0 && p.Rid >= 0) { m.Rid = p.Rid; m.Pos = p.Pos; m.IsRev = p.IsRev; m.Cigar = new(); }
        p.Flag |= p.IsRev ? 0x10 : 0;
        p.Flag |= m != null && m.IsRev ? 0x20 : 0;

        int flag = (p.Flag & 0xffff) | ((p.Flag & FlagSplitAsSecondary) != 0 ? FlagSecondary : 0);
        var sb = new StringBuilder();
        string rname = "*", cigar = "*";
        long position = 0;
        int mapq = 0;
        if (p.Rid >= 0)
        {
            rname = _names[p.Rid];
            position = p.Pos + 1;
            mapq = p.MapQ;
            AppendRecordCigar(sb, sam, p.IsAlt, p.Cigar, which);
            cigar = sb.ToString();
        }

        string rnext = "*";
        long pnext = 0, tlen = 0;
        if (m != null && m.Rid >= 0)
        {
            rnext = p.Rid == m.Rid ? "=" : _names[m.Rid];
            pnext = m.Pos + 1;
            if (p.Rid == m.Rid)
            {
                long p0 = p.Pos + (p.IsRev ? ReferenceSpan(p.Cigar) - 1 : 0);
                long p1 = m.Pos + (m.IsRev ? ReferenceSpan(m.Cigar) - 1 : 0);
                if (m.Cigar.Count != 0 && p.Cigar.Count != 0) tlen = -(p0 - p1 + Math.Sign(p0 - p1));
            }
        }

        string seq = "*", qual = "*";
        if ((p.Flag & FlagSecondary) == 0)
        {
            int qb = 0, qe = s.Seq.Length;
            if (p.Cigar.Count != 0 && which != 0 && !sam.SoftClipSupplementary && !p.IsAlt)
            {
                var first = p.Cigar[0];
                var last = p.Cigar[^1];
                if (first.Op is 3 or 4) { if (p.IsRev) qe -= first.Length; else qb += first.Length; }
                if (last.Op is 3 or 4) { if (p.IsRev) qb += last.Length; else qe -= last.Length; }
            }

            var bases = new char[qe - qb];
            char[]? quals = s.Qual != null ? new char[qe - qb] : null;
            for (int i = 0; i < bases.Length; i++)
            {
                if (!p.IsRev)
                {
                    bases[i] = "ACGTN"[s.Seq[qb + i]];
                    if (quals != null) quals[i] = s.Qual![qb + i];
                }
                else
                {
                    bases[i] = "TGCAN"[s.Seq[qe - 1 - i]];
                    if (quals != null) quals[i] = s.Qual![qe - 1 - i];
                }
            }

            seq = new string(bases);
            if (quals != null) qual = new string(quals);
        }

        var tags = new List<string>(8);
        if (p.Cigar.Count != 0)
        {
            tags.Add("NM:i:" + p.NM.ToString(CultureInfo.InvariantCulture));
            tags.Add("MD:Z:" + p.Md);
        }

        if (m != null && m.Cigar.Count != 0)
        {
            sb.Clear().Append("MC:Z:");
            AppendRecordCigar(sb, sam, m.IsAlt, m.Cigar, which);
            tags.Add(sb.ToString());
        }

        if (p.Score >= 0) tags.Add("AS:i:" + p.Score.ToString(CultureInfo.InvariantCulture));
        if (p.Sub >= 0) tags.Add("XS:i:" + p.Sub.ToString(CultureInfo.InvariantCulture));
        if (rg != null) tags.Add("RG:Z:" + rg);
        if ((p.Flag & FlagSecondary) == 0)
        {
            sb.Clear().Append("SA:Z:");
            bool any = false;
            for (int i = 0; i < list.Count; ++i)
            {
                var r = list[i];
                if (i == which || (r.Flag & FlagSecondary) != 0) continue;
                any = true;
                sb.Append(_names[r.Rid]).Append(',').Append(r.Pos + 1).Append(',').Append(r.IsRev ? '-' : '+').Append(',');
                AppendCigar(sb, r.Cigar);
                sb.Append(',').Append(r.MapQ).Append(',').Append(r.NM).Append(';');
            }

            if (any) tags.Add(sb.ToString());
            if (p.AltSc > 0) tags.Add("pa:f:" + Fixed3((double)p.Score / p.AltSc));
        }

        if (p.Xa != null) tags.Add("XA:Z:" + p.Xa);
        if (sam.AppendComment && !string.IsNullOrEmpty(s.Comment)) tags.Add(s.Comment);
        if (sam.ReferenceCommentTag && p.Rid >= 0 && _annotations[p.Rid].Length != 0) tags.Add("XR:Z:" + _annotations[p.Rid].Replace('\t', ' '));
        return new BwaMemSamRecord(s.Name, flag, rname, position, mapq, cigar, rnext, pnext, tlen, seq, qual, tags);
    }
}
