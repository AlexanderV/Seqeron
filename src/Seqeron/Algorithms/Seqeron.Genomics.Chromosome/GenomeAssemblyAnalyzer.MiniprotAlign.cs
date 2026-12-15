namespace Seqeron.Genomics.Chromosome;

// Literal transcription of C sources: loop-variable updates (S127), nested ternaries (S3358), one-line case bodies (S2681) and merged ifs (S1066) mirror the reference code line by line.
#pragma warning disable S127, S3358, S2681, S1066

// miniprot `mp_align` (align.c, github.com/lh3/miniprot master, read as text): seed filtering (`mp_filter_seed`), 5' extension with X-drop and
// the io_end re-extension of the first exon, global alignment of the gaps between the kept anchors (`mp_align_seq`, ungapped shortcut
// `mp_score_ungapped`), 3' extension with the io_end re-extension of the last exon, `mp_extra_cal` (dp_max, n_iden, n_stop, exons) and
// `mp_extra_stop`. The kernel is NsGlobalGs16b (GenomeAssemblyAnalyzer.MiniprotNasw.cs). options.c `mp_mapopt_init`, index.c `mp_set_spsc`,
// ntseq.c `mp_ntseq_read_spsc` / `mp_ntseq_spsc_get` for --spsc.
public static partial class GenomeAssemblyAnalyzer
{
    /// <summary>Effective kernel settings of a mapping run (<c>mp_map2ns_opt</c> after <c>mp_set_spsc</c>).</summary>
    internal sealed class MiniprotAlignSettings
    {
        public int Go, Ge, Io, IoEnd, Fs, XDrop, EndBonus, Kmer2, MaxExt, MaxIntron;
        public bool MoreDp;
        public NsOptions Ns = new();
        public sbyte[] Mat = [];
        public SpliceTrack? Splice;

        public static MiniprotAlignSettings Create(MiniprotIndex mi, MiniprotMapOptions o)
        {
            var s = new MiniprotAlignSettings
            {
                Go = o.GapOpen, Ge = o.GapExtend, Io = o.IntronOpen, IoEnd = o.IntronOpenEnd, Fs = o.FrameShift,
                XDrop = o.XDrop, EndBonus = o.EndBonus, Kmer2 = o.Kmer2, MaxExt = o.MaxExtension, MaxIntron = o.MaxIntron, MoreDp = o.DebugAlignFilterOff,
            };
            int spMaxBonus = o.SpliceMaxBonus;
            if (o.SpliceScores is not null)
            {
                if (!o.KeepIntronOpen) { s.Io += 10; s.IoEnd += 10; }
                int maxSc = (s.Io + 1) / 2 - 1;
                if (maxSc > s.Io - s.Go) maxSc = s.Io - s.Go;
                if (maxSc > spMaxBonus) maxSc = spMaxBonus;
                s.Splice = SpliceTrack.Read(mi, o.SpliceScores, maxSc);
            }
            s.Mat = NsScoringMatrix(s.Fs);
            var ns = new NsOptions
            {
                Go = s.Go, Ge = s.Ge, Io = s.Io, Fs = s.Fs, XDrop = s.XDrop, EndBonus = s.EndBonus, IeCoef = o.IntronExtensionCoefficient,
                SpNullBonus = o.SpliceNullBonus, Sc = s.Mat, Codon = MiniprotCodonTable(mi.Options.GeneticCode),
            };
            var sp = NsSpliceModel(o.SpliceModel);
            for (int i = 0; i < 6; i++) ns.Sp[i] = (int)(sp[i] * o.SpliceScale + .499f);
            s.Ns = ns;
            return s;
        }
    }

    /// <summary>External splice scores per contig strand (<c>mp_spsc_t</c>: <c>pos&lt;&lt;8 | (score+64)&lt;&lt;1 | acceptor</c>).</summary>
    internal sealed class SpliceTrack
    {
        private readonly ulong[]?[] strands;

        private SpliceTrack(ulong[]?[] strands) => this.strands = strands;

        public static SpliceTrack Read(MiniprotIndex mi, IReadOnlyList<MiniprotSpliceScore> scores, int maxSc)
        {
            if (maxSc > 63) maxSc = 63;
            var lists = new List<ulong>?[mi.ContigCount * 2];
            var ids = new Dictionary<string, int>();
            for (int c = 0; c < mi.ContigCount; c++) ids.TryAdd(mi.ContigId(c), c);
            foreach (var e in scores)
            {
                int score = e.Score;
                if (score > maxSc) score = maxSc;
                if (score < -maxSc) score = -maxSc;
                int type = e.Type == 'D' ? 0 : e.Type == 'A' ? 1 : -1;
                int strand = e.Strand == '+' ? 1 : -1; // the source tests `*q == '+'? 1 : '-'? -1 : 0`: every other character is the minus strand
                if (!ids.TryGetValue(e.Contig, out int cid) || type < 0 || e.Position < 0) continue;
                long pos = e.Position;
                if (strand < 0) pos = mi.ContigLength(cid) - pos;
                if (pos > 0 && pos < mi.ContigLength(cid))
                    (lists[cid << 1 | (strand > 0 ? 0 : 1)] ??= []).Add((ulong)pos << 8 | (ulong)(score + NsSpscOffset) << 1 | (uint)type);
            }
            var arr = new ulong[]?[lists.Length];
            for (int i = 0; i < lists.Length; i++)
                if (lists[i] is { Count: > 0 } l) { l.Sort(); arr[i] = l.ToArray(); }
            return new SpliceTrack(arr);
        }

        private static int FindInterval(ulong[] a, long x)
        {
            int s = 0, e = a.Length;
            if (x < (long)(a[0] >> 8)) return -1;
            while (s < e)
            {
                int mid = s + (e - s) / 2;
                if (x >= (long)(a[mid] >> 8) && (mid + 1 >= a.Length || x < (long)(a[mid + 1] >> 8))) return mid;
                if (x < (long)(a[mid] >> 8)) e = mid; else s = mid + 1;
            }
            throw new MiniprotAssertException("mp_ntseq_find_intv: not found");
        }

        /// <summary><c>mp_ntseq_spsc_get_by_v</c>: the scores of strand <paramref name="vid"/> positions [st, en) (0xff = none).</summary>
        public byte[] Get(MiniprotIndex mi, int vid, long st, long en)
        {
            long len = mi.ContigLength(vid >> 1);
            if (en > len) en = len;
            var sc = new byte[en - st];
            Array.Fill(sc, (byte)0xff);
            var s = strands[vid];
            if (s is null) return sc;
            int l = FindInterval(s, st), r = FindInterval(s, en);
            for (int j = l + 1; j <= r; j++)
            {
                long x = (long)(s[j] >> 8) - st;
                byte score = (byte)(s[j] & 0xff);
                if (x == en - st) continue;
                if (sc[x] == 0xff || sc[x] < score) sc[x] = score;
            }
            return sc;
        }
    }

    /// <summary>A CDS feature of <c>mp_extra_cal</c> (strand coordinates, end exclusive; residues end exclusive).</summary>
    internal sealed record MiniprotFeature(long Vs, long Ve, int Qs, int Qe, int NStop, int NIden, int Score);

    /// <summary>The result of <c>mp_align</c> for one region (<c>mp_extra_t</c> and the updated <c>vs, ve, qs, qe</c>).</summary>
    internal sealed class MiniprotAlignResult
    {
        public long Vs, Ve;
        public int Qs, Qe, DpScore, DpMax, NIden, NPlus, NFs, NStop, Blen, DistStop, DistStart, NExon;
        public List<uint> Cigar = [];
        public List<MiniprotFeature> Exons = [];
        public List<(long Start, long End, uint Op)> Introns = [];
        public long WindowStart, WindowEnd;
        public byte[] Window = [];
        public bool HasStop;
    }

    /// <summary><c>mp_filter_seed</c>: flags (bit 31 of the anchor) the anchors of the tight chain blocks.</summary>
    internal static bool[] MiniprotFilterSeedFlags(IReadOnlyList<MiniprotAnchor> a, int maxAaDist, int minCnt, int kmer2, int trimBack)
    {
        int cnt = a.Count;
        var flag = new bool[cnt];
        int[] qy = new int[cnt];
        for (int q = 0; q < cnt; q++) qy[q] = a[q].Query;
        for (int i = 0; i < cnt; i++)
        {
            int j;
            for (j = i + 1; j < cnt; j++)
            {
                long x0 = a[j - 1].Target, x1 = a[j].Target;
                int y0 = qy[j - 1], y1 = qy[j];
                if ((int)(x1 - x0) % 3 != 0 || x1 - x0 > maxAaDist * 3 || y1 - y0 > maxAaDist)
                    break;
            }
            if (j - i >= minCnt)
            {
                int k, t = qy[j - 1];
                for (k = j - 2; k >= i; k--)
                    if (t - qy[k] >= trimBack)
                        break;
                t = qy[i] + 1 - kmer2;
                for (; i < k; i++)
                    if (qy[i] + 1 - t >= trimBack)
                        break;
                for (; i <= k; i++)
                    flag[i] = true;
                i = j - 1;
            }
        }
        return flag;
    }

    private static int MiniprotScoreUngapped(ReadOnlySpan<byte> nseq, int alen, ReadOnlySpan<byte> aseq, MiniprotAlignSettings s)
    {
        int score = 0;
        for (int i = 0, j = 0; i < alen; i += 3, j++)
        {
            int codon = nseq[i] << 4 | nseq[i + 1] << 2 | nseq[i + 2];
            int ntAa = nseq[i] > 3 || nseq[i + 1] > 3 || nseq[i + 2] > 3 ? NsAmbiguousAa : s.Ns.Codon[codon];
            score += s.Mat[ntAa * 22 + aseq[j]];
        }
        return score;
    }

    private static int MiniprotAlignSeq(MiniprotAlignSettings s, int nlen, ReadOnlySpan<byte> nseq, int alen, ReadOnlySpan<byte> aseq,
        byte[]? ss, int ssOff, List<uint> cigar)
    {
        if (nlen == alen * 3 && alen <= s.Kmer2)
        {
            NsPushCigar(cigar, NsCigarM, alen);
            return MiniprotScoreUngapped(nseq, alen, aseq, s);
        }
        var opt = s.Ns.Clone();
        opt.Flag |= NsFlagCigar;
        var rst = NsGlobalGs16b(nseq, nlen, aseq, alen, opt, ss is null ? default : ss.AsSpan(ssOff), ss is not null);
        foreach (uint c in rst.Cigar) NsPushCigar(cigar, c & 0xf, (int)(c >> 4));
        return rst.Score;
    }

    /// <summary>
    /// <c>mp_align</c> of one region: <paramref name="anchors"/> (target offset relative to <paramref name="vs"/> of the k-mer end, residue of the k-mer end),
    /// returns null when every seed is filtered (miniprot sets <c>cnt = 0</c>) or <c>mp_extra_cal</c> finds an inconsistent <c>--spsc</c> alignment.
    /// </summary>
    internal static MiniprotAlignResult? MiniprotAlignRegion(MiniprotIndex mi, MiniprotAlignSettings s, byte[] protein, int vid, long vs, long ve, int qs, int qe,
        IReadOnlyList<MiniprotAnchor> anchors, int extl0, int extr0)
    {
        int len = protein.Length, cnt = anchors.Count;
        bool[] flags = [];
        int i0 = 0;
        if (!s.MoreDp)
        {
            flags = MiniprotFilterSeedFlags(anchors, 6, 3, s.Kmer2, s.Kmer2 + 1);
            i0 = Array.IndexOf(flags, true);
            if (i0 < 0) return null;
        }

        int extl = s.MaxExt, extr = s.MaxExt;
        if (qs >= 10) extl = s.MaxIntron / 2;
        if (len - qe >= 10) extr = s.MaxIntron / 2;
        if (extl0 > 0) extl = Math.Min(extl, extl0);
        if (extr0 > 0) extr = Math.Min(extr, extr0);
        int cid = vid >> 1;
        bool rev = (vid & 1) != 0;
        long ctgLen = mi.ContigLength(cid);
        long asN = vs > extl ? vs - extl : 0;
        long ae = ve + extr < ctgLen ? ve + extr : ctgLen;
        byte[] nt = MiniprotStrand(mi.Contigs[cid].Nt4, rev ? ctgLen - ae : asN, rev ? ctgLen - asN : ae, rev);
        int lNt = nt.Length;
        byte[]? ss = s.Splice?.Get(mi, vid, asN, ae);
        long vs0 = vs;
        var cigar = new List<uint>();
        int score = 0, ne0 = 0, ae0 = 0;

        { // 5' extension
            long vs1 = vs0 + anchors[i0].Target + 1;
            int as1 = anchors[i0].Query + 1;
            var opt = s.Ns.Clone();
            opt.Flag |= NsFlagExtLeft;
            var rst = NsGlobalGs16b(nt, (int)(vs1 - asN), protein, as1, opt, ss is null ? default : ss, ss is not null);
            int ntLen = rst.NtLen, aaLen = rst.AaLen;
            if (rst.AaLen != as1 && rst.NtLen < s.MaxExt && s.Io > s.IoEnd)
            {
                long asAlt = vs1 - asN > s.MaxExt ? vs1 - s.MaxExt : asN;
                var opt2 = opt.Clone();
                opt2.Io = s.IoEnd;
                var r2 = NsGlobalGs16b(nt.AsSpan((int)(asAlt - asN)), (int)(vs1 - asAlt), protein, as1, opt2,
                    ss is null ? default : ss.AsSpan((int)(asAlt - asN)), ss is not null);
                if (r2.AaLen == as1) { ntLen = r2.NtLen; aaLen = r2.AaLen; }
            }
            vs = vs1 - ntLen;
            qs = as1 - aaLen;
            ne0 = (int)(vs - vs0);
            ae0 = qs;
        }

        if (s.MoreDp)
        { // --dbg-aflt: one global DP over the whole region (ve and qe keep the region's values)
            int off = (int)(vs - asN);
            score += MiniprotAlignSeq(s, (int)(ve - vs), nt.AsSpan(off), qe - ae0, protein.AsSpan(ae0), ss, off, cigar);
        }
        else
        {
            for (int i = i0; i < cnt; i++)
            {
                if (!flags[i]) continue;
                int ne1 = (int)anchors[i].Target + 1, ae1 = anchors[i].Query + 1;
                int off = (int)(ne0 + vs0 - asN);
                score += MiniprotAlignSeq(s, ne1 - ne0, nt.AsSpan(off), ae1 - ae0, protein.AsSpan(ae0), ss, off, cigar);
                ne0 = ne1; ae0 = ae1;
            }
            ve = ne0 + vs0; qe = ae0;
        }

        if (qe < len && ve < ae)
        { // 3' extension
            var opt = s.Ns.Clone();
            opt.Flag |= NsFlagExtRight;
            int off = (int)(ve - asN);
            var rst = NsGlobalGs16b(nt.AsSpan(off), (int)(ae - ve), protein.AsSpan(qe), len - qe, opt, ss is null ? default : ss.AsSpan(off), ss is not null);
            int ntLen = rst.NtLen, aaLen = rst.AaLen;
            if (aaLen < len - qe && ntLen < s.MaxExt && s.Io > s.IoEnd)
            {
                int lExt = (int)(ae - ve < s.MaxExt ? ae - ve : s.MaxExt);
                var opt2 = opt.Clone();
                opt2.Io = s.IoEnd;
                var r2 = NsGlobalGs16b(nt.AsSpan(off), lExt, protein.AsSpan(qe), len - qe, opt2, ss is null ? default : ss.AsSpan(off), ss is not null);
                if (r2.AaLen == len - qe) { ntLen = r2.NtLen; aaLen = r2.AaLen; }
            }
            score += MiniprotAlignSeq(s, ntLen, nt.AsSpan(off), aaLen, protein.AsSpan(qe), ss, off, cigar);
            ve += ntLen; qe += aaLen;
        }

        var res = new MiniprotAlignResult { Vs = vs, Ve = ve, Qs = qs, Qe = qe, DpScore = score, Cigar = cigar, WindowStart = asN, WindowEnd = ae, Window = nt };
        res.DistStop = MiniprotExtraStop(res, nt, mi.Options.GeneticCode, asN, ae);
        res.DistStart = MiniprotExtraStart(res, nt, mi.Options.GeneticCode, asN, ae);
        return MiniprotExtraCal(res, s, nt, lNt - (int)(vs - asN), (int)(vs - asN), protein, len) ? res : null;
    }

    private static int MiniprotCodonAa(ReadOnlySpan<byte> nt, int i, byte[] codon)
        => nt[i] > 3 || nt[i + 1] > 3 || nt[i + 2] > 3 ? NsAmbiguousAa : codon[nt[i] << 4 | nt[i + 1] << 2 | nt[i + 2]];

    private static int MiniprotExtraStop(MiniprotAlignResult r, byte[] nt, GeneticCode? code, long asN, long ae)
    {
        var codon = MiniprotCodonTable(code);
        for (long j = r.Ve; j + 2 < ae; j += 3)
            if (MiniprotCodonAa(nt, (int)(j - asN), codon) == NsStopAa) return (int)(j - r.Ve);
        return -1;
    }

    private static int MiniprotExtraStart(MiniprotAlignResult r, byte[] nt, GeneticCode? code, long asN, long ae)
    {
        var codon = MiniprotCodonTable(code);
        for (long j = r.Vs; j >= asN && j + 2 < ae; j -= 3)
        {
            int aa = MiniprotCodonAa(nt, (int)(j - asN), codon);
            if (aa == NsStopAa) break;
            if (aa == 12) return (int)(r.Vs - j);
        }
        return -1;
    }

    /// <summary><c>mp_extra_cal</c>: counts and features of the alignment; false when the CIGAR does not span the region (<c>--spsc</c> inconsistency).</summary>
    private static bool MiniprotExtraCal(MiniprotAlignResult r, MiniprotAlignSettings s, byte[] ntAll, int lNt, int ntOff, byte[] aa, int qlen)
    {
        var nt = ntAll.AsSpan(ntOff);
        int aaBase = r.Qs;
        var codon = s.Ns.Codon;
        bool hasStop = r.Qe == qlen && r.DistStop == 0;
        r.HasStop = hasStop;
        int nIntron = 0;
        foreach (uint c in r.Cigar)
        {
            uint op = c & 0xf;
            if (op == NsCigarN || op == NsCigarU || op == NsCigarV) nIntron++;
        }
        r.NExon = nIntron + 1;
        int nl = 0, al = 0, nIden0 = 0, nStop0 = 0, score0 = 0, qs0 = r.Qs;
        long vs0 = r.Vs;
        r.Blen = r.NIden = r.NPlus = r.NFs = r.NStop = 0;
        int dpMax = 0;
        foreach (uint cg in r.Cigar)
        {
            uint op = cg & 0xf;
            int len = (int)(cg >> 4), len3 = len * 3;
            if (op == NsCigarM)
            {
                for (int i = nl, j = al, l = 0; l < len; l++, j++, i += 3)
                {
                    int ntAa = MiniprotCodonAa(nt, i, codon);
                    int aaAa = aa[aaBase + j];
                    int sc = s.Mat[ntAa * 22 + aaAa];
                    if (ntAa == NsStopAa) r.NStop++;
                    if (ntAa == aaAa) r.NIden++;
                    if (sc > 0) r.NPlus++;
                    dpMax += sc;
                }
                nl += len3; al += len; r.Blen += len3;
            }
            else if (op == NsCigarI)
            {
                dpMax -= s.Go + s.Ge * len;
                al += len; r.Blen += len3;
            }
            else if (op == NsCigarD)
            {
                for (int i = nl, l = 0; l < len; l++, i += 3)
                    if (MiniprotCodonAa(nt, i, codon) == NsStopAa) r.NStop++;
                dpMax -= s.Go + s.Ge * len;
                nl += len3; r.Blen += len3;
            }
            else if (op == NsCigarF)
            {
                dpMax -= s.Fs;
                nl += len; r.Blen += len; r.NFs++;
            }
            else if (op == NsCigarG)
            {
                dpMax -= s.Fs;
                nl += len; al++; r.Blen += 3; r.NFs++;
            }
            else if (op == NsCigarN || op == NsCigarU || op == NsCigarV)
            {
                if (op == NsCigarU || op == NsCigarV)
                {
                    byte n1 = nt[nl], n2, n3;
                    if (op == NsCigarU) { n2 = nt[nl + len - 2]; n3 = nt[nl + len - 1]; }
                    else { n2 = nt[nl + 1]; n3 = nt[nl + len - 1]; }
                    int ntAa = n1 > 3 || n2 > 3 || n3 > 3 ? NsAmbiguousAa : codon[n1 << 4 | n2 << 2 | n3];
                    int aaAa = aa[aaBase + al];
                    int sc = s.Mat[ntAa * 22 + aaAa];
                    if (ntAa == NsStopAa) r.NStop++;
                    if (ntAa == aaAa) r.NIden++;
                    if (sc > 0) r.NPlus++;
                    dpMax += sc;
                    r.Blen += 3;
                }
                long ve0 = op == NsCigarN ? r.Vs + nl : op == NsCigarU ? r.Vs + nl + 1 : r.Vs + nl + 2;
                r.Exons.Add(new MiniprotFeature(vs0, ve0, qs0, r.Qs + al, r.NStop - nStop0, r.NIden - nIden0, dpMax - score0));
                // the intron proper lies between the end of this exon and the start of the next one (a phase-1/2 operator also spans the
                // split codon's nucleotides: 1 + intron + 2 for U, 2 + intron + 1 for V)
                if (op == NsCigarN) vs0 = r.Vs + nl + len;
                else if (op == NsCigarU) vs0 = r.Vs + nl + len - 2;
                else vs0 = r.Vs + nl + len - 1;
                r.Introns.Add((ve0, vs0 - 1, op));
                qs0 = r.Qs + al; nStop0 = r.NStop; score0 = dpMax; nIden0 = r.NIden;
                nl += len; al += op != NsCigarN ? 1 : 0;
            }
        }
        r.Exons.Add(new MiniprotFeature(vs0, r.Vs + nl, qs0, r.Qs + al, r.NStop - nStop0, r.NIden - nIden0, dpMax - score0));
        r.DpMax = dpMax;
        return nl == r.Ve - r.Vs && al == r.Qe - r.Qs;
    }
}
