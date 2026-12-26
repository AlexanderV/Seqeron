using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

// The display of one local alignment of the ssearch36 report (B09 WP114g, row R15-14f): the consensus of the two sequences with their flanking context (calc_cons_u / pre_fill_cons / post_fill_cons), the match symbols
// (align_type, a_mark.h), the numbered display lines (discons), the text maps (disgraph), the coordinates (calc_coord) and the encodings of -m 9c / 9C / 9B / 8CC (calc_code). Ported from the Apache-2.0 sources of
// FASTA 36.3.8i (cal_cons2.c, c_dispn.c, compacc2.c align_type); see THIRD-PARTY-NOTICES.md. The annotation paths of the program (-V) are not part of it.

/// <summary>The options of the display that the report reads (the program's <c>a_struct</c> and <c>m_msg</c> fields).</summary>
internal sealed class Ssearch36DisplayOptions
{
    public int LineLength { get; set; } = 60;     // aln.llen (-w)
    public int Context { get; set; } = 30;        // aln.llcntx (-W, default llen / 2 as -w sets it)
    public bool ContextSet { get; set; }          // aln.llcntx_set
    public bool ShowAll { get; set; }             // -a
    public int NameLength { get; set; } = 6;      // -C
    public int MarkX { get; set; }
    public int ShowCode { get; set; }
    public bool NtAlign { get; set; }             // -U
    public int PamXIdSim { get; set; }            // -XN / -XX
    public int QueryOffset { get; set; }          // m_msp->q_offset + (q_off - 1) + (sq0off - 1)
    public int GapOpen { get; set; }              // positive
    public int GapExtend { get; set; }
    public string SequenceType { get; set; } = "protein";   // sqtype
}

internal static partial class Ssearch36Display
{
    // defs.h
    internal const int MxAType = 7;
    internal const int MxASep = 8;
    internal const int MxAMap = 16;
    internal const int MxHtml = 32;
    internal const int MxM9Summ = 64;
    internal const int MxM10Form = 128;
    internal const int MxM11Out = 256;
    internal const int MxM8Out = 512;
    internal const int MxM8Comment = 1024;
    internal const int MxMBlast = 2048;
    internal const int MxMBlast2 = 4096;
    internal const int MxAnnotCoord = 16384;
    internal const int MxAnnotMid = 32768;
    internal const int MxResAlignScore = 1 << 20;
    internal const int MxM8BtabLen = 1 << 21;
    internal const int MxM8BtabSim = 1 << 22;
    internal const int MxM8BtabRaw = 1 << 23;

    internal const int ShowCodeId = 1;
    internal const int ShowCodeIdd = 2;
    internal const int ShowCodeAlign = 4;
    internal const int ShowCodeCigar = 8;
    internal const int ShowCodeBtop = 16;
    internal const int ShowCodeMask = 12;
    internal const int ShowCodeExt = 16;

    // a_mark.h
    private const int MNeg = 1, MZero = 2, MPos = 3, MIdent = 4, MDel = 5;

    private static readonly string[] MapSym =
    [
        "  ..: ",   // 0
        " Xxx  ",   // 1
        "    . ",   // 2
        " mzp=-",   // 3: 10a
        "  ..:-",   // 4: 10b
        " <z>=-",   // 5: calc_code
        "   += ",   // 6: blast
    ];

    /// <summary>The geometry of one displayed alignment (the program's a_struct fields set by calc_coord and the consensus).</summary>
    internal sealed class Geometry
    {
        public int Amin0, Amax0, Amin1, Amax1;
        public int Smin0, Smin1;
        public long QOffset, LOffset;
        public long DStart0, DStop0, DStart1, DStop1;
        public long QStartOff, QEndOff, LStartOff, LEndOff;
        public bool QlRev, LlRev;
        public int LlMult = 1;
        public int Frame;
    }

    /// <summary>aln_func_vals + calc_coord: the display coordinates of the alignment.</summary>
    public static Geometry CalcCoord(Ssearch36Alignment a, int n0, int n1, long qOffset, long lOffset, bool reverseQuery)
    {
        var g = new Geometry { QlRev = reverseQuery, Amin0 = a.Min0, Amax0 = a.Max0, Amin1 = a.Min1, Amax1 = a.Max1 };
        long qlSgn, qfx0, qfxn;
        if (g.QlRev)
        {
            g.QStartOff = qOffset + n0;
            g.QEndOff = qOffset + 1;
            qOffset += n0;
            qlSgn = -1;
            qfx0 = 0;
            qfxn = 1;
        }
        else
        {
            g.QStartOff = qOffset + 1;
            g.QEndOff = qOffset + n0;
            qlSgn = 1;
            qfx0 = 1;
            qfxn = 0;
        }

        g.LStartOff = lOffset + 1;
        g.LEndOff = lOffset + n1;
        g.QOffset = qOffset;
        g.LOffset = lOffset;
        g.DStart0 = qOffset + qlSgn * g.Amin0 + qfx0;
        g.DStop0 = qOffset + qlSgn * g.Amax0 + qfxn;
        g.DStart1 = lOffset + g.Amin1 * g.LlMult + 1;
        g.DStop1 = lOffset + g.Amax1 * g.LlMult;
        return g;
    }

    /// <summary>align_type: the class of an aligned pair and the counts of the alignment.</summary>
    private static int AlignType(int score, char sp0, char sp1, Ssearch36DisplayOptions o, Ssearch36Alignment? aln)
    {
        int val;
        if (score < 0)
        {
            val = MNeg;
        }
        else if (score == 0)
        {
            val = MZero;
            if (aln is not null)
                aln.NSim++;
        }
        else
        {
            val = MPos;
            if (aln is not null)
            {
                aln.NSim++;
                aln.NPos++;
            }
        }

        char u0 = char.ToUpperInvariant(sp0), u1 = char.ToUpperInvariant(sp1);
        if (o.PamXIdSim > 0 && ((o.NtAlign && u0 == 'N' && u1 == 'N') || (!o.NtAlign && u0 == 'X' && u1 == 'X')))
        {
            val = MPos;
            if (aln is not null)
                aln.NSim++;
        }

        if (aln is not null)
            aln.NMismatch++;
        if (u0 == u1)
        {
            val = MIdent;
            if (aln is not null)
            {
                aln.NIdent++;
                aln.NMismatch--;
            }
        }
        else if (o.NtAlign)
        {
            if ((u0 == 'T' && u1 == 'U') || (u0 == 'U' && u1 == 'T'))
            {
                val = MIdent;
                if (aln is not null)
                {
                    aln.NIdent++;
                    aln.NMismatch--;
                }
            }
            else if (aln is not null && u0 == 'N')
            {
                aln.NGapQ++;
            }
            else if (aln is not null && u1 == 'N')
            {
                aln.NGapL++;
            }
        }

        if (aln is not null && o.PamXIdSim < 0 && ((o.NtAlign && u0 == 'N' && u1 == 'N') || (!o.NtAlign && u0 == 'X' && u1 == 'X')))
        {
            aln.NIdent--;
            aln.NMismatch++;
        }

        return val;
    }

    /// <summary>The consensus lines of an alignment with their context (the output of calc_cons_a).</summary>
    internal sealed class Consensus
    {
        public char[] Seq0 = [], Seq1 = [];
        public int[] Sym = [];
        public int[] CummScore = [];
        public int Nc;     // the length of the display (mins + lenc + nd)
        public int Strlen0;   // the length of the string seqc0 / seqc1 of the program (it is longer than Nc when a sequence overwritten by the next one is shown)
        public int Strlen1;
        public int Maxc;      // the size of one of the three arrays (seqc0, seqc1, seqca) of the program
        public int Mins;      // the columns of the context left of the alignment
        public int Extent1;   // the bytes of seqc1 the program wrote (the NUL of the copy included)
        public int Lc;     // the length of the alignment (lenc)
    }

    /// <summary>calc_cons_u with CALC_CONS: the displayed columns of the alignment and its context; sets the identity counts of <paramref name="aln"/>.</summary>
    public static Consensus BuildConsensus(int[] aa0, int[] aa1, Ssearch36Alignment aln, Geometry g, Ssearch36DisplayOptions o, int[,] table, char[] letters, bool wantScores, int sequenceLength = -1)
    {
        int n0 = aa0.Length, n1 = sequenceLength >= 0 ? sequenceLength : aa1.Length;
        g.Amin0 = aln.Min0;
        g.Amax0 = aln.Max0;
        g.Amin1 = aln.Min1;
        g.Amax1 = aln.Max1;

        int cap = aln.NRes + 4 * o.LineLength + 4;
        if (o.ShowAll)
            cap = aln.NRes + Math.Max(aln.Min0, aln.Min1) + Math.Max(n0 - aln.Max0, n1 - aln.Max1) + 4;
        cap = Math.Max(cap, aln.NRes + n0 + n1 + 8 * o.LineLength + 16);
        var c0 = new List<char>(cap);
        var c1 = new List<char>(cap);
        var ca = new List<int>(cap);
        var cs = new List<int>(cap);

        int mins = PreFill(aa0, aa1, aln, g, o, letters, c0, c1, ca, cs, out _);

        aln.NIdent = aln.NMismatch = aln.NPos = aln.NSim = aln.NGapQ = aln.NGapL = 0;
        int lenc = 0, op = 0, i0 = aln.Min0, i1 = aln.Min1, rp = 0;
        var res = aln.Res;
        while (i0 < aln.Max0 || i1 < aln.Max1)
        {
            int next = rp < res.Count ? res[rp] : 0;
            if (op == 0 && next == 0)
            {
                rp++;
                lenc++;
                int itmp = table[aa0[i0], aa1[i1]];
                char s0 = letters[aa0[i0]], s1 = letters[aa1[i1]];
                c0.Add(s0);
                c1.Add(s1);
                ca.Add(AlignType(itmp, s0, s1, o, aln));
                if (wantScores)
                    cs.Add(itmp);
                i0++;
                i1++;
            }
            else
            {
                bool first = false;
                if (op == 0)
                {
                    op = next;
                    rp++;
                    first = true;
                }

                if (wantScores)
                    cs.Add((first ? -o.GapOpen : 0) - o.GapExtend);
                if (op > 0)
                {
                    c1.Add(letters[aa1[i1]]);
                    c0.Add('-');
                    ca.Add(MDel);
                    i1++;
                    op--;
                    lenc++;
                    aln.NGapQ++;
                }
                else
                {
                    c1.Add('-');
                    c0.Add(letters[aa0[i0]]);
                    ca.Add(MDel);
                    i0++;
                    op++;
                    lenc++;
                    aln.NGapL++;
                }
            }
        }

        int nd = PostFill(aa0, aa1, n1, aln, o, letters, mins, lenc, c0, c1, ca, cs, out int strlen0, out int strlen1, out int extent1);
        var cons = new Consensus { Seq0 = [.. c0], Seq1 = [.. c1], Sym = [.. ca], CummScore = [.. cs], Lc = lenc, Nc = mins + lenc + nd, Strlen0 = strlen0, Strlen1 = strlen1, Mins = mins, Extent1 = extent1, Maxc = o.ShowAll ? aln.NRes + Math.Max(aln.Min0, aln.Min1) + Math.Max(n0 - aln.Max0, n1 - aln.Max1) + 4 : aln.NRes + 4 * o.LineLength + 4 };
        aln.Lc = lenc;
        return cons;
    }

    // pre_fill_cons: the context left of the alignment
    private static int PreFill(int[] aa0, int[] aa1, Ssearch36Alignment a, Geometry g, Ssearch36DisplayOptions o, char[] letters, List<char> c0, List<char> c1, List<int> ca, List<int> cs, out int smins)
    {
        int mins;
        string Copy(int[] aa, int from, int count)
        {
            // aancpy: copies up to the count and up to the first NUL (the complement of X is the code 0); the array of the program stays zero behind it
            var sb = new StringBuilder(count);
            bool stop = false;
            for (int i = 0; i < count; i++)
            {
                int code = from + i >= 0 && from + i < aa.Length ? aa[from + i] : -1;
                stop |= code < 0 || letters[code] == '\0';
                sb.Append(stop ? '\0' : letters[code]);
            }

            return sb.ToString();
        }

        if (Math.Min(a.Min0, a.Min1) < o.LineLength || o.ShowAll)
        {
            smins = 0;
            if (a.Min0 >= a.Min1)
            {
                mins = o.ShowAll ? a.Min0 : Math.Min(a.Min0, o.Context);
                c0.AddRange(Copy(aa0, a.Min0 - mins, mins));
                g.Smin0 = a.Min0 - mins;
                if (mins - a.Min1 > 0)
                {
                    c1.AddRange(new string(' ', mins - a.Min1));
                    c1.AddRange(Copy(aa1, 0, a.Min1));
                    g.Smin1 = 0;
                }
                else
                {
                    c1.AddRange(Copy(aa1, a.Min1 - mins, mins));
                    g.Smin1 = a.Min1 - mins;
                }
            }
            else
            {
                mins = o.ShowAll ? a.Min1 : Math.Min(a.Min1, o.Context);
                c1.AddRange(Copy(aa1, a.Min1 - mins, mins));
                g.Smin1 = a.Min1 - mins;
                if (mins - a.Min0 > 0)
                {
                    c0.AddRange(new string(' ', mins - a.Min0));
                    c0.AddRange(Copy(aa0, 0, a.Min0));
                    g.Smin0 = 0;
                }
                else
                {
                    c0.AddRange(Copy(aa0, a.Min0 - mins, mins));
                    g.Smin0 = a.Min0 - mins;
                }
            }
        }
        else
        {
            mins = Math.Min(o.Context, Math.Min(a.Min0, a.Min1));
            smins = mins;
            g.Smin0 = a.Min0 - smins;
            g.Smin1 = a.Min1 - smins;
            c0.AddRange(Copy(aa0, a.Min0 - mins, mins));
            c1.AddRange(Copy(aa1, a.Min1 - mins, mins));
        }

        for (int i = 0; i < mins; i++)
        {
            ca.Add(0);
            cs.Add(0);
        }

        smins = 0;
        return mins;
    }

    // post_fill_cons: the context right of the alignment. The program writes into one array of characters: aancpy copies residues up to the count AND up to the first NUL (a negative count copies up to the NUL), memset blanks a range that
    // starts at the end of the alignment plus the (possibly negative) count of the residues left: a sequence whose alignment reaches beyond its length (a sequence that the next one overwrote) has its last aligned residues blanked.
    private static int PostFill(int[] aa0, int[] aa1, int nn1, Ssearch36Alignment a, Ssearch36DisplayOptions o, char[] letters, int mins, int lenc, List<char> c0, List<char> c1, List<int> ca, List<int> cs, out int strlen0, out int strlen1, out int extent1)
    {
        int n0 = aa0.Length;
        int nd;
        if (!o.ContextSet)
        {
            int ns = mins + lenc + o.LineLength;
            int itmp = ns % o.LineLength;
            ns -= itmp;
            if (itmp > o.LineLength / 2)
                ns += o.LineLength;
            nd = ns - (mins + lenc);
        }
        else
        {
            nd = o.Context;
        }

        if (nd > Math.Max(n0 - a.Max0, nn1 - a.Max1))
            nd = Math.Max(n0 - a.Max0, nn1 - a.Max1);
        int cur = mins + lenc;

        int Put(List<char> dst, int at, int[] aa, int from, int count)
        {
            // aancpy; returns the number of characters copied
            int p = at;
            for (int i = from; count-- != 0 && i >= 0 && i < aa.Length && aa[i] >= 0 && letters[aa[i]] != '\0'; i++)
            {
                SetChar(dst, p++, letters[aa[i]]);
            }

            return p - at;
        }

        // the length of the string in the array after the copy of c characters at cur and the blanks over [cur + cnt, cur + nd) (memset after the aancpy overwrites its NUL)
        int Len(int c, int cnt, bool blanked) => blanked && c >= cnt && c < nd ? cur + nd : cur + c;

        // memset of blanks; the arrays seqc0, seqc1, seqca are one block of the program: a start before seqc1 writes into the end of seqc0 (far behind the displayed columns), a start before seqc0 outside the block
        static void Blank(List<char> dst, int at, int count, bool second)
        {
            if (count > 0 && at < 0 && !second)
                throw new FastaShuffleStatistics.UndefinedBehaviourException("The display of a sequence that ends before the start of the alignment writes before the buffer of the display (invalid write; refused).");
            for (int i = 0; i < count; i++)
            {
                if (at + i >= 0)
                    SetChar(dst, at + i, ' ');
            }
        }

        int c0n, c1n;
        bool b0, b1;
        int cnt0 = n0 - a.Max0, cnt1 = nn1 - a.Max1;
        if (o.ShowAll)
        {
            nd = Math.Max(n0 - a.Max0, nn1 - a.Max1);
            c0n = Put(c0, cur, aa0, a.Max0, cnt0);
            c1n = Put(c1, cur, aa1, a.Max1, cnt1);
            Blank(c0, cur + cnt0, nd - cnt0, false);
            Blank(c1, cur + cnt1, nd - cnt1, true);
            b0 = b1 = true;
        }
        else
        {
            if (nd - cnt0 > 0)
            {
                c0n = Put(c0, cur, aa0, a.Max0, cnt0);
                Blank(c0, cur + cnt0, nd - cnt0, false);
                b0 = true;
            }
            else
            {
                c0n = Put(c0, cur, aa0, a.Max0, nd);
                b0 = false;
            }

            if (nd - cnt1 > 0)
            {
                c1n = Put(c1, cur, aa1, a.Max1, cnt1);
                Blank(c1, cur + cnt1, nd - cnt1, true);
                b1 = true;
            }
            else
            {
                c1n = Put(c1, cur, aa1, a.Max1, nd);
                b1 = false;
            }
        }

        strlen0 = Len(c0n, cnt0, b0);
        strlen1 = Len(c1n, cnt1, b1);
        extent1 = Math.Max(cur + c1n + 1, b1 ? cur + nd : 0);

        // the display reads mins + lenc + nd characters
        foreach (var l in new[] { c0, c1 })
        {
            while (l.Count < cur + nd)
                l.Add('\0');
            if (l.Count > cur + nd)
                l.RemoveRange(cur + nd, l.Count - (cur + nd));
        }

        for (int i = 0; i < nd; i++)
        {
            ca.Add(0);
            cs.Add(0);
        }

        return nd;
    }

    private static void SetChar(List<char> dst, int at, char c)
    {
        while (dst.Count <= at)
            dst.Add('\0');
        dst[at] = c;
    }

    /// <summary>calc_fpercent_id (single-precision arithmetic of the program).</summary>
    public static float PercentId(float scale, int nIdent, int nAlen, int totIdent, float fail)
    {
        if (nAlen <= 0)
            return fail;
        float fId = (float)nIdent / (float)nAlen;
        if (totIdent != 0 && nIdent != nAlen)
        {
            const float decimalLimit = 0.999f;
            if (fId > decimalLimit)
                fId = decimalLimit;
        }

        return scale * fId;
    }

    private static string MapSymbols(Ssearch36DisplayOptions o)
    {
        string map = MapSym[0];
        int atype = o.MarkX & MxAType;
        if (atype == 1)
            map = MapSym[1];
        else if (atype == 2)
            map = MapSym[2];
        else if ((o.MarkX & MxM10Form) != 0)
            map = MapSym[4];
        if ((o.MarkX & MxMBlast) != 0)
            map = MapSym[6];
        return map;
    }

    /// <summary>discons: the numbered alignment lines.</summary>
    public static void DisCons(StringBuilder fd, Ssearch36DisplayOptions o, Consensus cons, Geometry g, int n0, int n1, string name0, string name1, int nml, bool dnaAlign)
    {
        int nc = cons.Nc;
        char[] seqc0 = cons.Seq0, seqc1 = cons.Seq1;
        int[] seqca = cons.Sym;
        int qlsgn = g.QlRev ? -1 : 1, qfx0 = g.QlRev ? 0 : 1, qfxn = g.QlRev ? 1 : 0;
        const int llsgn = 1, lfx0 = 1, lfxn = 0;
        int llfact = 1, qlfact = 1;
        string name01 = (o.MarkX & MxAType) == 2 ? name1 : string.Empty;
        int ioff0 = g.Smin0, ioff00 = ioff0, ioff1 = g.Smin1, ioff10 = ioff1;
        int lLlen = o.LineLength;
        if ((o.MarkX & MxM9Summ) != 0 && o.ShowCode != 1)
            lLlen += 40;
        string mapSym = MapSymbols(o);
        long ComputeQ0(int i0, int del0) => g.QOffset + (long)qlsgn * ioff00 + (long)qlsgn * qlfact * (i0 - del0 - ioff00);

        if ((o.MarkX & MxAMap) != 0 && (o.MarkX & MxAType) == 7)
            return;

        if ((o.MarkX & MxASep) != 0)
        {
            fd.Append('>').Append(name0).Append(" ..\n");
            int i;
            for (i = 0; i < nc && seqc0[i] != '\0'; i++)
            {
                fd.Append(seqc0[i]);
                if (i % 50 == 49)
                    fd.Append('\n');
            }

            if ((i - 1) % 50 != 49)
                fd.Append('\n');
            fd.Append('>').Append(name1).Append(" ..\n");
            for (i = 0; i < nc && seqc1[i] != '\0'; i++)
            {
                fd.Append(seqc1[i]);
                if (i % 50 == 49)
                    fd.Append('\n');
            }

            if ((i - 1) % 50 != 49)
                fd.Append('\n');
            return;
        }

        if ((o.MarkX & MxM10Form) != 0)
        {
            DisConsTagged(fd, o, cons, g, n0, n1, name0, name1, mapSym);
            return;
        }

        if ((o.MarkX & MxResAlignScore) != 0)
        {
            int del0r = 0, del1r = 0, tot = 0;
            fd.Append('>').Append(name0).Append('\t').Append(name1).Append('\t').Append(o.SequenceType == "protein" ? "aa" : "nt").Append("0\t").Append(o.SequenceType == "protein" ? "aa" : "nt").Append("1\tscore\ttotal\n");
            for (int ic = 0; ic < nc; ic++, ioff0++, ioff1++)
            {
                if (seqc0[ic] == ' ' || seqc0[ic] == '-' || seqc0[ic] == '/' || seqc0[ic] == '\\')
                    del0r++;
                if (seqc1[ic] == ' ' || seqc1[ic] == '-' || seqc1[ic] == '/' || seqc1[ic] == '\\')
                    del1r++;
                tot += cons.CummScore[ic];
                fd.Append(g.QOffset + qlsgn * (ioff0 - del0r) * g.LlMult + qfx0).Append('\t')
                  .Append(g.LOffset + llsgn * (ioff1 - del1r) + lfx0).Append('\t')
                  .Append(seqc0[ic]).Append('\t').Append(seqc1[ic]).Append('\t')
                  .Append(cons.CummScore[ic]).Append('\t').Append(tot).Append('\n');
            }

            return;
        }

        bool blast = (o.MarkX & MxMBlast) != 0;
        string blank;
        string afmt;
        string afmt0 = string.Empty;
        int digitLen = 0;
        if (!blast)
        {
            if (nml > 6)
            {
                blank = new string(' ', nml - 6);
                afmt = "%-" + nml.ToString(CultureInfo.InvariantCulture) + "s %s\n";
            }
            else
            {
                blank = string.Empty;
                afmt = "%-6s %s\n";
            }
        }
        else
        {
            long qDigitMax = qlsgn > 0 ? g.Smin0 + (g.Amax0 - g.Amin0) : g.Smin0;
            qDigitMax = g.QOffset + qlsgn * qDigitMax + 1L;
            long sDigitMax = g.Smin1 + (g.Amax1 - g.Amin1);
            sDigitMax = g.LOffset + g.Frame + llsgn * g.LlMult * sDigitMax + 1L;
            digitLen = Math.Max(Math.Max(qDigitMax, sDigitMax).ToString(CultureInfo.InvariantCulture).Length, 4);
            blank = new string(' ', digitLen + 6);
            afmt = string.Empty;
            afmt0 = "%-10s  %s\n";
        }

        bool qfFlag = g.DStart0 < g.DStop0;
        bool sfFlag = g.DStart1 < g.DStop1;
        int ic0 = 0, del0 = 0, del1 = 0;
        long qqoff = 0, lloff = 0;
        int linesCount = (nc + lLlen - 1) / lLlen;
        for (int il = 0; il < linesCount; il++)
        {
            int loff = il * lLlen;
            int lend = Math.Min(lLlen, nc - loff);
            bool ll0 = false, ll1 = false;
            var cl0buf = new char[lend + 40];
            var cl1buf = new char[lend + 40];
            Array.Fill(cl0buf, ' ');
            Array.Fill(cl1buf, ' ');
            // clinep[k] = cline[k + 1]: the helper writes at clinep index (the program's cline[1 + index])
            void Put(char[] buf, int index, string text)
            {
                // sprintf(&clinep[index], "%8ld", value) followed by clinep[index + 8] = ' '
                for (int k = 0; k < text.Length; k++)
                {
                    int p = index + 1 + k;
                    if (p >= 0 && p < buf.Length)
                        buf[p] = text[k];
                }

                int term = index + 1 + 8;
                if (term >= 0 && term < buf.Length)
                    buf[term] = ' ';
            }

            long qStart = g.QOffset + (long)qlsgn * ioff00 + (long)qlsgn * qlfact * (ioff0 - del0 - ioff00) + (qfFlag ? 1 : 0);
            long sStart = g.LOffset + (long)llsgn * g.LlMult * ioff10 + (long)llsgn * llfact * (ioff1 - del1 - ioff10) + (sfFlag ? 1 : 0);
            var line0 = new char[lend];
            var line1 = new char[lend];
            var line2 = new char[lend];
            for (int i = 0; i < lend; i++, ic0++, ioff0++, ioff1++)
            {
                bool cl0 = true, cl1 = true, rl0 = true, rl1 = true;
                line0[i] = seqc0[ic0];
                if (seqc0[ic0] == '-' || seqc0[ic0] == '\\' || seqc0[ic0] == '/')
                {
                    del0++;
                    cl0 = rl0 = false;
                }

                line2[i] = seqc1[ic0];
                if (seqc1[ic0] == '-' || seqc1[ic0] == '\\' || seqc1[ic0] == '/')
                {
                    del1++;
                    cl1 = rl1 = false;
                }

                if (seqc0[ic0] == ' ')
                {
                    del0++;
                    cl0 = rl0 = false;
                }
                else
                {
                    ll0 = true;
                }

                if (seqc1[ic0] == ' ')
                {
                    del1++;
                    cl1 = rl1 = false;
                }
                else
                {
                    ll1 = true;
                }

                qqoff = ComputeQ0(ioff0, del0);
                if (cl0 && Mod(qqoff, 10) == 9)
                {
                    Put(cl0buf, i - qfxn, (qqoff + 1).ToString(CultureInfo.InvariantCulture).PadLeft(8));
                }
                else if (cl0 && qqoff == -1)
                {
                    Put(cl0buf, i - qfxn, "0".PadLeft(8));
                }
                else if (rl0 && Mod(qqoff + 1, 10) == 0)
                {
                    Put(cl0buf, i - qfxn, (qqoff + 1).ToString(CultureInfo.InvariantCulture).PadLeft(8));
                }

                lloff = g.LOffset + (long)llsgn * g.LlMult * ioff10 + (long)llsgn * llfact * (ioff1 - del1 - ioff10);
                if (cl1 && Mod(lloff, 10) == 9)
                {
                    Put(cl1buf, i - lfxn, (lloff + 1).ToString(CultureInfo.InvariantCulture).PadLeft(8));
                }
                else if (cl1 && lloff == -1)
                {
                    Put(cl1buf, i, "0".PadLeft(8));
                }
                else if (rl1 && Mod(lloff + 1, 10) == 0)
                {
                    Put(cl1buf, i - lfxn, (lloff + 1).ToString(CultureInfo.InvariantCulture).PadLeft(8));
                }

                line1[i] = ' ';
                if (ioff0 - del0 >= g.Amin0 && ioff0 - del0 <= g.Amax0)
                {
                    if (blast)
                    {
                        if (dnaAlign)
                            line1[i] = seqca[ic0] == 4 ? '|' : ' ';
                        else
                            line1[i] = seqca[ic0] == 4 ? line0[i] : mapSym[seqca[ic0]];
                    }
                    else if (seqca[ic0] == 4)
                    {
                        line1[i] = mapSym[4];
                    }
                    else if ((o.MarkX & MxAType) == 2)
                    {
                        line1[i] = line2[i];
                    }
                    else
                    {
                        line1[i] = mapSym[seqca[ic0]];
                    }
                }
                else if ((o.MarkX & MxAType) == 2)
                {
                    line1[i] = line2[i];
                }
            }

            long qEnd = qqoff + (qfFlag ? 1 : 0);
            long sEnd = lloff + (sfFlag ? 1 : 0);
            bool ll01 = ll0 && ll1;
            if ((o.MarkX & MxAType) == 2 && (!o.ShowAll || ll0))
                ll1 = false;
            fd.Append('\n');
            string coord0 = new string(cl0buf, 1, lend + 7 > cl0buf.Length - 1 ? cl0buf.Length - 1 : lend + 7);
            string coord1 = new string(cl1buf, 1, lend + 7 > cl1buf.Length - 1 ? cl1buf.Length - 1 : lend + 7);
            if (!blast)
            {
                string l0 = CStr.CutAt(new string(line0), '\0'), l1 = CStr.CutAt(new string(line1), '\0'), l2 = CStr.CutAt(new string(line2), '\0');   // printf of a %s stops at the first NUL (the complement of X is the code 0)
                if (ll0)
                    fd.Append(blank).Append(coord0).Append('\n');
                if (ll0)
                    AppendFmt(fd, afmt, name0, l0);
                if (ll01)
                    AppendFmt(fd, afmt, name01, l1);
                if (ll1)
                    AppendFmt(fd, afmt, name1, l2);
                if (ll1)
                    fd.Append(blank).Append(coord1).Append('\n');
            }
            else
            {
                string l0 = CStr.CutAt(new string(line0), '\0'), l1 = CStr.CutAt(new string(line1), '\0'), l2 = CStr.CutAt(new string(line2), '\0');   // printf of a %s stops at the first NUL (the complement of X is the code 0)
                string f = "%-5s  %-" + digitLen.ToString(CultureInfo.InvariantCulture) + "ld %s %-ld\n";
                if (ll0)
                    fd.Append(name0.PadRight(5)).Append("  ").Append(qStart.ToString(CultureInfo.InvariantCulture).PadRight(digitLen)).Append(' ').Append(l0).Append(' ').Append(qEnd.ToString(CultureInfo.InvariantCulture)).Append('\n');
                if (ll01)
                    AppendFmt(fd, afmt0, blank, l1);
                if (ll1)
                    fd.Append(name1.PadRight(5)).Append("  ").Append(sStart.ToString(CultureInfo.InvariantCulture).PadRight(digitLen)).Append(' ').Append(l2).Append(' ').Append(sEnd.ToString(CultureInfo.InvariantCulture)).Append('\n');
                _ = f;
            }
        }
    }

    private static long Mod(long a, int b)
    {
        long m = a % b;   // C: the sign follows the dividend
        return m;
    }

    private static void AppendFmt(StringBuilder fd, string fmt, string a, string b)
    {
        // "%-Ns %s\n" (N = max(nml, 6)) or, for the BLAST layout, "%-10s  %s\n"
        int e = fmt.IndexOf('s', StringComparison.Ordinal);
        int w = int.Parse(fmt[2..e], CultureInfo.InvariantCulture);
        string sep = fmt.Contains("s  %s", StringComparison.Ordinal) ? "  " : " ";
        fd.Append(a.PadRight(w)).Append(sep).Append(b).Append('\n');
    }

    /// <summary>disgraph: the text map of the alignment (-m 4, -m 5; the first call of a run prints the query line as well).</summary>
    public static void DisGraph(StringBuilder fd, int n0, int n1, float percent, int score, int min0, int min1, int max0, int max1, long sq0off, string name0, string name1, int nml, int mlen, int markx, ref float gscale)
    {
        string nameFmt(string s) => s.PadRight(nml > 6 ? nml : 6);
        int llen = mlen - 10;
        var line = new char[llen + 1];
        Array.Fill(line, ' ');
        line[llen - 1] = '\0';
        if (gscale < 0.0f)
        {
            gscale = (float)llen / (float)n0;
            if ((markx & MxAType) == 7)
            {
                fd.Append(nameFmt(name0)).Append(' ').Append(sq0off.ToString(CultureInfo.InvariantCulture).PadLeft(4)).Append('-')
                  .Append((sq0off + n0 - 1).ToString(CultureInfo.InvariantCulture).PadLeft(4)).Append(":     ")
                  .Append(CFmt.F(100.0, 1).PadLeft(5)).Append("%:").Append(new string(line, 0, Array.IndexOf(line, '\0'))).Append(":\n");
            }
        }

        int gstart = (int)(gscale * (float)min0 + 0.5f);
        int gstop = (int)(gscale * (float)max0 + 0.5f);
        int gend = gstop + (int)(gscale * (float)(n1 - max1));
        if (gstop >= llen)
            gstop = llen - 1;
        if (gend >= llen)
            gend = llen - 1;
        int i;
        for (i = 0; i < gstart; i++)
            line[i] = ' ';
        for (; i < gstop; i++)
            line[i] = '-';
        for (; i < llen; i++)
            line[i] = ' ';
        if (gend >= 0)
            line[gend] = ':';
        string text = new(line, 0, llen);
        if ((markx & MxAMap) != 0)
        {
            if ((markx & MxAType) == 7)
            {
                fd.Append(nameFmt(name1)).Append(' ').Append((min0 + sq0off).ToString(CultureInfo.InvariantCulture).PadLeft(4)).Append('-')
                  .Append((max0 + sq0off - 1).ToString(CultureInfo.InvariantCulture).PadLeft(4)).Append(':')
                  .Append(score.ToString(CultureInfo.InvariantCulture).PadLeft(4)).Append(' ').Append(CFmt.F(percent, 1).PadLeft(5)).Append("%:").Append(text).Append('\n');
            }
            else
            {
                fd.Append('>').Append(nameFmt(name1)).Append(' ').Append((min0 + sq0off).ToString(CultureInfo.InvariantCulture).PadLeft(4)).Append('-')
                  .Append((max0 + sq0off - 1).ToString(CultureInfo.InvariantCulture).PadLeft(4)).Append(':').Append(text).Append('\n');
            }
        }
    }
}

/// <summary>printf helpers (the formats of the program's display code).</summary>
internal static class CFmt
{
    public static string F(double v, int d) => FastaShuffleStatistics.CFormatF(v, d);

    public static string G(double v, int p) => FastaShuffleStatistics.CFormatG(v, p);

    public static string I(long v) => v.ToString(CultureInfo.InvariantCulture);
}
