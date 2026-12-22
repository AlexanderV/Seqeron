using System.Text;

namespace Seqeron.Genomics.Alignment;

// showbest (mshowbest.c) and showalign (mshowalign2.c) of ssearch36 36.3.8i (B09 WP114g, row R15-14f).
internal sealed partial class ReportRun
{
    private const int MaxBline = 2048;

    private List<Hit> _hits = [];
    private float _gscale = -1.0f;

    private int RMargin()
    {
        int r = 10;
        int mx = _o.MarkX;
        if ((mx & Ssearch36Display.MxM9Summ) != 0 && IsShowId)
            r += 15;
        else if ((mx & Ssearch36Display.MxMBlast2) != 0)
            r -= 10;
        else if ((mx & (Ssearch36Display.MxM9Summ + Ssearch36Display.MxM8Out)) != 0)
            r = 0;
        return r;
    }

    // nframe >= 0: nucleotide queries, and -3 (which sets nframe = 1 whatever the alphabet)
    private bool Frames => _nt || _o.ForwardOnly;

    private bool Statistics => _o.ZFlag >= 0;

    private bool IsShowId => _o.ShowCode == Ssearch36Display.ShowCodeId || _o.ShowCode == Ssearch36Display.ShowCodeIdd;

    // the library title of a hit as RANLIB returns it: the first cnt - 1 characters
    private static string TitleOf(FastaShuffleStatistics.Unit unit, int cnt)
    {
        string t = unit.Name;
        return t.Length >= cnt ? t[..(cnt - 1)] : t;
    }

    private double ZOf(FastaShuffleStatistics.EngineRecord rec, int score, double comp, bool second)
    {
        var st = second ? _eo.Second : _eo.Final;
        return st is null ? 0.0 : FastaShuffleStatistics.FindZ(st, score, rec.N1, comp);
    }

    private double EOf(double z, FastaShuffleStatistics.EngineRecord rec)
        => FastaShuffleStatistics.ZsToE(z, rec.N1, _nt, _eo.PrintZdbSize, _eo.DbEntries, _eo.DbLength);

    private int RepeatThreshold(FastaShuffleStatistics.EngineRecord rec)
    {
        if (!_o.DoRep)
            return 0;
        double eCutR = _o.ECutR;
        if (!_o.ECutSet && _nt)
            eCutR = 0.001;
        if (rec.E > eCutR)
            return rec.Score * 10;
        // E1_to_s of a -z 6 fit prints "statistics method: 6 not yet supported" and returns 999. How often the program prints it depends on the E-values the SCAN had before scale_scores (the preload pass of comp_lib9.c gates on them,
        // showbest on the final ones: measured, hits 1 .. 6 twice, 7 .. 12 once, the rest only above the cut-off), which the port does not keep: refused (listed as a leftover of WP114g, not a program failure).
        int threshold = FastaShuffleStatistics.E1ToS(eCutR, _eo.N0, rec.N1, (int)_eo.PrintZdbSize, _eo.Final,
            _ => throw new NotSupportedException("The report of a -z 6 fit repeats an unsupported-statistics warning of the program a number of times that depends on the scan-time E-values (not modelled; refused)."));
        return Math.Min(threshold, rec.Score);
    }

    private Hit MakeHit(FastaShuffleStatistics.EngineRecord rec)
    {
        var hit = new Hit
        {
            Rec = rec,
            Unit = _units[rec.Index],
            Scoring = new Ssearch36Aligner.Scoring
            {
                Query = _setup.Queries[rec.Frame],
                Table = _setup.Table,
                CheckTable = _setup.Table,
                Open = _setup.GapOpen,
                Extend = _setup.GapExtend,
            },
        };
        hit.RepeatThreshold = RepeatThreshold(rec);
        return hit;
    }

    private long QueryOffset => _qOff - 1 + (_o.Sq0Off - 1);

    // agetlib reads the @C:n coordinate of the title for the first piece of a sequence only (a continuation piece starts with l_off = 1)
    private long LibraryOffset(Hit hit) => hit.Unit.Start + ((hit.Unit.Overlap == 0 ? _entries[_unitEntry[hit.Rec.Index]].LOff : 1) - 1) + (_o.Sq1Off - 1);

    // build_ares_code: the alignments of a hit with their counts and codes
    private void BuildChain(Hit hit)
    {
        if (hit.Chain is not null)
            return;
        var dopt = DisplayOptions();
        bool rev = _eo.ReverseFrames[hit.Rec.Frame];
        var chain = Ssearch36Aligner.Align(hit.Scoring, hit.Unit.Codes, hit.RepeatThreshold, _o.DoRep);
        hit.Chain = chain;
        for (var cur = chain; cur is not null; cur = cur.Next)
        {
            if ((_o.TotShowCode & (Ssearch36Display.ShowCodeAlign + Ssearch36Display.ShowCodeCigar + Ssearch36Display.ShowCodeExt)) != 0)
            {
                cur.Code = Ssearch36Display.BuildCode(hit.Scoring.Query, hit.Unit.Codes, cur, dopt, _setup.Table, _letters, _o.TotShowCode);
            }
            else
            {
                var g = Ssearch36Display.CalcCoord(cur, _queryCodes.Length, hit.Unit.Codes.Length, QueryOffset, LibraryOffset(hit), rev);
                Ssearch36Display.BuildConsensus(hit.Scoring.Query, hit.Unit.Codes, cur, g, dopt, _setup.Table, _letters, false);
            }
        }
    }

    private static string Fmt(double v, int d) => FastaShuffleStatistics.CFormatF(v, d);

    private void ShowBest(List<FastaShuffleStatistics.EngineRecord> shown, ref int nshow, int mx)
    {
        if ((mx & (Ssearch36Display.MxMBlast2 | Ssearch36Display.MxHtml)) != 0)
            throw new NotSupportedException("This -m format of the list of scores is not ported yet.");
        int llen = _o.LLen;
        int rm = RMargin();
        int nbest = shown.Count;
        int nShow = Math.Min(nshow, nbest);
        bool frames = Frames;
        int nameWidth = frames ? llen - (rm + 4) : llen - rm;
        bool m8 = (mx & Ssearch36Display.MxM8Out) != 0;
        bool m9 = (mx & Ssearch36Display.MxM9Summ) != 0;
        if (llen - (rm + 12) < 0 && !m8)
            throw new NotSupportedException("-w smaller than 22: the program builds the column header from an array index below zero (undefined behaviour, refused).");
        string qtitle = _qtitle;
        int nlq = qtitle.IndexOf('\n', StringComparison.Ordinal);
        if (nlq >= 0)
            qtitle = qtitle[..nlq];
        if (m8)
        {
            int spq = qtitle.IndexOf(' ', StringComparison.Ordinal);
            if (spq >= 0)
                qtitle = qtitle[..spq];
        }

        if ((mx & Ssearch36Display.MxM8Comment) != 0)
        {
            Out(FieldsLine());
            Out("# " + I(nShow) + " hits found\n");
        }

        if (!m8)
            WriteListHeader(llen, rm, m9);

        _hits = [];
        for (int ib = 0; ib < nShow; ib++)
        {
            var rec = shown[ib];
            var hit = MakeHit(rec);
            _hits.Add(hit);
            if (m9)
                BuildChain(hit);
            ShowBestHit(hit, qtitle, nameWidth, rm, mx);
        }

        nshow = nShow;
    }

    private void WriteListHeader(int llen, int rm, bool m9)
    {
        string pad = new(' ', Math.Max(0, llen - (rm + 12)));
        bool codeHeader = (_o.ShowCode & (Ssearch36Display.ShowCodeAlign + Ssearch36Display.ShowCodeCigar)) != 0;
        if (Statistics)
        {
            Out("\nThe best scores are:" + pad + "s-w" + (_o.ZBits ? " bits " : " z-sc ") + "E(" + I(_eo.PrintZdbSize) + ")" + (_eo.ZsFlagEnd > 20 ? " E2()" : string.Empty));
            if (m9)
            {
                Out(IsShowId ? " %_id  %_sim  alen" : "\t%_id  %_sim   sw  alen  an0  ax0  pn0  px0  an1  ax1 pn1 px1 gapq gapl  fs ");
                if (codeHeader)
                    Out(" aln_code");
            }

            Out("\n");
            return;
        }

        Out("\nThe best scores are:" + pad + "s-w");
        if (m9)
            Out(IsShowId ? " %_id  %_sm  alen" : "\t%_id  %_sim   sw  alen  an0  ax0  pn0  px0  an1  ax1 pn1 px1 gapq gapl  fs ");
        if (codeHeader)
            Out(" aln_code");
        Out("\n");
    }

    private void ShowBestHit(Hit hit, string qtitle, int nameWidth, int rm, int mx)
    {
        var rec = hit.Rec;
        int llen = _o.LLen;
        bool frames = Frames;
        bool m8 = (mx & Ssearch36Display.MxM8Out) != 0;
        bool m9 = (mx & Ssearch36Display.MxM9Summ) != 0;
        string bline;
        if (m9)
        {
            // pre_load_best keeps the description cut to the width of the line of the summary; showbest copies llen characters of it
            int lLlen = llen + (IsShowId ? 0 : 40);
            if (lLlen > 200)
                lLlen = 200;
            bline = TitleOf(hit.Unit, lLlen - 5);
            if (bline.Length > llen)
                bline = bline[..llen];
        }
        else
        {
            bline = TitleOf(hit.Unit, llen);
        }

        string blineP = m8 ? bline : StripGi(bline, strict: true);
        if (m8)
        {
            int sp = blineP.IndexOf(' ', StringComparison.Ordinal);
            if (sp >= 0)
                blineP = blineP[..sp];
        }
        else
        {
            int cut = frames ? llen - (rm + 4) : llen - rm;
            if (blineP.Length > cut)
                blineP = blineP[..cut];
        }

        var cur = hit.Chain;
        bool firstLine = true;
        do
        {
            int score = rec.Score;
            double comp = rec.Comp;
            if (!firstLine && cur is not null)
            {
                score = cur.Score;
                comp = 0.0;
            }

            double z = ZOf(rec, score, comp, second: false);
            double z2 = _eo.ZsFlagEnd > 20 ? ZOf(rec, score, comp, second: true) : 0.0;
            double bits = FastaShuffleStatistics.ZsToBit(z, _eo.N0, rec.N1);
            if (!m8)
            {
                if (firstLine)
                {
                    Out(Pad(blineP, nameWidth) + " (" + PadL(I(rec.N1Tot), 4) + ")");
                    if (frames)
                        Out(" [" + (_eo.ReverseFrames[rec.Frame] ? 'r' : 'f') + "]");
                }
                else
                {
                    Out(Pad("\n+-", llen - rm + 8));
                }

                Out(" " + PadL(I(score), 4));
                if (Statistics)
                {
                    Out(" " + Fmt(_o.ZBits ? bits : z, 1) + " " + PadL(G(EOf(z, rec), 2), 7));
                    if (_eo.ZsFlagEnd > 20)
                        Out(" " + PadL(G(EOf(z2, rec), 2), 7));
                }
            }
            else if ((mx & Ssearch36Display.MxM8BtabLen) != 0)
            {
                Out(qtitle + "\t" + I(_queryCodes.Length) + "\t" + blineP + "\t" + I(rec.N1));
            }
            else
            {
                Out(qtitle + "\t" + blineP);
            }

            firstLine = false;
            if (m9 && cur is not null)
                PrintAlignmentSummary(hit, cur, bits, z, z2, mx);
            cur = cur?.Next;
        }
        while (cur is not null);

        if (!m8)
            Out("\n");
    }

    private string FieldsLine()
    {
        int mx = _o.MarkX;
        var sb = new StringBuilder("# Fields: query id, query length, subject id, subject length, % identity, ");
        bool sim = (mx & Ssearch36Display.MxM8BtabSim) != 0;
        bool len = (mx & Ssearch36Display.MxM8BtabLen) != 0;
        if (sim)
            sb.Append(len ? "% similar, " : "% simlar, ");   // the program spells it "simlar" without the query length
        sb.Append("alignment length, mismatches, gap opens, q. start, q. end, s. start, s. end, evalue, bit score");
        if ((mx & Ssearch36Display.MxM8BtabRaw) != 0)
            sb.Append(", raw score");
        if (_eo.ZsFlagEnd > 20)
            sb.Append(", eval2");
        if ((_o.ShowCode & (Ssearch36Display.ShowCodeAlign + Ssearch36Display.ShowCodeCigar)) != 0)
            sb.Append(", aln_code");
        else if ((_o.ShowCode & Ssearch36Display.ShowCodeBtop) == Ssearch36Display.ShowCodeBtop)
            sb.Append(", BTOP");
        sb.Append('\n');
        return sb.ToString();
    }

    // the part of a showbest line that follows the scores for -m 8 and -m 9
    private void PrintAlignmentSummary(Hit hit, Ssearch36Alignment cur, double bits, double z, double z2, int mx)
    {
        var rec = hit.Rec;
        bool m8 = (mx & Ssearch36Display.MxM8Out) != 0;
        int ngap = cur.NGapQ + cur.NGapL;
        int lc = cur.Lc;
        int totIdent = _o.TotIdent;
        float dispPercent = Ssearch36Display.PercentId(100.0f, cur.NIdent, lc, totIdent, -100.0f);
        float ngPercent = Ssearch36Display.PercentId(100.0f, cur.NIdent, lc - ngap, totIdent, -100.0f);
        float dispSimilar = Ssearch36Display.PercentId(100.0f, cur.NSim, lc, totIdent, -100.0f);
        float ngSimilar = Ssearch36Display.PercentId(100.0f, cur.NSim, lc - ngap, totIdent, -100.0f);
        int dispAlen = lc;
        if (_o.BlastIdent != 0)
        {
            dispPercent = ngPercent;
            dispSimilar = ngSimilar;
            dispAlen = lc - ngap;
        }

        bool withCode = (_o.ShowCode & (Ssearch36Display.ShowCodeAlign + Ssearch36Display.ShowCodeCigar + Ssearch36Display.ShowCodeBtop)) != 0 && cur.Code.Length > 0;
        if (IsShowId)
        {
            Out(" " + Fmt((double)dispPercent / 100.0, 3) + " " + Fmt((double)dispSimilar / 100.0, 3) + " " + PadL(I(dispAlen), 4));
            return;
        }

        bool rev = _eo.ReverseFrames[rec.Frame];
        var g = Ssearch36Display.CalcCoord(cur, _queryCodes.Length, rec.N1, QueryOffset, LibraryOffset(hit), rev);
        if (!m8)
        {
            Out("\t" + Fmt((double)dispPercent / 100.0, 3) + " " + Fmt((double)dispSimilar / 100.0, 3) + " " + PadL(I(cur.SwScore), 4) + " " + PadL(I(dispAlen), 4) + " " + PadL(I(g.DStart0), 4) + " " + PadL(I(g.DStop0), 4)
                + " " + PadL(I(g.QStartOff), 4) + " " + PadL(I(g.QEndOff), 4) + " " + PadL(I(g.DStart1), 4) + " " + PadL(I(g.DStop1), 4) + " " + PadL(I(g.LStartOff), 4) + " " + PadL(I(g.LEndOff), 4)
                + " " + PadL(I(cur.NGapQ), 3) + " " + PadL(I(cur.NGapL), 3) + " " + PadL("0", 3));
            if (withCode)
                Out("\t" + cur.Code);
            return;
        }

        if ((mx & Ssearch36Display.MxM8BtabSim) != 0)
            Out("\t" + Fmt(ngPercent, 2) + "\t" + Fmt(ngSimilar, 2));
        else
            Out("\t" + Fmt(ngPercent, 2));
        Out("\t" + I(lc - ngap) + "\t" + I(cur.NMismatch) + "\t" + I(cur.NGapQ + cur.NGapL) + "\t" + I(g.DStart0) + "\t" + I(g.DStop0) + "\t" + I(g.DStart1) + "\t" + I(g.DStop1) + "\t" + G(EOf(z, rec), 2) + "\t" + Fmt(bits, 1));
        if ((mx & Ssearch36Display.MxM8BtabRaw) != 0)
            Out("\t" + I(cur.SwScore));
        if (_eo.ZsFlagEnd > 20)
            Out("\t" + G(EOf(z2, rec), 2));
        if (withCode)
            Out("\t" + cur.Code);
        Out("\n");
    }

    // the "gi|12345|" prefix of a title; showbest dereferences a null pointer where the second '|' is missing (the program dies)
    private static string StripGi(string bline, bool strict)
    {
        if (!bline.StartsWith("gi|", StringComparison.Ordinal))
            return bline;
        int at = bline.Length > 4 ? bline.IndexOf('|', 4) : -1;
        if (strict)
        {
            if (at < 0)
                throw new NotSupportedException("A title that starts with gi| and has no second '|': the program dereferences a null pointer (it dies, refused).");
            return bline[(at + 1)..];
        }

        if (at < 0 || bline.IndexOf('|', at + 1) < 0)
            return bline;
        return bline[(at + 1)..];
    }

    private void ShowAlign(int nshow, int mx)
    {
        if ((mx & (Ssearch36Display.MxM11Out | Ssearch36Display.MxHtml | Ssearch36Display.MxMBlast)) != 0)
            throw new NotSupportedException("This -m format of the alignments is not ported yet.");
        var o = _o;
        bool m10 = (mx & Ssearch36Display.MxM10Form) != 0;
        int nml = m10 ? 12 : o.NmLen;
        int llen = o.LLen;
        int lLlen = llen;
        int descLlen = llen;
        if ((mx & Ssearch36Display.MxM9Summ) != 0 && !IsShowId)
        {
            lLlen += 40;
            if (lLlen > 200)
                lLlen = 200;
        }

        string qline = _qtitle;
        if (qline.StartsWith("gi|", StringComparison.Ordinal))
        {
            int at = qline.Length > 4 ? qline.IndexOf('|', 4) : -1;
            qline = at < 0 || qline.IndexOf('|', at + 1) < 0 ? qline : qline[(at + 1)..];
        }

        string name0s = _o.QueryFile;
        if (qline.Length > 0)
            name0s = qline[0] == '>' ? qline[1..] : qline;
        int sp = name0s.IndexOf(' ', StringComparison.Ordinal);
        if (sp >= 0)
            name0s = name0s[..sp];

        if (o.StdOutput && !m10)
            Out("\n");
        int lAshow = o.AShow < 0 ? nshow : o.AShow;
        int istop = Math.Min(Math.Min(_hits.Count, lAshow), nshow);
        int tmpLen = o.LongInfo || m10 ? MaxBline - 1 : lLlen - 5;
        var dopt = DisplayOptions();
        string sqnam = _nt ? "nt" : "aa";
        bool graphOnly = (mx & Ssearch36Display.MxAMap) != 0 && (mx & Ssearch36Display.MxAType) == Ssearch36Display.MxAType;

        for (int ib = 0; ib < istop; ib++)
        {
            var hit = _hits[ib];
            var rec = hit.Rec;
            var unit = hit.Unit;
            int n1 = unit.Codes.Length;
            bool rev = _eo.ReverseFrames[rec.Frame];
            string bline = unit.Name.Length >= tmpLen ? unit.Name[..(tmpLen - 1)] : unit.Name;
            if (bline.Length == 0)
            {
                string ln = o.LibraryFile;
                bline = ">" + (ln.Length > lLlen - 5 ? ln[..(lLlen - 5)] : ln);
            }

            string blineP = StripGi(bline, strict: false).Replace('\n', ' ');
            if (o.LongInfo && !m10)
                blineP = WrapDescription(blineP, descLlen);
            string name1 = blineP.Length > nml && !m10 ? blineP[..nml] : blineP;
            int sp1 = name1.IndexOf(' ', StringComparison.Ordinal);
            if (sp1 >= 0)
                name1 = name1[..sp1];
            string name0 = name0s.Length > nml ? name0s[..nml] : name0s;
            string infoStr = o.ZFlag % 10 == 6 ? " comp: " + F(rec.Comp, 5) + " H: " + F(rec.H, 5) : string.Empty;

            BuildChain(hit);
            var cur = hit.Chain;
            bool firstLine = true;
            long qOff = QueryOffset;
            long lOff = LibraryOffset(hit);
            while (cur is not null && cur.NRes > 0)
            {
                var g = Ssearch36Display.CalcCoord(cur, _queryCodes.Length, n1, qOff, lOff, rev);
                var cons = Ssearch36Display.BuildConsensus(hit.Scoring.Query, unit.Codes, cur, g, dopt, _setup.Table, _letters, (mx & Ssearch36Display.MxResAlignScore) != 0);
                int lc = cons.Lc;
                int totIdent = o.TotIdent;
                float percent = Ssearch36Display.PercentId(100.0f, cur.NIdent, lc, totIdent, -1.0f);
                float dispSimilar = Ssearch36Display.PercentId(100.0f, cur.NSim, lc, totIdent, -1.0f);
                float dispPercent = percent;
                int dispAlen = lc;
                int ngap = cur.NGapQ + cur.NGapL;
                float ngPercent = Ssearch36Display.PercentId(100.0f, cur.NIdent, lc - ngap, totIdent, -1.0f);
                if (o.BlastIdent != 0)
                {
                    dispPercent = ngPercent;
                    dispSimilar = Ssearch36Display.PercentId(100.0f, cur.NPos, lc - ngap, totIdent, -1.0f);
                    dispAlen = lc - ngap;
                }

                if (firstLine && m10)
                    Out(">>" + blineP + "\n");
                else if (firstLine && (mx & Ssearch36Display.MxAType) != 7)
                    Out(">>" + Pad(blineP, lLlen - 5) + " (" + I(unit.N1Tot) + " " + sqnam + ")\n");
                int rstScore = rec.Score;
                double rstComp = rec.Comp;
                if (!firstLine)
                {
                    rstScore = cur.Score;
                    rstComp = 0.0;
                }

                firstLine = false;
                double lz = ZOf(rec, rstScore, rstComp, second: false);
                double lbits = FastaShuffleStatistics.ZsToBit(lz, _eo.N0, n1);

                if (m10)
                {
                    Out("; sw_frame: " + (rev ? 'r' : 'f') + "\n");
                    Out("; sw_s-w opt: " + PadL(I(cur.Score), 3) + "\n");
                    if (infoStr.Length > 0)
                        Out("; sw_info: " + infoStr + "\n");
                    if (Statistics)
                        Out("; sw_z-score: " + PadL(F(lz, 1), 4) + "\n; sw_bits: " + PadL(F(lbits, 1), 3) + "\n; sw_expect: " + PadL(G(EOf(lz, rec), 2), 6) + "\n");
                }
                else if ((mx & Ssearch36Display.MxAType) != 7)
                {
                    if (rev && _nt)
                    {
                        // the label of the query is changed in place: every further alignment of the hit adds another '-'
                        Out("rev-comp");
                        name0 = (name0.Length >= nml ? name0[..(nml - 1)] : name0) + "-";
                    }

                    Out(" s-w opt: " + PadL(I(rstScore), 3) + infoStr);
                    if (Statistics)
                    {
                        Out("  Z-score: " + PadL(F(lz, 1), 4) + "  bits: " + PadL(F(lbits, 1), 3) + " E(" + I(_eo.PrintZdbSize) + "): " + PadL(G(EOf(lz, rec), 2), 4));
                        if (_eo.ZsFlagEnd > 20)
                            Out(" E2(): " + PadL(G(EOf(ZOf(rec, rstScore, rstComp, second: true), rec), 2), 4));
                    }

                    Out("\n");
                }

                DoShow(g, cons, dopt, name0, name1, nml, n1, cur.SwScore, dispPercent, dispSimilar, dispAlen, sqnam, graphOnly);
                if (m10 && (mx & Ssearch36Display.MxM9Summ) != 0 && (o.ShowCode & Ssearch36Display.ShowCodeAlign) == Ssearch36Display.ShowCodeAlign && cur.Code.Length > 0)
                    Out("; al_code: " + cur.Code + "\n");
                cur = cur.Next;
                if (cur is not null)
                    Out(">--\n");
            }
        }

        if ((mx & (Ssearch36Display.MxM8Out | Ssearch36Display.MxHtml)) == 0)
            Out("\n");
    }

    private static string WrapDescription(string text, int descLlen)
    {
        var chars = text.ToCharArray();
        int len = chars.Length, ptr = 0, i = 0;
        while (len > descLlen)
        {
            for (i = descLlen; i > 10; i--)
            {
                if (ptr + i < chars.Length && chars[ptr + i] == ' ')
                {
                    chars[ptr + i] = '\n';
                    break;
                }
            }

            if (i <= 10)
                break;
            len -= i;
            ptr += i;
        }

        return new string(chars);
    }

    // do_show: the line of the score, the map and the numbered alignment
    private void DoShow(Ssearch36Display.Geometry g, Ssearch36Display.Consensus cons, Ssearch36DisplayOptions dopt, string name0, string name1, int nml, int n1, int score, float percent, float gpercent, int lc, string sqnam, bool graphOnly)
    {
        int mx = _o.MarkX;
        int n0 = _queryCodes.Length;
        if (graphOnly)
        {
            Ssearch36Display.DisGraph(_out, n0, n1, percent, score, g.Amin0, g.Amin1, g.Amax0, g.Amax1, _o.Sq0Off, name0, name1, nml, _o.LLen, mx, ref _gscale);
            return;
        }

        if ((mx & Ssearch36Display.MxM10Form) != 0)
        {
            Out("; sw_score: " + I(score) + "\n; sw_ident: " + PadL(F((double)percent / 100.0, 3), 5) + "\n; sw_sim: " + PadL(F((double)gpercent / 100.0, 3), 5) + "\n; sw_overlap: " + I(lc) + "\n");
            Ssearch36Display.DisCons(_out, dopt, cons, g, n0, n1, name0, name1, nml, _nt);
            return;
        }

        Out("Smith-Waterman score: " + I(score) + "; " + PadL(F(percent, 1), 4) + "% identity (" + PadL(F(gpercent, 1), 4) + "% similar) in " + I(lc) + " " + sqnam + " overlap (" + I(g.DStart0) + "-" + I(g.DStop0) + ":" + I(g.DStart1) + "-" + I(g.DStop1) + ")\n");
        if ((mx & Ssearch36Display.MxAMap) != 0 && (mx & Ssearch36Display.MxAType) != Ssearch36Display.MxAType)
        {
            Out("\n");
            Ssearch36Display.DisGraph(_out, n0, n1, percent, score, g.Amin0, g.Amin1, g.Amax0, g.Amax1, _o.Sq0Off, name0, name1, nml, _o.LLen, mx, ref _gscale);
        }

        Ssearch36Display.DisCons(_out, dopt, cons, g, n0, n1, name0, name1, nml, _nt);
        Out("\n");
    }

    private Ssearch36DisplayOptions DisplayOptions() => new()
    {
        LineLength = _o.LLen,
        Context = _o.LLCntx,
        ContextSet = _o.LLCntxSet,
        ShowAll = _o.ShowAll,
        NameLength = _o.NmLen,
        MarkX = _o.MarkX,
        ShowCode = _o.ShowCode,
        NtAlign = _nt,
        PamXIdSim = _o.PamXIdSim,
        GapOpen = _setup.GapOpen,
        GapExtend = _setup.GapExtend,
        SequenceType = _nt ? "dna" : "protein",
    };
}
