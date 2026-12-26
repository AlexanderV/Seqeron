using System.Text;

namespace Seqeron.Genomics.Alignment;

// showbest (mshowbest.c) and showalign (mshowalign2.c) of ssearch36 36.3.8i (B09 WP114g, row R15-14f).
internal sealed partial class ReportRun
{
    private const int MaxBline = 2048;

    private List<FastaShuffleStatistics.EngineRecord> _shown = [];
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
        if (t.StartsWith(Ssearch36Reader.DoesNotEndMark, StringComparison.Ordinal))
            throw new NotSupportedException(t[Ssearch36Reader.DoesNotEndMark.Length..]);
        return t.Length >= cnt ? t[..(cnt - 1)] : t;
    }

    private double ZOf(FastaShuffleStatistics.EngineRecord rec, int score, double comp, bool second)
    {
        var st = second ? _eo.Second : _eo.Final;
        return st is null ? 0.0 : FastaShuffleStatistics.FindZ(st, score, rec.N1, comp);
    }

    private double EOf(double z, FastaShuffleStatistics.EngineRecord rec)
        => FastaShuffleStatistics.ZsToE(z, rec.N1, _nt, _eo.PrintZdbSize, _eo.DbEntries, _eo.DbLength, _eo.DbCarry);

    private int RepeatThreshold(FastaShuffleStatistics.EngineRecord rec)
    {
        if (!_o.DoRep)
            return 0;
        double eCutR = _o.ECutR;
        if (!_o.ECutSet && _nt)
            eCutR = 0.001;
        if (rec.E > eCutR)
            return rec.Score * 10;
        // E1_to_s of a -z 6 fit prints "statistics method: 6 not yet supported" (stderr) and returns 999: once per call, and the preload pass and every showbest call it for a hit whose E() is within the cut-off;
        // min() is a macro in the program, ((a)<(b)?(a):(b)): when the first argument is the smaller one it is evaluated a second time, so a hit scoring more than 999 prints the warning twice
        Action<string> warn = w => _err.Append(w);
        int threshold = FastaShuffleStatistics.E1ToS(eCutR, _eo.N0, rec.N1, (int)_eo.PrintZdbSize, _eo.Final, warn);
        if (threshold < rec.Score)
            threshold = FastaShuffleStatistics.E1ToS(eCutR, _eo.N0, rec.N1, (int)_eo.PrintZdbSize, _eo.Final, warn);
        return Math.Min(threshold, rec.Score);
    }

    // bestp_arr[]: the hit structures live for the whole query; repeat_thresh is set by the pre-load block and by every showbest (not by -m 11), the chain of alignments is made once, at the first need
    private readonly Dictionary<FastaShuffleStatistics.EngineRecord, Hit> _hitMap = new(ReferenceEqualityComparer.Instance);

    private Hit HitOf(FastaShuffleStatistics.EngineRecord rec)
    {
        if (_hitMap.TryGetValue(rec, out var known))
            return known;
        var hit = new Hit
        {
            Rec = rec,
            Unit = _units[rec.Index],
            Scoring = new Ssearch36Aligner.Scoring
            {
                Query = _setup.Queries[rec.Frame],
                Table = _alignTable,
                CheckTable = _setup.Table,
                Open = _setup.GapOpen,
                Extend = _setup.GapExtend,
            },
        };
        _hitMap[rec] = hit;
        return hit;
    }

    // the bytes the alignment and the display read for a sequence: its residues, or the chain buffer from the start of the sequence on when the next sequence has overwritten its end
    private static int[] AlignBuffer(FastaShuffleStatistics.Unit unit) => unit.Buffer ?? unit.Codes;

    // the table of the alignment and the display: pam2[0] (the scan table, pam2[1], differs under -S)
    private int[,] _alignTable => _setup.AlignTable ?? _setup.Table;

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
        var chain = Ssearch36Aligner.Align(hit.Scoring, AlignBuffer(hit.Unit), hit.Unit.Codes.Length, hit.RepeatThreshold, _o.DoRep);
        hit.Chain = chain;
        for (var cur = chain; cur is not null; cur = cur.Next)
        {
            if ((_o.TotShowCode & (Ssearch36Display.ShowCodeAlign + Ssearch36Display.ShowCodeCigar + Ssearch36Display.ShowCodeExt)) != 0)
            {
                cur.Code = Ssearch36Display.BuildCode(hit.Scoring.Query, AlignBuffer(hit.Unit), cur, dopt, _alignTable, _letters, _o.TotShowCode);
            }
            else
            {
                var g = Ssearch36Display.CalcCoord(cur, _queryCodes.Length, hit.Unit.Codes.Length, QueryOffset, LibraryOffset(hit), rev);
                Ssearch36Display.BuildConsensus(hit.Scoring.Query, AlignBuffer(hit.Unit), cur, g, dopt, _alignTable, _letters, false, hit.Unit.Codes.Length);
            }
        }
    }

    // pre_load_best (once per query): the descriptions of the shown hits are fetched with the settings of the stream that needs them first
    private bool _preLoadDone;
    private int _blineMax;
    private int _blineCap;

    private void PreLoadBest()
    {
        if (_preLoadDone)
            return;
        int mx = _o.MarkX;
        int lLlen = _o.LLen;
        if ((mx & Ssearch36Display.MxM9Summ) != 0 && !IsShowId)
        {
            lLlen += 40;
            if (lLlen > 200)
                lLlen = 200;
        }

        _blineCap = (mx & Ssearch36Display.MxM10Form) != 0 || _o.LongInfo ? MaxBline - 1 : lLlen - 5;
        _blineMax = _o.LLen;
        _preLoadDone = true;
    }

    private static string Fmt(double v, int d) => FastaShuffleStatistics.CFormatF(v, d);

    // the name of the link of a hit (mshowbest.c / mshowalign2.c l_name): the identifier up to the second '|', the strand and the continuation
    private string LinkName(string blineP, Hit hit)
    {
        var t = blineP;
        if (t.Length > 127)
            t = t[..127];
        int sp = t.IndexOf(' ', StringComparison.Ordinal);
        if (sp >= 0)
            t = t[..sp];
        if (t.Length > 6)
        {
            int bar = t.IndexOf('|', 6);
            if (bar >= 0)
                t = t[..bar];
        }

        if (_nt && _eo.ReverseFrames[hit.Rec.Frame])
            t += "_r";
        int cont = 0;
        for (int k = hit.Rec.Index; _units[k].Overlap > 0; k--)
            cont++;
        if (cont > 0)
            t += ":" + I(cont);
        return t;
    }

    private void ShowBest(List<FastaShuffleStatistics.EngineRecord> shown, ref int nshow, int mx)
    {
        // lav output has no list of scores
        if ((mx & Ssearch36Display.MxM11Out) != 0)
            return;
        int llen = _o.LLen;
        int rm = RMargin();
        int nbest = shown.Count;
        int nShow = Math.Min(nshow, nbest);
        bool frames = Frames;
        int nameWidth = frames ? llen - (rm + 4) : llen - rm;
        bool m8 = (mx & Ssearch36Display.MxM8Out) != 0;
        bool m9 = (mx & Ssearch36Display.MxM9Summ) != 0;
        bool blast2 = (mx & Ssearch36Display.MxMBlast2) != 0;
        bool html = (mx & Ssearch36Display.MxHtml) != 0;
        if (llen - (rm + 12) < 0 && !m8 && !blast2)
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

        // showbest cuts the title of the query in place: the later outputs (the header of the next file) see it cut
        _qtitle = qtitle;

        if (html)
            Out("<pre>");
        if ((mx & Ssearch36Display.MxM8Comment) != 0)
        {
            Out(FieldsLine());
            Out("# " + I(nShow) + " hits found\n");
        }

        if (blast2)
            Out(PadL(" Score     E", 81) + "\nSequences producing significant alignments:                          (Bits)  Value\n\n");
        else if (!m8)
            WriteListHeader(llen, rm, m9);

        for (int ib = 0; ib < nShow; ib++)
        {
            var rec = shown[ib];
            var hit = HitOf(rec);
            hit.RepeatThreshold = RepeatThreshold(rec);
            if (m9)
                BuildChain(hit);
            ShowBestHit(hit, qtitle, nameWidth, rm, mx);
            Flush();
        }

        nshow = nShow;
        if (blast2)
            Out("\n\n");
        if (html)
            Out("</pre><hr>\n");
    }

    private void WriteListHeader(int llen, int rm, bool m9)
    {
        string pad = new(' ', Math.Max(0, llen - (rm + 12)));
        bool html = IsHtml;
        bool codeHeader = (_o.ShowCode & (Ssearch36Display.ShowCodeAlign + Ssearch36Display.ShowCodeCigar)) != 0;
        if (Statistics)
        {
            Out("\nThe best scores are:" + pad + "s-w" + (_o.ZBits ? " bits " : " z-sc ") + (html ? "<font color=\"darkred\">" : string.Empty) + "E(" + I(_eo.PrintZdbSize) + ")" + (html ? "</font>" : string.Empty)
                + (_eo.ZsFlagEnd > 20 ? " E2()" : string.Empty));
            if (m9)
            {
                if (IsShowId)
                {
                    Out(" %_id  %_sim  alen");
                }
                else
                {
                    Out((html ? "<!-- " : string.Empty) + "\t%_id  %_sim   sw  alen  an0  ax0  pn0  px0  an1  ax1 pn1 px1 gapq gapl  fs ");
                }

                if (codeHeader)
                    Out(" aln_code");
                if (html && !IsShowId)
                    Out(" -->");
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
        bool blast2 = (mx & Ssearch36Display.MxMBlast2) != 0;
        bool html = (mx & Ssearch36Display.MxHtml) != 0;
        string preE = html ? "<font color=\"darkred\">" : string.Empty, postE = html ? "</font>" : string.Empty;
        // mshowbest.c: the description saved by pre_load_best (the settings of the stream that loaded it) when it is long enough for this stream, else a new RANLIB of llen characters
        string bline;
        if (_preLoadDone && _blineMax >= llen)
        {
            bline = TitleOf(hit.Unit, _blineCap);
            if (bline.Length > llen)
                bline = bline[..llen];
        }
        else
        {
            bline = TitleOf(hit.Unit, llen);
        }

        string blineP = m8 ? bline : StripGi(bline, strict: true);
        // l_name is made from the title before it is cut to the column
        string lName = LinkName(blineP, hit);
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
            if (!m8 && !blast2)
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
                    Out(" " + Fmt(_o.ZBits ? bits : z, 1) + " " + preE + PadL(G(EOf(z, rec), 2), 7) + postE);
                    if (_eo.ZsFlagEnd > 20)
                        Out(" " + PadL(G(EOf(z2, rec), 2), 7));
                }
            }
            else if (m8)
            {
                if ((mx & Ssearch36Display.MxM8BtabLen) != 0)
                    Out(qtitle + "\t" + I(_queryCodes.Length) + "\t" + blineP + "\t" + I(rec.N1));
                else
                    Out(qtitle + "\t" + blineP);
            }
            else
            {
                // blast "Sequences producing": the title in 67 columns, the bit score, the E-value with one digit
                Out(Pad(blineP, 67) + " " + PadL(Fmt(bits, 1), 6) + "    " + G(EOf(z, rec), 1));
            }

            firstLine = false;
            if ((m9 || m8) && cur is not null)
                PrintAlignmentSummary(hit, cur, bits, z, z2, mx, lName);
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
    private void PrintAlignmentSummary(Hit hit, Ssearch36Alignment cur, double bits, double z, double z2, int mx, string lName)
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

        bool withCode = (_o.ShowCode & (Ssearch36Display.ShowCodeAlign + Ssearch36Display.ShowCodeCigar + Ssearch36Display.ShowCodeBtop)) != 0;
        if (IsShowId)
        {
            Out(" " + Fmt((double)dispPercent / 100.0, 3) + " " + Fmt((double)dispSimilar / 100.0, 3) + " " + PadL(I(dispAlen), 4));
            if ((mx & Ssearch36Display.MxHtml) != 0)
                Out(" <a href=\"#" + (cur.Index > 0 ? lName + "_" + I(cur.Index) : lName) + "\">align</a>");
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
        var o = _o;
        bool m10 = (mx & Ssearch36Display.MxM10Form) != 0;
        bool m11 = (mx & Ssearch36Display.MxM11Out) != 0;
        bool html = (mx & Ssearch36Display.MxHtml) != 0;
        bool mblast = (mx & Ssearch36Display.MxMBlast) != 0;
        int nml = o.NmLen;
        if (m10 || mblast)
            nml = 12;
        else if (m11)
            nml = 20;
        int llen = o.LLen;
        int lLlen = llen;
        int descLlen = llen;
        if ((mx & Ssearch36Display.MxM9Summ) != 0 && !IsShowId)
        {
            lLlen += 40;
            if (lLlen > 200)
                lLlen = 200;
        }

        if (mblast)
            descLlen = lLlen + 25;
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
        int istop = Math.Min(Math.Min(_shown.Count, lAshow), nshow);
        int tmpLen = o.LongInfo || m10 ? MaxBline - 1 : lLlen - 5;
        var dopt = DisplayOptions();
        string sqnam = _nt ? "nt" : "aa";
        bool graphOnly = (mx & Ssearch36Display.MxAMap) != 0 && (mx & Ssearch36Display.MxAType) == Ssearch36Display.MxAType;

        PreLoadBest();

        // showalign: if no alignment is made yet the alignments are made now with the thresholds of the hits (pre_load_best, buf_align_seq)
        for (int ib = 0; ib < istop; ib++)
            BuildChain(HitOf(_shown[ib]));

        for (int ib = 0; ib < istop; ib++)
        {
            var hit = HitOf(_shown[ib]);
            var rec = hit.Rec;
            var unit = hit.Unit;
            int n1 = unit.Codes.Length;
            bool rev = _eo.ReverseFrames[rec.Frame];
            string bline = _blineMax >= tmpLen ? TitleOf(unit, _blineCap) : TitleOf(unit, tmpLen);
            if (bline.Length == 0)
            {
                string ln = LibraryTitle;
                bline = ">" + (ln.Length > lLlen - 5 ? ln[..(lLlen - 5)] : ln);
            }

            string blineP = StripGi(bline, strict: false).Replace('\n', ' ');
            if (o.LongInfo && !m10)
                blineP = WrapDescription(blineP, descLlen);
            string name1 = blineP.Length > nml && !m10 ? blineP[..nml] : blineP;
            int sp1 = name1.IndexOf(' ', StringComparison.Ordinal);
            if (sp1 >= 0)
                name1 = name1[..sp1];
            string lName = LinkName(blineP, hit);
            string linkName = lName;
            if (mblast)
                name1 = "Sbjct";
            string name0 = name0s.Length > nml ? name0s[..nml] : name0s;
            if (mblast)
                name0 = "Query";
            string infoStr = o.ZFlag % 10 == 6 ? " comp: " + F(rec.Comp, 5) + " H: " + F(rec.H, 5) : string.Empty;

            if (html)
                Out("<a name=\"" + linkName + "\"><pre>");
            long qOff = QueryOffset;
            long lOff = LibraryOffset(hit);
            if (m11)
            {
                long qt = qOff + 1, lt = lOff + 1;
                string h0 = name0s.Length > 20 ? name0s[..20] : name0s;
                Out("s {\n   \"" + name0 + "\" " + I(qt) + " " + I(qt + _queryCodes.Length - 1) + " \n   \"" + name1 + "\" " + I(lt) + " " + I(lt + n1 - 1) + "\n}\n");
                Out("h {\n   \"" + qline + "\"\n   \"" + blineP + "\"\n}\n");
                _ = h0;
            }

            var cur = hit.Chain;
            bool firstLine = true;
            while (cur is not null && cur.NRes > 0)
            {
                var g = Ssearch36Display.CalcCoord(cur, _queryCodes.Length, n1, qOff, lOff, rev);
                var cons = Ssearch36Display.BuildConsensus(hit.Scoring.Query, AlignBuffer(unit), cur, g, dopt, _alignTable, _letters, (mx & Ssearch36Display.MxResAlignScore) != 0, n1);
                // the library line the program copies is longer than its array: the end of the copy lands in seqca (the symbols of the middle line; the length of the string and the stderr line are the same, the symbols are read
                // only by the numbered display, see DoShow) and, beyond twice the size, in the heap behind the three arrays (valgrind: invalid write)
                if (cons.Extent1 > 2 * cons.Maxc)
                    throw new FastaShuffleStatistics.UndefinedBehaviourException("A library subset that starts behind the end of a sequence leaves a string behind the alignment that is longer than the line buffers of the display: the program writes behind the three buffers (heap overrun; refused).");
                if (Math.Max(cons.Strlen0, cons.Strlen1) > cons.Nc)
                    _err.Append(" mshowalign: nc/maxc: " + I(cons.Nc) + "/" + I(cons.Maxc) + " seqc0/1: " + I(cons.Strlen0) + "/" + I(cons.Strlen1) + "\n");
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
                else if (firstLine && !m11 && (mx & Ssearch36Display.MxAType) != 7)
                {
                    if (mblast)
                        Out(">" + Pad(blineP, lLlen + 15) + "\nLength=" + I(unit.N1Tot) + "\n");
                    else
                        Out(">>" + Pad(blineP, lLlen - 5) + " (" + I(unit.N1Tot) + " " + sqnam + ")\n");
                }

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

                if (mblast)
                {
                    Out("\n Score = " + F(lbits, 1) + " bits (" + I(rstScore) + "),  Expect = " + G(EOf(lz, rec), 1) + "\n");
                    int den = lc - ngap;
                    Out(" Identities = " + I(cur.NIdent) + "/" + I(den) + " (" + I((int)((100.0 * (float)cur.NIdent + 0.5) / (float)den)) + "%)");
                    if (!_nt)
                        Out(", Positives = " + I(cur.NPos) + "/" + I(den) + " (" + I((int)((100.0 * (float)cur.NPos + 0.5) / (float)den)) + "%)");
                    Out(", Gaps = " + I(ngap) + "/" + I(den) + " (" + I((int)((100.0 * (float)ngap + 0.5) / (float)den)) + "%)\n");
                    if (_nt)
                        Out(rev ? " Strand=Minus/Plus\n" : " Strand=Plus/Plus\n");
                }
                else if (m10)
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
                        name0 = (name0.Length >= nml ? name0[..(nml - 1)] : name0) + (mblast ? string.Empty : "-");
                    }

                    Out(" s-w opt: " + PadL(I(rstScore), 3) + infoStr);
                    if (Statistics)
                    {
                        string preE = html ? "<font color=\"darkred\">" : string.Empty, postE = html ? "</font>" : string.Empty;
                        Out("  Z-score: " + PadL(F(lz, 1), 4) + "  bits: " + PadL(F(lbits, 1), 3) + " " + preE + "E(" + I(_eo.PrintZdbSize) + "): " + PadL(G(EOf(lz, rec), 2), 4) + postE);
                        if (_eo.ZsFlagEnd > 20)
                            Out(" E2(): " + PadL(G(EOf(ZOf(rec, rstScore, rstComp, second: true), rec), 2), 4));
                    }

                    Out("\n");
                }

                DoShow(g, cons, dopt, name0, name1, nml, n1, cur.SwScore, dispPercent, dispSimilar, dispAlen, sqnam, graphOnly, linkName);
                if (m10 && (mx & Ssearch36Display.MxM9Summ) != 0 && (o.ShowCode & Ssearch36Display.ShowCodeAlign) == Ssearch36Display.ShowCodeAlign && cur.Code.Length > 0)
                    Out("; al_code: " + cur.Code + "\n");
                if (html)
                    Out("</pre><hr />");
                Flush();
                cur = cur.Next;
                if (cur is not null)
                {
                    if (html)
                    {
                        linkName = lName + "_" + I(cur.Index);
                        Out("<a name=\"" + linkName + "\"><pre>");
                    }
                    else if (!mblast)
                    {
                        Out(">--\n");
                    }
                }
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

    // the copy of the library line that is longer than seqc1 overwrote the first symbols of seqca with letters, which the numbered display reads as indices of its symbol table (a table of a few characters: undefined)
    private static void CheckSymbols(Ssearch36Display.Consensus cons)
    {
        if (cons.Extent1 > cons.Maxc && cons.Extent1 - cons.Maxc > cons.Mins)
            throw new FastaShuffleStatistics.UndefinedBehaviourException("A library subset that starts behind the end of a sequence leaves a string behind the alignment that is longer than the line buffer of the display: the program overwrites the symbols of the alignment, which the display reads as an index outside its symbol table (refused).");
    }

    // do_show: the line of the score, the map and the numbered alignment
    private void DoShow(Ssearch36Display.Geometry g, Ssearch36Display.Consensus cons, Ssearch36DisplayOptions dopt, string name0, string name1, int nml, int n1, int score, float percent, float gpercent, int lc, string sqnam, bool graphOnly, string linkName)
    {
        int mx = _o.MarkX;
        int n0 = _queryCodes.Length;
        if (graphOnly)
        {
            Ssearch36Display.DisGraph(_cur, n0, n1, percent, score, g.Amin0, g.Amin1, g.Amax0, g.Amax1, _o.Sq0Off, name0, name1, nml, _o.LLen, mx, ref _gscale);
            return;
        }

        if ((mx & Ssearch36Display.MxM10Form) != 0)
        {
            Out("; sw_score: " + I(score) + "\n; sw_ident: " + PadL(F((double)percent / 100.0, 3), 5) + "\n; sw_sim: " + PadL(F((double)gpercent / 100.0, 3), 5) + "\n; sw_overlap: " + I(lc) + "\n");
            CheckSymbols(cons);
            Ssearch36Display.DisCons(_cur, dopt, cons, g, n0, n1, name0, name1, nml, _nt);
            return;
        }

        if ((mx & Ssearch36Display.MxMBlast) == 0)
            Out("Smith-Waterman score: " + I(score) + "; " + PadL(F(percent, 1), 4) + "% identity (" + PadL(F(gpercent, 1), 4) + "% similar) in " + I(lc) + " " + sqnam + " overlap (" + I(g.DStart0) + "-" + I(g.DStop0) + ":" + I(g.DStart1) + "-" + I(g.DStop1) + ")\n");
        // do_url1 flushes the stream before it writes the links (twice, nothing between)
        if ((mx & Ssearch36Display.MxHtml) != 0)
            Flush();
        if ((mx & Ssearch36Display.MxAMap) != 0 && (mx & Ssearch36Display.MxAType) != Ssearch36Display.MxAType)
        {
            Out("\n");
            Ssearch36Display.DisGraph(_cur, n0, n1, percent, score, g.Amin0, g.Amin1, g.Amax0, g.Amax1, _o.Sq0Off, name0, name1, nml, _o.LLen, mx, ref _gscale);
        }

        if ((mx & Ssearch36Display.MxHtml) != 0)
            Out("<!-- ALIGN_START \"" + linkName + "\" -->");
        CheckSymbols(cons);
        Ssearch36Display.DisCons(_cur, dopt, cons, g, n0, n1, name0, name1, nml, _nt);
        if ((mx & Ssearch36Display.MxHtml) != 0)
            Out("<!-- ALIGN_STOP -->");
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
