using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

// The driver of the report (comp_lib9.c main loop for one query) and the headers and footers of compacc2e.c (print_header1 .. print_header5, prhist): the same text goes to stdout, to the file of -O and to the file of every -m F entry,
// each with the settings of its own output format (struct markx_str).
internal sealed partial class ReportRun
{
    private const string RefStr = "T. F. Smith and M. S. Waterman, (1981) J. Mol. Biol. 147:195-197; \n W.R. Pearson (1991) Genomics 11:635-650\n";

    private void Out(string s) => _cur.Append(s);

    private bool IsHtml => (_o.MarkX & Ssearch36Display.MxHtml) != 0;

    // print_header1
    private void PrintHeader1()
    {
        int mx = _o.MarkX;
        bool m8 = (mx & Ssearch36Display.MxM8Out) != 0;
        bool blast2 = (mx & Ssearch36Display.MxMBlast2) != 0;
        if (!(m8 || blast2) || (mx & Ssearch36Display.MxM8Comment) != 0)
            Out("#" + ArgvLine() + "\n");
        if ((mx & Ssearch36Display.MxM11Out) != 0)
            Out("#:lav\n\nd {\n   \"" + ArgvLine()[1..] + "\"\n}\n");
        if (IsHtml)
            Out("<pre>\n");
        if (_o.StdOutput)
            Out("SSEARCH performs a Smith-Waterman search\n version " + VerStr + "\nPlease cite:\n " + RefStr + "\n");
        if (blast2)
            Out("SSEARCH " + VerStr + "\n\nReference: " + RefStr + "\n\n");
    }

    // print_header2
    private void PrintHeader2(Ssearch36Query q)
    {
        _ = q;
        int mx = _o.MarkX;
        string range = RangeLabel(_eo.RangeLimits.Low, _eo.RangeLimits.High);
        if (_o.StdOutput)
        {
            Out("Query: " + Ssearch36Reader.ParseName(_o.QueryFile).FileName + "\n");
            string tail = string.Empty;
            if (_nt && _o.Revcomp)
                tail = " (reverse complement)";
            else if (_nt && (_o.ForwardOnly || _o.RnaQuery))
                tail = " (forward-only)";
            Out("  1>>>" + _qtitle + tail + "\n");
            Out("Library: " + LibraryTitle + range + "\n");
            Out("  " + FastaShuffleStatistics.DbResidues(_eo.DbLength, _eo.DbCarry, true) + " residues in " + PadL(I(_eo.DbEntries), 5) + (_eo.DbCarry == 0 ? " sequences\n" : " library sequences\n"));
        }
        else if ((mx & (Ssearch36Display.MxM8Out + Ssearch36Display.MxM8Comment)) == (Ssearch36Display.MxM8Out + Ssearch36Display.MxM8Comment))
        {
            Out("# SSEARCH " + VerStr + "\n# Query: " + _qtitle + "\n# Database: " + LibraryTitle + "\n");
        }

        if (IsHtml)
            Out("</pre>\n");
    }

    // prhist: the block between the residue line and Algorithm:
    private void PrHist()
    {
        bool stats0 = _o.ZFlag >= 0;
        var block = FastaShuffleStatistics.BlockLines(_eo, stats0, !_o.NoHist);
        Out(IsHtml ? "<pre>\n" : "\n");
        for (int i = 2; i < block.Count; i++)
            Out(block[i] + "\n");
        Out("Algorithm: " + Algorithm + "\nParameters: " + _parameters + "\n");
        if (stats0)
        {
            Out(" Scan time: " + PadL("0.000", 6) + "\n");
            if (IsHtml)
                Out("</pre>\n<hr />\n");
        }
    }

    private void WriteAll(Ssearch36Query q)
    {
        var o = _o;
        var stdout = _out;
        _cur = stdout;
        StringBuilder outfd = stdout;

        PrintHeader1();
        Flush();
        PrintHeader2(q);
        Flush();
        if (o.StdOutput)
        {
            PrHist();
            Flush();
        }

        // -O: the file of the run; it belongs to the head of markx_list (a head is made from the run's settings when no -m was given)
        var fds = new Dictionary<MarkxStr, StringBuilder>(ReferenceEqualityComparer.Instance);
        var streams = new Dictionary<MarkxStr, FileStream>(ReferenceEqualityComparer.Instance);
        FileStream? outStream = null;
        if (!string.IsNullOrEmpty(o.OutFile))
        {
            outStream = NewFileStream(o.OutFile);
            OpenFileStream(outStream);
            outfd = outStream.Text;
            if (o.MarkxList is null)
            {
                o.MarkxList = new MarkxStr();
                o.MarkxList.CopyFrom(o);
            }

            o.MarkxList.OutFile = o.OutFile;
            fds[o.MarkxList] = outfd;
            streams[o.MarkxList] = outStream;
        }

        var entries = new List<MarkxStr>();
        for (var cur = o.MarkxList; cur is not null; cur = cur.Next)
        {
            if (string.IsNullOrEmpty(cur.OutFile))
                continue;
            if (!fds.ContainsKey(cur))
            {
                // the same name opened a second time: a stream of its own over the same file
                streams[cur] = NewFileStream(cur.OutFile);
                fds[cur] = streams[cur].Text;
            }

            entries.Add(cur);
        }

        var save = new MarkxStr();
        save.CopyFrom(o);
        foreach (var e in entries)
        {
            e.CopyTo(o);
            OpenFileStream(streams[e]);
            _cur = fds[e];
            PrintHeader1();
            Flush();
            PrintHeader2(q);
            Flush();
            if (o.StdOutput)
            {
                PrHist();
                Flush();
            }
        }

        save.CopyTo(o);
        _cur = stdout;

        // nshow
        int nbest = _eo.Records.Count;
        int nskip = 0;
        bool stats = o.ZFlag >= 0;
        if (stats)
        {
            while (nskip < nbest && _eo.Records[nskip].E < o.ELow)
                nskip++;
        }

        double eCut = o.ECutSet ? o.ECut : DefaultECut();
        int nshow;
        if (stats)
        {
            int i = nskip;
            while (i < nbest && _eo.Records[i].E < eCut)
                i++;
            if (!o.MShowSet)
            {
                nshow = Math.Min(i - nskip, nbest - nskip);
            }
            else if (o.MShowMin == 1)
            {
                nshow = o.MShow;
            }
            else if (o.MShowMin == 2)
            {
                nshow = Math.Max(o.MShow, i - nskip);
            }
            else if (o.MShow >= 0)
            {
                nshow = Math.Min(o.MShow, i - nskip);
            }
            else
            {
                nshow = nbest - nskip;
            }
        }
        else
        {
            nshow = o.MShow >= 0 ? Math.Min(o.MShow, nbest) : nbest;
        }

        // pre_load_best reads bestp_arr[nskip .. nskip + nshow - 1]: a slot behind the last score is a null pointer (measured: segmentation fault for every -b =n above the number of scores, valgrind: invalid read of size 8; also with -m 11)
        if (nshow > nbest - nskip && (o.TotMarkX & (Ssearch36Display.MxM9Summ | Ssearch36Display.MxMBlast | Ssearch36Display.MxMBlast2 | Ssearch36Display.MxM8Out | Ssearch36Display.MxM8Comment | Ssearch36Display.MxM11Out)) != 0)
            throw new NotSupportedException("-b =n asks for more scores than the library has: the program reads behind its list of best scores and dies with a segmentation fault (refused).");

        if (nshow <= 0)
        {
            if (o.StdOutput)
                outfd.Append("!! No sequences with E() < " + G(eCut, 5) + "\n");
            nshow = 0;
        }
        else
        {
            var shown = _eo.Records.Skip(nskip).ToList();
            _shown = shown;

            // pre-load and pre-align the sequences the report needs now (comp_lib9.c "if we need alignment info now"): the repeat thresholds and the alignments of the hits
            if ((o.TotMarkX & (Ssearch36Display.MxM9Summ + Ssearch36Display.MxMBlast + Ssearch36Display.MxMBlast2 + Ssearch36Display.MxM8Out + Ssearch36Display.MxM8Comment)) != 0)
            {
                PreLoadBest();
                for (int k = 0; k < nshow; k++)
                {
                    var hit = HitOf(shown[k]);
                    if (o.DoRep)
                        hit.RepeatThreshold = RepeatThreshold(hit.Rec);
                    BuildChain(hit);
                }
            }

            // print_header3, showbest
            PrintHeader3();
            ShowBest(shown, ref nshow, o.MarkX);
            foreach (var e in entries)
            {
                e.CopyTo(o);
                _cur = fds[e];
                PrintHeader3();
                int n = nshow;
                ShowBest(shown, ref n, o.MarkX);
            }

            save.CopyTo(o);
            _cur = stdout;

            // the alignments of the run (to -O when it is given), then those of the -m F files
            if (nshow > 0 && o.AShow != 0)
            {
                _cur = outfd;
                PrintHeader4();
                ShowAlign(nshow, o.MarkX);
                Flush();
                _cur = stdout;
            }

            foreach (var e in entries)
            {
                if (ReferenceEquals(fds[e], outfd))
                    continue;
                e.CopyTo(o);
                _cur = fds[e];
                PrintHeader4();
                ShowAlign(nshow, o.MarkX);
                Flush();
            }

            save.CopyTo(o);
            _cur = stdout;
        }

        // end_l
        if (nshow == 0 && (o.MarkX & Ssearch36Display.MxM8Comment) != 0)
            outfd.Append("# 0 hits found\n");
        PrintHeader4a(outfd);
        foreach (var e in entries)
        {
            var fd = fds[e];
            if (ReferenceEquals(fd, outfd))
                continue;
            if (nshow == 0 && (e.MarkX & Ssearch36Display.MxM8Comment) != 0)
                fd.Append("# 0 hits found\n");
            PrintHeader4a(fd);
        }

        // fflush(outfd) at the end of the query
        _cur = outfd;
        Flush();

        // print_header5: stdout, then every file
        _cur = stdout;
        PrintHeader5();
        foreach (var e in entries)
        {
            e.CopyTo(o);
            _cur = fds[e];
            PrintHeader5();
            CloseFileStream(streams[e]);
        }

        save.CopyTo(o);
        _cur = stdout;
        foreach (var kv in AssembleFiles())
            _files[kv.Key] = kv.Value;
    }

    // comp_lib9.c: the name of the library is cut at the first blank (the type of the library follows it)
    private string LibraryTitle => CStr.CutAt(_o.LibraryFile, ' ');

    private string MatrixLabel => _parameters[.._parameters.IndexOf(" matrix (", StringComparison.Ordinal)];

    private double DefaultECut() => _nt ? 2.0 : 10.0;

    // print_header3: before showbest, the BLAST-like report names the database and the query
    private void PrintHeader3()
    {
        if ((_o.MarkX & Ssearch36Display.MxMBlast2) == 0)
            return;
        Out("\nDatabase: " + LibraryTitle + "\n     " + PadL(I(_eo.DbEntries), 12) + " sequences; " + I(_eo.DbLength) + " total letters\n\n\n");
        Out("\nQuery= " + _qtitle + "\nLength=" + I(_queryCodes.Length) + "\n");
    }

    // print_header4a
    private void PrintHeader4a(StringBuilder fd)
    {
        int mx = _o.MarkX;
        if ((mx & Ssearch36Display.MxM8Out) == 0 && (mx & (Ssearch36Display.MxM10Form + Ssearch36Display.MxM9Summ)) != 0 && !IsShowId)
            fd.Append(">>><<<\n");
    }

    // print_header5
    private void PrintHeader5()
    {
        int mx = _o.MarkX;
        if ((mx & Ssearch36Display.MxMBlast2) != 0)
        {
            var kar = _setup.UngappedKarlin();
            string row = " " + PadL(F(kar.Lambda, 3), 6) + "  " + PadL(F(kar.K, 3), 6) + "  " + PadL(F(kar.H, 3), 6);
            Out("\n\nLambda      K     H\n" + row + "\n\n" + "\nGapped\nLambda\n" + row + "\n" + "\nEffective search space used: " + I(_eo.DbEntries) + "\n\n");
        }

        if ((mx & Ssearch36Display.MxM8Comment) != 0)
            Out("# SSEARCH processed 1 queries\n");
        if (!((mx & Ssearch36Display.MxM8Out) != 0 || (mx & Ssearch36Display.MxHtml) != 0) && (mx & (Ssearch36Display.MxM10Form + Ssearch36Display.MxM9Summ)) != 0)
            Out(">>>///\n");
        if (IsHtml)
            Out("<pre>");
        if (_o.StdOutput)
        {
            string t = Ctime(_req.UnixSeconds);
            Out("\n" + I(_queryCodes.Length) + " residues in 1 query   sequences\n");
            Out(FastaShuffleStatistics.DbResidues(_eo.DbLength, _eo.DbCarry, false) + " residues in " + I(_eo.DbEntries) + " library sequences\n");
            Out(" Tcomplib [" + VerStr + "] (1 proc in memory [0G])\n start: " + t + " done: " + t + "\n");
            Out(" Total Scan time: " + PadL("0.000", 6) + " Total Display time: " + PadL("0.000", 6) + "\n");
            Out("\nFunction used was SSEARCH [" + VerStr + "]\n");
        }

        if (IsHtml)
            Out("</pre>\n");
        if ((mx & Ssearch36Display.MxMBlast2) != 0)
        {
            Out("\n  Database: " + LibraryTitle + "\n  Number of letters in database: " + I(_eo.DbLength) + "\n  Number of sequences in database: " + I(_eo.DbEntries) + "\n");
            Out("\n\n\nMatrix: " + MatrixLabel + "\nGap Penalties: Existence: -" + I(_setup.GapOpen) + ", Extension: -" + I(_setup.GapExtend) + "\n");
        }
    }

    private static string Ctime(long unixSeconds)
    {
        var d = DateTimeOffset.FromUnixTimeSeconds(unixSeconds).UtcDateTime;
        return d.ToString("ddd MMM ", CultureInfo.InvariantCulture) + d.Day.ToString(CultureInfo.InvariantCulture).PadLeft(2) + d.ToString(" HH:mm:ss yyyy", CultureInfo.InvariantCulture);
    }

    private static string RangeLabel(int low, int high)
    {
        const int Big = 500000000;
        if (low > 0 && high < Big)
            return $" (range: {I(low)}-{I(high)})";
        if (low > 0)
            return $" (range: >{I(low)})";
        if (high < Big)
            return $" (range: <{I(high)})";
        return string.Empty;
    }

    // print_header4: the transition to the alignments
    private void PrintHeader4()
    {
        int mx = _o.MarkX;
        string unit = _nt ? "nt" : "aa";
        if (_o.StdOutput && (mx & (Ssearch36Display.MxAMap + Ssearch36Display.MxHtml + Ssearch36Display.MxM9Summ)) != 0 && (mx & Ssearch36Display.MxM10Form) == 0)
            Out("\n>>>" + InfoQLabel() + (_o.Revcomp ? "_rev" : string.Empty) + ", " + I(_queryCodes.Length) + " " + unit + " vs " + LibraryTitle + " library\n");
        if ((mx & Ssearch36Display.MxM10Form) != 0)
        {
            Out("\n>>>" + InfoQLabel() + (_o.Revcomp ? "-" : string.Empty) + ", " + I(_queryCodes.Length) + " " + unit + " vs " + LibraryTitle + " library\n");
            Out("; pg_name: ssearch36\n; pg_ver: " + VerStr + "\n; pg_argv: " + ArgvLine());
            Out(ProgramInfo());
            if (Statistics)
            {
                var (maxDev, nChiSq, maxDevI, cumHl) = FastaShuffleStatistics.KolmogorovSmirnov(_eo, !_o.NoHist);
                if (cumHl <= 0)
                    cumHl = -1;
                Out("; mp_extrap: 60000 " + I(_eo.Hist.Entries) + "\n; mp_stats: " + _eo.Hist.StatInfo.Replace('\n', ' ') + "\n; mp_KS: "
                    + PadL(F(maxDev / (float)cumHl, 4), 6) + " (N=" + I(nChiSq) + ") at " + PadL(I(maxDevI), 3) + "\n");
                Out("; mp_Algorithm: " + Algorithm + "\n; mp_Parameters: " + _parameters + "\n");
            }
        }
    }

    // info_gstring3 (the pstring2 of get_param): the algorithm and its matrix and gap penalties in tagged form
    private string ProgramInfo()
    {
        var m = System.Text.RegularExpressions.Regex.Match(_parameters, @"^(?<name>.*) matrix \((?<h>-?\d+):(?<l>-?\d+)\)(?<xs>xS)?, open/ext: (?<open>-?\d+)/(?<ext>-?\d+)$");
        string pg = Algorithm[..Algorithm.IndexOf(" (7.2", StringComparison.Ordinal)];
        string rel = Algorithm[(Algorithm.IndexOf("(7.2", StringComparison.Ordinal) + 1)..^1];
        return "; pg_name_alg: " + pg + "\n; pg_ver_rel: " + rel + "\n; pg_matrix: " + m.Groups["name"].Value + " (" + m.Groups["h"].Value + ":" + m.Groups["l"].Value + ")" + m.Groups["xs"].Value
            + "\n; pg_open-ext: " + m.Groups["open"].Value + " " + m.Groups["ext"].Value + "\n";
    }

    private string InfoQLabel()
    {
        string t = _qtitleRaw;
        int sp = t.IndexOf(' ', StringComparison.Ordinal);
        return sp >= 0 ? t[..sp] : t;
    }
}
