using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

internal sealed partial class ReportRun
{
    private const string Cite = " T. F. Smith and M. S. Waterman, (1981) J. Mol. Biol. 147:195-197; \n W.R. Pearson (1991) Genomics 11:635-650\n";

    private void Out(string s) => _out.Append(s);

    private void WriteAll(Ssearch36Query q)
    {
        var o = _o;
        int mx = o.MarkX;
        bool m8 = (mx & Ssearch36Display.MxM8Out) != 0;
        bool blast2 = (mx & Ssearch36Display.MxMBlast2) != 0;
        if ((mx & (Ssearch36Display.MxM11Out | Ssearch36Display.MxHtml)) != 0)
            throw new NotSupportedException("-m 6 / -m 11 (HTML, lav) are not ported yet.");
        if (blast2)
            throw new NotSupportedException("-m BB is not ported yet.");

        // print_header1
        if (!m8 || (mx & Ssearch36Display.MxM8Comment) != 0)
            Out("#" + ArgvLine() + "\n");
        if (o.StdOutput)
            Out("SSEARCH performs a Smith-Waterman search\n version " + VerStr + "\nPlease cite:\n" + Cite + "\n");

        // print_header2
        string range = RangeLabel(_eo.RangeLimits.Low, _eo.RangeLimits.High);
        if (o.StdOutput)
        {
            Out("Query: " + o.QueryFile + "\n");
            string tail = string.Empty;
            if (_nt && o.Revcomp)
                tail = " (reverse complement)";
            else if (_nt && (o.ForwardOnly || o.RnaQuery))
                tail = " (forward-only)";
            Out("  1>>>" + _qtitle + tail + "\n");
            Out("Library: " + o.LibraryFile + range + "\n");
            Out("  " + PadL(I(_eo.DbLength), 7) + " residues in " + PadL(I(_eo.DbEntries), 5) + " sequences\n");
        }
        else if ((mx & (Ssearch36Display.MxM8Out + Ssearch36Display.MxM8Comment)) == (Ssearch36Display.MxM8Out + Ssearch36Display.MxM8Comment))
        {
            Out("# SSEARCH " + VerStr + "\n# Query: " + _qtitle + "\n# Database: " + o.LibraryFile + "\n");
        }

        // prhist: the block between the residue line and Algorithm:
        if (o.StdOutput)
        {
            bool stats0 = o.ZFlag >= 0;
            var block = FastaShuffleStatistics.BlockLines(_eo, stats0);
            for (int i = 1; i < block.Count; i++)
                Out(block[i] + "\n");
            Out("Algorithm: " + Algorithm + "\nParameters: " + _parameters + "\n");
            if (stats0)
                Out(" Scan time: " + PadL("0.000", 6) + "\n");
        }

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

        // pre_load_best reads bestp_arr[nskip .. nskip + nshow - 1]: a slot behind the last score is a null pointer (measured: segmentation fault for every -b =n above the number of scores, valgrind: invalid read of size 8)
        if (nshow > nbest - nskip && (o.TotMarkX & (Ssearch36Display.MxM9Summ | Ssearch36Display.MxMBlast | Ssearch36Display.MxMBlast2 | Ssearch36Display.MxM8Out | Ssearch36Display.MxM8Comment)) != 0)
            throw new NotSupportedException("-b =n asks for more scores than the library has: the program reads behind its list of best scores and dies with a segmentation fault (refused).");

        if (nshow <= 0)
        {
            if (o.StdOutput)
                Out("!! No sequences with E() < " + G(eCut, 5) + "\n");
            if ((mx & Ssearch36Display.MxM8Comment) != 0)
                Out("# 0 hits found\n");
            FinishAll(mx, hits: 0);
            return;
        }

        var shown = _eo.Records.Skip(nskip).ToList();
        ShowBest(shown, ref nshow, mx);
        if (nshow > 0 && o.AShow != 0)
        {
            PrintHeader4(q);
            ShowAlign(nshow, mx);
        }

        if (nshow == 0 && (mx & Ssearch36Display.MxM8Comment) != 0)
            Out("# 0 hits found\n");
        FinishAll(mx, nshow);
    }

    private double DefaultECut() => _nt ? 2.0 : 10.0;

    private void FinishAll(int mx, int hits)
    {
        _ = hits;
        // print_header4a
        if ((mx & Ssearch36Display.MxM8Out) == 0 && (mx & (Ssearch36Display.MxM10Form + Ssearch36Display.MxM9Summ)) != 0 && !IsShowId)
            Out(">>><<<\n");
        // print_header5
        if ((mx & Ssearch36Display.MxM8Comment) != 0)
            Out("# SSEARCH processed 1 queries\n");
        if (!((mx & Ssearch36Display.MxM8Out) != 0 || (mx & Ssearch36Display.MxHtml) != 0) && (mx & (Ssearch36Display.MxM10Form + Ssearch36Display.MxM9Summ)) != 0)
            Out(">>>///\n");
        if (_o.StdOutput)
        {
            string t = Ctime(_req.UnixSeconds);
            Out("\n" + I(_queryCodes.Length) + " residues in 1 query   sequences\n");
            Out(I(_eo.DbLength) + " residues in " + I(_eo.DbEntries) + " library sequences\n");
            Out(" Tcomplib [" + VerStr + "] (1 proc in memory [0G])\n start: " + t + " done: " + t + "\n");
            Out(" Total Scan time: " + PadL("0.000", 6) + " Total Display time: " + PadL("0.000", 6) + "\n");
            Out("\nFunction used was SSEARCH [" + VerStr + "]\n");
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
    private void PrintHeader4(Ssearch36Query q)
    {
        _ = q;
        int mx = _o.MarkX;
        string unit = _nt ? "nt" : "aa";
        if (_o.StdOutput && (mx & (Ssearch36Display.MxAMap + Ssearch36Display.MxHtml + Ssearch36Display.MxM9Summ)) != 0 && (mx & Ssearch36Display.MxM10Form) == 0)
            Out("\n>>>" + InfoQLabel() + (_o.Revcomp ? "_rev" : string.Empty) + ", " + I(_queryCodes.Length) + " " + unit + " vs " + _o.LibraryFile + " library\n");
        if ((mx & Ssearch36Display.MxM10Form) != 0)
        {
            Out("\n>>>" + InfoQLabel() + (_o.Revcomp ? "-" : string.Empty) + ", " + I(_queryCodes.Length) + " " + unit + " vs " + _o.LibraryFile + " library\n");
            Out("; pg_name: ssearch36\n; pg_ver: " + VerStr + "\n; pg_argv: " + ArgvLine());
            Out(ProgramInfo());
            if (Statistics)
            {
                var (maxDev, nChiSq, maxDevI, cumHl) = FastaShuffleStatistics.KolmogorovSmirnov(_eo);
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
