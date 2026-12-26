// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.Motifs, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S107, S1854, S1066, S3358, S1125, S127, S1905, S2325, S1643
using System.Globalization;
using System.Text;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.Motifs;

using Seqeron.Genomics.Analysis;

/// <summary><c>showseq</c> of EMBOSS 6.6.0 (<c>emboss/showseq.c</c>): the display of nucleotide sequences with the things the format asks for (B09 WP112, F442).</summary>
public static partial class EmbossMotifPrograms
{
    private const string ShowseqFormats = "0:Enter your own list of things to display, 1:Sequence only, 2:Default sequence with features, 3:Pretty sequence, 4:One frame translation, 5:Three frame translations, 6:Six frame translations, 7:Restriction enzyme map, 8:Baroque";

    private const string ShowseqThings = "S:Sequence, B:Blank line, 1:Frame1 translation, 2:Frame2 translation, 3:Frame3 translation, -1:CompFrame1 translation, -2:CompFrame2 translation, -3:CompFrame3 translation, T:Ticks line, N:Number ticks line, C:Complement sequence, F:Features, R:Restriction enzyme cut sites in forward sense, -R:Restriction enzyme cut sites in reverse sense, A:Annotation";

    // the files of a run as ajDatafileNewInNameS finds them: the work directory, ./.embossdata, the data directory; null when there is none
    private static string? DataFileText(IReadOnlyDictionary<string, string> files, string name)
    {
        if (files.TryGetValue(name, out string? text))
            return text;
        if (files.TryGetValue(".embossdata/" + name, out text))
            return text;
        if (files.TryGetValue(EmbossRunEnvironment.Current.DataDir + name, out text))
            return text;
        // the two files of the installation the restriction programs find in the data directory
        return name switch
        {
            "REBASE/embossre.equ" => EmbossRebaseData.EquivalentsText,
            "Emethylsites.dat" => EmbossRebaseData.MethylSitesText,
            _ => null,
        };
    }

    /// <summary>
    /// <c>showseq</c>: for every sequence the name, the description and the things of the format (the sequence, translations of the frames, ticks, complement, restriction sites, features, annotation) one above the other in blocks of <c>-width</c>.
    /// </summary>
    internal static EmbossRunResult Showseq(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("showseq");
        var all = EmbossProgramBase.Open("showseq", a, files, ctx, "gapdna", features: true);
        if (all is null)
            return EmbossProgramBase.Died(ctx);
        string baseName = EmbossOutPath.DefaultBaseName(all.Peek().Name, a.Raw("sequence") ?? "");
        string mfileName, formatname, enzymes, matchsource, matchtype, matchtag, matchvalue, outfile;
        IReadOnlyList<string> things;
        IReadOnlyList<EmbossRangeElement> translate, revtranslate, uppercase, highlight, annotation;
        bool stricttags, flat, single, blunt, sticky, ambiguity, plasmid, methyl, commercial, limit, threeletter, numberseq, nameseq, description, html;
        int matchsense, mincuts, maxcuts, sitelen, orfminsize, width, length, margin, offset;
        float minscore, maxscore;
        string? methylText = null;
        try
        {
            // the items in the order of the ACD file
            mfileName = a.Raw("mfile") ?? "Emethylsites.dat";
            if (mfileName.Length == 0)
                throw a.Die("mfile", "Error: Input file is required");
            methylText = DataFileText(files, mfileName) ?? EmbossRebaseData.MethylFileText(mfileName);
            // a directory opens as the data file, and the run ends when the methylation sites are read from it
            if (methylText is null && EmbossSeqall.DirectoryRead(files, mfileName) is null && !EmbossMatrixf.IsUnheldDataFile(mfileName))     // a file of the installation is found whatever the data directory is
                throw a.Die("mfile", $"Error: Unable to open data file '{mfileName}' for input");
            formatname = a.List("format", "2", ShowseqFormats, 1, 1, ",")[0];
            things = a.List("things", "B,N,T,S,A,F", ShowseqThings, 1, 100, ",");
            translate = EmbossProgramBase.Ranges(a, "translate", files);
            revtranslate = EmbossProgramBase.Ranges(a, "revtranslate", files);
            uppercase = EmbossProgramBase.Ranges(a, "uppercase", files);
            highlight = EmbossProgramBase.Ranges(a, "highlight", files);
            annotation = EmbossProgramBase.Ranges(a, "annotation", files);
            enzymes = a.Raw("enzymes") ?? "all";
            _ = a.List("table", "0", EmbossTrn.TableValues, 1, 1)[0];
            matchsource = a.Raw("sourcematch") ?? "*";
            matchtype = a.Raw("typematch") ?? "*";
            matchsense = a.IntLimited("sensematch", 0, -1, 1, ctx);
            minscore = a.Float("minscore", 0f);
            maxscore = a.Float("maxscore", 0f);
            matchtag = a.Raw("tagmatch") ?? "*";
            matchvalue = a.Raw("valuematch") ?? "*";
            stricttags = a.Bool("stricttags", false);
            flat = a.Bool("flatreformat", false);
            mincuts = a.IntLimited("mincuts", 1, 1, 1000, ctx);
            maxcuts = a.IntLimited("maxcuts", 2000000000, mincuts, int.MaxValue, ctx);
            sitelen = a.IntLimited("sitelen", 4, 2, 20, ctx);
            single = a.Bool("single", false);
            blunt = a.Bool("blunt", true);
            sticky = a.Bool("sticky", true);
            ambiguity = a.Bool("ambiguity", true);
            plasmid = a.Bool("plasmid", false);
            methyl = a.Bool("methylation", false);
            commercial = a.Bool("commercial", true);
            limit = a.Bool("limit", true);
            orfminsize = a.IntLimited("orfminsize", 0, 0, int.MaxValue, ctx);
            threeletter = a.Bool("threeletter", false);
            numberseq = a.Bool("number", false);
            width = a.IntLimited("width", 60, 1, int.MaxValue, ctx);
            length = a.IntLimited("length", 0, 0, int.MaxValue, ctx);
            margin = a.IntLimited("margin", 10, 0, int.MaxValue, ctx);
            nameseq = a.Bool("name", true);
            description = a.Bool("description", true);
            offset = a.Int("offset", 1);
            html = a.Bool("html", false);
            outfile = EmbossProgramBase.ReportOutfile(a, files, baseName, "showseq");
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        try
        {
            return ShowseqRun(a, ctx, all, outfile, mfileName, methylText, formatname, things, translate, revtranslate, uppercase, highlight, annotation, enzymes, matchsource, matchtype, matchsense, minscore, maxscore, matchtag, matchvalue,
                stricttags, flat, mincuts, maxcuts, sitelen, single, blunt, sticky, ambiguity, plasmid, methyl, commercial, limit, orfminsize, threeletter, numberseq, width, length, margin, nameseq, description, offset, html, files);
        }
        catch (EmbossProgramFatalException e)
        {
            var died = EmbossProgramBase.Fatal(ctx, e.Message);
            return outfile == "stdout" ? died : died with { Files = new Dictionary<string, string> { [outfile] = "" } };
        }
    }

    private static EmbossRunResult ShowseqRun(EmbossAcdArgs a, EmbossFeatureReadContext ctx, EmbossSeqall all, string outfile, string mfileName, string? methylText, string formatname, IReadOnlyList<string> things, IReadOnlyList<EmbossRangeElement> translate,
        IReadOnlyList<EmbossRangeElement> revtranslate, IReadOnlyList<EmbossRangeElement> uppercase, IReadOnlyList<EmbossRangeElement> highlight, IReadOnlyList<EmbossRangeElement> annotation, string enzymes, string matchsource, string matchtype,
        int matchsense, float minscore, float maxscore, string matchtag, string matchvalue, bool stricttags, bool flat, int mincuts, int maxcuts, int sitelen, bool single, bool blunt, bool sticky, bool ambiguity, bool plasmid, bool methyl,
        bool commercial, bool limit, int orfminsize, bool threeletter, bool numberseq, int width, int length, int margin, bool nameseq, bool description, int offset, bool html, IReadOnlyDictionary<string, string> files)
    {
        bool testscore = minscore != 0f || maxscore != 0f;
        if (minscore != 0f && maxscore == 0f && minscore > maxscore)
            maxscore = minscore;
        if (minscore == 0f && maxscore != 0f && minscore > maxscore)
            minscore = maxscore;

        // showseq_read_file_of_enzyme_names
        if (enzymes.StartsWith('@'))
        {
            string fname = enzymes.TrimStart('@');
            if (EmbossSeqall.NamedFileText(files, fname) is not { } names)
                throw new InvalidOperationException("showseq passes a pointer to a string to ajFatal where a string is expected (Assertion failed at ajfmt.c): the reference program dies by a signal.");
            var sb = new StringBuilder();
            foreach (string line in EmbossPat.Lines(names))
            {
                if (line.Length == 0 || line[0] is '#' or '!')
                    continue;
                sb.Append(line).Append(',');
            }

            enzymes = sb.ToString();
        }

        var warnings = new List<string>();
        // ajRangeIsOrdered
        bool ordered = true;
        uint last = 0;
        foreach (var el in translate)
        {
            uint st = unchecked((uint)el.Start), en = unchecked((uint)el.End);
            if (st <= last || en <= st)
            {
                ordered = false;
                break;
            }

            last = en;
        }

        if (!ordered)
            ctx.Warn("Translation ranges are not in ascending, non-overlapping order.");

        string format;
        switch (formatname)
        {
            case "0": format = string.Concat(things.Select(t => t + " ")); break;
            case "1": format = "S A "; break;
            case "2": format = "B N T S A F "; break;
            case "3": format = "B N T S A "; break;
            case "4": format = "B N T S B 1 A F "; break;
            case "5": format = "B N T S B 1 2 3 A F "; break;
            case "6": format = "B N T S B 1 2 3 T -3 -2 -1 A F "; break;
            case "7": format = "B R S N T C -R B 1 2 3 T -3 -2 -1 A "; break;
            default: format = "B 1 2 3 N T R S T C -R T -3 -2 -1 A F "; break;
        }

        format = EmbossStrOps.Upper(format);
        // ajTrnNewI(table) with the table that is still 0 (the code of -table is read after it)
        var trn = EmbossTrn.New(0);
        bool restrictFormat = format.Contains('R', StringComparison.Ordinal);
        string? enzText = null;
        Dictionary<string, string>? retable = null;
        if (restrictFormat)
        {
            if (single)
                maxcuts = mincuts = 1;
            retable = [];
            enzText = DataFileText(files, "REBASE/embossre.enz");
            if (enzText is null)
                throw new EmbossProgramFatalException("\n   EMBOSS An error in showseq.c at line 264:\nCannot locate enzyme file. Run REBASEEXTRACT");
            if (limit)
            {
                retable = EmbossPat.ReadEquivalents(DataFileText(files, "REBASE/embossre.equ")!);
            }
        }

        var report = new StringBuilder();
        a.OutputWritten(outfile, report.ToString);
        try
        {
            while (EmbossSeqretPrograms.TryNext(all, ctx, out var seq))
            {
                int begin = EmbossSeqRange.GetBegin(seq) - 1, end = EmbossSeqRange.GetEnd(seq) - 1;
                var restrictlist = new EmbossPat.MatchList();
                if (nameseq)
                    report.Append(html ? "<H2>" + seq.Name + "</H2>\n" : seq.Name + "\n");
                if (description)
                {
                    if (html)
                        report.Append("<H3>").Append(seq.Desc).Append("</H3>\n");
                    else
                    {
                        int wrap = unchecked(width + margin);
                        report.Append(wrap < 0 ? seq.Desc : EmbossText.FmtWrap(seq.Desc, wrap)).Append('\n');
                    }
                }

                var newfeattab = new List<EmbossSeqFeature>();
                ShowseqFeatureFilter(seq.Fttable?.NewFtable(), newfeattab, matchsource, matchtype, matchsense, testscore, minscore, maxscore, matchtag, matchvalue, stricttags);
                if (restrictFormat)
                {
                    string? methylContent = methylText;
                    if (methyl && methylContent is null && EmbossSeqall.DirectoryRead(files, mfileName) is { } unreadable)
                        throw unreadable;
                    if (methyl && methylContent is null && Array.IndexOf(EmbossRebaseData.MethylCrashFiles, mfileName) >= 0)
                        throw new InvalidOperationException($"'{mfileName}' is a file of the data directory of EMBOSS that showseq reads as the methylation file: the reference program dies by a signal on it (surveyed with the installed program): it has no defined result.");
                    if (methyl && methylContent is null)
                        throw new NotSupportedException(Array.IndexOf(EmbossRebaseData.MethylQuotingFiles, mfileName) >= 0
                            ? $"'{mfileName}' is a data file of the EMBOSS installation that showseq reads as the methylation file and whose lines the program quotes in its warnings: this port does not hold the text of the file (owner decision O-14): give it in the files of the run."
                            : $"'{mfileName}' is a data file of the EMBOSS installation (the methylation sites) that this port does not hold: give it in the files of the run.");
                    uint hits = EmbossPat.Match(seq.Name, seq.SeqText, 1, (uint)seq.SeqText.Length, enzText!, methylContent, enzymes, (uint)sitelen, plasmid, ambiguity, (uint)mincuts, (uint)maxcuts, blunt, sticky, commercial, methyl, restrictlist, ctx.Warn);
                    if (hits != 0)
                    {
                        EmbossPat.Restrict(restrictlist, hits, !limit, false);
                        if (limit)
                            EmbossPat.Preferred(restrictlist, retable!);
                    }
                }

                var ss = new EmbossShow(seq, begin, end, width, length, margin, html, offset);
                if (html)
                    report.Append("<PRE>");
                ShowseqFormatShow(ss, format, trn, translate, revtranslate, uppercase, highlight, threeletter, numberseq, newfeattab, orfminsize, restrictlist.Items, plasmid, flat, annotation);
                report.Append(ss.Print());
                report.Append('\n');
                if (html)
                    report.Append("</PRE>\n");
            }
        }
        catch (EmbossProgramFatalException e)
        {
            // ajFatal ends the program with exit(): the report written so far (the names and descriptions of the sequences up to the one that failed) is in the output
            var died = EmbossProgramBase.Fatal(ctx, e.Message);
            return outfile == "stdout" ? died with { Stdout = report.ToString() } : died with { Files = new Dictionary<string, string> { [outfile] = report.ToString() } };
        }

        _ = warnings;
        return EmbossProgramBase.OutfileResult(ctx, outfile, report.ToString());
    }

    // showseq_FormatShow
    private static void ShowseqFormatShow(EmbossShow ss, string format, EmbossTrn trn, IReadOnlyList<EmbossRangeElement> translate, IReadOnlyList<EmbossRangeElement> revtranslate, IReadOnlyList<EmbossRangeElement> uppercase,
        IReadOnlyList<EmbossRangeElement> highlight, bool threeletter, bool numberseq, IReadOnlyList<EmbossSeqFeature> feat, int orfminsize, IReadOnlyList<EmbossRestrictMatch> restrictlist, bool plasmid, bool flat,
        IReadOnlyList<EmbossRangeElement> annotation)
    {
        const string whiteplus = " \t,.!@#$%^&*()_+|~`\\={}[]:;\"'<>,.?/";
        int pos = 0;
        while (pos < format.Length)
        {
            int start = pos;
            while (pos < format.Length && !whiteplus.Contains(format[pos], StringComparison.Ordinal))
                pos++;
            string code = EmbossStrOps.Upper(format[start..pos]);
            while (pos < format.Length && whiteplus.Contains(format[pos], StringComparison.Ordinal))
                pos++;
            switch (code)
            {
                case "S": ss.AddSeq(numberseq, threeletter, uppercase, highlight); break;
                case "B": ss.AddBlank(); break;
                case "1": ss.AddTran(trn, 1, threeletter, numberseq, translate, orfminsize, false, false, false, false); break;
                case "2": ss.AddTran(trn, 2, threeletter, numberseq, translate, orfminsize, false, false, false, false); break;
                case "3": ss.AddTran(trn, 3, threeletter, numberseq, translate, orfminsize, false, false, false, false); break;
                case "-1": ss.AddTran(trn, -1, threeletter, numberseq, revtranslate, orfminsize, false, false, false, false); break;
                case "-2": ss.AddTran(trn, -2, threeletter, numberseq, revtranslate, orfminsize, false, false, false, false); break;
                case "-3": ss.AddTran(trn, -3, threeletter, numberseq, revtranslate, orfminsize, false, false, false, false); break;
                case "T": ss.AddTicks(); break;
                case "N": ss.AddTicknum(); break;
                case "C": ss.AddComp(numberseq); break;
                case "F": ss.AddFT(feat); break;
                case "R": ss.AddRE(1, restrictlist, plasmid, flat); break;
                case "-R": ss.AddRE(-1, restrictlist, plasmid, flat); break;
                case "A": ss.AddNote(annotation); break;
                default:
                    throw new EmbossProgramFatalException($"\n   EMBOSS An error in showseq.c at line 624:\nFormatting code not recognised: '{code}'");
            }
        }
    }

    // embMiscMatchPatternDelimC: the text matches (any case, wildcards) one of the patterns of the list
    private static bool ShowseqMatchPatternDelim(string text, string pattern, string delims)
    {
        char[] sep = [.. " \t\n\r", .. delims];
        foreach (string key in pattern.Split(sep, StringSplitOptions.RemoveEmptyEntries))
        {
            if (EmbossWild.MatchCase(text, key))
                return true;
        }

        return false;
    }

    // showseq_FeatureFilter
    private static void ShowseqFeatureFilter(EmbossSeqFeatureTable? table, List<EmbossSeqFeature> newfeatab, string matchsource, string matchtype, int matchsense, bool testscore, float minscore, float maxscore,
        string matchtag, string matchvalue, bool stricttags)
    {
        if (table is null)
            return;
        bool tagsmatch = false;
        foreach (var gf in table.Features)
        {
            var newgf = new EmbossSeqFeature
            {
                Source = gf.Source, Type = gf.Type, Remote = gf.Remote, Label = gf.Label, Protein = gf.Protein, Start = gf.Start, End = gf.End, Start2 = gf.Start2, End2 = gf.End2,
                Score = gf.Score, Strand = gf.Strand, Frame = gf.Frame, Flags = gf.Flags, Group = gf.Group, Exon = gf.Exon,
            };
            if (ShowseqMatchFeature(table, gf, newgf, matchsource, matchtype, matchsense, testscore, minscore, maxscore, matchtag, matchvalue, ref tagsmatch, stricttags))
                newfeatab.Add(newgf);
        }
    }

    // showseq_MatchFeature
    private static bool ShowseqMatchFeature(EmbossSeqFeatureTable table, EmbossSeqFeature gf, EmbossSeqFeature newgf, string source, string type, int sense, bool testscore, float minscore, float maxscore, string tag, string value, ref bool tagsmatch, bool stricttags)
    {
        if (!gf.Flags.HasFlag(EmbossLocationBits.Multiple))
            tagsmatch = ShowseqMatchPatternTags(table, gf, newgf, tag, value, stricttags);
        if (gf.Flags.HasFlag(EmbossLocationBits.RemoteId))
            return false;
        if (!ShowseqMatchPatternDelim(gf.Source, source, ",;|") || (gf.Strand == '+' && sense == -1) || (gf.Strand == '-' && sense == 1) || (testscore && gf.Score < minscore) || (testscore && gf.Score > maxscore) || !tagsmatch)
            return false;
        if (type.Length > 0)
        {
            bool val = false;
            foreach (string key in type.Split([' ', '\t', '\n', '\r', ',', ';', '|'], StringSplitOptions.RemoveEmptyEntries))
            {
                if (EmbossExtractfeatProgram.TypeMatchWild(gf, key))
                {
                    val = true;
                    break;
                }
            }

            if (!val)
                return false;
        }

        return true;
    }

    // showseq_MatchPatternTags
    private static bool ShowseqMatchPatternTags(EmbossSeqFeatureTable table, EmbossSeqFeature gf, EmbossSeqFeature newgf, string tpattern, string vpattern, bool stricttags)
    {
        if (gf.Tags.Count == 0 && tpattern == "*" && vpattern == "*")
            return true;
        bool val = false;
        foreach (var (tagnam, tagval) in gf.Tags)
        {
            bool tval = ShowseqMatchPatternDelim(tagnam, tpattern, ",;|");
            bool vval = tagval.Length == 0 ? vpattern == "*" : tagval == vpattern || ShowseqMatchPatternDelim(tagval, vpattern, ",;|");
            if (tval && vval)
            {
                val = true;
                if (stricttags)
                    table.TagAdd(newgf, tagnam, tagval);
            }

            if (!stricttags)
                table.TagAdd(newgf, tagnam, tagval);
        }

        return val;
    }
}
