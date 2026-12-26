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

/// <summary><c>tfscan</c> of EMBOSS 6.6.0 (<c>emboss/tfscan.c</c>): the binding sites of transcription factors in nucleotide sequences, from a data file made by tfextract (B09 WP112, F444).</summary>
public static partial class EmbossMotifPrograms
{
    /// <summary>
    /// <c>tfscan</c>: every line of the data file (<c>name pattern accession factor...</c>; the files <c>tffungi</c>, <c>tfinsect</c>, <c>tfother</c>, <c>tfplant</c>, <c>tfvertebrate</c> of the class chosen by <c>-menu</c>, or <c>-custom</c>) is a pattern searched
    /// in every sequence with the pattern library (<see cref="EmbossPat.VariablePattern"/>, <c>-mismatch</c> mismatches); the hits of at least <c>-minlength</c> residues are the features of the report (accession and factor are its tags).
    /// </summary>
    internal static EmbossRunResult Tfscan(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("tfscan");
        var all = EmbossProgramBase.Open("tfscan", a, files, ctx, "dna");
        if (all is null)
            return EmbossProgramBase.Died(ctx);
        EmbossReportArgs.Opened? report;
        char cp;
        string dataText = "";
        EmbossProgramFatalException? unreadable = null;                    // a custom file that is a directory: opened by the ACD, the run ends when the program reads it
        int mismatch, minlength;
        try
        {
            // the items in the order of the ACD file
            string menu = a.List("menu", "V", "F:fungi,I:insect,P:plant,V:vertebrate,O:other,C:Custom", 1, 1, ",")[0];
            cp = menu.Length > 0 ? menu[0] : '\0';
            string? custom = a.Raw("custom");
            if (custom is { Length: 0 })
            {
                // acdSetDatafile: an empty value is accepted when the item may be empty (nullok: "@($(menu) != C)"), else "Input file is required"
                if (cp == 'C')
                    throw a.Die("custom", "Error: Input file is required");
                custom = null;
            }

            if (cp == 'C' || custom is not null)
            {
                string name = custom ?? "tfscan.dat";
                string? text = DataFileText(files, name);
                var directory = text is null ? EmbossSeqall.DirectoryRead(files, name) : null;
                if (text is null && directory is null)
                {
                    if (EmbossMatrixf.IsUnheldDataFile(name))
                        throw new NotSupportedException($"tfscan -custom {name}: a file of the data directory of the installation is not held by the port.");
                    throw a.Die("custom", $"Error: Unable to open data file '{name}' for input");
                }

                if (cp == 'C')
                {
                    dataText = text ?? "";
                    unreadable = directory;
                }
            }

            mismatch = a.IntLimited("mismatch", 0, 0, int.MaxValue, ctx);
            minlength = a.IntLimited("minlength", 1, 1, int.MaxValue, ctx);
            report = EmbossReportArgs.Open(a, ctx, "outfile", "tfscan", "seqtable", [new("str", "acc", "Accession"), new("str", "factor", "Factor")], 3, "", a.Raw("outfile"),
                EmbossOutPath.DefaultBaseName(all.Peek().Name, a.Raw("sequence") ?? ""), EmbossRunEnvironment.Current.RunDate ?? DateTime.Now, files);
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        if (report is null)
            return EmbossProgramBase.Died(ctx, "outfile");
        if (unreadable is not null)
            throw unreadable;

        string pname = "";
        if (cp != 'C')
        {
            // the ACD opened (truncated) the report file before the program reads the data file of the class: a report that is that file reads empty
            files = EmbossProgramBase.Truncated(files, report.File);
            pname = cp switch { 'F' => "tffungi", 'I' => "tfinsect", 'O' => "tfother", 'P' => "tfplant", 'V' => "tfvertebrate", _ => "" };
            string? text = DataFileText(files, pname);
            if (text is null)
            {
                var fatal = EmbossProgramBase.Fatal(ctx, "\n   EMBOSS An error in tfscan.c at line 109:\nEither EMBOSS_DATA undefined or TFEXTRACT needs running");
                return fatal with { Files = EmbossProgramBase.OpenedFiles(report.File) };
            }

            dataText = text;
        }

        var lines = EmbossPat.Lines(dataText);
        var crs = dataText.Split('\n').Select(x => x.EndsWith('\r')).ToList();
        var buffer = new TfLineBuffer();
        string pattern = "AA", acc = "", bf = "";
        var tables = new List<EmbossReport>();
        EmbossReportArgs.Live(report, tables);
        try
        {
            while (EmbossSeqretPrograms.TryNext(all, ctx, out var seq))
            {
                int begin = all.GetSeqBegin(seq), end = all.GetSeqEnd(seq);
                string whole = seq.SeqText;
                int textLen = end - begin + 1;
                if (textLen < 0)
                    throw new InvalidOperationException("tfscan copies a range that ends before its start: the length wraps to a huge number and the reference program has no defined result.");
                string substr = EmbossStrOps.Upper(textLen == 0 ? "" : whole.Substring(begin - 1, textLen));
                var l = new EmbossPat.AjList<EmbossRestrictMatch>();
                var atable = new Dictionary<string, string>(StringComparer.Ordinal);
                var btable = new Dictionary<string, string>(StringComparer.Ordinal);
                long sum = 0;
                for (int li = 0; li < lines.Count; li++)
                {
                    string line = buffer.Read(lines[li], li < crs.Count && crs[li]);
                    if (line.Length == 0 || line[0] is '#' or '\n' or '!')
                        continue;
                    // ajFmtScanS(line, "%S%S%S", &pname, &pattern, &acc): the tokens (white space: blank, tab, newline); a missing token leaves its string as it was
                    int pos = 0, scanned = 0;
                    while (scanned < 3)
                    {
                        while (pos < line.Length && line[pos] is ' ' or '\t' or '\n')
                            pos++;
                        if (pos >= line.Length)
                            break;
                        int tokEnd = pos;
                        while (tokEnd < line.Length && line[tokEnd] is not (' ' or '\t' or '\n'))
                            tokEnd++;
                        string token = line[pos..tokEnd];
                        if (scanned == 0)
                            pname = token;
                        else if (scanned == 1)
                            pattern = token;
                        else
                            acc = token;
                        scanned++;
                        pos = tokEnd;
                    }

                    // the rest of the line behind the three strings, found by counting their lengths from the start of the line (the characters behind its end are those the line buffer still holds)
                    int p = pname.Length;
                    p = buffer.SkipBlanks(p);
                    p += pattern.Length;
                    p = buffer.SkipBlanks(p);
                    p += acc.Length;
                    p = buffer.SkipBlanks(p);
                    bf = buffer.StringAt(p);
                    int before = l.Count;
                    uint v = EmbossPat.VariablePattern(pattern, substr, l, (uint)mismatch, (uint)begin, ctx.Warn);
                    for (int i = 0; i < l.Count - before; i++)
                        l.Items[i].SeqName = pname;
                    if (v != 0)
                    {
                        atable[pname] = acc;
                        btable[pname] = bf;
                    }

                    sum = unchecked((int)(sum + v));
                }

                if (sum != 0)
                {
                    var features = new List<EmbossFeature>();
                    for (long i = 0; i < sum; ++i)
                    {
                        var m = l.Pop() ?? throw new InvalidOperationException("tfscan pops more hits than the list holds (the reference program then uses a hit it has already freed): it has no defined result.");
                        if (m.Len >= (uint)minlength)
                        {
                            string accText = atable.TryGetValue(m.SeqName, out string? ac) ? ac : "(null)";
                            string factorText = btable.TryGetValue(m.SeqName, out string? fa) ? fa : "(null)";
                            features.Add(new EmbossFeature("SO:0000235", "tfscan", unchecked((int)m.Start), unchecked((int)(m.Start + m.Len - 1)), 0.0, '+', 0,
                                [new("note", "*acc " + accText), new("note", "*factor " + factorText)]));
                        }
                    }

                    var sequence = new EmbossReportSequence(seq.Name, EmbossFeatureReports.MakeUsa(seq), seq.Acc, seq.Desc, seq.Seq.ToString(), EmbossSeqRange.GetBegin(seq), EmbossSeqRange.GetEnd(seq), seq.Offset, seq.Reversed, true);
                    tables.Add(new EmbossReport(sequence, features, false, "N", TableLength: sequence.Length, Tags: report.Options.Tags));
                }
            }
        }
        catch (EmbossProgramFatalException e)
        {
            var fatal = EmbossProgramBase.Fatal(ctx, e.Message);
            return fatal with { Files = EmbossProgramBase.OpenedFiles(report.File) };
        }

        string textOut = EmbossReportArgs.Write(report, tables, ctx, 0, 0);
        return EmbossReportArgs.Result(ctx, report.File, textOut);
    }

    // the line buffer of the data file (file->Buff): every line is read into its start, the bytes behind it are those of the lines read before (the buffer is never cleared); the memory that was never written holds zeros
    private sealed class TfLineBuffer
    {
        private readonly List<char> _buf = [];

        public string Read(string line, bool pcLine)
        {
            // fgets: the line, the line end and a NUL; the trimming of ajReadlineTrim turns the line end into NULs (the last character of the line that was the carriage return of a PC line too)
            if (line.Length > 2000)
                throw new NotSupportedException("tfscan: a line of more than 2000 characters of the data file is longer than the line buffer of the library.");
            string full = line + (pcLine ? "\0\0\0" : "\0\0");
            for (int i = 0; i < full.Length; i++)
            {
                if (i < _buf.Count)
                    _buf[i] = full[i];
                else
                    _buf.Add(full[i]);
            }

            return line;
        }

        // the buffer holds 2049 bytes (ajFileValueBuffsize) that start as zeros; a position behind it is outside the memory block
        private char At(int idx)
        {
            if (idx >= 2049)
                throw new InvalidOperationException("tfscan reads the line buffer beyond its end (the reference program reads memory outside the block): it has no defined result.");
            return idx < _buf.Count ? _buf[idx] : '\0';
        }

        // while(*p && *p==' ') ++p
        public int SkipBlanks(int p)
        {
            while (At(p) != '\0' && At(p) == ' ')
                p++;
            return p;
        }

        // ajStrAssignC(&bf, p): the characters up to the next NUL
        public string StringAt(int p)
        {
            var sb = new StringBuilder();
            while (At(p) != '\0')
                sb.Append(_buf[p++]);
            return sb.ToString();
        }
    }
}
