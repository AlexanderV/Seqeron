// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.OpenReadingFrames, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S107, S1854, S1066, S3358, S1125, S127, S1905
using System.Globalization;
using System.Text;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.OpenReadingFrames;

using Seqeron.Genomics.Analysis;
using static Seqeron.Genomics.Emboss.SequenceFormats.EmbossSequencePrograms;

/// <summary><c>sixpack</c> of EMBOSS 6.6.0 (<c>emboss/sixpack.c</c>): a nucleotide sequence displayed with the translations of its six frames, the open reading frames written as protein sequences (B09 WP112, F441).</summary>
public static partial class EmbossOrfPrograms
{
    /// <summary>
    /// <c>sixpack</c>: the report <c>-outfile</c> holds the name, the description, the display of the sequence with the translations (<see cref="EmbossShow"/>) and the number of ORFs of every frame;
    /// the ORFs of at least <c>-orfminsize</c> residues (the first one and the last one on request) are the sequences of <c>-outseq</c>.
    /// </summary>
    internal static EmbossRunResult Sixpack(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("sixpack");
        var all = EmbossProgramBase.Open("sixpack", a, files, ctx, "dna", single: true);
        if (all is null)
            return EmbossProgramBase.Died(ctx);
        var seq = all.Peek();
        string baseName = EmbossOutPath.DefaultBaseName(seq.Name, a.Raw("sequence") ?? "");
        string tablename, outfile;
        bool firstorf, lastorf, mstart, reverse, number, nameseq, description, html;
        int orfminsize, width, length, margin, offset;
        EmbossOutseqOptions outOptions = null!;
        IReadOnlyList<EmbossRangeElement> uppercase, highlight;
        outfile = "";
        var opened = new List<string>();                                          // the files the ACD has opened (created empty) when an item dies
        try
        {
            // the items in the order of the ACD file
            tablename = a.List("table", "0", EmbossTrn.TableValues, 1, 1)[0];
            firstorf = a.Bool("firstorf", true);
            lastorf = a.Bool("lastorf", true);
            mstart = a.Bool("mstart", false);
            outfile = ReportOutfile(a, files, baseName, "sixpack");
            if (outfile != "stdout")
                opened.Add(outfile);
            outOptions = OutseqOptions(a, files, baseName);
            if (OutseqFile(outOptions) is { Length: > 0 } and not "stdout" and var seqFile)
                opened.Add(seqFile);
            reverse = a.Bool("reverse", true);
            orfminsize = a.IntLimited("orfminsize", 1, 1, int.MaxValue, ctx);
            uppercase = EmbossProgramBase.Ranges(a, "uppercase", files);
            highlight = EmbossProgramBase.Ranges(a, "highlight", files);
            number = a.Bool("number", true);
            width = a.IntLimited("width", 60, 1, int.MaxValue, ctx);
            length = a.IntLimited("length", 0, 0, int.MaxValue, ctx);
            margin = a.IntLimited("margin", 10, 0, int.MaxValue, ctx);
            nameseq = a.Bool("name", true);
            description = a.Bool("description", true);
            offset = a.Int("offset", 1);
            html = a.Bool("html", false);
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e) with { Files = opened.ToDictionary(f => f, _ => "") };
        }

        var stream = new EmbossSeqoutStream("sixpack", ctx, outOptions, "stopprotein");
        if (stream.OpenFailed)
            return EmbossRunResults.From(stream.DiedOutput()) with { Files = outfile == "stdout" ? new Dictionary<string, string>() : new Dictionary<string, string> { [outfile] = "" } };

        var trn = EmbossTrn.New(int.Parse(tablename, CultureInfo.InvariantCulture));
        int begin = EmbossSeqRange.GetBegin(seq) - 1, end = EmbossSeqRange.GetEnd(seq) - 1;
        var report = new StringBuilder();
        if (nameseq)
            report.Append(html ? "<H2>" + seq.Name + "</H2>\n" : seq.Name + "\n");
        if (description)
        {
            if (html)
                report.Append("<H3>").Append(seq.Desc).Append("</H3>\n");
            else
            {
                // ajStrFmtWrap(width + margin): a sum that is negative as an ajint is a huge unsigned width
                int wrap = unchecked(width + margin);
                report.Append(wrap < 0 ? seq.Desc : EmbossText.FmtWrap(seq.Desc, wrap)).Append('\n');
            }
        }

        var ss = new EmbossShow(seq, begin, end, width, length, margin, html, offset);
        if (html)
            report.Append("<PRE>");
        if (reverse)
            ss.AddBlank();
        ss.AddBlank();
        for (int frame = 1; frame <= 3; frame++)
            ss.AddTran(trn, frame, false, false, null, orfminsize, true, firstorf, lastorf, true);
        ss.AddSeq(number, false, uppercase, highlight);
        if (!number)
            ss.AddTicknum();
        ss.AddTicks();
        int totalframes = 3;
        if (reverse)
        {
            ss.AddComp(number);
            totalframes = 6;
            for (int frame = -3; frame <= -1; frame++)
                ss.AddTran(trn, frame, false, false, null, orfminsize, true, firstorf, lastorf, true);
        }

        report.Append(ss.Print());
        report.Append('\n');
        report.Append("##############################\n");
        report.Append("Minimum size of ORFs : ").Append(orfminsize.ToString(CultureInfo.InvariantCulture)).Append("\n\n");

        var log = new OutLog();
        log.Add(0, report.ToString());
        bool addedAsterisk = false;
        int totalorf = 0;
        string whole = seq.SeqText;
        for (int i = 0; i < totalframes; i++)
        {
            int frame = i < 3 ? i + 1 : 2 - i;
            string pep = trn.SeqOrig(whole, frame, false);
            string pepName = seq.Name + "_" + EmbossTrn.PepFrameNumber(frame).ToString(CultureInfo.InvariantCulture);
            // ajSeqGetSeqC(pep)[pepend]: the character at the end; of an empty translation the byte before the block (the high byte of the size of the chunk: 0)
            char lastChar = pep.Length == 0 ? '\0' : pep[^1];
            string sub = pep;
            if (lastorf && lastChar != '*')
            {
                sub += "*";
                addedAsterisk = true;
            }

            sub = EmbossStrOps.Upper(sub);
            var o = new StringBuilder();
            int count = SixpackFindOrfs(stream, log, o, sub, pepName, orfminsize, addedAsterisk, firstorf, i + 1, seq.Name, mstart);
            totalorf += count;
            log.Add(0, o.ToString());
        }

        log.Add(0, "\nTotal ORFs : " + totalorf.ToString(CultureInfo.InvariantCulture).PadLeft(5) + "\n##############################\n\n");
        var closed = stream.Close();
        log.Add(1, stream.Take());
        return EmbossProgramBase.LogResult(ctx, [outfile, OutseqFile(outOptions)], log, closed);
    }

    // sixpackFindorfs: the ORFs of a translation; the report line of the frame is appended to report
    private static int SixpackFindOrfs(EmbossSeqoutStream stream, OutLog log, StringBuilder report, string p, string name, int minOrf, bool addedAsterisk, bool firstorf, int frame, string origname, bool mstart)
    {
        int to = p.Length, lastStop = 0, orflength = 0, orfnb = 0;
        char At(int k) => k >= 0 && k < p.Length ? p[k] : '\0';
        void Print(int begin, int end, int len)
        {
            // sixpackPrintseq: ajStrAssignSubC(&str, seq, begin, end) and the name of the ORF
            string residues = EmbossProgramBase.SubS(p, begin, end);
            string title = string.Create(CultureInfo.InvariantCulture, $"{name}_ORF{orfnb + 1}  Translation of {origname} in frame {frame}, ORF {orfnb + 1}, threshold {minOrf}, {len}aa");
            var s = EmbossProgramBase.NewSeq(title, "", residues, "P");
            stream.Write(s);
            log.Add(0, report.ToString());
            report.Clear();
            log.Add(1, stream.Take());
            orfnb++;
        }

        for (int i = 0; i < to; ++i)
        {
            if (p[i] != '*')
                continue;
            if (!mstart)
                orflength = i - lastStop;
            else
            {
                orflength = 0;
                for (int j = lastStop; j < i; j++)
                {
                    if (p[j] == 'M')
                    {
                        orflength = i - j;
                        break;
                    }
                }
            }

            if (orflength >= minOrf)
                Print(i - orflength, i - 1, orflength);
            else if (lastStop == 0 && firstorf && At(0) != '*')
            {
                if (mstart)
                    orflength = i - lastStop;
                if (orflength > 0)
                    Print(i - orflength, i - 1, orflength);
            }
            else if (i == to - 1 && addedAsterisk && orflength > 0)
                Print(i - orflength, i - 1, orflength);

            lastStop = ++i;
            while (At(i) == '*')
                lastStop = ++i;
        }

        report.Append(string.Create(CultureInfo.InvariantCulture, $"Total ORFs in frame {frame} : ")).Append(orfnb.ToString(CultureInfo.InvariantCulture).PadLeft(5)).Append('\n');
        return orfnb;
    }
}
