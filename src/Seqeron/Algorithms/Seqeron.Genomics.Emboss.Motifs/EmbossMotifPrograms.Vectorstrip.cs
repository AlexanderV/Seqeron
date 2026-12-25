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
using static Seqeron.Genomics.Emboss.SequenceFormats.EmbossSequencePrograms;

/// <summary><c>vectorstrip</c> of EMBOSS 6.6.0 (<c>emboss/vectorstrip.c</c>): the cloning vector sequences removed from the ends of nucleotide sequences (B09 WP112, F443).</summary>
public static partial class EmbossMotifPrograms
{
    private sealed class VectorEntry(string name, string five, string three)
    {
        public readonly string Name = name, Five = five, Three = three;
    }

    /// <summary>
    /// <c>vectorstrip</c>: every sequence is searched for the 5' and the 3' sequence of every vector (the lines <c>name five three</c> of the vectors file, or the one vector of <c>-alinker</c> and <c>-blinker</c>) with the patterns of the pattern library
    /// (the mismatches allowed are <c>-mismatch</c> percent of the length of the vector sequence; <c>-besthits</c>: the smallest number of mismatches that gives a hit); the report goes to <c>-outfile</c>, the sequence between the matches to <c>-outseq</c>.
    /// </summary>
    internal static EmbossRunResult Vectorstrip(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("vectorstrip");
        var all = EmbossProgramBase.Open("vectorstrip", a, files, ctx, "dna");
        if (all is null)
            return EmbossProgramBase.Died(ctx);
        string baseName = EmbossOutPath.DefaultBaseName(all.Peek().Name, a.Raw("sequence") ?? "");
        bool readfile, besthits, allsequences;
        string? vectorText = null, vectorDirectory = null;
        int threshold;
        string fiveprime, threeprime, outfile = "";
        EmbossOutseqOptions outOptions = null!;
        var opened = new List<string>();                                          // the files the ACD has opened (created empty) when an item dies
        try
        {
            // the items in the order of the ACD file
            readfile = a.Bool("readfile", true);
            if (!string.IsNullOrEmpty(a.Raw("vectorsfile")))
            {
                if (EmbossProgramBase.OpenInfile(ctx, a, files, "vectorstrip", "vectorsfile", out string text, out vectorDirectory) is { } died)
                    return died;
                vectorText = vectorDirectory is null ? text : null;
            }

            threshold = a.Int("mismatch", 10);
            besthits = a.Bool("besthits", true);
            fiveprime = a.String("alinker", "");
            threeprime = a.String("blinker", "");
            allsequences = a.Bool("allsequences", false);
            outfile = EmbossProgramBase.ReportOutfile(a, files, baseName, "vectorstrip");
            opened.Add(outfile);
            outOptions = EmbossProgramBase.OutseqOptions(a, files, baseName);
            opened.Add(EmbossProgramBase.OutseqFile(outOptions));
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e) with { Files = EmbossProgramBase.OpenedFiles([.. opened]) };
        }

        var stream = new EmbossSeqoutStream("vectorstrip", ctx, outOptions, null);
        if (stream.OpenFailed)
            return EmbossRunResults.From(stream.DiedOutput()) with { Files = EmbossProgramBase.OpenedFiles(outfile) };

        string seqOut = EmbossProgramBase.OutseqFile(outOptions);
        var openedFiles = EmbossProgramBase.OpenedFiles([.. opened]);
        var vectors = new List<VectorEntry>();
        if (readfile)
        {
            if (vectorDirectory is not null)
                return EmbossProgramBase.Fatal(ctx, EmbossProgramFatalException.UnreadableDirectory(vectorDirectory).Message) with { Files = openedFiles };
            if (vectorText is null)
                return EmbossProgramBase.Fatal(ctx, "\n   EMBOSS An error in vectorstrip.c at line 179:\nvectors file not found") with { Files = openedFiles };
            ReadVectorData(vectorText, vectors);
        }
        else
        {
            vectors.Add(new VectorEntry("no_name", fiveprime, threeprime));
        }

        if (vectors.Count == 0)
        {
            ctx.Error("No suitable vectors found - exiting");
            return EmbossRunResults.From(new EmbossSeqretOutput("", "", 0, [.. ctx.Messages]) { Died = true }) with { Files = openedFiles };
        }

        var log = new OutLog(ctx)
        {
            // every combination of a 5-prime and a 3-prime match is one more sequence (mismatch 100 or more with -nobesthits): the file grows without a bound
            // (the original ends by SIGXFSZ at the 8 MiB file size limit of the oracle runs, or fills the disk) and has no defined result
            Check = (target, size) =>
            {
                if (size > OutputLimit && EmbossProgramBase.FileKey(target == 1 ? seqOut : outfile) is not null)
                    throw new InvalidOperationException("vectorstrip writes an output file of more than 8 MiB (every 5-prime match combined with every 3-prime match): the reference program has no defined result (it is killed by the file size limit).");
            },
        };
        a.OutputWritten(outfile, () => log.Written(0));
        while (EmbossSeqretPrograms.TryNext(all, ctx, out var seq))
        {
            foreach (var vector in vectors)
                VectorstripScan(vector, stream, log, ctx, seq, threshold, besthits, allsequences);
        }

        var closed = stream.Close();
        log.Add(1, stream.Take());
        return EmbossProgramBase.LogResult(ctx, [outfile, seqOut], log, closed, closeOrder: [1, 0]);                     // the program closes the sequence output before the report
    }

    private const long OutputLimit = 8L << 20;

    // vectorstrip_read_vector_data: the lines name five three (separated by blanks and tabs); the lines of comment (#) and those that end in ".." are skipped; the sequences are upper case; a vector needs one of them
    private static void ReadVectorData(string text, List<VectorEntry> vectors)
    {
        foreach (string rdline in EmbossPat.Lines(text))
        {
            if (rdline.Length > 0 && rdline[0] == '#')
                continue;
            if (rdline.EndsWith("..", StringComparison.Ordinal))
                continue;
            // ajStrTokenNextParse: a token ends at the next delimiter, the run of delimiters after it is skipped (a leading delimiter gives an empty first token)
            string[] tokens = ["", "", ""];
            int pos = 0;
            for (int t = 0; t < 3 && pos < rdline.Length; t++)
            {
                int end = pos;
                while (end < rdline.Length && rdline[end] is not (' ' or '\t'))
                    end++;
                tokens[t] = rdline[pos..end];
                pos = end;
                while (pos < rdline.Length && rdline[pos] is ' ' or '\t')
                    pos++;
            }

            string five = EmbossStrOps.Upper(tokens[1]), three = EmbossStrOps.Upper(tokens[2]);
            if (five.Length > 0 || three.Length > 0)
                vectors.Add(new VectorEntry(tokens[0], five, three));
        }
    }

    // vectorstrip_scan_sequence
    private static void VectorstripScan(VectorEntry vector, EmbossSeqoutStream stream, OutLog log, EmbossFeatureReadContext ctx, EmbossSeq sequence, int misPer, bool besthits, bool allsequences)
    {
        string seqname = sequence.Name;
        int begin = EmbossSeqRange.GetBegin(sequence), end = EmbossSeqRange.GetEnd(sequence);
        string whole = sequence.SeqText;
        // ajStrAssignSubC(&text, ptr, begin-1, end-1): no clipping (a range that ends before its start has a huge length: the reference program writes beyond the string)
        int textLen = end - begin + 1;
        if (textLen < 0)
            throw new InvalidOperationException("vectorstrip copies a range that ends before its start: the length wraps to a huge number and the reference program has no defined result.");
        string text = textLen == 0 ? "" : whole.Substring(begin - 1, textLen);
        text = EmbossStrOps.Upper(text);
        var fivelist = new EmbossPat.AjList<EmbossRestrictMatch>();
        var threelist = new EmbossPat.AjList<EmbossRestrictMatch>();
        if (vector.Five.Length > 0)
            VectorstripProcessPattern(ctx, vector.Five, fivelist, text, misPer, begin, besthits);
        if (vector.Three.Length > 0)
            VectorstripProcessPattern(ctx, vector.Three, threelist, text, misPer, begin, besthits);
        var o = new StringBuilder();
        if (fivelist.Count == 0 && threelist.Count == 0)
        {
            o.Append("\nSequence: ").Append(seqname).Append(" \t Vector: ").Append(vector.Name).Append("\tNo match\n");
            log.Add(0, o.ToString());
            if (allsequences)
            {
                stream.Write(sequence);
                log.Add(1, stream.Take());
            }

            return;
        }

        o.Append("\n\nSequence: ").Append(seqname).Append(" \t Vector: ").Append(vector.Name).Append('\n');
        o.Append("5' sequence matches:\n");
        VectorstripPrintHits(fivelist, o);
        o.Append("3' sequence matches:\n");
        VectorstripPrintHits(threelist, o);
        o.Append("Sequences output to file:\n");
        log.Add(0, o.ToString());
        VectorstripProcessHits(fivelist, threelist, sequence, stream, log, ctx);
    }

    // vectorstrip_process_pattern: the hits of the pattern; with besthits the number of mismatches is raised from 0 until there is a hit
    private static void VectorstripProcessPattern(EmbossFeatureReadContext ctx, string pattern, EmbossPat.AjList<EmbossRestrictMatch> hitlist, string seqstr, int threshold, int begin, bool besthits)
    {
        int mm = 0;
        int maxMm;
        if (threshold != 0)
            maxMm = unchecked((int)((long)pattern.Length * threshold)) / 100;                // (ajint)(len * threshold) / 100: the product is a size_t
        else
            maxMm = 0;
        uint hits = 0;
        if (!besthits)
        {
            hits = VectorstripCcsPattern(ctx, pattern, hitlist, seqstr, begin, maxMm);
        }
        else
        {
            while (hits == 0 && mm <= maxMm)
            {
                hits = VectorstripCcsPattern(ctx, pattern, hitlist, seqstr, begin, mm);
                mm++;
            }
        }
    }

    // vectorstrip_ccs_pattern: embPatGetType, embPatCompile and embPatFuzzSearch of the pattern; a pattern the library refuses is a warning (the hits of the call are 0 then: the variable keeps its value)
    private static uint VectorstripCcsPattern(EmbossFeatureReadContext ctx, string pattern, EmbossPat.AjList<EmbossRestrictMatch> hitlist, string seqstr, int begin, int mm)
    {
        int type = EmbossPat.GetType(pattern, out string patstr, out uint m, out bool amino, out bool carboxyl, ctx.Warn, unchecked((uint)mm));
        if (type == 0)
        {
            ctx.Warn("Illegal pattern: " + patstr);
            return 0;
        }

        return EmbossPat.FuzzSearch(type, patstr, seqstr, hitlist, amino, carboxyl, ref m, unchecked((uint)begin), unchecked((uint)mm));
    }

    // vectorstrip_print_hits: the matches in the order they were found
    private static void VectorstripPrintHits(EmbossPat.AjList<EmbossRestrictMatch> hitlist, StringBuilder o)
    {
        hitlist.Reverse();
        foreach (var m in hitlist.Items)
            o.Append("\tFrom ").Append(unchecked((int)m.Start).ToString(CultureInfo.InvariantCulture)).Append(" to ").Append(unchecked((int)m.End).ToString(CultureInfo.InvariantCulture))
                .Append(" with ").Append(m.Mm.ToString(CultureInfo.InvariantCulture)).Append(" mismatches\n");
    }

    // vectorstrip_process_hits: the parts of the sequence between the 5' matches and the 3' matches
    private static void VectorstripProcessHits(EmbossPat.AjList<EmbossRestrictMatch> fivelist, EmbossPat.AjList<EmbossRestrictMatch> threelist, EmbossSeq sequence, EmbossSeqoutStream stream, OutLog log, EmbossFeatureReadContext ctx)
    {
        var five = new List<int>();
        var three = new List<int>();
        EmbossRestrictMatch? m = null;
        foreach (var f in fivelist.Items)
        {
            m = f;
            five.Add(unchecked((int)(f.Len + f.Start)));
        }

        foreach (var t in threelist.Items)
        {
            m = t;
            three.Add(unchecked((int)t.Start) - 1);
        }

        int type = 0;
        if (fivelist.Count == 1 && threelist.Count == 1 && three[0] + unchecked((int)m!.Len) + 1 == five[0])
            type = 1;
        else if (five.Count > 0 && three.Count > 0)
            type = 2;
        else if (five.Count > 0)
            type = 3;
        else if (three.Count > 0)
            type = 4;
        switch (type)
        {
            case 1:
                ctx.Warn("5' and 3' sequence matches are identical; inconclusive");
                break;
            case 2:
                for (int i = 0; i < five.Count; i++)
                {
                    bool hit = false;
                    for (int j = 0; j < three.Count; j++)
                    {
                        if (five[i] <= three[j])
                        {
                            hit = true;
                            VectorstripOutput(sequence, five[i], three[j], stream, log);
                        }
                    }

                    if (!hit)
                        VectorstripOutput(sequence, five[i], EmbossSeqRange.GetEnd(sequence), stream, log);
                }

                for (int i = 0; i < three.Count; i++)
                {
                    bool hit = false;
                    for (int j = 0; j < five.Count; j++)
                        if (three[i] >= five[j])
                            hit = true;
                    if (!hit)
                        VectorstripOutput(sequence, EmbossSeqRange.GetBegin(sequence), three[i], stream, log);
                }

                break;
            case 3:
                for (int i = 0; i < five.Count; i++)
                    VectorstripOutput(sequence, five[i], EmbossSeqRange.GetEnd(sequence), stream, log);
                break;
            case 4:
                for (int j = 0; j < three.Count; j++)
                    VectorstripOutput(sequence, EmbossSeqRange.GetBegin(sequence), three[j], stream, log);
                break;
            default:
                break;
        }

    }

    // vectorstrip_print_sequence (the report) then vectorstrip_write_sequence (the sequence): the order of the calls of vectorstrip_process_hits
    private static void VectorstripOutput(EmbossSeq sequence, int start, int end, EmbossSeqoutStream stream, OutLog log)
    {
        VectorstripPrintSequence(sequence, start, end, log);
        VectorstripWriteSequence(sequence, start, end, stream, log);
    }

    private static EmbossSeq VectorstripPiece(EmbossSeq sequence, int start, int end)
    {
        var seqcp = sequence.Copy();
        EmbossSeqRange.SetRange(seqcp, start, end);
        seqcp.Name = sequence.Name + "_from_" + start.ToString(CultureInfo.InvariantCulture) + "_to_" + end.ToString(CultureInfo.InvariantCulture);
        return seqcp;
    }

    private static void VectorstripPrintSequence(EmbossSeq sequence, int start, int end, OutLog log)
    {
        if (start > end)
            return;
        var seqcp = VectorstripPiece(sequence, start, end);
        var o = new StringBuilder();
        o.Append("\tfrom ").Append(start.ToString(CultureInfo.InvariantCulture)).Append(" to ").Append(end.ToString(CultureInfo.InvariantCulture)).Append('\n');
        string seqstr = seqcp.SeqText;
        VectorstripReportSeq(EmbossProgramBase.SubS(seqstr, start - 1, end - 1), o);
        if (start != 1)
        {
            o.Append("\tsequence trimmed from 5' end:\n");
            VectorstripReportSeq(EmbossProgramBase.SubS(seqstr, 0, start - 2), o);
        }

        if (end != seqstr.Length)
        {
            o.Append("\tsequence trimmed from 3' end:\n");
            VectorstripReportSeq(EmbossProgramBase.SubS(seqstr, end, seqstr.Length), o);
        }

        o.Append('\n');
        log.Add(0, o.ToString());
    }

    private static void VectorstripWriteSequence(EmbossSeq sequence, int start, int end, EmbossSeqoutStream stream, OutLog log)
    {
        if (start > end)
            return;
        stream.Write(VectorstripPiece(sequence, start, end));
        log.Add(1, stream.Take());
    }

    // vectorstrip_reportseq: lines of 50 residues
    private static void VectorstripReportSeq(string seqstr, StringBuilder o)
    {
        for (int x = 0; x < seqstr.Length; x += 50)
            o.Append("\t\t").Append(EmbossProgramBase.SubS(seqstr, x, x + 49)).Append('\n');
    }
}
