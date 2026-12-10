// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.Repeats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S107, S1854, S1066, S3358, S1125, S127, S1905, S2234, S1481
using System.Text;

namespace Seqeron.Genomics.Emboss.Repeats;

using Seqeron.Genomics.Analysis;

internal static partial class EmbossRepeatCommandPrograms
{
    /// <summary>
    /// <c>wordmatch</c> (<c>emboss/wordmatch.c</c>) from its command line (B09 WP110d, R15-9d, F430): the ACD items in the order of <c>wordmatch.acd</c> (the pattern set, the sequences to scan, <c>-wordsize</c>, <c>-dumpalign</c>, the alignment output
    /// <c>-outfile</c> with every <c>-a*</c> qualifier, <c>-logfile</c>, <c>-dumpfeat</c>, the feature outputs <c>-aoutfeat</c> and <c>-boutfeat</c>), then the program itself (<see cref="EmbossWordmatchPrograms.Run(EmbossWordmatchRequest, IReadOnlyList{EmbossSequenceQualifiers}, EmbossReportQualifiers)"/>).
    /// The log and the alignments go to the streams and files the command line names, in the order the program writes them (they can be one stream: <c>-logfile stdout -outfile stdout</c>).
    /// </summary>
    /// <exception cref="InvalidOperationException">An input is not a FASTA file of the work directory (this runner reads FASTA files; the library function reads the text).</exception>
    internal static EmbossRunResult Wordmatch(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("wordmatch");
        ctx.InputType ??= "any";
        string usa1 = a.Raw("asequence") ?? "", usa2 = a.Raw("bsequence") ?? "";
        var set = EmbossSeqset.Read("wordmatch", usa1, files, a.Sequence("asequence"), ctx, "any");
        if (set is null)
            return EmbossProgramBase.Died(ctx, "asequence");
        var all = EmbossProgramBase.Open("wordmatch", a, files, ctx, set.IsNuc ? "nucleotide" : "stopprotein", "bsequence");
        if (all is null)
            return EmbossProgramBase.Died(ctx, "bsequence");
        DateTime date = EmbossRunEnvironment.Current.RunDate ?? DateTime.Now;
        int wordsize;
        bool dumpAlign, dumpFeat;
        EmbossAlignArgs.Opened? align;
        string logfile;
        EmbossFeatout? out1, out2;
        try
        {
            wordsize = a.IntClamped("wordsize", 4, 2, int.MaxValue, ctx);
            dumpAlign = a.Bool("dumpalign", true);
            string baseName = EmbossOutPath.DefaultBaseName("", usa1);                         // the alignment is named after the SET (a set has no name of its own: the file)
            var admission = new EmbossAlignArgs.AlignAdmission { MinSequences = 2, MaxSequences = 0 };
            align = EmbossAlignArgs.Open(a, ctx, "outfile", "wordmatch", "match", baseName, date, files, null, null, null, admission);
            if (align is null)
                return EmbossProgramBase.Died(ctx, "outfile");
            logfile = EmbossOutPath.OpenOutfile(a, "logfile", "wordmatch.log", files);
            dumpFeat = a.Bool("dumpfeat", true);
            // the feature outputs are named after the first sequence of the set and of the stream; they are opened (and created) whether or not the matches are dumped
            out1 = EmbossFeatout.Open(a, ctx, "aoutfeat", "wordmatch", EmbossOutPath.DefaultBaseName(set.Seqs[0].Name, usa1), files, date);
            if (out1 is null)
                return EmbossProgramBase.Died(ctx, "aoutfeat");
            out2 = EmbossFeatout.Open(a, ctx, "boutfeat", "wordmatch", EmbossOutPath.DefaultBaseName(all.Peek().Name, usa2), files, date);
            if (out2 is null)
                return EmbossProgramBase.Died(ctx, "boutfeat");
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        // the USA of every sequence (shown by -ausashow; the stream is read here, the library function parses the text)
        var setUsas = set.Seqs.Select(UsaAfterTrim).ToList();
        var streamUsas = new List<string>();
        while (EmbossSeqretPrograms.TryNext(all, ctx, out var member))
            streamUsas.Add(EmbossSequencePrograms.UsaOf(member));
        var inputs = new[] { a.Sequence("asequence"), a.Sequence("bsequence") };
        var report = new EmbossReportQualifiers
        {
            FeatureOutputs = [new EmbossFeatureOutQualifiers(a.RawAssoc("aoutfeat", "offormat") ?? "", a.RawAssoc("aoutfeat", "ofopenfile") ?? ""), new EmbossFeatureOutQualifiers(a.RawAssoc("boutfeat", "offormat") ?? "", a.RawAssoc("boutfeat", "ofopenfile") ?? "")],
        };
        var request = new EmbossWordmatchRequest(Fasta(files, usa1, "wordmatch"), Fasta(files, usa2, "wordmatch"), wordsize, dumpAlign, dumpFeat, a.CommandLineEntries, date, usa1, usa2, align.File, EmbossAlignmentWriter.FormatName(align.Format), default, null,
            out1.Ufo, out2.Ufo, align.Options, setUsas, streamUsas);
        EmbossWordmatchOutput result;
        try
        {
            result = EmbossWordmatchPrograms.Run(request, inputs, report);
        }
        catch (ArgumentException e)
        {
            return EmbossProgramBase.Fatal(ctx, e.Message);
        }

        if (result.Result is { PatternCount: 0 })
            throw new InvalidOperationException("wordmatch: the set has no word of the word size (every pattern sequence is shorter or made of N / X): the program then frees the sequence pointer 'queryseq' it never set (an uninitialised value: the run has no defined result).");
        ctx.Messages.AddRange(result.Messages);
        var outFiles = new Dictionary<string, string>();
        var stdout = new StringBuilder();
        void Put(string file, string text)
        {
            if (file == "stdout")
                stdout.Append(text);
            else
                outFiles[file] = outFiles.GetValueOrDefault(file, "") + text;
        }

        foreach (string file in new[] { align.File, logfile })
            if (file != "stdout")
                outFiles.TryAdd(file, "");                                                       // an output that was opened exists even when nothing was written to it
        foreach (var (isLog, text) in result.Segments)
            Put(isLog ? logfile : align.File, text);
        Put(out1.File, dumpFeat ? result.FeatureFile1 : "");
        Put(out2.File, dumpFeat ? result.FeatureFile2 : "");
        return new EmbossRunResult(stdout.ToString(), EmbossRunResult.Join(ctx.Messages), 0, outFiles);
    }

    // the USA of a member of the set after ajSeqsetTrim (ajSeqTrim cuts the range -sbegin / -send out of the sequence and clears Begin and End, so that the USA has no range; an end before the begin leaves the sequence as it is)
    private static string UsaAfterTrim(EmbossSeq m)
    {
        int begin = m.Begin, end = m.End;
        if (begin == 0 && end == 0)
            return EmbossSequencePrograms.UsaOf(m);
        int len = m.SeqText.Length;
        int jbegin = begin > 0 ? begin - 1 : begin, jend = end > 0 ? end - 1 : end;
        int b = 1 + EmbossInputSequence.PositionStart(len, 0, jbegin);
        int e = 1 + EmbossInputSequence.PositionStart(len, b - 1, jend);
        if (end != 0 && e < b)
            return EmbossSequencePrograms.UsaOf(m);
        m.Begin = 0;
        m.End = 0;
        try
        {
            return EmbossSequencePrograms.UsaOf(m);
        }
        finally
        {
            m.Begin = begin;
            m.End = end;
        }
    }

    // the FASTA text of an input the command line names (a file of the work directory)
    private static string Fasta(IReadOnlyDictionary<string, string> files, string usa, string program)
    {
        if (files.TryGetValue(usa, out string? text) && text.TrimStart().StartsWith('>'))
            return text;
        throw new InvalidOperationException($"{program}: the input '{usa}' is not a FASTA file of the work directory; the command-line runner reads FASTA files (the library function takes the text).");
    }
}
