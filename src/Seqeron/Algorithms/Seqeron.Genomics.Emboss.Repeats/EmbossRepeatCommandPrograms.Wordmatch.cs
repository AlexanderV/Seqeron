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
    /// <remarks>The inputs are read by the multi-format reader (every input format of the program: the sequences, the set's range cut as <c>ajSeqsetTrim</c> does), not as FASTA text (B09 WP110e, R15-9e, F435).</remarks>
    internal static EmbossRunResult Wordmatch(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("wordmatch");
        ctx.InputType ??= "any";
        string usa1 = a.Raw("asequence") ?? "", usa2 = a.Raw("bsequence") ?? "";
        var set = EmbossSeqset.Read("wordmatch", usa1, files, a.Sequence("asequence"), ctx, "any");
        if (set is null)
            return EmbossProgramBase.Died(ctx, "asequence");
        // ACD type of -bsequence: "@($(acdprotein) ? stopprotein : nucleotide)" with acdprotein = $(asequence.protein) = ajSeqsetIsProt: the type of the set (that of its first member) is P, else not nucleic and protein
        // residues; a set whose reader says P (Stockholm) is protein although its residues are nucleic
        bool acdProtein = set.IsProt;
        var all = EmbossProgramBase.Open("wordmatch", a, files, ctx, acdProtein ? "stopprotein" : "nucleotide", "bsequence");
        if (all is null)
            return EmbossProgramBase.Died(ctx, "bsequence");
        DateTime date = EmbossRunEnvironment.Current.RunDate ?? DateTime.Now;
        int wordsize;
        bool dumpAlign, dumpFeat;
        EmbossAlignArgs.Opened? align = null;
        string logfile = "stdout";
        EmbossFeatout? out1 = null, out2;
        // an output that an earlier item opened exists although a later item stops the program (the log file, the alignment file, the first feature file)
        Dictionary<string, string> OpenedFiles()
        {
            var opened = new Dictionary<string, string>();
            foreach (string file in new[] { align?.File ?? "stdout", logfile, out1?.File ?? "stdout" })
                if (file != "stdout")
                    opened[file] = "";
            return opened;
        }

        EmbossRunResult DiedAfterOpening(string item) => EmbossProgramBase.Died(ctx, item) with { Files = OpenedFiles() };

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
            // the feature outputs are named by their ACD default -ofname "$(asequence.name)" / "$(bsequence.name)" (acdOutFilename: ajStrFmtWord of the NAME OF THE FIRST SEQUENCE as the reader gave it: no ajFilenameTrimAll, no lower case,
            // so "b.dat" gives b.dat.gff and "1ABC_A1" gives 1ABC_A1.gff); an empty name falls back to the name saved by the first input (acdInFileSave of -asequence). They are opened (and created) whether or not the matches are dumped
            string saved = EmbossOutPath.DefaultBaseName("", usa1);
            out1 = EmbossFeatout.Open(a, ctx, "aoutfeat", "wordmatch", EmbossOutPath.FmtWord(set.Seqs[0].Name) is { Length: > 0 } n1 ? n1 : saved, files, date, defaultFormat: "gff");
            if (out1 is null)
                return DiedAfterOpening("aoutfeat");
            out2 = EmbossFeatout.Open(a, ctx, "boutfeat", "wordmatch", EmbossOutPath.FmtWord(all.Peek().Name) is { Length: > 0 } n2 ? n2 : saved, files, date, defaultFormat: "gff");
            if (out2 is null)
                return DiedAfterOpening("boutfeat");
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e) with { Files = OpenedFiles() };
        }

        // the USA of every sequence (shown by -ausashow; the stream is read while the program runs)
        var setUsas = set.Seqs.Select(UsaAfterTrim).ToList();
        var streamUsas = new List<string>();
        // the program reads the stream member by member between the searches (ajSeqallNext): what the reader says while it reads a member after the first (the first is read by the ACD item) comes before the output of the
        // search of that member, so the messages of each read are kept with the member (and those of the last read, which finds no more, after the last search). The reads are lazy: the alignments of a member are written before
        // the next one is read, and the readers and the writers of the set formats number the sequences without a name from one count (ajSeqSetNameMulti: B09 WP111, F438)
        IReadOnlyList<string> trailingMessages = [];
        int mark = ctx.Messages.Count;
        List<string> TakeMessages()
        {
            var taken = ctx.Messages.GetRange(mark, ctx.Messages.Count - mark);
            ctx.Messages.RemoveRange(mark, ctx.Messages.Count - mark);
            return taken;
        }

        IEnumerable<EmbossWordmatchPrograms.WordmatchSequence> Stream()
        {
            int read = 0;
            while (EmbossSeqretPrograms.TryNext(all, ctx, out var member))
            {
                streamUsas.Add(EmbossSequencePrograms.UsaOf(member));
                IReadOnlyList<string> said;
                if (read++ == 0)
                {
                    mark = ctx.Messages.Count;                               // the first member: read by the ACD item, its messages stay where they are
                    said = [];
                }
                else
                    said = TakeMessages();
                yield return Member(member) with { ReadMessages = said };
            }

            trailingMessages = TakeMessages();
        }

        // ajSeqsetTrim: every member of the set is cut to its range (-sbegin / -send of the set); the stream is scanned whole (its range is not used)
        foreach (var m in set.Seqs)
            EmbossSeqRange.Trim(m);
        var report = new EmbossReportQualifiers
        {
            FeatureOutputs = [new EmbossFeatureOutQualifiers(a.RawAssoc("aoutfeat", "offormat") ?? "gff", a.RawAssoc("aoutfeat", "ofopenfile") ?? ""), new EmbossFeatureOutQualifiers(a.RawAssoc("boutfeat", "offormat") ?? "gff", a.RawAssoc("boutfeat", "ofopenfile") ?? "")],
        };
        var request = new EmbossWordmatchRequest("", "", wordsize, dumpAlign, dumpFeat, a.CommandLineEntries, date, usa1, usa2, align.File, EmbossAlignmentWriter.FormatName(align.Format), default, null,
            out1.Ufo, out2.Ufo, align.Options, setUsas, streamUsas);
        EmbossWordmatchOutput result;
        try
        {
            result = EmbossWordmatchPrograms.Run(request, [.. set.Seqs.Select(Member)], Stream(), Member(set.Seqs[0]).Nucleotide, report, () => trailingMessages);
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
        for (int k = 0; k <= result.Segments.Count; k++)
        {
            // a feature output that is the standard output is one stream with the alignments and the log: its tables stand where they were written
            foreach (var (_, second, text) in result.FeatureParts.Where(part => dumpFeat && part.Position == k))
            {
                if ((second ? out2.File : out1.File) == "stdout")
                    stdout.Append(text);
            }

            if (k < result.Segments.Count)
                Put(result.Segments[k].IsLog ? logfile : align.File, result.Segments[k].Text);
        }

        string features1 = dumpFeat && out1.File != "stdout" ? result.FeatureFile1 : "", features2 = dumpFeat && out2.File != "stdout" ? result.FeatureFile2 : "";
        if (out1.File == out2.File && out1.File != "stdout")
        {
            // both feature outputs are the SAME file (both default names are empty or equal, e.g. an unnamed pattern and an unnamed query): the program opens it twice with its own file offset each (ajFileNewOutNamePathS "w"); aoutfeat is
            // closed (flushed) first, boutfeat second, so the bytes of the stream's features cover the first bytes of the set's features and only the longer tail of the set's text stays
            Put(out1.File, features2 + (features1.Length > features2.Length ? features1[features2.Length..] : ""));
        }
        else
        {
            Put(out1.File, features1);
            Put(out2.File, features2);
        }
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

    // a sequence as wordmatch holds it: the residues, the type that decides the unknown symbol of its words (ajSeqIsNuc), the reversal of -sreverse
    private static EmbossWordmatchPrograms.WordmatchSequence Member(EmbossSeq m)
        => new(m.Name, m.SeqText, m.Desc, m.Reversed, EmbossSeqType.IsNuc(m.Type, m.SeqText), m.Acc, m.Sv);
}
