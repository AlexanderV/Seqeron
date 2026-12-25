// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Analysis;

/// <summary>What the sequence programs of this port share (B09 WP61, F280): opening the sequence input and the dying of the ACD.</summary>
public static class EmbossProgramBase
{
    /// <summary>The run state of a program.</summary>
    /// <summary>
    /// The messages of a library call that took the command line as text and read the input again, with the warnings of the items of the command line that it could not see (a range warning of a value, an ACD expression
    /// that is no function) where the library prints them: the run in progress decides (B09 WP112r).
    /// </summary>
    public static IReadOnlyList<string> ComposeMessages(IReadOnlyList<string> requestMessages) => EmbossAcdArgs.CurrentRun?.Compose(requestMessages) ?? requestMessages;

    public static EmbossFeatureReadContext Context(string program)
    {
        var context = new EmbossFeatureReadContext { Program = program };
        EmbossAcdArgs.CurrentRun?.Attach(context);                               // the warnings of the ACD expressions of the items read from here on are messages of the run
        return context;
    }

    /// <summary><c>acdSetSeqall</c> / <c>acdSetSeq</c> of the input parameter <paramref name="parameter"/> (the first sequence is read here, as the ACD does when it processes the item); null: the program dies.</summary>
    public static EmbossSeqall? Open(string program, EmbossAcdArgs a, IReadOnlyDictionary<string, string> files, EmbossFeatureReadContext context, string type, string parameter = "sequence", bool single = false, bool features = false, bool storeText = false)
    {
        a.Attach(context);
        context.InputType ??= type.ToLowerInvariant();                         // acdInTypeSeqSave: the first input wins
        int messagesBefore = context.Messages.Count, warningsBefore = a.ItemWarnings.Count;
        context.ObjectFormat = a.ObjectFormat(parameter);
        var all = EmbossSeqall.Open(program, a.Raw(parameter) ?? "", files, a.Sequence(parameter), features, context, type, single, null, storeText);
        a.SetObjectFormat(parameter, context.ObjectFormat);
        a.NoteOpening(parameter, [.. context.Messages.Skip(messagesBefore)], a.ItemWarnings.Count - warningsBefore);
        if (all is not null)
        {
            EmbossSeq? firstSequence = null;
            try
            {
                firstSequence = all.Peek();
            }
            catch (InvalidOperationException)
            {
                // the input holds no sequence
            }

            a.RecordSequence(parameter, firstSequence, single);               // the calculated attributes of the item ($(sequence.length) ...)
        }

        if (all is not null && !a.InputNameFixed)
        {
            try
            {
                a.SaveInput(all.Peek().Name, a.Raw(parameter) ?? "");        // acdInFileSave: the name of the first input names the output files (the first one wins)
            }
            catch (InvalidOperationException)
            {
                // the input holds no sequence: no name is saved
            }
        }

        return all;
    }

    /// <summary>
    /// <c>acdSetInfile</c> of the item <paramref name="item"/> (a text input file): an empty name is refused ("Input file is required"), a name that is no file of the work directory cannot be opened; a name that is a directory opens, and reading it stops
    /// the program (<paramref name="directory"/>: the name <c>ajfileio.c</c> reports for it).
    /// </summary>
    /// <returns>The result of the program that dies on the item; null when the file is open.</returns>
    public static EmbossRunResult? OpenInfile(EmbossFeatureReadContext context, EmbossAcdArgs a, IReadOnlyDictionary<string, string> files, string program, string item, out string text, out string? directory)
    {
        text = "";
        directory = null;
        string name = a.Raw(item) ?? "";
        if (name.Length == 0)
        {
            context.Error("Input file is required");
            return Died(context, a.Die(item));
        }

        if (name == "stdin")
        {
            text = EmbossRunEnvironment.Current.Stdin ?? "";
            return null;
        }

        // ajFileNewInNamePathS: "./name" is the file "name"; a name with a wildcard is the first file it matches (a directory among them opens: the program fails when it reads it)
        if (EmbossSeqall.IsWildName(name) && EmbossSeqall.Matching(files, name) is [var first, ..] && EmbossOutPath.IsDirectory(EmbossReportArgs.ExistingDirectories(files), first))
        {
            directory = first;
            return null;
        }

        if ((EmbossSeqall.IsWildName(name) ? EmbossSeqall.NamedFileText(files, name) : files.GetValueOrDefault(name) ?? files.GetValueOrDefault(EmbossOutPath.Listed(name))) is { } t)
        {
            text = t;
            return null;
        }

        if (EmbossOutPath.IsDirectory(EmbossReportArgs.ExistingDirectories(files), name))
        {
            directory = name.Contains('/', StringComparison.Ordinal) ? name : "./" + name;
            return null;
        }

        context.Error($"Unable to open file '{name}' for input");
        return Died(context, a.Die(item));
    }

    /// <summary>The program dies on the input <paramref name="parameter"/>.</summary>
    public static EmbossRunResult Died(EmbossFeatureReadContext context, string parameter = "sequence") => EmbossRunResults.From(EmbossSeqretPrograms.Died(context, parameter));

    /// <summary>The program dies on a bad value of an item (the messages of the library, then the <c>Died:</c> line).</summary>
    public static EmbossRunResult Died(EmbossFeatureReadContext context, EmbossAcdDieException e)
    {
        context.Messages.AddRange(e.Messages);
        return EmbossRunResults.From(new EmbossSeqretOutput("", "", 0, [.. context.Messages]) { Died = true });
    }

    /// <summary>The program stops at once with a message of <c>ajFatal</c> (no <c>Died:</c> line).</summary>
    public static EmbossRunResult Fatal(EmbossFeatureReadContext context, string message)
    {
        context.Messages.Add(message);
        return EmbossRunResults.From(new EmbossSeqretOutput("", "", 0, [.. context.Messages]) { Died = true });
    }

    /// <summary><c>ajStrAppendSubS</c> of the range [<paramref name="first"/>, <paramref name="last"/>] (0-based, negative from the end, clipped as <c>ajCvtSposToPosStart</c>).</summary>
    public static string SubS(string s, long first, long last)
    {
        int ibegin = EmbossInputSequence.PositionStart(s.Length, 0, first);
        int iend = EmbossInputSequence.PositionStart(s.Length, ibegin, last);
        return s.Length == 0 ? "" : s.Substring(ibegin, iend - ibegin + 1);
    }

    /// <summary>The nucleic or protein sequence object a program makes (<c>ajSeqNew</c>, <c>ajSeqSetNuc</c> / <c>ajSeqSetProt</c>, name, description, residues).</summary>
    public static EmbossSeq NewSeq(string name, string desc, string residues, string type)
    {
        var s = new EmbossSeq { Name = name, Desc = desc, Type = type };
        s.Seq.Append(residues);
        return s;
    }

    /// <summary><c>ajSeqType</c>: the type of a sequence that has none, from its residues (nucleic first, else protein); <c>ajSeqSetNuc</c> / <c>ajSeqSetProt</c> change the residues (x becomes n).</summary>
    public static void SeqType(EmbossSeq seq)
    {
        if (seq.Type.Length > 0)
            return;
        if (EmbossSeqType.IsNuc("", seq.SeqText))
            seq.SetNuc();
        else if (EmbossSeqType.IsProt("", seq.SeqText))
            seq.SetProt();
    }

    /// <summary><c>ajSeqAssignSeqS</c>: new residues; the range and the offsets are reset.</summary>
    public static void AssignSeq(EmbossSeq seq, string residues)
    {
        seq.Seq.Clear().Append(residues);
        seq.Begin = seq.End = seq.Offset = seq.Offend = 0;
        seq.Rev = seq.Reversed = false;
    }

    /// <summary>The ranges of an ACD <c>range</c> item (<c>ajRangeNewString</c>) with the files of the run for <c>@file</c>: the warning and the error of the library when the text is bad (B09 WP112, F441).</summary>
    public static IReadOnlyList<EmbossRangeElement> Ranges(EmbossAcdArgs a, string name, IReadOnlyDictionary<string, string> files)
    {
        string? raw = a.Raw(name);
        if (raw is null)
            return [];
        try
        {
            return EmbossRangeSpec.Parse(raw, 1, uint.MaxValue, f => EmbossSeqall.NamedFileText(files, f));
        }
        catch (ArgumentException e)
        {
            string warning = System.Text.RegularExpressions.Regex.Replace(e.Message, @" \(Parameter '[^']*'\)$", "");
            throw warning.Length == 0
                ? a.Die(name, $"Error: Bad range specification '{raw}'")
                : a.Die(name, "Warning: " + warning, $"Error: Bad range specification '{raw}'");
        }
    }

    /// <summary>The default name of an output file of the program (<c>acdOutFilename</c>): the name of the first sequence with the extension of the program.</summary>
    public static string DefaultOutfile(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files, string program, string inputParameter, string? firstSequenceName = null) =>
        EmbossSequencePrograms.DefaultOutfile(a, files, program, inputParameter, firstSequenceName);

    /// <summary>An output file of the program (an ACD <c>outfile</c>): the name <c>stdout</c> is the standard output.</summary>
    public static EmbossRunResult OutfileResult(EmbossFeatureReadContext ctx, string outfile, string text, bool append = false) => EmbossSequencePrograms.OutfileResult(ctx, outfile, text, append);

    /// <summary><c>ajStrFmtWrap</c>: a text broken at white space so that its lines are not longer than <paramref name="width"/> (a line that has no white space is broken at the width).</summary>
    public static string FmtWrap(string text, int width) => EmbossText.FmtWrap(text, width);

    /// <summary>The ACD <c>outfile</c> of a report program: the name (default <paramref name="baseName"/>.<paramref name="program"/>), put into the <c>-odirectory</c>; the file is opened as <c>fopen</c> does (<see cref="EmbossOutPath.OpenOutfile"/>: the errors 2, 20 and 21; B09 WP112l, F459).</summary>
    public static string ReportOutfile(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files, string baseName, string program) =>
        EmbossOutPath.OpenOutfile(a, "outfile", baseName + "." + program, files);

    /// <summary>The item <c>-outseq</c> (a set of sequences) and its qualifiers; no value: the file <paramref name="baseName"/> (or <c>-osname</c>) with the extension of the format (<c>-osextension</c>, <c>-osformat</c>, else <c>fasta</c>).</summary>
    public static EmbossOutseqOptions OutseqOptions(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files, string baseName)
    {
        var outOptions = a.Seqout("outseq", false, files);
        if (a.Raw("outseq") is null)
            outOptions = outOptions with { OutSeq = (a.RawAssoc("outseq", "osname") is { Length: > 0 } on && EmbossOutPath.FmtWord(on) is { Length: > 0 } word ? word : baseName) + "." + (a.RawAssoc("outseq", "osextension") is { Length: > 0 } oe ? oe : a.RawAssoc("outseq", "osformat") ?? "fasta") };
        // acdSetSeqout opens the file when its item is processed: it is there (empty) when the program stops before it writes, as when the reading of a data file fails
        if (OutseqFile(outOptions) is { Length: > 0 } path && !EmbossSeqoutStream.NamesNoFormat(outOptions.OutSeq) && EmbossOutPath.OpenError(files, path) == 0)
            a.NoteOpened(path, append: true);
        return outOptions with { Files = files, ExistingDirectories = EmbossReportArgs.ExistingDirectories(files) };
    }

    /// <summary>The file a sequence output is written to ("" for <c>-ossingle</c>: a file for every sequence).</summary>
    public static string OutseqFile(EmbossOutseqOptions options) =>
        options.Single ? "" : EmbossOutPath.Combine(EmbossOutPath.FixDirectory(options.Directory), SeqFileName(options.OutSeq));

    /// <summary>The name of the file of a sequence output: the value without the format prefix.</summary>
    public static string SeqFileName(string outseq)
    {
        var m = EmbossSeqoutStream.UsaPrefix.Match(outseq);
        return m.Success ? m.Groups[2].Value : outseq;
    }

    /// <summary>
    /// The result of a program that writes several outputs: the text of the <paramref name="log"/> goes to the file of its output (<paramref name="dest"/>, by the number of the output); what goes to the standard output keeps the order it was written in;
    /// the files of <c>-ossingle</c> are those of <paramref name="closed"/>; two outputs that name one file share it (<see cref="EmbossSharedOutputs"/>), closed in the order <paramref name="closeOrder"/> (null: the order of <paramref name="dest"/>); <paramref name="deviceClosedAt"/> is the number of messages printed when the program closes the report file (<c>/dev/stderr</c>) before the other outputs (<c>checktrans</c>); every file the program opened exists (empty) even when nothing was written to it.
    /// </summary>
    public static EmbossRunResult LogResult(EmbossFeatureReadContext ctx, IReadOnlyList<string> dest, EmbossSequencePrograms.OutLog log, EmbossSeqretOutput closed, int? deviceClosedAt = null, IReadOnlyList<int>? closeOrder = null)
    {
        var outFiles = new Dictionary<string, string>();
        foreach (var (path, text) in closed.SingleFiles)
            outFiles[path] = text;
        var stderr = new System.Text.StringBuilder();
        var deviceErr = new System.Text.StringBuilder();
        // "stdout" is the FILE of the process; every other output is a FILE of its own, also when two of them name one file (or /dev/stdout)
        var shared = new EmbossSharedOutputs();
        int[] streams = [.. dest.Select(shared.Open)];
        int printed = 0;                                                         // the messages that are in stderr already
        for (int i = 0; i < log.Segments.Count; i++)
        {
            var (target, text) = log.Segments[i];
            string d = dest[target];
            if (text.Length == 0)
                continue;
            if (d == "stderr")
            {
                // an unbuffered stream: the text is written when the program writes it, behind the messages printed so far
                int upTo = Math.Min(log.Marks[i], ctx.Messages.Count);
                if (upTo > printed)
                {
                    stderr.Append(EmbossRunResult.Join(ctx.Messages.Skip(printed).Take(upTo - printed)));
                    printed = upTo;
                }

                stderr.Append(text);
            }
            else if (d == "/dev/stderr")
                deviceErr.Append(text);
            else
                shared.Write(streams[target], text);
        }

        foreach (int i in closeOrder ?? Enumerable.Range(0, dest.Count))
            if (dest[i] != "stdout")
                shared.Close(streams[i]);
        var (stdout, files) = shared.Result();
        foreach (var (name, content) in files)
            outFiles[name] = outFiles.GetValueOrDefault(name, "") + content;
        return new EmbossRunResult(stdout, stderr + StderrTail(ctx, printed, deviceErr.ToString(), deviceClosedAt), 0, outFiles);
    }

    // the messages not yet printed and the text of the FILE /dev/stderr, which is written when the program closes it: after the first <paramref name="closedAt"/> messages of the run (all of them when the program closes it last)
    private static string StderrTail(EmbossFeatureReadContext ctx, int printed, string device, int? closedAt)
    {
        int at = Math.Clamp(closedAt ?? ctx.Messages.Count, printed, ctx.Messages.Count);
        return EmbossRunResult.Join(ctx.Messages.Skip(printed).Take(at - printed)) + device + EmbossRunResult.Join(ctx.Messages.Skip(at));
    }

    /// <summary>The name in the work directory of the file an output item opened (no empty or "." component), null when the item is no file of it: nothing, <c>stdout</c>, <c>stderr</c>, <c>/dev/null</c> and the other devices.</summary>
    /// <param name="dest">The name of the output as the program holds it.</param>
    public static string? FileKey(string dest) =>
        dest.Length == 0 || dest is "stdout" or "stderr" || dest.StartsWith('/') ? null : EmbossSequencePrograms.OutfileKey(dest);

    /// <summary>
    /// The result of a program that wrote one text to the output file <paramref name="path"/>: <c>stdout</c> and <c>/dev/stdout</c> are the standard output, <c>stderr</c> and <c>/dev/stderr</c> the error stream (after <paramref name="messages"/>),
    /// <c>/dev/null</c> keeps nothing, any other name is a file of the work directory (<see cref="FileKey"/>).
    /// </summary>
    /// <param name="path">The name of the output as the program holds it.</param>
    /// <param name="text">The text written.</param>
    /// <param name="messages">What the program printed to the error stream.</param>
    public static EmbossRunResult TextOutcome(string path, string text, string messages = "")
    {
        if (path is "stdout" or "/dev/stdout")
            return new EmbossRunResult(text, messages, 0, new Dictionary<string, string>());
        if (path is "stderr" or "/dev/stderr")
            return new EmbossRunResult("", messages + text, 0, new Dictionary<string, string>());
        var files = new Dictionary<string, string>();
        if (FileKey(path) is { } key)
            files[key] = text;
        return new EmbossRunResult("", messages, 0, files);
    }

    /// <summary>
    /// The files of the run after the ACD opened (truncated) the output file <paramref name="outfile"/>: when the output is a file the run has (a data file named as the output), the program that reads it afterwards reads an empty file.
    /// </summary>
    /// <param name="files">The files of the work directory.</param>
    /// <param name="outfile">The output as the program holds it.</param>
    public static IReadOnlyDictionary<string, string> Truncated(IReadOnlyDictionary<string, string> files, string outfile) =>
        FileKey(outfile) is { } key && files.ContainsKey(key) ? new Dictionary<string, string>(files) { [key] = "" } : files;

    /// <summary>The files that exist (empty) after a run died: those of the outputs (<paramref name="dests"/>) that the ACD had opened.</summary>
    public static Dictionary<string, string> OpenedFiles(params string[] dests)
    {
        var opened = new Dictionary<string, string>();
        foreach (string d in dests)
            if (FileKey(d) is { } key)
                opened[key] = "";
        return opened;
    }
}
