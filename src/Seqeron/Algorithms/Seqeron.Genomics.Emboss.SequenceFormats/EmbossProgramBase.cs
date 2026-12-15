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
    public static EmbossFeatureReadContext Context(string program) => new() { Program = program };

    /// <summary><c>acdSetSeqall</c> / <c>acdSetSeq</c> of the input parameter <paramref name="parameter"/> (the first sequence is read here, as the ACD does when it processes the item); null: the program dies.</summary>
    public static EmbossSeqall? Open(string program, EmbossAcdArgs a, IReadOnlyDictionary<string, string> files, EmbossFeatureReadContext context, string type, string parameter = "sequence", bool single = false, bool features = false)
    {
        context.InputType ??= type.ToLowerInvariant();                         // acdInTypeSeqSave: the first input wins
        return EmbossSeqall.Open(program, a.Raw(parameter) ?? "", files, a.Sequence(parameter), features, context, type, single);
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

        if (files.TryGetValue(name, out string? t))
        {
            text = t;
            return null;
        }

        string trimmed = name.TrimEnd('/');
        if (trimmed.Length > 0 && (name == "." || EmbossReportArgs.ExistingDirectories(files).Contains(trimmed) || files.Keys.Any(k => k.StartsWith(trimmed + "/", StringComparison.Ordinal))))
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
            return EmbossRangeSpec.Parse(raw, 1, uint.MaxValue, f => files.TryGetValue(f, out string? t) ? t : null);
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

    /// <summary>The ACD <c>outfile</c> of a report program: the name (default <paramref name="baseName"/>.<paramref name="program"/>), put into the <c>-odirectory</c>; the error when the directory does not exist.</summary>
    public static string ReportOutfile(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files, string baseName, string program)
    {
        string outfile = a.Raw("outfile") ?? baseName + "." + program;
        if (outfile.Length == 0)
            throw a.Die("outfile", "Error: Output file is required");
        string odir = EmbossOutPath.FixDirectory(a.RawAssoc("outfile", "odirectory"));
        if (odir.Length > 0 && !outfile.Contains('/', StringComparison.Ordinal))
            outfile = odir + outfile;                                               // ajFilenameReplacePathS: the directory is put in front of a name that has none (also of stdout)
        if (!EmbossOutPath.DirectoryExists(EmbossReportArgs.ExistingDirectories(files), outfile))
            throw a.Die("outfile", $"Warning: Failed to open output file '{outfile}' error:2 'No such file or directory'", $"Error: Unable to open file '{outfile}' for output");
        return outfile;
    }

    /// <summary>The item <c>-outseq</c> (a set of sequences) and its qualifiers; no value: the file <paramref name="baseName"/> (or <c>-osname</c>) with the extension of the format (<c>-osextension</c>, <c>-osformat</c>, else <c>fasta</c>).</summary>
    public static EmbossOutseqOptions OutseqOptions(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files, string baseName)
    {
        var outOptions = a.Seqout("outseq", false, files);
        if (a.Raw("outseq") is null)
            outOptions = outOptions with { OutSeq = (a.RawAssoc("outseq", "osname") is { Length: > 0 } on ? EmbossOutPath.FmtWord(on) : baseName) + "." + (a.RawAssoc("outseq", "osextension") is { Length: > 0 } oe ? oe : a.RawAssoc("outseq", "osformat") ?? "fasta") };
        return outOptions with { Files = files, ExistingDirectories = EmbossReportArgs.ExistingDirectories(files) };
    }

    /// <summary>The file a sequence output is written to ("" for <c>-ossingle</c>: a file for every sequence).</summary>
    public static string OutseqFile(EmbossOutseqOptions options) =>
        options.Single ? "" : EmbossOutPath.Combine(EmbossOutPath.FixDirectory(options.Directory), SeqFileName(options.OutSeq));

    /// <summary>The name of the file of a sequence output: the value without the format prefix.</summary>
    public static string SeqFileName(string outseq)
    {
        var m = System.Text.RegularExpressions.Regex.Match(outseq, "^([A-Za-z0-9-]*)::?(.*)$", System.Text.RegularExpressions.RegexOptions.CultureInvariant | System.Text.RegularExpressions.RegexOptions.Singleline);
        return m.Success ? m.Groups[2].Value : outseq;
    }

    /// <summary>
    /// The result of a program that writes several outputs: the text of the <paramref name="log"/> goes to the file of its output (<paramref name="dest"/>, by the number of the output); what goes to the standard output keeps the order it was written in;
    /// the files of <c>-ossingle</c> are those of <paramref name="closed"/>; every file the program opened exists (empty) even when nothing was written to it.
    /// </summary>
    public static EmbossRunResult LogResult(EmbossFeatureReadContext ctx, IReadOnlyList<string> dest, EmbossSequencePrograms.OutLog log, EmbossSeqretOutput closed)
    {
        var outFiles = new Dictionary<string, string>();
        foreach (var (path, text) in closed.SingleFiles)
            outFiles[path] = text;
        var stdout = new System.Text.StringBuilder();
        foreach (var (target, text) in log.Segments)
        {
            string d = dest[target];
            if (text.Length == 0)
                continue;
            if (d == "stdout")
                stdout.Append(text);
            else
                outFiles[d] = outFiles.GetValueOrDefault(d, "") + text;
        }

        foreach (string d in dest)
            if (d.Length > 0 && d != "stdout" && !outFiles.ContainsKey(d))
                outFiles[d] = "";
        return new EmbossRunResult(stdout.ToString(), EmbossRunResult.Join(ctx.Messages), 0, outFiles);
    }
}
