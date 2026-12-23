// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Analysis;

/// <summary>
/// The adapter between the ACD command line of the stream runner (<see cref="EmbossAcdArgs"/>) and the report layer (<see cref="EmbossReportWriter"/>): <c>acdSetReport</c> of an ACD item <c>report</c>
/// (<c>-outfile</c>, its associated qualifiers <c>-rformat -rname -rextension -rdirectory -raccshow -rdesshow -rscoreshow -rstrandshow -rusashow -rmaxall -rmaxseq</c>, the tag list, the precision and the default
/// format of the program), the opening of the report file and the writing of the tables (B09 WP63, F282).
/// </summary>
public static class EmbossReportArgs
{
    /// <summary>The associated qualifiers of the report item <paramref name="master"/> as typed.</summary>
    /// <exception cref="EmbossAcdDieException">A value the library refuses.</exception>
    public static EmbossReportQualifiers Qualifiers(EmbossAcdArgs a, string master) => new(
        Format: a.RawAssoc(master, "rformat"),
        ShowAccession: a.BoolAssoc(master, "raccshow") ?? false,
        ShowDescription: a.BoolAssoc(master, "rdesshow") ?? false,
        ShowScore: a.BoolAssoc(master, "rscoreshow"),
        ShowStrand: a.BoolAssoc(master, "rstrandshow"),
        ShowUsa: a.BoolAssoc(master, "rusashow") ?? false,
        MaxAll: a.IntAssoc(master, "rmaxall") ?? 0,
        MaxSeq: a.IntAssoc(master, "rmaxseq") ?? 0,
        Name: a.RawAssoc(master, "rname"),
        Extension: a.RawAssoc(master, "rextension"),
        Directory: a.RawAssoc(master, "rdirectory"));

    /// <summary>The directories of the work directory of the run: the directories of the input files (the only ones that exist).</summary>
    public static IReadOnlyCollection<string> ExistingDirectories(IReadOnlyDictionary<string, string> files)
    {
        var dirs = new HashSet<string>(StringComparer.Ordinal);
        foreach (string name in files.Keys)
        {
            for (int slash = name.IndexOf('/', StringComparison.Ordinal); slash > 0; slash = name.IndexOf('/', slash + 1))
                dirs.Add(name[..slash]);
        }

        return dirs;
    }

    /// <summary>The report of an open ACD item: its options and the path of its file.</summary>
    public sealed record Opened(EmbossReportOptions Options, string File);

    /// <summary>
    /// <c>acdSetReport</c>: the report qualifiers are read (a bad value dies), the format must exist and the tag list must have as many tags as the format needs, then the file is opened (<c>-outfile</c> as given, else
    /// <c>BASE.program</c> of <c>-rname</c> / the name of the first sequence; <c>-rdirectory</c> in front of it).
    /// </summary>
    /// <returns>The opened report; null when the program dies (the messages are in <paramref name="context"/>, the Died line is the caller's: <see cref="EmbossSeqretPrograms.Died(EmbossFeatureReadContext, string)"/>).</returns>
    public static Opened? Open(EmbossAcdArgs a, EmbossFeatureReadContext context, string master, string program, string defaultFormat, IReadOnlyList<EmbossReportTag> tags, int precision, string header, string? given, string baseName, DateTime runDate, IReadOnlyDictionary<string, string> files, bool multi = false, string? extension = null, bool footer = true, bool emptyTables = false)
    {
        var rq = Qualifiers(a, master);
        string formatText = rq.Format ?? defaultFormat;
        if (!EmbossReportFormats.TryParse(formatText, out var format))
        {
            context.Error($"Unknown report format '{formatText}'");
            Validation(context);
            return null;
        }

        var options = new EmbossReportOptions
        {
            Program = program,
            CommandLine = a.CommandLineEntries,
            RunDate = runDate,
            ReportFile = "stdout",
            Format = format,
            FormatText = formatText,
            Tags = tags,
            Header = header,
            ShowScore = rq.ShowScore ?? true,
            ShowStrand = rq.ShowStrand ?? true,
            ShowAccession = rq.ShowAccession,
            ShowDescription = rq.ShowDescription,
            ShowUsa = rq.ShowUsa,
            MaxAll = rq.MaxAll,
            MaxSeq = rq.MaxSeq,
            Precision = precision,
            WriteFooter = footer,
            WriteEmptyTables = emptyTables,
            Context = context,
            Multi = multi,
        };
        if (EmbossFeatureReports.ValidateTags(options, context))
        {
            Validation(context);
            return null;
        }

        string? file = EmbossOutPath.OpenReport(context, extension ?? program, given, rq, baseName, ExistingDirectories(files), files);
        if (file is null)
            return null;
        a.NoteOpened(file);
        return new Opened(options with { ReportFile = file.Replace("//", "/", StringComparison.Ordinal) }, file);      // the header names the print name of the file ("//" once as "/")
    }

    // the ACD refuses the report: "Died: Report option -outfile: Validation failed" (no further death message)
    private static void Validation(EmbossFeatureReadContext context)
    {
        context.Messages.Add("Died: Report option -outfile: Validation failed");
        context.Fatal = true;
    }

    /// <summary>
    /// Writes the report file of the run (<c>ajReportWrite</c> of every table, <c>ajReportClose</c>); the totals of the footer are the sequences read (<c>ajReportSetSeqstats</c>); a report without a hit is the warning
    /// "No hits in output report file" of <c>ajReportClose</c>.
    /// </summary>
    public static string Write(Opened report, IReadOnlyList<EmbossReport> tables, EmbossFeatureReadContext context, long sequences, long length)
        => Write(report, tables, context, _ => (sequences, length));

    /// <summary>
    /// The report file holds the tables of <paramref name="tables"/> (a list the program goes on filling) as far as they are written: what a program that reads its own report finds in it. <paramref name="report"/> gives the options of the
    /// writing.
    /// </summary>
    public static void Live(Opened report, IReadOnlyList<EmbossReport> tables) => Live(report.File, report.Options, tables);

    /// <summary><see cref="Live(Opened, IReadOnlyList{EmbossReport})"/> for a report a library routine opened.</summary>
    public static void Live(string file, EmbossReportOptions options, IReadOnlyList<EmbossReport> tables)
    {
        var disk = EmbossAcdArgs.CurrentRun?.Disk;
        if (disk is null)
            return;
        if (!disk.IsOutput(file))
            disk.Open(file);                                             // a report a library routine opened
        disk.Live(file, () => EmbossReportWriter.WrittenSoFar(options, tables));
    }

    /// <summary>The message of the library when <c>ajReportWrite</c> refuses <paramref name="table"/> in the format of the report (null when it writes it); a program that goes on reading sequences prints it when it writes the table, between its other messages.</summary>
    public static string? Refusal(Opened report, EmbossReport table)
    {
        try
        {
            EmbossReportWriter.WriteFile(report.Options, [table], null);
            return null;
        }
        catch (EmbossReportException e)
        {
            return e.Message;
        }
    }

    /// <summary>Whether <c>ajReportWrite</c> writes <paramref name="table"/> in the format of the report (false: "Report format ... not supported ..."; the programs that take the result of <c>ajReportWrite</c> as the condition of their loop stop reading there).</summary>
    public static bool CanWrite(Opened report, EmbossReport table)
    {
        try
        {
            EmbossReportWriter.WriteFile(report.Options, [table], null);
            return true;
        }
        catch (EmbossReportException)
        {
            return false;
        }
    }

    /// <summary>
    /// <see cref="Write(Opened, IReadOnlyList{EmbossReport}, EmbossFeatureReadContext, long, long)"/> for a program that reads a stream of sequences and writes a table for some of them: <paramref name="seqstats"/> gets the index
    /// of the table at which the writing stopped (-1 = it did not) and returns the sequences read and their total length (<c>ajReportSetSeqstats</c>).
    /// </summary>
    public static string Write(Opened report, IReadOnlyList<EmbossReport> tables, EmbossFeatureReadContext context, Func<int, (long Sequences, long Length)> seqstats, bool refusalsReported = false)
    {
        var options = report.Options;
        string text = EmbossFeatureReports.Write(options, tables, context, seqstats, out bool failed, refusalsReported);
        long reported = 0;
        foreach (var table in tables)
        {
            long n = table.Features.Count;
            if (options.MaxSeq != 0)
                n = Math.Min(n, options.MaxSeq);
            if (options.MaxAll != 0)
            {
                long remaining = options.MaxAll - reported;
                if (remaining <= 0)
                    break;
                n = Math.Min(n, remaining);
            }

            reported += n;
        }

        if (reported == 0 || failed)
            context.Warn($"No hits in output report file '{report.File.Replace("//", "/", StringComparison.Ordinal)}'");        // %F: the print name of the file ("//" once as "/")
        return text;
    }

    /// <summary>
    /// The result of a run that wrote a report file and perhaps more files: <c>stdout</c> and <c>/dev/stdout</c> are the standard output, <c>stderr</c> and <c>/dev/stderr</c> the error stream (the report text after the messages that were printed before the
    /// report was written, the warning "No hits in output report file" of the close after it), <c>/dev/null</c> no file; any other name is a file of the work directory (<see cref="EmbossProgramBase.FileKey"/>).
    /// </summary>
    public static EmbossRunResult Result(EmbossFeatureReadContext context, string file, string text, IReadOnlyDictionary<string, string>? more = null)
    {
        var files = new Dictionary<string, string>();
        if (more is not null)
            foreach (var (k, v) in more)
                files[k] = v;
        string stdout = "", stderr;
        var messages = context.Messages;
        int at = messages.Count > 0 && messages[^1].StartsWith("Warning: No hits in output report file", StringComparison.Ordinal) ? messages.Count - 1 : messages.Count;
        string before = EmbossRunResult.Join(messages.Take(at)), after = EmbossRunResult.Join(messages.Skip(at));
        if (file is "stdout" or "/dev/stdout")
        {
            stdout = text;
            stderr = before + after;
        }
        else if (file == "stderr")
        {
            stderr = before + text + after;                                      // unbuffered: the text is written before the close warns
        }
        else if (file == "/dev/stderr")
        {
            stderr = before + after + text;                                      // a FILE of its own: its buffer is written when the report is closed, behind the warning of the close
        }
        else
        {
            stderr = before + after;
            if (EmbossProgramBase.FileKey(file) is { } key)
                files[key] = text;
        }

        return new EmbossRunResult(stdout, stderr, 0, files);
    }
}
