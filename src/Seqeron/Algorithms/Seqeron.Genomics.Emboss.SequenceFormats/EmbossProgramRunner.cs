// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Text;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Analysis;

/// <summary>What an EMBOSS program run leaves: the standard output, the error stream, the exit status and the files it wrote (B09 WP61, F280).</summary>
/// <param name="Stdout">What the program wrote to its standard output (<c>stdout</c> as an output file name).</param>
/// <param name="Stderr">What the library printed on the error stream.</param>
/// <param name="ExitCode">0, or 1 when the program died.</param>
/// <param name="Files">The files the program wrote, by name.</param>
public sealed record EmbossRunResult(string Stdout, string Stderr, int ExitCode, IReadOnlyDictionary<string, string> Files)
{
    public static string Join(IEnumerable<string> messages)
    {
        var sb = new StringBuilder();
        foreach (string m in messages)
            sb.Append(m).Append('\n');
        return sb.ToString();
    }
}

/// <summary>
/// The EMBOSS 6.6.0 programs of this port run from their command line (B09 WP61, F280): the arguments are resolved by the ACD library (<see cref="EmbossAcdArgs"/>), the values are read in the order of the ACD file
/// (the first sequence is read before the later values are checked), a bad value stops the program with the library's messages, and the result is what the program leaves (<see cref="EmbossRunResult"/>).
/// </summary>
public static class EmbossProgramRunner
{
    private static readonly Dictionary<string, Func<EmbossAcdArgs, IReadOnlyDictionary<string, string>, EmbossRunResult>> Programs = new(StringComparer.Ordinal)
    {
        ["revseq"] = EmbossSequencePrograms.Revseq,
        ["transeq"] = EmbossSequencePrograms.Transeq,
        ["extractseq"] = EmbossSequencePrograms.Extractseq,
        ["extractalign"] = EmbossSequencePrograms.Extractalign,
        ["cutseq"] = EmbossSequencePrograms.Cutseq,
        ["degapseq"] = EmbossSequencePrograms.Degapseq,
        ["trimseq"] = EmbossSequencePrograms.Trimseq,
        ["skipseq"] = EmbossSequencePrograms.Skipseq,
        ["nthseq"] = EmbossSequencePrograms.Nthseq,
        ["notseq"] = EmbossSequencePrograms.Notseq,
        ["pasteseq"] = EmbossSequencePrograms.Pasteseq,
        ["trimest"] = EmbossSequencePrograms.Trimest,
        ["newseq"] = EmbossSequencePrograms.Newseq,
        ["yank"] = EmbossSequencePrograms.Yank,
        ["seqcount"] = EmbossSequencePrograms.Seqcount,
        ["splitter"] = EmbossSequencePrograms.Splitter,
        ["maskseq"] = EmbossSequencePrograms.Maskseq,
        ["maskambignuc"] = EmbossSequencePrograms.Maskambignuc,
        ["maskambigprot"] = EmbossSequencePrograms.Maskambigprot,
        ["trimspace"] = EmbossSequencePrograms.Trimspace,
        ["nospace"] = EmbossSequencePrograms.Nospace,
        ["notab"] = EmbossSequencePrograms.Notab,
        ["noreturn"] = EmbossSequencePrograms.Noreturn,
        ["shuffleseq"] = EmbossSequencePrograms.Shuffleseq,
        ["msbar"] = EmbossSequencePrograms.Msbar,
        ["makenucseq"] = EmbossSequencePrograms.Makenucseq,
        ["makeprotseq"] = EmbossSequencePrograms.Makeprotseq,
        ["nthseqset"] = EmbossSequencePrograms.Nthseqset,
        ["seqretsetall"] = EmbossSequencePrograms.Seqretsetall,
        ["sizeseq"] = EmbossSequencePrograms.Sizeseq,
        ["splitsource"] = EmbossSequencePrograms.Splitsource,
        ["listor"] = EmbossSequencePrograms.Listor,
        ["infoseq"] = EmbossSequencePrograms.Infoseq,
        ["wordcount"] = EmbossSequencePrograms.Wordcount,
        ["seqxref"] = EmbossSequencePrograms.Seqxref,
        ["showorf"] = EmbossSequencePrograms.Showorf,
        ["prettyseq"] = EmbossSequencePrograms.Prettyseq,
        ["drfinddata"] = EmbossSequencePrograms.Drfinddata,
        ["dbtell"] = EmbossSequencePrograms.Dbtell,
        ["showdb"] = EmbossSequencePrograms.Showdb,
        ["seqret"] = EmbossSequencePrograms.Seqret,
        ["seqretsplit"] = EmbossSequencePrograms.Seqretsplit,
        ["union"] = EmbossSequencePrograms.Union,
        ["descseq"] = EmbossSequencePrograms.Descseq,
        ["entret"] = EmbossSequencePrograms.Entret,
    };

    /// <summary>The programs that can be run.</summary>
    public static IReadOnlyCollection<string> ProgramNames => Programs.Keys;

    /// <summary>Runs <paramref name="program"/> with the arguments of its command line (<c>-sequence in.dat -outseq stdout -minsize 30</c>); <paramref name="files"/> are the files the program may read, by name.</summary>
    /// <exception cref="ArgumentException">An unknown program (a qualifier the library refuses is the result of the program: error stream and status 1).</exception>
    /// <exception cref="InvalidOperationException">The input is one on which the reference program never stops or dies by a fault.</exception>
    public static EmbossRunResult Run(string program, IReadOnlyList<string> args, IReadOnlyDictionary<string, string> files) => Run(program, args, files, new EmbossRunEnvironment());

    /// <summary>
    /// Runs <paramref name="program"/> as <see cref="Run(string, IReadOnlyList{string}, IReadOnlyDictionary{string, string})"/> with the clock of <paramref name="environment"/>: the date the writers print and the seed of the
    /// random programs (<c>msbar</c>, <c>shuffleseq</c>, <c>makenucseq</c>, <c>makeprotseq</c> take the microseconds of the clock as the seed).
    /// </summary>
    public static EmbossRunResult Run(string program, IReadOnlyList<string> args, IReadOnlyDictionary<string, string> files, EmbossRunEnvironment environment) =>
        Run(Programs, program, args, files, environment);

    /// <summary>Runs <paramref name="program"/> of the table <paramref name="programs"/> (the programs of one assembly: the other assemblies of the port keep the programs of their own area in tables of their own) as <see cref="Run(string, IReadOnlyList{string}, IReadOnlyDictionary{string, string}, EmbossRunEnvironment)"/>; <paramref name="readers"/> read the items of the types whose library code the assembly of the programs holds (by the name of the type).</summary>
    public static EmbossRunResult Run(IReadOnlyDictionary<string, Func<EmbossAcdArgs, IReadOnlyDictionary<string, string>, EmbossRunResult>> programs, string program, IReadOnlyList<string> args, IReadOnlyDictionary<string, string> files, EmbossRunEnvironment environment,
        IReadOnlyDictionary<string, EmbossAcdItemReader>? readers = null)
    {
        ArgumentNullException.ThrowIfNull(programs);
        ArgumentNullException.ThrowIfNull(program);
        ArgumentNullException.ThrowIfNull(environment);
        ArgumentNullException.ThrowIfNull(args);
        ArgumentNullException.ThrowIfNull(files);
        if (!programs.TryGetValue(program, out var run))
            throw new ArgumentException($"The EMBOSS program '{program}' is not ported.", nameof(program));
        environment = environment with { FileList = new(), Statics = new() };
        using var scope = EmbossRunEnvironment.Enter(environment);
        var configuration = new Lazy<EmbossNames>(() => EmbossConfigurationFiles.Read(files, environment, ValidatingPrograms.Contains(program)));
        // ajNamInit (embInit, before the ACD library): a run that has configuration files of its own reads them first; their messages come in front of everything, whatever the flags of the command line, and their errors stop the program
        // (B09 WP112x: every program, not only those that ask for a database or an external command)
        EmbossNames? names;
        try
        {
            names = HasConfigurationFiles(files, environment) || ValidatingPrograms.Contains(program) ? configuration.Value : null;
        }
        catch (EmbossProgramFatalException e)
        {
            return new EmbossRunResult("", e.Message + "\n", 1, new Dictionary<string, string>());          // ajFatal while the configuration files are read (an INCLUDE of a directory)
        }

        string configurationMessages = names is null ? "" : EmbossRunResult.Join(names.Messages);
        if (names is { ErrorCount: > 0 })
            return new EmbossRunResult("", configurationMessages + "Died: Error(s) in configuration files\n", 1, new Dictionary<string, string>());
        // the databases of the run are those of the sequence inputs too
        environment = environment with { Configuration = names };
        using var configured = EmbossRunEnvironment.Enter(environment);
        var disk = new EmbossRunDisk();
        var result = RunConfigured(program, args, files, environment, run, configuration, names, readers, disk);
        // an input that is also an output and grows past what its stream holds is read back: the run is repeated with what the outputs wrote until the file no longer changes
        int pass = 0;
        while (disk.ReadsBack(result.Files))
        {
            if (++pass > 8 || result.Files.Values.Sum(text => (long)text.Length) > 8L << 20)
                throw new InvalidOperationException("The reference program reads its own output without an end (an output that names an input and grows faster than it is read).");
            disk = new EmbossRunDisk { Previous = result.Files };
            result = RunConfigured(program, args, files, environment, run, configuration, names, readers, disk);
        }

        return configurationMessages.Length > 0 ? result with { Stderr = configurationMessages + result.Stderr } : result;
    }

    // showdb: ajNamSetControl("namvalid") before embInit, every definition is validated as it is read
    private static readonly string[] ValidatingPrograms = ["showdb"];

    // the applications whose ACD file has the attribute external: (the command the library looks for before it sets the first item); a run that holds the ACD file takes the attribute of that file
    private static readonly Dictionary<string, string> ExternalPrograms = new(StringComparer.Ordinal) { ["emma"] = "clustalw" };

    private static bool HasConfigurationFiles(IReadOnlyDictionary<string, string> files, EmbossRunEnvironment environment) =>
        files.ContainsKey(".embossrc") || (environment.RcDirectory is { } dir && files.ContainsKey(dir.TrimEnd('/') + "/.embossrc"))
            || (environment.InstallationFiles?.ContainsKey(EmbossConfigurationFiles.SiteFile) ?? false);

    private static EmbossRunResult RunConfigured(string program, IReadOnlyList<string> args, IReadOnlyDictionary<string, string> files, EmbossRunEnvironment environment,
        Func<EmbossAcdArgs, IReadOnlyDictionary<string, string>, EmbossRunResult> run, Lazy<EmbossNames> configuration, EmbossNames? names, IReadOnlyDictionary<string, EmbossAcdItemReader>? readers, EmbossRunDisk disk)
    {
        // ajAcdInitPV: acdArgsScan (the application qualifiers by their exact spelling), then the ACD file; -version ends the program before the command line is resolved
        var scan = EmbossApplicationQualifiers.Scan(args);
        if (scan.Version)
            return new EmbossRunResult("", EmbossApplicationQualifiers.VersionText + "\n", 0, new Dictionary<string, string>());
        if (scan.Debug)
            throw new NotSupportedException("-debug: the program writes the debug trace <program>.dbg of the library, which holds heap addresses of the reference program (two runs of the same command differ in them) and is not reproducible (B09 WP112l, F458: BLOCKED with proof, row R15-12s).");
        // the ACD file of the run (B09 WP112u): the prose of the library messages is its text, never the port's; a program whose file is among the files of the run takes its items from it
        AcdFile? acd = null;
        IDisposable? fileScope = null;
        if (AcdFile.TextOf(program, files) is { } acdText)
        {
            try
            {
                acd = AcdFile.Parse(program, acdText, AcdFile.Key(program), name => EmbossRunEnvironment.Current.NamedValue(name, configuration.Value.ValueOf));
            }
            catch (EmbossAcdFileException e)
            {
                return new EmbossRunResult("", EmbossRunResult.Join(scan.Filter(e.Messages)), 1, new Dictionary<string, string>());          // a message is printed or dropped as a whole
            }

            fileScope = EmbossAcdProfiles.UseFile(AcdProfile.Parse(program, acd.ProfileTable()));
        }

        using var fileScopeHolder = fileScope;
        names?.ForgetServerCaches();
        EmbossRunEnvironment.Current.Statics.Reset();
        var result = RunParsed(program, args, files, environment, run, scan, configuration, names, acd, readers, disk);
        // acdProcess (the functions of the flags it reads) and the parser warn before the command line is looked at
        return acd is { Warnings.Count: > 0 } ? result with { Stderr = EmbossRunResult.Join(scan.Filter(acd.Warnings)) + result.Stderr } : result;
    }

    private static EmbossRunResult RunParsed(string program, IReadOnlyList<string> args, IReadOnlyDictionary<string, string> files, EmbossRunEnvironment environment,
        Func<EmbossAcdArgs, IReadOnlyDictionary<string, string>, EmbossRunResult> run, EmbossApplicationQualifiers scan, Lazy<EmbossNames> configuration, EmbossNames? names, AcdFile? acd,
        IReadOnlyDictionary<string, EmbossAcdItemReader>? readers, EmbossRunDisk disk)
    {
        string doc = "", early = "";
        bool autoRun = true;
        EmbossAcdArgs parsed;
        try
        {
            parsed = EmbossAcdArgs.Parse(program, args);
        }
        catch (EmbossAcdCommandLineException e)
        {
            // acdArgsParse dies before anything else happens: the warnings of the resolution and "Died: <message>" on the error stream, status 1, nothing written (the flags of the scan decide which lines the library prints)
            return new EmbossRunResult("", scan.FilterText(EmbossRunResult.Join(e.Messages)), 1, new Dictionary<string, string>());
        }

        EmbossApplicationQualifiers app;
        EmbossAcdPrompts.SetAllResult? items = null;
        var fileValues = Configure(parsed, program, files, configuration, acd);
        try
        {
            // acdSetAll sets the general qualifiers first, in the order of the list (auto stdout filter options debug verbose help warning error fatal die version): a variable reference in the value is resolved and the value must be a Y/N (B09 WP112n, F460)
            // acdAuto while they are set: the scan of the command line ("-auto"), then the values of auto and of filter; the death message of a bad value names it
            bool promptless = environment.AutoByDefault || args.Any(a => a is "-auto" or "--auto" or "/auto");
            foreach (var general in EmbossAcdProfiles.Get(program).List.Where(i => i.General))
            {
                bool value;
                try
                {
                    value = parsed.Bool(general.Name, general.Name == "auto" && environment.AutoByDefault);
                }
                catch (EmbossAcdDieException e) when (!promptless)
                {
                    throw new EmbossAcdDieException([.. e.Messages.Select(m => m.Replace("' with -auto defined", "' and no prompt", StringComparison.Ordinal))]);
                }

                if (general.Name == "auto")
                    promptless = value;
                else if (general.Name == "filter" && value)
                    promptless = true;
                if (general.Name == "help" && value)
                    return Help(program, acd, files, parsed, scan);
            }

            app = scan.Resolve(parsed);
            // the references of the values (and, without the ACD file of the run, the boolean and number values that cannot be read) are looked at in the order of the items; the general values they may name are set
            parsed.ResolveReferences(acd is null);
            if (app.Debug)
                throw new NotSupportedException("-debug (the debug trace) is not ported (B09 WP112l, F458: BLOCKED with proof, row R15-12s).");
            // -filter sets acdAuto as well (acdSetQualAppl)
            autoRun = parsed.Bool("auto", environment.AutoByDefault) || parsed.Bool("filter", false);
            // acdSetAppl resolves documentation, obsolete and external before it prints the first of them
            string obsolete = acd is null ? "" : ObsoleteWarning(program, acd, parsed, files, configuration);
            if (!autoRun)
            {
                // a run without -auto: the documentation line of the application, then the prompts of the items (B09 WP112u, F479)
                if (acd is null)
                    throw new NotSupportedException($"A run of '{program}' without -auto prints the documentation of the ACD file of the program ({AcdFile.Key(program)}), third-party text that is not part of the port (owner decision O-15); the files of the run must hold it.");
                var documentation = new AcdValues(acd, parsed, AcdFile.Key(program), parsed.NamedValue, files) { Early = acd.Application };
                try
                {
                    doc = EmbossAcdHelp.DocumentationLine(acd, documentation, scan.Warning);
                }
                catch (EmbossAcdDieException e) when (documentation.Warnings.Count > 0)
                {
                    throw new EmbossAcdDieException([.. documentation.Warnings, .. e.Messages]);
                }
            }

            if (app.Warning)
                doc += obsolete;
            CheckExternalPrograms(program, acd, parsed, files, environment, names);
            if (acd is not null)
            {
                // the warnings of the general qualifiers come before those of the items
                early = EmbossRunResult.Join(scan.Filter(parsed.AcdMessages));
                parsed.AcdMessages.Clear();
                items = SetItems(program, args, files, environment, configuration, acd, app, parsed.Bool("options", false), autoRun, parsed.Bool("filter", false), doc, readers);
                if (items?.End is { } end)
                {
                    var ended = WithoutFatal(end, app);
                    return ended with { Stderr = early + ended.Stderr };
                }
                if (items is not null)
                {
                    // the program reads what the pass of acdSetAll has set: the values of the references and of the entries
                    parsed.AdoptResolved(items.Resolved);
                    fileValues!.Adopt(items.Values);
                }
            }

            parsed.SetApplicationDefaults(parsed.Bool("stdout", false), parsed.Bool("filter", false));
        }
        catch (EmbossAcdDieException e)
        {
            // the documentation line of a run without -auto has been printed when the item of the application is set
            return new EmbossRunResult("", doc + EmbossRunResult.Join(scan.Filter([.. parsed.AcdMessages, .. e.Messages])), 1, new Dictionary<string, string>());
        }

        // the replies of the prompts are the values of the items the program reads
        if (items is not null)
        {
            foreach (var (item, assoc, pnum, value) in items.Replies)
            {
                if (assoc is null)
                {
                    parsed.SetReply(item, value);
                    parsed.NoteTyped(item);
                }
                else
                {
                    parsed.SetReply(item, assoc, pnum, value);
                }
            }

            parsed.SavedInputs = items.SavedInputs;
            parsed.CopySetRanges(items.SetRanges);
            parsed.CopyObjectFormats(items.ObjectFormats);
            if (items.FirstInput.Name is { } first)
                parsed.SaveInput(first, items.FirstInput.Spec, noSequence: items.FirstInput.NoSequence);        // the first input the library saved names the outputs, whichever the program reads first
        }

        EmbossRunResult result;
        // the program reads the standard input behind the replies
        using var input = items is { StdinRead: > 0 } && environment.Stdin is { } stdin ? EmbossRunEnvironment.Enter(environment with { Stdin = stdin[Math.Min(items.StdinRead, stdin.Length)..] }) : null;
        EmbossAcdArgs.CurrentRun = parsed;
        try
        {
            parsed.Disk = disk;
            parsed.NoteLateInputs(files);
            // an ACD file of the run that does not give the program an item it reads ends it at that call (ajDie): the items have been set, the program has written nothing
            result = acd is not null && EmbossProgramReads.Failure(program, acd, parsed) is { } missing
                ? new EmbossRunResult("", missing + "\n", 1, new Dictionary<string, string>())
                : run(parsed, parsed.Disk.View(files));
            if (result.ExitCode == 0 && items is not null)
            {
                // acdDelPhyloFreq writes a line of the debugging of its author when the program frees its items: the address of the data (of the heap of the run; the port writes ffffffff), 0 without data
                foreach (bool data in items.Frequencies)
                    result = result with { Stderr = result.Stderr + "acdDelPhyloFreq '" + (data ? "ffffffff" : "0") + "'\n" };
                if (items.CrashAtExit)
                    throw new InvalidOperationException("The reference program dies by a fault when it frees the data of an input of distances, discrete states or an assembly.");
            }
            // the program frees its inputs when its work is done: the list of files of a database that ended at a file that could not be opened is closed then
            if (result.ExitCode == 0 && environment.FileList.Met)
                result = result with { Stderr = result.Stderr + EmbossRunEnvironment.FileListFailure.Fatal() + "\n", ExitCode = 1 };
            if (parsed.Pending is { } pending && !(result.ExitCode != 0 && parsed.DiedBeforePending(result.Stderr)))
            {
                // the program read no item at or after the one whose variable fails: acdSetAll still died there, after the messages of the items in front of it
                result = new EmbossRunResult("", EmbossRunResult.Join([.. parsed.MessagesBeforePending(), .. pending.Messages]), 1, new Dictionary<string, string>());
            }
        }
        catch (EmbossGraphAbortException e)
        {
            // plexit: the messages of the plplot library (on the error stream, in the order they were printed), status 1
            result = new EmbossRunResult(e.Stdout, e.Stderr, 1, e.Files);
        }
        catch (EmbossStreamFatalException e)
        {
            // ajFatal while a further sequence is read: the outputs keep what they hold (the standard error output of the program is in front of the fatal message)
            var written = parsed.Disk.Written();
            result = new EmbossRunResult(written.Stdout, written.Stderr + EmbossRunResult.Join([.. e.Messages, e.Message]), 1, written.Files);
        }
        catch (EmbossProgramFatalException e)
        {
            // ajFatal of the library that the program did not catch: the run ends at once (ajFatal ends every message with a new line); the files the outputs have opened are there with what they hold
            var written = parsed.Disk.Written();
            result = new EmbossRunResult(written.Stdout, written.Stderr + EmbossRunResult.Join([.. parsed.PrintedMessages, e.Message]), 1, written.Files);
        }
        catch (EmbossAcdDieException e)
        {
            // a value that the program did not catch itself: the messages of the library, then the death message
            result = new EmbossRunResult("", EmbossRunResult.Join([.. parsed.PrintedMessages, .. e.Messages]), 1, new Dictionary<string, string>());
        }
        finally
        {
            EmbossAcdArgs.CurrentRun = null;
        }

        result = result with { Files = Listed(result.Files) };
        var opened = result.ExitCode != 0 ? parsed.OpenedOutputs.Select(EmbossOutPath.Listed) : [];
        if (items is not null)
            opened = opened.Concat(items.Opened.Keys);                 // the files the items opened exist, whether the program writes them or not
        if (opened.Any(f => !result.Files.ContainsKey(f)))
        {
            // the outputs that the items opened before the program stopped exist (empty)
            var files2 = new Dictionary<string, string>(result.Files);
            foreach (string f in opened)
                files2.TryAdd(f, "");
            result = result with { Files = files2 };
        }

        // the items the program did not read: acdSetAll resolved their values as well (a program that died stopped at an item, the later ones were not looked at)
        if (result.ExitCode == 0)
            parsed.ResolveUnread();
        // the warnings of the ACD expressions of the command line that came before the program's own messages
        if (parsed.AcdMessages.Count > 0)
            result = result with { Stderr = EmbossRunResult.Join(parsed.AcdMessages) + result.Stderr };
        result = result with { Stderr = parsed.OrderStderr(result.Stderr) };          // the messages of the items in the order the library processes the items
        result = app.Warning && app.Error && app.Die ? result : result with { Stderr = app.FilterText(result.Stderr) };
        result = WithoutFatal(result, app);
        if (!autoRun)
        {
            // acdBadVal: without -auto the value of an item that is not prompted is "Bad value for '-x' and no prompt"
            result = result with { Stderr = System.Text.RegularExpressions.Regex.Replace(result.Stderr, @"(terminated: Bad value for '-[^']*') with -auto defined", "$1 and no prompt") };
        }

        // the library has printed the documentation line, the prompts and the messages of the items before the program runs
        string before = items?.Text ?? doc;
        if (items is not null)
            result = result with { Stderr = Unrepeated(result.Stderr, items.Repeated) };
        return early.Length + before.Length > 0 ? result with { Stderr = early + before + result.Stderr } : result;
    }

    // -nofatal: ajFatal ends the program without its message; the message is the last thing of the error stream (it starts with the empty line and the heading of the library)
    private static EmbossRunResult WithoutFatal(EmbossRunResult result, EmbossApplicationQualifiers app)
        => !app.Fatal && result.ExitCode != 0 && result.Stderr.LastIndexOf("\n   EMBOSS An error in ", StringComparison.Ordinal) is var at and >= 0
            ? result with { Stderr = result.Stderr[..at] }
            : result;

    // what the reading of the items of a command line needs of the run: the variables of the configuration files, the ACD file of the run and the values its items get
    private static AcdValues? Configure(EmbossAcdArgs parsed, string program, IReadOnlyDictionary<string, string> files, Lazy<EmbossNames> configuration, AcdFile? acd)
    {
        parsed.NamedValues = name => EmbossRunEnvironment.Current.NamedValue(name, configuration.Value.ValueOf);
        parsed.FileOfRun = acd;
        if (acd is null)
            return null;
        var fileValues = new AcdValues(acd, parsed, AcdFile.Key(program), parsed.NamedValue, files);
        parsed.FileDefault = fileValues.FileDefault;
        parsed.FileAssocDefault = fileValues.AssocAttribute;
        parsed.FileOutput = item => EmbossAcdPrompts.OutputDefault(acd, parsed, fileValues, item);
        fileValues.Auto = true;                                     // a run without -auto: the runner names the prompt in the death message
        parsed.FileItem = fileValues.ReadItem;
        // the attributes of the application that name its qualifiers (auto, stdout, filter, options, debug, verbose, help, warning, error, fatal, die) are their defaults
        for (var node = acd.Application.AssocQuals; node is not null && node.Assoc; node = node.Next)
        {
            if (node.Defined && !(node.Name == "auto" && EmbossRunEnvironment.Current.AutoByDefault))
                parsed.SetApplicationValue(node.Name, node.DefStr![AcdNode.DefDefault]);
        }

        return fileValues;
    }

    // acdSetAll of the items on a command line of its own (the replies and the values it reads are not those of the program's run); with -auto a part the port cannot evaluate is left to the program
    private static EmbossAcdPrompts.SetAllResult? SetItems(string program, IReadOnlyList<string> args, IReadOnlyDictionary<string, string> files, EmbossRunEnvironment environment, Lazy<EmbossNames> configuration,
        AcdFile acd, EmbossApplicationQualifiers app, bool options, bool auto, bool filter, string doc, IReadOnlyDictionary<string, EmbossAcdItemReader>? readers)
    {
        // the items of the ACD file are resolved in place: a copy of the file for the pass
        var copy = AcdFile.Parse(program, AcdFile.TextOf(program, files)!, AcdFile.Key(program), name => EmbossRunEnvironment.Current.NamedValue(name, configuration.Value.ValueOf));
        var scratch = EmbossAcdArgs.Parse(program, args);
        Configure(scratch, program, files, configuration, copy);
        var settings = new EmbossAcdPrompts.SetAllSettings
        {
            Options = options,
            Auto = auto,
            Filter = filter,
            Stdin = environment.Stdin,
            Documentation = doc,
            Flags = app,
            Resources = name => configuration.Value.Resource(name),
            Names = () => configuration.Value,
            Readers = ItemReaders(readers),
        };
        var previous = EmbossAcdArgs.CurrentRun;
        EmbossAcdArgs.CurrentRun = null;
        try
        {
            return EmbossAcdPrompts.SetAll(copy, scratch, files, settings);
        }
        catch (NotSupportedException e) when (auto && !e.Data.Contains(EmbossAcdPrompts.UnreadInput))
        {
            return null;
        }
        finally
        {
            EmbossAcdArgs.CurrentRun = previous;
        }
    }

    // the readers of the items that acdSetAll reads: the regular expressions are read by the base library for every program, the patterns of the pattern programs by their own engine (readers of the family)
    private static readonly Dictionary<string, EmbossAcdItemReader> BaseReaders = new(StringComparer.Ordinal) { ["regexp"] = EmbossRegexpList.ReadValue };

    private static IReadOnlyDictionary<string, EmbossAcdItemReader> ItemReaders(IReadOnlyDictionary<string, EmbossAcdItemReader>? family)
    {
        if (family is null)
            return BaseReaders;
        var readers = new Dictionary<string, EmbossAcdItemReader>(BaseReaders, StringComparer.Ordinal);
        foreach (var (type, reader) in family)
            readers[type] = reader;
        return readers;
    }

    // the written files by the names a listing of the work directory has ("./name" is "name"); of two names of one file the one with text stays
    private static IReadOnlyDictionary<string, string> Listed(IReadOnlyDictionary<string, string> files)
    {
        if (files.Keys.All(name => EmbossOutPath.Listed(name) == name))
            return files;
        var listed = new Dictionary<string, string>(StringComparer.Ordinal);
        foreach (var (name, text) in files)
        {
            string key = EmbossOutPath.Listed(name);
            if (!listed.TryGetValue(key, out string? held) || held.Length == 0)
                listed[key] = text;
        }

        return listed;
    }

    // the lines of the messages that acdSetAll has printed are dropped from what the program prints when it reads the same items again
    private static string Unrepeated(string stderr, IReadOnlyList<string> repeated)
    {
        if (repeated.Count == 0 || stderr.Length == 0)
            return stderr;
        var lines = stderr.Split('\n').ToList();
        foreach (string message in repeated)
        {
            string[] block = message.Split('\n');
            for (int i = 0; i + block.Length < lines.Count; i++)
            {
                if (!block.Select((b, j) => lines[i + j] == b).All(same => same))
                    continue;
                lines.RemoveRange(i, block.Length);
                break;
            }
        }

        return string.Join('\n', lines);
    }

    /// <summary>
    /// The end of <c>acdSetAppl</c>: every command of the attribute <c>external:</c> of the application (commands separated by <c>|</c>, each the first word and a message behind it) must be found (<c>ajSysFileWhich</c>) before
    /// the first item is set or asked for; else the library dies with the name of the command and the message.
    /// </summary>
    // the warning of an application with the attribute obsolete, unless the variable warnobsolete says otherwise (acdWarnObsolete); empty = none
    private static string ObsoleteWarning(string program, AcdFile acd, EmbossAcdArgs parsed, IReadOnlyDictionary<string, string> files, Lazy<EmbossNames> configuration)
    {
        string reason = acd.Application.AttrValueStr("obsolete", "");
        if (AcdValues.HasReference(reason))
            reason = new AcdValues(acd, parsed, AcdFile.Key(program), parsed.NamedValue, files) { Early = acd.Application }.Resolve(acd.Application, reason);
        if (reason.Length == 0 || configuration.Value.ValueOf("warnobsolete") is { } warn && !(warn.Length > 0 && "YyTt1".Contains(warn[0], StringComparison.Ordinal)))
            return "";
        return "Warning: " + EmbossStrFmt.Wrap($"Application {program} is marked as obsolete.\n{reason}", 75) + "\n";
    }

    private static void CheckExternalPrograms(string program, AcdFile? acd, EmbossAcdArgs parsed, IReadOnlyDictionary<string, string> files, EmbossRunEnvironment environment, EmbossNames? names)
    {
        string external = acd is null ? ExternalPrograms.GetValueOrDefault(program, "") : acd.Application.AttrValueStr("external", "");
        if (acd is not null && AcdValues.HasReference(external))
            external = new AcdValues(acd, parsed, AcdFile.Key(program), parsed.NamedValue, files) { Early = acd.Application }.Resolve(acd.Application, external);
        foreach (string command in external.Split('|', StringSplitOptions.RemoveEmptyEntries))
        {
            string[] parts = command.Trim().Split([' ', '\t', '\n', '\r'], 2);
            if (parts[0].Length == 0 || environment.FindsProgram(parts[0], names))
                continue;
            string message = EmbossAcdHelp.WrapLeft(parts.Length > 1 ? parts[1].Trim() : "", 70, 5, 0);
            throw new EmbossAcdDieException([$"Died: {program} uses external program '{parts[0]}' which is not in the PATH or defined as EMBOSS_{parts[0].ToUpperInvariant()}\n{message}"]);
        }
    }

    /// <summary>
    /// <c>-help</c> (<c>acdHelp</c> at the item <c>help</c>): the text of the library to the error stream, status 0. The text of the lines is the prose of the ACD file of the run (<c>acd/&lt;program&gt;.acd</c> and, for the coded texts,
    /// <c>acd/codes.english</c>); a run without it cannot be answered (owner decision O-15: the prose of the installation is not part of the port).
    /// </summary>
    private static EmbossRunResult Help(string program, AcdFile? acd, IReadOnlyDictionary<string, string> files, EmbossAcdArgs parsed, EmbossApplicationQualifiers scan)
    {
        if (acd is null)
            throw new NotSupportedException($"-help of '{program}': the help text is made of the prose of the ACD file of the program ({AcdFile.Key(program)}), third-party text that is not part of the port (owner decision O-15); the files of the run must hold it.");
        // the command line has changed the defaults (acdDef): a qualifier given sets the default of its item, an associated qualifier that of its own
        for (int i = 0; i < acd.List.Count; i++)
        {
            var node = acd.List[i];
            if (node.DefStr is null || !node.IsQtype)
                continue;
            string? given;
            var master = node.Assoc ? acd.List.Skip(i).First(n => !n.Assoc) : node;
            if (node.Assoc && master.Level != AcdLevel.Appl)
                given = parsed.TypedAssoc(master.Name, node.Name, master.PNum);
            else
                given = parsed.Typed(node.Name);                // an item, or a general qualifier (an associated qualifier of the application)
            if (given is null && master.Level == AcdLevel.Appl && node.Name == "auto" && EmbossRunEnvironment.Current.AutoByDefault)
                given = "Y";

            if (given is not null)
                node.DefStr[AcdNode.DefDefault] = given;
        }

        files.TryGetValue("acd/codes.english", out string? codes);
        var values = new AcdValues(acd, parsed, AcdFile.Key(program), parsed.NamedValue, files) { Early = acd.List.First(n => n.Assoc && n.Name == "help") };
        // the warnings of the file and of the expressions come in front of what the library prints behind them
        var output = new StringBuilder();
        string Printed(IEnumerable<string> last)
        {
            string lines = EmbossRunResult.Join(scan.Filter([.. parsed.AcdMessages, .. values.Warnings, .. last]));
            values.Warnings.Clear();
            return lines;
        }

        try
        {
            // -filter sets acdAuto (acdSetQualAppl) before the help is processed
            bool auto = parsed.Bool("auto", EmbossRunEnvironment.Current.AutoByDefault) || parsed.Bool("filter", false);
            EmbossAcdHelp.Render(acd, codes, auto, parsed.Bool("verbose", false), values, scan.Fatal, output, () => Printed([]));
            return new EmbossRunResult("", output.ToString(), 0, new Dictionary<string, string>());
        }
        catch (EmbossAcdDieException e)
        {
            return new EmbossRunResult("", output.Append(Printed(e.Messages)).ToString(), 1, new Dictionary<string, string>());
        }
    }
}
