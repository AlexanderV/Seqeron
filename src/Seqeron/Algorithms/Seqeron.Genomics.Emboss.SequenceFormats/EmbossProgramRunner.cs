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

    /// <summary>Runs <paramref name="program"/> of the table <paramref name="programs"/> (the programs of one assembly: the other assemblies of the port keep the programs of their own area in tables of their own) as <see cref="Run(string, IReadOnlyList{string}, IReadOnlyDictionary{string, string}, EmbossRunEnvironment)"/>.</summary>
    public static EmbossRunResult Run(IReadOnlyDictionary<string, Func<EmbossAcdArgs, IReadOnlyDictionary<string, string>, EmbossRunResult>> programs, string program, IReadOnlyList<string> args, IReadOnlyDictionary<string, string> files, EmbossRunEnvironment environment)
    {
        ArgumentNullException.ThrowIfNull(programs);
        ArgumentNullException.ThrowIfNull(program);
        ArgumentNullException.ThrowIfNull(environment);
        ArgumentNullException.ThrowIfNull(args);
        ArgumentNullException.ThrowIfNull(files);
        if (!programs.TryGetValue(program, out var run))
            throw new ArgumentException($"The EMBOSS program '{program}' is not ported.", nameof(program));
        using var scope = EmbossRunEnvironment.Enter(environment);
        var configuration = new Lazy<EmbossNames>(() => EmbossConfigurationFiles.Read(files, environment, ValidatingPrograms.Contains(program)));
        // ajNamInit (embInit, before the ACD library): a run that has configuration files of its own reads them first; their messages come in front of everything, whatever the flags of the command line, and their errors stop the program
        // (B09 WP112x: every program, not only those that ask for a database or an external command)
        EmbossNames? names = HasConfigurationFiles(files, environment) || ValidatingPrograms.Contains(program) ? configuration.Value : null;
        string configurationMessages = names is null ? "" : EmbossRunResult.Join(names.Messages);
        if (names is { ErrorCount: > 0 })
            return new EmbossRunResult("", configurationMessages + "Died: Error(s) in configuration files\n", 1, new Dictionary<string, string>());
        var result = RunConfigured(program, args, files, environment, run, configuration, names);
        return configurationMessages.Length > 0 ? result with { Stderr = configurationMessages + result.Stderr } : result;
    }

    // showdb: ajNamSetControl("namvalid") before embInit, every definition is validated as it is read
    private static readonly string[] ValidatingPrograms = ["showdb"];

    // the applications whose ACD file has the attribute external: (the command the library looks for before it sets the first item); a run that holds the ACD file takes the attribute of that file
    private static readonly Dictionary<string, string> ExternalPrograms = new(StringComparer.Ordinal) { ["emma"] = "clustalw" };

    private static bool HasConfigurationFiles(IReadOnlyDictionary<string, string> files, EmbossRunEnvironment environment) =>
        files.ContainsKey(".embossrc") || (environment.RcDirectory is { } dir && files.ContainsKey(dir.TrimEnd('/') + "/.embossrc"));

    private static EmbossRunResult RunConfigured(string program, IReadOnlyList<string> args, IReadOnlyDictionary<string, string> files, EmbossRunEnvironment environment,
        Func<EmbossAcdArgs, IReadOnlyDictionary<string, string>, EmbossRunResult> run, Lazy<EmbossNames> configuration, EmbossNames? names)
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
                acd = AcdFile.Parse(program, acdText, AcdFile.Key(program), name => configuration.Value.ValueOf(name));
            }
            catch (EmbossAcdFileException e)
            {
                return new EmbossRunResult("", EmbossRunResult.Join(scan.Filter(e.Messages)), 1, new Dictionary<string, string>());          // a message is printed or dropped as a whole
            }

            fileScope = EmbossAcdProfiles.UseFile(AcdProfile.Parse(program, acd.ProfileTable()));
        }

        using var fileScopeHolder = fileScope;
        var result = RunParsed(program, args, files, environment, run, scan, configuration, names, acd);
        // acdProcess (the functions of the flags it reads) and the parser warn before the command line is looked at
        return acd is { Warnings.Count: > 0 } ? result with { Stderr = EmbossRunResult.Join(scan.Filter(acd.Warnings)) + result.Stderr } : result;
    }

    private static EmbossRunResult RunParsed(string program, IReadOnlyList<string> args, IReadOnlyDictionary<string, string> files, EmbossRunEnvironment environment,
        Func<EmbossAcdArgs, IReadOnlyDictionary<string, string>, EmbossRunResult> run, EmbossApplicationQualifiers scan, Lazy<EmbossNames> configuration, EmbossNames? names, AcdFile? acd)
    {
        string doc = "";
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
        parsed.NamedValues = name => configuration.Value.ValueOf(name);
        parsed.FileOfRun = acd;
        if (acd is not null)
        {
            var fileValues = new AcdValues(acd, parsed, AcdFile.Key(program), parsed.NamedValue, files);
            parsed.FileDefault = fileValues.FileDefault;
            parsed.FileOutput = item => EmbossAcdPrompts.OutputDefault(acd, parsed, fileValues, item);
            fileValues.Auto = true;                                     // a run without -auto: the runner names the prompt in the death message
            parsed.FileItem = fileValues.ReadItem;
        }
        try
        {
            // acdSetAll sets the general qualifiers first, in the order of the list (auto stdout filter options debug verbose help warning error fatal die version): a variable reference in the value is resolved and the value must be a Y/N (B09 WP112n, F460)
            foreach (var general in EmbossAcdProfiles.Get(program).List.Where(i => i.General))
            {
                bool value = parsed.Bool(general.Name, general.Name == "auto" && environment.AutoByDefault);
                if (general.Name == "help" && value)
                    return Help(program, acd, files, parsed, scan);
            }

            parsed.ResolveReferences();
            app = scan.Resolve(parsed);
            if (app.Debug)
                throw new NotSupportedException("-debug (the debug trace) is not ported (B09 WP112l, F458: BLOCKED with proof, row R15-12s).");
            autoRun = parsed.Bool("auto", environment.AutoByDefault);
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

                CheckExternalPrograms(program, acd, parsed, files, environment, names);
                var prompted = EmbossAcdPrompts.Run(acd, parsed, files, parsed.Bool("options", false), environment.Stdin, doc);
                if (prompted is not null)
                    return prompted;
            }

            else
            {
                CheckExternalPrograms(program, acd, parsed, files, environment, names);
            }

            parsed.SetApplicationDefaults(parsed.Bool("stdout", false), parsed.Bool("filter", false));
        }
        catch (EmbossAcdDieException e)
        {
            // the documentation line of a run without -auto has been printed when the item of the application is set
            return new EmbossRunResult("", doc + EmbossRunResult.Join(scan.Filter([.. parsed.AcdMessages, .. e.Messages])), 1, new Dictionary<string, string>());
        }

        EmbossRunResult result;
        EmbossAcdArgs.CurrentRun = parsed;
        try
        {
            result = run(parsed, files);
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
        catch (EmbossAcdDieException e)
        {
            // a value that the program did not catch itself: the messages of the library, then the death message
            result = new EmbossRunResult("", EmbossRunResult.Join([.. parsed.PrintedMessages, .. e.Messages]), 1, new Dictionary<string, string>());
        }
        finally
        {
            EmbossAcdArgs.CurrentRun = null;
        }

        if (result.ExitCode != 0 && parsed.OpenedOutputs.Count > 0 && parsed.OpenedOutputs.Any(f => !result.Files.ContainsKey(f)))
        {
            // the outputs that the items opened before the program stopped exist (empty)
            var files2 = new Dictionary<string, string>(result.Files);
            foreach (string f in parsed.OpenedOutputs)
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
        if (!autoRun)
        {
            // acdBadVal: without -auto the value of an item that is not prompted is "Bad value for '-x' and no prompt"
            result = result with { Stderr = System.Text.RegularExpressions.Regex.Replace(result.Stderr, @"(terminated: Bad value for '-[^']*') with -auto defined", "$1 and no prompt") };
        }

        return doc.Length > 0 ? result with { Stderr = doc + result.Stderr } : result;
    }

    /// <summary>
    /// The end of <c>acdSetAppl</c>: every command of the attribute <c>external:</c> of the application (commands separated by <c>|</c>, each the first word and a message behind it) must be found (<c>ajSysFileWhich</c>) before
    /// the first item is set or asked for; else the library dies with the name of the command and the message.
    /// </summary>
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
