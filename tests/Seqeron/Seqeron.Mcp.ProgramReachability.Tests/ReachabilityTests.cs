// SPDX-License-Identifier: GPL-3.0-or-later
// Test of the MCP tool surface of the ported programs (Seqeron.Mcp.* servers), GPL-3.0-or-later.
using System.Reflection;
using System.Text.RegularExpressions;
using NUnit.Framework;

namespace Seqeron.Mcp.ProgramReachability.Tests;

/// <summary>
/// B09 WP104 / R15-5: every public entry point of the program classes of the ported programs (Alignment, TCoffee, Last, ClustalW, Kalign, PartialOrderAlignment, Emboss.*) is reached by at least one MCP tool,
/// or is listed in <see cref="ByDesign"/> with a kind and a reason. The reachability is computed from the IL of the tool methods (<see cref="IlCallGraph"/>): the code of the <c>Seqeron.Mcp.*</c> assemblies is
/// followed through helpers, lambdas and state machines, and every method of another assembly that it calls is "reached". A program method counts as an entry point by its name (the overloads of a name are one entry).
/// A new program class or method without a tool therefore fails the first test until a tool is added or a reasoned decision is recorded.
/// </summary>
[TestFixture]
public class ReachabilityTests
{
    private static readonly string[] ProgramAssemblyNames =
    [
        "Seqeron.Genomics.Alignment", "Seqeron.Genomics.TCoffee", "Seqeron.Genomics.Last", "Seqeron.Genomics.ClustalW",
        "Seqeron.Genomics.Kalign", "Seqeron.Genomics.PartialOrderAlignment",
        "Seqeron.Genomics.Emboss.SequenceFormats", "Seqeron.Genomics.Emboss.FeatureTools", "Seqeron.Genomics.Emboss.OpenReadingFrames",
        "Seqeron.Genomics.Emboss.Repeats", "Seqeron.Genomics.Emboss.PairwiseAlignment", "Seqeron.Genomics.Emboss.Motifs", "Seqeron.Genomics.Emboss.ProgressiveAlignment",
    ];

    /// <summary>The program classes: <c>...Program</c>, <c>...Programs</c>, <c>...ProgramRunner</c>, <c>...ProgramBase</c> and the clients of external services.</summary>
    private static readonly Regex ProgramClass = new("Program(s|Runner|Base)?$|Client$", RegexOptions.Compiled | RegexOptions.CultureInvariant);

    private static readonly HashSet<string> ObjectMembers = ["ToString", "Equals", "GetHashCode", "Deconstruct", "PrintMembers", "GetType"];

    internal enum Kind
    {
        /// <summary>A parser / reader / splitter that a program method calls first; the tool of that program method runs it and refuses the same input.</summary>
        Helper,

        /// <summary>A public member of a program class that is only the shared plumbing of the program methods (sequence reading, error construction, table building); it is no behaviour of a program.</summary>
        Plumbing,

        /// <summary>The same program behaviour is reached by a tool through another entry point (the typed request entry of a program that the tool runs through the program-name runner, or the core of a richer entry).</summary>
        Alias,

        /// <summary>A tool would send the caller's data to a third party.</summary>
        Privacy,
    }

    internal sealed record Decision(Kind Kind, string Reason, string[]? CoveredBy = null);

    /// <summary>Entries without a tool, by design (type.method, overloads collapsed). Every entry is checked: it exists, it is not reached (a tool added later makes the entry stale), and an alias names tools that reach a program method of the same assembly.</summary>
    private static readonly Dictionary<string, Decision> ByDesign = new()
    {
        ["MafftDashClient.Run"] = new(Kind.Privacy, "The program sends the sequences to the MAFFT web service (mafft-dash, the --dash option: server side database search): a tool would transmit the caller's sequences to a third party. The privacy rule of this repository (sequences never leave the machine through a tool) forbids it; mafft_command refuses --dash with the program's own message."),

        ["MafftProgram.SplitCommandLine"] = new(Kind.Helper, "Splits a command line string into words as a POSIX shell does. It is no MAFFT behaviour (the script receives words from its shell); mafft_command takes the arguments already split, as every command tool of the servers does."),
        ["Minimap2Program.ReadSequences"] = new(Kind.Helper, "The FASTA / FASTQ reader of the minimap2 program; the minimap2 command tool runs it on the files it is given and refuses the same input."),
        ["ProbConsProgram.Parse"] = new(Kind.Helper, "The option parser that ProbConsProgram.Run calls first (probcons_command); a tool of its own would only echo the parsed options and could not refuse anything that probcons_command does not."),
        ["KalignProgram.Parse"] = new(Kind.Helper, "The option parser that KalignProgram.Run calls first (kalign_command); a tool of its own would only echo the parsed options."),
        ["KalignProgram.ParseType"] = new(Kind.Helper, "Parser of the value of the kalign -type option, called by KalignProgram.Parse; reached through kalign_command."),
        ["PoaProgram.ReadFasta"] = new(Kind.Helper, "The FASTA reader of the poa program (read_fasta); poa_command runs it on its files and refuses the same input."),

        ["EmbossProgramBase.Context"] = new(Kind.Plumbing, "Creates the read context of an EMBOSS program (the program name for the error texts); used inside every program."),
        ["EmbossProgramBase.Open"] = new(Kind.Plumbing, "Opens the sequence input of an EMBOSS program (ACD sequence parameter); used inside every program."),
        ["EmbossProgramBase.OpenInfile"] = new(Kind.Plumbing, "Opens the text input file of an EMBOSS program (ACD infile item: empty name, missing file, directory); used inside the programs that read a data file (profit, prophet)."),
        ["EmbossProgramBase.OutseqOptions"] = new(Kind.Plumbing, "Reads the output sequence qualifiers (-osformat, -osname, -ossingle ... ) of an EMBOSS program in ACD order; used inside the programs that write sequences (checktrans, sixpack, vectorstrip)."),
        ["EmbossProgramBase.OutseqFile"] = new(Kind.Plumbing, "The name of the file an output sequence goes to (-outseq with the extension of the format); used inside the programs that write sequences."),
        ["EmbossProgramBase.SeqFileName"] = new(Kind.Plumbing, "The default file name of an output sequence (the base name of the input and the extension of the format); used inside the programs that write sequences."),
        ["EmbossProgramBase.LogResult"] = new(Kind.Plumbing, "Assembles the result (standard output, files, messages) of a program from its interleaved output log; used inside the programs that write to standard output and files in turn."),
        ["EmbossProgramBase.ComposeMessages"] = new(Kind.Plumbing, "Puts the warnings of the items of the command line (range warnings, invalid ACD expressions) between the messages of a library call that took the command line as text; used inside the command-line runners of the feature programs."),
        ["EmbossProgramBase.Died"] = new(Kind.Plumbing, "Builds the 'died' result (the EMBOSS fatal message and exit code) of a program; used inside every program."),
        ["EmbossProgramBase.Fatal"] = new(Kind.Plumbing, "Builds the fatal-error result of a program; used inside every program."),
        ["EmbossProgramBase.SubS"] = new(Kind.Plumbing, "The substring helper with the EMBOSS (1-based, inclusive) rule; used inside the programs."),
        ["EmbossProgramBase.NewSeq"] = new(Kind.Plumbing, "Constructs a sequence object of the program's output; used inside the programs."),
        ["EmbossProgramBase.SeqType"] = new(Kind.Plumbing, "Sets the sequence type of an output sequence; used inside the programs."),
        ["EmbossProgramBase.AssignSeq"] = new(Kind.Plumbing, "Assigns the residues of an output sequence; used inside the programs."),
        ["EmbossProgramBase.Ranges"] = new(Kind.Plumbing, "Parses an ACD range item (ajRangeNewString, with @file of the run) and gives the messages of the library for a bad one; used inside sixpack and showseq."),
        ["EmbossProgramBase.DefaultOutfile"] = new(Kind.Plumbing, "The default name of an output file (acdOutFilename); used inside the programs that write a report."),
        ["EmbossProgramBase.OutfileResult"] = new(Kind.Plumbing, "Builds the result of a program that writes one output file (stdout or a named file); used inside the programs."),
        ["EmbossProgramBase.ReportOutfile"] = new(Kind.Plumbing, "The ACD outfile item of a report program (name, -odirectory, the error for a missing directory); used inside the programs that write a report."),
        ["EmbossProgramBase.FmtWrap"] = new(Kind.Plumbing, "ajStrFmtWrap, the text wrapper of the descriptions; used inside sixpack and showseq."),
        ["EmbossProgramBase.FileKey"] = new(Kind.Plumbing, "The name in the work directory of the file an output item opened (no empty or '.' component), null for stdout, stderr and /dev/*; used inside the programs that write files (B09 WP112l)."),
        ["EmbossProgramBase.OpenedFiles"] = new(Kind.Plumbing, "The empty files that exist after a program died (the outputs the ACD had opened); used inside the programs that write files (B09 WP112l)."),
        ["EmbossProgramBase.TextOutcome"] = new(Kind.Plumbing, "Builds the result of a program that wrote one text to its output (standard output, standard error, /dev/null or a file); used inside the programs (B09 WP112l)."),
        ["EmbossProgramBase.Truncated"] = new(Kind.Plumbing, "The files of a run after the ACD truncated the output file (an output that is a data file the program reads later); used inside the programs that read a data file (B09 WP112l)."),
        ["EmbossSequencePrograms.OutfileKey"] = new(Kind.Plumbing, "The name a listing of the work directory shows for an output path (no empty or '.' component, '..' goes up); used inside the programs that write files (B09 WP112l)."),
        ["EmbossSeqretPrograms.TryNext"] = new(Kind.Plumbing, "Reads the next sequence of an input set (the seqall loop of the programs); used inside the programs."),
        ["EmbossSeqretPrograms.Died"] = new(Kind.Plumbing, "Builds the 'died' output of the seqret family; used inside the programs."),
        ["EmbossSeqretPrograms.WriteFasta"] = new(Kind.Plumbing, "Writes one sequence as FASTA with the seqret rules (the output step of the programs)."),
        ["EmbossSequencePrograms.UsaOf"] = new(Kind.Plumbing, "The USA text of a sequence for the headers of the program outputs."),
        ["EmbossSequencePrograms.ReadLines"] = new(Kind.Plumbing, "Splits a data file into lines with the EMBOSS line rules (used by the programs that read list files)."),
        ["EmbossSequencePrograms.AssignUpper"] = new(Kind.Plumbing, "Assigns an upper-cased residue string to a sequence object (output step of the programs)."),
        ["EmbossReportPrograms.Int"] = new(Kind.Plumbing, "Formats an integer for the report tables of the feature programs."),
        ["EmbossReportPrograms.Bool"] = new(Kind.Plumbing, "Formats a boolean (Yes / No) for the report tables."),
        ["EmbossReportPrograms.Prepare"] = new(Kind.Plumbing, "Prepares the report set-up (format, header, footer) of a feature program; the first step of every report program."),
        ["EmbossReportPrograms.Usa"] = new(Kind.Plumbing, "The USA text of an input sequence with its qualifiers, for the report header."),
        ["EmbossReportPrograms.UsaRange"] = new(Kind.Plumbing, "The USA range suffix of the sequence qualifiers, for the report header."),
        ["EmbossReportPrograms.Range"] = new(Kind.Plumbing, "The begin / end of a sequence view, for the report."),
        ["EmbossReportPrograms.Position"] = new(Kind.Plumbing, "The EMBOSS position rule (negative = from the end, unset), for the report."),
        ["EmbossReportPrograms.ReportSequence"] = new(Kind.Plumbing, "Builds the report-sequence record of an input sequence."),
        ["EmbossReportPrograms.Finish"] = new(Kind.Plumbing, "Writes the finished report set of a feature program (the last step of every report program)."),
        ["EmbossPairwisePrograms.SimilaritySubHeader"] = new(Kind.Plumbing, "The Longest_Identity / Similarity lines of the needleall report; reached through needleall_align (the -brief false option)."),
        ["EmbossPairwisePrograms.MinimalMatchSet"] = new(Kind.Plumbing, "The word-match reduction step of megamerger; reached through megamerger."),
        ["EmbossPairwisePrograms.LocalTopNSimCore"] = new(Kind.Plumbing, "The SIM core of the top-N local alignment (called by LocalAlignTopN with the scoring objects); reached through matcher_align and matcher_program."),

        ["EmbossPairwisePrograms.Diffseq"] = new(Kind.Alias, "The core of diffseq on two plain sequence strings; the program entry that the tool runs is EmbossDiffseqPrograms.Run (files, qualifiers, output formats), which calls this core.", ["diffseq"]),
        ["EmbossRepeatPrograms.Wordmatch"] = new(Kind.Alias, "The core of wordmatch on pattern and query lists; the program entry that the tool runs is the Run of the wordmatch program (files, qualifiers, output formats), which calls this core.", ["wordmatch"]),
        ["EmbossGetorfProgram.Run"] = new(Kind.Alias, "The typed-request entry of getorf; the getorf tool runs the program through the program-name runner (EmbossOrfProgramRunner.Run('getorf', arguments, files)), which reaches the same program with the command-line parsing of the program.", ["getorf"]),
        ["ClustalWProgram.Execute"] = new(Kind.Alias, "The program run with the streams of the program (standard output, standard error, exit code): the tree commands -TREE / -BOOTSTRAP through clustalw_command (which runs ClustalWProgram.Run, which delegates those commands to Execute and returns the standard output and the error lines; a non-zero exit code is a tool error), and the alignment commands with their progress text, which the EMBOSS program emma (tool emma, through EmbossProgressiveAlignmentProgramRunner) prints as part of its standard output.", ["clustalw_command"]),
        ["EmbossMotifPrograms.FindKnownMotifs"] = new(Kind.Alias, "The plain-string forward-strand search of a motif set; the tool find_known_motifs runs the richer EmbossMotifPrograms.FindKnownMotifHits (both strands, IUPAC, mismatches) on the same data.", ["find_known_motifs"]),
    };

    private static readonly Lazy<Model> Shared = new(Build);

    private sealed record Model(
        Dictionary<string, Assembly> ProgramAssemblies,
        Dictionary<string, (Assembly Assembly, Type Type)> EntryTypes,
        HashSet<string> Entries,
        Dictionary<string, List<MethodBase>> ToolMethods,
        Dictionary<string, (HashSet<MethodBase> Methods, HashSet<string> Strings)> PerTool,
        HashSet<string> ReachedKeys);

    private static Assembly LoadByName(string name) =>
        AppDomain.CurrentDomain.GetAssemblies().FirstOrDefault(a => a.GetName().Name == name)
        ?? Assembly.Load(AssemblyName.GetAssemblyName(Path.Combine(AppContext.BaseDirectory, name + ".dll")));

    private static bool IsMcpCode(Assembly a) => a.GetName().Name!.StartsWith("Seqeron.Mcp.", StringComparison.Ordinal);

    private static string Key(MethodBase m) => m.DeclaringType!.Name + "." + m.Name;

    private static Model Build()
    {
        var programAssemblies = ProgramAssemblyNames.ToDictionary(n => n, LoadByName);
        var mcpAssemblies = Directory.EnumerateFiles(AppContext.BaseDirectory, "Seqeron.Mcp.*.dll")
            .Select(f => Path.GetFileNameWithoutExtension(f))
            .Where(n => !n.Contains("Tests", StringComparison.Ordinal))
            .Select(LoadByName).ToList();

        var toolMethods = new Dictionary<string, List<MethodBase>>(StringComparer.Ordinal);
        foreach (var t in mcpAssemblies.SelectMany(a => a.GetTypes()))
        {
            if (!t.GetCustomAttributes().Any(x => x.GetType().Name == "McpServerToolTypeAttribute"))
                continue;
            foreach (var m in t.GetMethods(BindingFlags.Public | BindingFlags.Static | BindingFlags.Instance | BindingFlags.DeclaredOnly))
            {
                var attr = m.GetCustomAttributes().FirstOrDefault(x => x.GetType().Name == "McpServerToolAttribute");
                if (attr is null)
                    continue;
                string name = (string?)attr.GetType().GetProperty("Name")!.GetValue(attr) ?? m.Name;
                // a few non-program tool names exist in two servers (detect_rearrangements, can_pair, ...): the name then stands for both methods
                if (!toolMethods.TryGetValue(name, out var list))
                    toolMethods[name] = list = [];
                list.Add(m);
            }
        }

        var entryTypes = new Dictionary<string, (Assembly, Type)>();
        var entries = new HashSet<string>(StringComparer.Ordinal);
        foreach (var (_, assembly) in programAssemblies)
        {
            foreach (var t in assembly.GetExportedTypes())
            {
                if (t.IsInterface || t.IsEnum || t.IsGenericTypeDefinition && t.IsNested || !ProgramClass.IsMatch(t.Name))
                    continue;
                entryTypes[t.FullName!] = (assembly, t);
                foreach (var m in t.GetMethods(BindingFlags.Public | BindingFlags.Static | BindingFlags.Instance | BindingFlags.DeclaredOnly))
                {
                    if (!m.IsSpecialName && !ObjectMembers.Contains(m.Name))
                        entries.Add(Key(m));
                }
            }
        }

        var perTool = toolMethods.ToDictionary(kv => kv.Key, kv => IlCallGraph.Reach(kv.Value, IsMcpCode));
        var reachedKeys = new HashSet<string>(StringComparer.Ordinal);
        foreach (var (methods, _) in perTool.Values)
        {
            foreach (var m in methods)
                reachedKeys.Add(Key(m));
        }

        return new Model(programAssemblies, entryTypes, entries, toolMethods, perTool, reachedKeys);
    }

    [Test]
    public void ProgramClassDiscovery_FindsTheKnownProgramClasses()
    {
        var model = Shared.Value;
        string[] anchors =
        [
            "MafftProgram.Run", "MafftDashClient.Run", "Minimap2Program.Run", "ContrafoldProgram.PredictStructure", "ContrafoldProgram.PredictPosteriors",
            "LastPrograms.Run", "ClustalWProgram.Run", "KalignProgram.Run", "PoaProgram.Run", "ProbConsProgram.Run",
            "EmbossPairwisePrograms.MatcherProgram", "EmbossPairwisePrograms.NeedleProgram", "EmbossProgramBase.Open",
        ];
        Assert.That(model.Entries, Is.SupersetOf(anchors), "the discovery of the program classes lost a known entry point");
        Assert.That(model.Entries.Count, Is.GreaterThan(80));
        Assert.That(model.ToolMethods.Count, Is.GreaterThan(700), "the tool discovery lost tools");
    }

    [Test]
    public void EveryProgramEntryPoint_IsReachedByAToolOrDecidedByDesign()
    {
        var model = Shared.Value;
        var open = model.Entries.Where(e => !model.ReachedKeys.Contains(e) && !ByDesign.ContainsKey(e)).Order().ToList();
        Assert.That(open, Is.Empty, "program entry points without a tool and without a reasoned 'no tool by design' entry:\n" + string.Join("\n", open));
    }

    [Test]
    public void ByDesignEntries_AreReal_NotReached_AndReasoned()
    {
        var model = Shared.Value;
        foreach (var (key, d) in ByDesign)
        {
            Assert.That(model.Entries, Does.Contain(key), key + ": no such program entry point (renamed or removed: delete the decision)");
            Assert.That(model.ReachedKeys, Does.Not.Contain(key), key + ": a tool reaches it now (stale decision: delete it)");
            Assert.That(d.Reason.Length, Is.GreaterThan(30), key + ": the reason is missing");
            if (d.Kind == Kind.Alias)
                Assert.That(d.CoveredBy, Is.Not.Null.And.Not.Empty, key + ": an alias names the tools that cover it");
            else
                Assert.That(d.CoveredBy, Is.Null, key);
        }
    }

    [Test]
    public void AliasEntries_AreCoveredByToolsThatReachAProgramEntryOfTheSameAssembly()
    {
        var model = Shared.Value;
        foreach (var (key, d) in ByDesign.Where(kv => kv.Value.Kind == Kind.Alias))
        {
            var assembly = model.EntryTypes.Values.First(v => v.Type.Name == key.Split('.')[0]).Assembly;
            foreach (var tool in d.CoveredBy!)
            {
                Assert.That(model.PerTool.ContainsKey(tool), Is.True, key + ": no tool " + tool);
                var reached = model.PerTool[tool].Methods;
                Assert.That(reached.Any(m => m.DeclaringType!.Assembly == assembly && model.Entries.Contains(Key(m))), Is.True,
                    key + ": the tool " + tool + " reaches no program method of " + assembly.GetName().Name);
            }
        }
    }

    [Test]
    public void MafftDashClient_IsReachedByNoTool_ByThePrivacyRule()
    {
        var model = Shared.Value;
        Assert.That(ByDesign["MafftDashClient.Run"].Kind, Is.EqualTo(Kind.Privacy));
        var offenders = model.PerTool.Where(kv => kv.Value.Methods.Any(m => m.DeclaringType!.Name == "MafftDashClient")).Select(kv => kv.Key).ToList();
        Assert.That(offenders, Is.Empty, "a tool reaches the client that sends sequences to the MAFFT web service");
    }

    [Test]
    public void EmbossRunners_EveryProgramName_IsRunByATool()
    {
        var model = Shared.Value;
        var runners = model.ProgramAssemblies.Values.SelectMany(a => a.GetExportedTypes())
            .Where(t => t.IsAbstract && t.IsSealed && t.GetProperty("ProgramNames", BindingFlags.Public | BindingFlags.Static) is not null).ToList();
        Assert.That(runners.Select(r => r.Name), Is.SupersetOf(new[] { "EmbossProgramRunner", "EmbossMotifProgramRunner", "EmbossOrfProgramRunner", "EmbossPairwiseProgramRunner" }));
        var missing = new List<string>();
        int names = 0;
        foreach (var runner in runners)
        {
            var programNames = (IEnumerable<string>)runner.GetProperty("ProgramNames", BindingFlags.Public | BindingFlags.Static)!.GetValue(null)!;
            foreach (var name in programNames)
            {
                names++;
                bool run = model.PerTool.Values.Any(r => r.Strings.Contains(name) && r.Methods.Any(m => m.DeclaringType == runner && m.Name == "Run"));
                if (!run)
                    missing.Add(runner.Name + " " + name);
            }
        }

        Assert.That(names, Is.GreaterThan(40));
        Assert.That(missing, Is.Empty, "program names of an Emboss runner that no tool runs (a tool reaching the runner's Run with the name literal):\n" + string.Join("\n", missing));
    }

    [Test]
    public void NewTools_ReachTheProgramsTheyWrap()
    {
        var model = Shared.Value;
        Assert.That(model.PerTool["contrafold_predict"].Methods.Select(Key), Is.SupersetOf(new[] { "ContrafoldProgram.PredictStructure", "ContrafoldProgram.PredictPosteriors" }));
        foreach (var tool in new[] { "lastdb", "lastal" })
        {
            Assert.That(model.PerTool[tool].Methods.Select(Key), Does.Contain("LastPrograms.Run"), tool);
            Assert.That(model.PerTool[tool].Strings, Does.Contain("/opt/last/bin/").Or.Contain(tool), tool);
        }

        Assert.That(model.PerTool["matcher_program"].Methods.Select(Key), Does.Contain("EmbossPairwisePrograms.MatcherProgram"));
        Assert.That(model.PerTool["mafft_command"].Methods.Select(Key), Does.Contain("MafftProgram.Run"));
    }
}
