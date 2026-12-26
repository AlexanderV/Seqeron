// SPDX-License-Identifier: LGPL-3.0-or-later
// Derived from ClustalW 2.1 (http://www.clustal.org/), Copyright (C) Des Higgins, Julie Thompson, Toby Gibson; LGPL-3.0-or-later.
// Part of Seqeron.Genomics.ClustalW, licensed under the GNU Lesser General Public License, version 3 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.ClustalW;

using Seqeron.Genomics.Alignment;

/// <summary>A run of the program as a process: what it printed to the output stream and to the error stream, its exit status, and the files it wrote.</summary>
/// <param name="Stdout">Standard output.</param>
/// <param name="Stderr">Standard error.</param>
/// <param name="ExitCode">The exit status (0, 1 for a refused command line, 255 for a refused input file).</param>
/// <param name="Files">The files the run wrote, by name (a statistics file is the given text with the new lines appended).</param>
public sealed record ClustalWExecution(string Stdout, string Stderr, int ExitCode, IReadOnlyDictionary<string, string> Files)
{
    /// <summary>The exception that stands for a refusal of the program (see <see cref="ClustalWProgram.Run"/>); null when the run was not refused.</summary>
    internal Exception? Refusal { get; init; }
}

public static partial class ClustalWProgram
{
    private const string Banner = "\n\n\n CLUSTAL 2.1 Multiple Sequence Alignments\n\n\n";

    /// <summary>
    /// Runs a ClustalW command line as the program runs it and returns everything the process produces (<see cref="ClustalWExecution"/>): the banner, the messages of the input reader, the messages of
    /// <c>-TYPE</c> / <c>-SEED</c>, the warnings and the "file created" lines, the exit status and the files. Implemented for the commands <c>-TREE</c>, <c>-BOOTSTRAP</c> (with <c>-OUTPUTTREE</c>, <c>-KIMURA</c>, <c>-TOSSGAPS</c>,
    /// <c>-PIM</c>, <c>-SEED</c>, <c>-BOOTLABELS</c>, <c>-STATS</c>, <c>-QUIET</c>) <c>-CONVERT</c>, and the alignment commands (<c>-ALIGN</c>, <c>-NEWTREE</c>, <c>-USETREE</c>, <c>-QUICKTREE</c>, <c>-ITERATION</c>, <c>-PROFILE</c>, <c>-SEQUENCES</c>) with the progress text of the program (sequence list, pairwise scores, guide tree and group lines, "Alignment Score", "file created"); <see cref="Run"/> is the same run with the refusals of the program as exceptions.
    /// </summary>
    /// <param name="arguments">The arguments, as on the command line.</param>
    /// <param name="files">The files the line names (and any file the program would append to): name to text.</param>
    /// <param name="timeOfRun">The local time the statistics file (<c>-STATS</c>) records for the run; null = now.</param>
    /// <exception cref="NotSupportedException">The input is not in <paramref name="files"/> in a form the command needs, or the program's behaviour is undefined on it.</exception>
    public static ClustalWExecution Execute(IReadOnlyList<string> arguments, IReadOnlyDictionary<string, string> files, DateTime? timeOfRun = null)
    {
        ArgumentNullException.ThrowIfNull(arguments);
        ArgumentNullException.ThrowIfNull(files);
        var staged = ClustalWCommandLine.ParseStaged(arguments, files);
        var process = new ClustalWProcess(files, staged.InFile ?? "", staged.Quiet);
        process.Out.Append(Banner);
        int code = ExecuteCore(staged, process, arguments, files, timeOfRun ?? DateTime.Now);
        return new ClustalWExecution(process.Out.ToString(), process.Err.ToString(), code, process.Written) { Refusal = process.Refusal };
    }

    private static int ExecuteCore(ClustalWStagedParse staged, ClustalWProcess p, IReadOnlyList<string> arguments, IReadOnlyDictionary<string, string> files, DateTime time)
    {
        var stats = new StringBuilder();
        // checkParam: the syntax of the line comes before everything
        if (staged.ErrorText != null && staged.ErrorText.StartsWith("Error: ", StringComparison.Ordinal))
        {
            p.Err.Append(staged.ErrorText);
            return 1;
        }

        var cmd = staged.Command;
        if (staged.TypeAnnouncement != null)
            p.Out.Append(staged.TypeAnnouncement);
        if (cmd != null)
        {
            for (int i = 0; i < cmd.PreReadMessageCount; i++)
                p.Err.Append(cmd.Messages[i]);
        }
        else if (staged.PartialPreRead is { Count: > 0 })
        {
            foreach (string m in staged.PartialPreRead)
                p.Err.Append(m);
        }
        else if (staged.TypeMessage != null)
        {
            p.Err.Append(staged.TypeMessage);
        }

        if (staged.ErrorText != null && staged.ErrorBeforeRead)
        {
            p.Err.Append(staged.ErrorText);
            return 1;
        }

        // Clustal::commandLineReadSeq
        ClustalWTreeAlignment? alignment = null;
        ClustalWInputFile? inputFile = null;
        if (staged.InFile != null)
        {
            if (!files.TryGetValue(staged.InFile, out var text))
            {
                p.Refusal = new ArgumentException($"Cannot open sequence file [{staged.InFile}]: its text is not among the files given.", "files");
                p.Err.Append("\n\nERROR: Cannot open input file. No alignment!\n\n\n");
                return 255;
            }

            ClustalWInputFile input;
            try
            {
                input = ClustalWInputReader.Read(text, 0, 0, staged.Type == ClustalWSequenceType.Dna);
            }
            catch (ClustalWInputException e)
            {
                p.Refusal = e;
                if (e.Format.Length > 0 && !p.Quiet)
                    p.Out.Append("Sequence format is ").Append(e.Format).Append('\n');
                p.Err.Append(e.StderrText);
                return 255;
            }

            if (!p.Quiet)
                p.Out.Append("Sequence format is ").Append(input.Format).Append('\n');
            p.Err.Append(input.Stderr);
            inputFile = input;
            bool dna = IsDna(input, staged.Type);
            alignment = new ClustalWTreeAlignment(input.Sequences, dna);
            if (!p.Quiet)
            {
                string unit = dna ? "bp" : "aa";
                for (int i = 1; i <= alignment.Count; i++)
                    p.Out.Append("Sequence ").Append(i.ToString(CultureInfo.InvariantCulture)).Append(": ").Append(alignment.Names[i].PadRight(alignment.MaxNames)).Append(alignment.Length(i).ToString(CultureInfo.InvariantCulture).PadLeft(6)).Append(' ').Append(unit).Append('\n');
            }
        }

        if (cmd == null)
        {
            WriteSideFiles(staged, p);
            // setOptionalParam, then the profile files, then the verbs: an error of the verbs follows the transcript of the profiles
            // the k-tuple warnings are those of the sequence type in force, as in a line without an error
            foreach (string m in ClustalWCommandLine.ForType(staged.PartialMessages ?? [], inputFile != null ? IsDna(inputFile, staged.Type) : staged.Type == ClustalWSequenceType.Dna))
                p.Err.Append(m);
            if (staged.ProfilesBeforeError is { } profiles && ReadProfiles(p, files, staged.Type, profiles.Profile1, profiles.Profile2, out _, out _) != 0)
                return 2;
            foreach (string m in staged.PartialOutput ?? [])
                p.Out.Append(m);
            p.Err.Append(staged.ErrorText);
            return 1;
        }

        WriteSideFiles(staged, p);
        // setOptionalParam runs after the input file is read: the k-tuple is checked against the limit of the type in force then
        bool optionDna = inputFile != null ? IsDna(inputFile, staged.Type) : staged.Type == ClustalWSequenceType.Dna;
        foreach (string m in cmd.MessagesFor(optionDna).Skip(cmd.PreReadMessageCount))
            p.Err.Append(m);
        foreach (string m in cmd.OutputMessages ?? [])
            p.Out.Append(m);

        switch (cmd.Verb)
        {
            case ClustalWVerb.Tree:
                if (alignment == null)
                    throw new NotSupportedException("-TREE needs an input file.");
                ClustalWTreeCommands.Tree(p, alignment, cmd.Tree);
                break;
            case ClustalWVerb.Bootstrap:
                if (alignment == null)
                    throw new NotSupportedException("-BOOTSTRAP needs an input file.");
                ClustalWTreeCommands.Bootstrap(p, alignment, cmd.Tree);
                break;
            case ClustalWVerb.Convert:
                ConvertToOutput(cmd, p, inputFile ?? throw new NotSupportedException("-CONVERT needs an input file."), staged.InFile!, staged.Type);
                break;
            default:
            {
                int code = ExecuteAlignment(cmd, staged, p, inputFile, files, time, stats, out bool exited);
                if (exited || code != 0)
                    return code;
                break;
            }
        }

        p.Out.Append('\n');
        if (cmd.StatsFile != null)
            AppendStatsLines(p, cmd.StatsFile, arguments, files, stats.ToString());
        return 0;
    }

    // setOptionalParam reads a matrix series: SubMatrix::printInFormat leaves matrix.out and temp.out in the working directory
    private static void WriteSideFiles(ClustalWStagedParse staged, ClustalWProcess p)
    {
        foreach (var file in staged.SideFiles ?? new Dictionary<string, string>())
        {
            p.Files[file.Key] = file.Value;
            p.Written[file.Key] = file.Value;
        }
    }

    // the type the program ends up with (FileReader::checkInfile / readSeqs): the format's own statement (MSF !!NA_ / !!AA_, GDE # / %) overwrites the flag even of an explicit -TYPE;
    // without -TYPE the second sequence decides (Sequence::checkDNAFlag), else what the format said
    private static bool IsDna(ClustalWInputFile input, ClustalWSequenceType? explicitType, bool? previousFlag = null)
    {
        bool flag = previousFlag ?? explicitType == ClustalWSequenceType.Dna;   // the global flag: -TYPE sets it once, every file read before may have overwritten it
        if (input.DnaFromFormat != null)
            flag = input.DnaFromFormat.Value;
        if (explicitType == null && input.Sequences.Count >= 2)
            flag = ClustalWAligner.GuessClustalWSequenceType(input.Sequences.Select(s => s.Residues)) == ClustalWSequenceType.Dna;
        return flag;
    }

    // Stats::logCmdLine: the arguments that do not contain -infile=, -outfile=, -stats= or -align (substring, case sensitive), appended to the file
    private static void AppendStatsLines(ClustalWProcess p, string statsFile, IReadOnlyList<string> arguments, IReadOnlyDictionary<string, string> files, string logged = "")
    {
        string text = StatsCommandLine((files.TryGetValue(statsFile, out var old) ? old : "") + logged, arguments);
        p.Files[statsFile] = text;
        p.Written[statsFile] = text;
    }

    /// <summary><c>Stats::logCmdLine</c> (called by <c>main</c> after the command ran): the arguments that do not contain <c>-infile=</c>, <c>-outfile=</c>, <c>-stats=</c> or <c>-align</c> (a case-sensitive substring test) are appended.</summary>
    internal static string StatsCommandLine(string existing, IReadOnlyList<string> arguments)
    {
        var sb = new StringBuilder(existing);
        foreach (string a in arguments)
        {
            if (!a.Contains("-infile=", StringComparison.Ordinal) && !a.Contains("-outfile=", StringComparison.Ordinal) && !a.Contains("-stats=", StringComparison.Ordinal) && !a.Contains("-align", StringComparison.Ordinal))
                sb.Append("cmdline non-default arg: ").Append(a).Append('\n');
        }

        return sb.ToString();
    }

    /// <summary><c>Stats::logInputSeqStats</c> (the unaligned input, called by <c>Clustal::align</c> before the pairwise stage). <paramref name="time"/> is the local time of the run (<c>asctime</c>).</summary>
    internal static string StatsInput(string seqName, bool dna, IReadOnlyList<ClustalWSequence> sequences, DateTime time)
    {
        var lengths = sequences.Select(s => (double)s.Residues.Length).ToList();
        int longest = sequences.Count == 0 ? 0 : sequences.Max(s => s.Residues.Length);
        int shortest = longest;
        foreach (var s in sequences)
            shortest = Math.Min(shortest, s.Residues.Length);
        var sb = new StringBuilder();
        sb.Append("logging job: ").Append(seqName).Append(" on ").Append(AscTime(time));
        sb.Append("clustal version: 2.1\nseq type: ").Append(dna ? "DNA" : "protein").Append("\nnumseqs: ").Append(sequences.Count.ToString(CultureInfo.InvariantCulture)).Append('\n');
        sb.Append("seqlen longest: ").Append(longest.ToString(CultureInfo.InvariantCulture)).Append("\nseqlen shortest: ").Append(shortest.ToString(CultureInfo.InvariantCulture)).Append('\n');
        sb.Append("seqlen avg: ").Append(Two(Average(lengths))).Append("\nseqlen std-dev: ").Append(Two(StdDev(lengths))).Append("\nseqlen median: ").Append(Two(Median(lengths))).Append("\nmd5: disabled\n");
        return sb.ToString();
    }

    /// <summary><c>Stats::logAlignedSeqStats</c> (the rows of the alignment, input order).</summary>
    internal static string StatsAligned(IReadOnlyList<string> rows)
    {
        var ids = new List<double>();
        double lowest = 1.0, highest = 0.0;
        for (int a = 0; a < rows.Count; a++)
        {
            for (int b = a + 1; b < rows.Count; b++)
            {
                double id = PairwiseIdentity(rows[a], rows[b]);
                ids.Add(id);
                if (id > highest)
                    highest = id;
                if (id < lowest)
                    lowest = id;
            }
        }

        var sb = new StringBuilder();
        sb.Append("aln len: ").Append((rows.Count == 0 ? 0 : rows[0].Length).ToString(CultureInfo.InvariantCulture)).Append('\n');
        sb.Append("aln pw-id highest: ").Append(Two(highest)).Append("\naln pw-id lowest: ").Append(Two(lowest)).Append("\naln pw-id avg: ").Append(Two(Average(ids))).Append("\naln pw-id std-dev: ").Append(Two(StdDev(ids))).Append("\naln pw-id median: ").Append(Two(Median(ids))).Append('\n');
        return sb.ToString();
    }

    private static string Two(double value) => Seqeron.Genomics.Infrastructure.CFormat.Fixed(value, 2);

    // asctime: "Wed Dec  9 15:08:28 2026\n"
    private static string AscTime(DateTime t)
        => string.Create(CultureInfo.InvariantCulture, $"{t:ddd} {t:MMM} {t.Day,2} {t:HH:mm:ss} {t.Year}\n");

    private static double PairwiseIdentity(string r1, string r2)
    {
        int idents = 0, len1 = 0, len2 = 0;
        for (int x = 0; x < r1.Length && x < r2.Length; x++)
        {
            if (r1[x] != '-')
            {
                len1++;
                if (r1[x] == r2[x])
                    idents++;
            }

            if (r2[x] != '-')
                len2++;
        }

        if (len2 < len1)
            len1 = len2;
        return len1 == 0 ? 0.0f : (float)idents / (float)len1;
    }

    private static double Average(List<double> v)
    {
        if (v.Count == 0)
            return 0.0;
        double sum = 0.0;
        foreach (double x in v)
            sum += x;
        return sum / v.Count;
    }

    private static double StdDev(List<double> v)
    {
        double avg = Average(v);
        if (v.Count == 0)
            return 0.0;
        double sum = 0.0;
        foreach (double x in v)
            sum += (x - avg) * (x - avg);
        return Math.Sqrt(sum / v.Count);
    }

    private static double Median(List<double> v)
    {
        if (v.Count == 0)
            return 0.0;
        var sorted = v.OrderBy(x => x).ToList();
        int mid = sorted.Count / 2;
        return sorted.Count % 2 == 0 ? (sorted[mid] + sorted[mid - 1]) / 2 : sorted[mid];
    }

    // Clustal::outputNow
    private static void ConvertToOutput(ClustalWCommand cmd, ClustalWProcess p, ClustalWInputFile input, string inFile, ClustalWSequenceType? type)
    {
        bool dna = IsDna(input, type);
        var seqs = input.Sequences;
        int n = seqs.Count;
        var alignment = new ClustalWAlignment(seqs.Select(s => s.Name).ToList(), seqs.Select(s => s.Residues.ToUpperInvariant()).ToList(), Enumerable.Range(0, n).ToList(), !dna, Enumerable.Repeat(100, n).ToList()) { Titles = seqs.Select(s => s.Title).ToList() };
        string name = cmd.OutFile ?? BaseName(inFile) + ClustalWAlignmentWriter.DefaultExtension(cmd.Run.Output.Format);
        if (cmd.OutFile == null && name == inFile)
            p.Out.Append("Output file name is the same as input file.\n");
        WriteAlignmentFile(cmd, p, alignment, seqs.Max(s => s.Residues.Length), name);
    }

    // AlignmentOutput::createAlignmentOutput: the residue range, the warning of the PHYLIP names, the file and its message
    private static void WriteAlignmentFile(ClustalWCommand cmd, ClustalWProcess p, ClustalWAlignment alignment, int length, string name)
    {
        int first = 1, last = length;
        bool rangeOk = false;
        if (cmd.Run.Output.Range is { } range)
        {
            if (range.Item1 > range.Item2 || range.Item1 == -1 || range.Item2 == -1)
            {
                p.Err.Append("seqrange numbers are not set properly, using default....\n");
            }
            else
            {
                first = range.Item1;
                last = range.Item2;
                rangeOk = true;
            }
        }

        if (rangeOk && last > length)
        {
            last = length;
            p.Out.Append("Seqrange ").Append(last.ToString(CultureInfo.InvariantCulture)).Append(" is more than the ").Append(length.ToString(CultureInfo.InvariantCulture)).Append("  setting it to ").Append(length.ToString(CultureInfo.InvariantCulture)).Append(" \n");
        }

        var format = cmd.Run.Output.Format;
        if (format == ClustalWOutputFormat.Phylip)
        {
            // AlignmentOutput::phylipOut: "nameLen" is the largest size of the name list (a blank first entry plus the names), not a name length: the warning appears from 10 sequences on
            var listed = new List<string> { "" };
            listed.AddRange(alignment.Names);
            if (listed.Count > 10)
            {
                bool ambiguous = false;
                for (int a = 0; a < listed.Count - 1 && !ambiguous; a++)
                {
                    for (int b = a + 1; b < listed.Count; b++)
                    {
                        if (listed[a] == listed[b])
                            ambiguous = true;
                    }
                }

                p.Warning("Truncating sequence names to 10 characters for PHYLIP output." + (ambiguous ? "\nNames in the PHYLIP format file are NOT unambiguous." : ""));
            }
        }

        string text = ClustalWAlignmentWriter.Write(alignment, cmd.Run.Output, cmd.Run.Structure);
        if (format == ClustalWOutputFormat.Fasta)
            p.Out.Append("firstres = ").Append(first.ToString(CultureInfo.InvariantCulture)).Append(" lastres = ").Append(last.ToString(CultureInfo.InvariantCulture)).Append("\nFASTA file created!\n");
        p.Written[name] = text;
        p.Files[name] = text;
        string label = format switch
        {
            ClustalWOutputFormat.Clustal => "CLUSTAL-Alignment file created  ",
            ClustalWOutputFormat.Pir => "NBRF/PIR-Alignment file created  ",
            ClustalWOutputFormat.Gcg => "GCG-Alignment file created      ",
            ClustalWOutputFormat.Phylip => "PHYLIP-Alignment file created   ",
            ClustalWOutputFormat.Gde => "GDE-Alignment file created      ",
            ClustalWOutputFormat.Nexus => "NEXUS-Alignment file created    ",
            _ => "Fasta-Alignment file created    ",
        };
        p.Info($"{label}[{name}]\n");
    }
}
