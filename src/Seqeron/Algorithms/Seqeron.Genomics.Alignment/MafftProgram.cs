#pragma warning disable IDE0052, IDE0051, IDE0059, S127, S3358, S1066, S4487, S1144, CA1823, CS0414, CA1870, S1125, S3776, S107, S138, S1541, S1854
using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>The result of one run of the <c>mafft</c> script: the return code, the text on standard output (the alignment in the output format) and on standard error (the messages of the script and of the binaries it runs), and the files the run wrote (<c>--out</c>, <c>input.tree</c>, <c>input.hat2</c>, <c>input.map</c>, <c>input.notused</c>, <c>--progress</c> file).</summary>
public sealed record MafftProgramResult(int ExitCode, string Stdout, string Stderr, IReadOnlyDictionary<string, string> Files);

/// <summary>
/// MAFFT 7.505 as a command line: the shell script <c>mafft</c> (<c>core/mafft.tmpl</c>) ported option by option - the parsing of the arguments (every option, the checks of its argument, "Unknown option", the usage text), the derived variables
/// (<c>--auto</c>, <c>--similaritylevel</c>, <c>--allowshift</c>, the number of tree builds ...), the pipeline of binaries (<c>replaceu</c>, <c>disttbfast</c> / <c>tbfast</c> + <c>pairlocalalign</c> / <c>splittbfast</c>, <c>dndpre</c>, <c>dvtditr</c>,
/// <c>restoreu</c>, <c>f2cl</c>) on the ported programs, and the files the script copies next to the input. The arguments are those of the program, <b>the last argument is the input file</b>; every file the arguments name
/// (the input, <c>--add</c>, <c>--merge</c>, <c>--aamatrix</c>, ...) is given as text in <c>files</c> (the program reads the file system). The messages equal the installed Debian <c>mafft</c> 7.505-1 byte for byte
/// (the oracle generators <c>scripts/alignment/generate_mafft_command_oracle.py</c> ...; B09.md F315 ff.); the one text that depends on the machine - the number of physical cores written for <c>--thread -1</c> - is that of this machine.
/// </summary>
/// <summary>
/// The installation the script <c>mafft</c> runs in: the directory of its programs (<c>$prefix</c>, written in the messages) and which optional programs are in it. The script tests <c>[ ! -x "$prefix/mxscarnamod" ]</c>,
/// <c>dafs</c>, <c>contrafold</c> before it uses them.
/// </summary>
/// <param name="LibraryDirectory">The directory of the programs (<c>$prefix</c>).</param>
/// <param name="Mxscarna">The extensions of the source package are built: <c>mxscarnamod</c>, <c>mccaskillwrap</c>, <c>contrafoldwrap</c> (<c>--mccaskill</c>, <c>--scarnapair</c>).</param>
/// <param name="Dafs">The program <c>dafs</c> is installed (<c>--dafs</c>, <c>--dafspair</c>).</param>
/// <param name="Contrafold">The program <c>contrafold</c> is installed (<c>--contrafold</c>).</param>
public sealed record MafftInstallation(string LibraryDirectory, bool Mxscarna, bool Dafs, bool Contrafold)
{
    /// <summary>The programs <c>lastdb</c> and <c>lastal</c> of LAST (<c>--lastpair</c>, <c>--lastmultipair</c>); <c>null</c> = not installed (the script prints its "Install LAST" text).</summary>
    public ILastPrograms? Last { get; init; }

    /// <summary>
    /// The program <c>contrafold</c> (<c>contrafold predict FILE --posteriors CUTOFF OUT</c>) that <c>contrafoldwrap</c> runs for every sequence: the text of the output file for one sequence (the nucleotides of the sequence without gaps, A, C, G, U or N) and the cutoff. <c>null</c> = CONTRAfold 2.02 as
    /// ported in <see cref="ContrafoldProgram.PredictPosteriors"/>. The function may throw <see cref="ArgumentException"/> where the program fails (a zero-length sequence).
    /// </summary>
    public Func<string, double, string>? ContrafoldPredictor { get; init; }

    /// <summary>
    /// The program <c>RNAalifold</c> of the ViennaRNA package (<c>RNAalifold -p FILE</c>) that <c>tbfast</c> runs for every group of <c>--rnaalifold</c> (<see cref="MafftAlifoldResult"/>); <c>null</c> = not installed: the run stops with the messages of the shell and of <c>tbfast</c>,
    /// as the Debian installation without the package <c>vienna-rna</c> does.
    /// </summary>
    public Func<string, MafftAlifoldResult>? RnaAlifold { get; init; }

    /// <summary>
    /// The program <c>mxscarnamod -m -writebpp _mccaskillin</c> that <c>mccaskillwrap</c> runs for every sequence (<c>--mccaskill</c>): the text it writes to standard output for the sequence (the ungapped sequence, lower case letters as <c>mccaskillwrap</c> writes them; lines "left right probability" with zero-based positions,
    /// lines starting with '&gt;' are skipped). <c>null</c> = MXSCARNA is not ported yet (<c>--mccaskill</c> is refused with <see cref="NotSupportedException"/>). The function may throw <see cref="ArgumentException"/> where the program fails (<c>mccaskillwrap</c> then stops with "ERROR IN mccaskill_mea").
    /// </summary>
    public Func<string, string>? MxscarnaPredictor { get; init; }

    /// <summary>
    /// The service the program <c>dash_client</c> asks (<c>mafft --dash</c>, <see cref="MafftDashClient"/>); <c>null</c> = the installation has no <c>dash_client</c> (the Debian package does not build it) and the script prints its "Install DASH client" text. The service gets the sequences of the user:
    /// nothing in the library connects to the DASH server of <c>sysimm.org</c> by itself, the caller decides which <see cref="IDashService"/> (a replay of recorded exchanges, an implementation over its own HTTP client) answers.
    /// </summary>
    public IDashService? Dash { get; init; }

    /// <summary>The directory of the LAST programs (the Docker package of the oracle installed LAST 1256 into <c>/opt/last</c>; the programs write this path in front of their messages).</summary>
    public string LastDirectory { get; init; } = "/opt/last/bin";

    /// <summary>The Debian binary package 7.505-1 (the reference installation of the other oracles): no extensions, no DAFS, no CONTRAfold.</summary>
    public static MafftInstallation Debian { get; } = new("/usr/lib/mafft/lib/mafft", false, false, false);

    /// <summary>
    /// The Debian binary package 7.505-1 with CONTRAfold 2.02 installed in its library directory (the program <c>contrafold</c> beside <c>contrafoldwrap</c>, which the Debian package ships): <c>--contrafold</c> runs
    /// (<see cref="ContrafoldProgram"/>); the options that need MXSCARNA or DAFS stop with the script's "Install ..." text as in <see cref="Debian"/>.
    /// </summary>
    public static MafftInstallation DebianWithContrafold { get; } = new("/usr/lib/mafft/lib/mafft", false, false, true);

    /// <summary>
    /// The source package built with <c>make</c> in <c>extensions</c> and installed into <c>/opt/mafft-ext</c> together with CONTRAfold 2.02 and the public release 0.0.3 of DAFS (the Docker package A2-19c-rna, run 3):
    /// MXSCARNA and the wrappers, <c>contrafold</c> and <c>dafs</c>. The public DAFS has no <c>--mafft-out</c> / <c>--mafft-in</c> options (see <see cref="DafsMafftInterface"/>).
    /// </summary>
    public static MafftInstallation WithExtensions { get; } = new("/opt/mafft-ext/libexec/mafft", true, true, true);

    /// <summary>
    /// The source package of MAFFT 7.505 built with <c>DASH_CLIENT = dash_client</c> (the Docker package A2-19c-dash, installed in <c>/usr/local/libexec/mafft</c>), the DASH requests answered by <paramref name="service"/>.
    /// </summary>
    /// <param name="service">The service the client of the program sends its requests to.</param>
    public static MafftInstallation WithDash(IDashService service)
    {
        ArgumentNullException.ThrowIfNull(service);
        return new MafftInstallation("/usr/local/libexec/mafft", false, false, false) { Dash = service };
    }

    /// <summary>
    /// The installation of run 2 of the Docker package: the extensions only, neither DAFS nor CONTRAfold (the script stops with its "Install DAFS" / "Install CONTRAfold" text).
    /// </summary>
    public static MafftInstallation WithExtensionsOnly { get; } = new("/opt/mafft-ext/libexec/mafft", true, false, false);

    /// <summary>
    /// <c>true</c> when the installed <c>dafs</c> understands <c>--mafft-out</c> (<c>mccaskillwrap -G</c>) and <c>--mafft-in</c> (<c>pairlocalalign -G</c>), the interface that <c>mafft.tmpl</c>'s <c>--dafs</c> / <c>--dafspair</c> are written for. The public releases
    /// of DAFS (v0.0.1, v0.0.2, v0.0.3, master of github.com/satoken/dafs: the sources of <c>dafs.cpp</c> and <c>dafs.ggo</c> were read) have no such option, so <c>dafs</c> rejects the command line and <c>mccaskillwrap</c> stops with "ERROR IN mccaskill_mea"
    /// (the 8 <c>--dafs</c> sets of the oracle); no program that implements the interface is known. Only the default (<c>false</c>) is ported.
    /// </summary>
    public bool DafsMafftInterface { get; init; }
}

public static class MafftProgram
{
    /// <summary>The path the script writes in its messages for <c>$0</c> ("/usr/bin/mafft": the Debian installation).</summary>
    public const string ProgramPath = "/usr/bin/mafft";

    /// <summary>Runs <c>mafft</c> with the given arguments (options followed by the input file).</summary>
    /// <param name="arguments">The command-line arguments, one per element (the input file is the last one).</param>
    /// <param name="files">The text of the files the arguments name: file name -> content.</param>
    /// <param name="stdin">The text of standard input (only read when the input file is <c>-</c>).</param>
    /// <exception cref="NotSupportedException">The arguments use an option whose binary is not ported yet (the message names it).</exception>
    /// <param name="cancellationToken">Cancels the run at the next row / iteration of the dynamic programs.</param>
    public static MafftProgramResult Run(IReadOnlyList<string> arguments, IReadOnlyDictionary<string, string>? files = null, string? stdin = null, CancellationToken cancellationToken = default)
        => Run(arguments, MafftInstallation.Debian, files, stdin, cancellationToken);

    /// <summary>Runs <c>mafft</c> as it behaves in the given installation (the programs of its library directory decide which options run and which stop at an "Install ..." message).</summary>
    /// <param name="arguments">The command-line arguments, one per element (the input file is the last one).</param>
    /// <param name="installation">The installation whose programs the script finds (<see cref="MafftInstallation.Debian"/>: the binary package; <see cref="MafftInstallation.WithExtensions"/>: the source package built with its <c>extensions</c>).</param>
    /// <param name="files">The text of the files the arguments name: file name -> content.</param>
    /// <param name="stdin">The text of standard input (only read when the input file is <c>-</c>).</param>
    /// <param name="cancellationToken">Cancels the run at the next row / iteration of the dynamic programs.</param>
    /// <exception cref="NotSupportedException">The arguments use an option whose binary is not ported yet (the message names it).</exception>
    public static MafftProgramResult Run(IReadOnlyList<string> arguments, MafftInstallation installation, IReadOnlyDictionary<string, string>? files = null, string? stdin = null, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(installation);
        SequenceAligner.RequireProgramCall(arguments?.ToList(), files);
        using var cancelScope = SequenceAligner.BeginCancellationScope(cancellationToken);
        var run = new SequenceAligner.MafftScriptRun(arguments!, files ?? new Dictionary<string, string>(), stdin, installation);
        return run.Execute();
    }

    /// <summary>The words of a command line as the shell splits them (blanks separate words; single and double quotes group; a backslash escapes the next character outside single quotes).</summary>
    public static IReadOnlyList<string> SplitCommandLine(string commandLine)
    {
        ArgumentNullException.ThrowIfNull(commandLine);
        var words = new List<string>();
        var cur = new StringBuilder();
        bool inWord = false;
        for (int i = 0; i < commandLine.Length; i++)
        {
            char c = commandLine[i];
            if (c == '\'')
            {
                inWord = true;
                int j = commandLine.IndexOf('\'', i + 1);
                if (j < 0)
                    throw new ArgumentException("Unterminated single quote in the command line.", nameof(commandLine));
                cur.Append(commandLine, i + 1, j - i - 1);
                i = j;
            }
            else if (c == '"')
            {
                inWord = true;
                int j = i + 1;
                while (j < commandLine.Length && commandLine[j] != '"')
                {
                    if (commandLine[j] == '\\' && j + 1 < commandLine.Length && commandLine[j + 1] is '"' or '\\' or '$' or '`')
                        j++;
                    cur.Append(commandLine[j]);
                    j++;
                }
                if (j >= commandLine.Length)
                    throw new ArgumentException("Unterminated double quote in the command line.", nameof(commandLine));
                i = j;
            }
            else if (c == '\\' && i + 1 < commandLine.Length)
            {
                inWord = true;
                cur.Append(commandLine[++i]);
            }
            else if (char.IsWhiteSpace(c))
            {
                if (inWord)
                {
                    words.Add(cur.ToString());
                    cur.Clear();
                    inWord = false;
                }
            }
            else
            {
                inWord = true;
                cur.Append(c);
            }
        }
        if (inWord)
            words.Add(cur.ToString());
        return words;
    }
}
