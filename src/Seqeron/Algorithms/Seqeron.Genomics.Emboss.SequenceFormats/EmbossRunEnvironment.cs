// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Analysis;

/// <summary>
/// The clock a run of an EMBOSS program sees (B09 WP62, F281): the date the writers print (<c>ajTimeToday</c>, <c>time()</c>) and the microseconds of <c>gettimeofday</c> that <c>ajRandomSeed</c> turns into the seed of the random
/// number generator (<c>seed = tv_usec % 9999 + 1</c>; with the EMBOSS variable <c>timetoday</c> defined the seed is 0). A run with a fixed environment is deterministic.
/// </summary>
/// <param name="Now">The date and time of the run (UTC); null = the clock of the machine.</param>
/// <param name="Microseconds">The microseconds of <c>gettimeofday</c> at the seeding of the random number generator; null = the clock of the machine.</param>
/// <param name="TimeToday">The value of the EMBOSS variable <c>timetoday</c> (<c>SET timetoday "2012-03-04 05:06:07"</c> in <c>.embossrc</c>), null when it is not defined: the seed is 0 whatever the clock says and the date
/// of every time object is the one of the variable (<c>ajTimeSetS</c>, read as <c>yyyy-mm-dd hh:mm:ss</c> by <c>ajFmtScanS</c>; a text that gives no number leaves the clock).</param>
public sealed record EmbossRunEnvironment(DateTime? Now = null, int? Microseconds = null, string? TimeToday = null)
{
    private static readonly AsyncLocal<EmbossRunEnvironment?> CurrentValue = new();

    /// <summary>The data directory of the run (<c>EMBOSS_DATA</c>: where <c>ajDatafileNewInNameS</c> looks after the work directory and where <c>ajDatafileNewOutNameS</c> writes; a file by its path in the files of the run); null = the installation of EMBOSS 6.6.0 (<see cref="DefaultDataDirectory"/>).</summary>
    public string? DataDirectory { get; init; }

    /// <summary>
    /// <c>-auto</c> when the command line does not say: true (the default) = the run of the oracle sets of the earlier work packages (they all run <c>program -auto ...</c>, the stored arguments omit <c>-auto</c>); false = the command line is the whole
    /// command line of the run, <c>-auto</c> is on only when it is among the arguments (the sets of B09 WP112u: <c>-help</c> prints the documentation line of the application only without <c>-auto</c>).
    /// </summary>
    public bool AutoByDefault { get; init; } = true;

    /// <summary>The definitions of the configuration files of a command-line run (read once, at the start of the run); null = the run has none.</summary>
    internal EmbossNames? Configuration { get; init; }

    /// <summary>The text of the standard input of the run (<c>ajUserGet</c> reads the replies of the prompts from it); null = the standard input is empty (end of input at the first prompt).</summary>
    public string? Stdin { get; init; }

    /// <summary>
    /// The variable <c>DISPLAY</c> of the run: the devices <c>x11</c> / <c>xwindows</c> of the plot library open a window of that display (<c>XOpenDisplay</c>); null or empty = no display, the program dies at the opening of the graph (<c>Can't open display</c>, status 1). A display
    /// is assumed to answer, the key that advances the pages of the window is assumed to be pressed at the end of every page (the oracle runs use an X virtual frame buffer and a key press injected into the windows).
    /// </summary>
    public string? Display { get; init; }

    /// <summary>
    /// The graph programs whose terminal devices (<c>tek</c>, <c>tekt</c>, <c>xterm</c>: B09 WP112c) wait after every page for a line feed on the standard input (<see cref="Unattended"/>).
    /// </summary>
    public static IReadOnlyCollection<string> GraphPrograms { get; } = ["tcode", "plotorf", "prettyplot", "dottup", "dotpath", "polydot", "dotmatcher", "plotcon"];

    /// <summary>
    /// The environment of a run without an operator (a tool call): the graph programs get a line feed for every page prompt of the terminal devices (the operator who presses Return at every page), the other programs an empty
    /// standard input. The run has no display (the <c>x11</c> device dies as the installed program does without one).
    /// </summary>
    public static EmbossRunEnvironment Unattended(string program) => new() { Stdin = GraphPrograms.Contains(program) ? new string('\n', 4096) : null };

    /// <summary>The process id of the run (<c>getpid</c>: <c>emma</c> names its temporary files by it, eight digits and a letter); null = the process id of this process.</summary>
    public int? ProcessId { get; init; }

    /// <summary>The external programs a run starts that are not in the <c>PATH</c> of the run (<c>emma</c> needs <c>clustalw</c>: without it the program dies at the start); null = all are found.</summary>
    public IReadOnlyCollection<string>? MissingPrograms { get; init; }

    /// <summary>
    /// The variables <c>EMBOSS_&lt;PROGRAM&gt;</c> of the run that name the command of an external program (<c>EMBOSS_CLUSTALW=cwalt</c>: <c>emma</c> runs <c>cwalt</c> instead of <c>clustalw</c>), by the name of the program (<c>clustalw</c>);
    /// null = none is set. The program is found when the command is found: a command that is not <c>MissingPrograms</c> and is the program itself or is in <see cref="ExecutablePrograms"/>.
    /// </summary>
    public IReadOnlyDictionary<string, string>? ProgramCommands { get; init; }

    /// <summary>The commands (a name in the <c>PATH</c> or a path) other than the external programs themselves that exist and are executable in the run (the value of <c>EMBOSS_CLUSTALW</c> names one of them); null = none.</summary>
    public IReadOnlyCollection<string>? ExecutablePrograms { get; init; }

    /// <summary>
    /// The variable <c>EMBOSSRC</c> of the run: a directory of the files of the run (relative to the work directory, for example <c>rcdir</c>) whose <c>.embossrc</c> the library reads before the one of the home directory; null = the variable is not set.
    /// </summary>
    public string? RcDirectory { get; init; }

    /// <summary>The variable <c>EMBOSS_RCHOME</c>: whether the library reads <c>$HOME/.embossrc</c> (<c>ajStrToBool</c> of the value: anything but a true value switches the file off); null = the variable is not set (the file is read).</summary>
    public string? RcHome { get; init; }

    /// <summary>The environment variables of the run that the library looks up by name (the function <c>@(value:name)</c> of an ACD file, <c>ajNamGetValueS</c> / <c>ajNamGetenvS</c>); null = none.</summary>
    public IReadOnlyDictionary<string, string>? Variables { get; init; }

    /// <summary>
    /// <c>ajNamGetValueS</c> of <paramref name="name"/>, else <c>ajNamGetenvS</c>: the environment variable <c>EMBOSS_&lt;NAME&gt;</c> (upper case), else the definition of the configuration files (<paramref name="definitions"/>),
    /// else the environment variable of the name as it is written.
    /// </summary>
    internal string? NamedValue(string name, Func<string, string?> definitions)
    {
        string prefixed = (name.StartsWith("EMBOSS_", StringComparison.OrdinalIgnoreCase) ? name : "EMBOSS_" + name).ToUpperInvariant();
        if (Variables is not null && Variables.TryGetValue(prefixed, out string? set))
            return set;
        return definitions(name) ?? (Variables is not null && Variables.TryGetValue(name, out string? plain) ? plain : null);
    }

    /// <summary>
    /// <c>ajSysFileWhich</c> as <c>acdSetAppl</c> uses it for the <c>external:</c> programs of an application: the command is the value of <c>EMBOSS_&lt;PROGRAM&gt;</c> when it is set in the environment (<see cref="ProgramCommands"/>), else the variable of that name
    /// (or, without the prefix, of the program's name) in the definitions of the configuration files (<paramref name="names"/>, <see cref="EmbossConfigurationFiles.Read"/>: <c>SET emboss_clustalw cwalt</c> in <c>.embossrc</c>; <c>ajNamGetValueS</c>), else the program;
    /// it is found when it is not in <see cref="MissingPrograms"/> and is the program itself or an <see cref="ExecutablePrograms"/> entry.
    /// </summary>
    public bool FindsProgram(string program, EmbossNames? names = null)
    {
        string command = ProgramCommands is not null && ProgramCommands.TryGetValue(program, out string? named)
            ? named
            : names?.Variable("EMBOSS_" + program.ToUpperInvariant()) ?? names?.Variable(program) ?? program;
        if (MissingPrograms is not null && MissingPrograms.Contains(command, StringComparer.Ordinal))
            return false;
        return command == program || (ExecutablePrograms is not null && ExecutablePrograms.Contains(command, StringComparer.Ordinal));
    }

    /// <summary>The data directory of the Debian / Ubuntu package <c>emboss-data</c> 6.6.0.</summary>
    public const string DefaultDataDirectory = "/usr/share/EMBOSS/data/";

    /// <summary>The data directory with the trailing slash (<c>ajDirnameFix</c>).</summary>
    public string DataDir
    {
        get
        {
            if (string.IsNullOrEmpty(DataDirectory))
                return DefaultDataDirectory;
            return DataDirectory.EndsWith('/') ? DataDirectory : DataDirectory + "/";
        }
    }

    /// <summary>The environment of the run in progress (the default environment outside a run).</summary>
    public static EmbossRunEnvironment Current => CurrentValue.Value ?? new EmbossRunEnvironment();

    internal static IDisposable Enter(EmbossRunEnvironment environment)
    {
        var previous = CurrentValue.Value;
        CurrentValue.Value = environment;
        return new Scope(previous);
    }

    /// <summary>The seed of <c>ajRandomSeed</c> for this environment.</summary>
    internal int Seed()
    {
        if (TimeToday is not null)
            return 0;                                                       // "always zero microseconds in a defined time"
        long usec = Microseconds ?? (DateTime.UtcNow.Ticks / 10) % 1_000_000;
        return (int)(usec % 9999) + 1;
    }

    /// <summary>The date of the run: <c>ajTimeSetLocal</c> (the variable <c>timetoday</c> when it reads as a time, else the clock); null = the clock of the machine.</summary>
    public DateTime? RunDate => TimeToday is not null && ParseTimeToday(TimeToday) is { } t ? t : Now;

    // ajTimeSetS: "%4d-%2d-%2d %2d:%2d:%2d" (the fields that the text does not give are 0), the year is years since 1900 (a year above 1899 is reduced), mktime normalises the fields; no field at all: not a time
    private static DateTime? ParseTimeToday(string text)
    {
        var field = new int[6];
        int[] width = [4, 2, 2, 2, 2, 2];
        char[] literal = ['-', '-', ' ', ':', ':', '\0'];
        int pos = 0, n = 0;
        for (int i = 0; i < 6; i++)
        {
            while (pos < text.Length && char.IsWhiteSpace(text[pos]))
                pos++;
            int start = pos, digits = 0;
            if (pos < text.Length && text[pos] is '+' or '-' && width[i] > 1)
                pos++;
            while (pos < text.Length && pos - start < width[i] && char.IsAsciiDigit(text[pos]))
            {
                pos++;
                digits++;
            }

            if (digits == 0)
                break;
            field[i] = int.Parse(text.AsSpan(start, pos - start), System.Globalization.NumberStyles.AllowLeadingSign, System.Globalization.CultureInfo.InvariantCulture);
            n++;
            if (i == 5)
                break;
            if (literal[i] == ' ')
            {
                while (pos < text.Length && char.IsWhiteSpace(text[pos]))
                    pos++;
            }
            else if (pos < text.Length && text[pos] == literal[i])
            {
                pos++;
            }
            else
            {
                break;
            }
        }

        if (n == 0)
            return null;
        int year = field[0] > 1899 ? field[0] - 1900 : field[0];
        try
        {
            return new DateTime(1900, 1, 1, 0, 0, 0, DateTimeKind.Unspecified).AddYears(year).AddMonths(field[1] - 1).AddDays(field[2] - 1).AddHours(field[3]).AddMinutes(field[4]).AddSeconds(field[5]);
        }
        catch (ArgumentOutOfRangeException)
        {
            return null;
        }
    }

    private sealed class Scope(EmbossRunEnvironment? previous) : IDisposable
    {
        public void Dispose() => CurrentValue.Value = previous;
    }
}
