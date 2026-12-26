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
    /// The standard output of commands that the run starts to read a file (<c>ajFileNewInPipe</c>: a name that ends with <c>|</c>, as in the configuration line <c>INCLUDE ./definitions|</c> or in an input name), by the command line without
    /// that <c>|</c> and without outer blanks. This port runs no program: a command that may run and has no output here is refused (<see cref="NotSupportedException"/>).
    /// </summary>
    public IReadOnlyDictionary<string, string>? CommandOutputs { get; init; }

    /// <summary>
    /// The replies of the servers that a database definition asks (the access methods <c>url</c>, <c>dbfetch</c>, <c>srswww</c>, <c>seqhound</c>, <c>mrs</c>, <c>mrs3</c>, <c>mrs4</c> and <c>entrez</c>; B09 WP113e): by the address that is
    /// requested, <c>http://host:port/path?query</c> (the port may be left out when it is 80), the whole reply as the server sends it (status line, headers, empty line, body; one byte in each character); a null value = the
    /// connection is refused. This port opens no connection: a request whose reply is not here is refused with a <see cref="NotSupportedException"/> that names the address. null = no reply is given; an entry of the data resource
    /// catalogue (<c>drcat</c>) is then reported as not read, as it is when the server answers with an error.
    /// </summary>
    public IReadOnlyDictionary<string, string?>? ServerReplies { get; init; }

    /// <summary>The host names that do not resolve on the machine of the run (a server, or the proxy of a request), with the reason the resolver gives (<c>gai_strerror</c>, for example <c>Name or service not known</c>); null = every name resolves.</summary>
    public IReadOnlyDictionary<string, string>? UnknownHosts { get; init; }

    /// <summary>
    /// The variable <c>EMBOSSRC</c> of the run: a directory of the files of the run (relative to the work directory, for example <c>rcdir</c>) whose <c>.embossrc</c> the library reads before the one of the home directory; null = the variable is not set.
    /// </summary>
    public string? RcDirectory { get; init; }

    /// <summary>The variable <c>EMBOSS_RCHOME</c>: whether the library reads <c>$HOME/.embossrc</c> (<c>ajStrToBool</c> of the value: anything but a true value switches the file off); null = the variable is not set (the file is read).</summary>
    public string? RcHome { get; init; }

    /// <summary>
    /// The files of the installation directory <c>/usr/share/EMBOSS</c> of the run, by their path relative to it (<c>server.ensembl</c>, <c>index/so.xid</c>, <c>data/OBO/so.obo</c>): the cache files of the servers that <c>dbtell -server</c> reads, and the data and index files that a database definition names beyond those of <c>edam</c> and <c>drcat</c>, are third-party data of the installation and
    /// are not part of the port (B09 WP113c). null = not given: a run that needs a file that a standard installation holds is refused; a dictionary (also an empty one) is the content of the directory: a file that is not in it does not exist.
    /// <c>emboss.standard</c> is part of the port and is always there.
    /// </summary>
    public IReadOnlyDictionary<string, string>? InstallationFiles { get; init; }

    /// <summary>The environment variables of the run that the library looks up by name (the function <c>@(value:name)</c> of an ACD file, <c>ajNamGetValueS</c> / <c>ajNamGetenvS</c>); null = none.</summary>
    public IReadOnlyDictionary<string, string>? Variables { get; init; }

    // what the run has met while it read: shared by the copies of the environment of one run
    internal FileListFailure FileList { get; init; } = new();

    // the statics of ajquery.c of one run: shared by every input of the run
    internal QueryStatics Statics { get; init; } = new();

    /// <summary>The statics of <c>ajquery.c</c> that keep their value from one query to the next: <c>queryChr</c> and <c>querySvr</c>, the server of the last query that had a "name:" in front.</summary>
    internal sealed class QueryStatics
    {
        public string Chr = "", Svr = "";

        // the static buffers the names of the dbi indexes are read into (textCdName, seqCdName, featCdName)
        public EmbossCdNameBuffer TextCdName = new(), SeqCdName = new(), FeatCdName = new();

        // the registry of the Ensembl access of the run (the databases that have been registered keep what they have read)
        public EnsRegistry? Ensembl;

        public void Reset()
        {
            Chr = Svr = "";
            (TextCdName, SeqCdName, FeatCdName) = (new(), new(), new());
            Ensembl = null;
        }
    }

    /// <summary>
    /// The lists of files of databases whose stream is closed: a file of the list that is not the first could not be opened (<c>ajFileReopenNext</c>: <c>freopen</c> fails), and no later file has been opened since. The library dies when it closes such a list.
    /// </summary>
    internal sealed class FileListFailure
    {
        private readonly HashSet<object> _closed = [];

        /// <summary>The fatal message of closing such a list; <paramref name="set"/>: the list of the input of a sequence set, whose reading has cleared <c>errno</c> in between.</summary>
        public static string Fatal(bool set = false) =>
            "\n   EMBOSS An error in ajfile.c at line 2116:\nFile close problem in fileClose error:" + (set ? "0 'Success'" : "2 'No such file or directory'");

        public void Set(object list, bool closed)
        {
            if (closed)
                _closed.Add(list);
            else
                _closed.Remove(list);
        }

        public bool Met => _closed.Count > 0;
    }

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

    // ajTimeSetS on the variable timetoday: the date of the run; no field at all, or a date that .NET cannot hold: not a time
    internal static DateTime? ParseTimeToday(string text)
    {
        if (ScanTime(text) is not { } t)
            return null;
        long seconds = SecondsOfEpoch(t) - SecondsOfEpoch((70, 0, 1, 0, 0, 0));
        try
        {
            return DateTime.SpecifyKind(DateTime.UnixEpoch, DateTimeKind.Unspecified).AddSeconds(seconds);
        }
        catch (ArgumentOutOfRangeException)
        {
            return null;
        }
    }

    /// <summary>
    /// The fields of the time structure <c>ajTimeSetS</c> builds from a text (<c>ajFmtScanS</c> with <c>"%4d-%2d-%2d %2d:%2d:%2d"</c>: blanks, tabs and line feeds are skipped, a field that the text does not give is 0, a lone sign reads as 0); the year
    /// is years since 1900 (a year above 1899 is reduced), the month starts at 0. null = the text gives no field (the structure is left as it was).
    /// </summary>
    internal static (int Year, int Month, int Day, int Hour, int Minute, int Second)? ScanTime(string text)
    {
        const string format = "%4d-%2d-%2d %2d:%2d:%2d";
        var field = new int[6];
        int pos = 0, n = 0;
        for (int q = 0; pos < text.Length && q < format.Length;)
        {
            if (text[pos] is ' ' or '\n' or '\t')
            {
                pos++;
                continue;
            }

            if (format[q] == ' ')
            {
                q++;
                continue;
            }

            if (format[q] != '%')
            {
                if (format[q] != text[pos])
                    break;
                pos++;
                q++;
                continue;
            }

            int width = format[q + 1] - '0', end = pos;
            while (end < text.Length && text[end] is not (' ' or '\n' or '\t') && end - pos < width && (char.IsAsciiDigit(text[end]) || (end == pos && text[end] is '+' or '-')))
                end++;
            if (end == pos)
                break;
            _ = int.TryParse(text.AsSpan(pos, end - pos), System.Globalization.NumberStyles.AllowLeadingSign, System.Globalization.CultureInfo.InvariantCulture, out field[n]);
            n++;
            pos = end;
            q += 3;
        }

        if (n == 0)
            return null;
        return (field[0] > 1899 ? field[0] - 1900 : field[0], field[1] - 1, field[2], field[3], field[4], field[5]);
    }

    /// <summary><c>mktime</c> in UTC: the seconds of the fields of a time structure since 1970, fields out of their range carried over (the month into the year, the day, hour, minute and second into the days that follow).</summary>
    internal static long SecondsOfEpoch((int Year, int Month, int Day, int Hour, int Minute, int Second) time)
    {
        long year = 1900L + time.Year + Math.DivRem(time.Month, 12, out int month);
        if (month < 0)
        {
            month += 12;
            year--;
        }

        // days from 1970-01-01 to the first of the month (the civil calendar: eras of 400 years, the year starts in March)
        int m = month + 1;
        long y = m <= 2 ? year - 1 : year;
        long era = (y >= 0 ? y : y - 399) / 400;
        long yearOfEra = y - era * 400;
        long dayOfYear = (153 * (m + (m > 2 ? -3 : 9)) + 2) / 5;
        long days = era * 146097 + yearOfEra * 365 + yearOfEra / 4 - yearOfEra / 100 + dayOfYear - 719468 + time.Day - 1;
        return days * 86400 + time.Hour * 3600L + time.Minute * 60L + time.Second;
    }

    private sealed class Scope(EmbossRunEnvironment? previous) : IDisposable
    {
        public void Dispose() => CurrentValue.Value = previous;
    }
}
