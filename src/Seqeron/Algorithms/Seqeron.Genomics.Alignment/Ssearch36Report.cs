using System.Globalization;
using System.Text;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Alignment;

// The printed report of ssearch36 36.3.8i (B09 WP114g, row R15-14f): the header, the list of the best scores, the alignments with their score lines and the footer, for protein and nucleotide queries and libraries of one or
// several sequences, as the program prints them to stdout (-m 0 .. 10 and their sub-formats). The statistics and the scan come from FastaShuffleStatistics (WP114f); the alignments from Ssearch36Aligner; the display from
// Ssearch36Display. Ported from the Apache-2.0 sources of FASTA 36.3.8i (comp_lib9.c, compacc2.c, mshowbest.c, mshowalign2.c, initfa.c, doinit.c); see THIRD-PARTY-NOTICES.md.

/// <summary>The command line of one run of <c>ssearch36</c> and the files it can read.</summary>
public sealed class Ssearch36Request
{
    /// <summary>The command line as the program saw it, <c>argv[0]</c> included (it is printed in the first line).</summary>
    public required IReadOnlyList<string> Argv { get; init; }

    /// <summary>The files of the run by the name they are given on the command line (query, library, matrix file).</summary>
    public IReadOnlyDictionary<string, string> Files { get; init; } = new Dictionary<string, string>();

    /// <summary>The microseconds of the clock at the start (0 - 999999): both random generators are seeded by it.</summary>
    public int Microseconds { get; init; }

    /// <summary>The clock in seconds since 1970-01-01 (UTC): the line <c>start: ... done: ...</c> prints it (the run is taken to take no time).</summary>
    public long UnixSeconds { get; init; } = 1767225600;
}

/// <summary>What the program writes: stdout, stderr, the exit status and the files of <c>-O</c> / <c>-m F</c>.</summary>
public sealed record Ssearch36Result(string StdOut, string StdErr, int ExitCode, IReadOnlyDictionary<string, string> OutputFiles);

/// <summary>The report of <c>ssearch36</c> (see the file header).</summary>
public static partial class Ssearch36Report
{
    /// <summary>Runs the program on <paramref name="request"/>.</summary>
    /// <exception cref="NotSupportedException">The program dies, never ends, is non-deterministic or takes a path that is not ported on this command line (refused, never approximated).</exception>
    public static Ssearch36Result Run(Ssearch36Request request)
    {
        ArgumentNullException.ThrowIfNull(request);
        var cfg = Ssearch36Options.Parse(request);
        var run = new ReportRun(request, cfg);
        return run.Execute();
    }
}

/// <summary>The sequences the program read: title and residue text of every entry; <paramref name="RawHeader"/> is the header line of a FASTA entry as the file holds it (with the <c>&gt;</c>, without the line end); <paramref name="LineLengths"/> are the lengths of the residue lines of a FASTA entry (without the line end) and <paramref name="TrailingNewline"/> tells whether the last of them ends with a line end (the reader cuts a long sequence at a partial line, see <c>ReportRun.ReadLongEntry</c>).</summary>
internal sealed record Ssearch36Entry(string Title, string Residues, long LOff, string? ScanTitle = null, string? RawHeader = null, int[]? LineLengths = null, bool TrailingNewline = true);

/// <summary>The report of one run.</summary>
internal sealed partial class ReportRun
{
    private readonly Ssearch36Request _req;
    private readonly Ssearch36Options _o;
    private readonly StringBuilder _out = new();
    private readonly StringBuilder _err = new();
    private readonly Dictionary<string, string> _files = new(StringComparer.Ordinal);

    public ReportRun(Ssearch36Request req, Ssearch36Options o)
    {
        _req = req;
        _o = o;
    }

    // the text of the first line: " " + the arguments (blanks inside an argument quote it)
    private string ArgvLine()
    {
        var sb = new StringBuilder();
        foreach (string a in _req.Argv)
        {
            sb.Append(' ');
            if (a.Contains(' ', StringComparison.Ordinal))
                sb.Append('"').Append(a).Append('"');
            else
                sb.Append(a);
        }

        string s = sb.ToString();
        return s.Length > 4095 ? s[..4095] : s;
    }

    public Ssearch36Result Execute()
    {
        _err.Append(_o.Warnings);
        WarnMissingMatrix();
        var query = Ssearch36Reader.ReadQuery(_req, _o);
        if (!query.Residues.Any(static c => char.IsAsciiLetter(c) || c == '*' || c == '-'))
        {
            // the reader finds no residue (an empty entry, only digits or blanks, a star or a semicolon first with -n): the program stops here, before the library is opened
            _err.Append("\n***[").Append(_req.Argv[0]).Append("] Query sequence length <= 0: ").Append(_o.QueryFile).Append("***\n");
            return new Ssearch36Result(string.Empty, _err.ToString(), 1, _files);
        }

        if (!query.Nucleotide)
            _err.Append(FastaUngappedKarlin.NonNegativeScoreMessage(BuildProteinOptions(_o, out _).Matrix!));
        var library = Ssearch36Reader.ReadLibrary(_req, _o, query.Nucleotide);
        return Report(query, library);
    }

    private static string F(double v, int d) => FastaShuffleStatistics.CFormatF(v, d);

    private static string G(double v, int p) => FastaShuffleStatistics.CFormatG(v, p);

    private static string I(long v) => v.ToString(CultureInfo.InvariantCulture);

    private static string Pad(string s, int w) => s.Length >= w ? s : s.PadRight(w);

    private static string PadL(string s, int w) => s.Length >= w ? s : s.PadLeft(w);
}
