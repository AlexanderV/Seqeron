// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
namespace Seqeron.Genomics.Emboss.SequenceFormats;

/// <summary>
/// The application-wide qualifiers of the ACD library of EMBOSS 6.6.0 that every program has (<c>-auto -stdout -filter -options -debug -verbose -help -warning -error -fatal -die -version</c>; <c>ajacd.c</c>:
/// <c>acdArgsScan</c>, <c>acdSetQualAppl</c>, <c>ajAcdInitPV</c>; B09 WP112l, F458). Two stages decide what a run does with them:
/// <list type="bullet">
/// <item>The SCAN (<c>acdArgsScan</c>) looks at every argument before the ACD file is read and before any qualifier is resolved: a token that is <c>-name</c>, <c>--name</c> or <c>/name</c> with EXACTLY the name (case-sensitive; no
/// abbreviation, no <c>=value</c>) of <c>version</c>, <c>debug</c>, <c>nodebug</c>, <c>stdout</c>, <c>filter</c>, <c>options</c>, <c>verbose</c>, <c>help</c>, <c>auto</c>, <c>warning</c>, <c>nowarning</c>, <c>error</c>, <c>noerror</c>, <c>nofatal</c>, <c>die</c>, <c>nodie</c>
/// sets the flag (a library defect: <c>-fatal</c> is tested as <c>--fatal</c>'s remainder <c>-fatal</c>, so only <c>---fatal</c> sets it). <c>-version</c> found there prints the version and ends the program (status 0) whatever else is on the command line.</item>
/// <item>The VALUES (<c>acdSetQualAppl</c>) are taken from the resolved items when the ACD processes them (the application items come first): the last assignment of the command line (<c>-warning=0</c>, <c>-nowarn</c>, <c>-warning n</c>); they replace the flags
/// of the scan (<c>-error</c> and <c>-warning</c> and <c>-die</c> decide whether the library prints the lines <c>Error: </c>, <c>Warning: </c>, <c>Died: </c>).</item>
/// </list>
/// </summary>
internal sealed record EmbossApplicationQualifiers(bool Version, bool Warning, bool Error, bool Fatal, bool Die, bool Debug)
{
    /// <summary>The text <c>-version</c> prints on the error stream (<c>EMBOSS:6.6.0.0</c>).</summary>
    public const string VersionText = "EMBOSS:6.6.0.0";

    /// <summary><c>acdArgsScan</c>.</summary>
    public static EmbossApplicationQualifiers Scan(IReadOnlyList<string> args)
    {
        bool version = false, warning = true, error = true, fatal = true, die = true, debug = false;
        foreach (string arg in args)
        {
            if (arg.Length == 0 || (arg[0] != '-' && arg[0] != '/'))
                continue;
            string cp = arg[1..];
            if (cp.StartsWith('-'))
                cp = cp[1..];
            if (cp.Length == 0)
                continue;
            switch (cp)
            {
                case "debug": debug = true; break;
                case "nodebug": debug = false; break;
                case "version": version = true; break;
                case "warning": warning = true; break;
                case "nowarning": warning = false; break;
                case "error": error = true; break;
                case "noerror": error = false; break;
                case "-fatal": fatal = true; break;
                case "nofatal": fatal = false; break;
                case "die": die = true; break;
                case "nodie": die = false; break;
            }
        }

        return new EmbossApplicationQualifiers(version, warning, error, fatal, die, debug);
    }

    /// <summary>The flags after the ACD set the application items (<c>acdSetQualAppl</c>: a value given on the command line replaces the flag of the scan).</summary>
    /// <exception cref="EmbossAcdDieException">A value that is no boolean (<c>Invalid Y/N value</c>).</exception>
    public EmbossApplicationQualifiers Resolve(EmbossAcdArgs a)
    {
        return this with { Warning = a.Bool("warning", Warning), Error = a.Bool("error", Error), Fatal = a.Bool("fatal", Fatal), Die = a.Bool("die", Die), Debug = a.Bool("debug", Debug) };
    }

    /// <summary>The lines of the error stream that the library prints with these flags (<c>ajWarn</c>, <c>ajErr</c>, <c>ajDie</c> print only while their flag is on).</summary>
    public IEnumerable<string> Filter(IEnumerable<string> lines)
    {
        foreach (string line in lines)
        {
            if (!Warning && line.StartsWith("Warning: ", StringComparison.Ordinal))
                continue;
            if (!Error && line.StartsWith("Error: ", StringComparison.Ordinal))
                continue;
            if (!Die && line.StartsWith("Died: ", StringComparison.Ordinal))
                continue;
            yield return line;
        }
    }

    /// <summary>The error stream text with the flags applied (the lines of <paramref name="stderr"/> that the library would not print are cut).</summary>
    public string FilterText(string stderr)
    {
        if (Warning && Error && Die)
            return stderr;
        var lines = stderr.Split('\n');
        bool endsWithNewline = stderr.EndsWith('\n');
        var kept = Filter(endsWithNewline ? lines[..^1] : lines).ToList();
        if (kept.Count == 0)
            return "";
        return string.Join('\n', kept) + (endsWithNewline ? "\n" : "");
    }
}
