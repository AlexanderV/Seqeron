// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Text.RegularExpressions;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Analysis;

/// <summary>
/// The output file names of the sequence outputs of EMBOSS 6.6.0 (A5-8c3h, B09 WP59): <c>acdOutDirectory</c> / <c>ajDirnameFix</c> (the directory of <c>-osdirectory</c> gets a trailing slash) and
/// <c>ajFileNewOutNamePathS</c> (the directory is put in front of a file name that has no slash; <c>stdout</c> and <c>stderr</c> are never in a directory).
/// </summary>
public static class EmbossOutPath
{
    /// <summary><c>acdOutDirectory</c>: empty stays empty, any other directory ends with a slash.</summary>
    public static string FixDirectory(string? directory)
    {
        if (string.IsNullOrEmpty(directory))
            return "";
        return directory.EndsWith('/') ? directory : directory + "/";
    }

    /// <summary>A written file as a listing of the work directory names it: no empty segments, no "." segments (<c>-odirectory .</c> writes <c>./name</c>, the file is <c>name</c>).</summary>
    public static string Listed(string path)
    {
        var parts = path.Split('/').Where(p => p.Length > 0 && p != ".");
        return (path.StartsWith('/') ? "/" : "") + string.Join('/', parts);
    }

    /// <summary><c>ajFileNewOutNamePathS</c>: the path of the file that is opened.</summary>
    public static string Combine(string directory, string name)
        => directory.Length == 0 || name is "stdout" or "stderr" || name.Contains('/', StringComparison.Ordinal) ? name : directory + name;

    /// <summary>
    /// Whether the directory of a file exists: <paramref name="existing"/> lists the directories (without trailing slash) of the place the program runs in; null means every directory exists.
    /// </summary>
    public static bool DirectoryExists(IReadOnlyCollection<string>? existing, string path)
    {
        int slash = path.LastIndexOf('/');
        if (existing is null || slash < 0)
            return true;
        string dir = slash == 0 ? "/" : path[..slash];
        return dir is "." or "/" or "/dev" || existing.Contains(dir);        // /dev exists where the programs run (-outseq /dev/null)
    }

    /// <summary>Whether <paramref name="path"/> names a directory of the place the program runs in (a path ending in a slash, <c>.</c>, <c>/</c>, or a directory of <paramref name="existing"/>): <c>fopen</c> of it for writing fails with EISDIR (error 21).</summary>
    public static bool IsDirectory(IReadOnlyCollection<string>? existing, string path)
    {
        if (existing is null || path.Length == 0)
            return false;
        string t = path.Length > 1 ? path.TrimEnd('/') : path;
        return t is "." or "/" || existing.Contains(t);
    }

    /// <summary>The messages the library prints when <c>ajSeqoutOpen</c> cannot open the output file of a non-single output (<c>acdSetSeqout</c> then dies: "Bad value for '-qualifier'").</summary>
    public static void OpenFailed(EmbossFeatureReadContext context, string name, string directory, string usa, bool isDirectory = false)
        => OpenFailed(context, name, directory, usa, isDirectory ? 21 : 2);

    /// <summary>The messages of <see cref="OpenFailed(EmbossFeatureReadContext, string, string, string, bool)"/> for the <c>errno</c> <paramref name="error"/> that <c>fopen</c> ended with (2, 20 or 21).</summary>
    public static void OpenFailed(EmbossFeatureReadContext context, string name, string directory, string usa, int error)
    {
        context.Warn($"Failed to open output file '{name}' in directory '{directory}' error:{error} '{ErrorText(error)}'");
        if (directory.Length > 0)
        {
            context.Error($"failed to open filename '{name}' in directory '{directory}'");
            context.Error($"Unable to write sequence to '{directory}{usa}'");
        }
        else
        {
            context.Error($"failed to open filename '{name}'");
            context.Error($"Unable to write sequence to '{usa}'");
        }
    }

    /// <summary>
    /// <c>seqFileReopen</c> of <c>-ossingle</c> in a directory that does not exist: the library warns "Failed to open output file" for every sequence and the writers that print through the file with
    /// <c>ajFmtPrintF</c> die by a segmentation fault, but the DAS and SAM writers write nothing and the program ends normally (measured on 6.6.0: every writer of the library).
    /// </summary>
    public static bool SingleOpenSurvives(EmbossSeqOutFormat format) => format.Writer is "Dasdna" or "Dasseq" or "Sam";

    /// <summary>The warning of a file of <c>-ossingle</c> that cannot be opened.</summary>
    public static void SingleOpenFailed(EmbossFeatureReadContext context, string file, string directory, int error = 2)
        => context.Warn($"Failed to open output file '{file}' in directory '{directory}' error:{error} '{ErrorText(error)}'");

    /// <summary>
    /// <c>acdSetReport</c>: the report file of a program. Without a file name (<paramref name="given"/> null) the default is <c>BASE.EXT</c> (<c>acdOutFilename</c>: <c>-rname</c> with <c>ajStrFmtWord</c> applied, else the saved name of the first input - the name of its first
    /// sequence, lower case -, else <c>outfile</c>; <c>-rextension</c>, else the name of the program); <c>-rdirectory</c> is put in front of a name that has no directory (<c>ajFilenameReplacePathS</c>: unlike the sequence outputs also in front of <c>stdout</c>). A file that is
    /// in a directory that does not exist cannot be opened and the program dies.
    /// </summary>
    /// <returns>The path of the report file; null when the program dies (the messages are in <paramref name="context"/>).</returns>
    public static string? OpenReport(EmbossFeatureReadContext context, string program, string? given, EmbossReportQualifiers? rq, string saved, IReadOnlyCollection<string>? existingDirectories, IReadOnlyDictionary<string, string>? files = null)
    {
        string file;
        if (given is null)
        {
            string name = rq?.Name is { Length: > 0 } n ? FmtWord(n) : saved;
            if (name.Length == 0)
                name = "outfile";
            string ext = rq?.Extension is { Length: > 0 } e ? e : program;
            file = ext.Length > 0 ? name + "." + ext : name;
        }
        else
        {
            file = given;
        }

        if (file.Length == 0)
        {
            context.Error("Report file is required");
            return null;
        }

        string dir = FixDirectory(rq?.Directory);
        if (dir.Length > 0 && !file.Contains('/', StringComparison.Ordinal))
            file = dir + file;
        int error;                                                                                                          // fopen: 2, 20 or 21
        if (files is not null)
            error = OpenError(files, file);
        else
            error = DirectoryExists(existingDirectories, file) ? 0 : 2;
        if (error != 0)
        {
            context.Warn($"Failed to open output file '{file}' error:{error} '{ErrorText(error)}'");
            context.Error($"Unable to open report file '{file}'");
            return null;
        }

        return file;
    }

    // ajStrFmtWord: a string with blanks loses the excess white space and its blanks become underscores; the part before the last colon is cut
    public static string FmtWord(string name)
    {
        string t = name;
        if (t.Length == 0 || t.Any(char.IsWhiteSpace))
            t = Regex.Replace(t.Trim(), "\\s+", " ", RegexOptions.CultureInvariant).Replace(' ', '_');
        if (t.EndsWith(':'))
            t = t[..^1];
        int colon = t.LastIndexOf(':');
        return colon >= 0 ? t[(colon + 1)..] : t;
    }

    /// <summary>
    /// <c>acdSetOutfile</c> of the item <paramref name="item"/> (a text output file): the value, else <paramref name="defaultName"/>; an empty name is refused ("Output file is required"), <c>-odirectory</c> is put in front of a name without a directory,
    /// and a file in a directory that does not exist cannot be opened (the program dies on the item).
    /// </summary>
    /// <exception cref="EmbossAcdDieException">The file cannot be used.</exception>
    public static string OpenOutfile(EmbossAcdArgs a, string item, string defaultName, IReadOnlyDictionary<string, string> files, bool append = false, bool emptyIsDefault = false)
    {
        string outfile = a.OutputValue(item) ?? defaultName;
        if (emptyIsDefault && outfile.Length == 0)
            outfile = defaultName;                                                          // an optional output (nullok) given an empty value is the file of the default name
        if (outfile.Length == 0)
            throw a.Die(item, "Error: Output file is required");
        string odir = FixDirectory(a.RawAssoc(item, "odirectory"));
        if (odir.Length > 0 && !outfile.Contains('/', StringComparison.Ordinal))
            outfile = odir + outfile;
        // a file opened for append (the ACD attribute append, yank -newfile no) is opened with fopen: "stdout" and "stderr" are files of that name and ajWarn is not called
        if (append || outfile is not ("stdout" or "stderr"))
        {
            int error = OpenError(files, outfile);
            if (error != 0)
                throw append
                    ? a.Die(item, $"Error: Unable to open file '{outfile}' for output")
                    : a.Die(item, $"Warning: Failed to open output file '{outfile}' error:{error} '{ErrorText(error)}'", $"Error: Unable to open file '{outfile}' for output");
        }

        a.NoteOpened(outfile, append);
        return outfile;
    }

    /// <summary>The text of an <c>errno</c> the opening of an output file can end with.</summary>
    public static string ErrorText(int error) => error switch
    {
        2 => "No such file or directory",
        20 => "Not a directory",
        _ => "Is a directory",
    };

    /// <summary>
    /// <c>fopen(path, "w")</c> in the work directory of a run whose files are <paramref name="files"/>: 0 when the file can be opened; 2 (<c>ENOENT</c>) when a directory of the path does not exist, 20 (<c>ENOTDIR</c>) when a component
    /// of the path that has to be a directory is a file, 21 (<c>EISDIR</c>) when the path names a directory (also <c>.</c>, <c>..</c> and a path that ends in a slash). The components are looked up from the left, so the first failure decides;
    /// <c>/</c> and <c>/dev</c> are directories, <c>/dev/null</c>, <c>/dev/stdout</c> and <c>/dev/stderr</c> files that can be opened.
    /// </summary>
    public static int OpenError(IReadOnlyDictionary<string, string> files, string path)
    {
        if (path.StartsWith('/'))
        {
            string t = path.TrimEnd('/');
            if (t.Length == 0 || t == "/dev" || path.EndsWith('/') && t.StartsWith("/dev", StringComparison.Ordinal) && !t.StartsWith("/dev/", StringComparison.Ordinal))
                return 21;
            if (t.StartsWith("/dev/null/", StringComparison.Ordinal) || t.StartsWith("/dev/stdout/", StringComparison.Ordinal) || t.StartsWith("/dev/stderr/", StringComparison.Ordinal))
                return 20;
            return 0;
        }

        if (path.Length == 0)
            return 2;                                                  // fopen("") is ENOENT
        var dirs = EmbossReportArgs.ExistingDirectories(files);
        var comps = path.Split('/').Where(p => p.Length > 0).ToList();
        if (comps.Count == 0)
            return 21;
        var cur = new List<string>();
        for (int i = 0; i < comps.Count - 1; i++)
        {
            if (comps[i] == ".")
                continue;
            if (comps[i] == "..")
            {
                if (cur.Count > 0)
                    cur.RemoveAt(cur.Count - 1);
                continue;
            }

            string candidate = string.Join('/', cur.Append(comps[i]));
            if (files.ContainsKey(candidate))
                return 20;
            if (!dirs.Contains(candidate))
                return 2;
            cur.Add(comps[i]);
        }

        string last = comps[^1];
        if (path.EndsWith('/') || last is "." or "..")
            return 21;
        return dirs.Contains(string.Join('/', cur.Append(last))) ? 21 : 0;
    }

    // acdInFileSave (the name of the first sequence, else the USA) + ajFilenameTrimAll + ajStrFmtLower, then ajStrFmtWord of acdOutFilename
    public static string DefaultBaseName(string seqName, string usa)
    {
        if (EmbossAcdArgs.CurrentRun?.NamingInput is { } saved)         // acdInFileSave: an input that is no sequence and stands in front of the sequences names the outputs
            (seqName, usa) = saved;
        string name = TrimAll(seqName.Length > 0 ? seqName : usa).ToLowerInvariant();
        int blank = name.IndexOfAny([' ', '\t', '\n', '\r']);
        name = blank >= 0 ? name[..blank] : name;
        return name.Length > 0 ? name : "outfile";               // acdOutFilename: no name and no saved input name: "outfile"
    }

    // ajFilenameTrimAll
    private static string TrimAll(string name)
    {
        var m = Regex.Match(name, ":([A-Za-z0-9_-]+)$", RegexOptions.CultureInvariant);
        if (m.Success)
            return m.Groups[1].Value;
        m = Regex.Match(name, "([A-Za-z0-9_-]+)[.][A-Za-z0-9_-]+$", RegexOptions.CultureInvariant);
        if (m.Success)
            return m.Groups[1].Value;
        m = Regex.Match(name, "([A-Za-z0-9_-]+)[^A-Za-z0-9_-]*$", RegexOptions.CultureInvariant);
        return m.Success ? m.Groups[1].Value : "";
    }
}
