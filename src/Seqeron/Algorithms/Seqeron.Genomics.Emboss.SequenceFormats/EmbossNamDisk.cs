// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776

namespace Seqeron.Genomics.Emboss.SequenceFormats;

/// <summary>A file the configuration library opened: the name its messages print, the text, and the message the opening printed (a pipe whose command cannot be run).</summary>
internal sealed record EmbossNamFile(string PrintName, string Text, string? OpenMessage = null);

/// <summary>
/// The files the configuration library of EMBOSS 6.6.0 can open with <c>ajFileNewInNameS</c> (<c>ajfile.c</c>): the files of the run (the work directory, which is also the home directory of a run) and the installation directory
/// <c>/usr/share/EMBOSS</c> (<c>emboss.standard</c>, which is part of the port, and the files of <see cref="EmbossRunEnvironment.InstallationFiles"/>). A path is walked as the file system walks it ("//", "." and "..", a component that is
/// a file), a wildcard in the last component stands for the first matching entry (ordinal order), a name that ends in '|' is a command whose output is read, "stdin" is the standard input and a directory ends the run at its first read
/// (B09 WP113c: the server cache files of <c>dbtell -server</c>, the <c>INCLUDE</c> files of the configuration).
/// </summary>
internal sealed class EmbossNamDisk(IReadOnlyDictionary<string, string> files, EmbossRunEnvironment environment)
{
    /// <summary>The installation directory of the reference (<c>namStandardDir</c>).</summary>
    internal const string Installation = "/usr/share/EMBOSS";

    private const string Work = EmbossConfigurationFiles.WorkDirectory;

    // the files at the top of a standard installation that are not part of the port (the cache files of the public servers, the template of emboss.default, the fonts of the plots) and its directories
    private static readonly string[] StandardFiles =
    [
        "server.biomart", "server.dasregistry", "server.dbfetch", "server.dkfz", "server.ebeye", "server.ensembl", "server.ensemblgenomes", "server.entrez", "server.mrs", "server.mrs3", "server.mrs4", "server.srs", "server.wsdbfetch",
        "emboss.default.template", "plstnd5.fnt", "plxtnd5.fnt",
    ];

    private static readonly string[] StandardDirectories = ["acd", "data", "index"];

    private enum Kind { Missing, NotDirectory, File, Directory }

    /// <summary><c>ajFileNewInNameS</c>; null = the file cannot be opened.</summary>
    /// <exception cref="EmbossProgramFatalException">The name is a directory: it opens, and its first read ends the run.</exception>
    /// <exception cref="NotSupportedException">The file is one of the installation that was not given, or the name is a command that would run.</exception>
    internal EmbossNamFile? Open(string name)
    {
        if (name == "stdin")
            return new EmbossNamFile("stdin", environment.Stdin ?? "");
        if (name.EndsWith('|'))
            return Pipe(name);
        string path = name;
        if (path.StartsWith('~'))
        {
            int slash = path.IndexOf('/', StringComparison.Ordinal);
            if ((slash < 0 ? path.Length : slash) > 1)
                return null;                                                            // the home directory of another user: no file of the run
            path = Work + path[1..];
        }

        if (EmbossSeqall.IsWildName(path))
        {
            int cut = path.LastIndexOf('/') + 1;
            string directory = cut == 0 ? "./" : path[..cut], pattern = path[cut..];
            if (Walk(directory, out var at) != Kind.Directory)
                return null;
            string? first = Entries(at).Where(e => EmbossWild.Match(e, pattern)).Order(StringComparer.Ordinal).FirstOrDefault();
            if (first is null)
                return null;
            path = directory + first;
        }

        return Walk(path, out var found) switch
        {
            Kind.Directory => throw EmbossProgramFatalException.UnreadableDirectory(path),
            Kind.File => new EmbossNamFile(path.Replace("//", "/", StringComparison.Ordinal), Text(found)),
            _ => null,
        };
    }

    // ajSysCreateInpipeC: the words of the command are the program and its arguments; a command that cannot be executed prints the error of execvp and the pipe is empty
    private EmbossNamFile Pipe(string name)
    {
        string command = name[..^1];
        if (environment.CommandOutputs is { } outputs && outputs.TryGetValue(command.Trim(), out var output))
            return new EmbossNamFile(name, output);
        string program = command.Split([' ', '\t'], StringSplitOptions.RemoveEmptyEntries) is [var first, ..] ? first : "";
        bool path = program.Contains('/', StringComparison.Ordinal);
        bool runs = environment.ExecutablePrograms is { } executable ? executable.Contains(program) : !path && !program.Contains(':', StringComparison.Ordinal);
        Kind kind = path ? Walk(program, out _) : Kind.Missing;
        bool outside = path && program.StartsWith('/') && kind == Kind.Missing && !program.StartsWith(Installation + "/", StringComparison.Ordinal);
        if (runs || outside)
            throw new NotSupportedException($"The configuration reads the output of the command '{command}': this port runs no external program; give what it writes in {nameof(EmbossRunEnvironment)}.{nameof(EmbossRunEnvironment.CommandOutputs)}.");
        string error = kind switch
        {
            Kind.File or Kind.Directory => "Permission denied",
            Kind.NotDirectory => "Not a directory",
            _ => "No such file or directory",
        };
        return new EmbossNamFile(name, "", $"Error: ajSysCreateInpipeC: execvp ('{command}', NULL) failed: '{error}'\n");
    }

    // the walk of a path: the components from the root ("<WORK>" is the first one of the work directory; a relative name starts there)
    private Kind Walk(string path, out List<string> at)
    {
        at = [];
        string rest = path;
        if (path.StartsWith(Work, StringComparison.Ordinal))
        {
            at.Add(Work);
            rest = path[Work.Length..];
        }
        else if (!path.StartsWith('/'))
        {
            at.Add(Work);
        }

        if (path.Length == 0)
            return Kind.Missing;
        Kind kind = KindOf(at);
        foreach (string part in rest.Split('/', StringSplitOptions.RemoveEmptyEntries))
        {
            if (kind != Kind.Directory)
                return kind == Kind.File ? Kind.NotDirectory : kind;
            if (part == ".")
                continue;
            if (part == "..")
            {
                if (at is [Work])
                    return Kind.Missing;                                                 // above the work directory: no file of the run
                if (at.Count > 0)
                    at.RemoveAt(at.Count - 1);
            }
            else
            {
                at.Add(part);
            }

            kind = KindOf(at);
        }

        return kind == Kind.File && path.EndsWith('/') ? Kind.NotDirectory : kind;
    }

    private Kind KindOf(List<string> at)
    {
        if (at.Count == 0)
            return Kind.Directory;
        if (at[0] == Work)
        {
            if (at.Count == 1)
                return Kind.Directory;
            string name = string.Join('/', at.Skip(1));
            if (files.ContainsKey(name))
                return Kind.File;
            return files.Keys.Any(k => k.StartsWith(name + "/", StringComparison.Ordinal)) ? Kind.Directory : Kind.Missing;
        }

        string[] root = Installation.Split('/', StringSplitOptions.RemoveEmptyEntries);
        if (!at.Take(root.Length).SequenceEqual(root.Take(at.Count), StringComparer.Ordinal))
            return Kind.Missing;
        if (at.Count <= root.Length)
            return Kind.Directory;
        string relative = string.Join('/', at.Skip(root.Length));
        if (relative == "emboss.standard")
            return Kind.File;
        var installed = environment.InstallationFiles;
        if (installed is not null && installed.ContainsKey(relative))
            return Kind.File;
        if (StandardDirectories.Contains(relative) || (installed?.Keys.Any(k => k.StartsWith(relative + "/", StringComparison.Ordinal)) ?? false))
            return Kind.Directory;
        // without the installation a standard file is there but its text is not: the read of it is refused
        return installed is null && (StandardFiles.Contains(relative) || StandardDirectories.Any(d => relative.StartsWith(d + "/", StringComparison.Ordinal))) ? Kind.File : Kind.Missing;
    }

    // the names of the files and directories of a directory
    private IEnumerable<string> Entries(List<string> at)
    {
        IEnumerable<string> paths;
        string directory;
        if (at.Count > 0 && at[0] == Work)
        {
            paths = files.Keys;
            directory = string.Concat(at.Skip(1).Select(p => p + "/"));
        }
        else
        {
            string[] root = Installation.Split('/', StringSplitOptions.RemoveEmptyEntries);
            if (at.Count < root.Length)
                return [root[at.Count]];                                                       // above the installation only the path to it is known
            directory = string.Concat(at.Skip(root.Length).Select(p => p + "/"));
            paths = (environment.InstallationFiles?.Keys ?? StandardFiles.AsEnumerable()).Append("emboss.standard").Concat(StandardDirectories.Select(d => d + "/"));
        }

        return paths
            .Where(k => k.Length > directory.Length && k.StartsWith(directory, StringComparison.Ordinal))
            .Select(k => k[directory.Length..].Split('/')[0])
            .Distinct(StringComparer.Ordinal);
    }

    private string Text(List<string> at)
    {
        if (at[0] == Work)
            return files[string.Join('/', at.Skip(1))];
        string relative = string.Join('/', at.Skip(Installation.Split('/', StringSplitOptions.RemoveEmptyEntries).Length));
        if (environment.InstallationFiles is { } installed && installed.TryGetValue(relative, out string? text))
            return text;
        if (relative == "emboss.standard")
            return EmbossDrcat.ReadResource("emboss.standard.gz");
        throw new NotSupportedException($"{Installation}/{relative} is a file of the EMBOSS installation (third-party data), which is not part of this port: give the files of the installation in EmbossRunEnvironment.InstallationFiles.");
    }
}
