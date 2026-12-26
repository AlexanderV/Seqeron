// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Text;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

/// <summary>
/// The output files of a program that has several of them, when two name one file (<c>-outfile x -errfile x</c>): the library opens a <c>FILE</c> of its own for every output (mode "w": the file is emptied), each stream keeps its own position and
/// its own buffer of 4096 bytes (the block size of the file system), and the file gets the bytes in the order the buffers are written (when a write no longer fits, and at the close), a later write covering an earlier one at the same position.
/// The name "stdout" is one stream (the standard output of the program), "/dev/stdout" is a stream of its own on the same pipe (its blocks are appended in the order they are written). B09 WP112y2.
/// </summary>
public sealed class EmbossSharedOutputs
{
    private const int Block = 4096;

    private sealed class OutputStream(string name)
    {
        public readonly string Name = name;
        public readonly StringBuilder Buffer = new();
        public int Position;
        public bool Open = true;
    }

    private readonly List<OutputStream> _streams = [];
    private readonly Dictionary<string, StringBuilder> _files = new(StringComparer.Ordinal);
    private readonly StringBuilder _stdout = new();

    /// <summary>Whether two outputs write one thing: the same file of the work directory, or both the standard output.</summary>
    public static bool SameTarget(string? first, string? second) =>
        Target(first) is { } a && Target(second) is { } b && (a == b || (a is "stdout" or "/dev/stdout" && b is "stdout" or "/dev/stdout"));

    private static string? Target(string? name)
    {
        if (name is null or "stdout" or "/dev/stdout")
            return name;
        return EmbossProgramBase.FileKey(name);
    }

    /// <summary>Whether two of the outputs write one thing (<see cref="SameTarget"/>).</summary>
    public static bool AnyShared(params string?[] names) => names.Where((name, i) => names.Skip(i + 1).Any(other => SameTarget(name, other))).Any();

    /// <summary>Opens an output (the order of the calls is the order of the items); "stdout" is the one standard output, null (or a name that is no file of the run and no standard output) an output that is not kept.</summary>
    public int Open(string? name)
    {
        name = Target(name);
        if (name is null)
            return -1;
        if (name == "stdout" && _streams.FindIndex(s => s.Name == "stdout") is var at and >= 0)
            return at;
        _streams.Add(new OutputStream(name));
        if (name is not ("stdout" or "/dev/stdout"))
        {
            // mode "w": the file is emptied (streams that are open on it keep their positions)
            if (_files.TryGetValue(name, out var file))
                file.Clear();
            else
                _files.Add(name, new StringBuilder());
        }

        return _streams.Count - 1;
    }

    /// <summary>One write of the program to the output <paramref name="stream"/>.</summary>
    public void Write(int stream, string text)
    {
        if (stream < 0 || text.Length == 0)
            return;
        var s = _streams[stream];
        s.Buffer.Append(text);
        // the buffer is written when a further character no longer fits (whole blocks; the rest stays in the buffer)
        if (s.Buffer.Length > Block)
            Flush(s, (s.Buffer.Length - 1) / Block * Block);
    }

    /// <summary>Closes the output (the buffer is written). The standard output of the program is not closed (<c>fileClose</c> leaves <c>FILE stdout</c> open): what it holds is written at the exit.</summary>
    public void Close(int stream)
    {
        if (stream < 0 || !_streams[stream].Open || _streams[stream].Name == "stdout")
            return;
        _streams[stream].Open = false;
        Flush(_streams[stream], _streams[stream].Buffer.Length);
    }

    private void Flush(OutputStream s, int length)
    {
        if (length == 0)
            return;
        string bytes = s.Buffer.ToString(0, length);
        s.Buffer.Remove(0, length);
        if (s.Name is "stdout" or "/dev/stdout")
        {
            _stdout.Append(bytes);
            return;
        }

        var file = _files[s.Name];
        for (int i = 0; i < bytes.Length; i++)
        {
            int at = s.Position + i;
            if (at < file.Length)
                file[at] = bytes[i];
            else
            {
                file.Append('\0', at - file.Length);
                file.Append(bytes[i]);
            }
        }

        s.Position += bytes.Length;
    }

    /// <summary>The result of a program with the standard output and these files taken from the streams (a result whose standard output holds other text than these outputs passes it as <paramref name="stdoutBefore"/>).</summary>
    public EmbossRunResult Apply(EmbossRunResult result, string stdoutBefore = "")
    {
        var (stdout, files) = Result();
        var all = new Dictionary<string, string>(result.Files, StringComparer.Ordinal);
        all.Remove("/dev/stdout");                                              // a stream of the pipe is no file: what it wrote is in the standard output
        foreach (var (name, content) in files)
            all[name] = content;
        return result with { Stdout = stdoutBefore + stdout, Files = all };
    }

    /// <summary>The standard output and the files, after every output still open is closed in the order of the opens (the standard output last: it is written at the exit).</summary>
    public (string Stdout, Dictionary<string, string> Files) Result()
    {
        for (int i = 0; i < _streams.Count; i++)
            Close(i);
        foreach (var process in _streams.Where(s => s.Name == "stdout"))
            Flush(process, process.Buffer.Length);                                 // the exit
        return (_stdout.ToString(), _files.ToDictionary(f => f.Key, f => f.Value.ToString(), StringComparer.Ordinal));
    }
}
