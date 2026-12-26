// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Collections;
using System.Diagnostics.CodeAnalysis;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

/// <summary>
/// The work directory of one run as its programs see it when a file is both read and written (<c>-sequence x -outseq x</c>): an output is opened with mode "w", so the file is empty from that moment. What was read before stays read
/// (an input that the library reads whole when it sets the item: a set, a matrix, a codon table); a stream of sequences keeps the blocks of 4096 bytes its <c>FILE</c> holds and then reads what the file holds by then (the blocks the output has
/// written past that position, mostly nothing); an input that is read after the outputs are open finds an empty file. B09 WP112y2.
/// An alignment or report output gives its text as it stands at the moment the stream asks (<see cref="Live"/>), so a program that reads its own output finds what the reference has flushed by then; the other outputs give the text of the run before
/// (<see cref="Previous"/>). B09 WP112z.
/// </summary>
internal sealed class EmbossRunDisk
{
    internal const int Block = 4096;

    private readonly Dictionary<string, Func<string>> _outputs = new(StringComparer.Ordinal);
    private readonly List<(string Name, EmbossFeatureLines Lines, string Text)> _readers = [];       // the streams of sequences of the run
    private readonly HashSet<string> _read = new(StringComparer.Ordinal);                  // the files looked up before an output opened them
    private readonly Dictionary<string, int> _held = new(StringComparer.Ordinal);          // the bytes the stream of such a file holds
    private readonly HashSet<string> _late = new(StringComparer.Ordinal);                  // inputs the program reads when its outputs are open
    private readonly HashSet<string> _live = new(StringComparer.Ordinal);                  // the files whose output gives its text as written so far
    private readonly HashSet<string> _shared = new(StringComparer.Ordinal);                // the files two outputs opened

    private readonly Dictionary<string, Func<string>> _written = new(StringComparer.Ordinal);      // every output that gives its whole text: what is left of it when a fatal error ends the run

    /// <summary>What the outputs of the run before this one wrote, by the name of the file: a program whose output is made at its end has written that much by the time the input is read back.</summary>
    public IReadOnlyDictionary<string, string> Previous { get; init; } = new Dictionary<string, string>();

    /// <summary>The bytes of a stream that are in the file: whole blocks, the rest is in the buffer of the <c>FILE</c>.</summary>
    public static string Blocks(string text) => text.Length > Block ? text[..((text.Length - 1) / Block * Block)] : "";

    /// <summary><see cref="Blocks(string)"/> of the text a writer holds.</summary>
    public static string Blocks(System.Text.StringBuilder text) => text.Length > Block ? text.ToString(0, (text.Length - 1) / Block * Block) : "";

    /// <summary>
    /// Whether the run has to be repeated: a stream found the end of its truncated file although the output of the file, as this run wrote it (<paramref name="written"/>), holds blocks past the position of the stream - the reference reads them
    /// (a program that reads its own output).
    /// </summary>
    public bool ReadsBack(IReadOnlyDictionary<string, string> written) =>
        _readers.Exists(r => r.Lines.Starved is { } at && !_live.Contains(r.Name) && written.TryGetValue(r.Name, out string? output) && Blocks(output).Length > at
            && Blocks(output) != Blocks(Previous.GetValueOrDefault(r.Name, "")));

    /// <summary>The files the outputs of the run have opened: they are files of their directories (a wildcard input that is read after they are open lists them).</summary>
    public IEnumerable<string> OutputNames => _outputs.Keys;

    /// <summary>Whether an output of the run holds the file <paramref name="name"/>.</summary>
    public bool IsOutput(string name) => _outputs.Count > 0 && _outputs.ContainsKey(EmbossOutPath.Listed(name));

    /// <summary>An output opened <paramref name="name"/>; <paramref name="written"/> gives the bytes it has written to the file at any later moment (null: none before the program ends).</summary>
    public void Open(string name, Func<string>? written = null)
    {
        if (name.Length == 0 || name is "stdout" or "stderr" || name.StartsWith('/'))
            return;
        string key = EmbossOutPath.Listed(name);
        bool first = !_outputs.ContainsKey(key);
        if (!first)
        {
            // two outputs of one name: the file is no longer the text of one of them
            _shared.Add(key);
            if (_live.Remove(key))
                _outputs.Remove(key);
        }

        _written.TryAdd(key, static () => "");                                             // the file exists from now on, although a fatal error ends the run before a byte is written
        if (written is not null)
            _outputs[key] = written;
        else
            _outputs.TryAdd(key, () => Blocks(Previous.GetValueOrDefault(key, "")));
        if (!first)
            return;
        foreach (var (_, lines, text) in _readers.Where(r => r.Name == key))
            _held[key] = Math.Max(_held.GetValueOrDefault(key), lines.Truncate(text, () => _outputs[key](), 0));
    }

    /// <summary>
    /// The output that opened <paramref name="name"/> gives the whole text it has written at any moment through <paramref name="written"/> (the file holds its whole blocks). Ignored for a name no output opened and for a name two outputs
    /// opened.
    /// </summary>
    public void Live(string name, Func<string> written)
    {
        Keep(name, written);
        string key = EmbossOutPath.Listed(name);
        if (!_outputs.ContainsKey(key) || _shared.Contains(key))
            return;
        _live.Add(key);
        _outputs[key] = () => Blocks(written());
    }

    /// <summary>The output <paramref name="name"/> (a file, <c>stdout</c> or <c>stderr</c>) holds <paramref name="written"/> at any moment (the whole text, what is still in the buffer of the <c>FILE</c> included).</summary>
    public void Keep(string name, Func<string> written)
    {
        if (name.Length > 0 && !name.StartsWith('/'))
            _written[name is "stdout" or "stderr" ? name : EmbossOutPath.Listed(name)] = written;
    }

    /// <summary>
    /// What the outputs hold when a fatal error ends the run (<c>ajFatal</c> calls <c>exit</c>, which writes the buffers out): nothing that the program would have written afterwards, no end of a report or of an alignment file.
    /// </summary>
    public (string Stdout, string Stderr, IReadOnlyDictionary<string, string> Files) Written()
    {
        var files = _written.Where(w => w.Key is not ("stdout" or "stderr")).ToDictionary(w => w.Key, w => w.Value(), StringComparer.Ordinal);
        return (_written.TryGetValue("stdout", out var o) ? o() : "", _written.TryGetValue("stderr", out var e) ? e() : "", files);
    }

    /// <summary>The input <paramref name="name"/> is one the program reads after its outputs are open (an <c>infile</c>, a data file, a list of names) and an output of the command line names it: it is read empty.</summary>
    public void ReadLate(string name) => _late.Add(EmbossOutPath.Listed(name));

    /// <summary>A reader of the lines of the file <paramref name="name"/> (its text when it was opened); returns the lines the reader has to use.</summary>
    public void Read(string name, EmbossFeatureLines lines, string text)
    {
        string key = EmbossOutPath.Listed(name);
        _readers.Add((key, lines, text));
        if (_outputs.TryGetValue(key, out _))
            lines.Truncate(text, () => _outputs[key](), _held.GetValueOrDefault(key));     // read again, or opened after the output: what the first stream holds, then what the output has written
    }

    /// <summary>The files of the run for the readers that look a file up when they need it: a file an output holds is empty.</summary>
    public IReadOnlyDictionary<string, string> View(IReadOnlyDictionary<string, string> files) => new Files(files, this);

    private sealed class Files(IReadOnlyDictionary<string, string> files, EmbossRunDisk disk) : IReadOnlyDictionary<string, string>
    {
        public string this[string key] => TryGetValue(key, out string? value) ? value : throw new KeyNotFoundException(key);

        public IEnumerable<string> Keys => files.Keys;

        public IEnumerable<string> Values => files.Keys.Select(k => this[k]);

        public int Count => files.Count;

        public bool ContainsKey(string key) => files.ContainsKey(Found(key));

        // fopen: "./name" and "dir/./name" are the file "name" / "dir/name" (a name that ends in a slash is no file)
        private string Found(string key) => files.ContainsKey(key) || key.EndsWith('/') ? key : EmbossOutPath.Listed(key);

        public bool TryGetValue(string key, [MaybeNullWhen(false)] out string value)
        {
            key = Found(key);
            if (!files.TryGetValue(key, out value))
                return false;
            string name = EmbossOutPath.Listed(key);
            if (disk._late.Contains(name) || (disk.IsOutput(name) && !disk._read.Contains(name)))
                value = "";
            else if (!disk.IsOutput(name))
                disk._read.Add(name);
            return true;
        }

        public IEnumerator<KeyValuePair<string, string>> GetEnumerator() => files.Keys.Select(k => new KeyValuePair<string, string>(k, this[k])).GetEnumerator();

        IEnumerator IEnumerable.GetEnumerator() => GetEnumerator();
    }
}
