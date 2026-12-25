// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Globalization;
using System.Numerics;
using System.Text;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Infrastructure;

/// <summary>The string conversions of <c>ajstr.c</c> as the feature readers use them (<c>ajStrToInt</c>, <c>ajStrToUint</c>, <c>ajStrToFloat</c>, <c>ajStrToHex</c>: the whole string must be a number, else the value is 0 and the result false).</summary>
public static class CStr
{
    private static bool Scan(string s, int radix, out BigInteger value)
    {
        value = BigInteger.Zero;
        int i = 0;
        while (i < s.Length && EmbossSeqFeatureTable.IsCSpace(s[i]))
            i++;
        bool neg = false;
        if (i < s.Length && s[i] is '+' or '-')
        {
            neg = s[i] == '-';
            i++;
        }

        if (radix == 16 && i + 1 < s.Length && s[i] == '0' && s[i + 1] is 'x' or 'X' && i + 2 < s.Length && Uri.IsHexDigit(s[i + 2]))
            i += 2;
        int start = i;
        BigInteger v = BigInteger.Zero;
        while (i < s.Length)
        {
            int d = s[i] switch { >= '0' and <= '9' => s[i] - '0', >= 'a' and <= 'f' => s[i] - 'a' + 10, >= 'A' and <= 'F' => s[i] - 'A' + 10, _ => 99 };
            if (d >= radix)
                break;
            v = v * radix + d;
            i++;
        }

        if (i == start || i != s.Length)
            return false;
        value = neg ? -v : v;
        return true;
    }

    /// <summary><c>ajStrToInt</c> (<c>strtol</c> base 10, clamped to the range of an <c>int</c>; a value beyond <c>long</c> fails).</summary>
    public static bool ToInt(string? s, out int value)
    {
        value = 0;
        if (string.IsNullOrEmpty(s) || !Scan(s, 10, out var v) || v > long.MaxValue || v < long.MinValue)
            return false;
        value = (int)Math.Clamp((long)v, int.MinValue, int.MaxValue);
        return true;
    }

    /// <summary><c>ajStrToHex</c>.</summary>
    public static bool ToHex(string? s, out int value)
    {
        value = 0;
        if (string.IsNullOrEmpty(s) || !Scan(s, 16, out var v) || v > long.MaxValue || v < long.MinValue)
            return false;
        value = (int)Math.Clamp((long)v, int.MinValue, int.MaxValue);
        return true;
    }

    /// <summary><c>ajStrToUlong</c> (<c>strtoul</c>: a minus sign wraps).</summary>
    public static bool ToUlong(string? s, out ulong value)
    {
        value = 0;
        if (string.IsNullOrEmpty(s) || !Scan(s, 10, out var v))
            return false;
        BigInteger two64 = BigInteger.One << 64;
        if (v < 0)
            v += two64;
        if (v < 0 || v >= two64)
            return false;
        value = (ulong)v;
        return true;
    }

    /// <summary><c>ajStrToUint</c> (<c>strtoul</c>: a minus sign wraps).</summary>
    public static bool ToUint(string? s, out uint value)
    {
        value = 0;
        if (string.IsNullOrEmpty(s) || !Scan(s, 10, out var v))
            return false;
        BigInteger two64 = BigInteger.One << 64;
        if (v < 0)
            v += two64;
        if (v < 0 || v >= two64)
            return false;
        value = unchecked((uint)(ulong)v);
        return true;
    }

    /// <summary><c>ajStrToFloat</c> (<c>strtod</c> of the whole string; a value beyond the range of a <c>float</c> fails).</summary>
    public static bool ToFloat(string? s, out float value)
    {
        value = 0f;
        if (string.IsNullOrEmpty(s))
            return false;
        string t = s.TrimStart(' ', '\t', '\n', '\r', '\f', '\v');
        if (t.Length == 0)
            return false;
        string lower = t.ToLowerInvariant();
        string body = lower.TrimStart('+', '-');
        if (t.Length - body.Length > 1)
            return false;
        if (body == "nan" || (body.StartsWith("nan(", StringComparison.Ordinal) && body.EndsWith(')')))
        {
            value = lower.StartsWith('-') ? -float.NaN : float.NaN;
            return true;
        }

        if (body is "inf" or "infinity")
            return false;                                      // beyond FLT_MAX
        double d;
        if (body.StartsWith("0x", StringComparison.Ordinal))
        {
            // strtod reads a hexadecimal floating point number: 0x h[.h] [p[+-]d]
            var hex = Regex.Match(t, @"^([+-]?)0[xX]([0-9a-fA-F]*)(?:\.([0-9a-fA-F]*))?(?:[pP]([+-]?[0-9]+))?\z", RegexOptions.CultureInvariant);
            if (!hex.Success || hex.Groups[2].Length + hex.Groups[3].Length == 0)
                return false;
            double mantissa = 0;
            foreach (char c in hex.Groups[2].Value + hex.Groups[3].Value)
                mantissa = (mantissa * 16) + Convert.ToInt32(c.ToString(), 16);
            int exponent = hex.Groups[4].Success ? (int)Math.Clamp(long.Parse(hex.Groups[4].Value, CultureInfo.InvariantCulture), -100000, 100000) : 0;
            int shift = exponent - (4 * hex.Groups[3].Length);
            d = Math.ScaleB(mantissa, shift);
            if (hex.Groups[1].Value == "-")
                d = -d;
            if (mantissa != 0 && Math.Abs(d) < 2.2250738585072014e-308)
            {
                // ERANGE of strtod: the result is below the smallest normal number and not exact
                var m = new BigInteger(mantissa);
                int low = shift + 1074;
                if (low < 0 && !(m % (BigInteger.One << -low)).IsZero)
                    return false;
            }
        }
        else
        {
            if (!Regex.IsMatch(t, @"^[+-]?([0-9]+\.?[0-9]*|\.[0-9]+)([eE][+-]?[0-9]+)?\z", RegexOptions.CultureInvariant))
                return false;
            if (!double.TryParse(t, NumberStyles.Float, CultureInfo.InvariantCulture, out d))
                return false;
            if (UnderflowsInexactly(t, d))
                return false;                                  // ERANGE of strtod (the result is zero or a subnormal number that is not exact)
        }

        if (double.IsInfinity(d))
            return false;                                      // ERANGE
        if (d > float.MaxValue || d < -float.MaxValue)
            return false;
        value = (float)d;
        return true;
    }

    // strtod sets ERANGE when a decimal number below the smallest normal double is not exactly the double it reads
    private static bool UnderflowsInexactly(string t, double d)
    {
        if (Math.Abs(d) >= 2.2250738585072014e-308)
            return false;
        var m = Regex.Match(t, @"^[+-]?([0-9]*)\.?([0-9]*)(?:[eE]([+-]?[0-9]+))?\z", RegexOptions.CultureInvariant);
        string digits = (m.Groups[1].Value + m.Groups[2].Value).TrimStart('0');
        if (digits.Length == 0)
            return false;                                      // zero
        BigInteger mant = BigInteger.Parse(digits, CultureInfo.InvariantCulture);
        long exp10 = (m.Groups[3].Success ? Math.Clamp(long.Parse(m.Groups[3].Value, CultureInfo.InvariantCulture), -100000, 100000) : 0) - m.Groups[2].Length;
        if (d == 0 || exp10 > 0)
            return true;
        // exact iff mant * 10^exp10 * 2^1074 == k (k = d * 2^1074, an integer)
        BigInteger k = new BigInteger(Math.Abs(Math.ScaleB(d, 1074)));
        return mant * (BigInteger.One << 1074) != k * BigInteger.Pow(10, (int)-exp10);
    }
}

/// <summary>
/// The line buffer of a feature file (<c>AjPFilebuff</c> of <c>ajfile.c</c>: <c>ajBuffreadLine</c>, <c>ajFilebuffClear</c>, <c>ajFilebuffReset</c>, <c>ajFilebuffSetUnbuffered</c>, <c>ajFilebuffIsEmpty</c>): a line read from the file is kept in the buffer until the
/// buffer is cleared (so that another reader can try the same lines after a reset); an UNBUFFERED buffer keeps nothing but the last line of a clear that keeps one. Whether the file was read to its end (<see cref="End"/>) decides what the
/// feature input does after a reader found no feature. A5-8c3e, B09 F241.
/// </summary>
public sealed class EmbossFeatureLines(IReadOnlyList<string> lines)
{
    private readonly List<string> _buffer = [];
    private readonly List<bool> _bufferSynthetic = [];
    private bool _lastSynthetic;
    private int _filePos;
    private int _pos;
    private int _fileIndex;
    private string? _lastRead;
    private bool _lastReadSynthetic;

    // the file an output of the run has truncated: the lines the stream already holds, then what the output has written past its position (EmbossRunDisk)
    private List<string>? _held;
    private Func<string>? _written;
    private int _offset;
    private string _partial = "";
    private bool _writtenEnd;

    /// <summary>The position at which the stream of a truncated file found its end; null while it has not.</summary>
    internal int? Starved { get; private set; }

    private IReadOnlyList<string> Source => _held ?? lines;

    /// <summary>
    /// An output opened the file these lines are read from (its text then was <paramref name="text"/>): the stream keeps the blocks of 4096 bytes it has read (at least <paramref name="held"/> bytes: those of the stream that read the file before);
    /// what follows is what <paramref name="written"/> holds past them when they are used up. Returns the bytes kept.
    /// </summary>
    internal int Truncate(string text, Func<string> written, int held)
    {
        if (FileEnds is not null || _written is not null)
            return 0;
        int consumed = 0;
        for (int i = 0; i < _filePos && consumed < text.Length; i++)
        {
            int end = text.IndexOf('\n', consumed);
            consumed = end < 0 ? text.Length : end + 1;
        }

        int blocks = (consumed + EmbossRunDisk.Block - 1) / EmbossRunDisk.Block;
        _written = written;
        _offset = Math.Min(text.Length, Math.Max(held, blocks * EmbossRunDisk.Block));
        _writtenEnd = End;                                       // the end of the file was found: stdio does not read again
        _held = [.. lines.Take(_filePos)];
        Hold(text[consumed.._offset]);
        return _offset;
    }

    private void Hold(string chunk)
    {
        var parts = (_partial + chunk).Split('\n');
        _partial = parts[^1];
        for (int i = 0; i + 1 < parts.Length; i++)
            _held!.Add(parts[i] + "\n");
    }

    // the next blocks of the truncated file; a read that finds nothing is the end of the file for good
    private void Refill()
    {
        while (_filePos >= _held!.Count)
        {
            string now = _writtenEnd ? "" : _written!();
            if (now.Length > _offset)
            {
                string chunk = now.Substring(_offset, Math.Min(EmbossRunDisk.Block, now.Length - _offset));
                _offset += chunk.Length;
                Hold(chunk);
                continue;
            }

            _writtenEnd = true;
            Starved ??= _offset;
            if (_partial.Length == 0)
                return;
            _held.Add(_partial + "\n");
            _partial = "";
        }
    }

    /// <summary>
    /// The end (exclusive) of every file in <c>lines</c> when the lines are those of a LIST of files (<c>ajFilebuffNewListinList</c>: the files of a database directory); null = one file. A read past the end of a file finds the end of the file while
    /// the buffer holds lines; when the buffer is clear the next file is opened and read (<c>ajBuffreadLinePos</c>, <c>ajFileReopenNext</c>).
    /// </summary>
    public IReadOnlyList<int>? FileEnds { get; init; }

    /// <summary>The indexes of the lines whose line end was added by this reader (the last line of a text that does not end with a line feed): the text of such a line is stored without it.</summary>
    public IReadOnlySet<int>? Synthetic { get; init; }

    /// <summary>The last line returned was one whose line end this reader added.</summary>
    public bool LastSynthetic => _lastSynthetic;

    private int CurrentFileEnd => FileEnds is null ? Source.Count : FileEnds[_fileIndex];

    private bool HasMoreFiles => FileEnds is not null && _fileIndex + 1 < FileEnds.Count;

    /// <summary>The file was read up to its end (<c>File-&gt;End</c>: a read found no more lines).</summary>
    public bool End { get; private set; }

    /// <summary>The buffer retains no lines (<c>Nobuff</c>).</summary>
    public bool Unbuffered { get; private set; }

    /// <summary>Where the reading stands (lines taken from the file, position in the buffer, lines in the buffer): a loop that does not change it never ends.</summary>
    public (int File, int Position, int Buffered) State => (_filePos, _pos, _buffer.Count);

    private bool _loaded;

    /// <summary>The lines of the buffer that have not been read.</summary>
    internal IReadOnlyList<string> Unread => _buffer.GetRange(_pos, _buffer.Count - _pos);

    /// <summary>The buffer of a file that has been loaded whole (<c>ajFilebuffLoadAll</c> of a reply of a server): every line is held, the end of the file was found; it cannot be read again from its start.</summary>
    internal static EmbossFeatureLines Loaded(IReadOnlyList<string> lines, string last, IReadOnlySet<int>? synthetic = null)
    {
        var buffer = new EmbossFeatureLines(lines) { _loaded = true, _lastRead = last, End = true, Synthetic = synthetic };
        buffer._buffer.AddRange(lines);
        buffer._bufferSynthetic.AddRange(lines.Select((_, i) => synthetic?.Contains(i) ?? false));
        buffer._filePos = lines.Count;
        return buffer;
    }

    /// <summary>A buffer that has lines and no file behind it (<c>ajFilebuffNewNofile</c> with <c>ajFilebuffLoadS</c>): the end of a file is never found, and a reader that moves in the file dies.</summary>
    internal static EmbossFeatureLines Nofile(IReadOnlyList<string> lines, IReadOnlySet<int>? synthetic = null)
    {
        var buffer = Loaded(lines, "", synthetic);
        buffer._nofile = true;
        buffer.End = false;
        return buffer;
    }

    private bool _nofile;

    /// <summary>A format reader moves in the file of the buffer (<c>ajFileSeek</c>).</summary>
    /// <exception cref="InvalidOperationException">There is no file: the reference program dies.</exception>
    internal void SeekFile()
    {
        if (_nofile)
            throw new InvalidOperationException("The reference program dies by a fault: the format reader moves in the file of the input, and the lines of an SQL database have no file.");
    }

    /// <summary>The lines of a text: split at line feeds; a carriage return stays at the end of its line (<c>ajBuffreadLine</c> keeps the line end).</summary>
    public static EmbossFeatureLines FromText(string text)
    {
        var parts = new List<string>(text.Split('\n'));
        if (parts.Count > 0 && parts[^1].Length == 0)
            parts.RemoveAt(parts.Count - 1);
        return new EmbossFeatureLines(parts);
    }

    /// <summary><c>ajBuffreadLine</c>.</summary>
    public string? Next()
    {
        if (_pos < _buffer.Count)
        {
            _lastSynthetic = _bufferSynthetic[_pos];
            return _buffer[_pos++];
        }

        if (_written is not null && _filePos >= _held!.Count)
            Refill();
        while (_filePos >= CurrentFileEnd)
        {
            if (_nofile)
                return null;                                        // there is no file to find the end of

            // the end of the file: with lines in the buffer this is the end the reader sees; with a clear buffer the next file of the list goes on
            End = true;
            if (_buffer.Count > 0 || !HasMoreFiles)
                return null;

            _fileIndex++;
            bool missing = Missing?.Contains(_fileIndex) == true;
            SetStreamClosed(missing);
            if (missing)
                return null;                                        // freopen fails: the read finds the end; the next one goes on with the file that follows
            End = false;
        }

        bool synthetic = Synthetic?.Contains(_filePos) ?? false;
        string l = Source[_filePos++];
        _lastRead = l;
        _lastReadSynthetic = synthetic;
        _lastSynthetic = synthetic;
        if (Unbuffered)
            return l;
        _buffer.Add(l);
        _bufferSynthetic.Add(synthetic);
        _pos++;
        return l;
    }

    /// <summary>The lines that are still to be read; they are taken from the file into the buffer and are read as before (a reader that has to know where it will stop).</summary>
    internal IReadOnlyList<string> ReadAhead()
    {
        bool unbuffered = Unbuffered;
        Unbuffered = false;
        int at = _pos;
        var ahead = new List<string>();
        while (Next() is { } line)
            ahead.Add(line);
        _pos = at;
        Unbuffered = unbuffered;
        return ahead;
    }

    /// <summary><c>ajFilebuffClear</c> with <paramref name="keep"/> lines: the lines before the last <paramref name="keep"/> read ones are dropped and the next read starts at the first kept one (the last line read is "given back").</summary>
    public void Clear(int keep)
    {
        int first = keep < 0 ? _buffer.Count : _pos - keep;
        if (first < 0)
            first = 0;
        if (Unbuffered && _pos == _buffer.Count)
            first = _pos;
        int removed = Math.Min(first, _buffer.Count);
        _buffer.RemoveRange(0, removed);
        _bufferSynthetic.RemoveRange(0, removed);
        _pos = 0;
        if (Unbuffered && _buffer.Count == 0 && keep == 1 && _lastRead is not null)
        {
            _buffer.Add(_lastRead);                 // unbuffered: only the last line read can be kept
            _bufferSynthetic.Add(_lastReadSynthetic);
        }
    }

    /// <summary><c>ajFilebuffReset</c>: the next read starts at the first line of the buffer.</summary>
    public void Reset() => _pos = 0;

    /// <summary>The buffer is cleared and the file is read again from its first line (<c>ajFilebuffClear(buff, -1); buff-&gt;Fpos = 0; ajFileSeek(buff-&gt;File, 0L, 0)</c>).</summary>
    public void Rewind()
    {
        SeekFile();
        _buffer.Clear();
        _bufferSynthetic.Clear();
        _pos = 0;
        if (_loaded)
            return;                                             // the seek of a connection fails: nothing is read again
        _filePos = 0;
        _fileIndex = 0;
        End = false;
    }

    /// <summary>The buffer holds lines and all of them have been read: a line appended to it now is never reached by the read pointer (<c>ajFilebuffLoadS</c> moves it only in an empty buffer), and the next read dies.</summary>
    internal bool AllReadLinesHeld => _buffer.Count > 0 && _pos >= _buffer.Count;

    /// <summary><c>ajFilebuffSetUnbuffered</c>.</summary>
    public void SetUnbuffered() => Unbuffered = true;

    /// <summary><c>ajFilebuffSetBuffered</c>.</summary>
    public void SetBuffered() => Unbuffered = false;

    /// <summary><c>ajFilebuffIsEmpty</c>: nothing is left in the buffer and the file was read to its end.</summary>
    public bool IsEmpty => _pos >= _buffer.Count && (End || _nofile) && !HasMoreFiles;

    /// <summary>The indexes (in <see cref="FileEnds"/>) of the files of the list that cannot be opened.</summary>
    internal IReadOnlySet<int>? Missing { get; set; }

    /// <summary>The last file the reading went on to could not be opened: the stream is closed, and the library dies when it closes the list.</summary>
    internal bool StreamClosed { get; private set; }

    private void SetStreamClosed(bool closed)
    {
        StreamClosed = closed;
        EmbossRunEnvironment.Current.FileList.Set(this, closed);
    }

    /// <summary>A read found the end of one file of a list and does not go on with the next one (the buffer holds lines): <c>ajFilebuffIsEmpty</c> stays false.</summary>
    internal bool StalledBeforeNextFile => HasMoreFiles && _filePos >= CurrentFileEnd;

    /// <summary>The lines are those of a list of files and the file that is open has given its last line.</summary>
    internal bool AtEndOfOpenFile => FileEnds is not null && _pos >= _buffer.Count && _filePos >= CurrentFileEnd;

    /// <summary><c>ajFilebuffIsEnded</c>: the end of the file was reached and the buffer holds no line at all.</summary>
    public bool IsEnded => End && _buffer.Count == 0;

    /// <summary>The file is at its end with nothing buffered (no more line can be read).</summary>
    public bool AtEnd => _pos >= _buffer.Count && _filePos >= Source.Count;
}

/// <summary>A static tokenizer of <c>ajstr.c</c> (<c>AjPStrTok</c>): the leading delimiters are skipped, a token ends at the next delimiter and ALL the delimiters after it are skipped.</summary>
public sealed class StrTok
{
    private readonly string _s;
    private string _delim;
    private int _pos;

    public StrTok(string s, string delim)
    {
        _s = s;
        _delim = delim;
        _pos = Span(0);
    }

    private int Span(int from)
    {
        int p = from;
        while (p < _s.Length && _delim.Contains(_s[p], StringComparison.Ordinal))
            p++;
        return p;
    }

    /// <summary><c>ajStrTokenNextParse</c> (<paramref name="delim"/> null keeps the delimiters; <c>ajStrTokenNextParseC</c> sets them).</summary>
    public bool Next(out string token, string? delim = null)
    {
        if (delim is not null)
            _delim = delim;
        token = "";
        if (_pos >= _s.Length)
            return false;
        int q = _pos;
        int p = q;
        while (p < _s.Length && !_delim.Contains(_s[p], StringComparison.Ordinal))
            p++;
        token = _s[q..p];
        _pos = Span(p);
        return true;
    }

    /// <summary><c>ajStrTokenStepC</c>: the next token is skipped (the delimiters are set first); false when there is none.</summary>
    public bool Step(string delim) => Next(out _, delim);

    /// <summary><c>ajStrTokenRestParse</c>.</summary>
    public bool Rest(out string rest)
    {
        rest = "";
        if (_pos >= _s.Length)
            return false;
        rest = _s[_pos..];
        _pos = _s.Length;
        return true;
    }
}
