using System.Buffers;
using System.Globalization;
using System.Text;
using System.Text.Unicode;

namespace SuffixTree.Esa.External;

/// <summary>What a <see cref="FastaReader"/> produces: the cleaned letters, in pieces, and the records, as they are met. The two calls are not ordered against each other (the letters of a record may reach the sink after the call that announces the next one).</summary>
internal interface IFastaSink
{
    /// <summary>The cleaned letters of one piece of input (the span is valid until the call returns).</summary>
    void Letters(ReadOnlySpan<byte> letters);

    /// <summary>A record starts: its name (the bytes of the header line after <c>&gt;</c>, valid UTF-8; the span is valid until the call returns) and the position in the cleaned text where its first letter is or would be.</summary>
    void Record(ReadOnlySpan<byte> name, long start);
}

/// <summary>
/// The FASTA reader of ADR-005 section 7.2: a streaming state machine over pieces of input of any size (a piece may cut a line, a CRLF, a header or the byte order mark anywhere; the result does not depend on where). A line is judged by its first byte
/// (<c>&gt;</c> a header, <c>;</c> a comment, LF or CR LF a blank line, a CR that is not followed by LF an error, anything else a sequence line); the bytes of a sequence line are looked for with the vectorised searches of the span (the line end with <c>IndexOf</c>, the first byte that is not a
/// letter that stays as it is with <c>IndexOfAnyExcept</c>) and the line is copied; only a line that has a letter to fold, or a byte to refuse, goes through the 256-entry map. The memory is the buffer of one piece of cleaned letters (at most <see cref="PieceBytes"/>) and the buffer of one name (at most
/// <see cref="MaxNameBytes"/>): nothing grows with the number of records, and no string is made. The grammar and the order in which errors are judged are those of <see cref="FastaOptions"/> and ADR-005 section 7.2; an error is <see cref="FastaFailure"/>.
/// </summary>
internal sealed class FastaReader
{
    /// <summary>The longest name of a record, in bytes.</summary>
    internal const int MaxNameBytes = 1 << 20;

    /// <summary>The most input that is processed at once (a larger piece is cut): the buffer of cleaned letters is at most this long.</summary>
    internal const int PieceBytes = 1 << 16;

    private const byte Lf = (byte)'\n';
    private const byte Cr = (byte)'\r';
    private const string CrMessage = "a CR that is not followed by LF (a line ends with LF or CR LF)";
    private const string BeforeHeaderMessage = "sequence data before the first header line (a header line starts with '>')";

    private enum State : byte
    {
        LineStart,
        Header,
        Sequence,
        Done,
    }

    private static readonly byte[] s_bom = [0xEF, 0xBB, 0xBF];

    private readonly IFastaSink _sink;
    private readonly bool _collect;
    private readonly bool _first;
    private readonly int _separator;
    private readonly short[] _map = new short[256];
    private readonly SearchValues<byte> _plain;
    private byte[] _clean = [];
    private int _cleanLength;
    private byte[] _name = [];
    private int _nameLength;
    private bool _nameTooLong;
    private long _headerOffset;
    private State _state = State.LineStart;
    private int _bomMatched;
    private bool _atStart = true;
    private bool _crPending;
    private long _crOffset;
    private bool _dead;
    private long _recordStart;

    internal FastaReader(FastaOptions options, IFastaSink sink, bool collectNames = true)
    {
        ArgumentNullException.ThrowIfNull(options);
        ArgumentNullException.ThrowIfNull(sink);
        _sink = sink;
        _collect = collectNames;
        _first = options.Records == FastaRecords.First;
        _separator = options.Separator is { } separator ? separator : -1; // work package S3.6: one letter between two records, -1 for none
        bool reject = options.NPolicy == FastaNPolicy.Reject;
        var plain = new List<byte>();
        for (int b = 0; b < 256; b++)
        {
            int letter = options.CaseFold && b is >= 'a' and <= 'z' ? b - 32 : b;
            bool valid = b >= 0x21 && b != 0x7F;
            if (valid && reject) valid = letter is 'A' or 'C' or 'G' or 'T';
            _map[b] = valid ? (short)letter : (short)-1;
            if (valid && letter == b && b < 0x80) plain.Add((byte)b); // the vectorised search of an ASCII set; a letter of 0x80 and above (rare) goes through the map
        }
        _plain = SearchValues.Create([.. plain]);
        Line = 1;
    }

    /// <summary>Bytes of input consumed.</summary>
    internal long Offset { get; private set; }

    /// <summary>The line the reader is in, counting from 1 (lines are counted by LF).</summary>
    internal long Line { get; private set; }

    /// <summary>Letters produced.</summary>
    internal long Letters { get; private set; }

    /// <summary>Records met.</summary>
    internal long Records { get; private set; }

    /// <summary>True once the reader needs no more input (<see cref="FastaRecords.First"/> and the second header met).</summary>
    internal bool Done => _state == State.Done;

    /// <summary>Bytes of the buffers that the reader holds (the name buffer and the buffer of cleaned letters): a number that does not grow with the number of records.</summary>
    internal long HeldBytes => _name.Length + _clean.Length;

    /// <summary>Reads a piece of input. Returns false when the reader needs no more (the rest of the input is not read).</summary>
    /// <exception cref="InvalidDataException">The input breaks the grammar (<see cref="FastaFailure"/>).</exception>
    internal bool Feed(ReadOnlySpan<byte> input)
    {
        if (_dead) throw new InvalidOperationException("the FASTA reader has failed: it reads no more input");
        try
        {
            while (!input.IsEmpty && _state != State.Done)
            {
                int take = Math.Min(input.Length, PieceBytes);
                Process(input[..take]);
                input = input[take..];
            }
        }
        catch
        {
            _dead = true;
            throw;
        }
        return _state != State.Done;
    }

    /// <summary>The input has ended: a CR that waits for its LF is an error, a byte order mark that was not finished is sequence data, the name of the last header is complete.</summary>
    /// <exception cref="InvalidDataException">The input ends inside a CRLF or inside the byte order mark (<see cref="FastaFailure"/>).</exception>
    internal void Finish()
    {
        if (_dead || _state == State.Done) return;
        _dead = true;
        if (_atStart && _bomMatched > 0) throw FastaFailure.Create(FastaError.SequenceBeforeHeader, 1, 0, BeforeHeaderMessage);
        if (_crPending) throw FastaFailure.Create(FastaError.LoneCr, Line, _crOffset, CrMessage);
        if (_state == State.Header) FinishHeader();
        if (_cleanLength > 0)
        {
            _sink.Letters(_clean.AsSpan(0, _cleanLength)); // the separator of a last header that has no line feed (S3.6; nothing is left to give without a separator)
            _cleanLength = 0;
        }
    }

    private void Process(ReadOnlySpan<byte> span)
    {
        if (_clean.Length < span.Length) _clean = new byte[Math.Min(PieceBytes, Math.Max(span.Length, _clean.Length * 2))];
        long at = Offset;
        int pos = 0;
        if (_crPending)
        {
            if (span[0] != Lf) throw FastaFailure.Create(FastaError.LoneCr, Line, _crOffset, CrMessage);
            _crPending = false;
            pos = 1;
            EndLine();
        }
        while (_atStart && pos < span.Length)
        {
            if (span[pos] == s_bom[_bomMatched])
            {
                pos++;
                if (++_bomMatched == s_bom.Length) _atStart = false;
            }
            else if (_bomMatched > 0)
            {
                throw FastaFailure.Create(FastaError.SequenceBeforeHeader, 1, 0, BeforeHeaderMessage);
            }
            else
            {
                _atStart = false;
            }
        }
        while (pos < span.Length)
        {
            pos = _state switch
            {
                State.LineStart => LineStart(span, pos, at),
                State.Header => ScanHeader(span, pos, at),
                _ => ScanSequence(span, pos, at),
            };
            if (_state == State.Done) break;
        }
        Offset = at + span.Length;
        if (_cleanLength > 0)
        {
            _sink.Letters(_clean.AsSpan(0, _cleanLength));
            _cleanLength = 0;
        }
    }

    /// <summary>The first byte of a line decides what the line is.</summary>
    private int LineStart(ReadOnlySpan<byte> span, int pos, long at)
    {
        byte b = span[pos];
        switch (b)
        {
            case Lf:
                Line++;
                return pos + 1;
            case Cr:
                if (pos + 1 >= span.Length)
                {
                    _crPending = true;
                    _crOffset = at + pos;
                    return pos + 1;
                }
                if (span[pos + 1] != Lf) throw FastaFailure.Create(FastaError.LoneCr, Line, at + pos, CrMessage);
                Line++;
                return pos + 2;
            case (byte)'>':
                if (_first && Records > 0)
                {
                    _state = State.Done;
                    return span.Length;
                }
                _headerOffset = at + pos;
                _nameLength = 0;
                _nameTooLong = false;
                _state = State.Header;
                return pos + 1;
            case (byte)';':
                throw FastaFailure.Create(FastaError.Comment, Line, at + pos, "a line that starts with ';': comments are not read");
            default:
                if (Records == 0) throw FastaFailure.Create(FastaError.SequenceBeforeHeader, Line, at + pos, BeforeHeaderMessage);
                _state = State.Sequence;
                return pos;
        }
    }

    /// <summary>The rest of a header line from <paramref name="pos"/>: the CRs first (one is the CR of a CR LF only when it is the last byte before the LF), then the name is kept up to the limit.</summary>
    private int ScanHeader(ReadOnlySpan<byte> span, int pos, long at)
    {
        ReadOnlySpan<byte> rest = span[pos..];
        int lf = rest.IndexOf(Lf);
        ReadOnlySpan<byte> seg = lf >= 0 ? rest[..lf] : rest;
        int cr = seg.IndexOf(Cr);
        if (cr >= 0)
        {
            if (cr != seg.Length - 1) throw FastaFailure.Create(FastaError.LoneCr, Line, at + pos + cr, CrMessage);
            seg = seg[..cr];
            if (lf < 0)
            {
                _crPending = true;
                _crOffset = at + pos + cr;
            }
        }
        if (_collect && !_nameTooLong)
        {
            if ((long)_nameLength + seg.Length > MaxNameBytes) _nameTooLong = true;
            else AppendName(seg);
        }
        if (lf < 0) return span.Length;
        EndLine();
        return pos + lf + 1;
    }

    private void AppendName(ReadOnlySpan<byte> seg)
    {
        if (seg.IsEmpty) return;
        int need = _nameLength + seg.Length;
        if (_name.Length < need)
        {
            int size = Math.Max(256, _name.Length);
            while (size < need) size <<= 1;
            Array.Resize(ref _name, Math.Min(size, MaxNameBytes));
        }
        seg.CopyTo(_name.AsSpan(_nameLength));
        _nameLength = need;
    }

    /// <summary>The rest of a sequence line from <paramref name="pos"/>.</summary>
    private int ScanSequence(ReadOnlySpan<byte> span, int pos, long at)
    {
        ReadOnlySpan<byte> rest = span[pos..];
        int lf = rest.IndexOf(Lf);
        ReadOnlySpan<byte> seg = lf >= 0 ? rest[..lf] : rest;
        bool crAtEnd = !seg.IsEmpty && seg[^1] == Cr;
        if (crAtEnd) seg = seg[..^1];
        Letter(seg, at + pos);
        if (lf >= 0)
        {
            EndLine();
            return pos + lf + 1;
        }
        if (crAtEnd)
        {
            _crPending = true;
            _crOffset = at + span.Length - 1;
        }
        return span.Length;
    }

    /// <summary>Copies the letters of a line that need nothing, and maps the rest; the first byte that is refused is the error (judged from the left).</summary>
    private void Letter(ReadOnlySpan<byte> seg, long at)
    {
        if (seg.IsEmpty) return;
        int plain = seg.IndexOfAnyExcept(_plain);
        if (plain < 0) plain = seg.Length;
        Span<byte> clean = _clean.AsSpan(_cleanLength);
        seg[..plain].CopyTo(clean);
        if (_separator >= 0)
        {
            int held = seg[..plain].IndexOf((byte)_separator); // the letters of the plain part are their own cleaned letters
            if (held >= 0) throw SeparatorRefused(held, at + held);
        }
        for (int i = plain; i < seg.Length; i++)
        {
            short m = _map[seg[i]];
            if (m < 0) throw Refused(seg[i], at + i);
            if (m == _separator) throw SeparatorRefused(i, at + i);
            clean[i] = (byte)m;
        }
        _cleanLength += seg.Length;
        Letters += seg.Length;
    }

    /// <summary>A record holds the separator letter: the error names the letter, the record (numbered as the other messages of the reader number it), its name when the pass keeps names, its offset in the record, and (through <see cref="FastaFailure"/>) the line and the byte.</summary>
    private InvalidDataException SeparatorRefused(int index, long offset)
    {
        string name = string.Empty;
        if (_collect && _nameLength > 0)
        {
            string text = Encoding.UTF8.GetString(_name, 0, Math.Min(_nameLength, 64));
            name = string.Create(CultureInfo.InvariantCulture, $" (\"{text}{(_nameLength > 64 ? "..." : string.Empty)}\")");
        }
        return FastaFailure.Create(FastaError.SeparatorInRecord, Line, offset, string.Create(CultureInfo.InvariantCulture, $"the letter '{(char)_separator}' (0x{_separator:X2}) at offset {Letters + index - _recordStart} of record {Records}{name} is the separator letter of FastaOptions.Separator: a record must not hold it (choose a letter that no record holds)"));
    }

    private InvalidDataException Refused(byte b, long offset)
    {
        if (b == Cr) return FastaFailure.Create(FastaError.LoneCr, Line, offset, CrMessage);
        if (b < 0x21 || b == 0x7F) return FastaFailure.Create(FastaError.ControlByte, Line, offset, string.Create(CultureInfo.InvariantCulture, $"byte 0x{b:X2} in a sequence line (a space, a control byte and DEL are not letters)"));
        return FastaFailure.Create(FastaError.NotNucleotide, Line, offset, string.Create(CultureInfo.InvariantCulture, $"byte 0x{b:X2} in record {Records} is not A, C, G or T (NPolicy.Reject)"));
    }

    /// <summary>A line ends: a header is complete; the next line starts.</summary>
    private void EndLine()
    {
        if (_state == State.Header) FinishHeader();
        _state = State.LineStart;
        Line++;
    }

    private void FinishHeader()
    {
        if (_nameTooLong) throw FastaFailure.Create(FastaError.NameTooLong, Line, _headerOffset, string.Create(CultureInfo.InvariantCulture, $"the name of the header has more than {MaxNameBytes} bytes"));
        if (_separator >= 0 && Records > 0)
        {
            _clean[_cleanLength++] = (byte)_separator; // one separator letter between two records: the room is there (a header's line feed is a byte of the piece that is not a letter, so a piece never holds more cleaned letters than bytes)
            Letters++;
        }
        _recordStart = Letters;
        if (_collect)
        {
            ReadOnlySpan<byte> name = _name.AsSpan(0, _nameLength);
            if (!Utf8.IsValid(name)) throw FastaFailure.Create(FastaError.NameNotUtf8, Line, _headerOffset + 1 + FirstIllFormed(name), "the name of the header is not valid UTF-8");
            _sink.Record(name, Letters);
        }
        Records++;
        _state = State.LineStart;
    }

    private static int FirstIllFormed(ReadOnlySpan<byte> name)
    {
        int i = 0;
        while (i < name.Length)
        {
            if (Rune.DecodeFromUtf8(name[i..], out _, out int consumed) != OperationStatus.Done) return i;
            i += consumed;
        }
        return name.Length;
    }
}
