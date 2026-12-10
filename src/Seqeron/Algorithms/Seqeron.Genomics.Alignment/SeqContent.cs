using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>The three states of the letters of a <c>Bio.Seq.Seq</c>.</summary>
public enum SeqContentKind
{
    /// <summary>All letters are known (<c>Seq("ACGT")</c>; the empty sequence is always defined).</summary>
    Defined,
    /// <summary>Only the length is known (<c>Seq(None, length=n)</c>, <c>_UndefinedSequenceData</c>).</summary>
    Undefined,
    /// <summary>The letters of some ranges are known (<c>Seq({0: "ACG", 5: "TT"}, length=9)</c>, <c>_PartiallyDefinedSequenceData</c>).</summary>
    PartiallyDefined,
}

/// <summary>
/// The letters of a <c>Bio.Seq.Seq</c> of Biopython 1.88 with the three storage classes of <c>Bio/Seq.py</c> - the bytes of a defined sequence, <c>_UndefinedSequenceData</c> (a length only) and
/// <c>_PartiallyDefinedSequenceData</c> (a length and the known segments, kept in the insertion order of the Python <c>dict</c>) - and the operations a <see cref="SeqRecord"/> needs: the slice
/// (<c>seq[start:stop:step]</c>), <c>+</c> in all nine combinations, <c>reverse_complement</c>, <c>str</c>, <c>repr</c>, <c>defined</c> and <c>defined_ranges</c> (B09 WP108c, F408). The quirks of the Python code are kept
/// (an undefined sequence plus an empty defined sequence has an empty segment at its end; a slice with a negative step lists its segments in reverse order).
/// </summary>
public sealed class SeqContent
{
    private readonly string? _letters;
    private readonly List<KeyValuePair<long, string>>? _segments;

    private SeqContent(SeqContentKind kind, long length, string? letters, List<KeyValuePair<long, string>>? segments)
    {
        Kind = kind;
        Length = length;
        _letters = letters;
        _segments = segments;
    }

    /// <summary>The storage class.</summary>
    public SeqContentKind Kind { get; }

    /// <summary><c>len(seq)</c>.</summary>
    public long Length { get; }

    /// <summary><c>seq.defined</c>: true for a defined sequence (zero length included), false for an undefined or partially defined one.</summary>
    public bool IsDefined => Kind == SeqContentKind.Defined;

    /// <summary>A defined sequence: <c>Seq(letters)</c> (a Biopython <c>Seq</c> holds ASCII).</summary>
    public static SeqContent Defined(string letters)
    {
        ArgumentNullException.ThrowIfNull(letters);
        return new SeqContent(SeqContentKind.Defined, PythonText.Length(letters), letters, null);
    }

    /// <summary><c>Seq(None, length=n)</c>: zero is the empty (defined) sequence.</summary>
    /// <exception cref="ArgumentException">A negative length (Python's <c>ValueError: length must not be negative.</c>).</exception>
    public static SeqContent Undefined(long length)
    {
        if (length < 0)
            throw new ArgumentException("length must not be negative.");
        return length == 0 ? Defined("") : new SeqContent(SeqContentKind.Undefined, length, null, null);
    }

    /// <summary><c>Seq({start: letters, ...}, length=n)</c>: the segments are sorted by start, adjacent ones are joined, and a single segment that covers everything is a defined sequence.</summary>
    /// <exception cref="ArgumentException">A negative length, no segment, overlapping segments or segments that extend beyond the length (Python's <c>ValueError</c>); a letter that is not ASCII.</exception>
    public static SeqContent Partial(long length, IEnumerable<KeyValuePair<long, string>> segments)
    {
        ArgumentNullException.ThrowIfNull(segments);
        if (length < 0)
            throw new ArgumentException("length must not be negative.");
        if (length == 0)
            return Defined("");
        var data = new List<KeyValuePair<long, string>>();
        long current = 0, end = -1;
        foreach (var kv in segments.OrderBy(s => s.Key))
        {
            PythonText.EnsureAscii(kv.Value);
            if (kv.Key < end)
                throw new ArgumentException("Sequence data are overlapping.");
            if (kv.Key == end)
                SetItem(data, current, GetItem(data, current) + kv.Value);
            else
            {
                SetItem(data, kv.Key, kv.Value);
                current = kv.Key;
            }

            end = kv.Key + kv.Value.Length;
        }

        if (end > length)
            throw new ArgumentException("Provided sequence data extend beyond sequence length.");
        if (data.Count == 0)
            throw new ArgumentException("A partially defined sequence needs at least one segment.");
        return end == length && current == 0 ? Defined(data[0].Value) : new SeqContent(SeqContentKind.PartiallyDefined, length, null, data);
    }

    /// <summary>The known segments of a partially defined sequence in the order of the Python <c>dict</c> (start, letters); empty otherwise.</summary>
    public IReadOnlyList<KeyValuePair<long, string>> Segments => _segments ?? [];

    /// <summary><c>seq.defined_ranges</c>: <c>((start1, end1), ...)</c> - the whole sequence for a defined one (none when empty), none for an undefined one.</summary>
    public IReadOnlyList<(long Start, long End)> DefinedRanges => Kind switch
    {
        SeqContentKind.Defined => Length > 0 ? [(0, Length)] : [],
        SeqContentKind.Undefined => [],
        _ => [.. _segments!.Select(s => (s.Key, s.Key + s.Value.Length))],
    };

    /// <summary><c>str(seq)</c>.</summary>
    /// <exception cref="PythonUndefinedSequenceErrorException">The letters are not (all) defined.</exception>
    public string Text => Kind switch
    {
        SeqContentKind.Defined => _letters!,
        SeqContentKind.Undefined => throw new PythonUndefinedSequenceErrorException("Sequence content is undefined"),
        _ => throw new PythonUndefinedSequenceErrorException("Sequence content is only partially defined"),
    };

    /// <summary><c>repr(seq)</c>: <c>Seq('ACGT')</c> (above 60 letters the first 54, <c>...</c> and the last 3), <c>Seq(None, length=n)</c>, <c>Seq({0: 'ACG', 5: 'TT'}, length=9)</c>.</summary>
    public string Repr()
    {
        switch (Kind)
        {
            case SeqContentKind.Undefined:
                return $"Seq(None, length={Length})";
            case SeqContentKind.PartiallyDefined:
                return "Seq({" + string.Join(", ", _segments!.Select(s => $"{s.Key}: {PythonText.ReprString(Shorten(s.Value))}")) + $"}}, length={Length})";
            default:
                return "Seq(" + PythonText.ReprString(Shorten(_letters!)) + ")";
        }

        static string Shorten(string s) => s.Length > 60 ? s[..54] + "..." + s[^3..] : s;
    }

    /// <summary><c>seq[index]</c> of an integer: one letter.</summary>
    /// <exception cref="PythonIndexErrorException">Python's <c>IndexError</c>.</exception>
    /// <exception cref="PythonUndefinedSequenceErrorException">The letter is not defined.</exception>
    public string At(long index)
    {
        switch (Kind)
        {
            case SeqContentKind.Defined:
                long i = index < 0 ? index + Length : index;
                if (i < 0 || i >= Length)
                    throw new PythonIndexErrorException("index out of range");
                return PythonText.Slice(_letters!, (int)i, (int)i + 1);
            case SeqContentKind.Undefined:
                throw new PythonUndefinedSequenceErrorException("Sequence content is undefined");
            default:
                if (Length <= index)
                    throw new PythonIndexErrorException("sequence index out of range");
                foreach (var (start, seq) in _segments!)
                    if (start <= index && index < start + seq.Length)
                        return seq[(int)(index - start)].ToString();
                throw new PythonUndefinedSequenceErrorException($"Sequence at position {index} is undefined");
        }
    }

    /// <summary><c>seq[start:stop:step]</c>.</summary>
    /// <exception cref="ArgumentException">A step of zero (Python's <c>ValueError: slice step cannot be zero</c>).</exception>
    public SeqContent Slice(PySlice slice) => Slice(slice.Start, slice.Stop, slice.Step ?? 1);

    /// <summary><c>seq[start:stop]</c> with indices of any size (a location of a feature), as <c>seq[int(start):int(end)]</c>.</summary>
    public SeqContent Slice(System.Numerics.BigInteger start, System.Numerics.BigInteger stop)
    {
        long a = ClampIndex(start, Length), b = ClampIndex(stop, Length);
        return Slice(a, Math.Max(a, b), 1);
    }

    private static long ClampIndex(System.Numerics.BigInteger v, long n)
    {
        if (v.Sign < 0)
            v += n;
        if (v.Sign < 0)
            return 0;
        return v > n ? n : (long)v;
    }

    private SeqContent Slice(long? startIndex, long? stopIndex, long step)
    {
        var (start, stop) = Bounds(startIndex, stopIndex, step, Length);
        long size = RangeLength(start, stop, step);
        if (Kind == SeqContentKind.Defined)
        {
            var (a, b) = (start, stop);
            if (step == 1)
                return Defined(size == 0 ? "" : PythonText.Slice(_letters!, (int)a, (int)b));
            var letters = PythonText.Characters(_letters!).ToArray();
            var sb = new StringBuilder();
            for (long i = a; step > 0 ? i < b : i > b; i += step)
                sb.Append(letters[i]);
            return Defined(sb.ToString());
        }

        if (size == 0)
            return Defined("");
        if (Kind == SeqContentKind.Undefined)
            return Undefined(size);
        var data = new List<KeyValuePair<long, string>>();
        foreach (var (segStart, d0) in _segments!)
        {
            // indices = range(-s, -s + length)[key]
            long rStart = -segStart + start, rStop = -segStart + stop;
            long e = rStop;
            bool eNone = false;
            long s;
            if (step > 0)
            {
                if (e <= 0)
                    continue;
                s = rStart < 0 ? FloorMod(rStart, step) : rStart;
            }
            else
            {
                if (e < 0)
                    eNone = true;
                long end = d0.Length - 1;
                s = rStart > end ? end + FloorMod(rStart - end, step) : rStart;
                if (s < 0)
                    continue;
            }

            long newStart = FloorDiv(s - rStart, step);
            string d = StringSlice(d0, s, eNone ? null : e, step);
            if (d.Length > 0)
                SetItem(data, newStart, d);
        }

        if (data.Count == 0)
            return Undefined(size);
        // merge adjacent sequence segments
        long mergedEnd = -1, previous = 0;
        var merged = new List<KeyValuePair<long, string>>();
        foreach (var (start2, seq) in data)
        {
            if (mergedEnd == start2)
                SetItem(merged, previous, GetItem(merged, previous) + seq);
            else
            {
                SetItem(merged, start2, seq);
                previous = start2;
            }

            mergedEnd = start2 + seq.Length;
        }

        if (merged.Count == 1 && merged[0].Key == 0 && merged[0].Value.Length == size)
            return Defined(merged[0].Value);
        if (step < 0)
            merged.Reverse();
        return new SeqContent(SeqContentKind.PartiallyDefined, size, null, merged);
    }

    /// <summary><c>self + other</c> of two sequences (<c>Seq.__add__</c> with the data classes' <c>__add__</c> / <c>__radd__</c>).</summary>
    public SeqContent Add(SeqContent other)
    {
        ArgumentNullException.ThrowIfNull(other);
        long length = Length + other.Length;
        switch (Kind, other.Kind)
        {
            case (SeqContentKind.Defined, SeqContentKind.Defined):
                return new SeqContent(SeqContentKind.Defined, length, _letters + other._letters, null);
            case (SeqContentKind.Defined, SeqContentKind.Undefined):
                return new SeqContent(SeqContentKind.PartiallyDefined, length, null, [new(0, Ascii(_letters!))]);       // _UndefinedSequenceData.__radd__
            case (SeqContentKind.Defined, _):
                {
                    // _PartiallyDefinedSequenceData.__radd__ of bytes
                    long n = Length;
                    var data = new List<KeyValuePair<long, string>> { new(0, Ascii(_letters!)) };
                    for (int i = 0; i < other._segments!.Count; i++)
                    {
                        var (start, seq) = other._segments[i];
                        if (i == 0 && start == 0)
                            SetItem(data, 0, GetItem(data, 0) + seq);
                        else
                            SetItem(data, n + start, seq);
                    }

                    return new SeqContent(SeqContentKind.PartiallyDefined, length, null, data);
                }

            case (SeqContentKind.Undefined, SeqContentKind.Defined):
                return new SeqContent(SeqContentKind.PartiallyDefined, length, null, [new(Length, Ascii(other._letters!))]);   // _UndefinedSequenceData.__add__
            case (SeqContentKind.Undefined, SeqContentKind.Undefined):
                return new SeqContent(SeqContentKind.Undefined, length, null, null);
            case (SeqContentKind.Undefined, _):
                return new SeqContent(SeqContentKind.PartiallyDefined, length, null, [.. other._segments!.Select(s => new KeyValuePair<long, string>(Length + s.Key, s.Value))]);   // __radd__ of an undefined left operand
            case (_, SeqContentKind.Defined):
                {
                    // _PartiallyDefinedSequenceData.__add__ of bytes
                    var data = new List<KeyValuePair<long, string>>(_segments!);
                    var (start, seq) = _segments![^1];
                    if (start + seq.Length == Length)
                        SetItem(data, start, GetItem(data, start) + Ascii(other._letters!));
                    else
                        SetItem(data, Length, Ascii(other._letters!));
                    return new SeqContent(SeqContentKind.PartiallyDefined, length, null, data);
                }

            case (_, SeqContentKind.Undefined):
                return new SeqContent(SeqContentKind.PartiallyDefined, length, null, [.. _segments!]);
            default:
                {
                    var data = new List<KeyValuePair<long, string>>(_segments!);
                    var (start, seq) = _segments![^1];
                    var otherItems = new List<KeyValuePair<long, string>>(other._segments!);
                    if (start + seq.Length == Length)
                    {
                        var (otherStart, otherSeq) = otherItems[0];
                        otherItems.RemoveAt(0);
                        if (otherStart == 0)
                            SetItem(data, start, GetItem(data, start) + otherSeq);
                        else
                            SetItem(data, Length + otherStart, otherSeq);
                    }

                    foreach (var (otherStart, otherSeq) in otherItems)
                        SetItem(data, Length + otherStart, otherSeq);
                    return new SeqContent(SeqContentKind.PartiallyDefined, length, null, data);
                }
        }
    }

    /// <summary><c>seq.reverse_complement()</c> with the DNA table of <c>Bio.Seq</c>; an undefined sequence is returned as it is, the segments of a partially defined one are complemented and the order reversed.</summary>
    public SeqContent ReverseComplement()
    {
        switch (Kind)
        {
            case SeqContentKind.Undefined:
                return this;
            case SeqContentKind.Defined:
                return Defined(PythonSeq.ReverseComplementText(_letters!));
            default:
                var translated = new SeqContent(SeqContentKind.PartiallyDefined, Length, null, [.. _segments!.Select(s => new KeyValuePair<long, string>(s.Key, PythonSeq.ComplementText(s.Value)))]);
                return translated.Slice(new PySlice(null, null, -1));
        }
    }

    private static string Ascii(string letters)
    {
        PythonText.EnsureAscii(letters);
        return letters;
    }

    // the Python dict as a list that keeps the insertion order
    private static void SetItem(List<KeyValuePair<long, string>> dict, long key, string value)
    {
        int i = dict.FindIndex(kv => kv.Key == key);
        if (i >= 0)
            dict[i] = new KeyValuePair<long, string>(key, value);
        else
            dict.Add(new KeyValuePair<long, string>(key, value));
    }

    private static string GetItem(List<KeyValuePair<long, string>> dict, long key) => dict.First(kv => kv.Key == key).Value;

    private static long FloorDiv(long a, long b)
    {
        long q = a / b;
        return (a % b != 0 && (a < 0) != (b < 0)) ? q - 1 : q;
    }

    private static long FloorMod(long a, long b) => a - FloorDiv(a, b) * b;

    private static long RangeLength(long start, long stop, long step)
    {
        if (step > 0)
            return stop > start ? (stop - start + step - 1) / step : 0;
        return start > stop ? (start - stop - step - 1) / -step : 0;
    }

    // Python's slice.indices(length) for a step that is not zero, with the bounds as long
    private static (long Start, long Stop) Bounds(long? start, long? stop, long step, long length)
    {
        if (step == 0)
            throw new ArgumentException("slice step cannot be zero");
        long lo = step > 0 ? 0 : -1, hi = step > 0 ? length : length - 1;
        long defaultStart = step > 0 ? 0 : length - 1, defaultStop = step > 0 ? length : -1;
        long a = start is null ? defaultStart : Clamp(start.Value);
        long b = stop is null ? defaultStop : Clamp(stop.Value);
        return (a, b);

        long Clamp(long v)
        {
            if (v < 0)
            {
                v += length;
                return v < lo ? lo : v;
            }

            return v > hi ? hi : v;
        }
    }

    // text[start:stop:step] of ASCII letters (the Python slice of bytes)
    private static string StringSlice(string text, long start, long? stop, long step)
    {
        var (a, b) = Bounds(start, stop, step, text.Length);
        var sb = new StringBuilder();
        for (long i = a; step > 0 ? i < b : i > b; i += step)
            sb.Append(text[(int)i]);
        return sb.ToString();
    }
}
