using System.Security.Cryptography;

namespace SuffixTree.Esa.External;

/// <summary>
/// What pass 1 of PH0 learns about the cleaned letters of an input that is not a file of bytes read in place: the length, the symbol counts (four histograms, so that the stores of one count do not wait for each other) and the SHA-256, from pieces of any size. It ends in the
/// <see cref="PackedTextInfo"/> that <see cref="PackedTextWriter.Scan"/> makes of the same bytes.
/// </summary>
internal sealed class LetterStats : IDisposable
{
    private readonly long[] _counts = new long[4 * 256];
    private readonly IncrementalHash _hash = IncrementalHash.CreateHash(HashAlgorithmName.SHA256);
    private readonly long _maxSymbols;

    internal LetterStats(long maxSymbols)
    {
        _maxSymbols = maxSymbols;
    }

    /// <summary>Letters seen.</summary>
    internal long Length { get; private set; }

    /// <summary>Adds the letters of a piece.</summary>
    /// <exception cref="NotSupportedException">The text is longer than the limit of the writer.</exception>
    internal void Add(ReadOnlySpan<byte> letters)
    {
        if (letters.IsEmpty) return;
        Length += letters.Length;
        if (Length > _maxSymbols) throw new NotSupportedException(IndexLimits.BuilderTooLong(Length, _maxSymbols));
        Span<long> c = _counts;
        int i = 0;
        for (; i + 3 < letters.Length; i += 4)
        {
            c[letters[i]]++;
            c[256 + letters[i + 1]]++;
            c[512 + letters[i + 2]]++;
            c[768 + letters[i + 3]]++;
        }
        for (; i < letters.Length; i++) c[letters[i]]++;
        _hash.AppendData(letters);
    }

    /// <summary>The information that the packer and the container need: the alphabet in increasing byte order, the counts, the width, the SHA-256 in lower-case hexadecimal.</summary>
    internal PackedTextInfo Info(int minBits)
    {
        var letters = new List<byte>();
        var counts = new List<long>();
        for (int v = 0; v < 256; v++)
        {
            long n = _counts[v] + _counts[256 + v] + _counts[512 + v] + _counts[768 + v];
            if (n == 0) continue;
            letters.Add((byte)v);
            counts.Add(n);
        }
        int bits = Math.Max(minBits, PackedTextFormat.BitsFor(letters.Count));
        return new PackedTextInfo(Length, bits, [.. letters], [.. counts], Convert.ToHexStringLower(_hash.GetHashAndReset()));
    }

    public void Dispose() => _hash.Dispose();
}

/// <summary>
/// Pass 2 of PH0 over letters that come in pieces of any size: maps them to the dense symbols of the alphabet of pass 1, packs a block of symbols at a time (a multiple of 8, so that every packed block ends on a byte boundary) and appends it to the target, and in the end
/// checks that what it packed is what pass 1 counted and writes the 64 zero bytes of padding. The checks and their messages are those of <see cref="PackedTextWriter.Pack"/>: an input that changed between the two passes is an <see cref="InvalidOperationException"/>.
/// </summary>
internal sealed class BlockPacker
{
    private readonly PackedTextInfo _info;
    private readonly MappedWindowWriter _target;
    private readonly int[] _map = new int[256];
    private readonly byte[] _block;
    private readonly byte[] _packed;
    private readonly long[] _seen;
    private readonly long _start;
    private int _filled;
    private long _done;

    internal BlockPacker(PackedTextInfo info, MappedWindowWriter target, int blockSymbols)
    {
        ArgumentNullException.ThrowIfNull(info);
        ArgumentNullException.ThrowIfNull(target);
        long room = target.Length - target.Position;
        if (room != info.TotalBytes) throw new ArgumentException($"the target has {room} bytes to go but {info.N} symbols of {info.Bits} bits need {info.TotalBytes}", nameof(target));
        _info = info;
        _target = target;
        _start = target.Position;
        Array.Fill(_map, -1);
        for (int s = 0; s < info.Letters.Length; s++) _map[info.Letters[s]] = s;
        _block = new byte[blockSymbols];
        _packed = new byte[(blockSymbols * (long)info.Bits / 8) + 1];
        _seen = new long[info.Letters.Length];
    }

    /// <summary>Adds letters.</summary>
    /// <exception cref="InvalidOperationException">A letter that the scan did not see, or more letters than it counted.</exception>
    internal void Add(ReadOnlySpan<byte> letters)
    {
        while (!letters.IsEmpty)
        {
            int take = Math.Min(_block.Length - _filled, letters.Length);
            letters[..take].CopyTo(_block.AsSpan(_filled));
            _filled += take;
            letters = letters[take..];
            if (_filled == _block.Length) Flush();
        }
    }

    /// <summary>The last block, the checks, the padding.</summary>
    internal void Complete()
    {
        Flush();
        for (int s = 0; s < _seen.Length; s++)
        {
            if (_seen[s] != _info.Counts[s]) throw new InvalidOperationException($"symbol {s} occurred {_seen[s]} times in the second pass and {_info.Counts[s]} times in the first: the input changed between the two passes");
        }
        if (_target.Position - _start != _info.DataBytes) throw new InvalidOperationException($"the packed text has {_target.Position - _start} data bytes, expected {_info.DataBytes}: the input changed between the two passes");
        _target.Append(new byte[PackedTextFormat.PadBytes]);
    }

    private void Flush()
    {
        if (_filled == 0) return;
        if (_done + _filled > _info.N) throw new InvalidOperationException($"the input has more than the {_info.N} letters that were scanned: the input changed between the two passes");
        for (int i = 0; i < _filled; i++)
        {
            int symbol = _map[_block[i]];
            if (symbol < 0) throw new InvalidOperationException($"the byte {_block[i]} at position {_done + i} was not in the alphabet of the scan: the input changed between the two passes");
            _block[i] = (byte)symbol;
            _seen[symbol]++;
        }
        int bytes = (int)PackedTextFormat.DataBytes(_filled, _info.Bits);
        PackedTextFormat.PackInto(_block.AsSpan(0, _filled), _info.Bits, _packed);
        _target.Append(_packed.AsSpan(0, bytes));
        _done += _filled;
        _filled = 0;
    }
}
