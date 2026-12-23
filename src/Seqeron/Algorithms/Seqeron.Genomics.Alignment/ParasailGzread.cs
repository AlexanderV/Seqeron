// What parasail's sequence reader gets from zlib's gzread (parasail 2.6.2 src/parser.c: kseq over gzread, 16384 bytes a call). The decompressor follows RFC 1951 / RFC 1952 and, where the input is damaged or
// cut, the behaviour of zlib 1.3 (gzread.c, inflate.c), which no .NET stream reproduces: what is delivered of a damaged or truncated file depends on where zlib pauses and on the input bytes it has consumed.
namespace Seqeron.Genomics.Alignment;

/// <summary>The bytes a sequence of <c>gzread</c> calls of 16384 bytes delivers from a file.</summary>
internal static class ParasailGzread
{
    /// <summary>The bytes <c>kseq</c> asks for in one call.</summary>
    internal const int Request = 16384;

    /// <summary>
    /// The delivered bytes. A file that does not begin with the gzip magic passes through; concatenated members are one stream; other bytes behind a member are ignored; a cut file gives what zlib had
    /// decompressed when its input ran out; <paramref name="failed"/> is set for damaged data: the call during which zlib finds the damage delivers nothing, and <c>gzread</c> returns -1.
    /// </summary>
    internal static byte[] ReadAll(byte[] file, CancellationToken cancellationToken, out bool failed)
    {
        failed = false;
        if (file.Length < 2 || file[0] != 0x1F || file[1] != 0x8B)
            return file;
        var inflater = new Inflater(file, cancellationToken);
        try
        {
            // gz_look: another member follows only where two bytes with the magic follow
            do
            {
                inflater.Member();
            }
            while (inflater.MagicFollows);
        }
        catch (EndOfInputException)
        {
            // Z_BUF_ERROR "unexpected end of file": not an error of gzread
        }
        catch (InvalidDataException)
        {
            failed = true;
            // the failing gz_decomp keeps nothing, and the gzread call it serves returns -1
            inflater.Output.SetLength(inflater.UnitStart / Request * Request);
        }

        return inflater.Output.ToArray();
    }

    // thrown where zlib would ask for input and there is none
#pragma warning disable S3871 // caught in ReadAll: it never leaves this class
    private sealed class EndOfInputException : Exception;
#pragma warning restore S3871

    private sealed class Code
    {
        private readonly int[] _count = new int[16];
        private readonly int[] _symbol;
        private readonly int _longest;

        // inflate_table: over-subscribed sets are refused; incomplete ones too, unless (not the code-length code) the only code is one of length 1; a set without codes is accepted
        internal Code(ReadOnlySpan<int> lengths, bool codeLengths, string error)
        {
            foreach (int length in lengths)
                _count[length]++;
            _longest = 15;
            while (_longest > 0 && _count[_longest] == 0)
                _longest--;
            _symbol = new int[lengths.Length];
            if (_longest == 0)
                return;
            int left = 1;
            for (int length = 1; length <= 15; length++)
            {
                left = (left << 1) - _count[length];
                if (left < 0)
                    throw new InvalidDataException(error);
            }

            if (left > 0 && (codeLengths || _longest != 1))
                throw new InvalidDataException(error);
            var offset = new int[16];
            for (int length = 1; length < 15; length++)
                offset[length + 1] = offset[length] + _count[length];
            for (int symbol = 0; symbol < lengths.Length; symbol++)
            {
                if (lengths[symbol] != 0)
                    _symbol[offset[lengths[symbol]]++] = symbol;
            }
        }

        // the symbol, or -1 for a bit pattern without a code; bits are taken one at a time, as zlib pulls input only until the code is complete
        internal int Decode(Inflater input)
        {
            if (_longest == 0)
            {
                input.Bits(1);
                return -1;
            }

            int code = 0, first = 0, index = 0;
            for (int length = 1; length <= _longest; length++)
            {
                code |= input.Bits(1);
                int count = _count[length];
                if (code - first < count)
                    return _symbol[index + code - first];
                index += count;
                first = (first + count) << 1;
                code <<= 1;
            }

            return -1;
        }
    }

    private sealed class Inflater(byte[] input, CancellationToken cancellationToken)
    {
        private static readonly int[] LengthBase = [3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258];
        private static readonly int[] LengthExtra = [0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0];
        private static readonly int[] DistanceBase = [1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577];
        private static readonly int[] DistanceExtra = [0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13];
        private static readonly int[] CodeOrder = [16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15];
        private static readonly uint[] CrcTable = MakeCrcTable();
        private static readonly (Code Literals, Code Distances) Fixed = MakeFixed();

        private const int Window = 32768;

        private readonly byte[] _window = new byte[Window];
        private int _at;
        private int _hold, _held;
        private uint _crc;
        private long _produced;
        private int _unit;

        internal MemoryStream Output { get; } = new();

        /// <summary>The length of the output when the current <c>gz_decomp</c> began: each one fills at most 16384 bytes and ends at the end of a member.</summary>
        internal long UnitStart { get; private set; }

        internal bool MagicFollows => input.Length - _at >= 2 && input[_at] == 0x1F && input[_at + 1] == 0x8B;

        private int Byte()
        {
            if (_at >= input.Length)
                throw new EndOfInputException();
            return input[_at++];
        }

        internal int Bits(int n)
        {
            while (_held < n)
            {
                _hold |= Byte() << _held;
                _held += 8;
            }

            int value = _hold & ((1 << n) - 1);
            _hold >>= n;
            _held -= n;
            return value;
        }

        private uint Word() => (uint)Bits(16) | (uint)Bits(16) << 16;

        private static uint[] MakeCrcTable()
        {
            var table = new uint[256];
            for (uint n = 0; n < 256; n++)
            {
                uint c = n;
                for (int k = 0; k < 8; k++)
                    c = (c & 1) != 0 ? 0xEDB88320u ^ (c >> 1) : c >> 1;
                table[n] = c;
            }

            return table;
        }

        private static uint Crc(uint crc, int value) => CrcTable[(byte)(crc ^ (uint)value)] ^ (crc >> 8);

        private static (Code, Code) MakeFixed()
        {
            var literals = new int[288];
            for (int i = 0; i < 288; i++)
                literals[i] = i switch { < 144 => 8, < 256 => 9, < 280 => 7, _ => 8 };
            var distances = new int[32];
            Array.Fill(distances, 5);
            return (new Code(literals, false, "fixed"), new Code(distances, false, "fixed"));
        }

        private void BeginUnit()
        {
            UnitStart = Output.Length;
            _unit = 0;
        }

        // one byte of output; where the buffer of a gz_decomp is full zlib pauses, and the next one goes on only if input is left (it stops at an empty input without asking inflate)
        private void Emit(int value)
        {
            if (_unit == Request)
            {
                cancellationToken.ThrowIfCancellationRequested();
                if (_at >= input.Length)
                    throw new EndOfInputException();
                BeginUnit();
            }

            _unit++;
            _window[_produced++ % Window] = (byte)value;
            _crc = Crc(_crc, value);
            Output.WriteByte((byte)value);
        }

        internal void Member()
        {
            BeginUnit();
            Header();
            _crc = 0xFFFFFFFFu;
            _produced = 0;
            bool last;
            do
            {
                cancellationToken.ThrowIfCancellationRequested();
                last = Bits(1) != 0;
                switch (Bits(2))
                {
                    case 0:
                        Stored();
                        break;
                    case 1:
                        Block(Fixed.Literals, Fixed.Distances);
                        break;
                    case 2:
                        var (literals, distances) = Dynamic();
                        Block(literals, distances);
                        break;
                    default:
                        throw new InvalidDataException("invalid block type");
                }
            }
            while (!last);

            _hold = _held = 0;
            if (Word() != ~_crc)
                throw new InvalidDataException("incorrect data check");
            if (Word() != unchecked((uint)_produced))
                throw new InvalidDataException("incorrect length check");
        }

        private void Header()
        {
            uint crc = 0xFFFFFFFFu;
            int Next()
            {
                int b = Byte();
                crc = Crc(crc, b);
                return b;
            }

            Next();
            Next();
            int method = Next(), flags = Next();
            if (method != 8)
                throw new InvalidDataException("unknown compression method");
            if ((flags & 0xE0) != 0)
                throw new InvalidDataException("unknown header flags set");
            for (int i = 0; i < 6; i++)
                Next();
            if ((flags & 0x04) != 0)
            {
                int length = Next();
                length |= Next() << 8;
                for (int i = 0; i < length; i++)
                    Next();
            }

            foreach (int text in (int[])[0x08, 0x10])
            {
                if ((flags & text) != 0)
                    SkipString(Next);
            }

            if ((flags & 0x02) != 0)
            {
                uint computed = ~crc & 0xFFFF;
                int stored = Byte();
                stored |= Byte() << 8;
                if (stored != computed)
                    throw new InvalidDataException("header crc mismatch");
            }
        }

        private static void SkipString(Func<int> next)
        {
            int c;
            do
            {
                c = next();
            }
            while (c != 0);
        }

        private void Stored()
        {
            _hold = _held = 0;
            int length = Bits(16), complement = Bits(16);
            if (length != (complement ^ 0xFFFF))
                throw new InvalidDataException("invalid stored block lengths");
            for (int i = 0; i < length; i++)
            {
                // zlib copies what the input holds: a byte is taken only when there is room for it
                if (_at >= input.Length)
                    throw new EndOfInputException();
                Emit(input[_at]);
                _at++;
            }
        }

        private (Code, Code) Dynamic()
        {
            int literalCount = Bits(5) + 257, distanceCount = Bits(5) + 1, codeCount = Bits(4) + 4;
            if (literalCount > 286 || distanceCount > 30)
                throw new InvalidDataException("too many length or distance symbols");
            var codeLengths = new int[19];
            for (int i = 0; i < codeCount; i++)
                codeLengths[CodeOrder[i]] = Bits(3);
            var lengthCode = new Code(codeLengths, true, "invalid code lengths set");
            var lengths = new int[literalCount + distanceCount];
            int have = 0;
            while (have < lengths.Length)
            {
                // a code-length code without symbols gives the length 0 for every bit
                int symbol = Math.Max(lengthCode.Decode(this), 0);
                if (symbol < 16)
                {
                    lengths[have++] = symbol;
                    continue;
                }

                int value = 0, repeat;
                if (symbol == 16)
                {
                    repeat = 3 + Bits(2);
                    if (have == 0)
                        throw new InvalidDataException("invalid bit length repeat");
                    value = lengths[have - 1];
                }
                else
                {
                    repeat = symbol == 17 ? 3 + Bits(3) : 11 + Bits(7);
                }

                if (have + repeat > lengths.Length)
                    throw new InvalidDataException("invalid bit length repeat");
                while (repeat-- > 0)
                    lengths[have++] = value;
            }

            if (lengths[256] == 0)
                throw new InvalidDataException("invalid code -- missing end-of-block");
            return (new Code(lengths.AsSpan(0, literalCount), false, "invalid literal/lengths set"), new Code(lengths.AsSpan(literalCount), false, "invalid distances set"));
        }

        private void Block(Code literals, Code distances)
        {
            while (true)
            {
                int symbol = literals.Decode(this);
                if (symbol == 256)
                    return;
                if (symbol is >= 0 and < 256)
                {
                    Emit(symbol);
                    continue;
                }

                if (symbol is < 0 or > 285)
                    throw new InvalidDataException("invalid literal/length code");
                int length = LengthBase[symbol - 257] + Bits(LengthExtra[symbol - 257]);
                int d = distances.Decode(this);
                if (d is < 0 or > 29)
                    throw new InvalidDataException("invalid distance code");
                int distance = DistanceBase[d] + Bits(DistanceExtra[d]);
                if (distance > Math.Min(_produced, Window))
                    throw new InvalidDataException("invalid distance too far back");
                for (; length > 0; length--)
                    Emit(_window[(_produced - distance) % Window]);
            }
        }
    }
}
