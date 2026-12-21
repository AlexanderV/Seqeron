namespace Seqeron.Genomics.Alignment;

/// <summary>
/// A bzip2 decompressor (Seward, bzip2 1.0 file format: stream header "BZh1".."BZh9", blocks of Huffman-coded MTF/RLE2 symbols over the Burrows-Wheeler transform, per-block and combined CRC-32).
/// <c>velveth -fmtAuto</c> (<c>openFileAuto</c>) tries <c>gunzip</c>, <c>pbunzip2</c> and <c>bunzip2</c> on a file that is neither FastA nor FastQ text; the .NET base library has no bzip2, so the
/// decoder is part of the port (F1650). Concatenated streams are decoded one after the other, as <c>bunzip2</c> does; trailing garbage after a complete stream is ignored with the
/// <c>bunzip2</c> warning semantics (the data decoded so far is kept). The obsolete "randomised" block mode (bzip2 0.9.0) is refused.
/// </summary>
internal static class VelvetBzip2
{
    private const long BlockMagic = 0x314159265359L;
    private const long EndMagic = 0x177245385090L;

    private static readonly uint[] CrcTable = BuildCrcTable();

    private static uint[] BuildCrcTable()
    {
        var table = new uint[256];
        for (uint i = 0; i < 256; i++)
        {
            uint c = i << 24;
            for (int j = 0; j < 8; j++)
                c = (c & 0x80000000u) != 0 ? (c << 1) ^ 0x04C11DB7u : c << 1;
            table[i] = c;
        }

        return table;
    }

    /// <summary>True when <paramref name="data"/> starts with the stream header <c>BZh</c> + a block size digit 1..9.</summary>
    public static bool LooksLikeBzip2(byte[] data) => data.Length >= 4 && data[0] == 'B' && data[1] == 'Z' && data[2] == 'h' && data[3] is >= (byte)'1' and <= (byte)'9';

    /// <summary>Decompresses one or more concatenated bzip2 streams; throws <see cref="InvalidDataException"/> for corrupt data.</summary>
    public static byte[] Decompress(byte[] data)
    {
        ArgumentNullException.ThrowIfNull(data);
        var output = new MemoryStream();
        var bits = new BitReader(data);
        bool first = true;
        while (true)
        {
            if (!first && (bits.BitsLeft < 32 || !bits.AtByteBoundaryHeader()))
                break;
            first = false;
            DecompressStream(bits, output);
            bits.AlignToByte();
            if (bits.BitsLeft == 0)
                break;
        }

        return output.ToArray();
    }

    private static void DecompressStream(BitReader bits, MemoryStream output)
    {
        if (bits.Read(8) != 'B' || bits.Read(8) != 'Z' || bits.Read(8) != 'h')
            throw new InvalidDataException("Not a bzip2 stream.");
        int level = bits.Read(8) - '0';
        if (level is < 1 or > 9)
            throw new InvalidDataException("Bad bzip2 block size.");
        int blockMax = level * 100000;
        uint combined = 0;
        var tt = new int[blockMax];
        while (true)
        {
            long magic = ((long)bits.Read(24) << 24) | (uint)bits.Read(24);
            if (magic == EndMagic)
            {
                uint stored = (uint)bits.Read(32);
                if (stored != combined)
                    throw new InvalidDataException("bzip2 combined CRC mismatch.");
                return;
            }

            if (magic != BlockMagic)
                throw new InvalidDataException("bzip2 block header expected.");
            uint blockCrc = (uint)bits.Read(32);
            uint crc = DecodeBlock(bits, output, tt, blockMax);
            if (crc != blockCrc)
                throw new InvalidDataException("bzip2 block CRC mismatch.");
            combined = ((combined << 1) | (combined >> 31)) ^ crc;
        }
    }

    private static uint DecodeBlock(BitReader bits, MemoryStream output, int[] tt, int blockMax)
    {
        if (bits.Read(1) != 0)
            throw new NotSupportedException("Randomised bzip2 blocks (bzip2 0.9.0) are not supported.");
        int origPtr = bits.Read(24);

        // symbol map: 16 ranges of 16 byte values
        int used16 = bits.Read(16);
        var seqToUnseq = new byte[256];
        int inUse = 0;
        for (int i = 0; i < 16; i++)
        {
            if ((used16 & (0x8000 >> i)) == 0)
                continue;
            int bitsOfRange = bits.Read(16);
            for (int j = 0; j < 16; j++)
                if ((bitsOfRange & (0x8000 >> j)) != 0)
                    seqToUnseq[inUse++] = (byte)(i * 16 + j);
        }

        if (inUse == 0)
            throw new InvalidDataException("bzip2 block uses no symbols.");
        int alphaSize = inUse + 2;

        int groups = bits.Read(3);
        if (groups is < 2 or > 6)
            throw new InvalidDataException("bzip2 bad number of Huffman groups.");
        int selectorCount = bits.Read(15);
        if (selectorCount < 1)
            throw new InvalidDataException("bzip2 bad selector count.");
        var selectorMtf = new byte[selectorCount];
        for (int i = 0; i < selectorCount; i++)
        {
            int j = 0;
            while (bits.Read(1) == 1)
            {
                if (++j >= groups)
                    throw new InvalidDataException("bzip2 bad selector.");
            }

            selectorMtf[i] = (byte)j;
        }

        var pos = new byte[groups];
        for (int i = 0; i < groups; i++)
            pos[i] = (byte)i;
        var selectors = new byte[selectorCount];
        for (int i = 0; i < selectorCount; i++)
        {
            int v = selectorMtf[i];
            byte tmp = pos[v];
            while (v > 0)
            {
                pos[v] = pos[v - 1];
                v--;
            }

            pos[0] = tmp;
            selectors[i] = tmp;
        }

        var tables = new HuffmanTable[groups];
        for (int t = 0; t < groups; t++)
        {
            var lengths = new int[alphaSize];
            int curr = bits.Read(5);
            for (int i = 0; i < alphaSize; i++)
            {
                while (true)
                {
                    if (curr is < 1 or > 20)
                        throw new InvalidDataException("bzip2 bad code length.");
                    if (bits.Read(1) == 0)
                        break;
                    curr += bits.Read(1) == 0 ? 1 : -1;
                }

                lengths[i] = curr;
            }

            tables[t] = new HuffmanTable(lengths);
        }

        // MTF / RLE2 decoding into tt (low 8 bits hold the byte)
        var mtf = new byte[256];
        for (int i = 0; i < 256; i++)
            mtf[i] = (byte)i;
        var unzftab = new int[256];
        int eob = inUse + 1;
        int count = 0;
        int selectorIndex = 0;
        int groupLeft = 0;
        HuffmanTable table = tables[0];
        int runLength = 0, runWeight = 1;
        while (true)
        {
            if (groupLeft == 0)
            {
                if (selectorIndex >= selectorCount)
                    throw new InvalidDataException("bzip2 ran out of selectors.");
                table = tables[selectors[selectorIndex++]];
                groupLeft = 50;
            }

            groupLeft--;
            int sym = table.Decode(bits);
            if (sym <= 1)
            {
                // RUNA = 0, RUNB = 1: bijective base-2 run length of the front MTF symbol
                runLength += runWeight << sym;
                runWeight <<= 1;
                if (runLength > blockMax)
                    throw new InvalidDataException("bzip2 run too long.");
                continue;
            }

            if (runLength > 0)
            {
                byte b = seqToUnseq[mtf[0]];
                if (count + runLength > blockMax)
                    throw new InvalidDataException("bzip2 block overflow.");
                unzftab[b] += runLength;
                for (int i = 0; i < runLength; i++)
                    tt[count++] = b;
                runLength = 0;
                runWeight = 1;
            }

            if (sym == eob)
                break;
            if (count >= blockMax)
                throw new InvalidDataException("bzip2 block overflow.");
            int index = sym - 1;
            byte moved = mtf[index];
            Array.Copy(mtf, 0, mtf, 1, index);
            mtf[0] = moved;
            byte value = seqToUnseq[moved];
            unzftab[value]++;
            tt[count++] = value;
        }

        if (origPtr < 0 || origPtr >= Math.Max(count, 1))
            throw new InvalidDataException("bzip2 bad BWT origin.");
        if (count == 0)
            throw new InvalidDataException("bzip2 empty block.");

        // inverse BWT: tt[i] >> 8 links to the next position
        var cftab = new int[257];
        for (int i = 0; i < 256; i++)
            cftab[i + 1] = cftab[i] + unzftab[i];
        for (int i = 0; i < count; i++)
        {
            int b = tt[i] & 0xFF;
            tt[cftab[b]++] |= i << 8;
        }

        // walk the chain and undo the initial run-length encoding (4 equal bytes + a repeat count)
        uint crcValue = 0xFFFFFFFFu;
        int tPos = tt[origPtr] >> 8;
        int runBytes = 0, previous = -1;
        for (int i = 0; i < count; i++)
        {
            int entry = tt[tPos];
            int b = entry & 0xFF;
            tPos = entry >> 8;
            if (runBytes == 4)
            {
                for (int r = 0; r < b; r++)
                {
                    output.WriteByte((byte)previous);
                    crcValue = (crcValue << 8) ^ CrcTable[(crcValue >> 24) ^ (uint)previous];
                }

                runBytes = 0;
                previous = -1;
                continue;
            }

            runBytes = b == previous ? runBytes + 1 : 1;
            previous = b;
            output.WriteByte((byte)b);
            crcValue = (crcValue << 8) ^ CrcTable[(crcValue >> 24) ^ (uint)b];
        }

        return ~crcValue;
    }

    private sealed class HuffmanTable
    {
        private readonly int[] _limit = new int[22];
        private readonly int[] _base = new int[22];
        private readonly int[] _perm;
        private readonly int _minLength;
        private readonly int _maxLength;

        public HuffmanTable(int[] lengths)
        {
            _minLength = 32;
            _maxLength = 0;
            foreach (int l in lengths)
            {
                _minLength = Math.Min(_minLength, l);
                _maxLength = Math.Max(_maxLength, l);
            }

            _perm = new int[lengths.Length];
            int p = 0;
            for (int l = _minLength; l <= _maxLength; l++)
                for (int i = 0; i < lengths.Length; i++)
                    if (lengths[i] == l)
                        _perm[p++] = i;
            var count = new int[23];
            foreach (int l in lengths)
                count[l + 1]++;
            for (int i = 1; i < 23; i++)
                count[i] += count[i - 1];
            // hbCreateDecodeTables
            int vec = 0;
            for (int i = _minLength; i <= _maxLength; i++)
            {
                vec += count[i + 1] - count[i];
                _limit[i] = vec - 1;
                vec <<= 1;
            }

            for (int i = _minLength + 1; i <= _maxLength; i++)
                _base[i] = ((_limit[i - 1] + 1) << 1) - count[i];
            _base[_minLength] = 0 - count[_minLength];   // base[i]: perm index = code - base[i]
        }

        public int Decode(BitReader bits)
        {
            int length = _minLength;
            int code = bits.Read(length);
            while (true)
            {
                if (length > _maxLength)
                    throw new InvalidDataException("bzip2 bad Huffman code.");
                if (code <= _limit[length])
                {
                    int index = code - _base[length];
                    if (index < 0 || index >= _perm.Length)
                        throw new InvalidDataException("bzip2 bad Huffman code.");
                    return _perm[index];
                }

                length++;
                code = (code << 1) | bits.Read(1);
            }
        }
    }

    private sealed class BitReader
    {
        private readonly byte[] _data;
        private long _bitPosition;

        public BitReader(byte[] data) => _data = data;

        public long BitsLeft => _data.Length * 8L - _bitPosition;

        public int Read(int n)
        {
            if (n > BitsLeft)
                throw new InvalidDataException("Unexpected end of the bzip2 data.");
            long value = 0;
            for (int i = 0; i < n; i++)
            {
                long position = _bitPosition++;
                value = (value << 1) | (uint)((_data[position >> 3] >> (7 - (int)(position & 7))) & 1);
            }

            return (int)value;
        }

        public void AlignToByte() => _bitPosition = (_bitPosition + 7) & ~7L;

        /// <summary>True when the next bytes are another stream header (BZh1..9).</summary>
        public bool AtByteBoundaryHeader()
        {
            long b = _bitPosition >> 3;
            return b + 4 <= _data.Length && _data[b] == 'B' && _data[b + 1] == 'Z' && _data[b + 2] == 'h' && _data[b + 3] is >= (byte)'1' and <= (byte)'9';
        }
    }
}
