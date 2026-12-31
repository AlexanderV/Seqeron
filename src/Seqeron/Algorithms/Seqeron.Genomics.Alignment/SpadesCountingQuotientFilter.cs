using System.Buffers.Binary;
using System.Numerics;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The counting quotient filter of SPAdes 3.15.5 (<c>assembler/ext/src/gqf/gqf.c</c>, <c>common/adt/cqf.hpp</c>) as <c>spades-hammer</c> uses it: one-at-a-time insertion
/// (<c>insert1</c>) and <c>qf_count_key_value</c>, 8-bit remainders, no values, single thread. The table is the same byte image as the C one (packed blocks of an 8-bit
/// offset, a 64-bit <c>occupieds</c> word, a 64-bit <c>runends</c> word and 64 slots), because an over-full filter depends on the layout: the block offsets saturate at
/// 255 and later insertions and lookups work on the damaged table. Reads and writes that leave the C allocation hit zeroed memory here.
/// </summary>
internal sealed class SpadesCountingQuotientFilter
{
    private const int SlotsPerBlock = 64;
    private const int RemainderBits = 8;
    private const int BlockBytes = 1 + 8 + 8 + SlotsPerBlock;

    /// <summary>How far past its own size the table may spill before the dataset is refused.</summary>
    private const int MaxSpill = 128;

    private byte[] _table;
    private readonly ulong _rangeMask;
    private readonly long _slotLimit;

    private const int HllPrecision = 24;

    /// <summary>
    /// <c>qbits</c> of <c>qf::cqf(maxn)</c> (<c>common/adt/cqf.hpp</c>) with <c>maxn</c> = <c>upper_bound_cardinality()</c> = 1.1 × the estimate of <c>hll::hll&lt;24&gt;</c>
    /// (<c>common/adt/hll.hpp</c>) over <paramref name="digests"/>: <c>qbits = max(7, ceil(log2 maxn)) + 1</c> (2^qbits slots, <c>qbits + 8</c> hash bits).
    /// </summary>
    public static int QuotientBitsFor(IEnumerable<ulong> digests)
    {
        const int m = 1 << HllPrecision;
        const ulong rest = ulong.MaxValue >> HllPrecision;
        var registers = new byte[m];
        foreach (ulong digest in digests)
        {
            int id = (int)(digest >> (64 - HllPrecision));
            byte rho = (byte)(BitOperations.LeadingZeroCount(digest & rest) - HllPrecision + 1);
            if (registers[id] < rho) registers[id] = rho;
        }

        double sum = 0.0;
        int zeros = 0;
        foreach (byte b in registers)
        {
            sum += Math.ScaleB(1.0, -b);
            if (b == 0) zeros++;
        }

        double estimate = 0.7213 / (1.0 + 1.079 / m) * m * m / sum;
        if (estimate <= 5.0 * m / 2 && zeros > 0) estimate = m * (Math.Log(m) - Math.Log(zeros));
        ulong maxn = (ulong)(1.1 * estimate);
        return Math.Max(7, (int)Math.Ceiling(Math.Log2(maxn))) + 1;
    }

    /// <summary><c>qf_init</c> with <c>nslots = 2^qbits</c> and <c>key_bits = qbits + 8</c>.</summary>
    public SpadesCountingQuotientFilter(int quotientBits)
    {
        ulong slots = 1UL << quotientBits;
        ulong extended = (ulong)(slots + 10 * Math.Sqrt(slots));
        long blocks = (long)((extended + SlotsPerBlock - 1) / SlotsPerBlock);
        _table = new byte[(blocks + 16) * BlockBytes];
        _slotLimit = blocks * SlotsPerBlock * MaxSpill;
        _rangeMask = (slots << RemainderBits) - 1;
    }

    /// <summary>The byte address of the block of <paramref name="slot"/>; the image grows (zeroed) when an over-full table spills past its end.</summary>
    private int Block(ulong slot)
    {
        if (slot >= (ulong)_slotLimit)
        {
            throw new InvalidOperationException("The counting quotient filter of spades-hammer over-fills far beyond its memory on this dataset.");
        }

        int at = (int)(slot / SlotsPerBlock) * BlockBytes;
        // eight blocks of head room: the 64-bit accesses of the reference reach into the following blocks
        if (at + 8 * BlockBytes > _table.Length) Array.Resize(ref _table, Math.Max(_table.Length * 2, at + 16 * BlockBytes));
        return at;
    }

    private int Offset(ulong slot) => _table[Block(slot)];

    private ulong Occupieds(ulong slot) => BinaryPrimitives.ReadUInt64LittleEndian(_table.AsSpan(Block(slot) + 1));

    private ulong Runends(ulong slot) => BinaryPrimitives.ReadUInt64LittleEndian(_table.AsSpan(Block(slot) + 9));

    private void SetRunends(ulong slot, ulong value) => BinaryPrimitives.WriteUInt64LittleEndian(_table.AsSpan(Block(slot) + 9), value);

    private static ulong Bit(ulong slot) => 1UL << (int)(slot % SlotsPerBlock);

    private bool IsRunend(ulong slot) => (Runends(slot) & Bit(slot)) != 0;

    private bool IsOccupied(ulong slot) => (Occupieds(slot) & Bit(slot)) != 0;

    private int SlotAddress(ulong slot) => Block(slot) + 17 + (int)(slot % SlotsPerBlock);

    private ulong Slot(ulong slot) => _table[SlotAddress(slot)];

    private void SetSlot(ulong slot, ulong value) => _table[SlotAddress(slot)] = (byte)value;

    /// <summary><c>REMAINDER_WORD(qf, i)</c>: the i-th group of eight slots.</summary>
    private Span<byte> RemainderWord(ulong word)
    {
        int at = Block(word / RemainderBits * SlotsPerBlock) + 17 + 8 * (int)(word % RemainderBits);
        return _table.AsSpan(at, 8);
    }

    private static ulong Mask(int bits) => bits >= 64 || bits < 0 ? ulong.MaxValue : (1UL << bits) - 1;

    private static int Select(ulong value, int rank)
    {
        if (rank >= BitOperations.PopCount(value)) return 64;
        for (int i = 0; i < rank; i++) value &= value - 1;
        return BitOperations.TrailingZeroCount(value);
    }

    private ulong RunEnd(ulong bucket)
    {
        ulong blockIndex = bucket / SlotsPerBlock;
        int intraOffset = (int)(bucket % SlotsPerBlock);
        ulong blocksOffset = (ulong)Offset(bucket);
        int intraRank = BitOperations.PopCount(Occupieds(bucket) & (intraOffset == 63 ? ulong.MaxValue : (2UL << intraOffset) - 1));
        if (intraRank == 0)
        {
            return blocksOffset <= (ulong)intraOffset ? bucket : SlotsPerBlock * blockIndex + blocksOffset - 1;
        }

        ulong endBlock = blockIndex + blocksOffset / SlotsPerBlock;
        int ignore = (int)(blocksOffset % SlotsPerBlock);
        int rank = intraRank - 1;
        int offset = Select(Runends(endBlock * SlotsPerBlock) & ~Mask(ignore), rank);
        while (offset == SlotsPerBlock)
        {
            ulong word = Runends(endBlock * SlotsPerBlock);
            rank -= BitOperations.PopCount(ignore != 0 ? word & ~Mask(ignore) : word);
            endBlock++;
            ignore = 0;
            offset = Select(Runends(endBlock * SlotsPerBlock), rank);
        }

        ulong end = SlotsPerBlock * endBlock + (ulong)offset;
        return end < bucket ? bucket : end;
    }

    private int OffsetLowerBound(ulong slot)
    {
        int slotOffset = (int)(slot % SlotsPerBlock);
        int blockOffset = Offset(slot);
        ulong occupieds = Occupieds(slot) & Mask(slotOffset + 1);
        if (blockOffset <= slotOffset)
        {
            ulong runends = (Runends(slot) & Mask(slotOffset)) >> blockOffset;
            return BitOperations.PopCount(occupieds) - BitOperations.PopCount(runends);
        }

        return blockOffset - slotOffset + BitOperations.PopCount(occupieds);
    }

    private ulong FirstEmptySlot(ulong from)
    {
        for (long steps = 0; steps < _slotLimit; steps++)
        {
            int t = OffsetLowerBound(from);
            if (t == 0) return from;
            from = unchecked(from + (ulong)(long)t);
        }

        throw new InvalidOperationException("The counting quotient filter of spades-hammer finds no empty slot on this dataset (the reference loops).");
    }

    private static ulong ShiftIntoB(ulong a, ulong b, int start, int end, int amount)
    {
        ulong carry = start == 0 ? a >> (64 - amount) : 0;
        // BITMASK(end - start) << start; a negative width (end = 0) is the shift by (64 - start) mod 64 of the compiled code
        int width = end - start;
        ulong range = (width == 64 ? ulong.MaxValue : (1UL << (width & 63)) - 1) << start;
        return carry | ((range & b) << amount & range) | (b & ~range);
    }

    private void ShiftRemainders(ulong start, ulong empty)
    {
        ulong lastWord = (empty + 1) * RemainderBits / 64;
        ulong firstWord = start * RemainderBits / 64;
        int end = (int)((empty + 1) * RemainderBits % 64);
        int begin = (int)(start * RemainderBits % 64);
        while (lastWord != firstWord)
        {
            ulong a = BinaryPrimitives.ReadUInt64LittleEndian(RemainderWord(lastWord - 1));
            var target = RemainderWord(lastWord);
            BinaryPrimitives.WriteUInt64LittleEndian(target, ShiftIntoB(a, BinaryPrimitives.ReadUInt64LittleEndian(target), 0, end, RemainderBits));
            lastWord--;
            end = 64;
        }

        var first = RemainderWord(lastWord);
        BinaryPrimitives.WriteUInt64LittleEndian(first, ShiftIntoB(0, BinaryPrimitives.ReadUInt64LittleEndian(first), begin, end, RemainderBits));
    }

    private void ShiftRunends(ulong first, ulong last)
    {
        ulong firstWord = first / 64;
        int begin = (int)(first % 64);
        ulong lastWord = (last + 2) / 64;
        int end = (int)((last + 2) % 64);
        while (lastWord != firstWord)
        {
            SetRunends(64 * lastWord, ShiftIntoB(Runends(64 * (lastWord - 1)), Runends(64 * lastWord), 0, end, 1));
            end = 64;
            lastWord--;
        }

        SetRunends(64 * lastWord, ShiftIntoB(0, Runends(64 * lastWord), begin, end, 1));
    }

    /// <summary><c>cqf::add(d)</c> = <c>qf_insert(d &amp; range_mask, 0, 1)</c> = <c>insert1</c>.</summary>
    public void Add(ulong digest)
    {
        ulong hash = digest & _rangeMask;
        ulong remainder = hash & 0xFF;
        ulong bucket = hash >> RemainderBits;
        if (OffsetLowerBound(bucket) == 0)
        {
            SetRunends(bucket, Runends(bucket) | Bit(bucket));
            SetSlot(bucket, remainder);
            SetOccupied(bucket);
            return;
        }

        ulong runEnd = RunEnd(bucket);
        int operation = 0;
        ulong insertIndex = runEnd + 1;
        ulong newValue = remainder;
        ulong runStart = bucket == 0 ? 0 : RunEnd(bucket - 1) + 1;
        if (IsOccupied(bucket))
        {
            ulong current = Slot(runStart);
            ulong zeroTerminator = runStart;
            if (current == 0)
            {
                ulong t = runStart + 1;
                while (t < runEnd && Slot(t) != 0) t++;
                if (t < runEnd && Slot(t + 1) == 0) zeroTerminator = t + 1;
                else if (runStart < runEnd && Slot(runStart + 1) == 0) zeroTerminator = runStart + 1;
                if (remainder != 0)
                {
                    runStart = zeroTerminator + 1;
                    current = Slot(runStart);
                }
            }

            while (current < remainder && runStart <= runEnd)
            {
                if (runStart < runEnd && Slot(runStart + 1) < current)
                {
                    runStart += 2;
                    while (runStart < runEnd && Slot(runStart) != current) runStart++;
                    runStart++;
                }
                else
                {
                    runStart++;
                }

                current = Slot(runStart);
            }

            if (runStart > runEnd)
            {
                operation = 1;
                insertIndex = runStart;
            }
            else if (current != remainder
                || runStart == runEnd
                || (remainder > 0 && Slot(runStart + 1) > remainder)
                || (remainder == 0 && zeroTerminator == runStart))
            {
                operation = 2;
                insertIndex = runStart;
            }
            else if ((remainder > 0 && Slot(runStart + 1) == remainder) || (remainder == 0 && zeroTerminator == runStart + 1))
            {
                operation = 2;
                insertIndex = runStart + 1;
                newValue = 0;
            }
            else if (remainder == 0 && zeroTerminator == runStart + 2)
            {
                operation = 2;
                insertIndex = runStart + 1;
                newValue = 1;
            }
            else
            {
                insertIndex = runStart + 1;
                while (Slot(insertIndex + 1) != remainder) insertIndex++;

                ulong digit, carry;
                do
                {
                    carry = 0;
                    digit = Slot(insertIndex);
                    if (digit == 0)
                    {
                        digit++;
                        if (digit == current) digit++;
                    }

                    digit = (digit + 1) & 0xFF;
                    if (digit == 0) { digit++; carry = 1; }
                    if (digit == current) digit = (digit + 1) & 0xFF;
                    if (digit == 0) { digit++; carry = 1; }
                    SetSlot(insertIndex, digit);
                    insertIndex--;
                }
                while (insertIndex > runStart && carry != 0);

                if (insertIndex == runStart && (carry > 0 || (current != 0 && digit >= current)))
                {
                    operation = 2;
                    insertIndex = runStart + 1;
                    newValue = carry == 0 ? 0UL : 2UL;
                }
                else
                {
                    operation = -1;
                }
            }
        }

        if (operation >= 0)
        {
            ulong empty = FirstEmptySlot(runEnd + 1);
            ShiftRemainders(insertIndex, empty);
            SetSlot(insertIndex, newValue);
            ShiftRunends(insertIndex, empty - 1);
            switch (operation)
            {
                case 0:
                    SetRunends(insertIndex, Runends(insertIndex) | Bit(insertIndex));
                    break;
                case 1:
                    SetRunends(insertIndex - 1, Runends(insertIndex - 1) & ~Bit(insertIndex - 1));
                    SetRunends(insertIndex, Runends(insertIndex) | Bit(insertIndex));
                    break;
                default:
                    SetRunends(insertIndex, Runends(insertIndex) & ~Bit(insertIndex));
                    break;
            }

            for (ulong i = bucket / SlotsPerBlock + 1; i <= empty / SlotsPerBlock; i++)
            {
                int at = Block(i * SlotsPerBlock);
                if (_table[at] < byte.MaxValue) _table[at]++;
            }
        }

        SetOccupied(bucket);
    }

    private void SetOccupied(ulong bucket) => BinaryPrimitives.WriteUInt64LittleEndian(_table.AsSpan(Block(bucket) + 1), Occupieds(bucket) | Bit(bucket));

    /// <summary><c>decode_counter</c>: the last slot of the counter that starts at <paramref name="index"/>, its remainder and count.</summary>
    private ulong Decode(ulong index, out ulong remainder, out ulong count)
    {
        ulong rem = remainder = Slot(index);
        if (IsRunend(index)) { count = 1; return index; }

        ulong digit = Slot(index + 1);
        if (IsRunend(index + 1) || (rem > 0 && digit >= rem))
        {
            count = digit == rem ? 2UL : 1UL;
            return index + (digit == rem ? 1UL : 0UL);
        }

        if (rem > 0 && digit == 0 && Slot(index + 2) == rem) { count = 3; return index + 2; }

        if (rem == 0 && digit == 0)
        {
            if (Slot(index + 2) == 0) { count = 3; return index + 2; }
            count = 2;
            return index + 1;
        }

        ulong value = 0;
        ulong numberBase = 256UL - (rem != 0 ? 2UL : 1UL);
        ulong end = index + 1;
        while (digit != rem && !IsRunend(end))
        {
            if (digit > rem) digit--;
            if (digit != 0 && rem != 0) digit--;
            value = unchecked(value * numberBase + digit);
            end++;
            digit = Slot(end);
        }

        if (rem != 0) { count = value + 3; return end; }
        if (IsRunend(end) || Slot(end + 1) != 0) { count = 1; return index; }
        count = value + 4;
        return end + 1;
    }

    /// <summary><c>cqf::lookup(d)</c> = <c>qf_count_key_value</c>.</summary>
    public ulong Count(ulong digest)
    {
        ulong hash = digest & _rangeMask;
        ulong remainder = hash & 0xFF;
        ulong bucket = hash >> RemainderBits;
        if (!IsOccupied(bucket)) return 0;

        ulong runStart = bucket == 0 ? 0 : RunEnd(bucket - 1) + 1;
        if (runStart < bucket) runStart = bucket;

        ulong end;
        do
        {
            end = Decode(runStart, out ulong current, out ulong count);
            if (current == remainder) return count;
            runStart = end + 1;
        }
        while (!IsRunend(end));

        return 0;
    }
}
