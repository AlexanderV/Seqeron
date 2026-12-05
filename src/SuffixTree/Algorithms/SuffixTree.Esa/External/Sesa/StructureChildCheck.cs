namespace SuffixTree.Esa.External;

/// <summary>
/// The child table and the header statistics against the LCP array (work package S2.8: the check of 1b.7f at 64-bit ranks and values): the lcp-interval scan of the builder runs over the verified LCP array with a stack that spills to a file when the tree is
/// deeper than the memory limit, every cell that the scan defines is compared with the stored one and counted, the cells that it does not define must be zero, and NODE_COUNT, LRS_DEPTH and LRS_RANK are recomputed. The depth of the stack is the
/// number of nested intervals, at most the largest LCP value + 1: a few thousand for a genome, n for a^n (32 bytes per level, in the spill file beyond the memory limit).
/// </summary>
internal static class StructureChildCheck
{
    /// <summary>Checks the child table and the statistics; returns the memory of the scan's stack at its peak.</summary>
    internal static long Run<TPos>(StructureInput<TPos> input, ulong[] written, StructurePass.ScratchDirectory spillDirectory)
        where TPos : struct, IPosReader
    {
        long n = input.N;
        var sink = new ChildCompareSink<TPos>(input.Child, n, written, input.ChildTagged);
        long stackBytes;
        // the stack never holds more frames than the depths 0 .. n - 1 (the open intervals have strictly rising depths, and no LCP value of a text of n symbols is above n - 1): a stack of the size of the tuning, 2^22 frames, is made only for a text that can use it
        int capacity = Math.Max(2, checked((int)Math.Min(SesaVerifierTuning.StackEntries, n + 1)));
        using (var stack = new FrameStack(capacity, spillDirectory))
        {
            Scan(input.Lcp, n, ref sink, stack);
            stackBytes = stack.PeakMemoryBytes;
        }
        long nonZero = CountNonZero(input.Child, n + 1);
        if (nonZero != sink.Writes) throw new InvalidDataException($"the child table has {nonZero} cells in use but the LCP array defines {sink.Writes}: the file is damaged");
        long nodeCount = 1 + sink.Internal + (n + 1L);
        if (input.NodeCount != nodeCount) throw new InvalidDataException($"NODE_COUNT is {input.NodeCount} but the lcp-interval tree has {nodeCount} nodes: the file is damaged");
        if (input.LrsDepth != sink.LrsDepth) throw new InvalidDataException($"LRS_DEPTH is {input.LrsDepth} but the deepest internal node has depth {sink.LrsDepth}: the file is damaged");
        long expectedRank = sink.LrsDepth == 0 ? -1 : sink.LrsRank;
        if (input.LrsRank != expectedRank) throw new InvalidDataException($"LRS_RANK is {input.LrsRank} but the first deepest interval starts at rank {expectedRank}: the file is damaged");
        return stackBytes;
    }

    /// <summary>The cells of a table that are not zero.</summary>
    private static long CountNonZero<TPos>(TPos cells, long count)
        where TPos : struct, IPosReader
    {
        long total = 0;
        for (long i = 0; i < count; i++)
        {
            if (cells.Get(i) != 0) total++;
        }
        return total;
    }

    /// <summary>
    /// The bottom-up scan of <see cref="LcpIntervalScan"/> with a stack that may spill; the same events in the same order (the structure and the sinks are those of the scan the builder uses, this copy exists because the original keeps its stack in
    /// four arrays that grow with the depth of the tree, 16 bytes per level, and the tree of a^n has n levels).
    /// </summary>
    private static void Scan<TPos>(CompactLcp lcp, long n, ref ChildCompareSink<TPos> sink, FrameStack stack)
        where TPos : struct, IPosReader
    {
        CompactLcp.LongCursor cursor = lcp.CreateLongCursor();
        stack.Push(new Frame(0, 0, -1, -1));
        long next = 1;
        for (long i = 1; i <= n + 1; i++)
        {
            long cur = i <= n ? cursor.Get(next++) : -1;
            if (i <= n && cur < 0) throw new InvalidDataException($"LCP[{i}] is negative: the file is damaged");
            long left = i - 1;
            while (stack.Count > 0 && stack.Top.Ell > cur)
            {
                Frame f = stack.Pop();
                long below = stack.Count > 0 ? stack.Top.Ell : -1;
                sink.Close(f.Ell, f.Lb, i - 1, f.First, stack.Count == 0 || cur < below);
                left = f.Lb;
            }
            if (i > n) break;
            ref Frame top = ref stack.TopRef;
            if (top.Ell < cur)
            {
                stack.Push(new Frame(cur, left, i, i));
                sink.LIndex(-1, i);
            }
            else if (top.First < 0)
            {
                top.First = i;
                top.Last = i;
                sink.LIndex(-1, i);
            }
            else
            {
                sink.LIndex(top.Last, i);
                top.Last = i;
            }
        }
    }

    /// <summary>An open lcp-interval: its depth, left bound, first l-index and last l-index so far (-1: none yet).</summary>
    private struct Frame(long ell, long lb, long first, long last)
    {
        internal long Ell = ell;
        internal long Lb = lb;
        internal long First = first;
        internal long Last = last;
    }

    /// <summary>The bytes of a <see cref="Frame"/>.</summary>
    private const int FrameBytes = 32;

    /// <summary>The expected writes of the layout of the section's codec (packed: the raw value, a next link only when it is not <c>k + 1</c>; tagged: the kind in bits 30-31, a next link for every l-index that has a successor), compared with the cells of the section.</summary>
    private struct ChildCompareSink<TPos>
        where TPos : struct, IPosReader
    {
        private const ulong NextKind = 1UL << 30;
        private const ulong UpKind = 2UL << 30;
        private const ulong DownKind = 3UL << 30;

        private readonly TPos _cells;
        private readonly long _n;
        private readonly ulong[] _seen;
        private readonly bool _tagged;
        internal long Writes;
        internal long Internal;
        internal long LrsDepth;
        internal long LrsRank;

        internal ChildCompareSink(TPos cells, long n, ulong[] seen, bool tagged)
        {
            _cells = cells;
            _n = n;
            _seen = seen;
            _tagged = tagged;
        }

        public void LIndex(long previous, long k)
        {
            if (previous < 0) return;
            if (_tagged) Expect(previous, NextKind | (ulong)k);
            else if (k != previous + 1) Expect(previous, (ulong)k);
        }

        public void Close(long ell, long lb, long rb, long first, bool lastChild)
        {
            ulong kind = lastChild ? DownKind : UpKind;
            Expect(lastChild ? lb : rb, _tagged ? kind | (ulong)first : (ulong)first);
            if (ell <= 0) return;
            Internal++;
            if (ell > LrsDepth)
            {
                LrsDepth = ell;
                LrsRank = lb;
            }
        }

        private void Expect(long cell, ulong value)
        {
            if ((ulong)cell > (ulong)_n) throw new InvalidDataException($"the lcp-interval scan defines the cell {cell} of a child table of {_n + 1} cells: the file is damaged");
            ref ulong word = ref _seen[cell >> 6];
            ulong mask = StructureTuples.Bit(cell);
            if ((word & mask) != 0) throw new InvalidDataException($"the lcp-interval scan defines the child table cell {cell} twice: the file is damaged");
            word |= mask;
            Writes++;
            ulong stored = _cells.Get(cell);
            if (stored != value) throw new InvalidDataException($"the child table cell {cell} holds {stored} but the LCP array defines {value}: the file is damaged");
        }
    }

    /// <summary>
    /// A stack of <see cref="Frame"/>s that keeps at most <c>capacity</c> frames in memory: when it is full the older half goes to a temporary file (block after block, last in first out), and a pop that empties the in-memory part
    /// reads the last block back. The file is created at the first spill and deleted when the stack is disposed.
    /// </summary>
    private sealed class FrameStack : IDisposable
    {
        private readonly Frame[] _frames;
        private readonly int _half;
        private readonly StructurePass.ScratchDirectory _directory;
        private int _count;
        private long _spilled;
        private FileStream? _file;
        private long _peak;

        internal FrameStack(int capacity, StructurePass.ScratchDirectory directory)
        {
            _frames = new Frame[capacity];
            _half = capacity / 2;
            _directory = directory;
        }

        /// <summary>Frames on the stack, those on disk included.</summary>
        internal long Count => _count + _spilled;

        internal long PeakMemoryBytes => _peak * FrameBytes;

        internal Frame Top => _frames[_count - 1];

        internal ref Frame TopRef => ref _frames[_count - 1];

        internal void Push(Frame frame)
        {
            if (_count == _frames.Length) Spill();
            _frames[_count++] = frame;
            if (_count > _peak) _peak = _count;
        }

        internal Frame Pop()
        {
            Frame top = _frames[--_count];
            if (_count == 0 && _spilled > 0) Refill();
            return top;
        }

        private void Spill()
        {
            if (_file is null)
            {
                string path = Path.Combine(_directory.Path, "stack-" + Guid.NewGuid().ToString("N"));
                _file = new FileStream(path, FileMode.CreateNew, FileAccess.ReadWrite, FileShare.None, 1 << 16, FileOptions.DeleteOnClose);
            }
            _file.Seek(_spilled * FrameBytes, SeekOrigin.Begin);
            _file.Write(System.Runtime.InteropServices.MemoryMarshal.AsBytes(_frames.AsSpan(0, _half)));
            _spilled += _half;
            Array.Copy(_frames, _half, _frames, 0, _count - _half);
            _count -= _half;
        }

        private void Refill()
        {
            int take = checked((int)Math.Min(_half, _spilled));
            _file!.Seek((_spilled - take) * FrameBytes, SeekOrigin.Begin);
            _file.ReadExactly(System.Runtime.InteropServices.MemoryMarshal.AsBytes(_frames.AsSpan(0, take)));
            _spilled -= take;
            _count = take;
        }

        public void Dispose() => _file?.Dispose();
    }
}
