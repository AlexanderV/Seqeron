#!/usr/bin/env python3
"""The hand-made mutants of work package S2.14b (prefix s214b_): single-site changes of the code that decides which blocks of the builder's arenas are backed by a mapping-sized block (`BlockBacking`: the floor, the minimum, the two bounds), of the arena that
   applies the rule and keeps the books (`BudgetedArena.Allocate`, `ReleaseTo`, `Dispose`), of the counters of the budget (`ArenaBudget`: physical live / peak / ever bytes, padded blocks live / ever) and of the garbage bound that collects and decommits
   (`GarbageBound`: the interval, the generation, the mode). A mutant changes the memory or its accounting and not an output; a test of the package has to see it. Writes the list that run_s25b_mutants.py runs and checks that every `old` text occurs
   exactly once in its file.
   usage: make_s214b_mutants.py <repo root> <out.json>"""
import json, sys

ROOT = sys.argv[1]
OUT = sys.argv[2]
S = 'src/SuffixTree/Algorithms/SuffixTree.Esa/External/'
T = 'FullyQualifiedName~SuffixTree.Esa.Tests.'
# stage 1: the classes of the package and the classes that own the mutated code
F_BACKING = '(' + T + 'External.MappedBlockTests|' + T + 'External.MappedBlockRssTests|' + T + 'External.ArenaBudgetTests)'
F_GARBAGE = '(' + T + 'External.GarbageBoundTests|' + T + 'External.DistScratchTests)'
F_POOL = '(' + T + 'External.PositionBuffersTests|' + T + 'External.SaPositionGap1b9cTests|' + T + 'External.SaGapTests|' + T + 'External.BucketSorterTests)'
# stage 2: the default-set classes that run the arenas of the builder (a mutant of the arena that no class of stage 1 sees may be seen by a phase)
STAGE2 = ('(' + T + 'External.BucketSorterTests|' + T + 'External.ExternalLcpTests|' + T + 'External.ChildScanTests|' + T + 'External.SpillStackTests|' + T + 'External.ExternalDcsTests|' + T + 'External.DistTests|' + T + 'External.DistScratchTests|'
          + T + 'External.Ph6Tests|' + T + 'External.LcpChildBuilderTests|' + T + 'External.SaBuilderTests|' + T + 'Safety.BufAndArenaTests)')
# stage 3: the build of a whole container
STAGE3 = '(' + T + 'External.SesaBuilderTests)'
M = []


def m(id_, desc, file, old, new, filt):
    M.append({'id': 's214b_' + id_, 'desc': desc, 'file': S + file, 'old': old, 'new': new, 'filter': filt, 'stage2': STAGE2, 'stage3': STAGE3})


B = 'BlockBacking.cs'
m('B01', 'the floor is 32 MiB (the largest threshold of the C library), not above it', B, 'new((32L << 20) + (64L << 10), 128L << 10)', 'new(32L << 20, 128L << 10)', F_BACKING)
m('B02', 'the floor is 16 MiB + 64 KiB', B, 'new((32L << 20) + (64L << 10), 128L << 10)', 'new((16L << 20) + (64L << 10), 128L << 10)', F_BACKING)
m('B03', 'the floor is 64 MiB + 64 KiB', B, 'new((32L << 20) + (64L << 10), 128L << 10)', 'new((64L << 20) + (64L << 10), 128L << 10)', F_BACKING)
m('B04', 'the minimum payload is 1 MiB', B, 'new((32L << 20) + (64L << 10), 128L << 10)', 'new((32L << 20) + (64L << 10), 1L << 20)', F_BACKING)
m('B05', 'the minimum payload is 64 KiB', B, 'new((32L << 20) + (64L << 10), 128L << 10)', 'new((32L << 20) + (64L << 10), 64L << 10)', F_BACKING)
m('B06', 'a payload of exactly the minimum is not padded', B, 'payloadBytes >= MappedFromPayloadBytes', 'payloadBytes > MappedFromPayloadBytes', F_BACKING)
m('B07', 'a payload of exactly the floor is padded', B, 'payloadBytes < MappedFloorBytes', 'payloadBytes <= MappedFloorBytes', F_BACKING)
m('B08', 'a payload above the floor is padded (the floor is shorter than the block)', B, ' && payloadBytes < MappedFloorBytes;', ';', F_BACKING)
m('B09', 'every payload of any size is padded', B, 'payloadBytes >= MappedFromPayloadBytes && payloadBytes < MappedFloorBytes', 'payloadBytes >= 0', F_BACKING)
m('B10', 'the off rule pads from a payload of zero', B, 'internal static BlockBacking Off => new(0, long.MaxValue);', 'internal static BlockBacking Off => new(0, 0);', F_BACKING)
m('B11', 'the off rule has a floor and a minimum that apply', B, 'internal static BlockBacking Off => new(0, long.MaxValue);', 'internal static BlockBacking Off => new(1 << 20, 1 << 10);', F_BACKING)

A = 'ArenaBudget.cs'
m('C01', 'a budget made without a rule pads nothing (the default rule is empty)', A, 'Backing = backing ?? BlockBacking.Production;', 'Backing = backing ?? default;', F_BACKING)
m('C02', 'a budget made without a rule is the off rule', A, 'Backing = backing ?? BlockBacking.Production;', 'Backing = backing ?? BlockBacking.Off;', F_BACKING)
m('C03', 'the peak of the backing is not raised', A, '        Atomic.RaiseTo(ref _physicalPeak, now);\n', '', F_BACKING)
m('C04', 'the backing of the blocks ever allocated is not counted', A, '        Interlocked.Add(ref _physicalEver, physicalBytes);\n', '', F_BACKING)
m('C05', 'an unpadded block is counted as padded', A, '        if (!padded) return;\n', '', F_BACKING)
m('C06', 'the padded blocks ever allocated are not counted', A, '        Interlocked.Increment(ref _mappedEver);\n', '', F_BACKING)
m('C07', 'the padded blocks live are not counted', A, '        Interlocked.Increment(ref _mappedLive);\n', '', F_BACKING)
m('C08', 'the backing that is freed is not subtracted', A, '        Interlocked.Add(ref _physicalLive, -physicalBytes);\n', '', F_BACKING)
m('C09', 'the padded blocks that are freed are not subtracted', A, '        Interlocked.Add(ref _mappedLive, -paddedBlocks);\n', '', F_BACKING)
m('C10', 'the peak of the backing is the last value, not the largest', A, '        Atomic.RaiseTo(ref _physicalPeak, now);\n', '        Interlocked.Exchange(ref _physicalPeak, now);\n', F_BACKING)

m('A01', 'a guarded arena is padded as well', A, 'bool padded = !_arena.Guarded && Budget.Backing.Applies(bytes);', 'bool padded = Budget.Backing.Applies(bytes);', F_BACKING)
m('A02', 'no block is padded', A, 'bool padded = !_arena.Guarded && Budget.Backing.Applies(bytes);', 'bool padded = false;', F_BACKING)
m('A03', 'every block of an arena without guards is padded', A, 'bool padded = !_arena.Guarded && Budget.Backing.Applies(bytes);', 'bool padded = !_arena.Guarded;', F_BACKING)
m('A04', 'only a guarded arena is padded', A, 'bool padded = !_arena.Guarded && Budget.Backing.Applies(bytes);', 'bool padded = _arena.Guarded && Budget.Backing.Applies(bytes);', F_BACKING)
m('A05', 'the backing is one element longer than the floor', A, 'backing = checked((int)((Budget.Backing.MappedFloorBytes + elementBytes - 1) / elementBytes));', 'backing = checked((int)((Budget.Backing.MappedFloorBytes + elementBytes) / elementBytes));', F_BACKING)
m('A06', 'the backing is rounded down to whole elements', A, 'backing = checked((int)((Budget.Backing.MappedFloorBytes + elementBytes - 1) / elementBytes));', 'backing = checked((int)(Budget.Backing.MappedFloorBytes / elementBytes));', F_BACKING)
m('A07', 'the backing is the payload (the block is allocated at its own length)', A, 'backing = checked((int)((Budget.Backing.MappedFloorBytes + elementBytes - 1) / elementBytes));', 'backing = length;', F_BACKING)
m('A08', 'the padded block is not zeroed when it must be', A, 'Buf<T> whole = _arena.Allocate<T>(backing, zero, name);', 'Buf<T> whole = _arena.Allocate<T>(backing, false, name);', F_BACKING)
m('A09', 'the padded block is zeroed when it must not be (poison is off, so only the time changes)', A, 'Buf<T> whole = _arena.Allocate<T>(backing, zero, name);', 'Buf<T> whole = _arena.Allocate<T>(backing, true, name);', F_BACKING)
m('A10', 'the view of a padded block is as long as its backing', A, 'block = new Buf<T>(whole.Pointer, length, name);', 'block = new Buf<T>(whole.Pointer, backing, name);', F_BACKING)
m('A11', 'the backing of a padded block is recorded as its payload', A, '_held.Add(new Held(bytes, physical, padded));', '_held.Add(new Held(bytes, bytes, padded));', F_BACKING)
m('A12', 'a padded block is recorded as unpadded', A, '_held.Add(new Held(bytes, physical, padded));', '_held.Add(new Held(bytes, physical, false));', F_BACKING)
m('A13', 'the budget is told the payload as the backing', A, 'Budget.NoteAllocated(physical, padded);', 'Budget.NoteAllocated(bytes, padded);', F_BACKING)
m('A14', 'the budget is told that the block is unpadded', A, 'Budget.NoteAllocated(physical, padded);', 'Budget.NoteAllocated(physical, false);', F_BACKING)
m('A15', 'the arena counts its live payload as the backing', A, '            _live += bytes;\n            Budget.NoteAllocated', '            _live += physical;\n            Budget.NoteAllocated', F_BACKING)
m('A16', 'the release does not give the backing back', A, '            physical += _held[i].Physical;\n            if (_held[i].Padded) padded++;\n            _held.RemoveAt(i);', '            if (_held[i].Padded) padded++;\n            _held.RemoveAt(i);', F_BACKING)
m('A17', 'the release does not count the padded blocks that it frees', A, '            if (_held[i].Padded) padded++;\n            _held.RemoveAt(i);', '            _held.RemoveAt(i);', F_BACKING)
m('A18', 'the disposal does not give the backing back', A, '        foreach (Held h in _held)\n        {\n            physical += h.Physical;\n            if (h.Padded) padded++;', '        foreach (Held h in _held)\n        {\n            if (h.Padded) padded++;', F_BACKING)
m('A19', 'the disposal does not count the padded blocks that it frees', A, '            physical += h.Physical;\n            if (h.Padded) padded++;\n        }', '            physical += h.Physical;\n        }', F_BACKING)
m('A20', 'the release frees the payload of the blocks above the mark only', A, '            freed += _held[i].Payload;\n            physical += _held[i].Physical;', '            freed += _held[i].Payload;\n            physical += _held[i].Payload;', F_BACKING)
m('A21', 'the release of a mark gives the backing to the budget after the arena, outside the finally', A, '        finally\n        {\n            Budget.NoteFreed(physical, padded);\n            Budget.Release(freed);\n        }\n    }\n\n    /// <summary>Throws', '        finally\n        {\n            Budget.Release(freed);\n        }\n        Budget.NoteFreed(physical, padded);\n    }\n\n    /// <summary>Throws', F_BACKING)

G = 'GarbageBound.cs'
m('G01', 'the bound collects after 8 MB', G, 'internal const long CollectEveryBytes = 2L << 20;', 'internal const long CollectEveryBytes = 8L << 20;', F_GARBAGE)
m('G02', 'the bound collects after 1 MB', G, 'internal const long CollectEveryBytes = 2L << 20;', 'internal const long CollectEveryBytes = 1L << 20;', F_GARBAGE)
m('G03', 'the collection is of generation 1', G, 'GC.Collect(2, GCCollectionMode.Aggressive, blocking: true, compacting: true)', 'GC.Collect(1, GCCollectionMode.Aggressive, blocking: true, compacting: true)', F_GARBAGE)
m('G04', 'the collection is of generation 0', G, 'GC.Collect(2, GCCollectionMode.Aggressive, blocking: true, compacting: true)', 'GC.Collect(0, GCCollectionMode.Aggressive, blocking: true, compacting: true)', F_GARBAGE)
m('G05', 'the collection does not decommit (forced, not aggressive)', G, 'GC.Collect(2, GCCollectionMode.Aggressive, blocking: true, compacting: true)', 'GC.Collect(2, GCCollectionMode.Forced, blocking: true, compacting: true)', F_GARBAGE)
m('G06', 'the collection may be skipped by the runtime (optimized)', G, 'GC.Collect(2, GCCollectionMode.Aggressive, blocking: true, compacting: true)', 'GC.Collect(2, GCCollectionMode.Optimized, blocking: true, compacting: true)', F_GARBAGE)
m('G07', 'the collection does not compact', G, 'GC.Collect(2, GCCollectionMode.Aggressive, blocking: true, compacting: true)', 'GC.Collect(2, GCCollectionMode.Aggressive, blocking: true, compacting: false)', F_GARBAGE)
m('G08', 'the collection is not blocking', G, 'GC.Collect(2, GCCollectionMode.Aggressive, blocking: true, compacting: true)', 'GC.Collect(2, GCCollectionMode.Aggressive, blocking: false, compacting: true)', F_GARBAGE)
m('G09', 'the shared bound forces nothing', G, 'GC.CollectionCount(0), CollectAndDecommit);', 'GC.CollectionCount(0), () => { });', F_GARBAGE)

P = 'Sort/PositionBuffers.cs'
m('P01', 'the shortest array is 8 positions', P, 'internal const int MinLength = 16;', 'internal const int MinLength = 8;', F_POOL)
m('P02', 'the shortest array is 32 positions', P, 'internal const int MinLength = 16;', 'internal const int MinLength = 32;', F_POOL)
m('P03', 'the longest kept array is 1 Mi positions', P, 'internal const int MaxPooledLength = 1 << 22;', 'internal const int MaxPooledLength = 1 << 20;', F_POOL)
m('P04', 'the longest kept array is 8 Mi positions', P, 'internal const int MaxPooledLength = 1 << 22;', 'internal const int MaxPooledLength = 1 << 23;', F_POOL)
m('P05', 'a request of exactly the limit is made exactly, not taken from the pool', P, 'if (minimumLength <= MaxPooledLength)', 'if (minimumLength < MaxPooledLength)', F_POOL)
m('P06', 'an array of exactly the limit is not kept', P, 'if (length < MinLength || length > MaxPooledLength || !BitOperations.IsPow2(length)) return;', 'if (length < MinLength || length >= MaxPooledLength || !BitOperations.IsPow2(length)) return;', F_POOL)
m('P07', 'an array whose length is not a power of two is kept', P, 'if (length < MinLength || length > MaxPooledLength || !BitOperations.IsPow2(length)) return;', 'if (length < MinLength || length > MaxPooledLength) return;', F_POOL)
m('P08', 'an array of the shortest length is not kept', P, 'if (length < MinLength || length > MaxPooledLength || !BitOperations.IsPow2(length)) return;', 'if (length <= MinLength || length > MaxPooledLength || !BitOperations.IsPow2(length)) return;', F_POOL)
m('P09', 'the arrays that are made are not counted', P, '            Interlocked.Increment(ref _created);\n', '', F_POOL)
m('P10', 'the arrays that are rented are not counted', P, '        Interlocked.Increment(ref _rented);\n', '', F_POOL)
m('P11', 'a returned array is not subtracted from the outstanding', P, '        Interlocked.Decrement(ref _outstanding);\n', '', F_POOL)
m('P12', 'the peak of the outstanding is not raised', P, '        Atomic.RaiseTo(ref _peakOutstanding, now);\n', '', F_POOL)
m('P13', 'a returned array is not kept', P, '        _free[Index(length)].Push(array);\n', '', F_POOL)
m('P14', 'a rented array is never taken from the pool', P, '            _free[Index(length)].TryPop(out array);\n', '', F_POOL)
m('P15', 'the pool is not emptied by Clear', P, '        foreach (ConcurrentStack<uint[]> s in _free) s.Clear();\n', '', F_POOL)
m('P16', 'a request below the shortest length is rounded from the request', P, 'RoundUpToPowerOf2((uint)Math.Max(minimumLength, MinLength))', 'RoundUpToPowerOf2((uint)minimumLength)', F_POOL)
m('P17', 'the length of an array is the request, not the next power of two', P, 'length = (int)BitOperations.RoundUpToPowerOf2((uint)Math.Max(minimumLength, MinLength));', 'length = Math.Max(minimumLength, MinLength);', F_POOL)
m('P18', 'a negative length is not refused', P, '        ArgumentOutOfRangeException.ThrowIfNegative(minimumLength);\n', '', F_POOL)
m('P19', 'the sizes share the stack of the next size', P, 'private static int Index(int length) => BitOperations.Log2((uint)length) - BitOperations.Log2(MinLength);', 'private static int Index(int length) => Math.Min(BitOperations.Log2((uint)length) - BitOperations.Log2(MinLength) + 1, BitOperations.Log2(MaxPooledLength) - BitOperations.Log2(MinLength));', F_POOL)

W = 'Sort/PositionStore.cs'
m('W01', 'the writer rents its buffer from the shared pool of the runtime', W, '_buffer = files.Buffers.Rent(Math.Min(_capacity, Math.Max(expected, 16)));', '_buffer = System.Buffers.ArrayPool<uint>.Shared.Rent(Math.Min(_capacity, Math.Max(expected, 16)));', F_POOL)
m('W02', 'the buffer of a bucket that went to a file is not given back at Complete', W, '        _files.Buffers.Return(_buffer);\n        _buffer = [];\n        return new FilePositions', '        _buffer = [];\n        return new FilePositions', F_POOL)
m('W03', 'a writer that is disposed uncompleted does not give its buffer back', W, 'if (_buffer.Length > 0) _files.Buffers.Return(_buffer);', 'if (_buffer.Length > 0) { }', F_POOL)
m('W04', 'the writer does not give back the smaller buffer when it grows', W, '        Array.Copy(_buffer, bigger, _filled);\n        _files.Buffers.Return(_buffer);', '        Array.Copy(_buffer, bigger, _filled);', F_POOL)
m('W05', 'a memory bucket does not give its array back when it is disposed', W, 'if (d is not null) buffers.Return(d);', 'if (d is not null) { }', F_POOL)
m('W06', 'the files of a sort make their own pool whatever pool they are given', W, 'internal PositionBuffers Buffers { get; } = buffers ?? new();', 'internal PositionBuffers Buffers { get; } = new();', F_POOL)
m('W07', 'a memory bucket is given the pool of another sort', W, 'var source = new MemoryPositions(_buffer, _filled, _files.Buffers);', 'var source = new MemoryPositions(_buffer, _filled, new PositionBuffers());', F_POOL)

S2 = 'Sort/BucketSorter.cs'
m('W08', 'the chunk of a scan is not given back to the pool', S2, 'if (chunk is not null) _files.Buffers.Return(chunk);', 'if (chunk is not null) { }', F_POOL)
m('W09', 'the chunk of a scan is made, not rented', S2, 'chunk = _files.Buffers.Rent(1 << 14);', 'chunk = new uint[1 << 14];', F_POOL)
m('W10', 'the pool of a sort is not emptied when the sort ends', S2, '            files.Buffers.Clear(); // the arrays of the write buffers are the garbage of a sort that has ended\n', '', F_POOL)
m('W11', 'the buckets that nobody sorted are not disposed after a failure', S2, '            foreach (BuildTask left in _pool.Drain()) left.Bucket.Dispose(); // the buckets that nobody sorted: their write buffers go back to the pool of the sort and their files are removed\n', '', F_POOL)
m('W12', 'the pool of the options is not handed to the files', S2, 'var files = new PositionFiles(dir, options.FilePrefix, ledger, options.Counters, options.Buffers);', 'var files = new PositionFiles(dir, options.FilePrefix, ledger, options.Counters);', F_POOL)

Q = 'SeededRandom.cs'
m('W13', 'the work that a failure leaves is not removed from the stack by Drain', Q, '            var left = new List<T>(_stack);\n            _stack.Clear();\n            return left;', '            return new List<T>(_stack);', F_POOL)
m('W14', 'Drain returns nothing', Q, '            var left = new List<T>(_stack);\n            _stack.Clear();\n            return left;', '            return [];', F_POOL)

bad = []
for x in M:
    src = open(ROOT + '/' + x['file']).read()
    if src.count(x['old']) != 1:
        bad.append((x['id'], src.count(x['old'])))
json.dump(M, open(OUT, 'w'), indent=1)
ids = [x['id'] for x in M]
assert len(ids) == len(set(ids)), 'duplicate ids'
print(f'{len(M)} mutants' + (f'; PATTERN PROBLEMS: {bad}' if bad else '; every pattern occurs exactly once'))
