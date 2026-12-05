#!/usr/bin/env python3
"""The hand-made mutants of work package S2.14 (prefix s214_): single-site changes of the code that sizes and reuses the buffers of the chunk distribution of the builder (PH4) and of the Structure level and bounds their garbage: the handle cache of `DistScratch` (the cap, the
   path cache, the borrowing under the reference count, the race of two tasks that open the same chunk, the ring that closes the oldest handle, the close of a deleted chunk, the close at the end of a distribution), `GarbageBound` (the limit, the baseline, the natural
   collection, the forced one), the call sites of `CloseWriters` in PH4 and in the Structure level, and the sizes of the buffers (the write buffers of a chunk, the read buffers, the arrays of one task of PH4, the slots of the Structure pass), where a mutant changes the memory
   and not the output. Writes the list that run_s25b_mutants.py runs and checks that every `old` text occurs exactly once in its file.
   usage: make_s214_mutants.py <repo root> <out.json>"""
import json, sys

ROOT = sys.argv[1]
OUT = sys.argv[2]
S = 'src/SuffixTree/Algorithms/SuffixTree.Esa/External/'
T = 'FullyQualifiedName~SuffixTree.Esa.Tests.'
# stage 1: the classes of the package and the classes that own the mutated code
F_GARBAGE = '(' + T + 'External.GarbageBoundTests|' + T + 'External.DistScratchTests|' + T + 'External.DistTests)'
F_PH4 = '(' + T + 'External.GarbageBoundTests|' + T + 'External.ExternalLcpTests|' + T + 'External.LcpRuleTests|' + T + 'External.LcpChildBuilderTests)'
F_STRUCT = '(' + T + 'External.GarbageBoundTests|' + T + 'External.StructureLinearPassTests|' + T + 'External.SesaVerifierTests)'
# stage 2: the default-set classes that run the distribution, the builder stage and the Structure level (the whole of External is 25 minutes on a loaded machine and was inconclusive at the limit of 20 for the equivalent mutants of the first passes)
STAGE2 = ('(' + T + 'External.DistTests|' + T + 'External.DistScratchTests|' + T + 'External.ExternalLcpTests|' + T + 'External.LcpRuleTests|' + T + 'External.LcpChildBuilderTests|' + T + 'External.CountersTests|' + T + 'External.StructureLinearPassTests|'
          + T + 'External.StructureDamageCorpusTests|' + T + 'External.StructureEverySectionTests|' + T + 'External.SesaVerifierTests|' + T + 'External.SesaBuilderTests|' + T + 'External.FullDisk1b9dTests|' + T + 'External.SaBuilderTests)')
# stage 3 is the build of a whole container: the classes of stage 2 again would add nothing, and the Large class of the scratch (an explicit test of 26 GB of disk) fails for the want of the disk, not for a mutant: a fast class that runs the builder end to end
STAGE3 = '(' + T + 'External.SesaBuilderTests)'
M = []


def m(id_, desc, file, old, new, filt):
    M.append({'id': 's214_' + id_, 'desc': desc, 'file': S + file, 'old': old, 'new': new, 'filter': filt, 'stage2': STAGE2, 'stage3': STAGE3})


D = 'DistScratch.cs'
m('D01', 'the cache holds 32 write handles', D, 'internal const int MaxOpenWriters = 64;', 'internal const int MaxOpenWriters = 32;', F_GARBAGE)
m('D02', 'the cache holds 128 write handles', D, 'internal const int MaxOpenWriters = 64;', 'internal const int MaxOpenWriters = 128;', F_GARBAGE)
m('D03', 'the cache holds 63 write handles (the chunks of the gate are 63; 64 is the last number that fits)', D, 'internal const int MaxOpenWriters = 64;', 'internal const int MaxOpenWriters = 63;', F_GARBAGE)
m('D04', 'the cache holds 65 write handles', D, 'internal const int MaxOpenWriters = 64;', 'internal const int MaxOpenWriters = 65;', F_GARBAGE)
m('D05', 'the ring of the open chunks has the size of the cap even for fewer chunks', D, '_open = new long[Math.Min(MaxOpenWriters, chunks)];', '_open = new long[MaxOpenWriters];', F_GARBAGE)
m('D06', 'the path of a chunk is made at every call', D, 'return _paths[chunk] ??= Path.Combine(_dir, $"{_tag}-{chunk:D8}.bin");', 'return Path.Combine(_dir, $"{_tag}-{chunk:D8}.bin");', F_GARBAGE)
m('D07', 'the path of the first chunk past the range is looked up in the cache', D, 'if ((ulong)chunk >= (ulong)_paths.Length) return Path.Combine(', 'if ((ulong)chunk > (ulong)_paths.Length) return Path.Combine(', F_GARBAGE)
m('D08', 'a handle from the cache is handed out without a reference added', D, 'if (_writers[chunk] is { } cached) return Borrow(cached);', 'if (_writers[chunk] is { } cached) return cached;', F_GARBAGE)
m('D09', 'a miss is not counted by the bound on the garbage', D, '        _bound.Poll();\n', '', F_GARBAGE)
m('D37', 'a hit is counted by the bound on the garbage as well', D, '            if (_writers[chunk] is { } cached) return Borrow(cached);', '            if (_writers[chunk] is { } cached) { _bound.Poll(); return Borrow(cached); }', F_GARBAGE)
m('D10', 'the file of a chunk is created empty at every open', D, 'File.OpenHandle(PathOf(chunk), FileMode.OpenOrCreate,', 'File.OpenHandle(PathOf(chunk), FileMode.Create,', F_GARBAGE)
m('D11', 'the file of a chunk is opened for reading too', D, 'FileMode.OpenOrCreate, FileAccess.Write, FileShare.ReadWrite, FileOptions.None);', 'FileMode.OpenOrCreate, FileAccess.ReadWrite, FileShare.ReadWrite, FileOptions.None);', F_GARBAGE)
m('D12', 'the file of a chunk is opened without sharing the write access', D, 'FileMode.OpenOrCreate, FileAccess.Write, FileShare.ReadWrite, FileOptions.None);', 'FileMode.OpenOrCreate, FileAccess.Write, FileShare.Read, FileOptions.None);', F_GARBAGE)
m('D13', 'the handle that lost the race of two tasks is not closed', D, 'closing = fresh;', 'closing = null;', F_GARBAGE)
m('D14', 'the task that lost the race writes through its own handle, which is closed behind it', D, 'result = Borrow(raced);', 'result = Borrow(fresh);', F_GARBAGE)
m('D15', 'the cache takes a handle more than its ring holds', D, 'if (_openCount < _open.Length)', 'if (_openCount <= _open.Length)', F_GARBAGE)
m('D16', 'the ring does not count the handle that it was given', D, '_open[_openCount++] = chunk;', '_open[_openCount] = chunk;', F_GARBAGE)
m('D17', 'the handle of the evicted chunk is not closed', D, 'closing = _writers[victim];', 'closing = null;', F_GARBAGE)
m('D18', 'the evicted chunk keeps its (closed) handle in the table', D, '                    _writers[victim] = null;\n', '', F_GARBAGE)
m('D19', 'the new chunk does not take the place of the evicted one in the ring', D, '                    _open[_hand] = chunk;\n', '', F_GARBAGE)
m('D20', 'the ring always closes the handle in the same place', D, '_hand = (_hand + 1) % _open.Length;', '_hand += 0;', F_GARBAGE)
m('D21', 'the ring runs one place past its end', D, '_hand = (_hand + 1) % _open.Length;', '_hand = (_hand + 1) % (_open.Length + 1);', F_GARBAGE)
m('D22', 'the handle that is evicted is never closed (the close is dropped)', D, '        closing?.Dispose(); // the close waits for the tasks that still hold a reference', '', F_GARBAGE)
m('D23', 'a chunk without a handle is closed as if it had one', D, '            if (closing is null) return;\n', '', F_GARBAGE)
m('D24', 'the closed chunk keeps its handle in the table', D, '            _writers[chunk] = null;\n            for (int i = 0; i < _openCount; i++)', '            for (int i = 0; i < _openCount; i++)', F_GARBAGE)
m('D25', 'the closed chunk stays in the ring', D, '_open[i] = _open[--_openCount];', '--_openCount;', F_GARBAGE)
m('D26', 'CloseWriters leaves the count of the ring as it was', D, '            _openCount = 0;\n        }\n        foreach (SafeFileHandle h in closing) h.Dispose();', '        }\n        foreach (SafeFileHandle h in closing) h.Dispose();', F_GARBAGE)
m('D27', 'CloseWriters leaves the closed handles in the table', D, '                _writers[_open[i]] = null;\n', '', F_GARBAGE)
m('D28', 'the delete of a chunk does not close its handle', D, '        CloseWriter(chunk);\n        File.Delete(PathOf(chunk));', '        File.Delete(PathOf(chunk));', F_GARBAGE)
m('D29', 'the disposal of the scratch does not close the handles', D, '        CloseWriters();\n        for (long c = 0; c < _entries.Length; c++) Delete(c);', '        for (long c = 0; c < _entries.Length; c++) Delete(c);', F_GARBAGE)
m('D30', 'the reference of a write is not given back', D, '            handle.DangerousRelease();\n', '', F_GARBAGE)
m('D31', 'the bytes of a flush are not counted as written', D, '            _counters?.AddWrite(bytes);\n', '', F_GARBAGE)
m('D32', 'a flush is written at the start of the file', D, 'RandomAccess.Write(handle, MemoryMarshal.AsBytes(items), at * sizeof(T));', 'RandomAccess.Write(handle, MemoryMarshal.AsBytes(items), 0);', F_GARBAGE)
m('D33', 'the table of the handles is read without the lock', D, '        lock (_gate)\n        {\n            if (_writers[chunk] is { } cached)', '        {\n            if (_writers[chunk] is { } cached)', F_GARBAGE)
m('D34', 'the insertion of a handle is made without the lock', D, '        lock (_gate)\n        {\n            if (_writers[chunk] is { } raced)', '        {\n            if (_writers[chunk] is { } raced)', F_GARBAGE)
m('D35', 'a chunk buffer of the writer is twice as long', D, '_capacity = Math.Max(1, bufferBytes / sizeof(T));', '_capacity = Math.Max(1, 2 * bufferBytes / sizeof(T));', F_PH4)
m('D36', 'the writer makes the buffer of one chunk more than it has', D, '_buffers = arena.Allocate<T>(checked((int)(chunkCount * _capacity)), zero: false, "dist.tuples");', '_buffers = arena.Allocate<T>(checked((int)((chunkCount + 1) * _capacity)), zero: false, "dist.tuples");', F_PH4)

G = 'GarbageBound.cs'
m('G01', 'the bound collects after 16 MB', G, 'internal const long CollectEveryBytes = 8L << 20;', 'internal const long CollectEveryBytes = 16L << 20;', F_GARBAGE)
m('G02', 'the bound collects after 1 MB', G, 'internal const long CollectEveryBytes = 8L << 20;', 'internal const long CollectEveryBytes = 1L << 20;', F_GARBAGE)
m('G03', 'the bound does not collect at exactly the limit', G, 'if (allocated - _baseline < CollectEveryBytes) return;', 'if (allocated - _baseline <= CollectEveryBytes) return;', F_GARBAGE)
m('G04', 'the bound collects one byte before the limit', G, 'if (allocated - _baseline < CollectEveryBytes) return;', 'if (allocated - _baseline < CollectEveryBytes - 1) return;', F_GARBAGE)
m('G05', 'a baseline of zero bytes is taken for no baseline', G, 'if (_baseline < 0 || collections != _seen)', 'if (_baseline <= 0 || collections != _seen)', F_GARBAGE)
m('G06', 'a collection of the runtime does not move the baseline', G, 'if (_baseline < 0 || collections != _seen)', 'if (_baseline < 0)', F_GARBAGE)
m('G07', 'the baseline moves when no collection happened', G, 'if (_baseline < 0 || collections != _seen)', 'if (_baseline < 0 || collections == _seen)', F_GARBAGE)
m('G08', 'the forced collections are not counted', G, '            Forced++;\n', '', F_GARBAGE)
m('G09', 'the baseline does not move after the collection that the bound made', G, '            _baseline = _allocated();\n', '', F_GARBAGE)
m('G10', 'the count of collections is not read again after the collection that the bound made', G, '            _seen = _collections();\n        }\n    }', '        }\n    }', F_GARBAGE)
m('G11', 'the bound never collects', G, '            _collect(); // under the lock: the tasks that wait for it are stopped by the collection as well', '            // under the lock: the tasks that wait for it are stopped by the collection as well', F_GARBAGE)
m('G12', 'the bound is read without the lock', G, '        lock (_gate)\n        {\n            long allocated = _allocated();', '        {\n            long allocated = _allocated();', F_GARBAGE)
m('G13', 'the bound counts the allocation precisely', G, '() => GC.GetTotalAllocatedBytes(false)', '() => GC.GetTotalAllocatedBytes(true)', F_GARBAGE)
m('G14', 'the bound collects the whole heap', G, 'internal static void CollectGeneration0() => GC.Collect(0, GCCollectionMode.Forced, blocking: true);', 'internal static void CollectGeneration0() => GC.Collect(2, GCCollectionMode.Forced, blocking: true);', F_GARBAGE)
m('G15', 'the bound lets the runtime decide whether to collect', G, 'internal static void CollectGeneration0() => GC.Collect(0, GCCollectionMode.Forced, blocking: true);', 'internal static void CollectGeneration0() => GC.Collect(0, GCCollectionMode.Optimized, blocking: true);', F_GARBAGE)

L = 'Lcp/LcpBuild.cs'
m('L01', 'PH4 does not close the write handles of the Phi chunks when B1 ends', L, '        spool.CloseWriters(); // the last append to the files of the Phi chunks: B2 only reads them\n', '', F_PH4)
m('L02', 'PH4 does not close the write handles of the rank chunks when B2 ends', L, '        rankSpool.CloseWriters(); // the last append to the files of the rank chunks: B3 only reads them\n', '', F_PH4)
m('L03', 'the read buffer of PH4 holds twice the entries', L, 'private int ReadEntries(int tupleBytes) => Math.Max(1, _o.ReadBufferBytes / tupleBytes);', 'private int ReadEntries(int tupleBytes) => Math.Max(1, 2 * _o.ReadBufferBytes / tupleBytes);', F_PH4)
m('L04', 'the second distribution of a task of PH4 has twice the write buffers', L, 'var writer = new DistWriter<RankTuple>(rankSpool, arena, 0, _g.RankChunks, _o.TupleBufferBytes);', 'var writer = new DistWriter<RankTuple>(rankSpool, arena, 0, _g.RankChunks, 2 * _o.TupleBufferBytes);', F_PH4)
m('L05', 'the rank array of a task of PH4 holds twice the entries', L, 'Buf<uint> rank = arena.Allocate<uint>(maxChunk, zero: false, "b2.rank");', 'Buf<uint> rank = arena.Allocate<uint>(maxChunk * 2, zero: false, "b2.rank");', F_PH4)
m('L06', 'the bytes of a task of PH4 count the write buffers of the text chunks, not of the rank chunks', L, '* sizeof(RankTuple) * g.RankChunks;', '* sizeof(RankTuple) * g.TextChunks;', F_PH4)
m('L07', 'the bytes of a task of PH4 count one array of the chunk, not two', L, 'return (8 * chunk) + seen', 'return (4 * chunk) + seen', F_PH4)
m('L08', 'the number of tasks that the budget allows ignores the bytes that are live', L, 'long fit = (_budget.CapBytes - _budget.LiveBytes) / Math.Max(1, perTaskBytes);', 'long fit = _budget.CapBytes / Math.Max(1, perTaskBytes);', F_PH4)

C = 'LcpChildBuilder.cs'
m('C01', 'the write buffer of a chunk of PH4 is 64 KB', C, 'LcpTupleBytes = t.LcpTupleBytes ?? 32 * 1024,', 'LcpTupleBytes = t.LcpTupleBytes ?? 64 * 1024,', F_PH4)
m('C02', 'PH4 runs twice the tasks that the arena cap allows', C, 'int workers = t.LcpWorkers ?? (int)Math.Clamp(options.ArenaCapBytes / Math.Max(1, perTask), 1, options.Threads);', 'int workers = t.LcpWorkers ?? (int)Math.Clamp(2 * options.ArenaCapBytes / Math.Max(1, perTask), 1, options.Threads);', F_PH4)
m('C03', 'the read buffer of PH4 is 4 MiB', C, 'LcpReadBytes = t.LcpReadBytes ?? 1 << 20,', 'LcpReadBytes = t.LcpReadBytes ?? 1 << 22,', F_PH4)

Z = 'Sesa/StructureLcpStage.cs'
m('S01', 'the Structure level does not close the write handles of the Phi chunks after the first distribution', Z, '        phiSpool.CloseWriters(); // the last append to the files of the Phi chunks: the next step only reads them\n', '', F_STRUCT)
m('S02', 'the Structure level does not close the write handles of the rank chunks after the second distribution', Z, '        rankSpool.CloseWriters(); // the last append to the files of the rank chunks: the comparison only reads them\n', '', F_STRUCT)
m('S03', 'the write buffer of a chunk is the larger of the tuning and the chunk', Z, 'int bufferBytes = checked((int)Math.Min(SesaVerifierTuning.TupleBufferBytes, (chunk + 1) * tupleBytes));', 'int bufferBytes = checked((int)Math.Max(SesaVerifierTuning.TupleBufferBytes, (chunk + 1) * tupleBytes));', F_STRUCT)
m('S04', 'the read buffer of the Structure level is the larger of 1 MiB and a chunk', Z, 'Math.Min(ReadBufferBytes / tupleBytes, chunk)', 'Math.Max(ReadBufferBytes / tupleBytes, chunk)', F_STRUCT)
m('S05', 'the read buffer of the Structure level is 4 MiB', Z, 'internal const int ReadBufferBytes = 1 << 20;', 'internal const int ReadBufferBytes = 1 << 22;', F_STRUCT)
m('S06', 'the chunk of the Structure level is not cut to the length of the text', Z, 'long chunk = Math.Max(1, Math.Min(n, SesaVerifierTuning.ChunkSymbols));', 'long chunk = Math.Max(1, SesaVerifierTuning.ChunkSymbols);', F_STRUCT)
m('S07', 'the slots of the Structure level are made for the chunk, not for the text when it is shorter', Z, 'var slots = new TTuple[checked((int)Math.Min(chunk, n + 1))];', 'var slots = new TTuple[checked((int)chunk)];', F_STRUCT)
m('S08', 'the buffers of the distribution are counted for a chunk fewer than there are', Z, '((textChunks + rankChunks) * bufferBytes)', '((textChunks + rankChunks - 1) * bufferBytes)', F_STRUCT)

json.dump(M, open(OUT, 'w'), indent=1)
bad = []
for x in M:
    src = open(ROOT + '/' + x['file']).read()
    if src.count(x['old']) != 1:
        bad.append((x['id'], src.count(x['old'])))
ids = [x['id'] for x in M]
assert len(ids) == len(set(ids)), 'duplicate ids'
print(f'{len(M)} mutants' + (f'; PATTERN PROBLEMS: {bad}' if bad else '; every pattern occurs exactly once'))
