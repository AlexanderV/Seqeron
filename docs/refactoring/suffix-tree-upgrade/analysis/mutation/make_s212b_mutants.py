#!/usr/bin/env python3
"""The hand-made mutants of work package S2.12b (prefix s212b_): single-site changes of what the package adds or changes: the cap of the workers per phase (`SaBuildRules.WorkersWithin` and its two uses, the formula, an off-by-one at the budget, the footprint of a worker, one phase left uncapped),
   `ThreadsUsed` (what is counted, what is skipped, the mapping), the refusal `Threads < 1` and the range that is gone, the new place of the scratch (every place that still used `tmp + ".d"`), the lock of the scratch directory, the cleanup of the scratch on failure, cancel and success, the state of `Resume` in the
   scratch directory, the free-space pre-flight per volume (`CheckFreeSpace`), the lock protocol of `SesaBuildLock` (the tests of the mutual-exclusion stress that replaced the two seams), the mapping of the options of the public builder (`ToInternal`) and of its result, and the throttle of the progress sink.
   The method of S2.12 (make_s212_mutants.py, run_s212_mutants.sh, three worktrees; a build error is not a kill; a survivor of stage 1 goes to stage 2). Every `old` text must occur exactly once in its file.
   usage: make_s212b_mutants.py <repo root> <out.json>"""
import json, sys

ROOT = sys.argv[1]
OUT = sys.argv[2]
S = 'src/SuffixTree/Algorithms/SuffixTree.Esa/'
T = 'FullyQualifiedName~SuffixTree.Esa.Tests.'
TH = T + 'Builder.BuildThreadsTests'
SC = T + 'Builder.BuildScratchDirectoryTests'
LP = T + 'Builder.BuildLockProtocolTests'
F_THREADS = '(' + TH + ')'
F_SCRATCH = '(' + SC + ')'
F_LOCK = '(' + LP + '|' + T + 'Builder.BuildLockTests.TheLockClass|' + T + 'Builder.BuildLockTests.TheHolder|' + T + 'Builder.BuildLockTests.AStaleLockFile)'
F_FACADE = '(' + T + 'Builder.BuildOptionsValidationTests|' + T + 'Builder.BuildResultTests|' + T + 'Builder.BuildProgressTests|' + 'FullyQualifiedName~EveryOptionOfTheFacade_ReachesTheInternalOptions|' + TH + '.ThreadsBelowOne|' + TH + '.ANumberOfThreadsAboveTheOldLimit)'
# stage 2: the families of the builder that run with a scratch directory and the classes that own the lock, the resume and the pre-flight
STAGE2 = '(' + T + 'Builder.|' + T + 'External.SesaResume1b9eTests|' + T + 'External.SesaResume1b9e1Tests|' + T + 'External.SesaFailureTests|' + T + 'Ingest.)&FullyQualifiedName!~Builder.BuildLockChildTests&FullyQualifiedName!~Builder.BuildLockStressChildTests&FullyQualifiedName!~BuildCancellationLatencyTests&FullyQualifiedName!~BuildThreadsTests.NoInternalExceptionEscapes'
STAGE3 = '(' + T + 'External.SaBuilderTests|' + T + 'External.SesaBuilderTests|' + T + 'External.SesaAuditTests|' + T + 'External.BucketSorterTests|' + T + 'External.ExternalDcsTests)'
M = []


def m(id_, desc, file, old, new, filt):
    M.append({'id': 's212b_' + id_, 'desc': desc, 'file': S + file, 'old': old, 'new': new, 'filter': filt, 'stage2': STAGE2, 'stage3': STAGE3})


SA = 'External/Sa/SaBuilder.cs'
B = 'External/Sesa/SesaBuilder.cs'
FA = 'EsaIndexBuilder.cs'
LK = 'External/Sesa/SesaBuildLock.cs'

# ---------------------------------------------------------------- the cap of the workers
W = '=> (int)Math.Clamp(capBytes / Math.Max(1, bytesPerWorker), 1, Math.Max(1, threads));'
m('T01', 'the workers: the cap is divided by twice the footprint', SA, W, '=> (int)Math.Clamp(capBytes / Math.Max(1, bytesPerWorker * 2), 1, Math.Max(1, threads));', F_THREADS)
m('T02', 'the workers: an off-by-one at the budget (one byte less than the cap)', SA, W, '=> (int)Math.Clamp((capBytes - 1) / Math.Max(1, bytesPerWorker), 1, Math.Max(1, threads));', F_THREADS)
m('T03', 'the workers: one more than the budget holds', SA, W, '=> (int)Math.Clamp((capBytes + bytesPerWorker) / Math.Max(1, bytesPerWorker), 1, Math.Max(1, threads));', F_THREADS)
m('T04', 'the workers: the floor is 0, not 1', SA, W, '=> (int)Math.Clamp(capBytes / Math.Max(1, bytesPerWorker), 0, Math.Max(1, threads));', F_THREADS)
m('T05', 'the workers: the upper bound is one more than the threads asked for', SA, W, '=> (int)Math.Clamp(capBytes / Math.Max(1, bytesPerWorker), 1, Math.Max(1, threads) + 1);', F_THREADS)
m('T06', 'the workers: the cap is not looked at (the threads asked for)', SA, W, '=> Math.Max(1, threads);', F_THREADS)
m('T07', 'the footprint of a worker is 16 bytes per record, not 24', SA, 'internal const int BucketBytesPerRecord = 24;', 'internal const int BucketBytesPerRecord = 16;', F_THREADS)
m('T08', 'PH1: the smaller of the two bucket capacities decides', SA, 'BucketBytesPerRecord * Math.Max(dcsBucket, dcsSort), options.Threads)', 'BucketBytesPerRecord * Math.Min(dcsBucket, dcsSort), options.Threads)', F_THREADS)
m('T09', 'PH1: only the capacity of the sample buckets decides', SA, 'BucketBytesPerRecord * Math.Max(dcsBucket, dcsSort), options.Threads)', 'BucketBytesPerRecord * dcsBucket, options.Threads)', F_THREADS)
m('T10', 'PH2 / PH3: the capacity of the sample buckets of PH1 decides', SA, 'SortWorkers = WorkersWithin(options.ArenaCapBytes, BucketBytesPerRecord * bucket, options.Threads),', 'SortWorkers = WorkersWithin(options.ArenaCapBytes, BucketBytesPerRecord * dcsBucket, options.Threads),', F_THREADS)
m('T11', 'PH2 / PH3 are not capped: the sort gets the threads asked for', SA, '                    Threads = p.SortWorkers,', '                    Threads = options.Threads,', F_THREADS)
m('T12', 'PH1 is not capped: the sample ranks get the threads asked for', SA, '                Threads = p.DcsWorkers,', '                Threads = options.Threads,', F_THREADS)
m('T13', 'PH1 gets the workers of PH2 / PH3', SA, '                Threads = p.DcsWorkers,', '                Threads = p.SortWorkers,', F_THREADS)

# ---------------------------------------------------------------- ThreadsUsed
TU = 'ThreadsUsed = Math.Max(1, Math.Max(Math.Max(sa.Ph1Workers, sa.Ph23Workers), lcp.Lcp.Workers)),'
m('U01', 'ThreadsUsed does not count PH1', B, TU, 'ThreadsUsed = Math.Max(1, Math.Max(sa.Ph23Workers, lcp.Lcp.Workers)),', F_THREADS)
m('U02', 'ThreadsUsed does not count PH2 / PH3', B, TU, 'ThreadsUsed = Math.Max(1, Math.Max(sa.Ph1Workers, lcp.Lcp.Workers)),', F_THREADS)
m('U03', 'ThreadsUsed does not count PH4', B, TU, 'ThreadsUsed = Math.Max(1, Math.Max(sa.Ph1Workers, sa.Ph23Workers)),', F_THREADS)
m('U04', 'ThreadsUsed is the smallest of the phases, not the largest', B, TU, 'ThreadsUsed = Math.Max(1, Math.Min(Math.Min(sa.Ph1Workers, sa.Ph23Workers), lcp.Lcp.Workers)),', F_THREADS)
m('U05', 'ThreadsUsed has no floor of 1', B, TU, 'ThreadsUsed = Math.Max(Math.Max(sa.Ph1Workers, sa.Ph23Workers), lcp.Lcp.Workers),', F_THREADS)
m('U06', 'PH1 is counted when its rank file was reused', SA, 'Ph1Workers = reused ? 0 : dcs.Levels.Select(l => l.Workers).DefaultIfEmpty(0).Max(),', 'Ph1Workers = dcs.Levels.Select(l => l.Workers).DefaultIfEmpty(0).Max(),', F_THREADS)
m('U09', 'PH1 reports the workers of PH2 / PH3', SA, 'Ph1Workers = reused ? 0 : dcs.Levels.Select(l => l.Workers).DefaultIfEmpty(0).Max(),', 'Ph1Workers = reused ? 0 : sort.Workers,', F_THREADS)
m('U10', 'the naming of PH1 does not report the workers that it started', 'External/Dcs/SampleNamer.cs', '        _stats.Workers = threads;\n', '', F_THREADS)
m('U11', 'the sort does not report the workers that it started', 'External/Sort/BucketSorter.cs', '        _stats.Workers = threads;\n', '', F_THREADS)
m('U07', 'ThreadsUsed is the threads asked for, not the workers', B, TU, 'ThreadsUsed = options.Threads,', F_THREADS)
m('U08', 'the public result does not carry ThreadsUsed', FA, '            r.ScratchPeakBytes,\n            r.ThreadsUsed);', '            r.ScratchPeakBytes,\n            0);', F_THREADS)

# ---------------------------------------------------------------- the refusal
V = 'if (options.Threads < 1) throw new ArgumentOutOfRangeException(nameof(options), options.Threads,'
m('V01', 'Threads: 0 is accepted by the facade', FA, V, 'if (options.Threads < 0) throw new ArgumentOutOfRangeException(nameof(options), options.Threads,', F_FACADE)
m('V02', 'Threads: 1 is refused', FA, V, 'if (options.Threads < 2) throw new ArgumentOutOfRangeException(nameof(options), options.Threads,', F_FACADE)
m('V03', 'Threads: the old range of 256 is back', FA, V, 'if (options.Threads < 1 || options.Threads > 256) throw new ArgumentOutOfRangeException(nameof(options), options.Threads,', F_FACADE)

# ---------------------------------------------------------------- the place of the scratch
SCR = 'string scratch = workRoot is null ? tmp + ".d" : Path.Combine(workRoot, Path.GetFileName(target) + ".tmp.d");'
m('S01', 'the scratch is beside the target whatever the scratch directory', B, SCR, 'string scratch = tmp + ".d";', F_SCRATCH)
m('S02', 'the scratch of the target is the scratch directory itself', B, SCR, 'string scratch = workRoot ?? (tmp + ".d");', F_SCRATCH)
m('S03', 'the scratch directory of the target has another name', B, SCR, 'string scratch = workRoot is null ? tmp + ".d" : Path.Combine(workRoot, Path.GetFileName(target) + ".d");', F_SCRATCH)
m('S04', 'the state of Resume is looked for beside the target', B, 'SesaResumeRun.Load(options, tmp, scratch, info, plan, childCodec, counters, docMapCrc)', 'SesaResumeRun.Load(options, tmp, tmp + ".d", info, plan, childCodec, counters, docMapCrc)', F_SCRATCH)
m('S05', 'the stale files are removed beside the target', B, 'else DeleteStale(tmp, scratch);', 'else DeleteStale(tmp, tmp + ".d");', F_SCRATCH)
m('S06', 'PH1 to PH3 work beside the target', B, '                ScratchDir = scratch,\n                Threads = options.Threads,\n                Period = options.Period,', '                ScratchDir = tmp + ".d",\n                Threads = options.Threads,\n                Period = options.Period,', F_SCRATCH)
m('S07', 'PH4 and PH5 work beside the target', B, '                ScratchDir = scratch,\n                Threads = options.Threads,\n                Codec = childCodec,', '                ScratchDir = tmp + ".d",\n                Threads = options.Threads,\n                Codec = childCodec,', F_SCRATCH)
m('S08', 'PH6 works beside the target', B, 'RunPh6(options, counters, scratch, tmp, plan, info, text, container, Hook, run, Begin, End);', 'RunPh6(options, counters, tmp + ".d", tmp, plan, info, text, container, Hook, run, Begin, End);', F_SCRATCH)
m('S09', 'the ingest is beside the target whatever the scratch directory', B, 'string ingestDirectory = Path.Combine(workRoot ?? directory, Path.GetFileName(target) + ".tmp.in");', 'string ingestDirectory = Path.Combine(directory, Path.GetFileName(target) + ".tmp.in");', F_SCRATCH)

# ---------------------------------------------------------------- the lock of the scratch directory and the cleanup
m('L01', 'the lock of the scratch directory is not taken', B, 'using SesaBuildLock? ingestGate = workRoot is not null ? SesaBuildLock.Acquire(', 'using SesaBuildLock? ingestGate = false ? SesaBuildLock.Acquire(', F_SCRATCH)
m('L02', 'the lock of the scratch directory has another name (a second target of one file name is not refused)', B, 'SesaBuildLock.Acquire(ingestDirectory + ".lock", target,', 'SesaBuildLock.Acquire(ingestDirectory + "." + Guid.NewGuid().ToString("N") + ".lock", target,', F_SCRATCH)
m('L03', 'the lock of the scratch directory is taken before the directory exists (it is not made)', B, '        if (workRoot is not null) Directory.CreateDirectory(workRoot); // a work directory that does not exist is made', '        // a work directory that does not exist is made', F_SCRATCH)
m('C01', 'a failed build does not remove the scratch of the target', B, '            if (!keep) DeleteDirectoryQuietly(scratch);', '            // if (!keep) DeleteDirectoryQuietly(scratch);', F_SCRATCH)
m('C02', 'a successful build does not remove the scratch of the target', B, '            published = true;\n            DeleteDirectoryQuietly(scratch);', '            published = true;', F_SCRATCH)
m('C03', 'a failed build removes the whole scratch directory', B, '            if (!keep) DeleteDirectoryQuietly(scratch);', '            if (!keep) DeleteDirectoryQuietly(workRoot ?? scratch);', F_SCRATCH)
m('C04', 'a failed build without Resume keeps the scratch of the target (a resumable one is assumed)', B, 'bool keep = !published && run is { Keeps: true };', 'bool keep = !published;', F_SCRATCH)

# ---------------------------------------------------------------- the free space per volume
CF = 'internal static void CheckFreeSpace('
m('F01', 'pre-flight: two directories are two volumes when they report the same room', B, 'if (sameDirectory || (freeContainer >= 0 && freeContainer == freeScratch))', 'if (sameDirectory || (freeContainer >= 0 && freeContainer != freeScratch))', F_SCRATCH)
m('F02', 'pre-flight: one volume checks the larger need, not the sum', B, 'long need = containerBytes + scratchBytes;', 'long need = Math.Max(containerBytes, scratchBytes);', F_SCRATCH)
m('F03', 'pre-flight: the container volume refuses at exactly its need', B, 'freeContainer + reclaimableContainerBytes < containerBytes) throw', 'freeContainer + reclaimableContainerBytes <= containerBytes) throw', F_SCRATCH)
m('F04', 'pre-flight: the scratch volume refuses at exactly its need', B, 'freeScratch + reclaimableScratchBytes < scratchBytes) throw', 'freeScratch + reclaimableScratchBytes <= scratchBytes) throw', F_SCRATCH)
m('F05', 'pre-flight: the container volume is not checked', B, 'if (freeContainer >= 0 && containerBytes > 0 && freeContainer + reclaimableContainerBytes < containerBytes) throw', 'if (false) throw', F_SCRATCH)
m('F06', 'pre-flight: the scratch volume is not checked', B, 'if (freeScratch >= 0 && scratchBytes > 0 && freeScratch + reclaimableScratchBytes < scratchBytes) throw', 'if (false) throw', F_SCRATCH)
m('F07', 'pre-flight: the scratch is checked against the room of the container volume', B, 'if (freeScratch >= 0 && scratchBytes > 0 && freeScratch + reclaimableScratchBytes < scratchBytes) throw', 'if (freeContainer >= 0 && scratchBytes > 0 && freeContainer + reclaimableScratchBytes < scratchBytes) throw', F_SCRATCH)
m('F08', 'pre-flight: what a resume frees in the scratch is counted on the container volume', B, 'freeContainer + reclaimableContainerBytes < containerBytes) throw', 'freeContainer + reclaimableContainerBytes + reclaimableScratchBytes < containerBytes) throw', F_SCRATCH)
m('F09', 'the placement of the LCP checks the container volume for the spill', B, 'CheckFreeSpace(source, directory, scratchVolume, growthBytes, spillBound, 0, 0, resumed: false, what:', 'CheckFreeSpace(source, directory, directory, growthBytes, spillBound, 0, 0, resumed: false, what:', F_SCRATCH)
m('F10', 'a build with a scratch directory checks the container volume for the scratch too (the directory of the target both times)', B, 'CheckFreeSpace(source, directory, scratchVolume, plan.ReservedLength, ScratchBytesPerChar * n, 0, 0, resumed: false);', 'CheckFreeSpace(source, directory, directory, plan.ReservedLength, ScratchBytesPerChar * n, 0, 0, resumed: false);', F_SCRATCH)
m('F11', 'a resumed build checks the container too (it exists already)', B, 'CheckFreeSpace(source, directory, scratchVolume, 0, need, run.ReclaimableContainerBytes, run.ReclaimableScratchBytes, resumed: true);', 'CheckFreeSpace(source, directory, scratchVolume, plan.ReservedLength, need, run.ReclaimableContainerBytes, run.ReclaimableScratchBytes, resumed: true);', F_SCRATCH)

# ---------------------------------------------------------------- the lock protocol (the stress that replaced the seams)
m('K01', 'the lock: the name is not asked after the open', LK, 'if (File.Exists(path) || attempt == Attempts) return', 'if (attempt >= 1) return', F_LOCK)
m('K02', 'the lock: the name is removed after the lock is given up', LK, '            File.Delete(Path); // while it is still held: a file that is deleted after the lock is given up could be one that the next holder has just created\n', '            stream.Dispose();\n            File.Delete(Path);\n', F_LOCK)
m('K03', 'the lock: a builder that finds the name gone is refused, not retried', LK, '            stream.Dispose(); // the holder before us removed the name between our open and our lock', '            stream.Dispose(); throw new IOException("another build holds the lock"); // the holder before us removed the name between our open and our lock', F_LOCK)
m('K04', 'the lock: the name is not removed at all', LK, '            File.Delete(Path); // while it is still held', '            // File.Delete(Path); // while it is still held', F_LOCK)
m('K05', 'the lock: the file is opened shared (no exclusion)', LK, 'new FileStream(path, FileMode.OpenOrCreate, FileAccess.ReadWrite, FileShare.None, 1)', 'new FileStream(path, FileMode.OpenOrCreate, FileAccess.ReadWrite, FileShare.ReadWrite, 1)', F_LOCK)

m('R11', 'the result has no RssAnon peak (S2.12 R11, re-made for the new tail of the mapping)', FA, '            r.RssAnonPeakMb,\n            r.ScratchPeakBytes,\n            r.ThreadsUsed);', '            null,\n            r.ScratchPeakBytes,\n            r.ThreadsUsed);', F_FACADE)
m('R12', 'the result has no scratch peak (S2.12 R12, re-made)', FA, '            r.RssAnonPeakMb,\n            r.ScratchPeakBytes,\n            r.ThreadsUsed);', '            r.RssAnonPeakMb,\n            0,\n            r.ThreadsUsed);', F_FACADE)
m('K06', 'the lock: the lock is given up before the file is removed (S2.12 K09 in the new text)', LK, '        try\n        {\n            File.Delete(Path); // while it is still held', '        stream.Dispose();\n        try\n        {\n            File.Delete(Path); // while it is still held', F_LOCK)

# ---------------------------------------------------------------- the mapping of the public builder
MAP = 'internal static SesaBuildOptions ToInternal(EsaBuildOptions options, IProgress<EsaBuildProgress>? progress, long start, CancellationToken cancellation) => new()'
m('M01', 'the mapping: Threads is not handed on', FA, '        Threads = options.Threads,\n        Resume = options.Resume,', '        Resume = options.Resume,', F_FACADE)
m('M02', 'the mapping: Resume is not handed on', FA, '        Resume = options.Resume,\n        Fsync = options.Fsync,', '        Fsync = options.Fsync,', F_FACADE)
m('M03', 'the mapping: Fsync is not handed on', FA, '        Fsync = options.Fsync,\n        WorkDirectory = options.ScratchDirectory,', '        WorkDirectory = options.ScratchDirectory,', F_FACADE)
m('M04', 'the mapping: ScratchDirectory is not handed on', FA, '        WorkDirectory = options.ScratchDirectory,\n        IncludePsi', '        IncludePsi', F_FACADE)
m('M05', 'the mapping: IncludePsi is not handed on', FA, '        IncludePsi = options.IncludePsi,\n        IncludeRmq', '        IncludeRmq', F_FACADE)
m('M06', 'the mapping: IncludeRmq is not handed on', FA, '        IncludeRmq = options.IncludeRmq,\n        ChildCodec', '        ChildCodec', F_FACADE)
m('M07', 'the mapping: the codec Packed is handed on as Tagged', FA, 'ChildCodec = options.ChildCodec is { } codec ? (ChildCodec)(int)codec : null,', 'ChildCodec = options.ChildCodec is { } codec ? (ChildCodec)0 : null,', F_FACADE)
m('M08', 'the mapping: the token is not handed on', FA, '        Cancellation = cancellation,\n        Progress = progress is null', '        Progress = progress is null', F_FACADE)
m('M09', 'the mapping: a null callback still gets a reporter', FA, 'Progress = progress is null ? null : new ProgressSink(progress, start, ReportInterval).Report,', 'Progress = new ProgressSink(progress ?? new Progress<EsaBuildProgress>(), start, ReportInterval).Report,', F_FACADE)

# ---------------------------------------------------------------- the throttle of the progress sink
m('P01', 'the sink: the interval is not looked at inside a phase', FA, 'if (!boundary && now - _last < _intervalTicks) return;', 'if (!boundary && false) return;', '(' + T + 'Builder.BuildProgressTests.TheSink)')
m('P02', 'the sink: a report that goes back is passed', FA, 'if (phase == _phase && fraction < _fraction) return;', 'if (false) return;', '(' + T + 'Builder.BuildProgressTests.TheSink)')
m('P03', 'the sink: the interval is a second, not a quarter of one', FA, 'internal static readonly TimeSpan ReportInterval = TimeSpan.FromMilliseconds(250);', 'internal static readonly TimeSpan ReportInterval = TimeSpan.FromMilliseconds(1000);', '(' + T + 'Builder.BuildProgressTests.TheSink)')
m('P04', 'the sink: a boundary is throttled', FA, 'bool boundary = fraction is <= 0 or >= 1;', 'bool boundary = fraction is < 0 or > 1;', '(' + T + 'Builder.BuildProgressTests.TheSink|' + T + 'Builder.BuildProgressTests.ThePhases)')

# ---------------------------------------------------------------- the replay of the S2.12 mutants whose tests were re-made without the hooks
# (the latency of a cancel without IoCounters.Tick, the lock protocol without the two seams, the facade without EsaBuildSeam): the mutants of make_s212_mutants.py with the filters of the tests that kill them now
import os, subprocess, tempfile
REPLAY = [f'F{i:02d}' for i in range(3, 22)] + [f'R{i:02d}' for i in range(1, 11)] + [f'P{i:02d}' for i in range(1, 5)] + [f'X{i:02d}' for i in range(1, 32)] + ['C04', 'C05', 'C19'] + [f'K{i:02d}' for i in range(1, 9)]
HERE = os.path.dirname(os.path.abspath(__file__))
tmp = tempfile.NamedTemporaryFile(suffix='.json', delete=False).name
subprocess.run([sys.executable, os.path.join(HERE, 'make_s212_mutants.py'), ROOT, tmp], check=True, capture_output=True)
old_list = {x['id']: x for x in json.load(open(tmp))}
os.unlink(tmp)
fix = [
    ('Builder.BuildCancellationTests.AfterARequestAtAnyOperation', 'Builder.BuildCancellationLatencyTests'),
    ('Builder.BuildCancellationTests|' + T + 'Builder.BuildProgressTests', 'Builder.BuildCancellationTests|' + T + 'Builder.BuildCancellationLatencyTests|' + T + 'Builder.BuildProgressTests'),
    ('Builder.FacadeFamiliesTests.TheBuilderOptions', 'EveryOptionOfTheFacade_ReachesTheInternalOptions'),
    ('Builder.BuildLockTests.TheHolder|', 'Builder.BuildLockProtocolTests|' + T + 'Builder.BuildLockTests.TheHolder|'),
]
skipped = []
for rid in REPLAY:
    x = old_list.get('s212_' + rid)
    if x is None:
        skipped.append(rid + ' (not in the old list)')
        continue
    for key in ('filter', 'stage2', 'stage3'):
        for a, b in fix:
            x[key] = x[key].replace(a, b)
    x['stage2'] = x['stage2'].replace('&FullyQualifiedName!~Builder.BuildLockChildTests', '&FullyQualifiedName!~Builder.BuildLockChildTests&FullyQualifiedName!~Builder.BuildLockStressChildTests&FullyQualifiedName!~BuildThreadsTests.NoInternalExceptionEscapes') if 'BuildLockChildTests' in x['stage2'] else x['stage2']
    x['desc'] = '(S2.12, replayed) ' + x['desc']
    M.append(x)

json.dump(M, open(OUT, 'w'), indent=1)
bad = []
for x in M:
    text = open(ROOT + '/' + x['file']).read()
    if text.count(x['old']) != 1:
        bad.append((x['id'], text.count(x['old'])))
print(f'{len(M)} mutants ({len(M) - sum(1 for x in M if x["desc"].startswith("(S2.12, replayed)"))} new, {sum(1 for x in M if x["desc"].startswith("(S2.12, replayed)"))} replayed from S2.12)' + (f'; OLD NOT UNIQUE: {bad}' if bad else '; every old text occurs once') + (f'; skipped: {skipped}' if skipped else ''))
if bad:
    ids = {b[0] for b in bad}
    M[:] = [x for x in M if x['id'] not in ids]
    json.dump(M, open(OUT, 'w'), indent=1)
    print('dropped from the list: ' + ' '.join(sorted(ids)))
