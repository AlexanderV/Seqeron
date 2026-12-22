#!/usr/bin/env python3
"""The orchestrator's own mutants of S2.12c (independent of the agent's list: the volume rule, the system volume, the lock). One worktree per worker (MW), a mutant = one or two exact replacements, or the removal of a token check on a line (file, line number, the text that the line must hold).
Stage 1: the classes of the group that own the code; fail-fast (the run is killed at the first failing test, its name is the verdict). A survivor runs stage 2 (the whole Builder + External + Ingest namespaces).
usage: run_orchestrator_s212c_mutants.py check | list | run <ids-file|all>   (environment: MW worktree, MTAG tag)"""
import os, re, shutil, signal, subprocess, sys, threading, time

W = os.environ.get('MW', './wt')
TAG = os.environ.get('MTAG', 'x')
ESA = 'src/SuffixTree/Algorithms/SuffixTree.Esa/'
T = 'tests/SuffixTree/SuffixTree.Esa.Tests/SuffixTree.Esa.Tests.csproj'


def flt(*classes):
    return '|'.join('FullyQualifiedName~' + c for c in classes)


G = {
    'VOL': flt('BuildVolumeTests', 'FullDisk1b9dTests', 'BuildScratchDirectoryTests'),
    'LOCKP': flt('BuildLockProtocolTests', 'BuildLockTests', 'HeldOutputFileTests'),
}
STAGE2 = flt('SuffixTree.Esa.Tests.Builder', 'SuffixTree.Esa.Tests.Ingest', 'SesaResume', 'SesaAudit', 'SesaBuilder', 'FullDisk1b9d', 'SesaFailure')
SB = 'External/Sesa/SesaBuilder.cs'; SL = 'External/Sesa/SesaBuildLock.cs'; MO = 'External/MappedOutputFile.cs'
M = []
LINEMUT = {}


def rep(id, g, f, old, new):
    M.append((id, g, f, [(old, new)]))


# the volume rule
rep('V01', 'VOL', SB, '(freeContainer >= 0 && freeContainer == freeScratch)', 'false')
rep('V02', 'VOL', SB, 'if (sameDirectory || SameMount(source, containerDirectory, scratchDirectory) ||', 'if (sameDirectory ||')
rep('V03', 'VOL', SB, 'if (sameDirectory || SameMount', 'if (SameMount')
rep('V04', 'VOL', SB, 'return b < 0 ? a : Math.Min(a, b);', 'return b < 0 ? a : Math.Max(a, b);')
rep('V05', 'VOL', SB, 'if (a < 0) return b;\n        return b < 0 ? a : Math.Min(a, b);', 'if (a < 0) return a;\n        return b < 0 ? a : Math.Min(a, b);')
rep('V06', 'VOL', SB, 'return container is not null && string.Equals(container, source.VolumeOf(scratchDirectory), StringComparison.Ordinal);', 'return string.Equals(container, source.VolumeOf(scratchDirectory), StringComparison.Ordinal);')
rep('V07', 'VOL', SB, 'return container is not null && string.Equals(container, source.VolumeOf(scratchDirectory), StringComparison.Ordinal);', 'return container is not null && string.Equals(container, source.VolumeOf(scratchDirectory), StringComparison.OrdinalIgnoreCase);')
rep('V08', 'VOL', SB, 'if (free < 0 || free + reclaim >= need) return;', 'if (free < 0 || free + reclaim > need) return;')
rep('V09', 'VOL', SB, 'long need = containerBytes + scratchBytes;', 'long need = Math.Max(containerBytes, scratchBytes);')
rep('V10', 'VOL', SB, 'long reclaim = reclaimableContainerBytes + reclaimableScratchBytes;', 'long reclaim = reclaimableContainerBytes;')
rep('V11', 'VOL', SB, 'if (freeContainer >= 0 && containerBytes > 0 && freeContainer + reclaimableContainerBytes < containerBytes)', 'if (containerBytes > 0 && freeContainer + reclaimableContainerBytes < containerBytes)')
rep('V12', 'VOL', SB, 'if (freeContainer >= 0 && containerBytes > 0 && freeContainer + reclaimableContainerBytes < containerBytes)', 'if (freeContainer >= 0 && containerBytes > 0 && freeContainer < containerBytes)')
rep('V13', 'VOL', SB, 'freeScratch + reclaimableScratchBytes < scratchBytes)', 'freeScratch < scratchBytes)')
rep('V14', 'VOL', SB, 'long freeScratch = sameDirectory ? freeContainer : source.AvailableFreeBytes(scratchDirectory);', 'long freeScratch = source.AvailableFreeBytes(scratchDirectory);')
rep('V15', 'VOL', SB, 'CheckFreeSpace(source, directory, scratchVolume, 0, need, run.ReclaimableContainerBytes, run.ReclaimableScratchBytes, resumed: true);', 'CheckFreeSpace(source, directory, scratchVolume, 0, need, run.ReclaimableScratchBytes, run.ReclaimableContainerBytes, resumed: true);')
rep('V16', 'VOL', SB, 'CheckFreeSpace(source, directory, scratchVolume, plan.ReservedLength, ScratchBytesPerChar * n, 0, 0, resumed: false);', 'CheckFreeSpace(source, directory, scratchVolume, ScratchBytesPerChar * n, plan.ReservedLength, 0, 0, resumed: false);')
rep('V17', 'VOL', SB, 'CheckFreeSpace(source, directory, scratchVolume, growthBytes, spillBound, 0, 0, resumed: false, what:', 'CheckFreeSpace(source, directory, scratchVolume, spillBound, growthBytes, 0, 0, resumed: false, what:')
rep('V18', 'VOL', SB, 'CheckFreeSpace(source, directory, scratchVolume, 0, need, run.ReclaimableContainerBytes', 'CheckFreeSpace(source, directory, directory, 0, need, run.ReclaimableContainerBytes')
# the system source
rep('Y01', 'VOL', MO, 'if (root.Length > bestLength && EndWithSeparator(full).StartsWith(root, MountComparison))', 'if (best is null && EndWithSeparator(full).StartsWith(root, MountComparison))')
rep('Y02', 'VOL', MO, 'EndWithSeparator(full).StartsWith(root, MountComparison)', 'full.StartsWith(drive.Name, MountComparison)')
rep('Y03', 'VOL', MO, 'private static StringComparison MountComparison => OperatingSystem.IsLinux() ? StringComparison.Ordinal : StringComparison.OrdinalIgnoreCase;', 'private static StringComparison MountComparison => StringComparison.OrdinalIgnoreCase;')
rep('Y04', 'VOL', MO, 'string full = Canonical(Path.GetFullPath(directory));', 'string full = Path.GetFullPath(directory);')
rep('Y05', 'VOL', MO, '            return best;\n        }\n#pragma warning disable CA1031', '            return best ?? "/";\n        }\n#pragma warning disable CA1031')
# the lock
rep('K01', 'LOCKP', SL, 'if (NamesThisFile(stream, path)) return new SesaBuildLock(stream, path);', 'if (true) return new SesaBuildLock(stream, path);')
rep('K02', 'LOCKP', SL, 'if (++notOurs == Attempts) return', 'if (++notOurs == 2) return')
rep('K03', 'LOCKP', SL, 'if (++notOurs == Attempts) return', 'if (++notOurs == Attempts + 100000000) return')
rep('K04', 'LOCKP', SL, 'if (++failedOpens >= OpenRetries) throw', 'if (++failedOpens >= 50) throw')
rep('K05', 'LOCKP', SL, 'if (++failedOpens >= OpenRetries) throw', 'if (++failedOpens >= 2000000000) throw')
rep('K06', 'LOCKP', SL, 'catch (IOException e) when (e.GetType() == typeof(IOException))', 'catch (IOException e) when (true)')
rep('K07', 'LOCKP', SL, 'catch (IOException e) when (File.Exists(path))\n            {\n                throw Refusal(path, target, subject, e);', 'catch (IOException e) when (false)\n            {\n                throw Refusal(path, target, subject, e);')
rep('K08', 'LOCKP', SL, 'File.SetLastWriteTimeUtc(stream.SafeFileHandle, token);', 'File.SetLastWriteTimeUtc(path, token);')
rep('K09', 'LOCKP', SL, 'return File.GetLastWriteTimeUtc(path) == token;', 'return File.Exists(path);')
rep('K10', 'LOCKP', SL, 'DateTime token = s_tokenBase.AddSeconds(2 * Random.Shared.NextInt64(1, TokenSeconds));', 'DateTime token = s_tokenBase.AddSeconds(2);')
rep('K11', 'LOCKP', SL, 'return File.Exists(path); // a platform that cannot set', 'return true; // a platform that cannot set')
rep('K12', 'LOCKP', SL, 'private const int Attempts = 50;', 'private const int Attempts = 3;')
rep('K13', 'LOCKP', SL, 'private const int OpenRetries = 1000;', 'private const int OpenRetries = 1;')
rep('K14', 'LOCKP', SL, 'throw OpenFailed(path, target, subject, e, failedOpens);', 'throw Refusal(path, target, subject, e);')
D1 = '            File.Delete(Path); // while it is still held: a file that is deleted after the lock is given up could be one that the next holder has just created\n'
M.append(('K16', 'LOCKP', SL, [(D1, ''), ('        stream.Dispose();\n    }\n}', '        stream.Dispose();\n        try { File.Delete(Path); } catch (Exception e) when (e is IOException or UnauthorizedAccessException) { }\n    }\n}')]))
rep('K17', 'LOCKP', SL, D1, '')
rep('K18', 'LOCKP', SL, 'attempts ({inner.Message})", inner);', 'attempts ({inner.Message})");')
rep('K19', 'LOCKP', SL, 'two builds of one container cannot run at once", inner);', 'two builds of one container cannot run at once");')
rep('K20', 'LOCKP', SL, 'private static string What(string? target, string? subject) => subject ?? (target is null ? "this target" : $"the target {target}");', 'private static string What(string? target, string? subject) => target ?? (subject is null ? "this target" : subject);')

env = dict(os.environ, PATH=os.environ['PATH'] + ':/root/.dotnet', DOTNET_ROOT='/root/.dotnet', DOTNET_CLI_TELEMETRY_OPTOUT='1', DOTNET_NOLOGO='1')
FLAGS = ['-p:RunAnalyzers=false', '-p:EnforceCodeStyleInBuild=false', '-p:TreatWarningsAsErrors=false']
FAILED = re.compile(r'^\s+Failed \S')


def apply(id, path, edits):
    p = os.path.join(W, ESA, path)
    s = open(p, encoding='utf-8').read()
    if edits is None:
        f, ln = LINEMUT[id]
        lines = s.split('\n')
        if 'ThrowIfCancellationRequested();' not in lines[ln - 1]:
            return s, None, 'BAD-LINE(%d)' % ln
        lines[ln - 1], n = re.subn(r'[\w.]*ThrowIfCancellationRequested\(\);', ';', lines[ln - 1])
        if n != 1:
            return s, None, 'BAD-LINE-SUB(%d)' % ln
        return s, '\n'.join(lines), None
    t = s
    for old, new in edits:
        if t.count(old) != 1:
            return s, None, 'BAD-ANCHOR(%d): %s' % (t.count(old), old[:60].replace('\n', '\\n'))
        t = t.replace(old, new)
    return s, t, None


def sh(args, limit, failfast):
    p = subprocess.Popen(args, cwd=W, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env, start_new_session=True)
    lines, hit = [], threading.Event()

    def pump():
        for line in p.stdout:
            lines.append(line)
            if failfast and FAILED.match(line) and not hit.is_set():
                hit.set()
                try:
                    os.killpg(p.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
    th = threading.Thread(target=pump, daemon=True)
    th.start()
    hung = False
    try:
        p.wait(timeout=limit)
    except subprocess.TimeoutExpired:
        os.killpg(p.pid, signal.SIGKILL)
        p.wait()
        hung = True
    th.join(30)
    return ''.join(lines), hung and not hit.is_set()


def test(filter_, limit, failfast=True):
    out, hung = sh(['dotnet', 'test', T, '-c', 'Release', '--no-restore', '--filter', filter_, '--nologo', '-v', 'm', '--logger', 'console;verbosity=normal'] + FLAGS, limit, failfast)
    if re.search(r'error (CS|IDE|CA|S)\d+', out) or 'Build FAILED' in out:
        return 'BUILD-ERROR', out
    if hung:
        return 'TIMEOUT', out
    failed = re.findall(r'^\s+Failed (\S+)', out, re.M)
    if failed:
        return 'KILLED[%s]' % ' | '.join(sorted(set(n.split('(')[0] for n in failed)))[:160], out
    if 'Test host process crashed' in out or 'test run was aborted' in out:
        return 'KILLED[host crash]', out
    if re.search(r'^Failed!', out, re.M):
        return 'KILLED[unnamed]', out
    if re.search(r'Passed!|Test Run Successful', out):
        return 'SURVIVED', out
    return 'UNKNOWN', out


def run(id, group, path, edits):
    p = os.path.join(W, ESA, path)
    orig, mutated, err = apply(id, path, edits)
    if err:
        return err
    t0 = time.time()
    open(p, 'w', encoding='utf-8', newline='').write(mutated)
    try:
        res, out = test(G[group], 900)
        stage = 1
        if res == 'SURVIVED':
            res, out = test(STAGE2, 1500)
            stage = 2
        return '%s (stage %d) %ds' % (res, stage, time.time() - t0)
    finally:
        open(p, 'w', encoding='utf-8', newline='').write(orig)


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'list':
        print(len(M))
        for id, g, f, e in M:
            print(id, g, f)
    elif cmd == 'check':
        bad = 0
        for id, g, f, e in M:
            o, m, err = apply(id, f, e)
            if err:
                print(id, err)
                bad += 1
        print('checked', len(M), 'bad', bad)
    elif cmd == 'run':
        want = None if sys.argv[2] == 'all' else set(l.strip() for l in open(sys.argv[2]) if l.strip() and not l.startswith('#'))
        for id, g, f, e in M:
            if want is not None and id not in want:
                continue
            print(id, g, run(id, g, f, e), flush=True)
