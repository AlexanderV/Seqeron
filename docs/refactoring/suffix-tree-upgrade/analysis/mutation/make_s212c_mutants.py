#!/usr/bin/env python3
"""The hand-made mutants of work package S2.12c (prefix s212c_): single-site changes of what the package adds or changes: the volume rule of the pre-flight (`SesaBuilder.CheckFreeSpace`: the three cases of one volume, the lower reading, the null that is not a volume),
   the real `SystemReservationSource.VolumeOf` (the longest prefix, the boundary of a path component, the links, the fallback to null), the order of the two amounts that a resumed build frees at its call, the name of the lock of the scratch directory (the suffix and the
   place), and the lock protocol of `SesaBuildLock` (the removal after the release, the retry, the check of the name, the token set through the name, the exclusive open) that the hot stress and the contention of whole builds must kill.
   The method of S2.12 / S2.12b (make_s212b_mutants.py, run_s212c_mutants.sh, three worktrees; a build error is not a kill; a survivor of stage 1 goes to stage 2). Every `old` text must occur exactly once in its file.
   usage: make_s212c_mutants.py <repo root> <out.json>"""
import json, sys

ROOT = sys.argv[1]
OUT = sys.argv[2]
S = 'src/SuffixTree/Algorithms/SuffixTree.Esa/'
T = 'FullyQualifiedName~SuffixTree.Esa.Tests.'
VOL = T + 'Builder.BuildVolumeTests'
SC = T + 'Builder.BuildScratchDirectoryTests'
LP = T + 'Builder.BuildLockProtocolTests'
CT = T + 'Builder.BuildContentionTests'
F_VOLUME = '(' + VOL + '|' + SC + ')'
F_LOCKNAME = '(' + SC + '|' + T + 'Builder.BuildLockIngestTests)'
F_LOCK = '(' + LP + '|' + CT + '|' + T + 'Builder.BuildLockTests.TheLockClass|' + T + 'Builder.BuildLockTests.TheHolder|' + T + 'Builder.BuildLockTests.AStaleLockFile)'
# stage 2: the families of the builder that run with a scratch directory and the classes that own the lock, the resume and the pre-flight
STAGE2 = '(' + T + 'Builder.|' + T + 'External.SesaResume1b9eTests|' + T + 'External.SesaResume1b9e1Tests|' + T + 'External.SesaFailureTests|' + T + 'External.Reservation1b9dTests|' + T + 'Ingest.)&FullyQualifiedName!~Builder.BuildLockChildTests&FullyQualifiedName!~Builder.BuildLockStressChildTests&FullyQualifiedName!~Builder.BuildContentionChildTests'
STAGE3 = '(' + T + 'External.SaBuilderTests|' + T + 'External.SesaBuilderTests|' + T + 'External.SesaAuditTests)'
M = []


def m(id_, desc, file, old, new, filt):
    M.append({'id': 's212c_' + id_, 'desc': desc, 'file': S + file, 'old': old, 'new': new, 'filter': filt, 'stage2': STAGE2, 'stage3': STAGE3})


B = 'External/Sesa/SesaBuilder.cs'
MO = 'External/MappedOutputFile.cs'
LK = 'External/Sesa/SesaBuildLock.cs'

# ---------------------------------------------------------------- the volume rule (CheckFreeSpace and SameMount)
ONE = 'if (sameDirectory || SameMount(source, containerDirectory, scratchDirectory) || (freeContainer >= 0 && freeContainer == freeScratch))'
m('V01', 'volume: the same directory is not one volume by itself', B, ONE, 'if (SameMount(source, containerDirectory, scratchDirectory) || (freeContainer >= 0 && freeContainer == freeScratch))', F_VOLUME)
m('V02', 'volume: the same mount is not one volume', B, ONE, 'if (sameDirectory || (freeContainer >= 0 && freeContainer == freeScratch))', F_VOLUME)
m('V03', 'volume: equal readings are not one volume (the conservative case)', B, ONE, 'if (sameDirectory || SameMount(source, containerDirectory, scratchDirectory))', F_VOLUME)
m('V04', 'volume: equal readings count when both are unknown too', B, ONE, 'if (sameDirectory || SameMount(source, containerDirectory, scratchDirectory) || freeContainer == freeScratch)', F_VOLUME)
m('V05', 'volume: a mount that is not known is the same mount as another that is not known', B, 'return container is not null && string.Equals(container, source.VolumeOf(scratchDirectory), StringComparison.Ordinal);', 'return string.Equals(container, source.VolumeOf(scratchDirectory), StringComparison.Ordinal);', F_VOLUME)
m('V06', 'volume: the mounts are compared ignoring case', B, 'return container is not null && string.Equals(container, source.VolumeOf(scratchDirectory), StringComparison.Ordinal);', 'return container is not null && string.Equals(container, source.VolumeOf(scratchDirectory), StringComparison.OrdinalIgnoreCase);', F_VOLUME)
m('V07', 'volume: one volume read twice has the higher reading as its room', B, 'return b < 0 ? a : Math.Min(a, b);', 'return b < 0 ? a : Math.Max(a, b);', F_VOLUME)
m('V08', 'volume: an unknown reading is the room of the volume (-1 is the lower)', B, '        if (a < 0) return b;\n        return b < 0 ? a : Math.Min(a, b);', '        return Math.Min(a, b);', F_VOLUME)
m('V09', 'volume: one volume is checked against the container reading only', B, 'long free = LowerKnown(freeContainer, freeScratch);', 'long free = freeContainer;', F_VOLUME)
m('V10', 'volume: the two directories are asked for their mount when they are the same directory too and the answer decides', B, 'bool sameDirectory = string.Equals(Path.GetFullPath(containerDirectory), Path.GetFullPath(scratchDirectory), StringComparison.Ordinal);', 'bool sameDirectory = false;', F_VOLUME)

# ---------------------------------------------------------------- the real VolumeOf
m('W01', 'VolumeOf: the shortest mount point that is a prefix wins', MO, 'if (root.Length > bestLength && EndWithSeparator(full).StartsWith(root, MountComparison))', 'if ((bestLength < 0 || root.Length < bestLength) && EndWithSeparator(full).StartsWith(root, MountComparison))', F_VOLUME)
m('W02', 'VolumeOf: a mount point is a prefix by characters, not by path components', MO, 'string root = EndWithSeparator(drive.Name);', 'string root = drive.Name;', F_VOLUME)
m('W03', 'VolumeOf: the links of the path are not resolved', MO, 'string full = Canonical(Path.GetFullPath(directory));', 'string full = Path.GetFullPath(directory);', F_VOLUME)
m('W04', 'VolumeOf: an exception is the empty name, not null', MO, '        catch (Exception)\n#pragma warning restore CA1031\n        {\n            return null;', '        catch (Exception)\n#pragma warning restore CA1031\n        {\n            return "";', F_VOLUME)
m('W05', 'VolumeOf: only the links of the last component are looked at', MO, 'for (int i = 0; i < parts.Length; i++)\n        {\n            walked = Path.Combine(walked, parts[i]);', 'for (int i = parts.Length - 1; i < parts.Length; i++)\n        {\n            walked = Path.Combine(full[..full.LastIndexOf(Path.DirectorySeparatorChar)], parts[i]);', F_VOLUME)
m('W06', 'VolumeOf: a link that leads through a link is resolved once only', MO, 'for (int hops = 0; hops <= MaxLinks; hops++)', 'for (int hops = 0; hops < 1; hops++)', F_VOLUME)
m('W07', 'VolumeOf: the mount points are compared ignoring case on Linux', MO, 'private static StringComparison MountComparison => OperatingSystem.IsLinux() ? StringComparison.Ordinal : StringComparison.OrdinalIgnoreCase;', 'private static StringComparison MountComparison => StringComparison.OrdinalIgnoreCase;', F_VOLUME)

# ---------------------------------------------------------------- the call of the builder (the survivor S05 of S2.12b)
m('C01', 'the call: the two amounts that a resume frees are handed over in the other order', B, 'CheckFreeSpace(source, directory, scratchVolume, 0, need, run.ReclaimableContainerBytes, run.ReclaimableScratchBytes, resumed: true);', 'CheckFreeSpace(source, directory, scratchVolume, 0, need, run.ReclaimableScratchBytes, run.ReclaimableContainerBytes, resumed: true);', F_VOLUME)
m('C02', 'the call: a resumed build asks about the directory of the target for its scratch', B, 'CheckFreeSpace(source, directory, scratchVolume, 0, need, run.ReclaimableContainerBytes, run.ReclaimableScratchBytes, resumed: true);', 'CheckFreeSpace(source, directory, directory, 0, need, run.ReclaimableContainerBytes, run.ReclaimableScratchBytes, resumed: true);', F_VOLUME)

# ---------------------------------------------------------------- the name of the lock of the scratch directory
m('N01', 'the lock of the scratch directory has the old name (.tmp.in.lock)', B, 'internal const string ScratchLockSuffix = ".tmp.scratch.lock";', 'internal const string ScratchLockSuffix = ".tmp.in.lock";', F_LOCKNAME)
m('N02', 'the lock of the scratch directory lies beside the target, not in the scratch directory', B, 'SesaBuildLock.Acquire(Path.Combine(workRoot, Path.GetFileName(target) + ScratchLockSuffix), target,', 'SesaBuildLock.Acquire(Path.Combine(directory, Path.GetFileName(target) + ScratchLockSuffix), target,', F_LOCKNAME)
m('N03', 'the lock of the scratch directory has no name of the target (two targets share it)', B, 'SesaBuildLock.Acquire(Path.Combine(workRoot, Path.GetFileName(target) + ScratchLockSuffix), target,', 'SesaBuildLock.Acquire(Path.Combine(workRoot, "x" + ScratchLockSuffix), target,', F_LOCKNAME)
m('N04', 'the lock of the scratch directory is the lock of the target', B, 'SesaBuildLock.Acquire(Path.Combine(workRoot, Path.GetFileName(target) + ScratchLockSuffix), target,', 'SesaBuildLock.Acquire(target + ".lock", target,', F_LOCKNAME)

# ---------------------------------------------------------------- the lock protocol (the hot stress and the contention of whole builds)
CHECK = 'if (NamesThisFile(stream, path)) return new SesaBuildLock(stream, path);'
KEEP = 'if (++notOurs == Attempts) return new SesaBuildLock(stream, path);'
m('L01', 'lock: the name is removed after the lock is given up', LK, '        try\n        {\n            File.Delete(Path); // while it is still held: a file that is deleted after the lock is given up could be one that the next holder has just created\n        }\n        catch (Exception e) when (e is IOException or UnauthorizedAccessException)\n        {\n            // a platform that does not delete an open file: the name stays, the next build locks it again\n        }\n        stream.Dispose();', '        stream.Dispose();\n        try\n        {\n            File.Delete(Path);\n        }\n        catch (Exception e) when (e is IOException or UnauthorizedAccessException)\n        {\n        }', F_LOCK)
m('L02', 'lock: the name is not asked after the open (no retry)', LK, CHECK, 'if (true) return new SesaBuildLock(stream, path);', F_LOCK)
m('L03', 'lock: the name is asked as in S2.12b (it exists), not proved by the token', LK, CHECK, 'if (File.Exists(path)) return new SesaBuildLock(stream, path);', F_LOCK)
m('L04', 'lock: the token is set through the name, not through the handle', LK, 'File.SetLastWriteTimeUtc(stream.SafeFileHandle, token);', 'File.SetLastWriteTimeUtc(path, token);', F_LOCK)
m('L05', 'lock: the token is not compared (any name that exists is taken for the file)', LK, 'return File.GetLastWriteTimeUtc(path) == token;', 'return File.GetLastWriteTimeUtc(path) != default;', F_LOCK)
m('L06', 'lock: a builder that finds the name not its own is refused, not retried', LK, '        stream.Dispose(); // the holder before us removed the name between our open and our lock, or a third party made the name again', '        stream.Dispose(); throw new IOException("another build holds the lock " + path); // the holder before us removed the name between our open and our lock, or a third party made the name again', F_LOCK)
m('L07', 'lock: the file is opened shared (no exclusion)', LK, 'new FileStream(path, FileMode.OpenOrCreate, FileAccess.ReadWrite, FileShare.None, 1)', 'new FileStream(path, FileMode.OpenOrCreate, FileAccess.ReadWrite, FileShare.ReadWrite, 1)', F_LOCK)
m('L08', 'lock: the name is never removed', LK, '            File.Delete(Path); // while it is still held', '            // File.Delete(Path); // while it is still held', F_LOCK)
m('L09', 'lock: one attempt only (the retry is not repeated)', LK, 'private const int Attempts = 50;', 'private const int Attempts = 1;', F_LOCK)
m('L10', 'lock: the retry has no end (the last attempt is not accepted)', LK, KEEP, '++notOurs;', F_LOCK)
m('L11', 'lock: the token is the same for every builder', LK, 'DateTime token = s_tokenBase.AddSeconds(2 * Random.Shared.NextInt64(1, TokenSeconds));', 'DateTime token = s_tokenBase.AddSeconds(2);', F_LOCK)
m('L12', 'lock: a platform that cannot set the time through a handle is refused, not asked about the name', LK, 'return File.Exists(path); // a platform that cannot set the time through a handle: the name is all that can be asked', 'return false; // a platform that cannot set the time through a handle: the name is all that can be asked', F_LOCK)

# ---------------------------------------------------------------- rounds 2 and 3: the retry of an open that fails in the instant of the release, with a counter and a bound of its own
F_RETRY = '(' + LP + '|' + CT + '|' + T + 'Builder.BuildLockTests|' + T + 'External.SesaResumeFormatTests)'
BOUND = 'if (++failedOpens >= OpenRetries) throw OpenFailed(path, target, subject, e, failedOpens);'
m('R01', 'lock: no retry when the open fails and the name is gone (the honest refusal at once)', LK, BOUND, 'throw OpenFailed(path, target, subject, e, failedOpens);', F_RETRY)
m('R02', 'lock: the runtime\'s own sentence passes through when the open fails and the name is gone (the head of round 1)', LK, 'catch (IOException e) when (e.GetType() == typeof(IOException))', 'catch (IOException e) when (false)', F_RETRY)
m('R03', 'lock: the retry of a failed open has no bound', LK, BOUND, '++failedOpens;', F_RETRY)
m('R04', 'lock: every kind of IOException is retried (a missing directory too)', LK, 'catch (IOException e) when (e.GetType() == typeof(IOException))', 'catch (IOException e) when (true)', F_RETRY)
m('R05', 'lock: the bound of the retry of a failed open is the 50 of the keep rule', LK, 'private const int OpenRetries = 1000;', 'private const int OpenRetries = 50;', F_RETRY)
m('R06', 'lock: a lock that is held is retried too (the question whether the name exists is not asked first)', LK, 'catch (IOException e) when (File.Exists(path))', 'catch (IOException e) when (false)', F_RETRY)
m('R07', 'lock: the failed opens count towards the keep rule again (round 3 defect: a chain of them, then one unnamed answer, keeps a file that is already unlinked)', LK, '                notOurs = 0;\n                continue;', '                notOurs++;\n                continue;', F_RETRY)
m('R08', 'lock: the refusal after the failed opens does not keep the exception of the open', LK, 'the name was gone after each of {attempts} attempts ({inner.Message})", inner);', 'the name was gone after each of {attempts} attempts ({inner.Message})");', F_RETRY)
m('R09', 'lock: the answers "not ours" do not have to be consecutive (a failed open does not reset them)', LK, '                notOurs = 0;\n                continue;', '                continue;', F_RETRY)

json.dump(M, open(OUT, 'w'), indent=1)
bad = []
for x in M:
    text = open(ROOT + '/' + x['file']).read()
    if text.count(x['old']) != 1:
        bad.append((x['id'], text.count(x['old'])))
print(f'{len(M)} mutants' + (f'; OLD TEXT NOT FOUND ONCE: {bad}' if bad else ''))
if bad:
    ids = {b[0] for b in bad}
    M[:] = [x for x in M if x['id'] not in ids]
    json.dump(M, open(OUT, 'w'), indent=1)
    print('dropped from the list: ' + ' '.join(sorted(ids)))
