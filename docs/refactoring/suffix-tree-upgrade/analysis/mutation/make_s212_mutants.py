#!/usr/bin/env python3
"""The hand-made mutants of work package S2.12 (prefix s212_): single-site changes of the public builder (the delegation of every option, the mapping of the result, every rule of the validation, the progress sink), of the lock (`SesaBuildLock`: the exclusive open, the sharing
   mode, the stale-lock rule, the removal of the file, the check of the name that the holder before it removed), of the builder around it (the lock of every build and of the scratch directory, the creating handle through which the header and the magic are written, the check that
   the rename publishes the file this build created, the cancellation points: the top of the call, every hook before and after, every phase boundary, the last look before the rename, the reports of the phases, of the passes of PH0 and of the phases that a resumed build
   finds done), and of the cancellation checks inside the stages (PH0 passes, PH1 to PH6, the RMQ writer, the checksum pass). Every `old` text must occur exactly once in its file.
   usage: make_s212_mutants.py <repo root> <out.json>"""
import json, sys

ROOT = sys.argv[1]
OUT = sys.argv[2]
S = 'src/SuffixTree/Algorithms/SuffixTree.Esa/'
T = 'FullyQualifiedName~SuffixTree.Esa.Tests.'
F_FACADE = '(' + T + 'Builder.BuildOptionsValidationTests|' + T + 'Builder.BuildResultTests|' + T + 'Builder.BuildProgressTests)'
CT = T + 'Builder.BuildCancellationTests.'
LT = T + 'Builder.BuildLockTests.'
# stage 1 runs the tests that are meant to kill the mutant (a class of the builder takes minutes: the fuzz and the hook loops are in stage 2 and in the hook filter below); a survivor of stage 1 goes on to stage 2
F_LOCK = '(' + LT + 'ALock|' + LT + 'TheLock|' + LT + 'AStaleLockFile|' + LT + 'TheLockClass|' + T + 'External.SesaResumeFormatTests)'
F_CANCEL = '(' + CT + 'ATokenCancelled|' + CT + 'ACancelRequestedAtTheBeginning|' + CT + 'AfterARequestInPh1|' + CT + 'ACancelInsideTheBlocks|' + CT + 'ACancelWhileAStream|' + CT + 'ThePh4Wrapper|' + CT + 'EveryStageThat|' + CT + 'ThroughThePublicBuilder|' + CT + 'ACancelAtTheVeryEnd)'
F_CANCEL_HOOKS = '(' + CT + 'ATokenCancelled|' + CT + 'ACancelAtEveryHookPoint|' + CT + 'AnExistingCompleteContainer|' + CT + 'ACancelRequestedAtTheBeginning|' + CT + 'ACancelAtTheVeryEnd)'
F_BUILDER = '(' + LT + 'TwoOverlappingBuilds|' + LT + 'TheReviewsTwo|' + LT + 'BuildsOfOneTarget|' + LT + 'TheHeaderAndTheMagic|' + LT + 'ALockHeldByALiveHandle|' + LT + 'TheLock_|' + T + 'External.SesaFailureTests)'
F_HEADER = '(' + LT + 'TheHeaderAndTheMagic|' + T + 'External.SesaFailureTests)'
# stage 2: the whole of the package and the tests of the builder that it shares code with; stage 3 is the same set as stage 2 of S2.11 for the builder classes
STAGE2 = '(' + T + 'Builder.|' + T + 'External.SesaFailureTests|' + T + 'External.SesaResume1b9eTests|' + T + 'External.SesaResume1b9e1Tests|' + T + 'External.SesaBuilderTests|' + T + 'External.CountersTests|' + T + 'External.MappedOutputFileTests|' + T + 'Ingest.)&FullyQualifiedName!~Builder.BuildLockChildTests'
STAGE3 = '(' + T + 'External.PackedTextWriterTests|' + T + 'External.SesaLayoutTests|' + T + 'External.FilesTests|' + T + 'External.FullDisk1b9dTests|' + T + 'External.Reservation1b9dTests|' + T + 'External.SesaVerifierTests|' + T + 'External.SesaGapTests|' + T + 'External.SesaGap1b9bTests|' + T + 'External.SesaGap1b9cTests)'
M = []


def m(id_, desc, file, old, new, filt):
    M.append({'id': 's212_' + id_, 'desc': desc, 'file': S + file, 'old': old, 'new': new, 'filter': filt, 'stage2': STAGE2, 'stage3': STAGE3})


# ---------------------------------------------------------------- the facade: validation
F = 'EsaIndexBuilder.cs'
m('F01', 'Threads: the upper bound is one more', F, 'options.Threads > EsaBuildOptions.MaxThreads', 'options.Threads > EsaBuildOptions.MaxThreads + 1', F_FACADE)
m('F02', 'Threads: 0 is accepted', F, 'options.Threads < 1 ||', 'options.Threads < 0 ||', F_FACADE)
m('F03', 'a ChildCodec that is not a member is accepted', F, 'options.ChildCodec is { } codec && !Enum.IsDefined(codec)', 'options.ChildCodec is { } codec && false', F_FACADE)
m('F04', 'RMQ with Resume is accepted by the facade (the builder refuses it later, after files are made)', F, 'if (options.IncludeRmq && options.Resume) throw new ArgumentException("EsaBuildOptions.IncludeRmq', 'if (false) throw new ArgumentException("EsaBuildOptions.IncludeRmq', F_FACADE)
m('F05', 'a stream with Resume is accepted by the facade', F, 'if (options.Resume) throw new ArgumentException("a stream input cannot be built', 'if (false) throw new ArgumentException("a stream input cannot be built', F_FACADE)
m('F06', 'a stream without a scratch directory is accepted by the facade', F, 'if (string.IsNullOrEmpty(options.ScratchDirectory)) throw new ArgumentException("a stream input needs', 'if (false) throw new ArgumentException("a stream input needs', F_FACADE)
m('F07', 'a target of blanks is accepted', F, 'if (string.IsNullOrWhiteSpace(target)) throw', 'if (string.IsNullOrEmpty(target)) throw', F_FACADE)
m('F08', 'a null character in the target is accepted', F, "if (target.Contains('\\0', StringComparison.Ordinal)) throw", 'if (false) throw', F_FACADE)
m('F09', 'a target that ends in a separator is accepted', F, 'if (target[^1] == Path.DirectorySeparatorChar || target[^1] == Path.AltDirectorySeparatorChar) throw', 'if (false) throw', F_FACADE)
m('F10', 'a target whose directory does not exist is accepted', F, 'if (directory is null || !Directory.Exists(directory)) throw', 'if (false) throw', F_FACADE)
m('F11', 'a target that is a directory is accepted', F, 'if (Directory.Exists(full)) throw', 'if (false) throw', F_FACADE)
m('F12', 'a target equal to the input file is accepted', F, 'if (string.Equals(source, destination, comparison) ||', 'if (false ||', F_FACADE)
m('F13', 'a target whose temporary file is the input is accepted', F, 'string.Equals(source, fullTarget + ".tmp", comparison) ||', 'false ||', F_FACADE)
m('F14', 'a text file of one letter above the limit is accepted by the facade', F, 'if (length > PackedTextFormat.MaxSymbols) throw new NotSupportedException', 'if (length > PackedTextFormat.MaxSymbols + 1) throw new NotSupportedException', F_FACADE)
m('F15', 'a missing input file is not refused by the facade', F, 'if (!File.Exists(path)) throw new FileNotFoundException', 'if (false) throw new FileNotFoundException', F_FACADE)
m('F16', 'a scratch directory that is a file is accepted', F, 'if (File.Exists(scratch)) throw', 'if (false) throw', F_FACADE)
m('F17', 'a scratch directory that does not exist is accepted', F, 'if (!Directory.Exists(scratch)) throw', 'if (false) throw', F_FACADE)
m('F18', 'a scratch directory is not probed for writing', F, 'using var file = new FileStream(probe, FileMode.CreateNew, FileAccess.Write, FileShare.None, 1, FileOptions.DeleteOnClose);', 'string unused = probe;', F_FACADE)
m('F19', 'the probe of the scratch directory is left behind', F, 'FileShare.None, 1, FileOptions.DeleteOnClose);', 'FileShare.None, 1, FileOptions.None);', F_FACADE)
m('F20', 'an input that no factory made is accepted by the facade', F, 'if (input is not IndexInputBase) throw', 'if (false) throw', F_FACADE)
m('F21', 'the facade does not look at the token before it looks at the files', F, 'cancellation.ThrowIfCancellationRequested(); // before anything is created, and before a file is looked at', '', F_CANCEL)
# ---------------------------------------------------------------- the facade: delegation and result
m('D01', 'Threads is not passed on', F, 'Threads = options.Threads,', 'Threads = 4,', F_FACADE)
m('D02', 'Resume is not passed on', F, 'Resume = options.Resume,', 'Resume = false,', F_FACADE)
m('D03', 'Fsync is not passed on', F, 'Fsync = options.Fsync,', 'Fsync = true,', '(' + T + 'Builder.FacadeFamiliesTests)')
m('D04', 'ScratchDirectory is not passed on', F, 'WorkDirectory = options.ScratchDirectory,', 'WorkDirectory = null,', '(' + T + 'Builder.FacadeFamiliesTests|' + T + 'Builder.BuildResultTests)')
m('D05', 'IncludePsi is not passed on', F, 'IncludePsi = options.IncludePsi,', 'IncludePsi = true,', F_FACADE)
m('D06', 'IncludeRmq is not passed on', F, 'IncludeRmq = options.IncludeRmq,', 'IncludeRmq = false,', F_FACADE)
m('D07', 'ChildCodec is not passed on', F, 'ChildCodec = options.ChildCodec is { } codec ? (ChildCodec)(int)codec : null,', 'ChildCodec = null,', '(' + T + 'Builder.FacadeFamiliesTests|' + T + 'Builder.BuildResultTests)')
m('D08', 'the token is not passed on', F, 'Cancellation = cancellation,', 'Cancellation = default,', F_CANCEL)
m('D09', 'the callback is not passed on', F, 'Progress = progress is null ? null : new ProgressSink', 'Progress = null ?? (progress is null ? null : null as Action<EsaBuildPhase, double>); _ = progress is null ? null : new ProgressSink', F_FACADE)
m('D10', 'the experiment is not applied', F, 'if (seam?.Experiment is { } experiment) mapped = experiment(mapped);', '', '(' + T + 'Builder.FacadeFamiliesTests)')
m('R01', 'the result says the length of the text is the size of the container', F, '            r.N,\n            r.Sigma,', '            r.FileSize,\n            r.Sigma,', F_FACADE)
m('R02', 'the result has no alphabet size', F, '            r.Sigma,\n            r.FileSize,', '            0,\n            r.FileSize,', F_FACADE)
m('R03', 'the result says format 1.0 whatever the container', F, 'SesaFormat.MinorOf(r.Header, r.Sections),', '0,', F_FACADE)
m('R04', 'the result says that the build did not resume', F, 'r.Resume?.Accepted ?? false,', 'false,', F_FACADE)
m('R05', 'the result lists no resumed stage', F, 'r.Resume?.Skipped ?? [],', '[],', F_FACADE)
m('R06', 'the result counts no record', F, '            r.DocMapRecords,\n            r.NodeCount,', '            0,\n            r.NodeCount,', F_FACADE)
m('R07', 'the result has the node count of the longest repeat', F, '            r.NodeCount,\n            r.LrsDepth,', '            r.LrsDepth,\n            r.LrsDepth,', F_FACADE)
m('R08', 'the result says PSI is always there', F, '            r.HasPsi,', '            true,', F_FACADE)
m('R09', 'the result says RMQ is never there', F, 'r.Sections.Any(x => x.Kind == SesaFormat.KindRmq),', 'false,', F_FACADE)
m('R10', 'the phases of the sort are swapped in the result', F, 'new EsaBuildSeconds(s.Scan, s.Create, s.Pack, s.Ph1, s.Ph23, s.Ph45,', 'new EsaBuildSeconds(s.Scan, s.Create, s.Pack, s.Ph23, s.Ph1, s.Ph45,', F_FACADE)
m('R11', 'the result has no RssAnon peak', F, '            r.RssAnonPeakMb,\n            r.ScratchPeakBytes);', '            null,\n            r.ScratchPeakBytes);', F_FACADE)
m('R12', 'the result has no scratch peak', F, '            r.RssAnonPeakMb,\n            r.ScratchPeakBytes);', '            r.RssAnonPeakMb,\n            0);', F_FACADE)
# ---------------------------------------------------------------- the progress sink
m('P01', 'a report inside a phase is never throttled', F, 'if (!boundary && now - _last < _intervalTicks) return;', '', F_FACADE)
m('P02', 'every report inside a phase is throttled, the boundaries too', F, 'bool boundary = fraction is <= 0 or >= 1;', 'bool boundary = false;', F_FACADE)
m('P03', 'the fraction of a phase may go back', F, 'if (phase == _phase && fraction < _fraction) return;', '', F_FACADE)
m('P04', 'the elapsed time is not that of the call', F, 'Stopwatch.GetElapsedTime(_start, now)', 'Stopwatch.GetElapsedTime(now, now)', F_FACADE)
# ---------------------------------------------------------------- the lock
L = 'External/Sesa/SesaBuildLock.cs'
m('K01', 'the lock file is opened for sharing', L, 'FileAccess.ReadWrite, FileShare.None, 1);', 'FileAccess.ReadWrite, FileShare.Read, 1);', F_LOCK)
m('K02', 'a lock file that a killed process left blocks the next build', L, 'FileMode.OpenOrCreate, FileAccess.ReadWrite, FileShare.None, 1);', 'FileMode.CreateNew, FileAccess.ReadWrite, FileShare.None, 1);', F_LOCK)
m('K03', 'the refusal does not need the file to be there', L, 'catch (IOException e) when (File.Exists(path))', 'catch (IOException e) when (true)', F_LOCK)
m('K04', 'the refusal does not name the target', L, 'string what = subject ?? (target is null ? "this target" : $"the target {target}");', 'string what = subject ?? "this target";', F_LOCK)
m('K05', 'the name that the holder before us removed is not looked for', L, 'if (File.Exists(path) || attempt == Attempts) return', 'if (true) return', F_LOCK)
m('K06', 'the lock is taken again without limit when the name is gone', L, 'if (File.Exists(path) || attempt == Attempts) return', 'if (File.Exists(path)) return', F_LOCK)
m('K07', 'the holder does not remove the file', L, '            File.Delete(Path); // while it is still held', '            // File.Delete(Path); // while it is still held', F_LOCK)
m('K08', 'the holder does not give the lock up', L, '        stream.Dispose();\n    }\n}', '    }\n}', F_LOCK)
m('K09', 'the lock is given up before the file is removed', L, "        try\n        {\n            File.Delete(Path); // while it is still held", "        stream.Dispose();\n        try\n        {\n            File.Delete(Path); // while it is still held", F_LOCK)
# ---------------------------------------------------------------- the builder: lock, handle, the file that is published
B = 'External/Sesa/SesaBuilder.cs'
m('B01', 'only a build with Resume takes the lock (the head of S2.11)', B, 'using SesaBuildLock gate = SesaBuildLock.Acquire(target + ".lock", target);', 'using SesaBuildLock? gate = options.Resume ? SesaBuildLock.Acquire(target + ".lock", target) : null;', F_BUILDER)
m('B02', 'the scratch directory that the caller names is not locked', B, 'using SesaBuildLock? ingestGate = string.IsNullOrEmpty(options.WorkDirectory) ? null :', 'using SesaBuildLock? ingestGate = true ? null :', '(' + T + 'Builder.BuildLockTests)')
m('B03', 'the stale files of a killed build are deleted before the lock is taken', B, '        using SesaBuildLock gate = SesaBuildLock.Acquire(target + ".lock", target);', '        DeleteStale(tmp, scratch);\n        using SesaBuildLock gate = SesaBuildLock.Acquire(target + ".lock", target);', F_LOCK)
m('B04', 'the lock is taken after the input is read once (after PH0 pass 1)', B, '        using SesaBuildLock gate = SesaBuildLock.Acquire(target + ".lock", target);', '        using SesaBuildLock? gate = null;', F_LOCK)
m('B05', 'the header is written through a second open of the path', B, '            container.WriteAt(page, 0, counters); // through the handle', '            using (var again = new CountedFile(tmp, FileMode.Open, FileAccess.ReadWrite, counters)) again.WriteAt(page, 0); // through the handle', F_HEADER)
m('B06', 'the magic is written through a second open of the path', B, '            container.WriteAt(SesaFormat.Magic, 0, counters); // the magic is written last', '            using (var again = new CountedFile(tmp, FileMode.Open, FileAccess.ReadWrite, counters)) again.WriteAt(SesaFormat.Magic, 0); // the magic is written last', F_HEADER)
m('B07', 'the file that is renamed is not checked to be the one this build wrote', B, '            CheckSameFile(tmp, page, placed.FinalLength); // the rename publishes', '            // the rename publishes', F_HEADER)
m('B08', 'the check of the file does not compare the length', B, 'if (length != plannedLength || !found.AsSpan().SequenceEqual(expected))', 'if (!found.AsSpan().SequenceEqual(expected))', F_HEADER)
m('B09', 'the check of the file does not compare the header page', B, 'if (length != plannedLength || !found.AsSpan().SequenceEqual(expected))', 'if (length != plannedLength)', F_HEADER)
m('B10', 'the check of the file takes a missing file for the same file', B, 'catch (Exception e) when (e is FileNotFoundException or DirectoryNotFoundException)\n        {\n            throw new IOException', 'catch (Exception e) when (e is FileNotFoundException or DirectoryNotFoundException)\n        {\n            return;\n            throw new IOException', F_HEADER)
m('B11', 'the container is not created with its handle held', B, 'container = MappedOutputFile.Create(tmp, plan.ReservedLength, options.Files, hold: true);', 'container = MappedOutputFile.Create(tmp, plan.ReservedLength, options.Files, hold: false);', F_BUILDER)
m('B12', 'the reopened container is not held', B, 'container = MappedOutputFile.OpenExisting(tmp, cut, run.KeptContainerRanges(), hold: true);', 'container = MappedOutputFile.OpenExisting(tmp, cut, run.KeptContainerRanges(), hold: false);', F_BUILDER)
m('B13', 'the second sync of the container is not made', B, '            container.WriteAt(SesaFormat.Magic, 0, counters); // the magic is written last: a file without it is not an index\n            if (options.Fsync) container.FlushToDisk(counters);', '            container.WriteAt(SesaFormat.Magic, 0, counters); // the magic is written last: a file without it is not an index', '(' + T + 'External.SesaFailureTests|' + T + 'External.CountersTests|' + T + 'External.FilesTests)')
# ---------------------------------------------------------------- the builder: cancellation points and the reports
m('C01', 'the token is not looked at at the top of the build', B, '        cancellation.ThrowIfCancellationRequested(); // before anything is created', '        // before anything is created', F_CANCEL_HOOKS)
m('C02', 'the hook is called with no look at the token before it', B, '            cancellation.ThrowIfCancellationRequested();\n            options.Hook?.Invoke(point);', '            options.Hook?.Invoke(point);', F_CANCEL_HOOKS)
m('C03', 'a request that a hook makes is not honoured at that point', B, '            cancellation.ThrowIfCancellationRequested(); // a request made by the hook is honoured at that point', '', F_CANCEL_HOOKS)
m('C04', 'a phase begins without a look at the token', B, '        void Begin(EsaBuildPhase phase)\n        {\n            cancellation.ThrowIfCancellationRequested();', '        void Begin(EsaBuildPhase phase)\n        {', F_CANCEL_HOOKS)
m('C05', 'a phase ends without a look at the token', B, '            options.Progress?.Invoke(phase, 1);\n            cancellation.ThrowIfCancellationRequested();', '            options.Progress?.Invoke(phase, 1);', F_CANCEL_HOOKS)
m('C06', 'the last look before the rename is missing', B, '            cancellation.ThrowIfCancellationRequested(); // the last place at which a request is honoured', '            // the last place at which a request is honoured', F_CANCEL_HOOKS)
m('C07', 'the last report is not made', B, '            options.Progress?.Invoke(EsaBuildPhase.Seal, 1); // the last report', '            // the last report', '(' + T + 'Builder.BuildProgressTests)')
m('C08', 'the beginning of a phase is not reported', B, '            options.Progress?.Invoke(phase, 0);', '', '(' + T + 'Builder.BuildProgressTests)')
m('C09', 'the end of a phase is not reported', B, '            options.Progress?.Invoke(phase, 1);\n            cancellation.ThrowIfCancellationRequested();', '            cancellation.ThrowIfCancellationRequested();', '(' + T + 'Builder.BuildProgressTests)')
m('C10', 'a phase that a resumed build finds done is not reported', B, '                foreach (EsaBuildPhase done in new[] { EsaBuildPhase.SampleRanks, EsaBuildPhase.SuffixArray })\n                {\n                    Begin(done);\n                    End(done);\n                }', '', '(' + T + 'Builder.BuildProgressTests)')
m('C11', 'the passes of PH0 do not report inside themselves', B, 'if (total > 0 && done > 0 && done < total) options.Progress(phase, (double)done / total);', 'if (false) options.Progress(phase, (double)done / total);', '(' + T + 'Builder.BuildProgressTests)')
m('C12', 'a report of the last block of a pass is the end of the phase', B, 'if (total > 0 && done > 0 && done < total) options.Progress(phase, (double)done / total);', 'if (total > 0 && done > 0 && done <= total) options.Progress(phase, (double)done / total);', '(' + T + 'Builder.BuildProgressTests)')
m('C13', 'the passes of PH0 do not get the token', B, '            Cancellation = cancellation,\n            Progress = options.Progress is null ? null : (done, total) =>', '            Progress = options.Progress is null ? null : (done, total) =>', F_CANCEL)
m('C14', 'PH1 to PH3 do not get the token', B, '                Cancellation = cancellation,\n                Progress = options.Progress,', '                Progress = options.Progress,', F_CANCEL)
m('C15', 'PH4 does not get the token', B, '                Trace = options.LcpTrace,\n                Cancellation = cancellation,', '                Trace = options.LcpTrace,', F_CANCEL)
m('C16', 'the BWT pass does not get the token', B, '                Files = options.Files,\n                Cancellation = options.Cancellation,\n            });\n        double secBwt', '                Files = options.Files,\n            });\n        double secBwt', F_CANCEL)
m('C17', 'the PSI pass does not get the token', B, '                Counters = counters,\n                Cancellation = options.Cancellation,\n            });\n            double secPsi', '                Counters = counters,\n            });\n            double secPsi', F_CANCEL)
m('C18', 'the RMQ writer does not get the token', B, 'counters, cancellation: cancellation);', 'counters);', F_CANCEL)
m('C19', 'the checksum pass does not get the token', B, 'SesaChecksums.Compute(tmp, ranges, cancellation: cancellation);', 'SesaChecksums.Compute(tmp, ranges);', F_CANCEL)
m('C20', 'a build with RMQ and Resume is refused only after PH0 has made files', B, '        if (options.IncludeRmq && options.Resume) throw new ArgumentException("the RMQ section is not written by a resumable build (the stage records know nothing of it)", nameof(options));\n        string target', '        string target', '(' + T + 'Builder.BuildOptionsValidationTests)')
# ---------------------------------------------------------------- the stages look at the token themselves
X = 'External/'
m('X01', 'PH0 pass 1 of a text file does not look at the token', X + 'PackedTextWriter.cs', '            for (long at = 0; at < n; at += block.Length)\n            {\n                options.Cancellation.ThrowIfCancellationRequested();\n                options.Progress?.Invoke(at, n);\n                int take = (int)Math.Min(block.Length, n - at);\n                input.ReadExactAt(block.AsSpan(0, take), at);\n                foreach (byte b in', '            for (long at = 0; at < n; at += block.Length)\n            {\n                options.Progress?.Invoke(at, n);\n                int take = (int)Math.Min(block.Length, n - at);\n                input.ReadExactAt(block.AsSpan(0, take), at);\n                foreach (byte b in', F_CANCEL)
m('X02', 'PH0 pass 2 of a text file does not look at the token', X + 'PackedTextWriter.cs', '                options.Cancellation.ThrowIfCancellationRequested();\n                options.Progress?.Invoke(at, n);\n                int take = (int)Math.Min(block.Length, n - at);\n                input.ReadExactAt(block.AsSpan(0, take), at);\n                for (int i = 0; i < take; i++)', '                options.Progress?.Invoke(at, n);\n                int take = (int)Math.Min(block.Length, n - at);\n                input.ReadExactAt(block.AsSpan(0, take), at);\n                for (int i = 0; i < take; i++)', F_CANCEL)
m('X03', 'a FASTA file is not looked at in pass 1', X + 'Ingest/IndexInputs.cs', '                options.Cancellation.ThrowIfCancellationRequested();\n                options.Progress?.Invoke(at, length);\n                int take = (int)Math.Min(block.Length, length - at);\n                input.ReadExactAt(block.AsSpan(0, take), at);\n                at += take;\n                if (!reader.Feed(block.AsSpan(0, take))) break;\n            }\n            reader.Finish();\n            PackedTextInfo info', '                options.Progress?.Invoke(at, length);\n                int take = (int)Math.Min(block.Length, length - at);\n                input.ReadExactAt(block.AsSpan(0, take), at);\n                at += take;\n                if (!reader.Feed(block.AsSpan(0, take))) break;\n            }\n            reader.Finish();\n            PackedTextInfo info', F_CANCEL)
m('X04', 'a FASTA file is not looked at in pass 2', X + 'Ingest/IndexInputs.cs', '            options.Cancellation.ThrowIfCancellationRequested();\n            options.Progress?.Invoke(at, length);\n            int take = (int)Math.Min(block.Length, length - at);\n            input.ReadExactAt(block.AsSpan(0, take), at);\n            at += take;\n            if (!reader.Feed(block.AsSpan(0, take))) break;\n        }\n        reader.Finish();\n        if (reader.Letters', '            options.Progress?.Invoke(at, length);\n            int take = (int)Math.Min(block.Length, length - at);\n            input.ReadExactAt(block.AsSpan(0, take), at);\n            at += take;\n            if (!reader.Feed(block.AsSpan(0, take))) break;\n        }\n        reader.Finish();\n        if (reader.Letters', F_CANCEL)
m('X05', 'the spool of a plain stream does not look at the token', X + 'Ingest/IndexInputs.cs', '                    options.Cancellation.ThrowIfCancellationRequested();\n                    taken += got;\n                    options.Progress?.Invoke(taken, size);\n                    sink.Letters', '                    taken += got;\n                    options.Progress?.Invoke(taken, size);\n                    sink.Letters', F_CANCEL)
m('X06', 'the spool of a FASTA stream does not look at the token', X + 'Ingest/IndexInputs.cs', '                    options.Cancellation.ThrowIfCancellationRequested();\n                    taken += got;\n                    options.Progress?.Invoke(taken, size);\n                    if (!reader.Feed', '                    taken += got;\n                    options.Progress?.Invoke(taken, size);\n                    if (!reader.Feed', F_CANCEL)
m('X07', 'the bucket sort does not look at the token before a bucket', X + 'Sort/BucketSorter.cs', '                _o.Cancellation.ThrowIfCancellationRequested();\n                buckets++;', '                buckets++;', F_CANCEL)
m('X08', 'the partition does not look at the token between the chunks of its scan', X + 'Sort/BucketSorter.cs', '                    _o.Cancellation.ThrowIfCancellationRequested();\n                    int take = (int)Math.Min(1 << 14, m - start);', '                    int take = (int)Math.Min(1 << 14, m - start);', F_CANCEL)
m('X09', 'the sample ranks do not look at the token at a level', X + 'Dcs/ExternalDcs.cs', '        ExtDcsOptions o = c.O;\n        o.Cancellation.ThrowIfCancellationRequested();', '        ExtDcsOptions o = c.O;', F_CANCEL)
m('X10', 'a naming task does not look at the token', X + 'Dcs/SampleNamer.cs', '            owner._o.Cancellation.ThrowIfCancellationRequested();\n            Scans++;', '            Scans++;', F_CANCEL)
m('X11', 'the merge of the runs does not look at the token', X + 'Dcs/SampleNamer.cs', '            _o.Cancellation.ThrowIfCancellationRequested();\n            long end = Math.Min(s, start + windowSlots);', '            long end = Math.Min(s, start + windowSlots);', F_CANCEL)
m('X12', 'the base case of the ranks does not look at the token', X + 'Dcs/ExternalDcs.cs', '            o.Cancellation.ThrowIfCancellationRequested();\n            int len = (int)Math.Min(chunkSlots, slots - start);', '            int len = (int)Math.Min(chunkSlots, slots - start);', F_CANCEL)
m('X13', 'the sorts of the levels below do not get the token', X + 'Dcs/ExternalDcs.cs', '                    Trace = o.Trace,\n                    Cancellation = o.Cancellation,\n                };\n                _ = BucketSorter.Run', '                    Trace = o.Trace,\n                };\n                _ = BucketSorter.Run', F_CANCEL)
m('X14', 'the inversion of the ranks does not get the token', X + 'Dcs/ExternalDcs.cs', '            Files = o.Files ?? new MappedFileOptions(),\n            Cancellation = o.Cancellation,\n        };', '            Files = o.Files ?? new MappedFileOptions(),\n        };', F_CANCEL)
m('X15', 'the distribution does not look at the token before a block of its source', X + 'Dist.cs', '            cancellation.ThrowIfCancellationRequested();\n            int take = (int)Math.Min(readEntries, sourceEntries - first);', '            int take = (int)Math.Min(readEntries, sourceEntries - first);', F_CANCEL)
m('X16', 'the distribution does not look at the token before a chunk', X + 'Dist.cs', '            options.Cancellation.ThrowIfCancellationRequested();\n            long startSlot = chunk * chunkEntries;', '            long startSlot = chunk * chunkEntries;', F_CANCEL)
m('X17', 'B1 of PH4 does not look at the token', X + 'Lcp/LcpBuild.cs', '            _o.Cancellation.ThrowIfCancellationRequested();\n            int take = (int)Math.Min(readEntries, n + 1 - first);', '            int take = (int)Math.Min(readEntries, n + 1 - first);', F_CANCEL)
m('X18', 'B2 of PH4 does not look at the token before a chunk', X + 'Lcp/LcpBuild.cs', '            _o.Cancellation.ThrowIfCancellationRequested();\n            long c = Interlocked.Increment(ref _nextChunk) - 1;', '            long c = Interlocked.Increment(ref _nextChunk) - 1;', F_CANCEL)
m('X19', 'B2 of PH4 does not look at the token between the blocks of a chunk', X + 'Lcp/LcpBuild.cs', '                    _o.Cancellation.ThrowIfCancellationRequested();\n                    for (int i = 0; i < got; i++)\n                    {\n                        PhiTuple t = read[i];', '                    for (int i = 0; i < got; i++)\n                    {\n                        PhiTuple t = read[i];', F_CANCEL)
m('X20', 'B3 of PH4 does not look at the token before a chunk', X + 'Lcp/LcpBuild.cs', '                    _o.Cancellation.ThrowIfCancellationRequested();\n                    int length = (int)_g.RankChunkLength(c);', '                    int length = (int)_g.RankChunkLength(c);', F_CANCEL)
m('X21', 'B3 of PH4 does not look at the token between the blocks of a chunk', X + 'Lcp/LcpBuild.cs', '                            _o.Cancellation.ThrowIfCancellationRequested();\n                            for (int i = 0; i < got; i++)\n                            {\n                                RankTuple t = read[i];', '                            for (int i = 0; i < got; i++)\n                            {\n                                RankTuple t = read[i];', F_CANCEL)
m('X22', 'PH4 does not hand the token to its three steps', X + 'LcpChildBuilder.cs', '                Trace = options.Trace,\n                Cancellation = options.Cancellation,\n            };\n            var childOptions', '                Trace = options.Trace,\n            };\n            var childOptions', F_CANCEL)
m('X31', 'the production path of PH4 does not pass the token on (the defect that the latency measurement found)', X + 'Sesa/SectionLcpChildBuilder.cs', '                Place = place,\n                Cancellation = options.Cancellation,\n            };', '                Place = place,\n            };', F_CANCEL)
m('X23', 'the BWT pass does not look at the token', X + 'Ph6/BwtPass.cs', '                        options.Cancellation.ThrowIfCancellationRequested();\n                        int take', '                        int take', F_CANCEL)
m('X24', 'the PSI pass does not look at the token', X + 'Ph6/PsiStream.cs', '                    options.Cancellation.ThrowIfCancellationRequested();\n                    int take', '                    int take', F_CANCEL)
m('X25', 'the RMQ writer does not look at the token', X + 'Sesa/RmqWriter.cs', '            cancellation.ThrowIfCancellationRequested();\n            int take', '            int take', F_CANCEL)
m('X26', 'the checksum pass does not look at the token', X + 'Sesa/SesaChecksums.cs', '                    cancellation.ThrowIfCancellationRequested();\n                    long take', '                    long take', F_CANCEL)
m('X27', 'PH1 does not begin by looking at the token', X + 'Sa/SaBuilder.cs', '            options.Cancellation.ThrowIfCancellationRequested();\n            options.Progress?.Invoke(EsaBuildPhase.SampleRanks, 0);', '            options.Progress?.Invoke(EsaBuildPhase.SampleRanks, 0);', F_CANCEL)
m('X28', 'PH2 / PH3 do not begin by looking at the token', X + 'Sa/SaBuilder.cs', '            options.Cancellation.ThrowIfCancellationRequested();\n            options.Progress?.Invoke(EsaBuildPhase.SuffixArray, 0);', '            options.Progress?.Invoke(EsaBuildPhase.SuffixArray, 0);', F_CANCEL)
m('X29', 'the sort of PH2 / PH3 does not get the token', X + 'Sa/SaBuilder.cs', '                    Trace = options.Trace,\n                    Cancellation = options.Cancellation,\n                }, section is null', '                    Trace = options.Trace,\n                }, section is null', F_CANCEL)
m('X30', 'the sample ranks of PH1 do not get the token', X + 'Sa/SaBuilder.cs', '                Trace = options.Trace,\n                Cancellation = options.Cancellation,\n            });\n            long rankBytes', '                Trace = options.Trace,\n            });\n            long rankBytes', F_CANCEL)
# ---------------------------------------------------------------- the file that the build holds
O = 'External/MappedOutputFile.cs'
m('H01', 'WriteAt does not count the bytes', O, '        counters?.AddWrite(bytes.Length);', '', '(' + T + 'External.CountersTests|' + T + 'External.MappedOutputFileTests)')
m('H02', 'FlushToDisk does not count the flush', O, '        RandomAccess.FlushToDisk((_held ?? throw new InvalidOperationException($"{Path} was not created with its handle held")).SafeFileHandle);\n        counters?.AddFlush();', '        RandomAccess.FlushToDisk((_held ?? throw new InvalidOperationException($"{Path} was not created with its handle held")).SafeFileHandle);', '(' + T + 'External.CountersTests|' + T + 'External.MappedOutputFileTests|' + T + 'External.SesaFailureTests)')
m('H03', 'Complete does not force a held file to storage', O, '        if (_held is not null)\n        {\n            RandomAccess.FlushToDisk(_held.SafeFileHandle);\n        }', '        if (_held is not null)\n        {\n        }', '(' + T + 'External.MappedOutputFileTests|' + T + 'External.CountersTests)')
m('H04', 'a held file grown by Grow is mapped by path, not through the handle', O, 'if (_held is not null) return MapOf(_held);\n        return MemoryMappedFile.CreateFromFile(Path', 'return MemoryMappedFile.CreateFromFile(Path', '(' + T + 'External.MappedOutputFileTests|' + T + 'External.Reservation1b9dTests|' + T + 'External.FullDisk1b9dTests|' + T + 'Builder.BuildLockTests)')
m('H05', 'ReleaseMapping leaves the mapping', O, '            _unmapped = true;\n            _map?.Dispose();\n            _map = null;', '            _unmapped = true;', '(' + T + 'External.MappedOutputFileTests|' + T + 'Builder.BuildLockTests)')
m('H06', 'a held file is not closed with the container', O, '        _map?.Dispose();\n        _held?.Dispose();\n    }', '        _map?.Dispose();\n    }', '(' + T + 'External.SesaFailureTests|' + T + 'Builder.BuildLockTests)')

bad = []
for x in M:
    src = open(ROOT + '/' + x['file']).read()
    if src.count(x['old']) != 1:
        bad.append((x['id'], src.count(x['old'])))
json.dump(M, open(OUT, 'w'), indent=1)
ids = [x['id'] for x in M]
assert len(ids) == len(set(ids)), 'duplicate ids'
print(f'{len(M)} mutants' + (f'; PATTERN PROBLEMS: {bad}' if bad else '; every pattern occurs exactly once'))
