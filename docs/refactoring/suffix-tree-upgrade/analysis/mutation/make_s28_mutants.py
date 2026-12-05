#!/usr/bin/env python3
"""The hand-made mutants of work package S2.8 (prefix s28_): single-site changes of the linear structure pass: the stages and their order (`StructurePass`), the bitmap and its limit, the order check of the suffix array, the RMQ levels (moved code), the distribution of the suffix array into
   scratch (`StructureLcpStage`: the chunks, the buffers, the tuples, Kasai's scan with the carry, the PSI chain, the comparison by rank), the child-table scan at 64 bits with its spilling stack (`StructureChildCheck`), the 12 / 14 byte tuples and the cut of the keys (`StructureTuples`), the limit
   of the level (`IndexLimits.MaxStructureLevel`) and the wiring of the container into the pass (`SesaVerifier.CheckStructure`). Every `long` to `int` narrowing is a mutant (it is killed by a value above 2^31 or by a lint). A boundary-only mutant has a test that passes the guard at exactly the limit
   without allocating. Writes s28_listed.json (the list that run_s25b_mutants.py runs) and checks that every `old` text occurs exactly once in its file.
   usage: make_s28_mutants.py <repo root> <out.json>"""
import json, sys

ROOT = sys.argv[1]
OUT = sys.argv[2]
S = 'src/SuffixTree/Algorithms/SuffixTree.Esa/'
T = 'FullyQualifiedName~SuffixTree.Esa.Tests.'
F_PASS = ('(' + T + 'External.Structure|' + T + 'Large.StructureGeneratedTests|' + T + 'Large.FullPassSelfTests|' + T + 'External.SesaVerifierTests|' + T + 'External.SesaWidth5StructureTests|'
          + T + 'External.SesaReaderIsolationTests|' + T + 'External.SesaRmqValuesTests|' + T + 'Api.IndexLimitsTests)'
          '&FullyQualifiedName!~StructureBenchContainersTests')
STAGE2 = ('(' + T + 'External.Sesa|' + T + 'External.Structure|' + T + 'Contract.|' + T + 'Navigation.|' + T + 'Facade.OpenIndexTests|' + T + 'Facade.FacadeInt32LimitTests|' + T + 'Views.|' + T + 'Api.|' + T + 'Large.Structure|' + T + 'Large.Sesa5|' + T + 'Large.SparseContainerTests|' + T + 'Tree.)'
          '&FullyQualifiedName!~Facade.FacadeDisposeRaceTests&FullyQualifiedName!~Exhaustive&FullyQualifiedName!~SesaReaderCostTests&FullyQualifiedName!~SesaResume')
STAGE3 = '(' + T + 'Large.StructureShellLargeTests|' + T + 'Large.LargeRedTests|' + T + 'Large.FullPassShellLargeTests)'
M = []
# the mutants that only a text above 2^31 or 2^32 symbols can show go to stage 3 at once (their stage 2 is a quick class that cannot kill them)
LARGE_ONLY = set()
QUICK = '(' + T + 'Api.IndexLimitsTests)'


def m(id_, desc, file, old, new, filt=F_PASS):
    M.append({'id': 's28_' + id_, 'desc': desc, 'file': S + file, 'old': old, 'new': new, 'filter': filt, 'stage2': QUICK if id_ in LARGE_ONLY else STAGE2, 'stage3': STAGE3})


SP = 'External/Sesa/StructurePass.cs'
# ---- the limit, the stages and their order
m('P01', 'the bitmap refuses a text of exactly MaxStructureLevel symbols', SP, 'if (symbols > IndexLimits.MaxStructureLevel)', 'if (symbols >= IndexLimits.MaxStructureLevel)')
m('P02', 'the bitmap is one word short for a text of 64 k - 1 symbols', SP, 'return checked((int)((symbols + 1 + 63) >> 6));', 'return checked((int)((symbols + 63) >> 6));')
m('P03', 'the bitmap is one word too long', SP, 'return checked((int)((symbols + 1 + 63) >> 6));', 'return checked((int)((symbols + 1 + 64) >> 6));')
m('P04', 'the text stage is skipped', SP, '        CheckText(input);\n        if (n > 0)', '        if (n > 0)')
m('P05', 'the order stage of the suffix array is skipped', SP, '            CheckSuffixArray(input, bits, ref saScans);\n', '')
m('P06', 'the LCP / PSI stage is skipped', SP, '                buffers += StructureLcpStage.Run(input, scratch, counters, ref saScans);\n', '')
m('P07', 'the RMQ stage is skipped', SP, '                CheckRmqValues(input);\n', '')
m('P08', 'the bitmap is not cleared before the child scan uses it as the written cells', SP, '                Array.Clear(bits);\n', '')
m('P09', 'the child stage is skipped', SP, '                buffers += StructureChildCheck.Run(input, bits, scratch);\n', '')
m('P10', 'BUILD_INFO is not checked', SP, '        CheckBuildInfo(input);\n        return', '        return')
m('P11', 'a text of one symbol is the empty text', SP, '        if (n > 0)\n        {\n            var bits', '        if (n > 1)\n        {\n            var bits')
m('P12', 'the empty text has no check of its own', SP, '            CheckEmpty(input);\n', '')
m('P13', 'the suffix array of the empty text may start with anything', SP, 'if (input.Sa.Get(0) != 0) throw new InvalidDataException("the suffix array of an empty text', 'if (input.Sa.Get(0) > 1) throw new InvalidDataException("the suffix array of an empty text')
m('P14', 'the PSI of the empty text is not checked', SP, 'if (input.HasPsi && (input.Psi.Get(0) != 0 || input.PsiPrimaryRow != 0))', 'if (input.HasPsi && (input.Psi.Get(0) != 0 && input.PsiPrimaryRow != 0))')
m('P15', 'the child table of the empty text is not checked', SP, 'if (input.Child.Get(0) != 0) throw new InvalidDataException("the child table of an empty text', 'if (input.Child.Get(0) == 99) throw new InvalidDataException("the child table of an empty text')
m('P16', 'the SA-scan counter is not counted by the order stage', SP, '        long steps = 0;\n        long previous = n;\n        saScans++;', '        long steps = 0;\n        long previous = n;')
# ---- the text stage
m('P17', 'a symbol equal to sigma is accepted', SP, 'if (s >= sigma) throw new InvalidDataException($"the text holds the symbol', 'if (s > sigma) throw new InvalidDataException($"the text holds the symbol')
m('P18', 'the symbols are not counted', SP, '                seen[s]++;\n', '')
m('P19', 'a letter that does not occur is accepted', SP, 'if (seen[s] == 0) throw new InvalidDataException($"the letter', 'if (seen[s] < 0) throw new InvalidDataException($"the letter')
m('P20', 'the recount is compared with the counts of the container only when they differ by more than one', SP, 'counts[s] != (ulong)seen[s])', 'counts[s] > (ulong)seen[s] + 1)')
m('P21', 'the hash is compared with the hash that was just computed', SP, '!sha.GetHashAndReset().AsSpan().SequenceEqual(input.TextSha256)', '!sha.GetHashAndReset().AsSpan().SequenceEqual(sha.GetHashAndReset())')
m('P22', 'the letters of the hash are the symbols', SP, 'block[k] = (byte)input.Letters[s];', 'block[k] = s;')
m('P23', 'the block of the text is read one symbol short', SP, 'int take = checked((int)Math.Min(block.Length, n - at));', 'int take = checked((int)Math.Min(block.Length, n - at - 1));')
# ---- BUILD_INFO
m('P24', 'BUILD_INFO may have any line count', SP, 'if (payload.AsSpan().Count((byte)\'\\n\') != input.BuildInfoLines)', 'if (payload.AsSpan().Count((byte)\'\\n\') > input.BuildInfoLines)')
m('P25', 'BUILD_INFO may be any bytes', SP, 'if (!System.Text.Unicode.Utf8.IsValid(payload))', 'if (payload.Length < 0)')
# ---- the suffix array: permutation and order
m('P26', 'SA[0] may be anything', SP, 'if (first != (ulong)n) throw', 'if (first > (ulong)n) throw')
m('P27', 'LCP[0] and LCP[1] are both free when one is zero', SP, 'if (lcp[0L] != 0 || lcp[1L] != 0) throw', 'if (lcp[0L] != 0 && lcp[1L] != 0) throw')
m('P28', 'the empty suffix is not marked in the bitmap', SP, '        bits[n >> 6] |= StructureTuples.Bit(n);\n', '')
m('P29', 'an entry equal to n at a rank above 0 is a position', SP, 'if (stored >= (ulong)n) throw new InvalidDataException($"SA[{r}] is {stored}', 'if (stored > (ulong)n) throw new InvalidDataException($"SA[{r}] is {stored}')
m('P30', 'a repeated position is accepted', SP, 'if ((word & mask) != 0) throw new InvalidDataException($"the position {b} occurs twice', 'if ((word & mask) == 7) throw new InvalidDataException($"the position {b} occurs twice')
m('P31', 'the position is not marked after the check', SP, '            word |= mask;\n            long l = cursor.Get(r);', '            long l = cursor.Get(r);')
m('P32', 'an LCP value equal to the length of the shorter suffix plus one is accepted', SP, 'l > n - (previous == n ? 0 : Math.Max(previous, b)))', 'l > n - (previous == n ? 0 : Math.Max(previous, b)) + 1)')
m('P33', 'the LCP bound uses the smaller position', SP, 'l > n - (previous == n ? 0 : Math.Max(previous, b)))', 'l > n - (previous == n ? 0 : Math.Min(previous, b)))')
m('P34', 'a negative LCP value is accepted', SP, 'if (l < 0 || l > n - (previous == n', 'if (l > n - (previous == n')
m('P35', 'the first suffix may share symbols with the empty suffix', SP, '                if (l != 0) throw new InvalidDataException($"LCP[{r}] is {l}: the empty suffix', '                if (l > 3) throw new InvalidDataException($"LCP[{r}] is {l}: the empty suffix')
m('P36', 'equal suffixes in the wrong order are accepted', SP, '.CompareSuffixes(previous, b, l, ref steps, out long m) >= 0 || m != l)', '.CompareSuffixes(previous, b, l, ref steps, out long m) > 0 || m != l)')
m('P37', 'the order check does not compare the common length', SP, '.CompareSuffixes(previous, b, l, ref steps, out long m) >= 0 || m != l)', '.CompareSuffixes(previous, b, l, ref steps, out long m) >= 0)')
m('P38', 'the previous position is not kept', SP, '            previous = b;\n        }\n    }\n\n    // ---------------------------------------------------------------- the RMQ levels', '        }\n    }\n\n    // ---------------------------------------------------------------- the RMQ levels')
m('P39', 'the suffix array is read from rank 2', SP, '        for (long r = 1; r <= n; r++)\n        {\n            ulong stored = sa.Get(r);', '        for (long r = 2; r <= n; r++)\n        {\n            ulong stored = sa.Get(r);')
m('P40', 'the last rank of the suffix array is not read', SP, '        for (long r = 1; r <= n; r++)\n        {\n            ulong stored = sa.Get(r);', '        for (long r = 1; r < n; r++)\n        {\n            ulong stored = sa.Get(r);')
# ---- the RMQ levels (the moved code)
m('P41', 'a level has one block too few', SP, 'long hereCount = (belowCount + fanout - 1) / fanout;', 'long hereCount = (belowCount + fanout - 2) / fanout;', '(' + T + 'External.SesaRmqValuesTests|' + T + 'Large.StructureGeneratedTests|' + T + 'External.StructureDamageCorpusTests)')
m('P42', 'a raised entry of a level is accepted', SP, 'if (stored != min)\n                    throw new InvalidDataException($"the RMQ section holds', 'if (stored < min)\n                    throw new InvalidDataException($"the RMQ section holds', '(' + T + 'External.SesaRmqValuesTests|' + T + 'Large.StructureGeneratedTests)')
m('P43', 'a lowered entry of a level is accepted', SP, 'if (stored != min)\n                    throw new InvalidDataException($"the RMQ section holds', 'if (stored > min)\n                    throw new InvalidDataException($"the RMQ section holds', '(' + T + 'External.SesaRmqValuesTests|' + T + 'Large.StructureGeneratedTests)')
m('P44', 'the upper levels compare against the LCP array', SP, 'long value = below < 0 ? lcp[j] : levels(below + j);', 'long value = lcp[j];', '(' + T + 'External.SesaRmqValuesTests|' + T + 'Large.StructureGeneratedTests)')
m('P45', 'the last block of a level is cut one entry short', SP, 'long end = Math.Min(belowCount, (b + 1) * fanout);', 'long end = Math.Min(belowCount, (b + 1) * fanout) - (b == hereCount - 1 ? 1 : 0);', '(' + T + 'External.SesaRmqValuesTests|' + T + 'Large.StructureGeneratedTests)')
m('P46', 'the pyramid stops one level early', SP, '        while (belowCount > 1)\n        {\n            long hereCount', '        while (belowCount > 2)\n        {\n            long hereCount', '(' + T + 'External.SesaRmqValuesTests|' + T + 'Large.StructureGeneratedTests)')

LS = 'External/Sesa/StructureLcpStage.cs'
# ---- the tuple, the chunks and the buffers
m('L01', 'the narrow tuple is used one symbol too long', LS, 'internal static bool UsesWideTuple(long symbols) => symbols > PassTuple4.MaxText || SesaVerifierTuning.WideTuple;', 'internal static bool UsesWideTuple(long symbols) => symbols >= PassTuple4.MaxText || SesaVerifierTuning.WideTuple;')
m('L02', 'the wide tuple is used only when forced', LS, 'internal static bool UsesWideTuple(long symbols) => symbols > PassTuple4.MaxText || SesaVerifierTuning.WideTuple;', 'internal static bool UsesWideTuple(long symbols) => SesaVerifierTuning.WideTuple;')
m('L03', 'the wide tuple is used for every text', LS, 'internal static bool UsesWideTuple(long symbols) => symbols > PassTuple4.MaxText || SesaVerifierTuning.WideTuple;', 'internal static bool UsesWideTuple(long symbols) => true;')
m('L04', 'the chunk is one position longer than the text', LS, 'long chunk = Math.Max(1, Math.Min(n, SesaVerifierTuning.ChunkSymbols));', 'long chunk = Math.Max(1, Math.Min(n + 1, SesaVerifierTuning.ChunkSymbols));')
m('L05', 'the chunks of the text are rounded down', LS, 'long textChunks = (n + chunk - 1) / chunk;', 'long textChunks = n / chunk;')
m('L06', 'the chunks of the ranks are those of the positions', LS, 'long rankChunks = (n + chunk) / chunk; // ceil((n + 1) / chunk)', 'long rankChunks = (n + chunk - 1) / chunk; // ceil((n + 1) / chunk)')
m('L07', 'the write buffer of a chunk is never smaller than the tuning', LS, 'Math.Min(SesaVerifierTuning.TupleBufferBytes, (chunk + 1) * tupleBytes)', 'Math.Max(SesaVerifierTuning.TupleBufferBytes, (chunk + 1) * tupleBytes)')
m('L08', 'the slots hold one position too few', LS, 'var slots = new TTuple[checked((int)Math.Min(chunk, n + 1))];', 'var slots = new TTuple[checked((int)Math.Min(chunk, n))];')
m('L09', 'the PSI of the empty suffix is not checked', LS, 'if (input.HasPsi && input.Psi.Get(0) != 0) throw', 'if (input.HasPsi && input.Psi.Get(0) > 1) throw')
m('L10', 'the scans of the suffix array are not counted by the distribution', LS, '        saScans++;\n        Distribute(input.Sa, n, map, chunk, phiWriter);', '        Distribute(input.Sa, n, map, chunk, phiWriter);')
m('L50', 'the files are always made, whatever the size of the chunks', LS, 'bool needsFiles = Math.Min(chunk, n) >= Math.Max(1, bufferBytes / tupleBytes);', 'bool needsFiles = true;')
m('L51', 'the files are never made, even when a chunk fills its buffer', LS, 'bool needsFiles = Math.Min(chunk, n) >= Math.Max(1, bufferBytes / tupleBytes);', 'bool needsFiles = false;')
m('L52', 'the files are made only for a chunk longer than the buffer (a chunk that fills it exactly is written)', LS, 'bool needsFiles = Math.Min(chunk, n) >= Math.Max(1, bufferBytes / tupleBytes);', 'bool needsFiles = Math.Min(chunk, n) > Math.Max(1, bufferBytes / tupleBytes);')
m('L53', 'the buffer of a chunk holds the chunk and no more than the chunk', LS, 'Math.Min(SesaVerifierTuning.TupleBufferBytes, (chunk + 1) * tupleBytes)', 'Math.Min(SesaVerifierTuning.TupleBufferBytes, chunk * tupleBytes)')
m('L11', 'the second step is not announced to the hook', LS, '        SesaVerifierTuning.Trace?.Invoke("b2");\n', '')
# ---- B1: the distribution
m('L12', 'the distribution starts with the wrong predecessor', LS, '        long previous = n; // SA[0], the empty suffix\n        for (long r = 1; r <= n; r++)', '        long previous = 0; // SA[0], the empty suffix\n        for (long r = 1; r <= n; r++)')
m('L13', 'the predecessor is not advanced', LS, '            previous = p;\n        }\n    }\n\n    /// <summary>B2:', '        }\n    }\n\n    /// <summary>B2:')
m('L14', 'the place of a position in its chunk is the position', LS, 'writer.Add(c, TTuple.Make(checked((uint)(p - (c * chunk))), (ulong)previous, (ulong)r));', 'writer.Add(c, TTuple.Make(checked((uint)(p % chunk)), (ulong)previous, (ulong)r + 1));')
m('L15', 'the rank of the tuple is the predecessor', LS, 'writer.Add(c, TTuple.Make(checked((uint)(p - (c * chunk))), (ulong)previous, (ulong)r));', 'writer.Add(c, TTuple.Make(checked((uint)(p - (c * chunk))), (ulong)r, (ulong)previous));')
# ---- B2: the scan in text order
m('L16', 'a chunk file is not removed once it is in memory', LS, '            spool.Delete(c); // the chunk is in memory now: its file is scratch no more\n', '')
m('L17', 'the count of the tuples of a chunk is not checked', LS, 'if (written != length) throw new InvalidDataException($"text chunk', 'if (written > length) throw new InvalidDataException($"text chunk')
m('L18', 'the pending tuples of a chunk are not read', LS, '            written += Scatter(phiWriter.PendingSpan(c), slots, length, seen, c);\n', '')
m('L19', 'the seen bits of a chunk are not cleared', LS, '            Array.Clear(seen, 0, (length + 63) >> 6);\n            long written = 0;\n            using (DistReader<TTuple> reader = spool.OpenReader(c))', '            long written = 0;\n            using (DistReader<TTuple> reader = spool.OpenReader(c))')
m('L20', 'the prefetch reaches one slot too far', LS, 'if (k + PrefetchDistance < length) text.Prefetch', 'if (k + PrefetchDistance <= length) text.Prefetch')
m('L21', 'a position whose predecessor is the empty suffix compares from scratch', LS, '                if (f == n)\n                {\n                    h = 0;', '                if (f == n + 1)\n                {\n                    h = 0;')
m('L22', 'the carry is trusted from 64 symbols on without the check', LS, '                else if (carry <= VerifiedCarry)\n', '                else if (carry <= VerifiedCarry + 1)\n')
m('L23', 'the carry is never trusted', LS, '                else if (carry <= VerifiedCarry)\n', '                else if (carry <= long.MaxValue)\n')
m('L24', 'the check of the carried prefix accepts one symbol less', LS, 'if (text.Lce(p, f, VerifiedCarry, ref steps) < VerifiedCarry) throw', 'if (text.Lce(p, f, VerifiedCarry, ref steps) < VerifiedCarry - 1) throw')
m('L25', 'the carry is not added to the common prefix', LS, 'h = carry + text.Lce(p + carry, f + carry, long.MaxValue, ref steps);', 'h = text.Lce(p + carry, f + carry, long.MaxValue, ref steps);')
m('L26', 'the carry is the whole common prefix', LS, 'carry = h > 0 ? h - 1 : 0;', 'carry = h;')
m('L27', 'the carry of an empty prefix is negative', LS, 'carry = h > 0 ? h - 1 : 0;', 'carry = h - 1;')
m('L28', 'the primary row of PSI is not checked', LS, 'if (input.HasPsi && input.PsiPrimaryRow != r) throw', 'if (input.HasPsi && input.PsiPrimaryRow > r) throw')
m('L29', 'the first position emits its result too', LS, '                if (p == 0)\n                {', '                if (p < 0)\n                {')
m('L30', 'the result of a position is emitted with its own rank as the next rank', LS, 'Emit(rankWriter, map, chunk, previousRank, previousLcp, r);', 'Emit(rankWriter, map, chunk, previousRank, previousLcp, previousRank);')
m('L31', 'the result is emitted with the LCP of the next position', LS, 'Emit(rankWriter, map, chunk, previousRank, previousLcp, r);', 'Emit(rankWriter, map, chunk, previousRank, h, r);')
m('L32', 'the previous rank is not kept', LS, '                previousRank = r;\n                previousLcp = h;', '                previousLcp = h;')
m('L33', 'the successor of the last suffix is not the empty suffix', LS, '        Emit(rankWriter, map, chunk, previousRank, previousLcp, 0); // the successor', '        Emit(rankWriter, map, chunk, previousRank, previousLcp, 1); // the successor')
# ---- B3: the comparison by rank
m('L34', 'rank 0 may be claimed by a tuple', LS, '            if (c == 0) seen[0] = 1; // the empty suffix', '            if (c < 0) seen[0] = 1; // the empty suffix')
m('L35', 'the first chunk of ranks expects as many tuples as it has places', LS, 'long expected = c == 0 ? length - 1 : length;', 'long expected = length;')
m('L36', 'the count of the tuples of a rank chunk is not checked', LS, 'if (written != expected) throw new InvalidDataException($"rank chunk', 'if (written > expected + length) throw new InvalidDataException($"rank chunk')
m('L37', 'the rank chunk is not removed once it is in memory', LS, '            spool.Delete(c);\n            for (int j', '            for (int j')
m('L38', 'the rank 0 is compared too', LS, 'for (int j = c == 0 ? 1 : 0; j < length; j++)', 'for (int j = 0; j < length; j++)')
m('L39', 'the last rank of a chunk is not compared', LS, 'for (int j = c == 0 ? 1 : 0; j < length; j++)', 'for (int j = c == 0 ? 1 : 0; j < length - 1; j++)')
m('L40', 'a stored LCP value that differs is accepted when it is lower', LS, 'if (stored != h) throw new InvalidDataException($"LCP[{r}] is {stored}, but the suffixes at ranks', 'if (stored > h) throw new InvalidDataException($"LCP[{r}] is {stored}, but the suffixes at ranks')
m('L41', 'a stored LCP value that differs is accepted when it is higher', LS, 'if (stored != h) throw new InvalidDataException($"LCP[{r}] is {stored}, but the suffixes at ranks', 'if (stored < h) throw new InvalidDataException($"LCP[{r}] is {stored}, but the suffixes at ranks')
m('L42', 'the PSI array is not compared', LS, '                if (!input.HasPsi) continue;\n', '                continue;\n')
m('L43', 'the PSI array is compared when the container has none', LS, '                if (!input.HasPsi) continue;\n', '')
m('L44', 'the PSI entry is compared with the LCP value', LS, 'if (psi != slots[j].B) throw', 'if (psi != slots[j].A) throw')
m('L45', 'the stored LCP is read from the rank before', LS, '                long stored = cursor.Get(r);', '                long stored = cursor.Get(Math.Max(0, r - 1));')
# ---- the scatter
m('L46', 'a place equal to the length of the chunk is accepted', LS, 'if (low >= (ulong)length) throw', 'if (low > (ulong)length) throw')
m('L47', 'a place written twice is accepted', LS, 'if ((word & bit) != 0) throw new InvalidDataException($"the place {low} of chunk', 'if ((word & bit) == 3) throw new InvalidDataException($"the place {low} of chunk')
m('L48', 'the place is not marked written', LS, '            word |= bit;\n            slots[low] = t;', '            slots[low] = t;')
m('L49', 'the tuple is not stored', LS, '            word |= bit;\n            slots[low] = t;', '            word |= bit;')

SC = 'External/Sesa/StructureChildCheck.cs'
# ---- the child table and the statistics
m('C01', 'the stack has room for one frame', SC, 'new FrameStack(capacity, spillDirectory)', 'new FrameStack(1, spillDirectory)')
m('C02', 'the cells in use are not counted', SC, 'if (nonZero != sink.Writes) throw', 'if (nonZero > sink.Writes + 1000000) throw')
m('C03', 'a cell that is not zero but not defined is accepted', SC, 'if (cells.Get(i) != 0) total++;', 'if (cells.Get(i) > 1) total++;')
m('C04', 'the last cell is not counted', SC, 'for (long i = 0; i < count; i++)\n        {\n            if (cells.Get(i)', 'for (long i = 0; i < count - 1; i++)\n        {\n            if (cells.Get(i)')
m('C05', 'the node count lacks the root', SC, 'long nodeCount = 1 + sink.Internal + (n + 1L);', 'long nodeCount = sink.Internal + (n + 1L);')
m('C06', 'the node count lacks a leaf', SC, 'long nodeCount = 1 + sink.Internal + (n + 1L);', 'long nodeCount = 1 + sink.Internal + n;')
m('C07', 'the node count is not compared', SC, 'if (input.NodeCount != nodeCount) throw', 'if (input.NodeCount < 0) throw')
m('C08', 'LRS_DEPTH is not compared', SC, 'if (input.LrsDepth != sink.LrsDepth) throw', 'if (input.LrsDepth < 0) throw')
m('C09', 'LRS_RANK is not compared', SC, 'if (input.LrsRank != expectedRank) throw', 'if (input.LrsRank < -1) throw')
m('C10', 'a text without a repeat has the rank 0 as its longest repeat', SC, 'long expectedRank = sink.LrsDepth == 0 ? -1 : sink.LrsRank;', 'long expectedRank = sink.LrsDepth == 0 ? 0 : sink.LrsRank;')
m('C11', 'the root frame has depth 1', SC, 'stack.Push(new Frame(0, 0, -1, -1));', 'stack.Push(new Frame(1, 0, -1, -1));')
m('C12', 'a negative LCP value is not refused by the scan', SC, 'if (i <= n && cur < 0) throw', 'if (i <= n && cur < -1) throw')
m('C13', 'an interval is closed at an equal depth', SC, 'while (stack.Count > 0 && stack.Top.Ell > cur)', 'while (stack.Count > 0 && stack.Top.Ell >= cur)')
m('C14', 'the last-child flag compares with <=', SC, 'sink.Close(f.Ell, f.Lb, i - 1, f.First, stack.Count == 0 || cur < below);', 'sink.Close(f.Ell, f.Lb, i - 1, f.First, stack.Count == 0 || cur <= below);')
m('C15', 'the left bound of the parent is the left bound of the child', SC, '                left = f.Lb;\n            }\n            if (i > n) break;', '            }\n            if (i > n) break;')
m('C16', 'an interval is opened at an equal depth', SC, 'if (top.Ell < cur)\n            {\n                stack.Push(new Frame(cur, left, i, i));', 'if (top.Ell <= cur)\n            {\n                stack.Push(new Frame(cur, left, i, i));')
m('C17', 'the first l-index of a new interval is the rank before', SC, 'stack.Push(new Frame(cur, left, i, i));', 'stack.Push(new Frame(cur, left, i - 1, i));')
m('C18', 'the first l-index of the parent is never set', SC, 'else if (top.First < 0)\n            {\n                top.First = i;', 'else if (top.First < -1)\n            {\n                top.First = i;')
m('C19', 'the next l-index is linked from the first one', SC, 'sink.LIndex(top.Last, i);\n                top.Last = i;', 'sink.LIndex(top.First, i);\n                top.Last = i;')
m('C20', 'the last l-index is not kept', SC, 'sink.LIndex(top.Last, i);\n                top.Last = i;', 'sink.LIndex(top.Last, i);')
m('C21', 'the scan stops before the last rank', SC, 'for (long i = 1; i <= n + 1; i++)', 'for (long i = 1; i <= n; i++)')
m('C22', 'the sink skips a link at the first l-index (-1) only when it is zero', SC, '            if (previous < 0) return;\n            if (_tagged)', '            if (previous <= 0) return;\n            if (_tagged)')
m('C23', 'the link of the packed codec is expected for every l-index', SC, 'else if (k != previous + 1) Expect(previous, (ulong)k);', 'else Expect(previous, (ulong)k);')
m('C24', 'the link of the packed codec is not expected at all', SC, 'else if (k != previous + 1) Expect(previous, (ulong)k);', 'else if (k < 0) Expect(previous, (ulong)k);')
m('C25', 'the tagged next link is stored as a plain rank', SC, 'if (_tagged) Expect(previous, NextKind | (ulong)k);', 'if (_tagged) Expect(previous, (ulong)k);')
m('C26', 'the up and down pointers are exchanged', SC, 'Expect(lastChild ? lb : rb, _tagged ? kind | (ulong)first : (ulong)first);', 'Expect(lastChild ? rb : lb, _tagged ? kind | (ulong)first : (ulong)first);')
m('C27', 'the tagged kinds are exchanged', SC, 'ulong kind = lastChild ? DownKind : UpKind;', 'ulong kind = lastChild ? UpKind : DownKind;')
m('C28', 'the tagged pointer is stored as a plain rank', SC, 'Expect(lastChild ? lb : rb, _tagged ? kind | (ulong)first : (ulong)first);', 'Expect(lastChild ? lb : rb, (ulong)first);')
m('C29', 'the root is an internal node', SC, '            if (ell <= 0) return;\n            Internal++;', '            if (ell < 0) return;\n            Internal++;')
m('C30', 'the longest repeat is the last deepest interval', SC, '            if (ell > LrsDepth)\n            {', '            if (ell >= LrsDepth)\n            {')
m('C31', 'the rank of the longest repeat is the right bound', SC, '                LrsRank = lb;\n', '                LrsRank = rb;\n')
m('C32', 'a cell equal to n + 1 is a cell of the table', SC, 'if ((ulong)cell > (ulong)_n) throw new InvalidDataException($"the lcp-interval scan defines the cell', 'if ((ulong)cell > (ulong)_n + 1) throw new InvalidDataException($"the lcp-interval scan defines the cell')
m('C33', 'a cell that the scan defines twice is accepted', SC, 'if ((word & mask) != 0) throw new InvalidDataException($"the lcp-interval scan defines the child table cell', 'if ((word & mask) == 3) throw new InvalidDataException($"the lcp-interval scan defines the child table cell')
m('C34', 'a defined cell is not marked', SC, '            word |= mask;\n            Writes++;', '            Writes++;')
m('C35', 'a defined cell is not counted', SC, '            word |= mask;\n            Writes++;', '            word |= mask;')
m('C36', 'a cell that holds another value is accepted', SC, 'if (stored != value) throw new InvalidDataException($"the child table cell', 'if (stored > value + 1000000) throw new InvalidDataException($"the child table cell')
# ---- the spilling stack
m('C37', 'the stack spills a third of its frames', SC, '_half = capacity / 2;', '_half = capacity / 3;')
m('C38', 'the stack keeps the frames of the older half', SC, 'Array.Copy(_frames, _half, _frames, 0, _count - _half);', 'Array.Copy(_frames, 0, _frames, 0, _count - _half);')
m('C39', 'the spilled count does not grow', SC, '            _spilled += _half;\n', '')
m('C40', 'the frame bytes are 16', SC, 'private const int FrameBytes = 32;', 'private const int FrameBytes = 16;')
m('C41', 'the refill takes the whole spill', SC, 'int take = checked((int)Math.Min(_half, _spilled));', 'int take = checked((int)Math.Min(_half + 1, _spilled));')
m('C42', 'the refill reads from the start of the file', SC, '_file!.Seek((_spilled - take) * FrameBytes, SeekOrigin.Begin);', '_file!.Seek(0, SeekOrigin.Begin);')
m('C43', 'a pop that empties the memory does not refill', SC, 'if (_count == 0 && _spilled > 0) Refill();', 'if (_count < 0 && _spilled > 0) Refill();')
m('C44', 'the spill file is made in the system directory', SC, 'string path = Path.Combine(_directory.Path, "stack-" + Guid.NewGuid().ToString("N"));', 'string path = Path.Combine(Path.GetTempPath(), "stack-" + Guid.NewGuid().ToString("N"));')
m('C45', 'the peak of the stack is not kept', SC, '            if (_count > _peak) _peak = _count;\n', '')
# the stack is made for the text, not for the tuning (found by the harness of the package-end policy: 2^22 frames per opening, 134 MB for a text of two thousand symbols)
m('C46', 'the stack is made at the size of the tuning whatever the text', SC, 'int capacity = Math.Max(2, checked((int)Math.Min(SesaVerifierTuning.StackEntries, n + 1)));', 'int capacity = Math.Max(2, SesaVerifierTuning.StackEntries);')
m('C47', 'the stack of a text of n symbols has room for n - 1 frames (a^n spills)', SC, 'int capacity = Math.Max(2, checked((int)Math.Min(SesaVerifierTuning.StackEntries, n + 1)));', 'int capacity = Math.Max(2, checked((int)Math.Min(SesaVerifierTuning.StackEntries, n - 1)));')
m('C48', 'the stack of a text of n symbols has room for n frames (the most that a^n needs)', SC, 'int capacity = Math.Max(2, checked((int)Math.Min(SesaVerifierTuning.StackEntries, n + 1)));', 'int capacity = Math.Max(2, checked((int)Math.Min(SesaVerifierTuning.StackEntries, n)));')
m('C49', 'the stack takes the larger of the tuning and the text', SC, 'int capacity = Math.Max(2, checked((int)Math.Min(SesaVerifierTuning.StackEntries, n + 1)));', 'int capacity = Math.Max(2, checked((int)Math.Max(SesaVerifierTuning.StackEntries, n + 1)));')
m('C50', 'the stack may have room for one frame (a spill of half a frame)', SC, 'int capacity = Math.Max(2, checked((int)Math.Min(SesaVerifierTuning.StackEntries, n + 1)));', 'int capacity = Math.Max(1, checked((int)Math.Min(SesaVerifierTuning.StackEntries, n + 1)));')
m('C51', 'the capacity is narrowed without a check', SC, 'int capacity = Math.Max(2, checked((int)Math.Min(SesaVerifierTuning.StackEntries, n + 1)));', 'int capacity = Math.Max(2, (int)Math.Min(SesaVerifierTuning.StackEntries, n + 1));')

ST = 'External/Sesa/StructureTuples.cs'
# ---- the tuples and the cut of the keys
m('T01', 'the narrow tuple wraps a number above 2^32', ST, 'public static PassTuple4 Make(uint low, ulong a, ulong b) => new(low, checked((uint)a), checked((uint)b));', 'public static PassTuple4 Make(uint low, ulong a, ulong b) => new(low, unchecked((uint)a), unchecked((uint)b));')
m('T02', 'the wide tuple keeps 32 bits of its first number', ST, '_aHigh = checked((byte)(a >> 32));', '_aHigh = 0;')
m('T03', 'the wide tuple reads the high byte of the second number at bit 33', ST, 'public ulong B => _bLow | ((ulong)_bHigh << 32);', 'public ulong B => _bLow | ((ulong)_bHigh << 33);')
m('T04', 'the wide tuple reads the first number from the second high byte', ST, 'public ulong A => _aLow | ((ulong)_aHigh << 32);', 'public ulong A => _aLow | ((ulong)_bHigh << 32);')
m('T05', 'the keys up to 2^32 are cut by the multiplication up to 2^32 - 1', ST, '_small = largestKey <= uint.MaxValue;', '_small = largestKey < uint.MaxValue;')
m('T06', 'the keys above 2^32 are cut as 32-bit numbers', ST, '_small = largestKey <= uint.MaxValue;', '_small = true;', '(' + T + 'External.StructureTuplesTests)')
m('T07', 'the cut is the remainder', ST, 'key / _chunkLength;', 'key % _chunkLength;', '(' + T + 'External.StructureTuplesTests)')
m('T08', 'the bit of an index is masked to 5 bits', ST, 'internal static ulong Bit(long index) => 1UL << (int)(index & 63);', 'internal static ulong Bit(long index) => 1UL << (int)(index & 31);')
m('T09', 'the largest key must be positive', ST, 'ArgumentOutOfRangeException.ThrowIfNegative(largestKey);', 'ArgumentOutOfRangeException.ThrowIfNegative(largestKey - 1);', '(' + T + 'External.StructureTuplesTests)')
m('T10', 'the narrow tuple limit is the 5-byte limit', ST, 'internal static long MaxText => IndexLimits.MaxContainer4;', 'internal static long MaxText => IndexLimits.MaxContainer5;', '(' + T + 'External.StructureTuplesTests)')

IL = 'IndexLimits.cs'
m('I01', 'the limit of the level is 2^35', IL, 'public const long MaxStructureLevel = 1L << 36;', 'public const long MaxStructureLevel = 1L << 35;', '(' + T + 'Api.IndexLimitsTests|' + T + 'External.StructureLinearPassTests)')

V = 'External/Sesa/SesaVerifier.cs'
# ---- the wiring of the container
m('V01', 'the structure of a container of width 5 is read as 4-byte entries', V, 'file.Parsed.Header.PosWidth == 5 ? RunStructure<Pos40<TrustedAccess>>(file)', 'file.Parsed.Header.PosWidth == 55 ? RunStructure<Pos40<TrustedAccess>>(file)')
m('V02', 'the scratch directory of the options is ignored', V, 'WorkDirectory = file.Options.WorkDirectory,', 'WorkDirectory = null,')
m('V03', 'the report loses the scans of the suffix array', V, 'SaScans = result.SaScans, ScratchPeakBytes', 'SaScans = 0, ScratchPeakBytes')
m('V04', 'the report loses the peak of the scratch', V, 'ScratchPeakBytes = result.ScratchPeakBytes', 'ScratchPeakBytes = 0')
m('V05', 'the PSI view is made even when the container has none (the section is the SA)', V, 'Psi = ps.Psi is { } psi ? Positions<TPos>(file.Data + psi.Offset, rows) : default,', 'Psi = ps.Psi is { } psi ? Positions<TPos>(file.Data + ps.Sa.Offset, rows) : default,')
m('V06', 'the primary row of PSI is not passed', V, 'PsiPrimaryRow = ps.Psi?.Param0 ?? 0,', 'PsiPrimaryRow = 0,')
m('V07', 'BUILD_INFO is not passed', V, 'BuildInfo = ps.Info is { } info ? file.Payload(info).ToArray() : null,', 'BuildInfo = null,')
m('V08', 'the line count of BUILD_INFO is not passed', V, 'BuildInfoLines = ps.Info?.Count ?? 0,', 'BuildInfoLines = long.MaxValue,')
m('V09', 'the RMQ levels are not passed', V, 'RmqEntry = levels is { } v ? index => v[index] : null,', 'RmqEntry = null,')
m('V10', 'the child table is read as tagged for every container', V, 'ChildTagged = ps.Child.Codec == SesaFormat.ChildCodecTagged,', 'ChildTagged = true,')
m('V11', 'the fanout of the RMQ section is not passed', V, 'RmqFanout = rmq.Fanout,', 'RmqFanout = 32,')
m('V12', 'the statistics of the header are not passed (the node count)', V, 'NodeCount = ps.Header.NodeCount,', 'NodeCount = ps.Header.NodeCount + 1,')

ids = [x['id'] for x in M]
assert len(ids) == len(set(ids)), 'duplicate ids'
bad = []
for x in M:
    text = open(ROOT + '/' + x['file']).read()
    if text.count(x['old']) != 1:
        bad.append((x['id'], text.count(x['old'])))
    if x['old'] == x['new']:
        bad.append((x['id'], 'old == new'))
if bad:
    sys.exit('old text not unique: %s' % bad)
json.dump(M, open(OUT, 'w'), indent=1)
print('%d mutants written to %s' % (len(M), OUT))
