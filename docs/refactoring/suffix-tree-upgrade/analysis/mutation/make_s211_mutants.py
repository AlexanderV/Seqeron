#!/usr/bin/env python3
"""The hand-made mutants of work package S2.11 (prefix s211_): single-site changes of the FASTA reader (every state transition, the terminator rules, the byte order mark, the map and the policy tests, the block-border handling, the limit of the name), of the statistics and the packer
   of the passes over an input that is not a file of bytes (`LetterStats`, `BlockPacker`), of the sources of PH0 (the spool of a stream: its one read, its deletion, its place on the ledger; the table of a FASTA file; the refusals by name), of the writer of the record table
   (`DocMapTable`), of the reader and the verifier of the DOCMAP section (`DocMapReader`, the Sections and Structure checks), of the layout and of the builder that places and writes the section, and of the record that resume keeps of it. Writes the list that run_s25b_mutants.py runs
   and checks that every `old` text occurs exactly once in its file.
   The list was drafted with 181 mutants; 53 that repeat another one of the list (the same line with the neighbouring constant, the same check seen from the other side) were dropped before the first run to keep the audit near the 100 of the brief:
   R05 R06 R09 R15 R17 R18 R25 R26 R29 R34 R35 R36 R39 R41 R44 R45 R48 R49 R51 R54 R56 R59 R60 R62 R63 R64 R65 R67 L02 L08 L11 S02 S08 S14 S20 T03 T08 T10 T12 T14 T19 T20 T21 D07 D15 D26 D27 D33 D34 B07 B08 B12 B14.
   usage: make_s211_mutants.py <repo root> <out.json>"""
import json, sys

ROOT = sys.argv[1]
OUT = sys.argv[2]
S = 'src/SuffixTree/Algorithms/SuffixTree.Esa/External/'
T = 'FullyQualifiedName~SuffixTree.Esa.Tests.'
F_READER = '(' + T + 'Ingest.FastaReaderTests|' + T + 'Ingest.FastaReaderScaleTests|' + T + 'Ingest.IngestBoundaryTests)'
F_TABLE = '(' + T + 'Ingest.DocMapTableTests|' + T + 'Ingest.IngestBoundaryTests)'
F_DOCMAP = '(' + T + 'Ingest.DocMapSectionTests|' + T + 'Ingest.DocMapReaderUnitTests)'
F_SOURCES = '(' + T + 'Ingest.StreamInputTests|' + T + 'Ingest.IngestBoundaryTests|' + T + 'Ingest.IngestOptionsTests)'
F_BUILD = '(' + T + 'Ingest.FastaBuildTests|' + T + 'Ingest.StreamInputTests|' + T + 'Ingest.DocMapSectionTests|' + T + 'Ingest.IngestOptionsTests)'
F_RESUME = '(' + T + 'Ingest.IngestResumeTests)'
# stage 2: the whole namespace of the package (the corpus builds included); stage 3: the tests of the text path that share the builder
STAGE2 = '(' + T + 'Ingest.)'
STAGE3 = ('(' + T + 'External.SesaBuilderTests|' + T + 'External.PackedTextWriterTests|' + T + 'External.SesaResume1b9eTests|' + T + 'External.SesaVerifierTests|' + T + 'External.SesaFailureTests|' + T + 'External.SesaLayoutTests|' + T + 'External.SesaFormatTests)')
M = []


def m(id_, desc, file, old, new, filt):
    M.append({'id': 's211_' + id_, 'desc': desc, 'file': S + file, 'old': old, 'new': new, 'filter': filt, 'stage2': STAGE2, 'stage3': STAGE3})


R = 'Ingest/FastaReader.cs'
m('R01', 'the limit of a name is one byte more', R, 'internal const int MaxNameBytes = 1 << 20;', 'internal const int MaxNameBytes = (1 << 20) + 1;', F_READER)
m('R02', 'the limit of a name is one byte less', R, 'internal const int MaxNameBytes = 1 << 20;', 'internal const int MaxNameBytes = (1 << 20) - 1;', F_READER)
m('R03', 'the byte order mark ends in BE', R, 'private static readonly byte[] s_bom = [0xEF, 0xBB, 0xBF];', 'private static readonly byte[] s_bom = [0xEF, 0xBB, 0xBE];', F_READER)
m('R04', 'z is not folded', R, "options.CaseFold && b is >= 'a' and <= 'z' ? b - 32 : b;", "options.CaseFold && b is >= 'a' and < 'z' ? b - 32 : b;", F_READER)
m('R07', 'the fold is not applied', R, "options.CaseFold && b is >= 'a' and <= 'z' ? b - 32 : b;", "false && b is >= 'a' and <= 'z' ? b - 32 : b;", F_READER)
m('R08', 'a space is a letter', R, 'bool valid = b >= 0x21 && b != 0x7F;', 'bool valid = b >= 0x20 && b != 0x7F;', F_READER)
m('R10', 'DEL is a letter', R, 'bool valid = b >= 0x21 && b != 0x7F;', 'bool valid = b >= 0x21;', F_READER)
m('R11', 'the policy that refuses accepts T', R, "valid = letter is 'A' or 'C' or 'G' or 'T';", "valid = letter is 'A' or 'C' or 'G';", F_READER)
m('R12', 'the policy that refuses accepts N', R, "valid = letter is 'A' or 'C' or 'G' or 'T';", "valid = letter is 'A' or 'C' or 'G' or 'T' or 'N';", F_READER)
m('R13', 'the policy that refuses is not applied', R, 'if (valid && reject) valid =', 'if (valid && false) valid =', F_READER)
m('R14', 'a letter that the fold changes is copied as it is (it is in the set of the bytes that need nothing)', R, 'if (valid && letter == b && b < 0x80) plain.Add((byte)b);', 'if (valid && b < 0x80) plain.Add((byte)b);', F_READER)
m('R16', 'a CR at the end of a piece is an error at once', R, '                if (pos + 1 >= span.Length)\n                {\n                    _crPending = true;', '                if (pos + 1 > span.Length)\n                {\n                    _crPending = true;', F_READER)
m('R19', 'a CR at the start of a line is not an error when it is not followed by LF', R, '                if (span[pos + 1] != Lf) throw FastaFailure.Create(FastaError.LoneCr, Line, at + pos, CrMessage);\n                Line++;', '                Line++;\n                if (false) throw FastaFailure.Create(FastaError.LoneCr, Line, at + pos, CrMessage);', F_READER)
m('R20', 'the second header ends the reading of Records.First one record late', R, 'if (_first && Records > 0)', 'if (_first && Records > 1)', F_READER)
m('R21', 'every header ends the reading', R, 'if (_first && Records > 0)', 'if (Records > 0)', F_READER)
m('R22', 'Records.First does not stop', R, 'if (_first && Records > 0)', 'if (false && Records > 0)', F_READER)
m('R23', 'the offset of a header that is too long is the byte after the >', R, '_headerOffset = at + pos;', '_headerOffset = at + pos + 1;', F_READER)
m('R24', 'the name of a header is not reset', R, '                _nameLength = 0;\n                _nameTooLong = false;', '                _nameTooLong = false;', F_READER)
m('R27', 'sequence before the first header is refused only from the second line', R, 'if (Records == 0) throw FastaFailure.Create(FastaError.SequenceBeforeHeader, Line, at + pos, BeforeHeaderMessage);', 'if (Records == 0 && Line > 1) throw FastaFailure.Create(FastaError.SequenceBeforeHeader, Line, at + pos, BeforeHeaderMessage);', F_READER)
m('R28', 'sequence before the first header is accepted', R, 'if (Records == 0) throw FastaFailure.Create(FastaError.SequenceBeforeHeader, Line, at + pos, BeforeHeaderMessage);', 'if (false) throw FastaFailure.Create(FastaError.SequenceBeforeHeader, Line, at + pos, BeforeHeaderMessage);', F_READER)
m('R30', 'a CR in a header is never a lone CR', R, 'if (cr != seg.Length - 1) throw', 'if (false) throw', F_READER)
m('R31', 'the CR of a CR LF stays in the name of the header', R, '            seg = seg[..cr];\n            if (lf < 0)\n            {\n                _crPending = true;\n                _crOffset = at + pos + cr;', '            if (lf < 0)\n            {\n                _crPending = true;\n                _crOffset = at + pos + cr;', F_READER)
m('R32', 'a CR that ends a piece in a header is not kept waiting', R, '            if (lf < 0)\n            {\n                _crPending = true;\n                _crOffset = at + pos + cr;', '            if (false)\n            {\n                _crPending = true;\n                _crOffset = at + pos + cr;', F_READER)
m('R33', 'a name is too long from the limit, not above it', R, 'if ((long)_nameLength + seg.Length > MaxNameBytes) _nameTooLong = true;', 'if ((long)_nameLength + seg.Length >= MaxNameBytes) _nameTooLong = true;', F_READER)
m('R37', 'a name is kept when names are not asked for (pass 2 collects them)', R, 'if (_collect && !_nameTooLong)', 'if (!_nameTooLong)', F_READER)
m('R38', 'a sequence line whose last byte is LF is not stripped of its CR', R, 'bool crAtEnd = !seg.IsEmpty && seg[^1] == Cr;', 'bool crAtEnd = false;', F_READER)
m('R40', 'the letters of a sequence line are not counted', R, '        _cleanLength += seg.Length;\n        Letters += seg.Length;', '        _cleanLength += seg.Length;', F_READER)
m('R42', 'a letter that goes through the map is written unchanged', R, 'clean[i] = (byte)m;', 'clean[i] = seg[i];', F_READER)
m('R43', 'the first letter that is refused is not the leftmost (the map walks from the end of the plain prefix, one off)', R, 'for (int i = plain; i < seg.Length; i++)', 'for (int i = plain + 1; i < seg.Length; i++)', F_READER)
m('R46', 'a refused letter is always a control byte', R, 'if (b < 0x21 || b == 0x7F) return', 'if (true) return', F_READER)
m('R47', 'the end of a header line does not finish the header', R, '        if (_state == State.Header) FinishHeader();\n        _state = State.LineStart;\n        Line++;', '        _state = State.LineStart;\n        Line++;', F_READER)
m('R50', 'a name that is not UTF-8 is accepted', R, 'if (!Utf8.IsValid(name)) throw', 'if (false) throw', F_READER)
m('R52', 'the start of a record is one more than the letters so far', R, '_sink.Record(name, Letters);', '_sink.Record(name, Letters + 1);', F_READER)
m('R53', 'the records are not counted', R, '        Records++;\n        _state = State.LineStart;', '        _state = State.LineStart;', F_READER)
m('R55', 'a CR that waits for its LF does not need it', R, 'if (span[0] != Lf) throw FastaFailure.Create(FastaError.LoneCr, Line, _crOffset, CrMessage);', 'if (span[0] == Cr) throw FastaFailure.Create(FastaError.LoneCr, Line, _crOffset, CrMessage);', F_READER)
m('R57', 'a CR that waits at the end of the input is not an error', R, '        if (_crPending) throw FastaFailure.Create(FastaError.LoneCr, Line, _crOffset, CrMessage);\n        if (_state == State.Header) FinishHeader();', '        if (_state == State.Header) FinishHeader();', F_READER)
m('R58', 'the last header of an input without a terminator is not finished', R, '        if (_state == State.Header) FinishHeader();\n    }', '    }', F_READER)
m('R61', 'the reader goes on after it is done', R, 'while (!input.IsEmpty && _state != State.Done)', 'while (!input.IsEmpty)', F_READER)
m('R66', 'a line that starts with a greater-than sign is not a header', R, "case (byte)'>':", "case (byte)'<':", F_READER)

L = 'Ingest/PackedTextIngest.cs'
m('L01', 'the limit of the writer is of the letters up to it, not including it', L, 'if (Length > _maxSymbols) throw', 'if (Length >= _maxSymbols) throw', F_READER)
m('L03', 'the hash does not see the letters', L, '        _hash.AppendData(letters);', '', F_BUILD)
m('L04', 'the width is the smallest that holds the alphabet, at most the minimum', L, 'int bits = Math.Max(minBits, PackedTextFormat.BitsFor(letters.Count));', 'int bits = Math.Min(minBits, PackedTextFormat.BitsFor(letters.Count));', F_BUILD)
m('L05', 'a symbol that does not occur is in the alphabet', L, '            if (n == 0) continue;', '', F_BUILD)
m('L06', 'the packer does not flush a full block', L, '            if (_filled == _block.Length) Flush();', '            if (_filled == _block.Length + 1) Flush();', F_READER)
m('L07', 'the packer refuses the last letters of a text that has the length that was scanned', L, 'if (_done + _filled > _info.N) throw', 'if (_done + _filled >= _info.N) throw', F_BUILD)
m('L09', 'the packer takes a letter that the scan did not see', L, '            if (symbol < 0) throw new InvalidOperationException', '            if (false) throw new InvalidOperationException', F_BUILD)
m('L10', 'the packer does not compare the counts of the two passes', L, '            if (_seen[s] != _info.Counts[s]) throw', '            if (false) throw', F_BUILD)
m('L12', 'the packer does not check the size of its target', L, '        if (room != info.TotalBytes) throw new ArgumentException', '        if (false) throw new ArgumentException', F_READER)

I = 'Ingest/IndexInputs.cs'
m('S01', 'the stale directory of the ingest of a stream is kept', I, '        PackedTextWriter.CheckOptions(options);\n        ClearStale(context.Directory);\n        Directory.CreateDirectory(context.Directory);', '        PackedTextWriter.CheckOptions(options);\n        Directory.CreateDirectory(context.Directory);', F_SOURCES)
m('S03', 'the spool is written at its start every time', I, 'spool.WriteAt(letters, owner._spoolBytes);', 'spool.WriteAt(letters, 0);', F_SOURCES)
m('S04', 'the bytes of the spool are not counted', I, '            owner._spoolBytes += letters.Length;\n', '', F_SOURCES)
m('S05', 'the spool is not on the ledger', I, '            owner._counters?.AddScratch(letters.Length);\n', '', F_SOURCES)
m('S06', 'the spool is not taken off the ledger', I, '        _counters?.RemoveScratch(_spoolBytes);', '', F_SOURCES)
m('S07', 'the spool file is not deleted when the text is packed', I, '            File.Delete(_spoolPath);\n        }\n        catch (Exception e) when (e is IOException or UnauthorizedAccessException)\n        {\n            // the account is settled', '            _ = _spoolPath;\n        }\n        catch (Exception e) when (e is IOException or UnauthorizedAccessException)\n        {\n            // the account is settled', F_SOURCES)
m('S09', 'the directory of the ingest is not removed', I, '    protected override void RemoveDirectory() => DeleteDirectoryQuietly(context.Directory);\n\n    /// <summary>Writes the letters', '    protected override void RemoveDirectory()\n    {\n    }\n\n    /// <summary>Writes the letters', F_SOURCES)
m('S10', 'what the input made is not released when it is disposed', I, '        if (!disposing) return;\n        ReleaseInput();\n        RemoveDirectory();', '        if (!disposing) return;\n        RemoveDirectory();', F_SOURCES)
m('S11', 'a stream is accepted without a work directory', I, 'if (!context.HasWorkDirectory) throw new ArgumentException("a stream input needs', 'if (false) throw new ArgumentException("a stream input needs', F_SOURCES)
m('S12', 'a stream can be built with Resume', I, 'internal override bool Rereadable => false;', 'internal override bool Rereadable => true;', F_SOURCES)
m('S13', 'a FASTA file with no record has a table', I, 'if (table is not null && reader.Records > 0)\n            {\n                table.Complete(info.N);\n                _table = table;\n                table = null;\n            }\n            return info;\n        }\n        finally\n        {\n            table?.Dispose();\n        }\n    }\n\n    internal override void Pack(PackedTextInfo info, MappedWindowWriter target, PackedTextWriterOptions options)\n    {\n        PackedTextWriter.CheckOptions(options);\n        var packer', 'if (table is not null)\n            {\n                table.Complete(info.N);\n                _table = table;\n                table = null;\n            }\n            return info;\n        }\n        finally\n        {\n            table?.Dispose();\n        }\n    }\n\n    internal override void Pack(PackedTextInfo info, MappedWindowWriter target, PackedTextWriterOptions options)\n    {\n        PackedTextWriter.CheckOptions(options);\n        var packer', F_BUILD)
m('S15', 'a stream of FASTA has no table', I, '                records = reader.Records;', '                records = 0;', F_BUILD)
m('S16', 'a stream is read to its end although Records.First is done', I, '                    if (!reader.Feed(block.AsSpan(0, got))) break;\n                }\n                reader.Finish();\n                records = reader.Records;', '                    reader.Feed(block.AsSpan(0, got));\n                }\n                reader.Finish();\n                records = reader.Records;', F_SOURCES)
m('S17', 'a text in memory is refused from the limit, not above it', I, 'if (bytes.Length > options.MaxSymbols) throw', 'if (bytes.Length >= options.MaxSymbols) throw', F_SOURCES)
m('S18', 'the letters of the second pass over a FASTA file are not compared with the scan', I, 'if (reader.Letters != info.N) throw new InvalidOperationException($"the input has {reader.Letters} letters', 'if (false) throw new InvalidOperationException($"the input has {reader.Letters} letters', F_BUILD)
m('S19', 'a text in memory is packed even when its length is not the length that was scanned', I, 'if (bytes.Length != info.N) throw new InvalidOperationException', 'if (false) throw new InvalidOperationException', F_BUILD)
m('S21', 'the table of a stream is not disposed with the input', I, '        if (disposing) _table?.Dispose();\n        base.Dispose(disposing);\n    }\n\n    protected override void RemoveDirectory() => DeleteDirectoryQuietly(context.Directory);\n\n    /// <summary>Writes the letters', '        base.Dispose(disposing);\n    }\n\n    protected override void RemoveDirectory() => DeleteDirectoryQuietly(context.Directory);\n\n    /// <summary>Writes the letters', F_SOURCES)

D = 'Ingest/DocMapTable.cs'
m('T01', 'a record may not start where the one before it starts', D, 'if (start < _lastStart) throw', 'if (start <= _lastStart) throw', F_TABLE)
m('T02', 'a start of exactly the largest position is refused', D, 'if (start > IndexLimits.MaxContainer4 ||', 'if (start >= IndexLimits.MaxContainer4 ||', F_TABLE)
m('T04', 'the offset of a name is the offset after it', D, '        BinaryPrimitives.WriteUInt32LittleEndian(number, (uint)_namesBytes);\n        _offsets.Append(number);\n        _names.Append(name);', '        BinaryPrimitives.WriteUInt32LittleEndian(number, (uint)(_namesBytes + name.Length));\n        _offsets.Append(number);\n        _names.Append(name);', F_TABLE)
m('T05', 'the first start is not checked', D, '        if (_firstStart != 0) throw', '        if (false) throw', F_TABLE)
m('T06', 'a record at the end of the text is refused', D, 'if (_lastStart > textLength) throw', 'if (_lastStart >= textLength) throw', F_TABLE)
m('T07', 'the last offset of the names is not appended', D, '        _offsets.Append(number);\n        _starts.Flush();', '        _starts.Flush();', F_TABLE)
m('T09', 'the CRC is not kept', D, '        Crc = crc;', '', F_TABLE)
m('T11', 'a table of no record is closed', D, '        if (_count == 0) throw', '        if (false) throw', F_TABLE)
m('T13', 'a closed table takes another record', D, '        if (_completed) throw new InvalidOperationException("the record table is closed");\n        if (start < _lastStart)', '        if (start < _lastStart)', F_TABLE)
m('T15', 'the bytes of a file are not on the ledger', D, '            _counters?.AddScratch(_filled);\n', '', F_TABLE)
m('T16', 'the bytes of a file are not taken off the ledger', D, '            _counters?.RemoveScratch(Flushed);', '', F_TABLE)
m('T17', 'a scratch file is not deleted', D, '                File.Delete(_path);', '                _ = _path;', F_TABLE)
m('T18', 'the table can be disposed twice (the account is settled twice)', D, '            if (_disposed) return;\n            _disposed = true;\n            _file.Dispose();', '            _disposed = true;\n            _file.Dispose();', F_TABLE)
m('T22', 'the starts are not written (a full buffer is not appended)', D, '                if (_filled == _buffer.Length) Flush();', '                if (_filled == _buffer.Length + 1) Flush();', F_TABLE)

K = 'Sesa/DocMapReader.cs'
m('D01', 'the entry may lack its CRC', K, '        if ((entry.Flags & SesaFormat.FlagHasCrc) == 0) throw', '        if (false) throw', F_DOCMAP)
m('D02', 'the entry may be REQUIRED', K, '        if ((entry.Flags & SesaFormat.FlagRequired) != 0) throw', '        if (false) throw', F_DOCMAP)
m('D03', 'the entry may list no record', K, '        if (entry.Count < 1) throw', '        if (entry.Count < 0) throw', F_DOCMAP)
m('D04', 'the element width of the entry is not the width of the container', K, '        if (entry.ElemWidth != posWidth) throw', '        if (false) throw', F_DOCMAP)
m('D05', 'the codec of the entry is not checked', K, '        if (entry.Codec != 1) throw', '        if (false) throw', F_DOCMAP)
m('D06', 'PARAM1 of the entry is not checked', K, '        if (entry.Param1 != 0) throw', '        if (false) throw', F_DOCMAP)
m('D08', 'PARAM0 of the entry may be longer than the section', K, 'if (entry.Param0 < 0 || entry.Param0 > entry.Length) throw', 'if (entry.Param0 < 0) throw', F_DOCMAP)
m('D09', 'the count of the entry may be longer than the section holds', K, '        if (entry.Count > entry.Length / w) throw', '        if (false) throw', F_DOCMAP)
m('D10', 'the length of the entry is not checked', K, '        if (entry.Length != expected) throw', '        if (false) throw', F_DOCMAP)
m('D11', 'the padding of width 5 is not in the length', K, '        long expected = (w * ((2 * entry.Count) + 1)) + entry.Param0 + SesaFormat.PaddingFor(posWidth);', '        long expected = (w * ((2 * entry.Count) + 1)) + entry.Param0;', F_DOCMAP)
m('D12', 'the length of the entry counts one offset of the names too few', K, '        long expected = (w * ((2 * entry.Count) + 1)) + entry.Param0 + SesaFormat.PaddingFor(posWidth);', '        long expected = (w * (2 * entry.Count)) + entry.Param0 + SesaFormat.PaddingFor(posWidth);', F_DOCMAP)
m('D13', 'a section kind that occurs twice is not damage', K, '            if (entry is not null) throw new InvalidDataException', '            if (false) throw new InvalidDataException', F_DOCMAP)
m('D14', 'the index of a start is not checked', K, '    internal long Start(long index)\n    {\n        CheckIndex(index);', '    internal long Start(long index)\n    {', F_DOCMAP)
m('D16', 'the index of a name is not checked', K, '    internal ReadOnlySpan<byte> NameBytes(long index)\n    {\n        CheckIndex(index);', '    internal ReadOnlySpan<byte> NameBytes(long index)\n    {', F_DOCMAP)
m('D17', 'the index may be one past the last record', K, 'if ((ulong)index >= (ulong)_count) throw', 'if ((ulong)index > (ulong)_count) throw', F_DOCMAP)
m('D18', 'a negative index is an index', K, 'if ((ulong)index >= (ulong)_count) throw', 'if (index >= _count) throw', F_DOCMAP)
m('D19', 'starts out of order give a negative length', K, '        if (next < start) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"record {index} starts', '        if (false) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"record {index} starts', F_DOCMAP)
m('D20', 'the last record ends at the last start', K, 'long next = index + 1 < _count ? Read(index + 1) : _textLength;', 'long next = index + 1 < _count ? Read(index + 1) : Read(index);', F_DOCMAP)
m('D21', 'a name may end before it starts', K, 'if (to < from || to > _namesBytes || to - from > FastaReader.MaxNameBytes) throw', 'if (to > _namesBytes || to - from > FastaReader.MaxNameBytes) throw', F_DOCMAP)
m('D22', 'a name may end past the name area', K, 'if (to < from || to > _namesBytes || to - from > FastaReader.MaxNameBytes) throw', 'if (to < from || to - from > FastaReader.MaxNameBytes) throw', F_DOCMAP)
m('D23', 'a name may be longer than the limit', K, 'if (to < from || to > _namesBytes || to - from > FastaReader.MaxNameBytes) throw', 'if (to < from || to > _namesBytes) throw', F_DOCMAP)
m('D24', 'the first start may not be zero', K, '            if (i == 0 && start != 0) throw', '            if (false) throw', F_DOCMAP)
m('D25', 'the starts may decrease', K, '            if (start < previous) throw', '            if (false) throw', F_DOCMAP)
m('D28', 'the first offset of the names may not be zero', K, '        if (first != 0) throw', '        if (false) throw', F_DOCMAP)
m('D29', 'the last offset of the names may not be the size of the area', K, '        if (last != _namesBytes) throw', '        if (false) throw', F_DOCMAP)
m('D30', 'a name may be invalid UTF-8', K, '            if (!Utf8.IsValid(NameBytes(i))) throw', '            if (false) throw', F_DOCMAP)
m('D31', 'the padding of width 5 is not checked', K, 'if (padding > 0 && new ReadOnlySpan<byte>(_payload + _namesAt + _namesBytes, padding).IndexOfAnyExcept((byte)0) >= 0) throw', 'if (false) throw', F_DOCMAP)
m('D32', 'a number of width 5 is four bytes', K, '(long)(Unsafe.ReadUnaligned<ulong>(p) & 0xFF_FFFF_FFFFUL)', '(long)(Unsafe.ReadUnaligned<ulong>(p) & 0xFFFF_FFFFUL)', F_DOCMAP)
m('D35', 'the offsets of the names are read from the starts', K, 'long from = Read(_count + index);\n        long to = Read(_count + index + 1);', 'long from = Read(index);\n        long to = Read(index + 1);', F_DOCMAP)

V = 'Sesa/SesaFile.cs'
m('V01', 'the entry of DOCMAP is not checked at the Sections level', V, 'internal void CheckDocMapEntry() => _ = DocMapReader.Open(this);', 'internal void CheckDocMapEntry()\n    {\n    }', F_DOCMAP)
V2 = 'Sesa/SesaVerifier.cs'
m('V02', 'the table of records is not checked at the Structure level', V2, '        DocMapReader.Open(file)?.Verify();', '', F_DOCMAP)
m('V03', 'the entry of DOCMAP is not checked by the Sections level of the verifier', V2, '        file.CheckDocMapEntry();', '', F_DOCMAP)

Y = 'Sesa/SesaLayout.cs'
m('Y01', 'the table is placed at the alignment of an empty section', Y, 'SesaFormat.AlignedOffset(countsOffset + countsLength, docMapLength) : 0;', 'SesaFormat.AlignedOffset(countsOffset + countsLength, 0) : 0;', F_BUILD)
m('Y02', 'the suffix array is placed at the table', Y, 'SesaFormat.AlignedOffset(docMapLength > 0 ? docMapOffset + docMapLength : countsOffset + countsLength, arrayLength);', 'SesaFormat.AlignedOffset(docMapLength > 0 ? docMapOffset : countsOffset + countsLength, arrayLength);', F_BUILD)
m('Y03', 'a negative length of the table is not refused', Y, '        ArgumentOutOfRangeException.ThrowIfNegative(docMapLength);\n', '', F_BUILD)

B = 'Sesa/SesaBuilder.cs'
m('B01', 'the spool is not released when the text is packed', B, '            ingest.ReleaseInput(); // the spool', '            // the spool', F_SOURCES)
m('B02', 'the table is not written into its section', B, '                    table.Stream(w.Append); // the record table', '                    _ = w; // the record table', F_BUILD)
m('B03', 'the section is not in the ranges that the checksums cover', B, '        if (plan.DocMapLength > 0) list.Add((SesaFormat.KindDocMap, plan.DocMapOffset, plan.DocMapLength));\n', '', F_BUILD)
m('B04', 'the entry of the section says no bytes of names', B, 'SesaFormat.KindDocMap => new SesaSection(kind, optional, offset, length, docMapRecords, 4, 1, docMapNames, 0, crcs[i]),', 'SesaFormat.KindDocMap => new SesaSection(kind, optional, offset, length, docMapRecords, 4, 1, 0, 0, crcs[i]),', F_BUILD)
m('B05', 'the entry of the section counts one record more', B, 'SesaFormat.KindDocMap => new SesaSection(kind, optional, offset, length, docMapRecords, 4, 1, docMapNames, 0, crcs[i]),', 'SesaFormat.KindDocMap => new SesaSection(kind, optional, offset, length, docMapRecords + 1, 4, 1, docMapNames, 0, crcs[i]),', F_BUILD)
m('B06', 'the entry of the section is marked REQUIRED', B, 'SesaFormat.KindDocMap => new SesaSection(kind, optional,', 'SesaFormat.KindDocMap => new SesaSection(kind, required,', F_BUILD)
m('B09', 'the scratch of the ingest is next to the target whatever the work directory', B, 'string ingestDirectory = Path.Combine(string.IsNullOrEmpty(options.WorkDirectory) ? directory : Path.GetFullPath(options.WorkDirectory), Path.GetFileName(target) + ".tmp.in");', 'string ingestDirectory = Path.Combine(directory, Path.GetFileName(target) + ".tmp.in");', F_SOURCES)
m('B10', 'a stream has a work directory without one being named', B, '!string.IsNullOrEmpty(options.WorkDirectory), counters));', 'true, counters));', F_SOURCES)
m('B11', 'a build with Resume accepts a stream', B, 'if (options.Resume && !ingest.Rereadable) throw', 'if (false) throw', F_SOURCES)
m('B13', 'the resume state is not told the CRC of the table', B, 'SesaResumeRun.Load(options, tmp, scratch, info, plan, childCodec, counters, docMapCrc)', 'SesaResumeRun.Load(options, tmp, scratch, info, plan, childCodec, counters, 0)', F_RESUME)

E = 'Sesa/SesaResume.cs'
m('E01', 'a stage whose table is not the table of this input is kept', E, 'if (!st.Values.TryGetValue("docmap_crc", out long recorded) || recorded != _docMapCrc) { why', 'if (!st.Values.TryGetValue("docmap_crc", out long recorded)) { why', F_RESUME)
m('E02', 'the stage does not record the CRC of the table', E, '            values["docmap_crc"] = _docMapCrc;\n', '', F_RESUME)
m('E03', 'the stage does not record the range of the table', E, '            outputs.Add(("docmap", true, _plan.DocMapOffset, _plan.DocMapLength));\n', '', F_RESUME)
m('E04', 'the stage does not expect the range of the table', E, '                    list.Add(new SesaFileCheck("docmap", true, _plan.DocMapOffset, _plan.DocMapLength, 0));\n', '', F_RESUME)

bad = []
for x in M:
    src = open(ROOT + '/' + x['file']).read()
    if src.count(x['old']) != 1:
        bad.append((x['id'], src.count(x['old'])))
json.dump(M, open(OUT, 'w'), indent=1)
ids = [x['id'] for x in M]
assert len(ids) == len(set(ids)), 'duplicate ids'
print(f'{len(M)} mutants' + (f'; PATTERN PROBLEMS: {bad}' if bad else '; every pattern occurs exactly once'))
