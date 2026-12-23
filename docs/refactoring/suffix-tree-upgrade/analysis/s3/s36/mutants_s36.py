#!/usr/bin/env python3
"""S3.6, row R9: the hand-made single-site mutants of the new code and of every edited existing member (the separator in the ingest, the layout and the writer of the section, the version rule, the reader checks, DocumentMap).
Each entry: (id, what it breaks, file, the text that must occur `count` times, its replacement, which occurrence, count, cells). One plausible bug each. `run_s36_mutants.py` applies one at a time to a worktree, builds the product
with the repository's analyzers (a mutant they reject is BUILD-FAIL and is repaired, never counted), runs the tests of the package, restores the file. EQUIVALENT: the mutants argued equivalent, with the argument."""

P = 'src/SuffixTree/Algorithms/SuffixTree.Esa/'
FR = P + 'External/Ingest/FastaReader.cs'
IN = P + 'External/Ingest/IndexInputs.cs'
FO = P + 'FastaOptions.cs'
SB = P + 'External/Sesa/SesaBuilder.cs'
SL = P + 'External/Sesa/SesaLayout.cs'
SF = P + 'External/Sesa/SesaFormat.cs'
SH = P + 'External/Sesa/SesaHeaderReader.cs'
SV = P + 'External/Sesa/SesaVerifier.cs'
SI = P + 'External/Sesa/SesaInputBinding.cs'
SFILE = P + 'External/Sesa/SesaFile.cs'
CS = P + 'External/Sesa/CollectionSection.cs'
DM = P + 'DocumentMap.cs'

MUTANTS = []


def m(mid, what, path, old, new, nth=1, count=1, cells=None):
    MUTANTS.append((mid, what, path, old, new, nth, count, cells))


# ---- the ingest (FastaReader.cs, FastaOptions.cs, IndexInputs.cs, SesaInputBinding.cs)
m('F01', 'no separator is the code 0, not "none": NUL goes between the records of every FASTA', FR, 'options.Separator is { } separator ? separator : -1;', 'options.Separator is { } separator ? separator : 0;')
m('F02', 'a separator before the first record too', FR, 'if (_separator >= 0 && Records > 0)', 'if (_separator >= 0)')
m('F03', 'the separator is missing between the first and the second record', FR, 'if (_separator >= 0 && Records > 0)', 'if (_separator >= 0 && Records > 1)')
m('F04', 'the offset in the record counts from the start of the text', FR, '_recordStart = Letters;', '_recordStart = 0;')
m('F05', 'a wrong letter is put between the records', FR, '_clean[_cleanLength++] = (byte)_separator;', '_clean[_cleanLength++] = (byte)(_separator + 1);')
m('F06', 'the separator is not counted as a letter: the starts are wrong', FR, '            Letters++;\n        }\n        _recordStart', '        }\n        _recordStart')
m('F07', 'a separator at offset 0 of a plain line is not refused', FR, 'if (held >= 0) throw SeparatorRefused(held, at + held);', 'if (held > 0) throw SeparatorRefused(held, at + held);')
m('F08', 'the last separator letter of the plain part is named, not the first', FR, 'int held = seg[..plain].IndexOf((byte)_separator);', 'int held = seg[..plain].LastIndexOf((byte)_separator);')
m('F09', 'a mapped letter equal to the separator + 1 is refused, the separator itself is not', FR, 'if (m == _separator) throw', 'if (m == _separator + 1) throw')
m('F10', 'the mapped (folded) letters are never compared with the separator', FR, 'if (m == _separator) throw', 'if (m == -2) throw')
m('F11', 'the offset in the record is the offset plus the start of the record', FR, 'Letters + index - _recordStart', 'Letters + index + _recordStart')
m('F12', 'the name of the record is cut to nothing', FR, 'Math.Min(_nameLength, 64)', 'Math.Min(_nameLength, 0)')
m('F13', 'the error names the next line', FR, 'FastaError.SeparatorInRecord, Line, offset', 'FastaError.SeparatorInRecord, Line + 1, offset')
m('F14', 'the separator of a last header without a line feed is not given to the sink', FR, '        if (_cleanLength > 0)\n        {\n            _sink.Letters(_clean.AsSpan(0, _cleanLength)); // the separator', '        if (_cleanLength > 1)\n        {\n            _sink.Letters(_clean.AsSpan(0, _cleanLength)); // the separator')
m('F15', 'the record number of the message is 0-based', FR, 'of record {Records}{name}', 'of record {Records - 1}{name}')
m('O01', 'a space is a valid separator', FO, "separator is < '\\u0021' or > '\\u007E'", "separator is < '\\u0020' or > '\\u007E'")
m('O02', 'DEL is a valid separator', FO, "separator is < '\\u0021' or > '\\u007E'", "separator is < '\\u0021' or > '\\u007F'")
m('O03', 'a separator is refused when the table is on', FO, 'if (!RecordTable) throw new ArgumentException("FastaOptions.Separator', 'if (RecordTable) throw new ArgumentException("FastaOptions.Separator')
m('I01', 'the file source says one document too many', IN, 'new CollectionInfo(separator, reader.Records)', 'new CollectionInfo(separator, reader.Records + 1)')
m('I02', 'the stream source says one document too few', IN, 'new CollectionInfo(separator, records)', 'new CollectionInfo(separator, records - 1)')
m('I03', 'the file source never gives its collection', IN, 'if (fasta.Separator is { } separator) _collection = new CollectionInfo(separator, reader.Records);', 'if (fasta.Separator is not null) _collection = null;')
m('I04', 'the stream source never gives its collection', IN, 'if (fasta?.Separator is { } separator) _collection = new CollectionInfo(separator, records);', 'if (fasta?.Separator is not null) _collection = null;')
m('B01', 'the separator is written as a character in the options binding', SI, '$";separator={(int)separator}"', '$";separator={separator}"')
m('B02', 'the option has another name in the refusal of a resume', SI, '"separator" => "--separator",', '"separator" => "--sep",')
m('B03', 'a build without a separator binds a separator', SI, ': string.Empty)}', ': ";separator=0")}')

# ---- the format and the layout
m('V01', 'the kind of the section is 17', SF, 'internal const int KindCollection = 16;', 'internal const int KindCollection = 17;')
m('V02', 'the minor of the section is 3', SF, 'internal const int VersionMinor12 = 2;', 'internal const int VersionMinor12 = 3;')
m('V03', 'a table without the section is "of 1.2"', SF, 'if (s.Kind == KindCollection) return true;', 'if (s.Kind != KindCollection) return true;')
m('V04', 'the writer says 1.2 for every container', SF, 'if (HasSectionOf12(sections)) return VersionMinor12;', 'if (!HasSectionOf12(sections)) return VersionMinor12;')
m('V05', 'the writer says 1.1 for a collection', SF, 'if (HasSectionOf12(sections)) return VersionMinor12;', 'if (HasSectionOf12(sections)) return VersionMinor11;')
m('H01', 'a container with the section that says 1.1 is accepted', SH, 'if (has12 && minor < SesaFormat.VersionMinor12) throw', 'if (has12 && minor < SesaFormat.VersionMinor11) throw')
m('H03', 'a REQUIRED section of kind 16 is "not supported" at the Header level, not damage', SH, 's.Kind != SesaFormat.KindCollection) //', 's.Kind != 99) //')
m('H04', 'the rule of 1.2 is applied to the wrong side', SH, 'if (has12 && minor < SesaFormat.VersionMinor12) throw', 'if (!has12 && minor < SesaFormat.VersionMinor12) throw')
m('L01', 'the section is placed over DOCMAP', SL, 'SesaFormat.AlignedOffset(docMapOffset + docMapLength, collectionLength) : 0;', 'SesaFormat.AlignedOffset(countsOffset + countsLength, collectionLength) : 0;')
m('L02', 'SA starts at the offset of the section', SL, 'if (collectionLength > 0) beforeSa = collectionOffset + collectionLength;', 'if (collectionLength > 0) beforeSa = collectionOffset;')
m('L03', 'a container without the section reserves room for it', SL, 'CollectionLength = collectionLength,', 'CollectionLength = 16,')
m('L04', 'the section is placed at offset 0', SL, 'CollectionOffset = collectionOffset,', 'CollectionOffset = 0,')
m('L05', 'the room of the section is not aligned', SL, 'SesaFormat.AlignedOffset(docMapOffset + docMapLength, collectionLength)', 'docMapOffset + docMapLength + 1')
m('W01', 'the room is reserved for a build without a collection', SB, 'collection is null ? 0 : CollectionSection.PayloadBytes', 'collection is null ? CollectionSection.PayloadBytes : 0')
m('W02', 'the payload says one document too many', SB, 'CollectionSection.Encode(collectionInfo)', 'CollectionSection.Encode(new CollectionInfo(collectionInfo.Separator, collectionInfo.Documents + 1))')
m('W03', 'the section is listed for every container', SB, 'if (plan.CollectionLength > 0) list.Add', 'if (plan.CollectionLength >= 0) list.Add')
m('W04', 'the entry says one document too many', SB, 'length, collection!.Value.Documents, 0,', 'length, collection!.Value.Documents + 1, 0,')
m('W05', 'the entry has ELEM_WIDTH 1', SB, 'collection!.Value.Documents, 0, CollectionSection.Version,', 'collection!.Value.Documents, 1, CollectionSection.Version,')
m('W06', 'the entry has codec 2', SB, 'collection!.Value.Documents, 0, CollectionSection.Version,', 'collection!.Value.Documents, 0, 2,')
m('W07', 'the entry names another letter', SB, 'CollectionSection.Version, collection.Value.Separator, 0, crcs[i])', 'CollectionSection.Version, collection.Value.Separator + 1, 0, crcs[i])')
m('W08', 'the entry has PARAM1 1', SB, 'collection.Value.Separator, 0, crcs[i])', 'collection.Value.Separator, 1, crcs[i])')
m('W09', 'the section is marked REQUIRED', SB, 'SesaFormat.KindCollection => new SesaSection(kind, optional,', 'SesaFormat.KindCollection => new SesaSection(kind, required,')
m('W10', 'the payload of the section is written over the room of BUILD_INFO', SB, 'WriteSection(container, plan.CollectionOffset, CollectionSection.Encode(collectionInfo)', 'WriteSection(container, plan.BuildInfoOffset, CollectionSection.Encode(collectionInfo)')
m('W11', 'the collection is not passed to the sections', SB, 'docMapRecords, docMapNames, collection);', 'docMapRecords, docMapNames, null);')

# ---- the section (CollectionSection.cs)
m('C01', 'the payload has version 2', CS, 'payload.AsSpan(0), Version);', 'payload.AsSpan(0), Version + 1);')
m('C02', 'the payload has flags 1', CS, 'payload.AsSpan(2), 0);', 'payload.AsSpan(2), 1);')
m('C03', 'the payload names another letter', CS, 'payload.AsSpan(4), info.Separator);', 'payload.AsSpan(4), (uint)info.Separator + 1);')
m('C04', 'the payload says one document too few', CS, 'payload.AsSpan(8), info.Documents);', 'payload.AsSpan(8), info.Documents - 1);')
m('C05', 'a payload of another length is accepted when it is longer', CS, 'if (entry.Length != PayloadBytes)', 'if (entry.Length > PayloadBytes)')
m('C06', 'a collection of no document is accepted', CS, 'if (entry.Count < 1)', 'if (entry.Count < 0)')
m('C07', 'ELEM_WIDTH is not checked as 0', CS, 'if (entry.ElemWidth != 0)', 'if (entry.ElemWidth > 1)')
m('C08', 'a codec above the version is the only one refused', CS, 'if (entry.Codec != Version)', 'if (entry.Codec > Version)')
m('C09', 'PARAM1 is not checked', CS, 'if (entry.Param1 != 0)', 'if (entry.Param1 > 1)')
m('C10', 'a space is a valid separator letter in the entry', CS, 'entry.Param0 is < 0x21 or > 0x7E', 'entry.Param0 is < 0x20 or > 0x7E')
m('C11', 'DEL is a valid separator letter in the entry', CS, 'entry.Param0 is < 0x21 or > 0x7E', 'entry.Param0 is < 0x21 or > 0x7F')
m('C12', 'a section without a CRC is accepted', CS, 'if ((entry.Flags & SesaFormat.FlagHasCrc) == 0)', 'if ((entry.Flags & SesaFormat.FlagHasCrc) == 2)')
m('C13', 'a REQUIRED section is accepted', CS, 'if ((entry.Flags & SesaFormat.FlagRequired) != 0)', 'if ((entry.Flags & SesaFormat.FlagRequired) == 2)')
m('C14', 'a payload of a later version is accepted', CS, 'if (version != Version)', 'if (version < Version)')
m('C15', 'a payload with flags is accepted', CS, 'if (flags != 0)', 'if (flags > 1)')
m('C16', 'a payload letter above the entry letter is the only one refused', CS, 'if (letter != entry.Param0)', 'if (letter > entry.Param0)')
m('C17', 'a payload with more documents than the entry is the only one refused', CS, 'if (documents != entry.Count)', 'if (documents > entry.Count)')
m('C18', 'DOCMAP may list fewer documents than the section', CS, 'if (docs.Count != documents)', 'if (docs.Count > documents)')
m('C19', 'DOCMAP may list more documents than the section', CS, 'if (docs.Count != documents)', 'if (docs.Count < documents)')
m('C20', 'two sections of kind 16 are not refused', CS, 'if (entry is not null) throw new InvalidDataException($"the section kind {SesaFormat.KindCollection} (COLLECTION) occurs twice', 'if (entry is not null && s.Kind < 0) throw new InvalidDataException($"the section kind {SesaFormat.KindCollection} (COLLECTION) occurs twice')
m('C21', 'two documents without a separator letter in the alphabet are accepted', CS, 'if (Documents >= 2 && symbol < 0)', 'if (Documents >= 3 && symbol < 0)')
m('C22', 'one document whose text holds the letter is accepted', CS, 'if (Documents == 1 && symbol >= 0)', 'if (Documents == 0 && symbol >= 0)')
m('C23', 'the start of document 1 is not compared with the start of document 0', CS, 'long previous = docs.Start(0);', 'long previous = -1;')
m('C24', 'the last document is not checked', CS, 'for (long k = 1; k < Documents; k++)', 'for (long k = 1; k < Documents - 1; k++)')
m('C25', 'equal starts are accepted', CS, 'if (start <= previous)', 'if (start < previous)')
m('C26', 'a last document that starts at the end of the text is refused', CS, 'if (start > n ||', 'if (start >= n ||')
m('C27', 'the letter is looked for at start, not at start - 1', CS, 'file.TextReader.Symbol(start - 1) != (uint)symbol', 'file.TextReader.Symbol(start) != (uint)symbol')
m('C28', 'fewer separators than documents - 1 are accepted', CS, 'if (separators != Documents - 1)', 'if (separators > Documents - 1)')
m('C29', 'more separators than documents - 1 are accepted', CS, 'if (separators != Documents - 1)', 'if (separators < Documents - 1)')
m('C30', 'the symbol counts are never used (the text is always scanned)', CS, 'ps.Counts64 is { } counts ? (long)counts[symbol] : Scan(file.TextReader, n, (uint)symbol)', 'Scan(file.TextReader, n, (uint)symbol)')
m('C31', 'the scan counts one more', CS, 'found += block.AsSpan(0, take).Count((byte)symbol);', 'found += block.AsSpan(0, take).Count((byte)symbol) + 1;')
m('C32', 'the scan counts the wrong symbol', CS, 'found += block.AsSpan(0, take).Count((byte)symbol);', 'found += block.AsSpan(0, take).Count((byte)(symbol + 1));')
m('C33', 'the scan skips the first block', CS, 'for (long at = 0; at < n; at += block.Length)', 'for (long at = block.Length; at < n; at += block.Length)')

# ---- DocumentMap.cs
m('D01', 'a legacy container is given a separator', DM, 'new DocumentMap(tree, docs, collection?.Separator)', 'new DocumentMap(tree, docs, collection is null ? \'#\' : collection.Separator)')
m('D02', 'a collection is given no separator', DM, 'new DocumentMap(tree, docs, collection?.Separator)', 'new DocumentMap(tree, docs, collection is null ? null : (char?)null)')
m('D03', 'the document index equal to the count is accepted', DM, 'if ((ulong)document >= (ulong)_docs.Count)', 'if ((ulong)document > (ulong)_docs.Count)')
m('D04', 'the last document runs to the end of the text plus its start', DM, 'return _docs.TextLength - start;', 'return _docs.TextLength + start;')
m('D05', 'the last document is taken for an inner one', DM, 'if (document + 1 >= _docs.Count) return', 'if (document + 1 > _docs.Count) return')
m('D06', 'the separator is counted twice in a length', DM, '- (_separator is null ? 0 : 1);', '- (_separator is null ? 0 : 2);')
m('D07', 'the separator is never taken off a length', DM, '- (_separator is null ? 0 : 1);', '- 0;')
m('D08', 'a legacy length loses a letter', DM, '- (_separator is null ? 0 : 1);', '- 1;')
m('D09', 'the position equal to the length of the text is accepted', DM, 'if ((ulong)position >= (ulong)n) throw', 'if ((ulong)position > (ulong)n) throw')
m('D10', 'the search never looks at the last document', DM, 'long low = 0, high = _docs.Count;', 'long low = 0, high = _docs.Count - 1;')
m('D11', 'the search ends at one candidate too late', DM, 'while (high - low > 1)', 'while (high - low > 2)')
m('D12', 'a position equal to a start goes to the document before', DM, 'if (_docs.Start(middle) <= position) low = middle;', 'if (_docs.Start(middle) < position) low = middle;')
m('D13', 'a separator position belongs to the document it ends', DM, 'within >= LengthOf(low))', 'within > LengthOf(low))')
m('D14', 'a position before the first start is the first document', DM, 'if (within < 0 || within >= LengthOf(low))', 'if (within < -1 || within >= LengthOf(low))')
m('D15', 'the offset equal to the length is accepted', DM, 'if ((ulong)offset >= (ulong)Math.Max(length, 0))', 'if ((ulong)offset > (ulong)Math.Max(length, 0))')
m('D16', 'the position of an offset is start minus offset', DM, 'return _docs.Start(document) + offset;', 'return _docs.Start(document) - offset;')
m('D17', 'an empty document is refused as damage', DM, 'if (length < 0) throw new InvalidDataException', 'if (length <= 0) throw new InvalidDataException')
m('D18', 'the offset of a document is returned from the start of the text', DM, 'offset = within;\n        return low;', 'offset = position;\n        return low;')
m('D19', 'a position that has no document gives offset 0', DM, 'offset = -1;\n            return -1;', 'offset = 0;\n            return -1;')
m('D20', 'a position that has no document gives the document before it', DM, 'offset = -1;\n            return -1;', 'offset = -1;\n            return low;')
m('D21', 'the registration of Of is dropped', DM, 'using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();', '// the registration is dropped')
for k in range(1, 9):
    m('R%02d' % k, 'a member of the map does not register with the reader gate (occurrence %d)' % k, DM, 'using EsaSuffixTree.WideReadScope scope = _tree.EnterReaders();', '// the registration is dropped', nth=k, count=8)
m('D22', 'the name is the name of the next document', DM, 'return _docs.Name(document);', 'return _docs.Name(Math.Min(document + 1, _docs.Count - 1));')
m('D23', 'Start is the length', DM, 'return _docs.Start(document);', 'return LengthOf(document);')
m('D24', 'Length is not checked for the document', DM, 'long length = LengthOf(document);\n        if (length < 0) throw', 'long length = LengthOf(Math.Min(document, 0));\n        if (length < 0) throw')

# ---- the verifier hooks
m('S01', 'the Sections level does not look at the COLLECTION entry', SV, 'file.CheckCollectionEntry();', '_ = file;')
m('S02', 'the CRC of a damaged section is reported with another name', SV, 'SesaFormat.KindCollection => "COLLECTION",', 'SesaFormat.KindCollection => "SECTION",')
m('S03', 'the Structure level does not verify the collection', SV, 'CollectionSection.Open(file)?.Verify(file, docMap);', 'CollectionSection.Open(file)?.ToString();')
m('S04', 'the entry check of the file does nothing', SFILE, 'internal void CheckCollectionEntry() => _ = CollectionSection.Open(this);', 'internal void CheckCollectionEntry() => _ = this;')

EQUIVALENT = {}  # id -> the argument, filled in after the runs
