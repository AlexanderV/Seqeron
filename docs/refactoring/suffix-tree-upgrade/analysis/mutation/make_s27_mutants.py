#!/usr/bin/env python3
"""The hand-made mutants of work package S2.7 (prefix s27_): single-site changes of the container 1.1 code: the header reader (the position width, the limits of the text length, the padding of the 5-byte sections, the widths of the sections, the codecs
   of the LCP array, the version word and its features), the writer of the header page (the minor version), the readers of a container at width 5 (`SesaFile`: the rules that were equivalent while the width was refused: the five mutants F02, F05 (S2.3), F10 (S2.4), F09, F11
   (S2.5) are ported here as F01 - F05 and must be killed), the generic Structure pass (every narrowing of a 40-bit entry to 32 bits is a mutant: it is killed by an entry that has a bit above 2^32), the refusals that quote the table (`IndexLimits.BuilderTooLong`, the dispatcher).
   A boundary-only mutant has a test that passes the guard at exactly the limit without allocating; a mutant that only a container above 2^32 - 2 symbols can show goes to stage 3 (the Large tests over sparse shells). Writes s27_listed.json (the list that run_s25b_mutants.py runs)
   and checks that every `old` text occurs exactly once in its file.
   usage: make_s27_mutants.py <repo root> <out.json>"""
import json, sys

ROOT = sys.argv[1]
OUT = sys.argv[2]
S = 'src/SuffixTree/Algorithms/SuffixTree.Esa/'
T = 'FullyQualifiedName~SuffixTree.Esa.Tests.'
F_HEADER = '(' + T + 'External.SesaWidth5HeaderTests|' + T + 'External.SesaFrozen10ReaderTests|' + T + 'External.SesaReaderIsolationTests|' + T + 'External.SesaReaderCorruptionTests|' + T + 'External.Sesa5RoundTripTests|' + T + 'External.GoldenContainerTests|' + T + 'Api.IndexLimitsTests)'
F_STRUCT = '(' + T + 'External.SesaWidth5StructureTests|' + T + 'External.SesaVerifierTests|' + T + 'External.SesaReaderIsolationTests|' + T + 'External.SesaReaderCorruptionTests)'
F_FILE = '(' + T + 'External.SesaWidth5HeaderTests|' + T + 'Navigation.ContainerPackWidth5Tests|' + T + 'Contract.IndexConformanceTests|' + T + 'Contract.SearchConformanceTests|' + T + 'External.SesaWidth5StructureTests|' + T + 'External.SesaRmqEntryOpenTests)'
F_LIMITS = '(' + T + 'External.BuilderRefusalNamesTests|' + T + 'Api.IndexLimitsTests|' + T + 'Facade.FacadeInt32LimitTests|' + T + 'Facade.OpenIndexTests|' + T + 'External.GoldenContainerTests|' + T + 'External.PackedTextWriterTests|' + T + 'External.DistTests)'
# stage 2: every default-set class that reads or writes a container (the sets of S2.5 and S2.6 that run the reader), the width-5 conformance, the navigation pack
STAGE2 = ('(' + T + 'External.Sesa|' + T + 'Contract.|' + T + 'Navigation.|' + T + 'Facade.OpenIndexTests|' + T + 'Facade.FacadeInt32LimitTests|' + T + 'Views.|' + T + 'Api.|' + T + 'Large.Sesa5|' + T + 'Large.SparseContainerTests)'
          '&FullyQualifiedName!~Facade.FacadeDisposeRaceTests&FullyQualifiedName!~Exhaustive&FullyQualifiedName!~SesaReaderCostTests&FullyQualifiedName!~SesaResume')
# the two Structure-level tests of LargeRedTests are red on the unmutated code until S2.8 (large_expected_red.txt): a failure of theirs says nothing about a mutant, so they are left out of the filter of stage 3
STAGE3 = '(' + T + 'Large.LargeRedTests|' + T + 'Large.Width5HeaderLargeTests|' + T + 'Large.OpenIndexLargeTests)&FullyQualifiedName!~LargeRedTests.Width4_TheStructure&FullyQualifiedName!~LargeRedTests.Width5_TheStructure'
M = []
# the mutants whose changed branch is reached only by a text of 2^32 - 1 symbols or more (a sparse shell of the Large category): their stage 2 is a quick class that cannot kill them and they go to stage 3 at once
LARGE_ONLY = {'H28', 'H29', 'H31'}
QUICK = '(' + T + 'Api.IndexLimitsTests)'


def m(id_, desc, file, old, new, filt):
    M.append({'id': 's27_' + id_, 'desc': desc, 'file': S + file, 'old': old, 'new': new, 'filter': filt, 'stage2': QUICK if id_ in LARGE_ONLY else STAGE2, 'stage3': STAGE3})


HR = 'External/Sesa/SesaHeaderReader.cs'
# ---- the position width and the length of the text
m('H01', 'POS_WIDTH 9 is the unsupported width, not 8', HR, 'if (posWidth == 8) throw new NotSupportedException(', 'if (posWidth == 9) throw new NotSupportedException(', F_HEADER)
m('H02', 'POS_WIDTH 5 is refused', HR, 'if (posWidth is not (4 or 5)) throw', 'if (posWidth is not 4) throw', F_HEADER)
m('H03', 'POS_WIDTH 6 is opened', HR, 'if (posWidth is not (4 or 5)) throw', 'if (posWidth is not (4 or 5 or 6)) throw', F_HEADER)
m('H04', 'the limit of the text of width 5 is the limit of width 4', HR, 'long maxText = posWidth == 5 ? IndexLimits.MaxContainer5 : IndexLimits.MaxContainer4;', 'long maxText = posWidth == 5 ? IndexLimits.MaxContainer4 : IndexLimits.MaxContainer4;', F_HEADER)
m('H05', 'the limit of the text of width 4 is the limit of width 5', HR, 'long maxText = posWidth == 5 ? IndexLimits.MaxContainer5 : IndexLimits.MaxContainer4;', 'long maxText = posWidth == 5 ? IndexLimits.MaxContainer5 : IndexLimits.MaxContainer5;', F_HEADER)
m('H06', 'the text of exactly the limit is refused', HR, 'if (n < 0 || n > maxText) throw', 'if (n < 0 || n >= maxText) throw', F_HEADER)
m('H07', 'the empty text is refused', HR, 'if (n < 0 || n > maxText) throw', 'if (n < 1 || n > maxText) throw', F_HEADER)
m('H08', 'a negative text length is not refused by this check', HR, 'if (n < 0 || n > maxText) throw', 'if (n > maxText) throw', F_HEADER)
m('H09', 'the refusal of width 5 quotes the limit of width 4', HR, 'IndexLimits.Quote(posWidth == 5 ? nameof(IndexLimits.MaxContainer5) : nameof(IndexLimits.MaxContainer4), maxText)', 'IndexLimits.Quote(posWidth == 5 ? nameof(IndexLimits.MaxContainer4) : nameof(IndexLimits.MaxContainer5), maxText)', F_HEADER)
# ---- the padding of the 5-byte sections
m('H10', 'a section of width 5 has no padding', HR, 'int padding = SesaFormat.PaddingFor(posWidth);', 'int padding = 0;', F_HEADER)
m('H11', 'the padding of SA is not checked to be zero', HR, '        CheckPadding(p, sa, "SA", padding);\n', '', F_HEADER)
m('H12', 'the padding of CHILD is not checked to be zero', HR, '        CheckPadding(p, child, "CHILD", padding);\n', '', F_HEADER)
m('H13', 'the padding of LCP_OVERFLOW is not checked to be zero', HR, '            CheckPadding(p, overflow, "LCP_OVERFLOW", padding);\n', '', F_HEADER)
m('H14', 'the padding of PSI is not checked to be zero', HR, '            CheckPadding(p, psi, "PSI", padding);\n', '', F_HEADER)
m('H15', 'the first byte of the padding is not looked at', HR, 'new ReadOnlySpan<byte>(p + s.Offset + s.Length - padding, padding).IndexOfAnyExcept((byte)0) >= 0', 'new ReadOnlySpan<byte>(p + s.Offset + s.Length - padding + 1, padding - 1).IndexOfAnyExcept((byte)0) >= 0', F_HEADER)
m('H16', 'the last byte of the padding is not looked at', HR, 'new ReadOnlySpan<byte>(p + s.Offset + s.Length - padding, padding).IndexOfAnyExcept((byte)0) >= 0', 'new ReadOnlySpan<byte>(p + s.Offset + s.Length - padding, padding - 1).IndexOfAnyExcept((byte)0) >= 0', F_HEADER)
m('H17', 'the padding check reads one byte of data before it', HR, 'new ReadOnlySpan<byte>(p + s.Offset + s.Length - padding, padding).IndexOfAnyExcept((byte)0) >= 0', 'new ReadOnlySpan<byte>(p + s.Offset + s.Length - padding - 1, padding).IndexOfAnyExcept((byte)0) >= 0', F_HEADER)
m('H18', 'the byte 0 of the padding is allowed to be set (the index of the first byte that differs from 0 may be 0)', HR, 'IndexOfAnyExcept((byte)0) >= 0) throw new InvalidDataException($"the {padding} bytes of padding', 'IndexOfAnyExcept((byte)0) > 0) throw new InvalidDataException($"the {padding} bytes of padding', F_HEADER)
m('H19', 'CheckPadding returns early for no padding (an empty span has no byte that differs from zero)', HR, '        if (padding == 0) return;\n', '', F_HEADER)
m('H20', 'the length of a section of width 5 may be longer than the entries and the padding', HR, 'if (s.Length != (count * width) + padding) throw', 'if (s.Length < (count * width) + padding) throw', F_HEADER)
m('H21', 'the length of a section of width 5 does not include the padding', HR, 'if (s.Length != (count * width) + padding) throw', 'if (s.Length != (count * width)) throw', F_HEADER)
# ---- the widths of the sections at width 5
m('H22', 'SA is checked at width 4', HR, 'CheckArray(sa, "SA", rows, posWidth, 1, padding);', 'CheckArray(sa, "SA", rows, 4, 1, padding);', F_HEADER)
m('H23', 'CHILD is checked at width 4', HR, 'CheckArray(child, "CHILD", rows, posWidth, child.Codec, padding);', 'CheckArray(child, "CHILD", rows, 4, child.Codec, padding);', F_HEADER)
m('H24', 'PSI is checked at width 4', HR, 'CheckArray(psi, "PSI", rows, posWidth, 1, padding);', 'CheckArray(psi, "PSI", rows, 4, 1, padding);', F_HEADER)
m('H25', 'the pairs of LCP_OVERFLOW are 8 bytes at every width', HR, 'CheckArray(overflow, "LCP_OVERFLOW", escapes, 2 * posWidth, 1, padding);', 'CheckArray(overflow, "LCP_OVERFLOW", escapes, 8, 1, padding);', F_HEADER)
m('H26', 'the tagged CHILD codec is accepted at width 5', HR, 'if (posWidth == 5 && child.Codec == SesaFormat.ChildCodecTagged) throw', 'if (posWidth == 7 && child.Codec == SesaFormat.ChildCodecTagged) throw', F_HEADER)
m('H27', 'the tagged CHILD codec is refused at width 4', HR, 'if (posWidth == 5 && child.Codec == SesaFormat.ChildCodecTagged) throw', 'if (posWidth == 4 && child.Codec == SesaFormat.ChildCodecTagged) throw', F_HEADER)
# ---- the LCP codecs and the limit of codec 3
m('H28', 'LRS_DEPTH of exactly 2^32 - 2 is refused for LCP codec 3', HR, 'lrsDepth > uint.MaxValue - 1L) throw', 'lrsDepth >= uint.MaxValue - 1L) throw', F_HEADER)
m('H29', 'LRS_DEPTH of 2^32 - 1 is accepted for LCP codec 3', HR, 'lrsDepth > uint.MaxValue - 1L) throw', 'lrsDepth > uint.MaxValue) throw', F_HEADER)
m('H30', 'LCP codec 4 is refused', HR, 'if (lcp.Codec is < 1 or > SesaFormat.LcpCodecU64) throw', 'if (lcp.Codec is < 1 or > 3) throw', F_HEADER)
m('H31', 'LCP codec 4 is refused for a depth above 2^32 - 2', HR, 'if (lcpKind == LcpKind.U32 && lrsDepth > uint.MaxValue - 1L) throw', 'if (lcpKind is LcpKind.U32 or LcpKind.U64 && lrsDepth > uint.MaxValue - 1L) throw', F_HEADER)
m('H32', 'LCP codec 5 is opened', HR, 'if (lcp.Codec is < 1 or > SesaFormat.LcpCodecU64) throw', 'if (lcp.Codec is < 1 or > 5) throw', F_HEADER)
m('H33', 'LCP codec 0 is opened', HR, 'if (lcp.Codec is < 1 or > SesaFormat.LcpCodecU64) throw', 'if (lcp.Codec is < 0 or > SesaFormat.LcpCodecU64) throw', F_HEADER)
m('H34', 'LCP codec 4 is read as 32-bit entries', HR, 'lcp.Codec switch { 1 => LcpKind.U8, 2 => LcpKind.U16, 3 => LcpKind.U32, _ => LcpKind.U64 }', 'lcp.Codec switch { 1 => LcpKind.U8, 2 => LcpKind.U16, _ => LcpKind.U32 }', F_HEADER)
m('H35', 'LCP codec 4 has 4-byte entries', HR, 'lcp.Codec switch { 1 => 1, 2 => 2, 3 => 4, _ => 8 }', 'lcp.Codec switch { 1 => 1, 2 => 2, 3 => 4, _ => 4 }', F_HEADER)
m('H36', 'LCP codec 4 may have an overflow list', HR, '(lcpKind is LcpKind.U32 or LcpKind.U64 && escapes != 0)', '(lcpKind == LcpKind.U32 && escapes != 0)', F_HEADER)
# ---- the version word
m('H37', 'the version word is not checked', HR, '        CheckVersionWord(major, minor, posWidth, lcp.Codec, sections);\n', '', F_HEADER)
m('H38', 'a later minor than 1.1 with a feature of 1.1 is damage', HR, 'if (feature is not null && minor == SesaFormat.VersionMinor) throw', 'if (feature is not null && minor != SesaFormat.VersionMinor11) throw', F_HEADER)
m('H39', 'a later minor than 1.1 without a feature is damage', HR, 'if (feature is null && minor == SesaFormat.VersionMinor11 && !SesaFormat.HasSectionOf11(sections)) throw', 'if (feature is null && minor >= SesaFormat.VersionMinor11 && !SesaFormat.HasSectionOf11(sections)) throw', F_HEADER)
m('H40', 'a section of 1.1 does not justify minor version 1', HR, 'if (feature is null && minor == SesaFormat.VersionMinor11 && !SesaFormat.HasSectionOf11(sections)) throw', 'if (feature is null && minor == SesaFormat.VersionMinor11) throw', F_HEADER)
m('H41', 'minor version 1 without a feature is accepted', HR, 'if (feature is null && minor == SesaFormat.VersionMinor11 && !SesaFormat.HasSectionOf11(sections)) throw', 'if (false) throw', F_HEADER)
m('H42', 'width 5 with minor version 0 is accepted', HR, 'if (feature is not null && minor == SesaFormat.VersionMinor) throw', 'if (false) throw', F_HEADER)
# ---- the writer of the header page
SF = 'External/Sesa/SesaFormat.cs'
m('W01', 'the writer says 1.0 for every container', SF, 'is null && !HasSectionOf11(sections) ? VersionMinor : VersionMinor11', 'is null && !HasSectionOf11(sections) ? VersionMinor : VersionMinor', F_HEADER)
m('W02', 'the writer says 1.1 for every container', SF, 'is null && !HasSectionOf11(sections) ? VersionMinor : VersionMinor11', 'is null && !HasSectionOf11(sections) ? VersionMinor11 : VersionMinor11', F_HEADER)
m('W03', 'the writer says 1.0 for a section of 1.1', SF, 'is null && !HasSectionOf11(sections) ? VersionMinor : VersionMinor11', 'is null ? VersionMinor : VersionMinor11', F_HEADER)
m('W04', 'POS_WIDTH 4 is a feature of 1.1', SF, 'if (posWidth == 5) return "POS_WIDTH is 5";', 'if (posWidth == 4) return "POS_WIDTH is 5";', F_HEADER)
m('W05', 'LCP codec 3 is a feature of 1.1', SF, 'return lcpCodec == LcpCodecU64 ? "LCP codec 4" : null;', 'return lcpCodec >= 3 ? "LCP codec 4" : null;', F_HEADER)
m('W06', 'a section of width 4 has padding', SF, 'internal static int PaddingFor(int posWidth) => posWidth == 5 ? Padding5 : 0;', 'internal static int PaddingFor(int posWidth) => posWidth >= 4 ? Padding5 : 0;', F_HEADER)
m('W07', 'the padding is 4 bytes', SF, 'internal const int Padding5 = PosReader.Padding40;', 'internal const int Padding5 = 4;', F_HEADER)
m('W08', 'a section of kind 15 is not a section of 1.1', SF, 'if (s.Kind is KindDocMap or KindChildEsc) return true;', 'if (s.Kind is KindDocMap) return true;', F_HEADER)
m('W09', 'the LCP codec of the table is read from the SA section', SF, 'if (s.Kind == KindLcp) return s.Codec;', 'if (s.Kind == KindSa) return s.Codec;', F_HEADER)
m('W10', 'DOCMAP is kind 16', SF, 'internal const int KindDocMap = 14;', 'internal const int KindDocMap = 16;', F_HEADER)
m('W11', 'LCP codec 4 is codec 5', SF, 'internal const int LcpCodecU64 = 4;', 'internal const int LcpCodecU64 = 5;', F_HEADER)
# ---- the container at width 5 (the five mutants that were equivalent while the width was refused: S2.3 F02 and F05, S2.4 F10, S2.5 F09 and F11)
FL = 'External/Sesa/SesaFile.cs'
m('F01', 'S2.3 F02: the 32-bit views for every width', FL, 'bool narrow = n < int.MaxValue && posWidth == 4 && parsed.LcpKind != LcpKind.U64;', 'bool narrow = n < int.MaxValue && parsed.LcpKind != LcpKind.U64;', F_FILE)
m('F02', 'S2.3 F05: the wide LCP array takes the width 4 for width 5', FL, '_lcp = CompactLcp.FromMappedWide(parsed.LcpKind, n + 1, data + parsed.Lcp.Offset, pairs, parsed.Lcp.Param0, posWidth, isChecked);', '_lcp = CompactLcp.FromMappedWide(parsed.LcpKind, n + 1, data + parsed.Lcp.Offset, pairs, parsed.Lcp.Param0, 4, isChecked);', F_FILE)
m('F03', 'S2.4 F10: the wide sections have the stored width 4', FL, 'new(IsChecked, _parsed.Header.PosWidth, _parsed.LcpKind,', 'new(IsChecked, 4, _parsed.LcpKind,', F_FILE)
m('F04', 'S2.5 F09: the RMQ length of a 5-byte section has no padding', FL, 'int padding = posWidth == 5 ? PosReader.Padding40 : 0;', 'int padding = 0;', F_FILE)
m('F05', 'S2.5 F11: the RMQ view is made at the width 4 for a 5-byte container', FL, 'SaView.FromMapped(_data + rmq.Offset, expected, posWidth, IsChecked)', 'SaView.FromMapped(_data + rmq.Offset, expected, 4, IsChecked)', F_FILE)
m('F06', 'the PSI view is made at the width 4', FL, 'SaView.FromMapped(_data + p.Offset, n + 1, posWidth, IsChecked)', 'SaView.FromMapped(_data + p.Offset, n + 1, 4, IsChecked)', F_FILE)
m('F07', 'the padding of the RMQ section is not checked to be zero', FL, 'if (padding > 0 && new ReadOnlySpan<byte>(_data + rmq.Offset + rmq.Length - padding, padding).IndexOfAnyExcept((byte)0) >= 0) throw', 'if (false && new ReadOnlySpan<byte>(_data + rmq.Offset + rmq.Length - padding, padding).IndexOfAnyExcept((byte)0) >= 0) throw', F_FILE)
m('F08', 'the last byte of the padding of the RMQ section is not looked at', FL, '(_data + rmq.Offset + rmq.Length - padding, padding).IndexOfAnyExcept', '(_data + rmq.Offset + rmq.Length - padding, padding - 1).IndexOfAnyExcept', F_FILE)
m('F09', 'PsiPointer of a container of width 5 is a pointer', FL, 'if (_parsed.Header.PosWidth != 4) throw new NotSupportedException("the PSI section has 5-byte entries', 'if (_parsed.Header.PosWidth == 9) throw new NotSupportedException("the PSI section has 5-byte entries', F_FILE)
# ---- the Structure pass at the stored width
V = 'External/Sesa/SesaVerifier.cs'
m('V01', 'Structure reads a container of width 5 as width 4', V, 'if (file.Parsed.Header.PosWidth == 5) CheckStructure<Pos40<TrustedAccess>>(file);', 'if (file.Parsed.Header.PosWidth == 9) CheckStructure<Pos40<TrustedAccess>>(file);', F_STRUCT)
m('V02', 'the reader of the 4-byte entries is the 5-byte one and the other way round', V, 'if (typeof(TPos) == typeof(Pos40<TrustedAccess>)) return (TPos)(object)new Pos40<TrustedAccess>(section, count);', 'if (typeof(TPos) == typeof(Pos32<TrustedAccess>)) return (TPos)(object)new Pos40<TrustedAccess>(section, count);', F_STRUCT)
m('V03', 'the suffix array is read at the offset of the child table', V, 'TPos sa = Positions<TPos>(file.Data + ps.Sa.Offset, rows);', 'TPos sa = Positions<TPos>(file.Data + ps.Child.Offset, rows);', F_STRUCT)
m('V04', 'SA[0] is compared as 32 bits', V, 'if (first != (ulong)n) throw', 'if ((int)first != n) throw', F_STRUCT)
m('V05', 'an entry of the suffix array is narrowed before its range is checked', V, 'if (stored >= (ulong)n) throw', 'if ((int)stored >= n) throw', F_STRUCT)
m('V06', 'the Phi pass reads the predecessor of the rank itself', V, 'phi[p - c0] = (int)sa.Get(r - 1);', 'phi[p - c0] = (int)sa.Get(r);', F_STRUCT)
m('V07', 'a PSI entry is compared as 32 bits', V, 'else if (psi.Get(previousRank) != (ulong)r)', 'else if ((int)psi.Get(previousRank) != r)', F_STRUCT)
m('V08', 'PSI[0] is compared as 32 bits', V, 'if (hasPsi && psi.Get(0) != 0) throw', 'if (hasPsi && (int)psi.Get(0) != 0) throw', F_STRUCT)
m('V09', 'the last PSI entry is compared as 32 bits', V, 'if (hasPsi && psi.Get(previousRank) != 0) throw', 'if (hasPsi && (int)psi.Get(previousRank) != 0) throw', F_STRUCT)
m('V10', 'a cell of the child table is compared as 32 bits', V, 'if (stored != (uint)value) throw', 'if ((int)stored != value) throw', F_STRUCT)
m('V11', 'the empty cells of a table of 5-byte entries are counted as 32 bits', V, 'if (cells.Get(i) != 0) total++;', 'if ((int)cells.Get(i) != 0) total++;', F_STRUCT)
m('V12', 'the table of 5-byte cells is counted as 4-byte cells', V, 'long nonZero = TPos.ElementBytes == 4 ?', 'long nonZero = TPos.ElementBytes == 5 ?', F_STRUCT)
m('V13', 'SA[0] of the empty text is compared as 32 bits', V, 'if (sa.Get(0) != 0) throw new InvalidDataException("the suffix array of an empty text', 'if ((int)sa.Get(0) != 0) throw new InvalidDataException("the suffix array of an empty text', F_STRUCT)
m('V14', 'PSI[0] of the empty text is compared as 32 bits', V, 'if (hasPsi && (psi.Get(0) != 0 || ps.Psi!.Param0 != 0)) throw', 'if (hasPsi && ((int)psi.Get(0) != 0 || ps.Psi!.Param0 != 0)) throw', F_STRUCT)
m('V15', 'the child cell 0 of the empty text is compared as 32 bits', V, 'if (child.Get(0) != 0) throw', 'if ((int)child.Get(0) != 0) throw', F_STRUCT)
m('V16', 'the PSI view of the pass is made at the child offset', V, 'TPos psi = hasPsi ? Positions<TPos>(file.Data + ps.Psi!.Offset, rows) : default;', 'TPos psi = hasPsi ? Positions<TPos>(file.Data + ps.Child.Offset, rows) : default;', F_STRUCT)
m('V17', 'the rows of the section readers are n instead of n + 1', V, 'long rows = n + 1L;\n        TPos sa', 'long rows = n;\n        TPos sa', F_STRUCT)
# ---- the refusals that quote the table
L = 'IndexLimits.cs'
m('L01', 'the refusal of the builder quotes the limit of width 5', L, 'builds a text of at most {Quote(nameof(MaxContainer4), MaxContainer4)} symbols");', 'builds a text of at most {Quote(nameof(MaxContainer5), MaxContainer5)} symbols");', F_LIMITS)
m('L02', 'the writer refusal names the option when the limit is the table\'s', L, 'limit == MaxContainer4\n            ? BuilderTooLong(length)', 'limit != MaxContainer4\n            ? BuilderTooLong(length)', F_LIMITS)
m('L03', 'the writer refusal does not give the option\'s value', L, 'Quote("PackedTextWriterOptions.MaxSymbols", limit)', 'Quote("PackedTextWriterOptions.MaxSymbols", MaxContainer4)', F_LIMITS)
m('L04', 'the row of MaxContainer5 still says format only', L, 'what the reader opens (`SuffixIndexFactory.OpenIndex`); the builder does not write it', 'format only (`SuffixIndexFactory.OpenIndex`); the builder does not write it', F_LIMITS)
m('L05', 'the writer\'s text reports the length of the table', L, '$"{length} symbols: the builder writes 4-byte positions', '$"{length + 1} symbols: the builder writes 4-byte positions', F_LIMITS)
m('L06', 'the PackedTextWriter ignores its option in the message', 'External/PackedTextWriter.cs', 'IndexLimits.BuilderTooLong(n, options.MaxSymbols)', 'IndexLimits.BuilderTooLong(n)', F_LIMITS)
m('L07', 'the guard of BuildIsa refuses the limit itself', 'External/Dist.cs', 'if (n > IndexLimits.MaxContainer4) throw new NotSupportedException(IndexLimits.BuilderTooLong(n));\n        var mapper = new IsaMapper(n);', 'if (n >= IndexLimits.MaxContainer4) throw new NotSupportedException(IndexLimits.BuilderTooLong(n));\n        var mapper = new IsaMapper(n);', F_LIMITS)
m('L08', 'the guard of BuildPhi accepts one above the limit', 'External/Dist.cs', 'if (n > IndexLimits.MaxContainer4) throw new NotSupportedException(IndexLimits.BuilderTooLong(n));\n        var mapper = new PhiMapper(n);', 'if (n > IndexLimits.MaxContainer4 + 1) throw new NotSupportedException(IndexLimits.BuilderTooLong(n));\n        var mapper = new PhiMapper(n);', F_LIMITS)
m('L09', 'the stage PH1 does not say the limit by name', 'External/Dcs/ExternalDcs.cs', 'throw new NotSupportedException(IndexLimits.BuilderTooLong(text.Length))', 'throw new NotSupportedException($"{text.Length} symbols: positions are 32-bit")', F_LIMITS)
m('L10', 'the stage PH5 does not say the limit by name', 'External/Child/ChildScan.cs', 'throw new NotSupportedException(IndexLimits.BuilderTooLong(n))', 'throw new NotSupportedException($"{n} symbols: positions are 32-bit")', F_LIMITS)
m('L11', 'the stage PH6 (BWT) does not say the limit by name', 'External/Ph6/BwtPass.cs', 'throw new NotSupportedException(IndexLimits.BuilderTooLong(n))', 'throw new NotSupportedException($"{n} symbols: positions are 32-bit")', F_LIMITS)
m('L12', 'NodeCountLong narrows to 32 bits', 'EsaSuffixTree.cs', 'return _statistics.NodeCount;\n        }\n    }\n\n    /// <inheritdoc />\n    public int LeafCount', 'return (int)_statistics.NodeCount;\n        }\n    }\n\n    /// <inheritdoc />\n    public int LeafCount', F_LIMITS)
m('L13', 'NodeCountLong does not check the disposal', 'EsaSuffixTree.cs', 'public long NodeCountLong\n    {\n        get\n        {\n            using ReadScope scope = Enter();\n', 'public long NodeCountLong\n    {\n        get\n        {\n', F_LIMITS)
m('L14', 'the long entry names the wrong limit for a v6 file', 'SuffixIndexFactory.cs', '{IndexLimits.Quote(nameof(IndexLimits.MaxUkkonenText), IndexLimits.MaxUkkonenText)}', '{IndexLimits.Quote(nameof(IndexLimits.MaxString), IndexLimits.MaxString)}', '(' + T + 'External.GoldenContainerTests|' + T + 'Facade.OpenIndexTests)')

ids = [x['id'] for x in M]
assert len(ids) == len(set(ids)), 'duplicate ids'
bad = []
for x in M:
    text = open(ROOT + '/' + x['file']).read()
    if text.count(x['old']) != 1:
        bad.append((x['id'], text.count(x['old'])))
if bad:
    sys.exit('old text not unique: %s' % bad)
json.dump(M, open(OUT, 'w'), indent=1)
print('%d mutants written to %s' % (len(M), OUT))
