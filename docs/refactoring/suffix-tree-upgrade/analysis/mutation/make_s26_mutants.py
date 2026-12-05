#!/usr/bin/env python3
"""The hand-made mutants of work package S2.6 (prefix s26_): single-site changes of the long public surface: `IndexLimits` (every constant by one, a row of the table, the quoting), the guard of the 32-bit surface (`EsaSuffixTree.EnsureTextLength`, `IsBeyond32Surface`, the
   constructor and `FromFile`, the checked route of the 32-bit members: `CountOccurrences`, `FindAllOccurrences`, `IsEmpty`, `PrintTree`), the four members of `ISuffixIndexSearch` (`LongCount`, `TryFind`, `Locate`, `EnumerateOccurrences`, the interval of the empty pattern, the
   pages of the sequence), `SuffixIndexFactory.OpenIndex` and the dispatcher, the other refusals that quote the table (`EsaLimits`, the header reader, the Structure level, `IntBridge.ArrayLength`, `IndexLimits.RequireStringLength`, `GetAllSuffixes`, `EsaText.Substring`). A
   `long` to `int` narrowing is a mutant; a boundary-only mutant (the limit itself, one above it) has a test that passes the guard at exactly the limit without allocating (the bridges and predicates are separate functions for that). Writes s26_listed.json (the list that
   run_s25b_mutants.py runs) and checks that every `old` text occurs exactly once in its file.
   usage: make_s26_mutants.py <repo root> <out.json>"""
import json, sys

ROOT = sys.argv[1]
OUT = sys.argv[2]
S = 'src/SuffixTree/Algorithms/SuffixTree.Esa/'
T = 'FullyQualifiedName~SuffixTree.Esa.Tests.'
# stage 1: the classes that own the mutated code; stage 2: every default-set class of the facade, the contract, the API and the views; stage 3: the Large tests of the long entry
F_SEARCH = '(' + T + 'Contract.SearchConformanceTests|' + T + 'Facade.CheckedInt32RouteTests|' + T + 'Facade.OpenIndexTests)'
F_LIMITS = '(' + T + 'Api.IndexLimitsTests|' + T + 'Views.IntBridgeTests|' + T + 'Facade.FacadeInt32LimitTests|' + T + 'Text.TextPreparationTests|' + T + 'Facade.OpenIndexTests)'
F_ROUTE = '(' + T + 'Facade.CheckedInt32RouteTests|' + T + 'Api.IndexLimitsTests|' + T + 'Facade.FacadeInt32LimitTests|' + T + 'Facade.FacadeLifetimeTests)'
F_OPEN = '(' + T + 'Facade.OpenIndexTests|' + T + 'External.SuffixIndexFactoryTests|' + T + 'Contract.SearchConformanceTests)'
F_HEADER = '(' + T + 'Api.IndexLimitsTests|' + T + 'External.SesaReaderCorruptionTests|' + T + 'External.SesaVerifierTests)'
STAGE2 = '(' + T + 'Facade.|' + T + 'Contract.|' + T + 'Api.|' + T + 'Views.|' + T + 'External.SuffixIndexFactoryTests|' + T + 'Text.|' + T + 'Search.|' + T + 'Navigation.PackHeapLimitTests)&FullyQualifiedName!~Facade.FacadeDisposeRaceTests&FullyQualifiedName!~Facade.FacadeFuzzTests&FullyQualifiedName!~Facade.FacadeExhaustiveTests'
STAGE3 = '(' + T + 'Large.OpenIndexLargeTests)'
M = []


# the mutants whose changed branch is reached only by a text above IndexLimits.MaxFacadeText symbols (or by a count above Array.MaxLength): no default-set test can reach it (such a text exists only as a sparse container of the Large category),
# so their stage 2 is a quick class that cannot kill them and they go to stage 3 at once (the argument is in the record of the package)
LARGE_ONLY = {'B12', 'A05', 'A06', 'A07', 'A08', 'A10', 'A12', 'A13', 'A14', 'A15', 'A16', 'B01', 'C01', 'B21', 'B22', 'B25', 'E14', 'E15'}
QUICK = '(' + T + 'Api.IndexLimitsTests)'


def m(id_, desc, file, old, new, filt):
    M.append({'id': 's26_' + id_, 'desc': desc, 'file': S + file, 'old': old, 'new': new, 'filter': filt, 'stage2': QUICK if id_ in LARGE_ONLY else STAGE2, 'stage3': STAGE3})


L = 'IndexLimits.cs'
# ---- the constants of the table
m('D01', 'MaxUkkonenText one above the Core constant', L, 'public const long MaxUkkonenText = SuffixTreeLimits.MaxTextLength;', 'public const long MaxUkkonenText = SuffixTreeLimits.MaxTextLength + 1;', F_LIMITS)
m('D02', 'MaxString one above', L, 'public const long MaxString = 1_073_741_791;', 'public const long MaxString = 1_073_741_792;', F_LIMITS)
m('D03', 'MaxInMemoryText one below', L, 'public const long MaxInMemoryText = 2_147_483_590;', 'public const long MaxInMemoryText = 2_147_483_589;', F_LIMITS)
m('D04', 'MaxFacadeText one above (the 56 become 55)', L, 'public const long MaxFacadeText = 2_147_483_590;', 'public const long MaxFacadeText = 2_147_483_591;', F_LIMITS)
m('D05', 'MaxStructureLevel one below', L, 'public const long MaxStructureLevel = 2_147_483_645;', 'public const long MaxStructureLevel = 2_147_483_644;', F_LIMITS)
m('D06', 'PackHeapLimit doubled', L, 'public const long PackHeapLimit = 1L << 28;', 'public const long PackHeapLimit = 1L << 29;', F_LIMITS)
m('D07', 'MaxContainer4 one above', L, 'public const long MaxContainer4 = uint.MaxValue - 3L;', 'public const long MaxContainer4 = uint.MaxValue - 2L;', F_LIMITS)
m('D08', 'MaxContainer5 one above', L, 'public const long MaxContainer5 = (1L << 40) - 4;', 'public const long MaxContainer5 = (1L << 40) - 3;', F_LIMITS)
# ---- the table, the quoting, the string guard
m('D09', 'the row of MaxContainer5 is missing from the table', L, '        new(nameof(MaxContainer5), MaxContainer5, "a container with 5-byte positions (format 1.1): **format only** until S2.7", "`InvalidDataException` (`POS_WIDTH` 5) until S2.7"),\n', '', F_LIMITS)
m('D10', 'the row of MaxStructureLevel carries the value of MaxContainer4', L, 'new(nameof(MaxStructureLevel), MaxStructureLevel,', 'new(nameof(MaxStructureLevel), MaxContainer4,', F_LIMITS)
m('D11', 'the row of PackHeapLimit is named MaxString', L, 'new(nameof(PackHeapLimit), PackHeapLimit,', 'new(nameof(MaxString), PackHeapLimit,', F_LIMITS)
m('D12', 'Quote writes a colon', L, '$"{name} = {value}"', '$"{name}: {value}"', F_LIMITS)
m('D13', 'TooLong does not quote the table', L, '$"A text of {length} symbols is beyond {subject} ({Quote(name, limit)}); {way}"', '$"A text of {length} symbols is beyond {subject}; {way}"', F_LIMITS)
m('D14', 'RequireStringLength refuses the limit itself', L, 'if (length > MaxString)\n            throw new NotSupportedException(string.Create', 'if (length >= MaxString)\n            throw new NotSupportedException(string.Create', F_LIMITS)
m('D15', 'RequireStringLength accepts one above the limit', L, 'if (length > MaxString)\n            throw new NotSupportedException(string.Create', 'if (length > MaxString + 1)\n            throw new NotSupportedException(string.Create', F_LIMITS)
m('D16', 'RequireStringLength does not quote the table', L, '({Quote(nameof(MaxString), MaxString)}); read the text in blocks (IIndexText.CopyTo)"));\n    }', '(MaxString)); read the text in blocks (IIndexText.CopyTo)"));\n    }', F_LIMITS)
# ---- the guard of the 32-bit surface
E = 'EsaSuffixTree.cs'
m('A01', 'IsBeyond32Surface refuses the limit itself', E, 'internal static bool IsBeyond32Surface(long textLength) => textLength > IndexLimits.MaxFacadeText;', 'internal static bool IsBeyond32Surface(long textLength) => textLength >= IndexLimits.MaxFacadeText;', F_ROUTE)
m('A02', 'IsBeyond32Surface accepts one above the limit', E, 'internal static bool IsBeyond32Surface(long textLength) => textLength > IndexLimits.MaxFacadeText;', 'internal static bool IsBeyond32Surface(long textLength) => textLength > IndexLimits.MaxFacadeText + 1;', F_ROUTE)
m('A03', 'the refusal of the facade quotes the in-memory limit', E, 'IndexLimits.TooLong(textLength, nameof(IndexLimits.MaxFacadeText), IndexLimits.MaxFacadeText,', 'IndexLimits.TooLong(textLength, nameof(IndexLimits.MaxInMemoryText), IndexLimits.MaxFacadeText,', F_LIMITS)
m('A04', 'the refusal of the facade does not name the long API', E, '"use the long API: SuffixIndexFactory.OpenIndex opens the container', '"use SuffixIndexFactory.OpenIndex, which opens the container', F_LIMITS)
m('A05', 'the constructor does not guard the length', E, '        if (!allowBeyond32) EnsureTextLength(index.TextLength);\n        _beyond32', '        _beyond32', F_LIMITS)
m('A06', 'FromFile does not guard the length of the 32-bit entry', E, '            if (!allowBeyond32) EnsureTextLength(file.Header.TextLength);\n            return new EsaSuffixTree(EsaIndex.FromFile(file), null, allowBeyond32, checkedInt32Members: false);', '            return new EsaSuffixTree(EsaIndex.FromFile(file), null, allowBeyond32, checkedInt32Members: false);', F_LIMITS)
m('A07', 'FromFile guards the long entry instead of the 32-bit one', E, '            if (!allowBeyond32) EnsureTextLength(file.Header.TextLength);\n            return new EsaSuffixTree(EsaIndex.FromFile(file), null, allowBeyond32, checkedInt32Members: false);', '            if (allowBeyond32) EnsureTextLength(file.Header.TextLength);\n            return new EsaSuffixTree(EsaIndex.FromFile(file), null, allowBeyond32, checkedInt32Members: false);', F_OPEN)
m('A08', 'the default of FromFile allows the long surface', E, 'internal static EsaSuffixTree FromFile(External.SesaFile file, bool allowBeyond32 = false)', 'internal static EsaSuffixTree FromFile(External.SesaFile file, bool allowBeyond32 = true)', F_OPEN)
m('A09', 'the checked route needs both the flag and the length', E, '_beyond32 = checkedInt32Members || IsBeyond32Surface(index.TextLength);', '_beyond32 = checkedInt32Members && IsBeyond32Surface(index.TextLength);', F_ROUTE)
m('A10', 'a tree of the long entry takes the ordinary route', E, '_beyond32 = checkedInt32Members || IsBeyond32Surface(index.TextLength);', '_beyond32 = checkedInt32Members;', F_ROUTE)
m('A11', 'IsEmpty is true for a text', E, 'return _index.TextLength == 0;', 'return _index.TextLength != 0;', F_SEARCH)
m('A12', 'CountOccurrences(string) takes the checked route for the 32-bit trees', E, 'return _beyond32 ? CountBeyond32(pattern) : _index.CountOccurrences(pattern.AsSpan());', 'return !_beyond32 ? CountBeyond32(pattern) : _index.CountOccurrences(pattern.AsSpan());', F_ROUTE)
m('A13', 'CountOccurrences(span) takes the ordinary route for the long trees', E, 'return _beyond32 ? CountBeyond32(pattern) : _index.CountOccurrences(pattern);', 'return _index.CountOccurrences(pattern);', F_ROUTE)
m('A14', 'FindAllOccurrences(string) takes the ordinary route for the long trees', E, 'return _beyond32 ? FindAllBeyond32(pattern) : _index.FindAllOccurrences(pattern.AsSpan());', 'return _index.FindAllOccurrences(pattern.AsSpan());', F_ROUTE)
m('A15', 'FindAllOccurrences(span) takes the checked route for the 32-bit trees', E, 'return _beyond32 ? FindAllBeyond32(pattern) : _index.FindAllOccurrences(pattern);', 'return !_beyond32 ? FindAllBeyond32(pattern) : _index.FindAllOccurrences(pattern);', F_ROUTE)
m('A16', 'CountBeyond32 narrows the count with a cast', E, 'private int CountBeyond32(ReadOnlySpan<char> pattern) => IntBridge.Length(_index.LongCount(pattern), "EsaSuffixTree.CountOccurrences (the count of the pattern; the 64-bit member is LongCount)");', 'private int CountBeyond32(ReadOnlySpan<char> pattern) => (int)_index.LongCount(pattern);', F_ROUTE)
# ---- the long search members
N = 'EsaSuffixTree.Navigation.cs'
m('B01', 'LongCount narrows with a cast', N, 'return _index.LongCount(pattern);', 'return (int)_index.LongCount(pattern);', F_SEARCH)
m('B02', 'LongCount does not register the call', N, 'public long LongCount(ReadOnlySpan<char> pattern)\n    {\n        using ReadScope scope = Enter();\n', 'public long LongCount(ReadOnlySpan<char> pattern)\n    {\n', F_SEARCH)
m('B03', 'TryFind does not register the call', N, 'public bool TryFind(ReadOnlySpan<char> pattern, out IndexLocus locus)\n    {\n        using ReadScope scope = Enter();\n', 'public bool TryFind(ReadOnlySpan<char> pattern, out IndexLocus locus)\n    {\n', F_SEARCH)
m('B04', 'Locate does not register the call', N, 'public int Locate(ReadOnlySpan<char> pattern, long skip, Span<long> positions)\n    {\n        using ReadScope scope = Enter();\n', 'public int Locate(ReadOnlySpan<char> pattern, long skip, Span<long> positions)\n    {\n', F_SEARCH)
m('B05', 'EnumerateOccurrences does not register the call', N, 'public IEnumerable<long> EnumerateOccurrences(string pattern)\n    {\n        using ReadScope scope = Enter();\n', 'public IEnumerable<long> EnumerateOccurrences(string pattern)\n    {\n', F_SEARCH)
m('B06', 'TryFind starts from the default locus', N, 'return _contract.TryExtendRight(_contract.Root, pattern, out locus);', 'return _contract.TryExtendRight(default, pattern, out locus);', F_SEARCH)
m('B07', 'Locate accepts a negative skip', N, '        ArgumentOutOfRangeException.ThrowIfNegative(skip);\n        return TryInterval(pattern, out long lo, out long hi) ? _index.Locate(lo, hi, skip, positions) : 0;', '        return TryInterval(pattern, out long lo, out long hi) ? _index.Locate(lo, hi, Math.Max(skip, 0), positions) : 0;', F_SEARCH)
m('B08', 'Locate of an absent pattern returns -1', N, '_index.Locate(lo, hi, skip, positions) : 0;', '_index.Locate(lo, hi, skip, positions) : -1;', F_SEARCH)
m('B09', 'Locate skips one more', N, '_index.Locate(lo, hi, skip, positions) : 0;', '_index.Locate(lo, hi, skip + 1, positions) : 0;', F_SEARCH)
m('B10', 'Locate narrows the skip with a cast', N, '_index.Locate(lo, hi, skip, positions) : 0;', '_index.Locate(lo, hi, (int)skip, positions) : 0;', F_SEARCH)
m('B11', 'EnumerateOccurrences accepts a null pattern', N, '        SuffixTreeSearchContracts.EnsureNotNull(pattern, nameof(pattern));\n        if (!TryInterval(pattern, out long lo, out long hi)) return [];\n        IEnumerable<long> sequence', '        pattern ??= string.Empty;\n        if (!TryInterval(pattern, out long lo, out long hi)) return [];\n        IEnumerable<long> sequence', F_SEARCH)
m('B12', 'EnumerateOccurrences of an absent pattern is not empty', N, 'if (!TryInterval(pattern, out long lo, out long hi)) return [];\n        IEnumerable<long> sequence = Occurrences(lo, hi);', 'bool any = TryInterval(pattern, out long lo, out long hi);\n        if (!any) { lo = 0; hi = -1; }\n        IEnumerable<long> sequence = Occurrences(lo, hi);', F_SEARCH)
m('B13', 'the sequence of a tree over a container is not guarded', N, 'return _file is null ? sequence : new GuardedSequence<long>(this, sequence);', 'return sequence;', F_SEARCH)
m('B14', 'the sequence stops after the first page', N, 'if (got < page.Length) yield break;\n            skip += got;', 'if (got <= page.Length) yield break;\n            skip += got;', F_SEARCH)
m('B15', 'the sequence advances by one position per page', N, 'if (got < page.Length) yield break;\n            skip += got;', 'if (got < page.Length) yield break;\n            skip += 1;', F_SEARCH)
m('B16', 'the interval of the empty pattern starts at the empty suffix', N, '        lo = 1;\n        hi = _index.TextLength;\n        return hi >= 1;', '        lo = 0;\n        hi = _index.TextLength;\n        return hi >= 1;', F_SEARCH)
m('B17', 'the interval of the empty pattern ends one rank early', N, '        hi = _index.TextLength;\n        return hi >= 1;', '        hi = _index.TextLength - 1;\n        return hi >= 1;', F_SEARCH)
m('B18', 'the empty pattern finds the empty text', N, 'return hi >= 1;', 'return hi >= 0;', F_SEARCH)
m('B19', 'a pattern that is not empty has the interval of the empty one', N, 'if (!pattern.IsEmpty) return _index.TryMatch(pattern, out lo, out hi);', 'if (pattern.IsEmpty) return _index.TryMatch(pattern, out lo, out hi);', F_SEARCH)
m('B20', 'FindAllBeyond32 counts one position too few', N, 'IntBridge.ArrayLength(hi - lo + 1,', 'IntBridge.ArrayLength(hi - lo,', F_ROUTE)
m('B21', 'FindAllBeyond32 allows an array of int.MaxValue entries (the R10 defect)', N, 'int length = IntBridge.ArrayLength(hi - lo + 1,', 'int length = IntBridge.Length(hi - lo + 1,', F_ROUTE)
m('B22', 'FindAllBeyond32 narrows a position with a cast', N, 'positions[done + i] = IntBridge.Length(page[i],', 'positions[done + i] = (int)page[i] + IntBridge.Length(0,', F_ROUTE)
m('B24', 'FindAllBeyond32 lists the empty pattern in the order of the suffix array', N, '            for (int i = 0; i < all.Length; i++) all[i] = i;\n            return all;', '            for (int i = 0; i < all.Length; i++) all[i] = all.Length - 1 - i;\n            return all;', F_ROUTE)
m('B25', 'FindAllBeyond32 allows an array of int.MaxValue entries for the empty pattern (the R10 defect)', N, 'new int[IntBridge.ArrayLength(_index.TextLength, "EsaSuffixTree.FindAllOccurrences (the list of every position of the text;', 'new int[IntBridge.Length(_index.TextLength, "EsaSuffixTree.FindAllOccurrences (the list of every position of the text;', F_ROUTE)
m('B23', 'FindAllBeyond32 skips the first page entry of every page', N, 'for (int i = 0; i < got; i++) positions[done + i] =', 'for (int i = 1; i < got; i++) positions[done + i] =', F_ROUTE)
# ---- the long entry
O = 'SuffixIndexFactory.cs'
m('C01', 'OpenIndex does not allow the long surface', O, 'External.SesaFile.Open(path, options ?? new EsaOpenOptions()), allowBeyond32: true),', 'External.SesaFile.Open(path, options ?? new EsaOpenOptions()), allowBeyond32: false),', F_OPEN)
m('C02', 'OpenIndex ignores the options', O, 'External.SesaFile.Open(path, options ?? new EsaOpenOptions()), allowBeyond32: true),', 'External.SesaFile.Open(path, new EsaOpenOptions()), allowBeyond32: true),', F_OPEN)
m('C03', 'Open treats a v6 file as unknown', O, 'FileKind.V6 => PersistentSuffixTreeFactory.LoadPersistent(path),', 'FileKind.V6 => throw new InvalidDataException("unknown suffix index kind"),', F_OPEN)
m('C04', 'OpenIndex treats a v6 file as of an unknown kind', O, 'FileKind.V6 => throw new NotSupportedException("the file is a v6 persistent suffix tree', 'FileKind.V6 => throw new InvalidDataException("unknown suffix index kind: the file is a v6 persistent suffix tree', F_OPEN)
m('C05', 'OpenIndex says nothing of the entry that opens a v6 file', O, 'which has a 32-bit surface only: SuffixIndexFactory.Open opens it as ISuffixTree"', 'which has a 32-bit surface only"', F_OPEN)
m('C06', 'the kind of a file of eight bytes is read from fewer', O, 'if (read == 8 && magic.SequenceEqual(External.SesaFormat.Magic)) return FileKind.Sesa;', 'if (read >= 4 && magic[..4].SequenceEqual(External.SesaFormat.Magic[..4])) return FileKind.Sesa;', F_OPEN)
# ---- the other refusals that quote the table
m('E01', 'the in-memory guard refuses the limit itself', 'EsaLimits.cs', 'if (textLength > IndexLimits.MaxInMemoryText)', 'if (textLength >= IndexLimits.MaxInMemoryText)', F_LIMITS)
m('E02', 'the in-memory guard accepts one above the limit', 'EsaLimits.cs', 'if (textLength > IndexLimits.MaxInMemoryText)', 'if (textLength > IndexLimits.MaxInMemoryText + 1)', F_LIMITS)
m('E03', 'the in-memory guard quotes the facade limit', 'EsaLimits.cs', 'IndexLimits.TooLong(textLength, nameof(IndexLimits.MaxInMemoryText),', 'IndexLimits.TooLong(textLength, nameof(IndexLimits.MaxFacadeText),', F_LIMITS)
H = 'External/Sesa/SesaHeaderReader.cs'
m('E04', 'the header reader refuses the limit itself', H, 'if (n < 0 || n > IndexLimits.MaxContainer4)', 'if (n < 0 || n >= IndexLimits.MaxContainer4)', F_HEADER)
m('E05', 'the header reader accepts a negative length', H, 'if (n < 0 || n > IndexLimits.MaxContainer4)', 'if (n < -1 || n > IndexLimits.MaxContainer4)', F_HEADER)
m('E06', 'the header reader accepts one above the limit', H, 'if (n < 0 || n > IndexLimits.MaxContainer4)', 'if (n < 0 || n > IndexLimits.MaxContainer4 + 1)', F_HEADER)
m('E07', 'the header reader does not quote the table', H, ' ({IndexLimits.Quote(nameof(IndexLimits.MaxContainer4), IndexLimits.MaxContainer4)})");', '");', F_HEADER)
V = 'External/Sesa/SesaVerifier.cs'
m('E08', 'the Structure level refuses its limit itself', V, 'if (symbols > IndexLimits.MaxStructureLevel) throw', 'if (symbols >= IndexLimits.MaxStructureLevel) throw', F_HEADER)
m('E09', 'the Structure level accepts one above its limit', V, 'if (symbols > IndexLimits.MaxStructureLevel) throw', 'if (symbols > IndexLimits.MaxStructureLevel + 1) throw', F_HEADER)
m('E10', 'the Structure level does not quote the table', V, ' ({IndexLimits.Quote(nameof(IndexLimits.MaxStructureLevel), IndexLimits.MaxStructureLevel)})");', '");', F_HEADER)
B = 'IntBridge.cs'
m('E11', 'ArrayLength refuses the length of the largest array', B, 'if ((ulong)length > (ulong)Array.MaxLength) ThrowArrayLength(length, member);', 'if ((ulong)length >= (ulong)Array.MaxLength) ThrowArrayLength(length, member);', F_LIMITS)
m('E12', 'ArrayLength is the bound of an int (the R10 defect)', B, 'if ((ulong)length > (ulong)Array.MaxLength) ThrowArrayLength(length, member);', 'if ((ulong)length > (ulong)int.MaxValue) ThrowArrayLength(length, member);', F_LIMITS)
m('E13', 'ArrayLength accepts a negative length', B, 'if ((ulong)length > (ulong)Array.MaxLength) ThrowArrayLength(length, member);', 'if (length > Array.MaxLength) ThrowArrayLength(length, member);', F_LIMITS)
m('E14', 'GetAllSuffixes allocates by the bound of an int (the R10 defect)', 'EsaIndex.Analysis.cs', 'var suffixes = new string[IntBridge.ArrayLength(_length,', 'var suffixes = new string[IntBridge.Length(_length,', F_LIMITS)
m('E15', 'a string of a text of a container is not limited', 'EsaText.cs', '        IndexLimits.RequireStringLength(length);\n', '', F_LIMITS)
m('E16', 'PrintTree of a long tree is not refused', 'EsaSuffixTree.Diagnostics.cs', '        if (_beyond32) throw new NotSupportedException($"EsaSuffixTree.PrintTree:', '        if (false) throw new NotSupportedException($"EsaSuffixTree.PrintTree:', F_ROUTE)
m('E17', 'PrintTree of a 32-bit tree is refused', 'EsaSuffixTree.Diagnostics.cs', '        if (_beyond32) throw new NotSupportedException($"EsaSuffixTree.PrintTree:', '        if (!_beyond32) throw new NotSupportedException($"EsaSuffixTree.PrintTree:', F_ROUTE)
m('E18', 'the writer limit is not the table\'s', 'External/PackedTextFormat.cs', 'internal const long MaxSymbols = IndexLimits.MaxContainer4;', 'internal const long MaxSymbols = IndexLimits.MaxContainer4 - 1;', F_LIMITS)
m('E19', 'the heap limit of the pack is not the table\'s', 'EsaNavigationPack.cs', 'internal const long PackHeapLimit = IndexLimits.PackHeapLimit;', 'internal const long PackHeapLimit = IndexLimits.PackHeapLimit + 1;', F_LIMITS)
m('E20', 'the note of the contract quotes another limit', 'EsaSuffixIndex.cs', 'private static readonly string PackHeapLimitText = IndexLimits.PackHeapLimit.ToString(', 'private static readonly string PackHeapLimitText = IndexLimits.MaxString.ToString(', F_LIMITS)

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
