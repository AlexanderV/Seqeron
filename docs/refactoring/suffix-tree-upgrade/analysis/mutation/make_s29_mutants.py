#!/usr/bin/env python3
"""The hand-made mutants of work package S2.9 (prefix s29_): single-site changes of the code of the packed text of the in-memory index: the builder (provisional codes, the blocks of 8,192 symbols, the repack from three bits to the width of the alphabet,
   the padding, the shrink), the handle and its lifetime (`PackedDnaText`, `PackedStorage`: the owners, the free, the finalizer), the readers (`PackedPtrText`, `PackedLcpText`, `PackedTextSymbols`: the bit arithmetic, which is also where a `long` to `int` narrowing is),
   the kernel entries and the typed form (`SaisKernel`, `LcpKernel`), and the index and tree built on top (`EsaIndex`, `EsaIndex.Search`: `DescendPacked`, `EsaSuffixTree`). A boundary-only mutant has a test that passes the guard at exactly the limit without allocating.
   Writes the list that run_s25b_mutants.py runs and checks that every `old` text occurs exactly once in its file.
   usage: make_s29_mutants.py <repo root> <out.json>"""
import json, sys

ROOT = sys.argv[1]
OUT = sys.argv[2]
S = 'src/SuffixTree/Algorithms/SuffixTree.Esa/'
T = 'FullyQualifiedName~SuffixTree.Esa.Tests.'
F_TEXT = '(' + T + 'Packed.PackedDnaTextTests|' + T + 'Packed.PackedStorageTests)'
F_INDEX = '(' + T + 'Packed.PackedIndexTests|' + T + 'Packed.PackedStorageTests)'
F_KERNEL = '(' + T + 'Packed.PackedKernelTests|' + T + 'Packed.PackedStorageTests)'
F_ALL = '(' + T + 'Packed.)'
STAGE2 = ('(' + T + 'Packed.|' + T + 'Contract.|' + T + 'Kernels.|' + T + 'Tree.|' + T + 'Api.|' + T + 'Text.|' + T + 'Sais.|' + T + 'Lcp.|' + T + 'Facade.FacadeLifetimeTests|' + T + 'Facade.FacadeSharedIndexTests|' + T + 'Facade.FacadeSurfaceTests)'
          '&FullyQualifiedName!~Exhaustive&FullyQualifiedName!~KernelHeavyTests')
# the mutants of the files that only the packed text uses are judged in stage 2 by the packed classes, the conformance engine of the packed tree and the lifetime classes of the facade; the mutants of the shared kernels (SaisKernel, LcpKernel) by
# the default-set classes of the kernels, the contract, the tree and the API
STAGE2_PACKED = ('(' + T + 'Packed.|esa-packed-text|' + T + 'Facade.FacadeLifetimeTests|' + T + 'Facade.FacadeSharedIndexTests|' + T + 'Facade.FacadeSurfaceTests)')
SHARED = ('SaisKernel.cs', 'LcpKernel.cs', 'LcpKernel.Direct.cs')
M = []


def m(id_, desc, file, old, new, filt=F_ALL):
    M.append({'id': 's29_' + id_, 'desc': desc, 'file': S + file, 'old': old, 'new': new, 'filter': filt, 'stage2': STAGE2 if file in SHARED else STAGE2_PACKED, 'stage3': '(' + T + 'Packed.PackedIndexTests)'})


B = 'PackedTextBuilder.cs'
# ---- the builder: provisional codes, blocks, the repack
m('B01', 'the second block of a text is packed at the offset of two bits per symbol', B, 'long offset = _packed * ProvisionalBits / 8;', 'long offset = _packed * (ProvisionalBits - 1) / 8;', F_TEXT)
m('B02', 'the stage is flushed one symbol late (the block overruns)', B, 'if (_staged == Block) Flush();', 'if (_staged > Block) Flush();', F_TEXT)
m('B03', 'the block of the stage is 8,190 symbols, not a multiple of eight', B, 'private const int Block = 8192;', 'private const int Block = 8190;', F_TEXT)
m('B04', 'the last symbols of the stage are not flushed at the end', B, '        Flush();\n        char[] letters', '        char[] letters', F_TEXT)
m('B05', 'a text that is exactly as long as announced is refused', B, 'if (count > _length - _appended) throw', 'if (count >= _length - _appended) throw', F_TEXT)
m('B06', 'the appended symbols are not counted', B, '        _appended += count;\n', '', F_TEXT)
m('B07', 'fewer symbols than announced are accepted', B, 'if (_appended != _length) throw new InvalidOperationException($"{_appended} symbols were appended', 'if (_appended > _length) throw new InvalidOperationException($"{_appended} symbols were appended', F_TEXT)
m('B08', 'a ninth letter is accepted by the scan (it fails later, as an index error)', B, 'if (_letters == PackedDnaText.MaxLetters) throw', 'if (_letters > PackedDnaText.MaxLetters) throw', F_TEXT)
m('B09', 'the provisional codes are not mapped to the dense ones', B, 'rank[provisional] = (byte)Array.BinarySearch(letters, _first[provisional]);', 'rank[provisional] = (byte)provisional;', F_TEXT)
m('B10', 'the identity of the provisional and the dense order is assumed', B, 'identity &= rank[provisional] == provisional;', 'identity &= true;', F_TEXT)
m('B11', 'a text of at most four letters in sorted first-seen order is not packed again', B, 'if (bits != ProvisionalBits || !identity) Repack(rank, bits);', 'if (!identity) Repack(rank, bits);', F_TEXT)
m('B12', 'the memory is not given back when the alphabet needs fewer than three bits', B, 'if (bits < ProvisionalBits)\n        {', 'if (bits > ProvisionalBits)\n        {', F_TEXT)
m('B13', 'the padding is not cleared after the repack', B, '        new Span<byte>(_block + dataBytes, PackedTextFormat.PadBytes).Clear();', '', F_TEXT)
m('B14', 'the repacked block is written at the provisional offset', B, 'new Span<byte>(_block + (start * bits / 8), (int)PackedTextFormat.DataBytes(take, bits))', 'new Span<byte>(_block + (start * ProvisionalBits / 8), (int)PackedTextFormat.DataBytes(take, bits))', F_TEXT)
m('B15', 'the provisional block is read at the dense offset', B, 'byte* p = _block + (start * ProvisionalBits / 8);', 'byte* p = _block + (start * 2 / 8);', F_TEXT)
m('B16', 'the shift of a provisional symbol is one bit off', B, 'int shift = 16 - (int)(bit & 7) - ProvisionalBits;', 'int shift = 15 - (int)(bit & 7) - ProvisionalBits;', F_TEXT)
m('B17', 'a provisional symbol is read with a two-bit mask', B, 'rank[(((q[0] << 8) | q[1]) >> shift) & 7]', 'rank[(((q[0] << 8) | q[1]) >> shift) & 3]', F_TEXT)
m('B18', 'the last block of the repack runs a whole block past the text', B, 'int take = (int)Math.Min(Block, _length - start);\n            ReadBlock', 'int take = Block;\n            ReadBlock', F_TEXT)
m('B19', 'a text that is a multiple of the block gets one more (empty) block in the repack', B, 'for (long start = 0; start < _length; start += Block)', 'for (long start = 0; start <= _length; start += Block)', F_TEXT)
m('B20', 'the code of a byte letter is its value shifted', B, 'if (code == Unseen) code = AddLetter((char)b);', 'if (code == Unseen) code = AddLetter((char)(b + 1));', F_TEXT)
m('B21', 'a letter that was met is looked up in the table of another letter', B, '        _codes[c] = (byte)_letters;', '        _codes[c] = (byte)(_letters + 1);', F_TEXT)
m('B22', 'the builder frees nothing when it fails', B, 'if (_block is not null)\n        {\n            PackedStorage.FreeBlock(_block);', 'if (_block is null)\n        {\n            PackedStorage.FreeBlock(_block);', F_TEXT)
m('B23', 'a second Complete is allowed', B, '        if (_done) throw new InvalidOperationException("the text is complete");\n        if (_appended != _length)', '        if (_appended != _length)', F_TEXT)
m('B24', 'the count of symbols of a flush is not added to the packed ones', B, '        _packed += _staged;\n', '', F_TEXT)
m('B25', 'the table of codes starts with zeros: every letter looks seen', B, 'Array.Fill(_codes, Unseen);', '', F_TEXT)

D = 'PackedDnaText.cs'
m('D01', 'the indexer accepts the position n (the padding)', D, 'if ((ulong)index >= (ulong)storage.Length) throw new ArgumentOutOfRangeException(nameof(index), index', 'if ((ulong)index > (ulong)storage.Length) throw new ArgumentOutOfRangeException(nameof(index), index', F_TEXT)
m('D02', 'the indexer accepts a negative position (the reader refuses it with another name)', D, 'if ((ulong)index >= (ulong)storage.Length) throw new ArgumentOutOfRangeException(nameof(index), index', 'if (index >= storage.Length) throw new ArgumentOutOfRangeException(nameof(index), index', F_TEXT)
m('D03', 'CopyTo refuses the empty range at the end', D, 'if (start < 0 || start > storage.Length ||', 'if (start < 0 || start >= storage.Length ||', F_TEXT)
m('D04', 'CopyTo refuses a range that ends exactly at the end', D, 'destination.Length > storage.Length - start)\n            throw', 'destination.Length >= storage.Length - start)\n            throw', F_TEXT)
m('D05', 'CopyTo copies the chunks one letter short', D, 'int take = Math.Min(codes.Length, destination.Length - done);', 'int take = Math.Min(codes.Length - 1, destination.Length - done);', F_TEXT)
m('D06', 'a container of exactly eight letters is refused', D, 'if (letters.Length > MaxLetters) throw new ArgumentException(TooManyLetters(letters[MaxLetters]), nameof(path));', 'if (letters.Length >= MaxLetters) throw new ArgumentException(TooManyLetters(letters[MaxLetters - 1]), nameof(path));', F_TEXT)
m('D07', 'the container is not disposed when its text is refused', D, 'catch\n        {\n            file.Dispose();\n            throw;\n        }', 'catch\n        {\n            throw;\n        }', F_TEXT)
m('D08', 'Dispose releases nothing', D, 'if (Interlocked.Exchange(ref _disposed, 1) == 0) _storage.Release();', 'if (Interlocked.Exchange(ref _disposed, 1) == 5) _storage.Release();', F_TEXT)
m('D09', 'Dispose releases again at every call', D, 'if (Interlocked.Exchange(ref _disposed, 1) == 0) _storage.Release();', '_disposed = 1; _storage.Release();', F_TEXT)
m('D10', 'a lease does not add an owner', D, 'ObjectDisposedException.ThrowIf(Volatile.Read(ref _disposed) != 0 || !_storage.TryAddRef(), this);', 'ObjectDisposedException.ThrowIf(Volatile.Read(ref _disposed) != 0, this);', F_INDEX)
m('D11', 'a lease of a disposed text is given', D, 'ObjectDisposedException.ThrowIf(Volatile.Read(ref _disposed) != 0 || !_storage.TryAddRef(), this);', 'ObjectDisposedException.ThrowIf(!_storage.TryAddRef(), this);', F_TEXT)
m('D12', 'the length guard refuses exactly the limit', D, 'if (length > IndexLimits.MaxContainer5)', 'if (length >= IndexLimits.MaxContainer5)', F_TEXT)
m('D13', 'the length guard accepts one more than the limit', D, 'if (length > IndexLimits.MaxContainer5)', 'if (length > IndexLimits.MaxContainer5 + 1)', F_TEXT)
m('D14', 'a negative length is accepted by the guard', D, '        ArgumentOutOfRangeException.ThrowIfNegative(length);\n        if (length > IndexLimits.MaxContainer5)', '        if (length > IndexLimits.MaxContainer5)', F_TEXT)
m('D15', 'the generator is asked for chunks of 8,193 symbols', D, 'private const int ChunkSymbols = 8192;', 'private const int ChunkSymbols = 8193;', F_TEXT)
m('D16', 'the generator chunk is the whole remaining length at the end', D, 'Span<char> chunk = buffer.AsSpan(0, (int)Math.Min(buffer.Length, length - start));', 'Span<char> chunk = buffer.AsSpan(0, buffer.Length);', F_TEXT)
m('D17', 'the generator is told the position of the end of the chunk', D, 'fill(chunk, start);', 'fill(chunk, start + chunk.Length);', F_TEXT)
m('D18', 'Create does not check the length before taking memory', D, '        ArgumentNullException.ThrowIfNull(fill);\n        CheckLength(length);\n', '        ArgumentNullException.ThrowIfNull(fill);\n', F_TEXT)
m('D19', 'the ninth letter named by the message is the first of the alphabet', D, 'letters[MaxLetters]), nameof(path));', 'letters[0]), nameof(path));', F_TEXT)
m('D20', 'the payload hook cuts the padding', D, 'return new ReadOnlySpan<byte>(storage.Data, checked((int)storage.TotalBytes));', 'return new ReadOnlySpan<byte>(storage.Data, checked((int)storage.TotalBytes) - 1);', F_TEXT)

P = 'PackedStorage.cs'
m('S01', 'an owner can be added to a block that was freed', P, 'if (current <= 0) return false;', 'if (current < 0) return false;', F_INDEX)
m('S02', 'the last release does not free', P, 'if (Interlocked.Decrement(ref _references) == 0) Free();', 'if (Interlocked.Decrement(ref _references) < 0) Free();', F_TEXT)
m('S03', 'every release frees', P, 'if (Interlocked.Decrement(ref _references) == 0) Free();', 'if (Interlocked.Decrement(ref _references) >= 0) Free();', F_TEXT)
m('S04', 'the free does not count the block down', P, 'NativeMemory.Free(block);\n        Interlocked.Decrement(ref s_liveBlocks);\n    }', 'NativeMemory.Free(block);\n    }', F_TEXT)
m('S05', 'the reader is not disposed with the block', P, '        _reader.Dispose(); // reads that come later are an ObjectDisposedException, not a read of freed memory\n', '', F_INDEX)
m('S06', 'the finalizer may free a block that Free freed', P, '        if (Interlocked.Exchange(ref _freed, 1) != 0) return;\n        _reader.Dispose();', '        if (Interlocked.Exchange(ref _freed, 1) != 5) return;\n        _reader.Dispose();', F_TEXT)
m('S07', 'the finalizer does not free', P, 'if (_file is null) FreeBlock(_reader.Pointer);\n        else Interlocked.Decrement(ref s_liveBlocks); // a mapped container frees itself through its own handles', 'if (_file is null) { }\n        else Interlocked.Decrement(ref s_liveBlocks); // a mapped container frees itself through its own handles', F_TEXT)
m('S08', 'the mapped container is not counted', P, '        Interlocked.Increment(ref s_liveBlocks);\n        return new PackedStorage(reader.Pointer', '        return new PackedStorage(reader.Pointer', F_TEXT)
m('S09', 'a block that fails the layout check is not freed', P, '        catch\n        {\n            FreeBlock(block);\n            throw;\n        }', '        catch\n        {\n            throw;\n        }', F_TEXT)
m('S10', 'the container is not disposed with the last owner', P, '_file!.Dispose();\n            Interlocked.Decrement(ref s_liveBlocks);', 'Interlocked.Decrement(ref s_liveBlocks);', F_TEXT)
m('S11', 'the owned bytes of a block are reported as zero', P, '        return Adopt(AllocateBlock(total), length, bits, sortedLetters, total);', '        return Adopt(AllocateBlock(total), length, bits, sortedLetters, 0);', F_TEXT)
m('S12', 'the finalizer frees a mapped container as a block and only counts an owned block down (the counter reads the same; the owned block is never freed)', P, 'if (_file is null) FreeBlock(_reader.Pointer);', 'if (_file is not null) FreeBlock(_reader.Pointer);', F_TEXT)

R = 'PackedPtrText.cs'
m('R01', 'the pointer reader shifts one bit off', R, 'return (window >> (16 - _bits - (int)(bit & 7))) & _mask;', 'return (window >> (15 - _bits - (int)(bit & 7))) & _mask;', F_KERNEL)
m('R02', 'the pointer reader masks one bit too many', R, '_mask = (1 << bits) - 1;', '_mask = (1 << bits);', F_KERNEL)
m('R03', 'the pointer reader takes the byte of the symbol from the wrong shift', R, 'int window = BinaryPrimitives.ReverseEndianness(_data.ReadUnaligned<ushort>((int)(bit >> 3)));\n            return', 'int window = BinaryPrimitives.ReverseEndianness(_data.ReadUnaligned<ushort>((int)(bit >> 2)));\n            return', F_KERNEL)
m('R04', 'the bit offset of the pointer reader is an int product', R, 'long bit = (long)index * _bits;\n            int window', 'long bit = index * _bits;\n            int window', F_KERNEL)
m('R05', 'the prefetch of the pointer reader is an int product (a hint: no effect)', R, 'public void Prefetch(int index) => _data.Prefetch((int)(((long)index * _bits) >> 3));\n}\n\n/// <summary>\n/// A packed text for the LCP', 'public void Prefetch(int index) => _data.Prefetch((int)((index * _bits) >> 3));\n}\n\n/// <summary>\n/// A packed text for the LCP', F_KERNEL)
m('R06', 'the window starts at the symbol, not at its byte (the carry is lost)', R, 'return s == 0 ? w : (w << s) | ((ulong)_data[q + 8] >> (8 - s));', 'return s == 0 ? w : (w << s);', F_KERNEL)
m('R07', 'the carry of the window comes from the wrong byte', R, '(w << s) | ((ulong)_data[q + 8] >> (8 - s))', '(w << s) | ((ulong)_data[q + 7] >> (8 - s))', F_KERNEL)
m('R08', 'the window offset is an int product', R, 'long bit = (long)index * _bits;\n        int q = (int)(bit >> 3);', 'long bit = index * _bits;\n        int q = (int)(bit >> 3);', F_KERNEL)
m('R09', 'the symbol read of the LCP text is an int product', R, 'long bit = (long)index * _bits;\n        int window = BinaryPrimitives.ReverseEndianness(_data.ReadUnaligned<ushort>((int)(bit >> 3)));\n        return (window >> (16 - _bits - (int)(bit & 7))) & ((1 << _bits) - 1);', 'long bit = index * _bits;\n        int window = BinaryPrimitives.ReverseEndianness(_data.ReadUnaligned<ushort>((int)(bit >> 3)));\n        return (window >> (16 - _bits - (int)(bit & 7))) & ((1 << _bits) - 1);', F_KERNEL)
m('R10', 'the width of a window is one symbol short', R, 'Width = 64 / bits;', 'Width = 63 / bits;', F_KERNEL)
m('R11', 'two equal windows have a prefix of width minus one', R, 'if (x == 0) return Width;', 'if (x == 0) return Width - 1;', F_KERNEL)
m('R12', 'the prefix of two windows is counted in bits', R, 'int matched = BitOperations.LeadingZeroCount(x) / _bits;\n        return matched < Width ? matched : Width;', 'int matched = BitOperations.LeadingZeroCount(x);\n        return matched < Width ? matched : Width;', F_KERNEL)
m('R13', 'the common prefix returns at a full window of a difference in the last bit (the partial symbol)', R, 'if (matched < width) return i + matched;', 'if (matched <= width) return i + matched;', F_KERNEL)
m('R14', 'the common prefix skips the head symbols', R, 'int head = max < HeadSymbols ? max : HeadSymbols;', 'int head = 0;', F_KERNEL)
m('R15', 'the common prefix steps by a symbol short', R, '            i += width;\n        }\n        while (i < max && Symbol(a + i) == Symbol(b + i)) i++;', '            i += width - 1;\n        }\n        while (i < max && Symbol(a + i) == Symbol(b + i)) i++;', F_KERNEL)
m('R16', 'the common prefix runs past the bound', R, 'while (i + width <= max)', 'while (i + width <= max + 1)', F_KERNEL)
m('R17', 'the tail of the common prefix stops one symbol early', R, 'while (i < max && Symbol(a + i) == Symbol(b + i)) i++;\n        return i;', 'while (i < max - 1 && Symbol(a + i) == Symbol(b + i)) i++;\n        return i;', F_KERNEL)

Y = 'SymbolReaders.cs'
m('Y01', 'the safe reader accepts the position n', Y, 'if ((uint)index >= (uint)_length) ThrowOutside(index);', 'if ((uint)index > (uint)_length) ThrowOutside(index);', F_KERNEL)
m('Y02', 'the safe reader shifts one bit off', Y, 'return (window >> (16 - _bits - (int)(bit & 7))) & ((1 << _bits) - 1);\n        }\n    }\n\n    private void ThrowOutside', 'return (window >> (15 - _bits - (int)(bit & 7))) & ((1 << _bits) - 1);\n        }\n    }\n\n    private void ThrowOutside', F_KERNEL)
m('Y03', 'the safe reader has an int bit offset', Y, 'long bit = (long)index * _bits;\n            int at = (int)(bit >> 3);', 'long bit = index * _bits;\n            int at = (int)(bit >> 3);', F_KERNEL)

K = 'SaisKernel.cs'
m('K01', 'a packed text is not given the typed byte', K, '=> (typeof(TText) == typeof(BytePtrText) || typeof(TText) == typeof(PackedPtrText)) && sigma < PackedBytes.Limit;', '=> (typeof(TText) == typeof(BytePtrText)) && sigma < PackedBytes.Limit;', F_KERNEL)
m('K02', 'a byte text of 128 symbols is given the typed byte', K, '&& sigma < PackedBytes.Limit;', '&& sigma <= PackedBytes.Limit;', F_KERNEL)
m('K03', 'the kernel is told 2^bits letters, not the alphabet', K, 'text.Bits, text.Letters.Length, new Buf<int>(pSa, n + 1, "sa"), arena, default(NoProbe), trace);', 'text.Bits, 1 << text.Bits, new Buf<int>(pSa, n + 1, "sa"), arena, default(NoProbe), trace);', F_ALL)
m('K04', 'the packed kernel is not guarded for the length', K, '        EsaLimits.EnsureTextLength(text.Length);\n        int n = (int)text.Length;\n        int[] sa = GC.AllocateUninitializedArray<int>(n + 1);\n        fixed (int* pSa = sa)\n            BuildPacked', '        int n = (int)text.Length;\n        int[] sa = GC.AllocateUninitializedArray<int>(n + 1);\n        fixed (int* pSa = sa)\n            BuildPacked', F_ALL)
m('K05', 'the packed buffer of the kernel is one byte short of the payload', K, 'new Buf<byte>(text.Data, (int)text.TotalBytes, "packed text"), n, text.Bits, text.Letters.Length', 'new Buf<byte>(text.Data, (int)text.TotalBytes - 1, "packed text"), n, text.Bits, text.Letters.Length', F_ALL)

L = 'LcpKernel.cs'
m('L01', 'the LCP of a packed text is built by the three-pass kernel always', L, 'return direct ? BuildDirect(packed, n, saBuf, arena, trace) : Build(packed, n, saBuf, arena, trace);', 'return Build(packed, n, saBuf, arena, trace);', F_ALL)
m('L02', 'the LCP kernel of a packed text accepts a suffix array of another length', L, 'if (sa.Length != n + 1)\n            throw new ArgumentException($"the suffix array needs n + 1 = {n + 1} entries, got {sa.Length}", nameof(sa));\n        fixed (int* pSa = sa)\n        {\n            var saBuf = new Buf<int>(pSa, n + 1, "sa");\n            var packed', 'fixed (int* pSa = sa)\n        {\n            var saBuf = new Buf<int>(pSa, n + 1, "sa");\n            var packed', F_ALL)
m('L03', 'the LCP kernel of a packed text is not guarded for the length', L, '        EsaLimits.EnsureTextLength(text.Length);\n        int n = (int)text.Length;\n        if (sa.Length != n + 1)', '        int n = (int)text.Length;\n        if (sa.Length != n + 1)', F_ALL)
m('L04', 'the window of the packed text is told the wrong width', L, 'var packed = new PackedLcpText(new Buf<byte>(text.Data, (int)text.TotalBytes, "packed text"), n, text.Bits);', 'var packed = new PackedLcpText(new Buf<byte>(text.Data, (int)text.TotalBytes, "packed text"), n, 3);', F_ALL)

LD = 'LcpKernel.Direct.cs'
m('L05', 'the scan of suffix-array order uses a width of 16 whatever the text', LD, 'int width = text.Width;\n        int distance = LcpPrefetch.Direct;', 'int width = 16;\n        int distance = LcpPrefetch.Direct;', F_KERNEL)
m('L06', 'the resolution of long ranks uses a width of 16 whatever the text', LD, 'int width = text.Width;\n        int distance = LcpPrefetch.Resolve;\n        int escapes = 0;', 'int width = 16;\n        int distance = LcpPrefetch.Resolve;\n        int escapes = 0;', F_KERNEL)
m('L07', 'the resolution in text order uses a width of 16 whatever the text', LD, 'int width = text.Width;\n        int words = (n + 63) >> 6;', 'int width = 16;\n        int words = (n + 63) >> 6;', F_KERNEL)
m('L08', 'the head of the scan compares the symbols with the wrong operator', LD, 'v = text.CommonPrefix(previous, s, limit);', 'v = text.CommonPrefix(previous, s, limit - 1);', F_KERNEL)

X = 'EsaIndex.cs'
m('E01', 'the packed build does not release its owner when it fails', X, '        catch\n        {\n            storage.Release();\n            throw;\n        }', '        catch\n        {\n            throw;\n        }', F_INDEX)
m('E02', 'the packed build is guarded one symbol above the limit', X, 'internal static void CheckPackedLength(long length) => EsaLimits.EnsureTextLength(length);', 'internal static void CheckPackedLength(long length) => EsaLimits.EnsureTextLength(length - 1);', F_INDEX)
m('E03', 'the packed build is not guarded', X, '            CheckPackedLength(storage.Length);\n', '', F_INDEX)
m('E04', 'ReleasePackedText releases at every call', X, 'if (_packed is not null && Interlocked.Exchange(ref _packedReleased, 1) == 0) _packed.Release();', 'if (_packed is not null) _packed.Release();', F_INDEX)
m('E05', 'ReleasePackedText releases nothing', X, 'if (_packed is not null && Interlocked.Exchange(ref _packedReleased, 1) == 0) _packed.Release();', 'if (_packed is not null && Interlocked.Exchange(ref _packedReleased, 1) == 5) _packed.Release();', F_INDEX)
m('E06', 'an index that was released still says it holds the text', X, 'internal bool HoldsPackedText => _packed is not null && Volatile.Read(ref _packedReleased) == 0;', 'internal bool HoldsPackedText => _packed is not null;', F_INDEX)
m('E07', 'WithLayout of a packed index adds no owner', X, 'if (!_packed.TryAddRef()) throw new ObjectDisposedException(nameof(EsaIndex), "the packed text of the index is released");', '', F_INDEX)
m('E12', 'WithLayout of a packed index ignores the result of taking its owner (the second form of E07)', X, 'if (!_packed.TryAddRef()) throw new ObjectDisposedException(nameof(EsaIndex), "the packed text of the index is released");', '_packed.TryAddRef();', F_INDEX)
m('E08', 'the packed index has a string', X, 'internal string Text => _text ??', 'internal string Text => _text ?? (_packed is not null ? "" : null) ??', F_INDEX)
m('E09', 'the child table of the packed build is Packed whatever the length', X, '            ChildTable child = ChildTable.Build(layout ?? DefaultLayoutFor(n), n, lcp, out EsaStatistics statistics);\n            return new EsaIndex(storage', '            ChildTable child = ChildTable.Build(layout ?? ChildLayoutKind.Packed, n, lcp, out EsaStatistics statistics);\n            return new EsaIndex(storage', F_INDEX)
m('E10', 'the packed index is told to be mapped', X, '        _length = text.Length;\n        _mapped = false;\n        TextView = EsaText.FromPacked(', '        _length = text.Length;\n        _mapped = true;\n        TextView = EsaText.FromPacked(', F_INDEX)

Q = 'EsaIndex.Search.cs'
m('Q01', 'the alphabet of the patterns of a packed index comes from the prepared text', Q, 'IsMapped || _packed is not null ? TextView.Alphabet : Prepared.Alphabet', 'IsMapped ? TextView.Alphabet : Prepared.Alphabet', F_INDEX)
m('Q02', 'the packed index is searched by the string path', Q, '        if (_packed is not null) return MatchPacked(pattern, out lo, out hi);\n', '', F_INDEX)
m('Q03', 'the packed descent compares an edge from the wrong symbol', Q, 'if (limit > c + 1 && !EdgeEquals(text, from + 1, pat, c + 1, limit - c - 1))', 'if (limit > c + 1 && !EdgeEquals(text, from, pat, c + 1, limit - c - 1))', F_INDEX)
m('Q04', 'the packed descent compares an edge one symbol short', Q, 'if (limit > c + 1 && !EdgeEquals(text, from + 1, pat, c + 1, limit - c - 1))', 'if (limit > c + 1 && !EdgeEquals(text, from + 1, pat, c + 1, limit - c - 2))', F_INDEX)
m('Q05', 'the packed descent does not compare a leaf', Q, 'if (m - c > n - start || !EdgeEquals(text, start, pat, c, m - c))', 'if (m - c > n - start)', F_INDEX)
m('Q06', 'the packed descent compares a leaf from the wrong pattern symbol', Q, 'if (m - c > n - start || !EdgeEquals(text, start, pat, c, m - c))', 'if (m - c > n - start || !EdgeEquals(text, start, pat, 0, m - c))', F_INDEX)
m('Q07', 'the packed descent reads the symbol at the end of the text', Q, 'int key = p < n ? (int)text.Symbol(p) : -1;\n                if (key == symbol) break;\n                if (key > symbol || boundary < 0)\n                {\n                    lo = 0;\n                    hi = -1;\n                    return false;\n                }\n                a = boundary;\n                boundary = child.NextLIndex(boundary, rb);\n            }\n\n            bool childIsLast = boundary < 0;\n            if (a == b)\n            {\n                // a leaf: the rest of the pattern must be a prefix of the rest of the suffix\n                int start = sa[a] + c;\n                if (m - c > n - start || !EdgeEquals(', 'int key = (int)text.Symbol(p);\n                if (key == symbol) break;\n                if (key > symbol || boundary < 0)\n                {\n                    lo = 0;\n                    hi = -1;\n                    return false;\n                }\n                a = boundary;\n                boundary = child.NextLIndex(boundary, rb);\n            }\n\n            bool childIsLast = boundary < 0;\n            if (a == b)\n            {\n                // a leaf: the rest of the pattern must be a prefix of the rest of the suffix\n                int start = sa[a] + c;\n                if (m - c > n - start || !EdgeEquals(', F_INDEX)
m('Q08', 'the packed descent goes on after a key above the symbol', Q, 'if (key > symbol || boundary < 0)\n                {\n                    lo = 0;\n                    hi = -1;\n                    return false;\n                }\n                a = boundary;\n                boundary = child.NextLIndex(boundary, rb);\n            }\n\n            bool childIsLast = boundary < 0;\n            if (a == b)\n            {\n                // a leaf: the rest of the pattern must be a prefix of the rest of the suffix\n                int start = sa[a] + c;\n                if (m - c > n - start || !EdgeEquals(', 'if (boundary < 0)\n                {\n                    lo = 0;\n                    hi = -1;\n                    return false;\n                }\n                a = boundary;\n                boundary = child.NextLIndex(boundary, rb);\n            }\n\n            bool childIsLast = boundary < 0;\n            if (a == b)\n            {\n                // a leaf: the rest of the pattern must be a prefix of the rest of the suffix\n                int start = sa[a] + c;\n                if (m - c > n - start || !EdgeEquals(', F_INDEX)
m('Q09', 'a pattern letter that is not in the alphabet is mapped to symbol 0', Q, '        MappedTextReader text = _packed!.Reader;\n', '        MappedTextReader text = _packed!.Reader;\n        if (false) return false;\n', F_INDEX)
m('Q10', 'the packed match refuses a pattern that is not dense', Q, '        if (!Dense(map, pattern, pat)) return false;\n        MappedTextReader text = _packed!.Reader;', '        Dense(map, pattern, pat);\n        MappedTextReader text = _packed!.Reader;', F_INDEX)
m('Q11', 'a pattern letter that is not in the alphabet is mapped to symbol 0 (the intent of Q09, whose edit is dead code)', 'EsaIndex.Search.cs', '            if (s < 0) return false;\n            dense[i] = (byte)s;', '            if (s < 0) s = 0;\n            dense[i] = (byte)s;', F_INDEX)

W = 'EsaSuffixTree.cs'
m('W01', 'a tree over a packed text has no gate', W, 'if (_file is not null || index.HoldsPackedText)\n        {', 'if (_file is not null)\n        {', F_INDEX)
m('W02', 'a tree over a packed text does not release its share', W, '        _file?.Dispose();\n        _index.ReleasePackedText();', '        _file?.Dispose();', F_INDEX)
m('W03', 'a tree whose construction fails keeps its share of the text', W, '        catch\n        {\n            index.ReleasePackedText();\n            throw;\n        }', '        catch\n        {\n            throw;\n        }', F_INDEX)
WN = 'EsaSuffixTree.Navigation.cs'
m('W04', 'the sequences of a tree over a packed text are not guarded', WN, '_gate is null ? sequence', '_file is null ? sequence', F_INDEX)

json.dump(M, open(OUT, 'w'), indent=1)
bad = []
for x in M:
    src = open(ROOT + '/' + x['file']).read()
    if src.count(x['old']) != 1:
        bad.append((x['id'], src.count(x['old'])))
ids = [x['id'] for x in M]
assert len(ids) == len(set(ids)), 'duplicate ids'
print(f'{len(M)} mutants' + (f'; PATTERN PROBLEMS: {bad}' if bad else '; every pattern occurs exactly once'))
