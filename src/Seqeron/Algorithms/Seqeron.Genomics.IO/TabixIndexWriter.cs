using System.Buffers.Binary;
using System.Text;

namespace Seqeron.Genomics.IO;

/// <summary>
/// Builds tabix (<c>.tbi</c>) and CSI (<c>.csi</c>) indexes of coordinate-sorted BGZF files, as <c>tabix</c> and
/// <c>bcftools index</c> do: a port of htslib 1.24 <c>tbx_index</c>, <c>bcf_index</c> and the binning index of
/// <c>hts.c</c>.
/// </summary>
public static class TabixIndexWriter
{
    private const int MaxShift = 31; // htslib TBX_MAX_SHIFT

    /// <summary>
    /// Indexes a BGZF-compressed, coordinate-sorted, tab-delimited file (<c>tabix -p …</c>; for VCF also
    /// <c>bcftools index -t</c> / <c>-c</c>).
    /// </summary>
    /// <param name="filePath">The BGZF file.</param>
    /// <param name="config">Column layout, e.g. <see cref="TabixConfig.Vcf"/>.</param>
    /// <param name="csi">Write a CSI index instead of a tabix index (needed for positions beyond 2^29).</param>
    /// <param name="minShift">CSI only: log2 of the smallest bin width (<c>-m</c>).</param>
    /// <param name="indexPath">Output; by default <paramref name="filePath"/> plus <c>.tbi</c> or <c>.csi</c>.</param>
    /// <returns>The path of the index written.</returns>
    /// <exception cref="InvalidDataException">The file is not BGZF, a line cannot be parsed, the records are not
    /// sorted (sequences contiguous, starts ascending), or a position does not fit the index.</exception>
    public static string Build(string filePath, TabixConfig config, bool csi = false, int minShift = 14, string? indexPath = null)
    {
        ArgumentNullException.ThrowIfNull(filePath);
        int preset = config.Preset & 0xffff;
        if (preset > 2)
            throw new NotSupportedException($"Tabix preset {preset} is not supported.");
        if (config.SequenceColumn < 1 || config.BeginColumn < 1 || config.EndColumn < 0 || config.SkipLines < 0
            || config.MetaChar is '\0' or > (char)127)
            throw new ArgumentException("Columns must be positive, the meta character ASCII.", nameof(config));
        ValidateMinShift(minShift);
        if (!BgzfReader.IsBgzfFile(filePath))
            throw new InvalidDataException($"'{filePath}' is not BGZF-compressed (use bgzip / BgzfWriter).");

        BinningIndex? index = null;
        var names = new List<string>();
        var ids = new Dictionary<string, int>(StringComparer.Ordinal);
        long maxReferenceLength = 0, lineNumber = 0, lastOffset = 0, endOffset = 0;

        using (var data = BgzfReader.Open(filePath))
        {
            while (data.ReadLine() is { } line)
            {
                lineNumber++;
                long offset = Math.Min(data.VirtualPosition, data.VirtualDataEnd);
                endOffset = offset;
                bool meta = line.Length > 0 && line[0] == config.MetaChar;
                if (meta && csi)
                {
                    if (config.Preset == 1) maxReferenceLength = Math.Max(maxReferenceLength, SamReferenceLength(line));
                    else if (config.Preset == 2) maxReferenceLength = Math.Max(maxReferenceLength, VcfContigLength(line));
                }

                if (lineNumber <= config.SkipLines || meta)
                {
                    lastOffset = offset;
                    continue;
                }

                index ??= NewTextIndex(csi, minShift, maxReferenceLength, lastOffset);
                if (TabixReader.GetInterval(line, config) is not { } interval)
                    throw new InvalidDataException($"Line {lineNumber} of '{filePath}' cannot be parsed with this column layout.");
                if (!ids.TryGetValue(interval.Sequence, out int id))
                {
                    id = names.Count;
                    ids.Add(interval.Sequence, id);
                    names.Add(interval.Sequence);
                }

                index.Push(id, interval.Begin, interval.End, offset);
            }
        }

        // As htslib, an empty CSI index keeps the initial depth.
        index ??= csi
            ? new BinningIndex(true, minShift, (MaxShift - minShift + 2) / 3, lastOffset, 0)
            : new BinningIndex(false, 14, 5, lastOffset, 0);
        index.Finish(endOffset);

        var path = indexPath ?? filePath + (csi ? ".csi" : ".tbi");
        index.Save(path, TextMetadata(config, names));
        return path;
    }

    /// <summary>Writes the CSI index of a BGZF-compressed, coordinate-sorted BCF file (<c>bcftools index</c>).</summary>
    /// <returns>The path of the index written.</returns>
    /// <exception cref="InvalidDataException">The file is not a BGZF BCF, or its records are not sorted.</exception>
    public static string BuildBcf(string filePath, int minShift = 14, string? indexPath = null)
    {
        ArgumentNullException.ThrowIfNull(filePath);
        ValidateMinShift(minShift);
        if (!BgzfReader.IsBgzfFile(filePath))
            throw new InvalidDataException($"'{filePath}' is not BGZF-compressed; only compressed BCF is indexed.");

        BinningIndex index;
        using (var data = BgzfReader.Open(filePath))
        using (var bcf = new BcfReader(data, leaveOpen: true))
        {
            long maxLength = 0;
            int contigCount = 0;
            foreach (var contig in bcf.Contigs)
            {
                if (contig != null) contigCount++;
            }

            foreach (var line in bcf.Header.MetaLines ?? [])
                maxLength = Math.Max(maxLength, VcfContigLength(line));
            if (maxLength == 0)
                maxLength = int.MaxValue;

            var (shift, depth) = AdjustCsiSettings(maxLength, minShift, 0);
            long endOffset = Math.Min(data.VirtualPosition, data.VirtualDataEnd);
            index = new BinningIndex(true, shift, depth, endOffset, contigCount);
            while (bcf.ReadNext() is { } record)
            {
                endOffset = Math.Min(data.VirtualPosition, data.VirtualDataEnd);
                index.Push(record.Contig, record.Start, record.Start + record.Length, endOffset);
            }

            index.Finish(endOffset);
        }

        var path = indexPath ?? filePath + ".csi";
        index.Save(path, []);
        return path;
    }

    private static void ValidateMinShift(int minShift)
    {
        if (minShift is < 1 or > 30)
            throw new ArgumentOutOfRangeException(nameof(minShift), minShift, "min_shift must be between 1 and 30.");
    }

    private static BinningIndex NewTextIndex(bool csi, int minShift, long maxReferenceLength, long offset)
    {
        if (!csi)
            return new BinningIndex(false, 14, 5, offset, 0);
        if (maxReferenceLength > 0)
        {
            var (shift, depth) = AdjustCsiSettings(maxReferenceLength, minShift, (MaxShift - minShift + 2) / 3);
            return new BinningIndex(true, shift, depth, offset, 0);
        }

        int levels = 4;
        if (minShift < 10)
            levels = 9;
        else if (minShift < 25)
            levels = 9 - (minShift - 10) / 3;
        return new BinningIndex(true, minShift, levels, offset, 0);
    }

    // htslib hts_adjust_csi_settings.
    private static (int MinShift, int Depth) AdjustCsiSettings(long maxLength, int minShift, int depth)
    {
        const int maxDepth = 9;
        long required = maxLength > long.MaxValue - 256 ? long.MaxValue : maxLength + 256;
        if (required <= 1L << (minShift + 3 * maxDepth))
        {
            while (required > 1L << (minShift + 3 * depth))
                depth++;
            return (minShift, depth);
        }

        while (minShift + 3 * maxDepth < 62 && required > 1L << (minShift + 3 * maxDepth))
            minShift++;
        return (minShift, maxDepth);
    }

    // htslib adjust_max_ref_len_vcf.
    private static long VcfContigLength(string line)
    {
        if (!line.StartsWith("##contig", StringComparison.Ordinal))
            return 0;
        int at = line.IndexOf("length", 8, StringComparison.Ordinal);
        if (at < 0)
            return 0;
        at += 6;
        while (at < line.Length && line[at] is ' ' or '=')
            at++;
        return LeadingNumber(line, at);
    }

    // htslib adjust_max_ref_len_sam.
    private static long SamReferenceLength(string line)
    {
        if (!line.StartsWith("@SQ", StringComparison.Ordinal))
            return 0;
        int at = line.IndexOf("\tLN:", StringComparison.Ordinal);
        return at < 0 ? 0 : LeadingNumber(line, at + 4);
    }

    private static long LeadingNumber(string text, int at)
    {
        long value = 0;
        for (; at < text.Length && char.IsAsciiDigit(text[at]); at++)
            value = value > (long.MaxValue - 9) / 10 ? long.MaxValue : value * 10 + (text[at] - '0');
        return value;
    }

    // The tabix column layout and sequence names (htslib tbx_set_meta).
    private static byte[] TextMetadata(TabixConfig config, List<string> names)
    {
        var block = new MemoryStream();
        foreach (var name in names)
        {
            block.Write(Encoding.UTF8.GetBytes(name));
            block.WriteByte(0);
        }

        var meta = new byte[28 + block.Length];
        ReadOnlySpan<int> fields =
        [
            config.Preset, config.SequenceColumn, config.BeginColumn, config.EndColumn, config.MetaChar,
            config.SkipLines, (int)block.Length
        ];
        for (int i = 0; i < fields.Length; i++)
            BinaryPrimitives.WriteInt32LittleEndian(meta.AsSpan(4 * i), fields[i]);
        block.ToArray().CopyTo(meta, 28);
        return meta;
    }

    // htslib hts_idx_t: hts_idx_init, hts_idx_push, hts_idx_finish, idx_save_core.
    private sealed class BinningIndex
    {
        private const long MinMarkerDistance = 0x10000;

        private sealed class Bin
        {
            public readonly List<(ulong Begin, ulong End)> Chunks = [];
            public ulong LowestOffset;
        }

        private sealed class Reference
        {
            public Dictionary<uint, Bin>? Bins;
            public readonly List<ulong> Linear = [];
        }

        private readonly bool _csi;
        private readonly int _minShift;
        private readonly int _depth;
        private readonly long _binCount;
        private readonly List<Reference> _references = [];

        private long _lastBin = -1, _savedBin = -1, _lastCoordinate;
        private int _lastId = -1, _savedId = -1;
        private ulong _lastOffset, _savedOffset, _offsetBegin, _recordCount;

        public BinningIndex(bool csi, int minShift, int depth, long offset, int referenceCount)
        {
            _csi = csi;
            _minShift = minShift;
            _depth = depth;
            _binCount = ((1L << (3 * depth + 3)) - 1) / 7;
            _savedOffset = _lastOffset = _offsetBegin = (ulong)offset;
            for (int i = 0; i < referenceCount; i++)
                _references.Add(new Reference());
        }

        private long MetaBin => _binCount + 1;

        public void Push(int id, long begin, long end, long offset)
        {
            long limit = 1L << (_minShift + 3 * _depth);
            if (begin > limit || end > limit)
                throw new InvalidDataException(
                    $"Region {begin}..{end} cannot be stored in this index; " +
                    (_csi ? "use a larger min_shift." : "use a CSI index."));
            while (_references.Count <= id)
                _references.Add(new Reference());

            if (_lastId != id)
            {
                if (_references[id].Bins != null)
                    throw new InvalidDataException("The file is not sorted: the records of a sequence are not contiguous.");
                _lastId = id;
                _lastBin = -1;
            }
            else if (_lastCoordinate > begin)
            {
                throw new InvalidDataException(
                    $"The file is not sorted: position {_lastCoordinate + 1} is followed by {begin + 1}.");
            }

            if (end < begin)
                throw new InvalidDataException($"Invalid record: end {end} is before begin {begin + 1}.");

            var reference = _references[id];
            reference.Bins ??= [];
            if (begin < 0) begin = 0;
            if (end <= 0) end = 1;

            // Linear index: the offset of the first record overlapping each window (_lastOffset = its start).
            long last = (end - 1) >> _minShift;
            if (last >= 1 << 28)
                throw new InvalidDataException("Position too large for the linear index; use a larger min_shift.");
            while (reference.Linear.Count <= last)
                reference.Linear.Add(ulong.MaxValue);
            for (int i = (int)(begin >> _minShift); i <= last; i++)
            {
                if (reference.Linear[i] == ulong.MaxValue)
                    reference.Linear[i] = _lastOffset;
            }

            long bin = RegionToBin(begin, end);
            if (_lastBin != bin)
            {
                if (_savedBin >= 0)
                    Insert(_savedId, _savedBin, _savedOffset, _lastOffset);
                if (_lastBin < 0 && _savedBin >= 0)
                {
                    // Change of sequence: keep its offset range and record counts in the pseudo-bin.
                    Insert(_savedId, MetaBin, _offsetBegin, _lastOffset);
                    Insert(_savedId, MetaBin, _recordCount, 0);
                    _recordCount = 0;
                    _offsetBegin = _lastOffset;
                }

                _savedOffset = _lastOffset;
                _savedBin = _lastBin = bin;
                _savedId = id;
            }

            _recordCount++;
            _lastOffset = (ulong)offset;
            _lastCoordinate = begin;
        }

        public void Finish(long finalOffset)
        {
            if (_savedId >= 0)
            {
                Insert(_savedId, _savedBin, _savedOffset, (ulong)finalOffset);
                Insert(_savedId, MetaBin, _offsetBegin, (ulong)finalOffset);
                Insert(_savedId, MetaBin, _recordCount, 0);
            }

            foreach (var reference in _references)
            {
                UpdateLowestOffsets(reference);
                Compress(reference);
            }
        }

        private long RegionToBin(long begin, long end)
        {
            end--;
            int shift = _minShift;
            long first = ((1L << (3 * _depth)) - 1) / 7;
            for (int level = _depth; level > 0; --level, shift += 3, first -= 1L << (3 * level))
            {
                if (begin >> shift == end >> shift)
                    return first + (begin >> shift);
            }

            return 0;
        }

        private void Insert(int id, long number, ulong begin, ulong end)
        {
            var bins = _references[id].Bins!;
            if (!bins.TryGetValue((uint)number, out var bin))
            {
                bin = new Bin();
                bins.Add((uint)number, bin);
            }

            bin.Chunks.Add((begin, end));
        }

        private void UpdateLowestOffsets(Reference reference)
        {
            var linear = reference.Linear;
            for (int i = linear.Count - 2; i >= 0; i--)
            {
                if (linear[i] == ulong.MaxValue)
                    linear[i] = linear[i + 1];
            }

            if (reference.Bins == null)
                return;
            foreach (var (number, bin) in reference.Bins)
            {
                if (number >= _binCount)
                    continue;
                int level = 0;
                for (long b = number; b > 0; b = (b - 1) >> 3)
                    level++;
                long bottom = (number - ((1L << (3 * level)) - 1) / 7) << (3 * (_depth - level));
                bin.LowestOffset = bottom < linear.Count ? linear[(int)bottom] : 0;
            }

            if (_csi)
                linear.Clear();
        }

        // Moves small bins into their parents and joins chunks that share a BGZF block.
        private void Compress(Reference reference)
        {
            var bins = reference.Bins;
            if (bins == null)
                return;

            for (int level = _depth; level > 0; --level)
            {
                long first = ((1L << (3 * level)) - 1) / 7;
                foreach (var number in bins.Keys.Where(k => k >= first && k < _binCount).OrderDescending().ToList())
                {
                    var bin = bins[number];
                    if (level < _depth)
                        bin.Chunks.Sort();
                    if ((long)(bin.Chunks[^1].End >> 16) - (long)(bin.Chunks[0].Begin >> 16) >= MinMarkerDistance)
                        continue;
                    if (!bins.TryGetValue((number - 1) >> 3, out var parent))
                        continue;
                    parent.Chunks.AddRange(bin.Chunks);
                    bins.Remove(number);
                }
            }

            if (bins.TryGetValue(0, out var root))
                root.Chunks.Sort();

            foreach (var (number, bin) in bins)
            {
                if (number >= _binCount)
                    continue;
                var chunks = bin.Chunks;
                int m = 0;
                for (int i = 1; i < chunks.Count; i++)
                {
                    if (chunks[m].End >> 16 >= chunks[i].Begin >> 16)
                    {
                        if (chunks[m].End < chunks[i].End)
                            chunks[m] = (chunks[m].Begin, chunks[i].End);
                    }
                    else
                    {
                        chunks[++m] = chunks[i];
                    }
                }

                chunks.RemoveRange(m + 1, chunks.Count - m - 1);
            }
        }

        public void Save(string path, byte[] metadata)
        {
            using var writer = new BinaryWriter(BgzfWriter.Create(path));
            writer.Write(_csi ? "CSI\u0001"u8 : "TBI\u0001"u8);
            if (_csi)
            {
                writer.Write(_minShift);
                writer.Write(_depth);
                writer.Write(metadata.Length);
                writer.Write(metadata);
                writer.Write(_references.Count);
            }
            else
            {
                writer.Write(_references.Count);
                writer.Write(metadata);
            }

            foreach (var reference in _references)
            {
                writer.Write(reference.Bins?.Count ?? 0);
                foreach (var (number, bin) in (reference.Bins ?? []).OrderBy(pair => pair.Key))
                {
                    writer.Write(number);
                    if (_csi)
                        writer.Write(bin.LowestOffset);
                    writer.Write(bin.Chunks.Count);
                    foreach (var (begin, end) in bin.Chunks)
                    {
                        writer.Write(begin);
                        writer.Write(end);
                    }
                }

                if (!_csi)
                {
                    writer.Write(reference.Linear.Count);
                    foreach (var offset in reference.Linear)
                        writer.Write(offset);
                }
            }

            writer.Write(0UL); // records without coordinates
        }
    }
}
