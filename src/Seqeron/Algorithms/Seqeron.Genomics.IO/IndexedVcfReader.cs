using System.Text;

namespace Seqeron.Genomics.IO;

/// <summary>
/// Region queries on a BGZF-compressed VCF (<c>.tbi</c> or <c>.csi</c> index) or BCF2 (<c>.csi</c> index), as
/// <c>bcftools view -r</c>: a query returns the records that overlap the region (REF, <c>END</c>, <c>SVLEN</c>,
/// <c>LEN</c>; see <see cref="VcfParser.GetRecordEnd"/> — for BCF the stored <c>rlen</c>), parsed exactly as
/// <see cref="VcfParser"/> parses text VCF.
/// </summary>
/// <remarks>Not thread-safe, and one query must be finished before the next starts.</remarks>
public sealed class IndexedVcfReader : IDisposable
{
    private readonly BgzfReader _data;
    private readonly BcfReader? _bcf;
    private readonly string[] _sampleNames;
    private readonly Dictionary<string, int> _contigIds = new(StringComparer.Ordinal);

    /// <summary>The VCF header.</summary>
    public VcfParser.VcfHeader Header { get; }

    /// <summary>The loaded index.</summary>
    public TabixIndex Index { get; }

    /// <summary>True when the file is BCF, false for BGZF-compressed VCF text.</summary>
    public bool IsBcf => _bcf != null;

    private IndexedVcfReader(BgzfReader data, TabixIndex index)
    {
        _data = data;
        Index = index;

        Span<byte> magic = stackalloc byte[3];
        bool bcf = data.ReadAtLeast(magic, magic.Length, throwOnEndOfStream: false) == 3 && magic.SequenceEqual("BCF"u8);
        data.SeekVirtual(0);

        if (bcf)
        {
            _bcf = new BcfReader(data, leaveOpen: true);
            Header = _bcf.Header;
            for (int i = 0; i < _bcf.Contigs.Count; i++)
            {
                if (_bcf.Contigs[i] is { } name)
                    _contigIds[name] = i;
            }
        }
        else
        {
            if (index.Config is not { } config || (config.Preset & 0xffff) != 2)
                throw new InvalidDataException("The index was not built for VCF (preset 2).");
            var header = new StringBuilder();
            while (data.ReadLine() is { } line && (line.Length == 0 || line[0] == '#'))
                header.Append(line).Append('\n');
            Header = VcfParser.ParseWithHeader(header.ToString()).Header;
            for (int i = 0; i < index.SequenceNames.Count; i++)
                _contigIds.TryAdd(index.SequenceNames[i], i);
        }

        _sampleNames = [.. Header.SampleNames];
    }

    /// <summary>
    /// Opens a BGZF VCF or BCF file with <paramref name="indexPath"/>, or with the <c>.csi</c> or <c>.tbi</c>
    /// file next to it.
    /// </summary>
    public static IndexedVcfReader Open(string filePath, string? indexPath = null)
    {
        var index = TabixIndex.Load(indexPath ?? TabixReader.FindIndex(filePath));
        var data = BgzfReader.OpenComplete(filePath);
        try
        {
            return new IndexedVcfReader(data, index);
        }
        catch
        {
            data.Dispose();
            throw;
        }
    }

    /// <summary>
    /// Records of <paramref name="chrom"/> overlapping [<paramref name="start"/>, <paramref name="end"/>]
    /// (1-based, inclusive), in file order. An unknown contig gives no records.
    /// </summary>
    public IEnumerable<VcfParser.VcfRecord> Query(string chrom, long start = 1, long end = long.MaxValue)
    {
        ArgumentNullException.ThrowIfNull(chrom);
        return Overlapping(chrom, start, end);
    }

    private IEnumerable<VcfParser.VcfRecord> Overlapping(string chrom, long start, long end)
    {
        long begin = Math.Max(start - 1, 0);
        if (!_contigIds.TryGetValue(chrom, out int id) || end <= begin)
            yield break;

        // One base to the left: tbx indexes a SVLEN-only allele one base short of its record end.
        foreach (var (chunkBegin, chunkEnd) in Index.GetChunks(id, begin - 1, end))
        {
            _data.SeekVirtual(chunkBegin);
            while (_data.VirtualPosition < chunkEnd)
            {
                VcfParser.VcfRecord record;
                long recordBegin, recordEnd;
                if (_bcf != null)
                {
                    if (_bcf.ReadNext() is not { } item)
                        break;
                    if (item.Contig != id)
                        continue;
                    recordBegin = item.Start;
                    recordEnd = item.Start + item.Length;
                    if (recordBegin >= end)
                        yield break; // sorted: nothing later overlaps
                    if (recordEnd <= begin)
                        continue;
                    record = _bcf.ToRecord(item.Line);
                }
                else
                {
                    if (_data.ReadLine() is not { } line)
                        break;
                    if (line.Length == 0 || line[0] == '#'
                        || VcfParser.ParseLine(line, _sampleNames) is not { } parsed || parsed.Chrom != chrom)
                        continue;
                    recordBegin = parsed.Pos - 1L;
                    recordEnd = VcfParser.GetRecordEnd(parsed);
                    if (recordBegin >= end)
                        yield break;
                    if (recordEnd <= begin)
                        continue;
                    record = parsed;
                }

                yield return record;
            }
        }
    }

    /// <inheritdoc />
    public void Dispose() => _data.Dispose();
}
