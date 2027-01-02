using System.Buffers.Binary;
using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Chromosome;

/// <summary>
/// WindowMasker unit-counts databases (R4-WP4, A21-2 remainder / A21-31): generation (<c>windowmasker -mk_counts</c>),
/// the four on-disk formats (<c>ascii</c>, <c>binary</c>, <c>oascii</c>, <c>obinary</c>), their reader (the
/// <c>-ustat</c> / <c>-convert</c> input) and the use of a precomputed table by
/// <see cref="FindRepetitiveRegions"/>. Sources: NCBI C++ toolkit <c>src/algo/winmask/</c>
/// <c>win_mask_gen_counts.cpp</c>, <c>win_mask_counts_converter.cpp</c>, <c>seq_masker_ostat*.cpp</c>,
/// <c>seq_masker_istat*.cpp</c>, <c>seq_masker_istat_factory.cpp</c>, <c>seq_masker_uset_hash.cpp</c>,
/// <c>seq_masker_util.cpp/.hpp</c>; the files written here are byte-identical to the installed BLAST+ 2.12.0
/// <c>windowmasker</c> (format version 1.0.0, no <c>##pct</c> lines).
/// </summary>
public static partial class GenomeAssemblyAnalyzer
{
    /// <summary>On-disk format of a WindowMasker counts file (<c>-sformat</c>).</summary>
    public enum WindowMaskerCountsFormat { Ascii, Binary, OAscii, OBinary }

    /// <summary>Hash-table form of the optimised formats (<c>CSeqMaskerUsetHash</c>).</summary>
    internal sealed record OptHash(int K, int Roff, int Bc, uint M, HashWords Ht, ushort[] Vt);

    /// <summary>
    /// The 2^k word hash table of the optimised formats. Segmented, because the toolkit's key length goes up to 31
    /// bits (unit 16 with a large <c>-smem</c>), more words than one .NET array holds.
    /// </summary>
    internal sealed class HashWords
    {
        private const int SegmentBits = 27;
        private const uint Mask = (1u << SegmentBits) - 1;
        private uint[][] _segments;

        public HashWords(long length)
        {
            Length = length;
            _segments = new uint[(length + Mask) >> SegmentBits][];
            for (int i = 0; i < _segments.Length; i++)
                _segments[i] = new uint[Math.Min(length - ((long)i << SegmentBits), 1L << SegmentBits)];
        }

        public long Length { get; private set; }

        public ref uint this[uint i] => ref _segments[i >> SegmentBits][i & Mask];

        /// <summary>
        /// Keeps the first <paramref name="length"/> words (a power of two not above <see cref="Length"/>) without
        /// allocating a second table next to the first: the writer lowers the key length from 31 bits (8 GiB) after
        /// counting the collisions, and a new 30-bit table beside the old one would need 12 GiB.
        /// </summary>
        public void Shrink(long length)
        {
            if (length == Length) return;
            var kept = new uint[(length + Mask) >> SegmentBits][];
            Array.Copy(_segments, kept, kept.Length);
            if (length < 1L << SegmentBits) Array.Resize(ref kept[0], (int)length);
            _segments = kept;
            Length = length;
        }

        public void Clear()
        {
            foreach (var s in _segments) Array.Clear(s);
        }
    }

    /// <summary>
    /// A WindowMasker unit-counts database: unit size, the four statistics (<c>t_low</c>, <c>t_extend</c>,
    /// <c>t_threshold</c>, <c>t_high</c>) and the count of every canonical unit (the smaller of a unit and its
    /// reverse complement; a count already pools both strands; units are 2-bit codes A=0 C=1 G=2 T=3, first base most
    /// significant).
    /// </summary>
    public sealed class WindowMaskerCounts
    {
        /// <summary>Unit length in bases (1..16).</summary>
        public int UnitSize { get; init; }
        /// <summary><c>t_low</c> (the minimum useful unit count).</summary>
        public int TLow { get; init; }
        /// <summary><c>t_extend</c> (window score above which masking may be extended).</summary>
        public int TExtend { get; init; }
        /// <summary><c>t_threshold</c> (window score that triggers masking).</summary>
        public int TThreshold { get; init; }
        /// <summary><c>t_high</c> (the maximum useful unit count; stored counts are capped at the value used while counting).</summary>
        public int THigh { get; init; }
        /// <summary><c>-meta</c> note (<c>##note:</c> header line), or null.</summary>
        public string? Metadata { get; init; }
        /// <summary>Statistics comments of the ascii format (<c>#</c> lines, without the leading <c>#</c>): ecodes, the cumulative count distribution and the percentile thresholds.</summary>
        public IReadOnlyList<string> Comments { get; init; } = Array.Empty<string>();
        /// <summary>The format this table was read from (<see cref="WindowMaskerCountsFormat.Ascii"/> for a generated one).</summary>
        public WindowMaskerCountsFormat SourceFormat { get; init; } = WindowMaskerCountsFormat.Ascii;

        internal uint[]? Units { get; init; }
        internal int[]? StoredCounts { get; init; }
        internal OptHash? Hash { get; init; }
        /// <summary>Cache bit array of an <c>obinary</c> file (bit u set when the stored count of unit u or its reverse complement ≥ t_extend); null when absent.</summary>
        internal uint[]? CacheBits { get; init; }

        /// <summary>Number of stored units (canonical); a table that only exists as a hash is enumerated.</summary>
        public int UnitCount => Units?.Length ?? Entries().Count();

        /// <summary>The stored (canonical unit, count) pairs in ascending unit order.</summary>
        public IEnumerable<(uint Unit, int Count)> Entries()
        {
            if (Units is not null)
            {
                for (int i = 0; i < Units.Length; i++) yield return (Units[i], StoredCounts![i]);
                yield break;
            }

            foreach (uint u in HashedUnits())
            {
                int c = Count(u);
                if (c != 0) yield return (u, c);
            }
        }

        /// <summary>
        /// The canonical units a hash-only table can return a count for, ascending: the same set as the toolkit's
        /// <c>-convert</c> loop over all 4^unit codes (<c>CWinMaskCountsConverter</c>), read from the table entries
        /// instead. A key length that leaves more bits than an entry's secondary key can hold (never written by the
        /// toolkit) is not invertible; all codes are then tried, as the toolkit does.
        /// </summary>
        private IEnumerable<uint> HashedUnits()
        {
            var h = Hash!;
            int ub = 2 * UnitSize;
            if (ub - h.K > 7 || h.Roff > ub - h.K)
            {
                ulong total = 1UL << ub;
                for (ulong u = 0; u < total; u++)
                    if (u <= ReverseComplementCode((uint)u, UnitSize))
                        yield return (uint)u;
                yield break;
            }

            var found = new List<uint>();
            uint cmask = (uint)((1UL << h.Bc) - 1);
            ulong low = (1UL << h.Roff) - 1;
            for (ulong first = 0; first < 1UL << h.K; first++)
            {
                uint hval = h.Ht[(uint)first];
                uint coll = hval & cmask;
                if (coll == 0) continue;
                if (coll == 1)
                {
                    Store(hval >> 24, first);
                    continue;
                }

                uint start = hval >> h.Bc;
                if (start + (ulong)coll > h.M) throw new InvalidDataException($"Bad hash index at key {first}: {hval}.");
                for (uint i = start; i < start + coll; i++) Store((uint)(h.Vt[i] >> 9), first);
            }

            found.Sort();
            uint previous = 0;
            for (int i = 0; i < found.Count; i++)
            {
                if (i > 0 && found[i] == previous) continue;
                previous = found[i];
                yield return previous;
            }

            void Store(uint second, ulong first)
            {
                // With roff + k = 32 the secondary key carries no high bits (see UnitHash): the unit is the key and the
                // low bits, and it is stored only if its own secondary key is this one.
                bool wraps = h.Roff + h.K == 32;
                ulong high = wraps ? 0 : (ulong)(second >> h.Roff) << (h.Roff + h.K);
                ulong unit = high | (first << h.Roff) | (second & low);
                if (wraps && UnitHash((uint)unit, h.K, h.Roff).Second != second) return;
                if (unit < 1UL << ub && unit <= ReverseComplementCode((uint)unit, UnitSize)) found.Add((uint)unit);
            }
        }

        /// <summary>Stored count of a unit or its reverse complement (<c>CSeqMaskerUset::get_info</c>); 0 when absent.</summary>
        public int Count(uint unit)
        {
            uint rc = ReverseComplementCode(unit, UnitSize);
            if (rc < unit) unit = rc;
            if (Units is not null)
            {
                int i = Array.BinarySearch(Units, unit);
                return i >= 0 ? StoredCounts![i] : 0;
            }

            var h = Hash!;
            var (first, second) = UnitHash(unit, h.K, h.Roff);
            uint hval = h.Ht[first];
            uint cmask = (uint)((1UL << h.Bc) - 1);
            uint coll = hval & cmask;
            if (coll == 0) return 0;
            if (coll == 1)
                return second != (hval >> 24) ? 0 : (int)((hval >> h.Bc) & 0xFFF);
            uint start = hval >> h.Bc;
            if (start + coll > h.M) throw new InvalidDataException($"Bad hash index at key {first}: {hval}.");
            for (uint i = start; i < start + coll; i++)
                if ((h.Vt[i] >> 9) == second) return h.Vt[i] & 0x1FF;
            return 0;
        }

        /// <summary>Smallest stored count (the <c>ascii</c> reader's ambiguity unit is the rarest one).</summary>
        internal int MinStoredCount()
        {
            if (StoredCounts is not null) return StoredCounts.Length == 0 ? 0 : StoredCounts.Min();
            int min = int.MaxValue;
            foreach (var (_, c) in Entries()) min = Math.Min(min, c);
            return min == int.MaxValue ? 0 : min;
        }

        internal WindowMaskerCounts WithCacheBits(uint[] cba) => new()
        {
            UnitSize = UnitSize, TLow = TLow, TExtend = TExtend, TThreshold = TThreshold, THigh = THigh, Metadata = Metadata,
            Comments = Comments, SourceFormat = SourceFormat, Units = Units, StoredCounts = StoredCounts, Hash = Hash, CacheBits = cba,
        };

        // ---------------------------------------------------------------- writers

        private string Parameters() =>
            string.Create(CultureInfo.InvariantCulture, $"##parameters:unit={UnitSize} t_low={(TLow == 0 ? 1 : TLow)} t_high={THigh}");

        private IEnumerable<string> MetaLines(string fmt)
        {
            yield return $"##windowmasker-statistics-format-version:{fmt} 1.0.0";
            yield return "##windowmasker-statistics-algorithm-version:1.0.0";
            yield return Parameters();
            if (!string.IsNullOrEmpty(Metadata)) yield return "##note:" + Metadata;
        }

        private (uint[] Units, int[] Counts) RequireEntries()
        {
            if (Units is not null) return (Units, StoredCounts!);
            var e = Entries().ToList();
            return (e.Select(x => x.Unit).ToArray(), e.Select(x => x.Count).ToArray());
        }

        /// <summary><c>CSeqMaskerOstatAscii::doFinalize</c> (<c>-sformat ascii</c>).</summary>
        public string ToAscii()
        {
            var (units, counts) = RequireEntries();
            var sb = new StringBuilder();
            foreach (var l in MetaLines("ascii")) sb.Append(l).Append('\n');
            sb.Append(UnitSize.ToString(CultureInfo.InvariantCulture)).Append('\n');
            for (int i = 0; i < units.Length; i++)
                sb.Append(units[i].ToString("x", CultureInfo.InvariantCulture)).Append(' ')
                  .Append(counts[i].ToString(CultureInfo.InvariantCulture)).Append('\n');
            sb.Append('\n');
            foreach (var c in Comments) sb.Append('#').Append(c).Append('\n');
            sb.Append('\n');
            sb.Append(">t_low ").Append(TLow).Append('\n');
            sb.Append(">t_extend ").Append(TExtend).Append('\n');
            sb.Append(">t_threshold ").Append(TThreshold).Append('\n');
            sb.Append(">t_high ").Append(THigh).Append('\n');
            sb.Append('\n');
            return sb.ToString();
        }

        private static void Word(Stream o, uint w)
        {
            Span<byte> b = stackalloc byte[4];
            BinaryPrimitives.WriteUInt32LittleEndian(b, w);
            o.Write(b);
        }

        private void BinHeader(Stream o, string fmt)
        {
            Word(o, 3); // new binary id
            var meta = new List<byte>();
            foreach (var l in MetaLines(fmt)) { meta.AddRange(Encoding.ASCII.GetBytes(l)); meta.Add(0); }
            Word(o, (uint)meta.Count);
            o.Write(meta.ToArray());
        }

        /// <summary><c>CSeqMaskerOstatBin::doFinalize</c> (<c>-sformat binary</c>), little-endian words.</summary>
        public byte[] ToBinary() => ToBytes(WindowMaskerCountsFormat.Binary);

        private void WriteBinary(Stream o)
        {
            var (units, counts) = RequireEntries();
            BinHeader(o, "binary");
            Word(o, 0); // format identifier
            Word(o, (uint)UnitSize);
            for (int i = 0; i < units.Length; i++) { Word(o, units[i]); Word(o, (uint)counts[i]); }
            Word(o, (uint)TLow); Word(o, (uint)TExtend); Word(o, (uint)TThreshold); Word(o, (uint)THigh);
        }

        /// <summary><c>CSeqMaskerOstatOptAscii::write_out</c> (<c>-sformat oascii</c> + <c>-smem</c>).</summary>
        /// <exception cref="NotSupportedException">The file exceeds one string; use <see cref="WriteTo"/>.</exception>
        public string ToOAscii(int smemMb = 512) => Encoding.ASCII.GetString(ToBytes(WindowMaskerCountsFormat.OAscii, smemMb));

        private void WriteOAscii(Stream o, OptHash p)
        {
            using var w = new StreamWriter(o, Encoding.ASCII, 1 << 16, leaveOpen: true) { NewLine = "\n" };
            foreach (var l in MetaLines("oascii")) w.WriteLine(l);
            w.WriteLine("AAAA");
            w.WriteLine(UnitSize);
            w.WriteLine(string.Create(CultureInfo.InvariantCulture, $"{p.M} {p.K} {p.Roff} {p.Bc}"));
            foreach (int t in (ReadOnlySpan<int>)[TLow, TExtend, TThreshold, THigh]) w.WriteLine(t.ToString(CultureInfo.InvariantCulture));
            Span<char> number = stackalloc char[16];
            for (long i = 0; i < p.Ht.Length; i++)
            {
                p.Ht[(uint)i].TryFormat(number, out int n, default, CultureInfo.InvariantCulture);
                w.WriteLine(number[..n]);
            }

            foreach (ushort v in p.Vt) w.WriteLine((uint)v);
        }

        /// <summary>
        /// <c>CSeqMaskerOstatOptBin::write_out</c> (<c>-sformat obinary</c> + <c>-smem</c>). <paramref name="bitArray"/>
        /// = the cache bit array of <c>use_ba</c> (the 2.12.0 binary writes it for <c>-mk_counts</c> and for <c>-convert</c>: its files equal these with true).
        /// </summary>
        /// <exception cref="NotSupportedException">The file exceeds one byte array; use <see cref="WriteTo"/>.</exception>
        public byte[] ToOBinary(int smemMb = 512, bool bitArray = true) => ToBytes(WindowMaskerCountsFormat.OBinary, smemMb, bitArray);

        private void WriteOBinary(Stream o, OptHash p, bool bitArray)
        {
            BinHeader(o, "obinary");
            Word(o, bitArray ? 2u : 1u);
            Word(o, (uint)UnitSize); Word(o, p.M); Word(o, (uint)p.K); Word(o, (uint)p.Roff); Word(o, (uint)p.Bc);
            Word(o, (uint)TLow); Word(o, (uint)TExtend); Word(o, (uint)TThreshold); Word(o, (uint)THigh);
            if (bitArray)
            {
                Word(o, 1);
                var (units, counts) = RequireEntries();
                var cba = new uint[(1UL << (2 * UnitSize)) / 32];
                for (int i = 0; i < units.Length; i++)
                {
                    if (counts[i] < TExtend) continue;
                    uint rc = ReverseComplementCode(units[i], UnitSize);
                    cba[units[i] / 32] |= 1u << (int)(units[i] % 32);
                    cba[rc / 32] |= 1u << (int)(rc % 32);
                }

                foreach (uint w in cba) Word(o, w);
            }

            for (long i = 0; i < p.Ht.Length; i++) Word(o, p.Ht[(uint)i]);
            foreach (ushort v in p.Vt) { o.WriteByte((byte)v); o.WriteByte((byte)(v >> 8)); }
        }

        /// <summary>
        /// Writes the file in <paramref name="format"/> to <paramref name="output"/> (the route for the optimised
        /// files of unit 16 with a large <c>-smem</c>, which exceed 2 GB). <paramref name="smemMb"/> and
        /// <paramref name="bitArray"/> apply to the optimised formats only.
        /// </summary>
        /// <exception cref="InvalidOperationException">No hash parameters satisfy <paramref name="smemMb"/> (the toolkit's <c>insufficient memory</c>).</exception>
        public void WriteTo(Stream output, WindowMaskerCountsFormat format, int smemMb = 512, bool bitArray = true)
        {
            ArgumentNullException.ThrowIfNull(output);
            switch (format)
            {
                case WindowMaskerCountsFormat.Ascii: output.Write(Encoding.ASCII.GetBytes(ToAscii())); break;
                case WindowMaskerCountsFormat.Binary: WriteBinary(output); break;
                case WindowMaskerCountsFormat.OAscii: WriteOAscii(output, BuildOptHash(smemMb)); break;
                default: WriteOBinary(output, BuildOptHash(smemMb), bitArray); break;
            }
        }

        /// <summary>Serialises in <paramref name="format"/> (text formats as ASCII bytes).</summary>
        /// <exception cref="NotSupportedException">The file exceeds one byte array; use <see cref="WriteTo"/>.</exception>
        public byte[] ToBytes(WindowMaskerCountsFormat format, int smemMb = 512, bool bitArray = true)
        {
            if (format == WindowMaskerCountsFormat.Ascii) return Encoding.ASCII.GetBytes(ToAscii());
            using var ms = new MemoryStream();
            try
            {
                WriteTo(ms, format, smemMb, bitArray);
                return ms.ToArray();
            }
            catch (IOException e)
            {
                throw new NotSupportedException("The counts file exceeds one byte array; write it with WriteTo(Stream).", e);
            }
        }

        /// <summary><c>CSeqMaskerOstatOpt::doFinalize</c>: the hash-table layout (key length k, right offset, collision bits).</summary>
        private OptHash BuildOptHash(int smemMb)
        {
            var (units, counts) = RequireEntries();
            ulong smemBytes = (ulong)(ushort)smemMb * 1048576UL; // the toolkit keeps -smem in a Uint2
            int ub = 2 * UnitSize;
            int k = ub - 1;
            ulong emem = 1UL << (k + 2);
            while (k >= ub - 7)
            {
                if (emem <= smemBytes) break;
                emem /= 2;
                k--;
            }

            if (k < ub - 7) throw new InvalidOperationException("Can not find parameters to satisfy memory requirements.");
            var ht = new HashWords(1L << k);
            int roff = 0, bc = 0;
            uint m = 0;
            while (k >= ub - 7)
            {
                roff = FindBestRoff(units, ub, k, out int maxColl, out m, ht);
                bc = 0;
                while ((1UL << bc) <= (ulong)maxColl) bc++;
                if (bc <= 7)
                {
                    int b0 = 0;
                    while ((1UL << b0) <= m) b0++;
                    if (b0 + bc <= 32 && 2UL * m + (1UL << (k + 2)) <= smemBytes)
                        break;
                }

                k--;
            }

            if (k < ub - 7) throw new InvalidOperationException("Can not find parameters to satisfy memory requirements.");
            ht.Shrink(1L << k);
            ht.Clear();
            foreach (uint u in units) ht[UnitHash(u, k, roff).First]++;
            var vt = new ushort[m];
            uint vend = 0;
            uint collMask = (uint)((1UL << bc) - 1);
            for (int i = 0; i < units.Length; i++)
            {
                var (first, second) = UnitHash(units[i], k, roff);
                byte ccount = (byte)(ht[first] & collMask);
                if (ccount == 0) continue;
                if (ccount == 1)
                {
                    ht[first] += (uint)counts[i] << bc;
                    ht[first] += (uint)second << 24;
                }
                else
                {
                    if ((ht[first] & ~collMask) == 0)
                    {
                        vend += ccount;
                        ht[first] += (vend - 1) << bc;
                    }
                    else
                    {
                        ht[first] -= 1u << bc;
                    }

                    vt[ht[first] >> bc] = (ushort)((second << 9) + counts[i]);
                }
            }

            return new OptHash(k, roff, bc, m, ht, vt);
        }

        /// <summary>
        /// <c>CSeqMaskerUtil::hash_code</c>: the key and the 8-bit secondary key of a unit. All shifts are 32-bit on
        /// purpose. At unit 16 the best offset can be <c>32 - k</c>; the toolkit then shifts a 32-bit unit by 32
        /// (undefined in C++), which the x86 binary executes as a shift by 0, and so does a C# <see cref="uint"/> shift:
        /// the secondary key is the low byte of <c>(unit &lt;&lt; roff) + (unit &amp; mask)</c>, not the low bits alone.
        /// </summary>
        private static (uint First, byte Second) UnitHash(uint unit, int k, int roff)
        {
            uint first = (unit >> roff) & (uint)((1UL << k) - 1);
            byte second = unchecked((byte)(((unit >> (roff + k)) << roff) + (unit & ((1u << roff) - 1))));
            return (first, second);
        }

        private static int FindBestRoff(uint[] units, int ub, int k, out int maxColl, out uint m, HashWords ht)
        {
            ulong sz = 1UL << k;
            int n = ub - k + 1;
            var mxcoll = new byte[n];
            var ncoll = new uint[n];
            var avcoll = new double[n];
            for (int i = 0; i < n; i++)
            {
                ht.Clear();
                foreach (uint u in units) ht[UnitHash(u, k, i).First]++;
                uint max = 0, t = 0, tc = 0;
                for (ulong l = 0; l < sz; l++)
                {
                    uint v = ht[(uint)l];
                    if (v > max) max = v;
                    if (v > 1) { tc++; t += v; }
                }

                mxcoll[i] = (byte)max; // Uint1 in the toolkit
                avcoll[i] = tc > 0 ? (double)t / tc : 0;
                ncoll[i] = t;
            }

            int roff = 0;
            for (int i = 1; i < n; i++)
                if (avcoll[i] < avcoll[roff]) roff = i;
            maxColl = mxcoll[roff];
            m = ncoll[roff];
            return roff;
        }
    }

    /// <summary><c>CSeqMaskerUtil::reverse_complement</c> of a 2-bit unit code.</summary>
    internal static uint ReverseComplementCode(uint seq, int size)
    {
        uint result = 0;
        for (int i = 0; i < size; i++)
            result = (result << 2) | (~((seq >> (2 * i)) & 3u) & 3u);
        return result;
    }

    /// <summary>
    /// <c>windowmasker -mk_counts</c> (<c>CWinMaskCountsGenerator</c>): counts every canonical unit of the genome (both
    /// strands pooled; a unit window containing a non-ACGT base is skipped), derives <c>t_low</c>, <c>t_extend</c>,
    /// <c>t_threshold</c>, <c>t_high</c> from the percentiles of the distribution of canonical units (a unit weighs 1
    /// when it is its own reverse complement, else 2; counts ≥ 500 share the last bin) and stores the units with
    /// count ≥ the minimum, capped at <c>t_high</c>.
    /// </summary>
    /// <param name="sequences">The genome (id, sequence); case-insensitive, any other symbol resets the unit.</param>
    /// <param name="unitSize">Unit length 1..16 (<c>-unit</c>); null/0 = derived from the genome size as the toolkit does
    /// (the largest k ≤ 15 with <c>genomeSize / 4^k ≥ 5</c>, plus one — see remarks).</param>
    /// <param name="genomeSize">Genome size for the unit-size rule (<c>-genome_size</c>); null = total length of the input.</param>
    /// <param name="tLow">Minimum unit count to store (<c>-t_low</c>); null/0 = derive from the percentiles (second pass).</param>
    /// <param name="tHigh">Cap of stored counts (<c>-t_high</c>); null/0 = derive. With both given the percentile pass is single.</param>
    /// <param name="percentiles">Four percentiles for t_low, t_extend, t_threshold, t_high (windowmasker <c>-th</c> internal default 90, 99, 99.5, 99.8).</param>
    /// <param name="metadata"><c>-meta</c> note.</param>
    /// <remarks>
    /// <c>-checkdup</c> and <c>-mem</c> of the tool do not change the counts: <c>CheckDuplicates</c> only logs warnings
    /// (<c>win_mask_dup_table.cpp</c> has no throw/exclusion), and the memory option only splits the counting into
    /// prefix passes of the same result.
    /// </remarks>
    /// <exception cref="ArgumentException">Bad unit size or percentiles, or no residues. A genome with residues but no countable unit gives a table
    /// without units and with all four thresholds 0 (see <see cref="FindRepetitiveRegions"/> for how such a table masks).</exception>
    public static WindowMaskerCounts GenerateWindowMaskerCounts(
        IEnumerable<(string Id, string Sequence)> sequences,
        int? unitSize = null,
        long? genomeSize = null,
        int? tLow = null,
        int? tHigh = null,
        IReadOnlyList<double>? percentiles = null,
        string? metadata = null)
    {
        ArgumentNullException.ThrowIfNull(sequences);
        var seqs = sequences.ToList();
        double[] th = [90, 99, 99.5, 99.8];
        if (percentiles is not null)
        {
            if (percentiles.Count != 4) throw new ArgumentException("Exactly four percentiles are required.", nameof(percentiles));
            th = percentiles.ToArray();
        }

        int us = unitSize ?? 0;
        if (us is < 0 or > 16) throw new ArgumentOutOfRangeException(nameof(unitSize), "Unit size must be 1..16.");
        if (us == 0)
        {
            ulong gs = (ulong)(genomeSize is > 0 ? genomeSize.Value : seqs.Sum(s => (long)(s.Sequence?.Length ?? 0)));
            if (gs == 0) throw new ArgumentException("Empty genome.", nameof(sequences));
            for (us = 15; us > 0; us--)
                if ((gs >> (2 * us)) >= 5) break;
            us++;
        }

        int minArg = tLow ?? 0, maxArg = tHigh ?? 0;
        bool hasMin = minArg != 0, noExtra = minArg != 0 && maxArg != 0;
        const int maxCount = 500;

        // Canonical counting (process(): unit <= runit counted at unit, runit <= unit at runit; a palindrome twice).
        var canon = new Dictionary<uint, uint>();
        ulong unitMask = us == 16 ? 0xFFFFFFFFUL : (1UL << (2 * us)) - 1;
        foreach (var (_, s) in seqs)
        {
            if (string.IsNullOrEmpty(s)) continue;
            int run = 0;
            ulong unit = 0;
            foreach (char ch in s)
            {
                int c = SequenceComplexity.AcgtCode(ch);
                if (c < 0) { run = 0; unit = 0; continue; }
                unit = ((unit << 2) & unitMask) + (uint)c;
                if (run >= us - 1)
                {
                    uint u = (uint)unit, ru = ReverseComplementCode(u, us);
                    if (u <= ru) canon[u] = canon.GetValueOrDefault(u) + 1;
                    if (ru <= u) canon[ru] = canon.GetValueOrDefault(ru) + 1;
                }

                run++;
            }
        }

        var ordered = canon.OrderBy(kv => kv.Key).ToArray();
        // A genome with residues but no countable unit (records shorter than the unit, all N) still gives a table: no units, every
        // threshold 0, as windowmasker 2.12.0 writes it. Without any residue the tool stops in the FASTA reader ("No residues given").
        if (ordered.Length == 0 && !seqs.Any(s => !string.IsNullOrEmpty(s.Sequence)))
            throw new ArgumentException("The input has no residues.", nameof(sequences));

        ulong totalEcodes = 0;
        var scoreCounts = new ulong[maxCount];
        int minCount = minArg == 0 ? 1 : minArg;
        int tHighCap = maxArg;
        List<(uint, int)>? stored = null;

        void Pass(bool output)
        {
            totalEcodes = 0;
            Array.Clear(scoreCounts);
            stored = output ? new List<(uint, int)>() : null;
            foreach (var (u, c) in ordered)
            {
                bool pal = u == ReverseComplementCode(u, us);
                totalEcodes += pal ? 1UL : 2UL;
                if (c >= minCount)
                {
                    int bin = c >= maxCount ? maxCount - 1 : (int)c - 1;
                    scoreCounts[bin] += pal ? 1UL : 2UL;
                    if (output) stored!.Add((u, (int)Math.Min(c, (uint)(tHighCap > 0 ? tHighCap : int.MaxValue))));
                }
            }
        }

        // C++: (counts > t_high) ? t_high : counts, with t_high = 0 meaning "not yet derived" (no output then).
        Pass(noExtra);
        var index = new int[4];
        var comments = new List<string>();
        void Distribution(bool record, bool deriveIndex)
        {
            for (int i = 1; i < maxCount; i++) scoreCounts[i] += scoreCounts[i - 1];
            uint offset = (uint)(totalEcodes - scoreCounts[maxCount - 1]);
            if (record) comments.Add(" " + totalEcodes.ToString(CultureInfo.InvariantCulture) + " ecodes");
            double previous = 0.0;
            for (int i = 1; i <= maxCount; i++)
            {
                uint cum = (uint)(scoreCounts[i - 1] + offset);
                double current = 100.0 * ((double)cum / (double)totalEcodes);
                if (record)
                    comments.Add(" " + i.ToString(CultureInfo.InvariantCulture) + "\t" + cum.ToString(CultureInfo.InvariantCulture) + "\t" + FormatG(current));
                if (deriveIndex)
                    for (int j = 0; j < 4; j++)
                        if (previous < th[j] && current >= th[j]) index[j] = i;
                previous = current;
            }
        }

        if (noExtra)
        {
            Distribution(true, true);
        }
        else
        {
            Distribution(false, true);
            if (!hasMin) minCount = index[0];
            if (tHighCap == 0) tHighCap = index[3];
            if (minCount == 0) minCount = 1;
            Pass(true);
            Distribution(true, false);
        }

        comments.Add("");
        for (int i = 0; i < 4; i++)
            comments.Add(" " + FormatG(th[i]) + "%% threshold at " + index[i].ToString(CultureInfo.InvariantCulture));

        return new WindowMaskerCounts
        {
            UnitSize = us,
            TLow = index[0], TExtend = index[1], TThreshold = index[2], THigh = index[3],
            Metadata = string.IsNullOrEmpty(metadata) ? null : metadata,
            Comments = comments,
            Units = stored!.Select(x => x.Item1).ToArray(),
            StoredCounts = stored!.Select(x => x.Item2).ToArray(),
        };
    }

    /// <summary>C++ <c>ostream &lt;&lt; double</c> (six significant digits, <c>%g</c>).</summary>
    private static string FormatG(double v)
    {
        if (double.IsNaN(v)) return "-nan"; // 0 / 0 ecodes of an empty table, as the x86-64 tool prints it
        string s = v.ToString("G6", CultureInfo.InvariantCulture);
        int e = s.IndexOf('E');
        if (e < 0) return s;
        string mant = s[..e], exp = s[(e + 1)..];
        char sign = exp[0] == '-' ? '-' : '+';
        string digits = exp.TrimStart('+', '-').TrimStart('0');
        return mant + "e" + sign + digits.PadLeft(2, '0');
    }

    // ------------------------------------------------------------------ reader

    /// <summary>Reads a counts file of any format (<c>CSeqMaskerIstatFactory::DiscoverStatType</c>) from text.</summary>
    public static WindowMaskerCounts ParseWindowMaskerCounts(string text)
    {
        ArgumentNullException.ThrowIfNull(text);
        return ParseWindowMaskerCounts(Encoding.UTF8.GetBytes(text));
    }

    /// <summary>
    /// Reads a counts file of any format: the new-binary header (word 3 + metadata block), the text <c>##</c> header,
    /// then the format word (0 = binary, <c>AAAA</c> = oascii, 1/2 = obinary, otherwise ascii) as
    /// <c>CSeqMaskerIstatFactory::DiscoverStatType</c>; units of the ascii format are not filtered by a minimum
    /// (<see cref="FindRepetitiveRegions"/> applies <c>-t_low</c> as the toolkit does).
    /// </summary>
    /// <exception cref="InvalidDataException">Malformed or truncated file.</exception>
    public static WindowMaskerCounts ParseWindowMaskerCounts(byte[] data)
    {
        ArgumentNullException.ThrowIfNull(data);
        return ReadWindowMaskerCounts(new MemoryStream(data, writable: false));
    }

    /// <summary>
    /// <see cref="ParseWindowMaskerCounts(byte[])"/> for a seekable stream (a file): the optimised formats are read
    /// entry by entry, so files above 2 GB (unit 16 with a large <c>-smem</c>) can be used.
    /// </summary>
    /// <exception cref="ArgumentException">The stream cannot seek.</exception>
    /// <exception cref="InvalidDataException">Malformed or truncated file.</exception>
    public static WindowMaskerCounts ReadWindowMaskerCounts(Stream input)
    {
        ArgumentNullException.ThrowIfNull(input);
        if (!input.CanSeek) throw new ArgumentException("A seekable stream is required.", nameof(input));
        long origin = input.Position;
        var md = new List<string>();
        uint w0 = PeekWord(input) ?? throw new InvalidDataException("File too short.");
        if (w0 == 3)
        {
            input.Position += 4;
            uint sz = ReadWord(input);
            if (sz > input.Length - input.Position) throw new InvalidDataException("File too short.");
            var meta = new byte[sz];
            input.ReadExactly(meta);
            foreach (var part in Encoding.ASCII.GetString(meta).Split('\0', StringSplitOptions.RemoveEmptyEntries)) md.Add(part);
        }
        else if (w0 >= 3)
        {
            while (true)
            {
                long at = input.Position;
                int first = input.ReadByte(), second = input.ReadByte();
                if (first != '#' || second != '#') { input.Position = at; break; }
                var line = new StringBuilder("##");
                for (int b = input.ReadByte(); b >= 0 && b != '\n'; b = input.ReadByte()) line.Append((char)b);
                md.Add(line.ToString());
            }
        }

        string? note = md.Select(l => (l, p: l.IndexOf(':', 2))).Where(x => x.p > 0 && x.l[2..x.p] == "note").Select(x => x.l[(x.p + 1)..]).FirstOrDefault();
        uint fw = PeekWord(input) ?? 1;
        if (w0 != 3 && w0 >= 3 && fw == 0x41414141) return ParseOAscii(input, note);
        if (fw is 1 or 2) return ParseOBinary(input, note);

        // ascii and binary hold one record per stored unit: read whole (the binary header offset is relative).
        if (input.Length - input.Position > Array.MaxLength) throw new InvalidDataException($"Counts file too large from offset {input.Position - origin}.");
        var rest = new byte[input.Length - input.Position];
        input.ReadExactly(rest);
        return fw == 0 ? ParseBinary(rest, 0, note) : ParseAscii(rest, 0, note);
    }

    private static uint? PeekWord(Stream s)
    {
        if (s.Length - s.Position < 4) return null;
        uint v = ReadWord(s);
        s.Position -= 4;
        return v;
    }

    private static uint ReadWord(Stream s)
    {
        Span<byte> b = stackalloc byte[4];
        if (s.ReadAtLeast(b, 4, throwOnEndOfStream: false) < 4) throw new InvalidDataException("File too short.");
        return BinaryPrimitives.ReadUInt32LittleEndian(b);
    }

    private static WindowMaskerCounts ParseAscii(byte[] data, int pos, string? note)
    {
        var lines = Encoding.ASCII.GetString(data.AsSpan(pos..)).Split('\n');
        int unitSize = 0, tLow = 0, tExt = 0, tThr = 0, tHigh = 0;
        var units = new List<uint>();
        var counts = new List<int>();
        var comments = new List<string>();
        bool start = true;
        foreach (var raw in lines)
        {
            string line = raw.TrimEnd('\r');
            if (line.Length == 0) continue;
            if (line[0] == '#') { comments.Add(line[1..]); continue; }
            if (line[0] == '>')
            {
                var parts = line[1..].Split([' ', '\t'], 2, StringSplitOptions.RemoveEmptyEntries);
                if (parts.Length < 2) throw new InvalidDataException("Bad parameter line: " + line);
                int v = int.Parse(parts[1].Trim(), CultureInfo.InvariantCulture);
                switch (parts[0])
                {
                    case "t_threshold": tThr = v; break;
                    case "t_extend": tExt = v; break;
                    case "t_low": tLow = v; break;
                    case "t_high": tHigh = v; break;
                }

                continue;
            }

            if (start)
            {
                start = false;
                unitSize = int.Parse(line.Trim(), CultureInfo.InvariantCulture);
                continue;
            }

            var f = line.Split([' ', '\t'], StringSplitOptions.RemoveEmptyEntries);
            if (f.Length < 2) throw new InvalidDataException("Bad unit line: " + line);
            units.Add(uint.Parse(f[0], NumberStyles.HexNumber, CultureInfo.InvariantCulture));
            counts.Add(int.Parse(f[1], CultureInfo.InvariantCulture));
        }

        // A missing or zero t_* value is accepted here: CSeqMaskerIstatAscii checks it after the command-line overrides (RequireAsciiThresholds).
        CheckUnitSize(unitSize);
        return Build(unitSize, tLow, tExt, tThr, tHigh, note, comments, WindowMaskerCountsFormat.Ascii, units, counts, null);
    }

    /// <summary><c>CSeqMaskerIstatAscii</c> (also behind <c>-convert</c>): every threshold, after the command-line overrides, must be non-zero
    /// ("bad parameter value"). The binary reader has no such check.</summary>
    private static void RequireAsciiThresholds(WindowMaskerCounts counts, int threshold, int extend, int tHigh, int tLow)
    {
        if (counts.SourceFormat != WindowMaskerCountsFormat.Ascii) return;
        var bad = new List<string>();
        if (threshold == 0) bad.Add("t_threshold");
        if (extend == 0) bad.Add("t_extend");
        if (tHigh == 0) bad.Add("t_high");
        if (tLow == 0) bad.Add("t_low");
        if (bad.Count > 0) throw new InvalidDataException("Missing counts parameter(s): " + string.Join(' ', bad));
    }

    private static void CheckUnitSize(int unitSize)
    {
        if (unitSize is < 1 or > 16) throw new InvalidDataException("Unit size must be in [1,16].");
    }

    private static WindowMaskerCounts Build(int us, int tLow, int tExt, int tThr, int tHigh, string? note, IReadOnlyList<string> comments,
        WindowMaskerCountsFormat fmt, List<uint>? units, List<int>? counts, OptHash? hash)
    {
        uint[]? u = null; int[]? c = null;
        if (units is not null)
        {
            var order = Enumerable.Range(0, units.Count).OrderBy(i => units[i]).ToArray();
            u = order.Select(i => units[i]).ToArray();
            c = order.Select(i => counts![i]).ToArray();
        }

        return new WindowMaskerCounts
        {
            UnitSize = us, TLow = tLow, TExtend = tExt, TThreshold = tThr, THigh = tHigh,
            Metadata = note, Comments = comments, SourceFormat = fmt, Units = u, StoredCounts = c, Hash = hash,
        };
    }

    private static WindowMaskerCounts ParseBinary(byte[] data, int pos, string? note)
    {
        // [format word 0][unit size][ (unit, count) pairs ][t_low t_extend t_threshold t_high]
        if (data.Length - pos < 8 + 16) throw new InvalidDataException("Wrong file size.");
        int us = (int)BinaryPrimitives.ReadUInt32LittleEndian(data.AsSpan((pos + 4)..));
        CheckUnitSize(us);
        int datalen = data.Length - pos - 8 - 16;
        if (datalen % 8 != 0) throw new InvalidDataException("Wrong length.");
        var units = new List<uint>();
        var counts = new List<int>();
        for (int p = pos + 8; p < pos + 8 + datalen; p += 8)
        {
            units.Add(BinaryPrimitives.ReadUInt32LittleEndian(data.AsSpan(p..)));
            counts.Add((int)BinaryPrimitives.ReadUInt32LittleEndian(data.AsSpan((p + 4)..)));
        }

        int t = pos + 8 + datalen;
        int R(int i) => (int)BinaryPrimitives.ReadUInt32LittleEndian(data.AsSpan((t + 4 * i)..));
        return Build(us, R(0), R(1), R(2), R(3), note, Array.Empty<string>(), WindowMaskerCountsFormat.Binary, units, counts, null);
    }

    private static void CheckHash(int k, int roff, int bc, int us)
    {
        if (k == 0 || k > 2 * us - 1) throw new InvalidDataException("Hash key size must be in [1,2*unit_size - 1].");
        if (roff > 32 - k) throw new InvalidDataException("Offset must be in [0,32 - hash_key_size].");
        if (bc == 0 || bc > 32 - k) throw new InvalidDataException("Shift must be in [1, 32 - hash_key_size].");
    }

    private static WindowMaskerCounts ParseOBinary(Stream input, string? note)
    {
        var s = new BufferedStream(input, 1 << 16);
        uint R() => ReadWord(s);
        bool useOpt = R() != 1;
        int us = (int)R();
        CheckUnitSize(us);
        uint m = R();
        int k = (int)R(), roff = (int)R(), bc = (int)R();
        CheckHash(k, roff, bc, us);
        int tLow = (int)R(), tExt = (int)R(), tThr = (int)R(), tHigh = (int)R();
        uint[]? cba = null;
        if (useOpt && R() > 0)
        {
            long words = (long)((1UL << (2 * us)) / 32);
            if (4 * words > s.Length - s.Position) throw new InvalidDataException("Not enough data to fill the cache bit array.");
            cba = new uint[words];
            for (int i = 0; i < cba.Length; i++) cba[i] = R();
        }

        if (4L << k > s.Length - s.Position) throw new InvalidDataException("Not enough data to fill the hash table.");
        var ht = new HashWords(1L << k);
        for (long i = 0; i < ht.Length; i++) ht[(uint)i] = R();
        if (2L * m > s.Length - s.Position) throw new InvalidDataException("Not enough data to fill the values table.");
        var vt = new ushort[m];
        Span<byte> two = stackalloc byte[2];
        for (int i = 0; i < vt.Length; i++)
        {
            s.ReadExactly(two);
            vt[i] = BinaryPrimitives.ReadUInt16LittleEndian(two);
        }

        var res = Build(us, tLow, tExt, tThr, tHigh, note, Array.Empty<string>(), WindowMaskerCountsFormat.OBinary, null, null, new OptHash(k, roff, bc, m, ht, vt));
        return cba is null ? res : res.WithCacheBits(cba);
    }

    private static WindowMaskerCounts ParseOAscii(Stream input, string? note)
    {
        using var r = new StreamReader(input, Encoding.ASCII, detectEncodingFromByteOrderMarks: false, 1 << 16, leaveOpen: true);
        string Line() => r.ReadLine()?.Trim() ?? throw new InvalidDataException("File too short.");
        uint Number() => uint.TryParse(Line(), NumberStyles.Integer, CultureInfo.InvariantCulture, out uint v)
            ? v : throw new InvalidDataException("Bad number in an oascii counts file.");
        Line(); // AAAA
        int us = (int)Number();
        CheckUnitSize(us);
        var h = Line().Split(' ', StringSplitOptions.RemoveEmptyEntries);
        if (h.Length < 4) throw new InvalidDataException("Bad hash parameter line.");
        uint m = uint.Parse(h[0], CultureInfo.InvariantCulture);
        int k = int.Parse(h[1], CultureInfo.InvariantCulture), roff = int.Parse(h[2], CultureInfo.InvariantCulture), bc = int.Parse(h[3], CultureInfo.InvariantCulture);
        CheckHash(k, roff, bc, us);
        int tLow = (int)Number(), tExt = (int)Number(), tThr = (int)Number(), tHigh = (int)Number();
        if (2L * ((1L << k) + m) - 1 > input.Length) throw new InvalidDataException("Not enough lines to fill the hash and values tables.");
        var ht = new HashWords(1L << k);
        for (long i = 0; i < ht.Length; i++) ht[(uint)i] = Number();
        var vt = new ushort[m];
        for (int i = 0; i < vt.Length; i++) vt[i] = (ushort)Number();
        return Build(us, tLow, tExt, tThr, tHigh, note, Array.Empty<string>(), WindowMaskerCountsFormat.OAscii, null, null, new OptHash(k, roff, bc, m, ht, vt));
    }

    /// <summary>
    /// <c>windowmasker -convert</c> (<c>CWinMaskCountsConverter</c>): every canonical unit with a non-zero stored count
    /// and the four parameters are written in the new format; the metadata note of the input is kept unless replaced.
    /// The ascii statistics comments are not carried over (the converter writes none).
    /// </summary>
    public static WindowMaskerCounts ConvertWindowMaskerCounts(WindowMaskerCounts counts, string? metadata = null)
    {
        ArgumentNullException.ThrowIfNull(counts);
        RequireAsciiThresholds(counts, counts.TThreshold, counts.TExtend, counts.THigh, counts.TLow);
        var e = counts.Entries().ToList();
        return new WindowMaskerCounts
        {
            UnitSize = counts.UnitSize, TLow = counts.TLow, TExtend = counts.TExtend, TThreshold = counts.TThreshold, THigh = counts.THigh,
            Metadata = string.IsNullOrEmpty(metadata) ? counts.Metadata : metadata,
            Units = e.Select(x => x.Unit).ToArray(), StoredCounts = e.Select(x => x.Count).ToArray(),
        };
    }

    // --------------------------------------------------------- masking with a table

    /// <summary>
    /// <c>windowmasker -ustat</c>: masks with a precomputed table (<see cref="FindRepetitiveRegions"/> with
    /// <c>counts</c>). T_threshold / T_extend default to the table's, the unit-score cut-offs follow
    /// <c>CSeqMaskerIstat*::at</c> (count 0 or &lt; the table's t_low scores (t_low+1)/2, count &gt; t_high scores t_high;
    /// <c>-t_low</c> = <see cref="WindowMaskerOptions.TLow"/> raises the table's t_low (the larger of both is used, measured on the
    /// 2.12.0 binary: a smaller -t_low changes nothing), <c>-t_high</c> = <see cref="WindowMaskerOptions.THigh"/> replaces t_high,
    /// the default unit score of a rare unit is (t_low+1)/2 of the effective t_low,
    /// <c>-set_t_low/-set_t_high</c> = <see cref="WindowMaskerOptions.UseMinCount"/>/<see cref="WindowMaskerOptions.UseMaxCount"/>;
    /// a zero threshold left after these overrides is an error for an ascii (or in-memory generated) table and is used as it is for a binary table;
    /// measured against the 2.12.0 binary on every format, the master sources' unconditional file t_low is not what 2.12.0 does).
    /// </summary>
    private static IEnumerable<(string SequenceId, int Start, int End, int Copies)> FindRepetitiveRegionsFromCounts(
        IEnumerable<(string Id, string Sequence)> sequences, WindowMaskerCounts counts, int? minCopies, int? windowSize,
        int? extendCopies, WindowMaskerOptions? options)
    {
        if (options is not null && (options.LowPercentile is not null || options.ExtendPercentile is not null
            || options.ThresholdPercentile is not null || options.HighPercentile is not null))
            throw new ArgumentException("Percentile thresholds are derived while counting; with a counts table use the counts' own thresholds or minCopies/extendCopies.", nameof(options));
        var shape = ParsePattern(options?.Pattern);
        int us = counts.UnitSize;
        CheckUnitSize(us);
        if (shape is not null && shape.Kept.Length != us)
            throw new ArgumentException($"The pattern keeps {shape.Kept.Length} positions but the counts table has unit size {us} (CSeqMaskerWindowPattern).", nameof(options));
        int span = shape?.Span ?? us;
        int window = windowSize ?? span + WindowMaskerDefaultWindowExtra;
        ArgumentOutOfRangeException.ThrowIfLessThan(window, span);
        // -t_thres / -t_extend: a given value must be >= 1 (0 = -t_extend not given, removed by the caller)
        if (minCopies is < 1) throw new ArgumentOutOfRangeException(nameof(minCopies), minCopies, "T_threshold must be at least 1.");
        if (extendCopies is < 0) throw new ArgumentOutOfRangeException(nameof(extendCopies), extendCopies, "T_extend must not be negative.");
        int threshold = minCopies ?? counts.TThreshold;
        int extend = extendCopies ?? counts.TExtend;
        ValidateWindowMaskerOptions(options);

        int Lookup(uint code) => counts.Count(code);

        int tLow = Math.Max(options?.TLow ?? 0, counts.TLow);
        int tHigh = options?.THigh ?? counts.THigh;
        RequireAsciiThresholds(counts, threshold, extend, tHigh, tLow);
        var scoring = new MaskScoring(threshold, extend, true, tLow, tHigh,
            options?.UseMinCount ?? (tLow + 1) / 2, options?.UseMaxCount ?? tHigh);

        var seqs = sequences.Select(s => (s.Id, Sequence: SequenceCase.ToUpperAscii(s.Sequence ?? string.Empty))).ToList();
        int[] Scores(string seq) => TableUnitScores(seq, span, shape?.Kept, us, Lookup);
        int ambigCount = counts.SourceFormat is WindowMaskerCountsFormat.Ascii ? counts.MinStoredCount() : Lookup(0);
        var model = new UnitModel(span, shape is not null && shape.Kept.Length != shape.Span, true,
            Scores, () => throw new NotSupportedException(), () => ambigCount,
            counts.CacheBits is { } cba ? seq => TableUnitBits(seq, span, shape?.Kept, us, cba) : null);
        if (options is { MergePass: true } && model.HasUnits)
            scoring = scoring with { Merge = options, AmbiguousUnitScore = scoring.Score(ambigCount) };
        if (options is { Dust: true })
            scoring = scoring with { DustLevel = options.DustLevel };
        return FindRepetitiveRegionsCore(seqs, window, model, scoring);
    }

    /// <summary>Count of the (kept-base) unit at every start of an upper-case sequence; -1 for a non-ACGT base at a kept position.</summary>
    private static int[] TableUnitScores(string seq, int span, int[]? kept, int us, Func<uint, int> lookup)
    {
        var scores = new int[Math.Max(0, seq.Length - span + 1)];
        for (int j = 0; j < scores.Length; j++)
        {
            uint code = 0;
            bool ok = true;
            for (int i = 0; i < us; i++)
            {
                int c = SequenceComplexity.AcgtCode(seq[j + (kept is null ? i : kept[i])]);
                if (c < 0) { ok = false; break; }
                code = (code << 2) | (uint)c;
            }

            scores[j] = ok ? lookup(code) : -1;
        }

        return scores;
    }

    /// <summary>Cache bit of the unit at every start (<c>CSeqMaskerCacheBoost::bit_at</c>; false for an invalid unit).</summary>
    private static bool[] TableUnitBits(string seq, int span, int[]? kept, int us, uint[] cba)
    {
        var bits = new bool[Math.Max(0, seq.Length - span + 1)];
        for (int j = 0; j < bits.Length; j++)
        {
            uint code = 0;
            bool ok = true;
            for (int i = 0; i < us; i++)
            {
                int c = SequenceComplexity.AcgtCode(seq[j + (kept is null ? i : kept[i])]);
                if (c < 0) { ok = false; break; }
                code = (code << 2) | (uint)c;
            }

            bits[j] = ok && ((cba[code / 32] >> (int)(code % 32)) & 1u) != 0;
        }

        return bits;
    }
}

