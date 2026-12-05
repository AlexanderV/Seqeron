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
    internal sealed record OptHash(int K, int Roff, int Bc, uint M, uint[] Ht, ushort[] Vt);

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

        /// <summary>Number of stored units (canonical); throws for a table that only exists as a hash.</summary>
        public int UnitCount => Units?.Length ?? Entries().Count();

        /// <summary>The stored (canonical unit, count) pairs in ascending unit order.</summary>
        public IEnumerable<(uint Unit, int Count)> Entries()
        {
            if (Units is not null)
            {
                for (int i = 0; i < Units.Length; i++) yield return (Units[i], StoredCounts![i]);
                yield break;
            }

            if (UnitSize > 12)
                throw new NotSupportedException("A hash-table counts file can be enumerated for unit sizes up to 12 only.");
            ulong total = 1UL << (2 * UnitSize);
            for (ulong u = 0; u < total; u++)
            {
                if (u > ReverseComplementCode((uint)u, UnitSize)) continue;
                int c = Count((uint)u);
                if (c != 0) yield return ((uint)u, c);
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
            uint first = (unit >> h.Roff) & (uint)((1UL << h.K) - 1);
            byte second = (byte)(((ulong)unit >> (h.Roff + h.K) << h.Roff) + (unit & (uint)((1UL << h.Roff) - 1)));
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

        private static void Word(List<byte> o, uint w)
        {
            Span<byte> b = stackalloc byte[4];
            BinaryPrimitives.WriteUInt32LittleEndian(b, w);
            o.AddRange(b.ToArray());
        }

        private void BinHeader(List<byte> o, string fmt)
        {
            Word(o, 3); // new binary id
            var meta = new List<byte>();
            foreach (var l in MetaLines(fmt)) { meta.AddRange(Encoding.ASCII.GetBytes(l)); meta.Add(0); }
            Word(o, (uint)meta.Count);
            o.AddRange(meta);
        }

        /// <summary><c>CSeqMaskerOstatBin::doFinalize</c> (<c>-sformat binary</c>), little-endian words.</summary>
        public byte[] ToBinary()
        {
            var (units, counts) = RequireEntries();
            var o = new List<byte>();
            BinHeader(o, "binary");
            Word(o, 0); // format identifier
            Word(o, (uint)UnitSize);
            for (int i = 0; i < units.Length; i++) { Word(o, units[i]); Word(o, (uint)counts[i]); }
            Word(o, (uint)TLow); Word(o, (uint)TExtend); Word(o, (uint)TThreshold); Word(o, (uint)THigh);
            return o.ToArray();
        }

        /// <summary><c>CSeqMaskerOstatOptAscii::write_out</c> (<c>-sformat oascii</c> + <c>-smem</c>).</summary>
        public string ToOAscii(int smemMb = 512)
        {
            var p = BuildOptHash(smemMb);
            var sb = new StringBuilder();
            foreach (var l in MetaLines("oascii")) sb.Append(l).Append('\n');
            sb.Append("AAAA\n").Append(UnitSize).Append('\n');
            sb.Append(p.M).Append(' ').Append(p.K).Append(' ').Append(p.Roff).Append(' ').Append(p.Bc).Append('\n');
            sb.Append(TLow).Append('\n').Append(TExtend).Append('\n').Append(TThreshold).Append('\n').Append(THigh).Append('\n');
            foreach (uint h in p.Ht.AsSpan(0, 1 << p.K)) sb.Append(h).Append('\n');
            foreach (ushort v in p.Vt) sb.Append((uint)v).Append('\n');
            return sb.ToString();
        }

        /// <summary>
        /// <c>CSeqMaskerOstatOptBin::write_out</c> (<c>-sformat obinary</c> + <c>-smem</c>). <paramref name="bitArray"/>
        /// = the cache bit array of <c>use_ba</c> (true for <c>-mk_counts</c>, false for <c>-convert</c>).
        /// </summary>
        public byte[] ToOBinary(int smemMb = 512, bool bitArray = true)
        {
            var p = BuildOptHash(smemMb);
            var o = new List<byte>();
            BinHeader(o, "obinary");
            Word(o, bitArray ? 2u : 1u);
            Word(o, (uint)UnitSize); Word(o, p.M); Word(o, (uint)p.K); Word(o, (uint)p.Roff); Word(o, (uint)p.Bc);
            Word(o, (uint)TLow); Word(o, (uint)TExtend); Word(o, (uint)TThreshold); Word(o, (uint)THigh);
            if (bitArray)
            {
                Word(o, 1);
                var (units, counts) = RequireEntries();
                ulong total = 1UL << (2 * UnitSize);
                var cba = new uint[total / 32];
                for (int i = 0; i < units.Length; i++)
                {
                    if (counts[i] < TExtend) continue;
                    uint rc = ReverseComplementCode(units[i], UnitSize);
                    cba[units[i] / 32] |= 1u << (int)(units[i] % 32);
                    cba[rc / 32] |= 1u << (int)(rc % 32);
                }

                foreach (uint w in cba) Word(o, w);
            }

            for (int i = 0; i < (1 << p.K); i++) Word(o, p.Ht[i]);
            foreach (ushort v in p.Vt) { o.Add((byte)v); o.Add((byte)(v >> 8)); }
            return o.ToArray();
        }

        /// <summary>Serialises in <paramref name="format"/> (text formats as UTF-8 bytes).</summary>
        public byte[] ToBytes(WindowMaskerCountsFormat format, int smemMb = 512, bool bitArray = true) => format switch
        {
            WindowMaskerCountsFormat.Ascii => Encoding.ASCII.GetBytes(ToAscii()),
            WindowMaskerCountsFormat.Binary => ToBinary(),
            WindowMaskerCountsFormat.OAscii => Encoding.ASCII.GetBytes(ToOAscii(smemMb)),
            _ => ToOBinary(smemMb, bitArray),
        };

        /// <summary><c>CSeqMaskerOstatOpt::doFinalize</c>: the hash-table layout (key length k, right offset, collision bits).</summary>
        private OptHash BuildOptHash(int smemMb)
        {
            var (units, counts) = RequireEntries();
            int ub = 2 * UnitSize;
            int k = ub - 1;
            ulong emem = 1UL << (k + 2);
            while (k >= ub - 7)
            {
                if (emem <= (ulong)smemMb * 1048576UL) break;
                emem /= 2;
                k--;
            }

            if (k < ub - 7) throw new InvalidOperationException("Can not find parameters to satisfy memory requirements.");
            if (k > 28) throw new NotSupportedException("The optimised formats need a hash key of more than 28 bits (unit size above 14).");
            int sz = 1 << k;
            var ht = new uint[sz];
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
                    if (b0 + bc <= 32 && 2UL * m + (1UL << (k + 2)) <= (ulong)smemMb * 1048576UL)
                        break;
                }

                k--;
            }

            if (k < ub - 7) throw new InvalidOperationException("Can not find parameters to satisfy memory requirements.");
            Array.Clear(ht);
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

        private static (uint First, byte Second) UnitHash(uint unit, int k, int roff)
        {
            uint first = (unit >> roff) & (uint)((1UL << k) - 1);
            byte second = (byte)((((ulong)unit >> (roff + k)) << roff) + (unit & (uint)((1UL << roff) - 1)));
            return (first, second);
        }

        private static int FindBestRoff(uint[] units, int ub, int k, out int maxColl, out uint m, uint[] ht)
        {
            int sz = 1 << k;
            int n = ub - k + 1;
            var mxcoll = new byte[n];
            var ncoll = new uint[n];
            var avcoll = new double[n];
            for (int i = 0; i < n; i++)
            {
                Array.Clear(ht, 0, sz);
                foreach (uint u in units) ht[UnitHash(u, k, i).First]++;
                mxcoll[i] = (byte)ht.AsSpan(0, sz).ToArray().Max();
                uint t = 0, tc = 0;
                for (int l = 0; l < sz; l++)
                    if (ht[l] > 1) { tc++; t += ht[l]; }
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

    private static int LetterCode(char c) => c switch
    {
        'A' or 'a' => 0, 'C' or 'c' => 1, 'G' or 'g' => 2, 'T' or 't' => 3, _ => -1,
    };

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
    /// <exception cref="ArgumentException">Bad unit size or percentiles, or no countable unit.</exception>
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
                int c = LetterCode(ch);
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
        if (ordered.Length == 0) throw new ArgumentException("The input has no countable unit.", nameof(sequences));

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
        var md = new List<string>();
        int pos = 0;
        uint W(int p) => p + 4 <= data.Length ? BinaryPrimitives.ReadUInt32LittleEndian(data.AsSpan(p..)) : throw new InvalidDataException("File too short.");
        if (data.Length < 4) throw new InvalidDataException("File too short.");
        uint w0 = W(0);
        if (w0 == 3)
        {
            uint sz = W(4);
            pos = 8 + (int)sz;
            if (pos > data.Length) throw new InvalidDataException("File too short.");
            foreach (var part in Encoding.ASCII.GetString(data.AsSpan(8..pos)).Split('\0', StringSplitOptions.RemoveEmptyEntries)) md.Add(part);
        }
        else if (w0 >= 3)
        {
            while (pos < data.Length && data[pos] == '#' && pos + 1 < data.Length && data[pos + 1] == '#')
            {
                int nl = data.AsSpan(pos..).IndexOf((byte)'\n');
                int end = nl < 0 ? data.Length : pos + nl;
                md.Add(Encoding.ASCII.GetString(data.AsSpan(pos..end)));
                pos = nl < 0 ? data.Length : end + 1;
            }
        }

        string? note = md.Select(l => (l, p: l.IndexOf(':', 2))).Where(x => x.p > 0 && x.l[2..x.p] == "note").Select(x => x.l[(x.p + 1)..]).FirstOrDefault();
        uint fw = pos + 4 <= data.Length ? W(pos) : 1;
        if (w0 != 3 && w0 >= 3 && fw == 0x41414141) return ParseOAscii(data, pos, note);
        if (fw == 0) return ParseBinary(data, pos, note);
        if (fw is 1 or 2) return ParseOBinary(data, pos, note);
        return ParseAscii(data, pos, note);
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

        var bad = new List<string>();
        if (tThr == 0) bad.Add("t_threshold");
        if (tExt == 0) bad.Add("t_extend");
        if (tHigh == 0) bad.Add("t_high");
        if (tLow == 0) bad.Add("t_low");
        if (bad.Count > 0) throw new InvalidDataException("Missing counts parameter(s): " + string.Join(' ', bad));
        CheckUnitSize(unitSize);
        return Build(unitSize, tLow, tExt, tThr, tHigh, note, comments, WindowMaskerCountsFormat.Ascii, units, counts, null);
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

    private static WindowMaskerCounts ParseOBinary(byte[] data, int pos, string? note)
    {
        int p = pos;
        uint R() { uint v = p + 4 <= data.Length ? BinaryPrimitives.ReadUInt32LittleEndian(data.AsSpan(p..)) : throw new InvalidDataException("File too short."); p += 4; return v; }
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
            cba = new uint[(1UL << (2 * us)) / 32];
            if (p + 4 * cba.Length > data.Length) throw new InvalidDataException("Not enough data to fill the cache bit array.");
            for (int i = 0; i < cba.Length; i++, p += 4) cba[i] = BinaryPrimitives.ReadUInt32LittleEndian(data.AsSpan(p..));
        }

        if (k > 28) throw new NotSupportedException("Hash key above 28 bits.");
        var ht = new uint[1 << k];
        if (p + 4 * ht.Length > data.Length) throw new InvalidDataException("Not enough data to fill the hash table.");
        for (int i = 0; i < ht.Length; i++, p += 4) ht[i] = BinaryPrimitives.ReadUInt32LittleEndian(data.AsSpan(p..));
        var vt = new ushort[m];
        if (p + 2 * vt.Length > data.Length) throw new InvalidDataException("Not enough data to fill the values table.");
        for (int i = 0; i < vt.Length; i++, p += 2) vt[i] = BinaryPrimitives.ReadUInt16LittleEndian(data.AsSpan(p..));
        var res = Build(us, tLow, tExt, tThr, tHigh, note, Array.Empty<string>(), WindowMaskerCountsFormat.OBinary, null, null, new OptHash(k, roff, bc, m, ht, vt));
        return cba is null ? res : res.WithCacheBits(cba);
    }

    private static WindowMaskerCounts ParseOAscii(byte[] data, int pos, string? note)
    {
        var lines = Encoding.ASCII.GetString(data.AsSpan(pos..)).Split('\n');
        if (lines.Length < 8) throw new InvalidDataException("File too short.");
        int us = int.Parse(lines[1].Trim(), CultureInfo.InvariantCulture);
        CheckUnitSize(us);
        var h = lines[2].Split(' ', StringSplitOptions.RemoveEmptyEntries);
        uint m = uint.Parse(h[0], CultureInfo.InvariantCulture);
        int k = int.Parse(h[1], CultureInfo.InvariantCulture), roff = int.Parse(h[2], CultureInfo.InvariantCulture), bc = int.Parse(h[3], CultureInfo.InvariantCulture);
        CheckHash(k, roff, bc, us);
        if (k > 28) throw new NotSupportedException("Hash key above 28 bits.");
        int P(int i) => int.Parse(lines[i].Trim(), CultureInfo.InvariantCulture);
        int tLow = P(3), tExt = P(4), tThr = P(5), tHigh = P(6);
        var ht = new uint[1 << k];
        int need = 7 + ht.Length + (int)m;
        if (lines.Length < need) throw new InvalidDataException("Not enough lines to fill the hash and values tables.");
        for (int i = 0; i < ht.Length; i++) ht[i] = uint.Parse(lines[7 + i].Trim(), CultureInfo.InvariantCulture);
        var vt = new ushort[m];
        for (int i = 0; i < vt.Length; i++) vt[i] = (ushort)int.Parse(lines[7 + ht.Length + i].Trim(), CultureInfo.InvariantCulture);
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
        if (shape is not null && shape.Kept.Length != us)
            throw new ArgumentException($"The pattern keeps {shape.Kept.Length} positions but the counts table has unit size {us} (CSeqMaskerWindowPattern).", nameof(options));
        int span = shape?.Span ?? us;
        int window = windowSize ?? span + WindowMaskerDefaultWindowExtra;
        ArgumentOutOfRangeException.ThrowIfLessThan(window, span);
        int threshold = minCopies ?? counts.TThreshold;
        int extend = extendCopies ?? counts.TExtend;
        ArgumentOutOfRangeException.ThrowIfLessThan(threshold, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(extend, 1);
        ValidateWindowMaskerOptions(options);

        int Lookup(uint code) => counts.Count(code);

        int tLow = Math.Max(options?.TLow ?? 0, counts.TLow);
        int tHigh = options?.THigh ?? counts.THigh;
        var scoring = new MaskScoring(threshold, extend, true, tLow, tHigh,
            options?.UseMinCount ?? (tLow + 1) / 2, options?.UseMaxCount ?? tHigh);

        var seqs = sequences.Select(s => (s.Id, Sequence: SequenceCase.ToUpperAscii(s.Sequence ?? string.Empty))).ToList();
        int[] Scores(string seq) => TableUnitScores(seq, span, shape?.Kept, us, Lookup);
        int ambigCount = counts.SourceFormat is WindowMaskerCountsFormat.Ascii ? counts.MinStoredCount() : Lookup(0);
        var model = new UnitModel(span, shape is not null && shape.Kept.Length != shape.Span, counts.UnitCount > 0 || counts.Hash is not null,
            Scores, () => throw new NotSupportedException(), () => ambigCount,
            counts.CacheBits is { } cba ? seq => TableUnitBits(seq, span, shape?.Kept, us, cba) : null);
        if (options is { MergePass: true } && model.HasUnits)
            scoring = scoring with { Merge = options, AmbiguousUnitScore = scoring.Score(ambigCount) };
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
                int c = LetterCode(seq[j + (kept is null ? i : kept[i])]);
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
                int c = LetterCode(seq[j + (kept is null ? i : kept[i])]);
                if (c < 0) { ok = false; break; }
                code = (code << 2) | (uint)c;
            }

            bits[j] = ok && ((cba[code / 32] >> (int)(code % 32)) & 1u) != 0;
        }

        return bits;
    }
}

