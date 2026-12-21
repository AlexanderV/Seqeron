using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-SCAFFOLD-001 R19f (F1745-F1746): ABySS 2.3.7 abyss-fixmate (ParseAligns/abyss-fixmate.cc, Common/SAM.h SAMRecord::fixMate / CigarCoord, Common/Histogram.h),
// verified against the real binary (apt abyss 2.3.7) on generated SAM files (tools/review/oracles/B10/abyss_fixmate_real_oracle.py).
// Source read as text only (bcgsc/abyss tag 2.3.7, raw files, neutral User-Agent).

/// <summary>Options of <c>abyss-fixmate</c>.</summary>
/// <param name="MinAlign"><c>-l</c>: alignments whose query or target span is below this are unmapped (default 1).</param>
/// <param name="KeepQname"><c>--qname</c>: keep the read names (default: they become <c>*</c>).</param>
/// <param name="PrintAll"><c>--all</c>: print every pair (and the mateless alignments at the end) instead of only the pairs on different contigs.</param>
/// <param name="CollectSame"><c>-s</c>: also return the properly paired (same contig, opposite strands) records.</param>
/// <param name="CollectCoverage"><c>-c</c>: also return the physical coverage in wiggle format.</param>
public sealed record AbyssFixMateOptions(int MinAlign = 1, bool KeepQname = false, bool PrintAll = false, bool CollectSame = false, bool CollectCoverage = false);

/// <summary>The counters <c>abyss-fixmate</c> prints to standard error.</summary>
public sealed record AbyssFixMateStats(int Mateless, int Unaligned, int Singleton, int FR, int RF, int FF, int Different, int Total);

/// <summary>Result of <see cref="SequenceAssembler.AbyssFixMate"/>.</summary>
/// <param name="Output">Standard output: the header lines, then the pairs on different contigs (every pair with <c>--all</c>, followed by the mateless alignments).</param>
/// <param name="Same">The <c>-s</c> file: the header lines and the properly paired records (empty unless requested).</param>
/// <param name="Histogram">The fragment-size histogram (<c>-h</c>): size, count, ascending; the input of <see cref="SequenceAssembler.EstimateAbyssDistances"/>.</param>
/// <param name="Coverage">The <c>-c</c> wiggle file lines (empty unless requested).</param>
/// <param name="Stats">The counters.</param>
/// <param name="Error">The reason the binary exits with status 1 after writing its files (all reads mateless, majority FF), or null.</param>
public sealed record AbyssFixMateResult(
    IReadOnlyList<string> Output, IReadOnlyList<string> Same, IReadOnlyList<KeyValuePair<int, int>> Histogram, IReadOnlyList<string> Coverage,
    AbyssFixMateStats Stats, string? Error);

public static partial class SequenceAssembler
{
    private sealed class FixMateRecord
    {
        public string Qname = "*", Rname = "*", Cigar = "*", Mrnm = "*";
        public int Pos = -1, Mpos = -1, Isize;
        public int Flag = 4, Mapq;

        public bool Unmapped => (Flag & 4) != 0;
        public bool MateUnmapped => (Flag & 8) != 0;
        public bool Reverse => (Flag & 16) != 0;
        public bool Read1 => (Flag & 64) != 0;
        public bool Read2 => (Flag & 128) != 0;

        public FixMateRecord Clone() => (FixMateRecord)MemberwiseClone();

        public int TargetAtQueryStart()
        {
            var (qlen, qstart, qspan, tspan) = FixMateCigar(Cigar);
            return Reverse ? Pos + tspan + (qlen - qspan - qstart) : Pos - qstart;
        }

        public void FixMate(FixMateRecord o)
        {
            Flag &= ~(2 | 8 | 32);
            Flag |= 1;
            if (Rname == o.Rname && Reverse != o.Reverse) Flag |= 2;
            if (o.Unmapped) Flag |= 8;
            if (o.Reverse) Flag |= 32;
            Mrnm = o.Rname;
            Mpos = o.Pos;
            Isize = MateUnmapped ? 0 : o.TargetAtQueryStart() - TargetAtQueryStart();
            if (!o.Unmapped && Unmapped)
            {
                Rname = o.Rname;
                Pos = o.Pos;
            }
            else if (o.Unmapped && !Unmapped)
            {
                Mrnm = "=";
                Mpos = Pos;
            }
        }

        public override string ToString() => string.Create(CultureInfo.InvariantCulture,
            $"{Qname}\t{Flag}\t{Rname}\t{1 + Pos}\t{Mapq}\t{Cigar}\t{(Mrnm == Rname ? "=" : Mrnm)}\t{1 + Mpos}\t{Isize}\t*\t*");
    }

    /// <summary>SAMAlignment::CigarCoord: query length, start and span, target span.</summary>
    private static (int QLen, int QStart, int QSpan, int TSpan) FixMateCigar(string cigar)
    {
        int qlen = 0, qstart = 0, qspan = 0, tspan = 0;
        if (cigar == "*") return (0, 0, 0, 0);
        bool first = true;
        int i = 0;
        while (i < cigar.Length)
        {
            int j = i;
            while (j < cigar.Length && char.IsAsciiDigit(cigar[j])) j++;
            if (j == i || j >= cigar.Length) throw new FormatException($"invalid CIGAR: `{cigar}'");
            int len = int.Parse(cigar.AsSpan(i, j - i), CultureInfo.InvariantCulture);
            switch (cigar[j])
            {
                case 'H' or 'S':
                    if (first) qstart = len;
                    qlen += len;
                    break;
                case 'M' or 'X' or '=':
                    qlen += len; qspan += len; tspan += len;
                    break;
                case 'I':
                    qlen += len; qspan += len;
                    break;
                case 'D' or 'N' or 'P':
                    tspan += len;
                    break;
                default:
                    throw new FormatException($"invalid CIGAR: `{cigar}'");
            }

            first = false;
            i = j + 1;
        }

        return (qlen, qstart, qspan, tspan);
    }

    /// <summary>
    /// ABySS <c>abyss-fixmate</c>: pairs the alignments of a SAM stream by read name (the second alignment of a name completes the pair; names ending in <c>/1</c>, <c>/2</c> or <c>/3</c> are
    /// stripped and set the read-1 / read-2 flags), sets the mate fields (<c>SAMRecord::fixMate</c>: proper-pair, mate-unmapped and mate-reverse flags, mate contig and position, the
    /// fragment size <c>isize</c> extrapolated from the query starts through the CIGAR clipping), puts the minimum mapping quality on both reads of a pair on different contigs, counts
    /// unaligned / singleton / FR / RF / FF / different-contig pairs and fills the fragment-size histogram with the <c>isize</c> of the forward read of every same-contig opposite-strand pair.
    /// </summary>
    /// <param name="samLines">SAM lines (header lines starting with <c>@</c> are copied; only the first nine columns are read, sequence and quality are written as <c>*</c>).</param>
    /// <param name="options">Options.</param>
    /// <exception cref="FormatException">A record cannot be parsed or has an invalid CIGAR (the binary aborts).</exception>
    /// <exception cref="InvalidOperationException">Two alignments of the same read name are both read 1 or both read 2 (the binary exits with an error).</exception>
    public static AbyssFixMateResult AbyssFixMate(IEnumerable<string> samLines, AbyssFixMateOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(samLines);
        var o = options ?? new AbyssFixMateOptions();
        var output = new List<string>();
        var same = new List<string>();
        var hist = new SortedDictionary<int, int>();
        var pending = new Dictionary<string, FixMateRecord>(StringComparer.Ordinal);
        var pendingOrder = new List<string>();
        var contigNames = new List<string>();
        var contigCov = new List<int[]>();
        int bothUnaligned = 0, oneUnaligned = 0, numFF = 0, numDifferent = 0;

        foreach (string raw in samLines)
        {
            string line = raw.TrimStart();
            if (line.Length == 0) continue;
            if (line[0] == '@')
            {
                if (o.CollectCoverage) FixMateParseTag(line, contigNames, contigCov);
                output.Add(line);
                if (o.CollectSame) same.Add(line);
                continue;
            }

            var sam = FixMateParse(line, o.MinAlign);
            if (!pending.TryGetValue(sam.Qname, out var a0))
            {
                pending[sam.Qname] = sam;
                pendingOrder.Add(sam.Qname);
                continue;
            }

            pending.Remove(sam.Qname);
            pendingOrder.Remove(sam.Qname);
            if ((a0.Read1 && sam.Read1) || (a0.Read2 && sam.Read2))
                throw new InvalidOperationException($"duplicate read ID `{a0.Qname}{(a0.Read1 ? "/1" : "")}{(a0.Read2 ? "/2" : "")}'");
            var a1 = sam;
            if (!o.KeepQname) a0.Qname = a1.Qname = "*";
            a0.FixMate(a1);
            a1.FixMate(a0);
            if (a0.Unmapped && a1.Unmapped)
            {
                bothUnaligned++;
            }
            else if (a0.Unmapped || a1.Unmapped)
            {
                oneUnaligned++;
            }
            else if (a0.Rname != a1.Rname)
            {
                numDifferent++;
                a0.Mapq = a1.Mapq = Math.Min(a0.Mapq, a1.Mapq);
                if (!o.PrintAll)
                {
                    output.Add(a0.ToString());
                    output.Add(a1.ToString());
                }
            }
            else if (a0.Reverse == a1.Reverse)
            {
                numFF++;
            }
            else
            {
                if (o.CollectCoverage)
                {
                    var a = a0.Isize >= 0 ? a0 : a1;
                    int inx = contigNames.IndexOf(a.Rname);
                    var cov = contigCov[inx];
                    cov[a.Pos]++;
                    int end = a.Pos + a.Isize;
                    if (end >= cov.Length) end = cov.Length - 1;
                    cov[end]--;
                }

                int size = a0.Reverse ? a1.Isize : a0.Isize;
                hist[size] = hist.GetValueOrDefault(size) + 1;
                if (o.CollectSame)
                {
                    same.Add(a0.ToString());
                    same.Add(a1.ToString());
                }
            }

            if (o.PrintAll)
            {
                output.Add(a0.ToString());
                output.Add(a1.ToString());
            }
        }

        if (o.PrintAll)
            foreach (string name in pendingOrder)
            {
                var a0 = pending[name];
                a0.Flag &= ~1;
                var printed = a0.Clone();
                printed.Mrnm = "*";
                printed.Mpos = -1;
                printed.Isize = 0;
                output.Add(printed.ToString());
            }

        int numRF = hist.Where(kv => kv.Key <= 0).Sum(kv => kv.Value);
        int numFR = hist.Where(kv => kv.Key >= 1).Sum(kv => kv.Value);
        int mateless = pending.Count;
        int sum = mateless + bothUnaligned + oneUnaligned + numFR + numRF + numFF + numDifferent;
        string? error = null;
        if (mateless == sum)
            error = "All reads are mateless. This can happen when first and second read IDs do not match.";
        else if (numFF > numFR && numFF > numRF)
            error = "The mate pairs of this library are oriented forward-forward (FF), which is not supported by ABySS.";

        var coverage = new List<string>();
        if (o.CollectCoverage)
            for (int i = 0; i < contigCov.Count; i++)
            {
                coverage.Add("variableStep\tchrom=" + contigNames[i]);
                int prev = contigCov[i][0];
                if (prev != 0) coverage.Add("0\t" + prev.ToString(CultureInfo.InvariantCulture));
                for (int j = 1; j < contigCov[i].Length; j++)
                {
                    prev += contigCov[i][j];
                    if (prev != 0) coverage.Add(j.ToString(CultureInfo.InvariantCulture) + "\t" + prev.ToString(CultureInfo.InvariantCulture));
                }
            }

        return new AbyssFixMateResult(output, same, hist.ToList(), coverage,
            new AbyssFixMateStats(mateless, bothUnaligned, oneUnaligned, numFR, numRF, numFF, numDifferent, sum), error);
    }

    /// <summary>The fragment-size histogram in the text format of <c>abyss-fixmate -h</c> and <c>DistanceEst</c> (<c>size TAB count</c> per line).</summary>
    public static string FormatAbyssFixMateHistogram(IEnumerable<KeyValuePair<int, int>> histogram)
    {
        ArgumentNullException.ThrowIfNull(histogram);
        var sb = new StringBuilder();
        foreach (var (size, count) in histogram)
            sb.Append(size.ToString(CultureInfo.InvariantCulture)).Append('\t').Append(count.ToString(CultureInfo.InvariantCulture)).Append('\n');
        return sb.ToString();
    }

    private static void FixMateParseTag(string line, List<string> names, List<int[]> cov)
    {
        var f = line.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
        if (f.Length == 0 || f[0] != "@SQ") return;
        string? id = null;
        int length = 0;
        foreach (string t in f.Skip(1))
        {
            if (t.StartsWith("SN:", StringComparison.Ordinal)) id = t[3..];
            else if (t.StartsWith("LN:", StringComparison.Ordinal)) length = int.Parse(t.AsSpan(3), CultureInfo.InvariantCulture);
        }

        if (length <= 0 || string.IsNullOrEmpty(id)) throw new FormatException($"invalid @SQ line `{line}'");
        names.Add(id);
        cov.Add(new int[length]);
    }

    private static FixMateRecord FixMateParse(string line, int minAlign)
    {
        var f = line.Split((char[]?)null, 10, StringSplitOptions.RemoveEmptyEntries);
        if (f.Length < 9) throw new FormatException($"invalid SAM record `{line}'");
        var r = new FixMateRecord
        {
            Qname = f[0],
            Flag = int.Parse(f[1], CultureInfo.InvariantCulture),
            Rname = f[2],
            Pos = int.Parse(f[3], CultureInfo.InvariantCulture) - 1,
            Mapq = int.Parse(f[4], CultureInfo.InvariantCulture),
            Cigar = f[5],
            Mrnm = f[6],
            Mpos = int.Parse(f[7], CultureInfo.InvariantCulture) - 1,
            Isize = int.Parse(f[8], CultureInfo.InvariantCulture),
        };
        if (r.Mrnm == "=") r.Mrnm = r.Rname;
        int l = r.Qname.Length;
        if (l >= 2 && r.Qname[l - 2] == '/')
        {
            switch (r.Qname[l - 1])
            {
                case '1': r.Flag |= 1 | 64; break;
                case '2' or '3': r.Flag |= 1 | 128; break;
                default: return r;
            }

            r.Qname = r.Qname[..(l - 2)];
        }

        var (_, _, qspan, tspan) = FixMateCigar(r.Cigar);
        if (qspan < minAlign || tspan < minAlign) r.Flag |= 4;
        return r;
    }
}
