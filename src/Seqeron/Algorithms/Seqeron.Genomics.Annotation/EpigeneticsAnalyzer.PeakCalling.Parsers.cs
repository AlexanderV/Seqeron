using System.Globalization;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Annotation;

// EPIGEN-CHROM-001 — the alignment text formats of `macs3 callpeak -f BED | BEDPE | SAM` (MACS3 3.1.0 IO/Parser.py: BEDParser,
// BEDPEParser, SAMParser). BAM / BAMPE are binary and parsed by the BAM reader of the IO library.
public static partial class EpigeneticsAnalyzer
{
    /// <summary>Reads or fragments parsed from an alignment file, with the tag size MACS3 derives from the file.</summary>
    /// <param name="Reads">Single-end reads (strand set) or paired-end fragments.</param>
    /// <param name="TagSize">
    /// Single-end: the mean read length (BED: end − start, SAM: <c>len(SEQ)</c>) of the first 10 valid records, truncated
    /// (<c>--tsize</c> default); paired-end: the mean fragment length.
    /// </param>
    /// <param name="PairedEnd">The records are fragments (BEDPE).</param>
    public sealed record ParsedReads(IReadOnlyList<ReadInterval> Reads, int TagSize, bool PairedEnd);

    /// <summary>
    /// <c>macs3 callpeak</c> over parsed alignment files: <see cref="PeakCallingOptions.PairedEnd"/> follows the format and
    /// <see cref="PeakCallingOptions.TagSize"/>, when not given, is the tag size of the treatment file.
    /// </summary>
    /// <exception cref="ArgumentException">The control is of a different layout than the treatment.</exception>
    public static PeakCallingResult CallPeaks(ParsedReads treatment, ParsedReads? control = null, PeakCallingOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(treatment);
        if (control is not null && control.PairedEnd != treatment.PairedEnd)
            throw new ArgumentException("Treatment and control must both be single-end or both paired-end.", nameof(control));
        options = (options ?? new PeakCallingOptions()) with
        {
            PairedEnd = treatment.PairedEnd,
            TagSize = options?.TagSize ?? (treatment.PairedEnd ? null : treatment.TagSize),
        };
        return CallPeaks(treatment.Reads, control?.Reads, options);
    }

    /// <summary>Parses BED (<c>-f BED</c>): <c>chrom start end [name score strand]</c>, tab separated; the 5' end is start for <c>+</c> (or no strand) and end for <c>-</c>.</summary>
    /// <param name="lines">File lines. Leading <c>track</c>, <c>browser</c> and <c>#</c> lines are skipped; empty lines are ignored.</param>
    /// <exception cref="FormatException">Fewer than 3 columns, a non-integer coordinate, a strand other than <c>+</c>/<c>-</c>, end ≤ start, or no record.</exception>
    public static ParsedReads ParseBedReads(IEnumerable<string> lines)
    {
        ArgumentNullException.ThrowIfNull(lines);
        var reads = new List<ReadInterval>();
        var lengths = new List<int>();
        foreach (var line in DataLines(lines, leadingComment: l => l.StartsWith("track", StringComparison.Ordinal) || l.StartsWith("browser", StringComparison.Ordinal) || l.StartsWith('#')))
        {
            var f = line.TrimEnd().Split('\t');
            if (f.Length < 3)
                throw new FormatException($"BED line has fewer than 3 columns: '{line}'.");
            int start = ParseInt(f[1], line), end = ParseInt(f[2], line);
            bool reverse = false;
            if (f.Length > 5)
            {
                if (f[5] == "-")
                    reverse = true;
                else if (f[5] != "+")
                    throw new FormatException($"BED strand must be '+' or '-', found '{f[5]}' in '{line}'.");
            }
            if (start < 0 || string.IsNullOrEmpty(f[0]))
                continue; // MACS3: fw_parse_line position < 0 or empty chromosome = no alignment
            if (end <= start)
                throw new FormatException($"BED interval with end <= start: '{line}'.");
            reads.Add(new ReadInterval(f[0], start, end, reverse));
            if (lengths.Count < 10)
                lengths.Add(end - start);
        }
        return Parsed(reads, lengths, pairedEnd: false);
    }

    /// <summary>Parses BEDPE-style fragments (<c>-f BEDPE</c>): <c>chrom left right</c>, tab separated (MACS3 reads exactly the first three columns).</summary>
    /// <param name="lines">File lines; leading <c>track</c>, <c>browser</c>, <c>#</c> lines are skipped.</param>
    /// <exception cref="FormatException">Fewer than 3 columns, a non-integer coordinate, right ≤ left, or no record.</exception>
    public static ParsedReads ParseBedpeFragments(IEnumerable<string> lines)
    {
        ArgumentNullException.ThrowIfNull(lines);
        var reads = new List<ReadInterval>();
        long sum = 0;
        foreach (var line in DataLines(lines, leadingComment: l => l.StartsWith("track", StringComparison.Ordinal) || l.StartsWith("browser", StringComparison.Ordinal) || l.StartsWith('#')))
        {
            var f = line.TrimEnd().Split('\t');
            if (f.Length < 3)
                throw new FormatException($"Less than 3 columns found at this line: '{line}'.");
            int left = ParseInt(f[1], line), right = ParseInt(f[2], line);
            if (left < 0 || string.IsNullOrEmpty(f[0]))
                continue;
            if (right <= left)
                throw new FormatException($"Right position must be larger than left position: '{line}'.");
            reads.Add(new ReadInterval(f[0], left, right));
            sum += right - left;
        }
        if (reads.Count == 0)
            throw new FormatException("No fragments found.");
        return new ParsedReads(reads, (int)((float)sum / reads.Count), true);
    }

    /// <summary>
    /// Parses SAM text (<c>-f SAM</c>). Skipped: flags 4 (unmapped), 256, 512, 2048, and paired reads that are not properly paired,
    /// have an unmapped mate or are the second of the pair (<c>flag &amp; 1</c> and <c>flag &amp; 136</c> or no <c>flag &amp; 2</c>); the
    /// others are single reads. A <c>+</c> read starts at <c>POS − 1</c>; a <c>-</c> read (flag 16) has its 5' end at
    /// <c>POS − 1</c> plus the reference length of its CIGAR (<c>M D N X =</c>, <see cref="Cigar.ReferenceLength"/>). A trailing <c>.fa…</c> in the reference name is cut.
    /// </summary>
    /// <param name="lines">File lines; leading <c>@</c> header lines are skipped.</param>
    /// <exception cref="FormatException">A record with fewer than 10 fields, a non-integer FLAG/POS, a reverse read with an invalid CIGAR or whose 5' end is not positive, or no record.</exception>
    /// <remarks>
    /// Fields are split here, not by <c>SequenceIO.ParseSam</c>: MACS3's SAM parser reads only FLAG, RNAME, POS, CIGAR and the SEQ length, and
    /// accepts records (e.g. a SEQ shorter than the CIGAR query length) that the strict SAMv1 reader rejects; only the CIGAR is shared
    /// (<see cref="Cigar"/>). The BED/BEDPE/bedGraph readers likewise follow MACS3 (any extra columns, no BED validation) and are not
    /// routed through <c>BedParser</c>.
    /// </remarks>
    public static ParsedReads ParseSamReads(IEnumerable<string> lines)
    {
        ArgumentNullException.ThrowIfNull(lines);
        var reads = new List<ReadInterval>();
        var lengths = new List<int>();
        foreach (var line in DataLines(lines, leadingComment: l => l.StartsWith('@')))
        {
            var f = line.TrimEnd().Split('\t');
            if (f.Length < 10)
                throw new FormatException($"SAM record has fewer than 10 fields: '{line}'.");
            int flag = ParseInt(f[1], line);
            if ((flag & 2820) != 0 || ((flag & 1) != 0 && ((flag & 136) != 0 || (flag & 2) == 0)))
                continue;

            string reference = f[2];
            int cut = reference.LastIndexOf(".fa", StringComparison.Ordinal);
            if (cut >= 0)
                reference = reference[..cut];
            int position = ParseInt(f[3], line) - 1;
            int length = f[9].Length;
            if (position < 0 || reference.Length == 0 || length == 0)
                continue;

            if ((flag & 16) != 0)
            {
                if (!Cigar.TryParse(f[5], out var cigarOperations, out _))
                    throw new FormatException($"SAM record with an invalid CIGAR: '{line}'.");
                long fiveEnd = position + Cigar.ReferenceLength(cigarOperations);
                if (fiveEnd <= 0 || fiveEnd > int.MaxValue)
                    throw new FormatException($"SAM reverse-strand read without a positive 5' end: '{line}'.");
                reads.Add(new ReadInterval(reference, (int)Math.Max(0, fiveEnd - length), (int)fiveEnd, true));
            }
            else
            {
                reads.Add(new ReadInterval(reference, position, position + length));
            }
            if (lengths.Count < 10)
                lengths.Add(length);
        }
        return Parsed(reads, lengths, pairedEnd: false);
    }

    /// <summary><see cref="ParseBedReads(IEnumerable{string})"/> over the text of a file.</summary>
    public static ParsedReads ParseBedReads(string text) => ParseBedReads(SplitLines(text));

    /// <summary><see cref="ParseBedpeFragments(IEnumerable{string})"/> over the text of a file.</summary>
    public static ParsedReads ParseBedpeFragments(string text) => ParseBedpeFragments(SplitLines(text));

    /// <summary><see cref="ParseSamReads(IEnumerable{string})"/> over the text of a file.</summary>
    public static ParsedReads ParseSamReads(string text) => ParseSamReads(SplitLines(text));

    private static IEnumerable<string> SplitLines(string text)
    {
        ArgumentNullException.ThrowIfNull(text);
        return text.Split('\n');
    }

    // Lines after the leading comment block, without empty lines.
    private static IEnumerable<string> DataLines(IEnumerable<string> lines, Func<string, bool> leadingComment)
    {
        bool header = true;
        foreach (var raw in lines)
        {
            var line = raw.TrimEnd('\r');
            if (header && (line.Length == 0 || leadingComment(line)))
                continue;
            header = false;
            if (line.Trim().Length == 0)
                continue;
            yield return line;
        }
    }

    private static int ParseInt(string field, string line) =>
        int.TryParse(field, NumberStyles.Integer, CultureInfo.InvariantCulture, out int value)
            ? value
            : throw new FormatException($"Not an integer: '{field}' in '{line}'.");

    private static ParsedReads Parsed(List<ReadInterval> reads, List<int> firstLengths, bool pairedEnd)
    {
        if (reads.Count == 0 || firstLengths.Count == 0)
            throw new FormatException("No alignments found.");
        return new ParsedReads(reads, (int)(firstLengths.Sum(x => (long)x) / (double)firstLengths.Count), pairedEnd);
    }
}
