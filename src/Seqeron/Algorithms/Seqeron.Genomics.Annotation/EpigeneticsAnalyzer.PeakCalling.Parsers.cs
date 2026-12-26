using System.Globalization;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Annotation;

// EPIGEN-CHROM-001 — the alignment text formats of `macs3 callpeak -f BED | BEDPE | SAM | ELAND | ELANDMULTI | ELANDEXPORT | BOWTIE` (MACS3 3.1.0 IO/Parser.py)
// and the paired-end rule of `-f BAMPE` (_bam_load_petrack) on SAM text; binary BAM / BAMPE are parsed by the BAM reader of the IO library.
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

    /// <summary>
    /// Parses ELAND result text (<c>-f ELAND</c>, MACS3 <c>ELANDResultParser</c>): tab-separated
    /// <c>name sequence code nU0 nU1 nU2 chromosome position strand …</c>. Only the unique-match codes <c>U0</c>, <c>U1</c>, <c>U2</c> are
    /// kept (lines with at most 7 fields are skipped); the chromosome is field 7 with a trailing <c>.fa…</c> cut; strand <c>F</c> gives the 5' end
    /// <c>position − 1</c>, strand <c>R</c> gives <c>position + length(sequence) − 1</c>.
    /// </summary>
    /// <param name="lines">File lines; leading <c>#</c> lines are skipped.</param>
    /// <remarks>
    /// The tag size is MACS3's <c>tsize()</c>: the mean sequence length of the first 10 lines (among the first 10000) whose sequence field is not
    /// all digits, whether or not the line is a unique alignment. Lines MACS3 would abort on (a unique hit without strand/position fields) throw here.
    /// </remarks>
    /// <exception cref="FormatException">A unique-match line without position or strand fields, a strand other than <c>F</c>/<c>R</c>, or no alignment.</exception>
    public static ParsedReads ParseElandReads(IEnumerable<string> lines) => ParseTagLines(lines, ElandTagLength, ElandRead);

    /// <summary>
    /// Parses ELAND multi-hit text (<c>-f ELANDMULTI</c>, MACS3 <c>ELANDMultiParser</c>): <c>name sequence x:y:z hits</c> where <c>x:y:z</c> are the
    /// numbers of 0-, 1- and 2-mismatch matches and <c>hits</c> is <c>chromosome.fa:positionSTRANDmismatches[,…]</c>. A line is kept only when the
    /// three counts add to at most 1 (a unique match), with its single hit <c>chromosome:positionFm</c> / <c>positionRm</c> (5' end
    /// <c>position − 1</c> / <c>position + length − 1</c>, <c>.fa…</c> cut from the chromosome); lines with fewer than 4 fields (no match, too many matches) are skipped.
    /// </summary>
    /// <param name="lines">File lines; leading <c>#</c> lines are skipped.</param>
    /// <remarks>
    /// The format is as in the original MACS (Python 2) and MACS2 sources. MACS3 3.1.0 (<c>Parser.py</c> <c>ELANDMultiParser.fw_parse_line</c>) cannot parse any
    /// line of it: <c>cython.cast(cython.int, bytes)</c> raises <c>TypeError</c> on the hit counts (and the strand test <c>pos[-2] == b"F"</c> compares an
    /// <c>int</c> with <c>bytes</c>); this method implements the documented format, with the hit counts parsed as integers and the strand taken as the character
    /// before the mismatch digit. Tag size as for <see cref="ParseElandReads(IEnumerable{string})"/>.
    /// </remarks>
    /// <exception cref="FormatException">A line with 4 or more fields whose counts are not integers, whose unique hit is not <c>chromosome:position</c>, whose strand is not <c>F</c>/<c>R</c>, or no alignment.</exception>
    public static ParsedReads ParseElandMultiReads(IEnumerable<string> lines) => ParseTagLines(lines, ElandTagLength, ElandMultiRead);

    /// <summary>
    /// Parses ELAND export text (<c>-f ELANDEXPORT</c>, MACS3 <c>ELANDExportParser</c>): a line is an alignment when it has more than 12 fields and
    /// field 12 (position) is not empty; chromosome = field 10 (no suffix cut), position = field 12, strand = field 13 (<c>F</c> 5' end <c>position − 1</c>;
    /// <c>R</c> 5' end <c>position + length − 1</c>), length = field 8 (read sequence).
    /// </summary>
    /// <param name="lines">File lines; leading <c>#</c> lines are skipped.</param>
    /// <remarks>Tag size: the mean sequence length of the first 10 alignment lines among the first 10000.</remarks>
    /// <exception cref="FormatException">An alignment line without a strand field, a strand other than <c>F</c>/<c>R</c>, or no alignment.</exception>
    public static ParsedReads ParseElandExportReads(IEnumerable<string> lines) => ParseTagLines(lines, ElandExportTagLength, ElandExportRead);

    /// <summary>
    /// Parses Bowtie 1 default output (<c>-f BOWTIE</c>, MACS3 <c>BowtieParser</c>): <c>name strand reference offset sequence quality …</c>; a <c>+</c> read has
    /// its 5' end at the 0-based <c>offset</c>, a <c>-</c> read at <c>offset + length(sequence)</c>; a trailing <c>.fa…</c> in the reference name is cut.
    /// </summary>
    /// <param name="lines">File lines (no comment lines: MACS3 does not skip any).</param>
    /// <remarks>
    /// Tag size: mean sequence length of the first 10 lines. MACS3 3.1.0 deviates in two places on which this method follows the format, not the defect: a
    /// reference name containing <c>.fa</c> makes <c>fw_parse_line</c> return <c>None</c> (the strand test sits inside the <c>except ValueError</c> block) and abort
    /// with <c>TypeError</c>, and a file with fewer than 10 lines aborts in <c>tlen_parse_line</c> (it returns a tuple at the end of file).
    /// </remarks>
    /// <exception cref="FormatException">A line with fewer than 5 fields, a non-integer offset, a strand other than <c>+</c>/<c>-</c>, or no alignment.</exception>
    public static ParsedReads ParseBowtieReads(IEnumerable<string> lines) => ParseTagLines(lines, BowtieTagLength, BowtieRead, leadingComment: static _ => false);

    /// <summary>
    /// Paired-end fragments from SAM text with the rule of <c>macs3 callpeak -f BAMPE</c> (<c>_bam_load_petrack</c>): the flag filter of
    /// <see cref="ParseSamReads(IEnumerable{string})"/> (so only the first mate of a proper pair survives), and each kept record yields the fragment
    /// <c>[min(POS, PNEXT) − 1, + |TLEN|)</c> on its reference. The tag size is the mean fragment length (float32, truncated). Unlike SAM, the reference name is not
    /// cut at <c>.fa</c> and records with reference <c>*</c> are dropped (BAM <c>refID = −1</c>).
    /// </summary>
    /// <param name="lines">File lines; leading <c>@</c> header lines are skipped.</param>
    /// <exception cref="FormatException">A record with fewer than 9 fields or a non-integer FLAG/POS/PNEXT/TLEN; a kept record without a fragment (PNEXT 0, TLEN 0, or a start before position 1; MACS3 stores garbage intervals such as <c>(−1, −1)</c> for them); or no fragment.</exception>
    public static ParsedReads ParseSamFragments(IEnumerable<string> lines)
    {
        ArgumentNullException.ThrowIfNull(lines);
        var fragments = new List<ReadInterval>();
        long sum = 0;
        foreach (var line in DataLines(lines, leadingComment: l => l.StartsWith('@')))
        {
            var f = line.TrimEnd().Split('\t');
            if (f.Length < 9)
                throw new FormatException($"SAM record has fewer than 9 fields: '{line}'.");
            int flag = ParseInt(f[1], line);
            if ((flag & 2820) != 0 || ((flag & 1) != 0 && ((flag & 136) != 0 || (flag & 2) == 0)))
                continue;
            if (f[2] == "*")
                continue;

            long start = Math.Min((long)ParseInt(f[3], line) - 1, (long)ParseInt(f[7], line) - 1);
            long length = Math.Abs((long)ParseInt(f[8], line));
            if (start < 0 || length == 0 || start + length > int.MaxValue)
                throw new FormatException($"SAM record is not a paired-end fragment (start {start}, template length {length}): '{line}'.");
            fragments.Add(new ReadInterval(f[2], (int)start, (int)(start + length)));
            sum += length;
        }
        if (fragments.Count == 0)
            throw new FormatException("No fragments found.");
        return new ParsedReads(fragments, (int)(float)((double)sum / fragments.Count), true);
    }

    /// <summary><see cref="ParseElandReads(IEnumerable{string})"/> over the text of a file.</summary>
    public static ParsedReads ParseElandReads(string text) => ParseElandReads(SplitLines(text));

    /// <summary><see cref="ParseElandMultiReads(IEnumerable{string})"/> over the text of a file.</summary>
    public static ParsedReads ParseElandMultiReads(string text) => ParseElandMultiReads(SplitLines(text));

    /// <summary><see cref="ParseElandExportReads(IEnumerable{string})"/> over the text of a file.</summary>
    public static ParsedReads ParseElandExportReads(string text) => ParseElandExportReads(SplitLines(text));

    /// <summary><see cref="ParseBowtieReads(IEnumerable{string})"/> over the text of a file.</summary>
    public static ParsedReads ParseBowtieReads(string text) => ParseBowtieReads(SplitLines(text));

    /// <summary><see cref="ParseSamFragments(IEnumerable{string})"/> over the text of a file.</summary>
    public static ParsedReads ParseSamFragments(string text) => ParseSamFragments(SplitLines(text));

    // ---- shared driver of the single-end text parsers whose tag size is MACS3's tsize() (first 10 positive tag lengths within 10000 lines) ----

    private delegate bool TagReader(string line, out ReadInterval read);

    private static ParsedReads ParseTagLines(IEnumerable<string> lines, Func<string, int> tagLength, TagReader read, Func<string, bool>? leadingComment = null)
    {
        ArgumentNullException.ThrowIfNull(lines);
        var reads = new List<ReadInterval>();
        long lengthSum = 0;
        int lengthCount = 0, scanned = 0;
        foreach (var line in DataLines(lines, leadingComment ?? (static l => l.StartsWith('#'))))
        {
            if (scanned++ < 10000 && lengthCount < 10)
            {
                int length = tagLength(line);
                if (length > 0)
                {
                    lengthSum += length;
                    lengthCount++;
                }
            }
            if (read(line, out var interval))
                reads.Add(interval);
        }
        if (reads.Count == 0 || lengthCount == 0)
            throw new FormatException("No alignments found.");
        return new ParsedReads(reads, (int)(lengthSum / (double)lengthCount), PairedEnd: false);
    }

    // 5' end of a single read -> interval whose Start (forward) or End (reverse) is that end; the tag length only sizes the interval.
    private static bool FivePrimeRead(string chromosome, long fivePrime, int length, bool reverse, string line, out ReadInterval read)
    {
        read = default;
        if (fivePrime < 0 || chromosome.Length == 0)
            return false; // MACS3: position < 0 or empty chromosome = no alignment
        if (length == 0)
            throw new FormatException($"Alignment with an empty read sequence: '{line}'.");
        if (reverse)
        {
            if (fivePrime == 0 || fivePrime > int.MaxValue)
                throw new FormatException($"Reverse-strand read without a positive 5' end: '{line}'.");
            read = new ReadInterval(chromosome, (int)Math.Max(0, fivePrime - length), (int)fivePrime, true);
        }
        else
        {
            if (fivePrime + length > int.MaxValue)
                throw new FormatException($"Read beyond the 32-bit coordinate range: '{line}'.");
            read = new ReadInterval(chromosome, (int)fivePrime, (int)fivePrime + length);
        }
        return true;
    }

    private static string CutFa(string name)
    {
        int cut = name.LastIndexOf(".fa", StringComparison.Ordinal);
        return cut >= 0 ? name[..cut] : name;
    }

    // C atoi: optional leading white space and sign, then the digits; anything else gives 0.
    private static long CAtoi(string field)
    {
        int i = 0;
        while (i < field.Length && char.IsWhiteSpace(field[i]))
            i++;
        bool negative = false;
        if (i < field.Length && (field[i] == '+' || field[i] == '-'))
            negative = field[i++] == '-';
        long value = 0;
        for (; i < field.Length && field[i] is >= '0' and <= '9'; i++)
            value = Math.Min(value * 10 + (field[i] - '0'), int.MaxValue);
        return negative ? -value : value;
    }

    private static bool AllDigits(string field) => field.Length > 0 && field.All(c => c is >= '0' and <= '9');

    // ELAND and ELANDMULTI: the sequence field (1) counts unless it is all digits (a count column instead of a sequence).
    private static int ElandTagLength(string line)
    {
        var f = line.TrimEnd().Split('\t');
        return f.Length < 2 || AllDigits(f[1]) ? 0 : f[1].Length;
    }

    private static bool ElandRead(string line, out ReadInterval read)
    {
        read = default;
        var f = line.TrimEnd().Split('\t');
        if (f.Length <= 6)
            return false;
        if (f[2] is not ("U0" or "U1" or "U2"))
            return false; // allow up to 2 mismatches, unique only
        if (f.Length <= 8)
            throw new FormatException($"ELAND unique alignment without position/strand fields: '{line}'.");
        return StrandedRead(CutFa(f[6]), CAtoi(f[7]), f[8], f[1].Length, line, out read);
    }

    private static bool StrandedRead(string chromosome, long position, string strand, int length, string line, out ReadInterval read)
    {
        if (strand == "F")
            return FivePrimeRead(chromosome, position - 1, length, reverse: false, line, out read);
        if (strand == "R")
            return FivePrimeRead(chromosome, position + length - 1, length, reverse: true, line, out read);
        throw new FormatException($"Strand must be F or R, found '{strand}' in '{line}'.");
    }

    private static bool ElandMultiRead(string line, out ReadInterval read)
    {
        read = default;
        var f = line.TrimEnd().Split('\t');
        if (f.Length < 4)
            return false;
        long hits = 0;
        foreach (var count in f[2].Split(':'))
        {
            if (!long.TryParse(count, NumberStyles.Integer, CultureInfo.InvariantCulture, out long n))
                throw new FormatException($"ELAND multi hit count '{count}' is not an integer in '{line}'.");
            hits += n;
        }
        if (hits > 1)
            return false; // multiple hits
        var hit = f[3].Split(':');
        if (hit.Length != 2 || hit[1].Length < 3)
            throw new FormatException($"ELAND multi hit must be 'chromosome:positionSTRANDmismatches', found '{f[3]}' in '{line}'.");
        string position = hit[1][..^2];
        if (!long.TryParse(position, NumberStyles.Integer, CultureInfo.InvariantCulture, out long start))
            throw new FormatException($"ELAND multi position '{position}' is not an integer in '{line}'.");
        return StrandedRead(CutFa(hit[0]), start, hit[1][^2].ToString(), f[1].Length, line, out read);
    }

    private static int ElandExportTagLength(string line)
    {
        var f = line.TrimEnd().Split('\t');
        return f.Length > 12 && f[12].Length > 0 ? f[8].Length : 0;
    }

    private static bool ElandExportRead(string line, out ReadInterval read)
    {
        read = default;
        var f = line.TrimEnd().Split('\t');
        if (f.Length <= 12 || f[12].Length == 0)
            return false; // a successful alignment has over 12 columns
        if (f.Length <= 13)
            throw new FormatException($"ELAND export alignment without a strand field: '{line}'.");
        return StrandedRead(f[10], CAtoi(f[12]), f[13], f[8].Length, line, out read);
    }

    private static int BowtieTagLength(string line)
    {
        var f = line.TrimEnd().Split('\t');
        if (f.Length < 5)
            throw new FormatException($"Bowtie line has fewer than 5 fields: '{line}'.");
        return f[4].Length;
    }

    private static bool BowtieRead(string line, out ReadInterval read)
    {
        var f = line.TrimEnd().Split('\t');
        if (f.Length < 5)
            throw new FormatException($"Bowtie line has fewer than 5 fields: '{line}'.");
        long offset = CAtoi(f[3]);
        int length = f[4].Length;
        return f[1] switch
        {
            "+" => FivePrimeRead(CutFa(f[2]), offset, length, reverse: false, line, out read),
            "-" => FivePrimeRead(CutFa(f[2]), offset + length, length, reverse: true, line, out read),
            _ => throw new FormatException($"Bowtie strand must be '+' or '-', found '{f[1]}' in '{line}'."),
        };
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
