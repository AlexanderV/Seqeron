using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.IO;

/// <summary>
/// Parser for BED (Browser Extensible Data) format files.
/// BED format is used to describe genomic regions.
/// </summary>
public static class BedParser
{
    #region Records

    /// <summary>
    /// Represents a BED record with 3-12 columns.
    /// BED3: chrom, start, end
    /// BED6: + name, score, strand
    /// BED12: + thickStart, thickEnd, itemRgb, blockCount, blockSizes, blockStarts
    /// </summary>
    /// <remarks>Coordinates, thick bounds and block sizes/starts are signed 64-bit, as bedtools (<c>CHRPOS =
    /// int64_t</c>) and kent/bigBed tooling hold them; values above <see cref="long.MaxValue"/> (which BEDv1 would
    /// allow up to 2^64-1) are rejected, as bedtools rejects them.</remarks>
    public readonly record struct BedRecord(
        string Chrom,
        long ChromStart,
        long ChromEnd,
        string? Name = null,
        int? Score = null,
        char? Strand = null,
        long? ThickStart = null,
        long? ThickEnd = null,
        string? ItemRgb = null,
        int? BlockCount = null,
        long[]? BlockSizes = null,
        long[]? BlockStarts = null)
    {
        /// <summary>Length of the feature</summary>
        public long Length => ChromEnd - ChromStart;

        /// <summary>Whether this is a BED12 record with blocks</summary>
        public bool HasBlocks => BlockCount.HasValue && BlockSizes != null && BlockStarts != null;
    }

    /// <summary>BED format type based on column count</summary>
    public enum BedFormat
    {
        BED3 = 3,
        BED4 = 4,
        BED5 = 5,
        BED6 = 6,
        BED12 = 12,
        Auto = 0
    }

    /// <summary>How <see cref="Parse(TextReader, BedFormat, BedScoreRule)"/> treats column 5.</summary>
    public enum BedScoreRule
    {
        /// <summary>An integer outside 0-1000 is clamped (kent <c>BED_FIX_SCORE</c>); any other text reads as no score.</summary>
        Lenient = 0,

        /// <summary>
        /// The <c>bedToBigBed</c> rule: a line with a score field must hold a signed decimal integer
        /// (no '+', point or exponent) with a value from 0 to 1000; any other line is rejected.
        /// </summary>
        Strict
    }

    /// <summary>Represents a genomic interval</summary>
    public readonly record struct GenomicInterval(string Chrom, long Start, long End)
    {
        public long Length => End - Start;

        public bool Overlaps(GenomicInterval other)
        {
            return Chrom.Equals(other.Chrom, StringComparison.Ordinal) &&
                   Start < other.End && End > other.Start;
        }

        public GenomicInterval? Intersect(GenomicInterval other)
        {
            if (!Overlaps(other))
                return null;
            return new GenomicInterval(Chrom, Math.Max(Start, other.Start), Math.Min(End, other.End));
        }

        public GenomicInterval Union(GenomicInterval other)
        {
            return new GenomicInterval(Chrom, Math.Min(Start, other.Start), Math.Max(End, other.End));
        }
    }

    #endregion

    #region Parsing Methods

    /// <summary>
    /// Parses BED records from a file.
    /// </summary>
    /// <exception cref="FileNotFoundException">The file does not exist (raised on enumeration).</exception>
    public static IEnumerable<BedRecord> ParseFile(string filePath, BedFormat format = BedFormat.Auto)
    {
        using var reader = CompressedTextInput.OpenText(filePath);
        foreach (var record in Parse(reader, format))
        {
            yield return record;
        }
    }

    /// <summary>
    /// Parses BED records from text content.
    /// </summary>
    public static IEnumerable<BedRecord> Parse(string content, BedFormat format = BedFormat.Auto)
    {
        if (string.IsNullOrEmpty(content))
            yield break;

        using var reader = new StringReader(content);
        foreach (var record in Parse(reader, format))
        {
            yield return record;
        }
    }

    /// <summary>
    /// Parses BED records from a TextReader.
    /// </summary>
    /// <remarks>
    /// <para><paramref name="format"/> says how many leading fields are standard BED fields (the GA4GH BEDv1
    /// "BEDn+m" convention: which fields are BED fields is supplied out-of-band). With an explicit
    /// <see cref="BedFormat"/> exactly that many fields are parsed as BED fields; any further fields are custom
    /// fields and are ignored (so a BED6+4 narrowPeak line is read with <see cref="BedFormat.BED6"/>, as UCSC
    /// <c>bedToBigBed -type=bed6+4</c> does), and a line with fewer fields is skipped. With <see cref="BedFormat.Auto"/>
    /// the field count of the first data line fixes the layout (3-9 fields = BED3-BED9, 12 or more = BED12, 10 or 11 =
    /// BED9 plus custom fields because BED10 and BED11 are prohibited) and later lines with a different count are
    /// skipped ("each data line must have the same number of fields").</para>
    /// <para>Fields are separated by <c>[ \t]+</c> (BEDv1); a line whose single-tab split already gives valid
    /// coordinates is read in single-tab mode, where a name may contain spaces. Lines that are blank, start with
    /// <c>#</c>, <c>track</c> or <c>browser</c> are skipped. A data line that violates a BEDv1 / UCSC
    /// <c>loadAndValidateBed</c> rule is skipped: non-digit or negative coordinates, <c>chromStart &gt; chromEnd</c>,
    /// a strand other than <c>+</c>, <c>-</c>, <c>.</c>, a thickStart/thickEnd that is not an unsigned integer or lies
    /// outside [chromStart, chromEnd] (0 allowed, as kent does, for "no thick part"), thickEnd &lt; thickStart, an
    /// itemRgb that is neither <c>r,g,b</c> (each 0-255) nor a single unsigned integer, a blockCount below 1, block
    /// lists that are not comma-separated unsigned integers of length blockCount, or blocks that do not start at 0,
    /// overlap, leave the feature or do not end at chromEnd. A score outside 0-1000 is clamped (kent
    /// <c>BED_FIX_SCORE</c>); a non-integer score is read as no score.</para>
    /// </remarks>
    public static IEnumerable<BedRecord> Parse(TextReader reader, BedFormat format = BedFormat.Auto) =>
        Parse(reader, format, BedScoreRule.Lenient);

    /// <summary><see cref="Parse(string, BedFormat)"/> with an explicit score rule.</summary>
    public static IEnumerable<BedRecord> Parse(string content, BedFormat format, BedScoreRule scoreRule)
    {
        if (string.IsNullOrEmpty(content))
            yield break;

        using var reader = new StringReader(content);
        foreach (var record in Parse(reader, format, scoreRule))
        {
            yield return record;
        }
    }

    /// <summary><see cref="ParseFile(string, BedFormat)"/> with an explicit score rule.</summary>
    public static IEnumerable<BedRecord> ParseFile(string filePath, BedFormat format, BedScoreRule scoreRule)
    {
        using var reader = CompressedTextInput.OpenText(filePath);
        foreach (var record in Parse(reader, format, scoreRule))
        {
            yield return record;
        }
    }

    /// <summary>
    /// <see cref="Parse(TextReader, BedFormat)"/> with an explicit score rule. With
    /// <see cref="BedScoreRule.Strict"/> a line whose score <c>bedToBigBed</c> would refuse is skipped like any
    /// other invalid line.
    /// </summary>
    public static IEnumerable<BedRecord> Parse(TextReader reader, BedFormat format, BedScoreRule scoreRule)
    {
        string? line;
        int? expectedFieldCount = null;

        while ((line = reader.ReadLine()) != null)
        {
            if (IsNonDataLine(line))
                continue;

            var fields = SplitFields(line);

            // Per UCSC/BEDv1: "each data line must have the same number of fields"
            if (format == BedFormat.Auto)
            {
                if (fields.Length < 3)
                    continue;
                expectedFieldCount ??= fields.Length;
                if (fields.Length != expectedFieldCount)
                    continue;
            }

            var record = ParseFields(fields, format, scoreRule);
            if (record.HasValue)
                yield return record.Value;
        }
    }

    private static readonly char[] WhitespaceSeparators = { ' ', '\t' };

    /// <summary>
    /// Blank lines, comment lines (<c>#</c> with no whitespace before it, BEDv1) and UCSC track-file header lines
    /// (first word <c>track</c> or <c>browser</c>, UCSC FAQ) carry no feature data.
    /// </summary>
    internal static bool IsNonDataLine(string line) =>
        string.IsNullOrWhiteSpace(line) ||
        line.StartsWith('#') ||
        IsHeaderLine(line, "track") ||
        IsHeaderLine(line, "browser");

    /// <summary>
    /// Parses one data line on its own (no file-level field-count check): <see cref="BedFormat.Auto"/> takes the
    /// layout from this line's field count. Returns null for a line that is not valid BED.
    /// </summary>
    internal static BedRecord? ParseDataLine(string line, BedFormat format = BedFormat.Auto) =>
        ParseFields(SplitFields(line), format);

    /// <summary>Formats one record as a BED line with <paramref name="fieldCount"/> fields (3-9 or 12), no newline.</summary>
    internal static string FormatLine(BedRecord record, int fieldCount) => FormatRecord(record, fieldCount);

    private static bool IsHeaderLine(string line, string keyword) =>
        line.StartsWith(keyword, StringComparison.OrdinalIgnoreCase) &&
        (line.Length == keyword.Length || line[keyword.Length] is ' ' or '\t');

    /// <summary>
    /// Splits a data line into fields. BEDv1: the field separator is <c>[ \t]+</c> and may vary through the file;
    /// a name may contain spaces only when a single tab is the separator. A line is read in single-tab mode when its
    /// tab split gives at least three fields whose coordinates are unsigned integers; otherwise it is split on runs
    /// of spaces and tabs (as UCSC <c>bedToBigBed</c> does without <c>-tab</c>).
    /// </summary>
    private static string[] SplitFields(string line)
    {
        if (line.Contains('\t'))
        {
            var tabFields = line.Split('\t');
            if (tabFields.Length >= 3 && tabFields[0].Length > 0 &&
                TryParseCoordinate(tabFields[1], out _) && TryParseCoordinate(tabFields[2], out _))
                return tabFields;
        }

        return line.Split(WhitespaceSeparators, StringSplitOptions.RemoveEmptyEntries);
    }

    /// <summary>Unsigned decimal integer: digits only (no sign, no spaces), as kent <c>lineFileAllInts</c> requires.</summary>
    private static bool TryParseUnsigned(string s, out int value) =>
        int.TryParse(s, NumberStyles.None, CultureInfo.InvariantCulture, out value);

    /// <summary>A coordinate, block size or block start: an unsigned decimal integer up to <see cref="long.MaxValue"/>.</summary>
    private static bool TryParseCoordinate(string s, out long value) =>
        long.TryParse(s, NumberStyles.None, CultureInfo.InvariantCulture, out value);

    internal static BedRecord? ParseFields(
        string[] fields, BedFormat format, BedScoreRule scoreRule = BedScoreRule.Lenient,
        bool allowOneBaseOverlap = false)
    {
        if (fields.Length < 3)
            return null;

        int bedFieldCount;
        if (format == BedFormat.Auto)
        {
            bedFieldCount = fields.Length >= 12 ? 12 : Math.Min(fields.Length, 9);
        }
        else
        {
            bedFieldCount = (int)format;
            if (fields.Length < bedFieldCount)
                return null;
        }

        // Required BED3 fields: unsigned integers (BEDv1: [0, 2^64-1]; kent rejects a sign)
        var chrom = fields[0];
        if (chrom.Length == 0)
            return null;
        if (!TryParseCoordinate(fields[1], out long chromStart))
            return null;
        if (!TryParseCoordinate(fields[2], out long chromEnd))
            return null;

        // chromStart <= chromEnd (zero-length OK for insertions)
        if (chromStart > chromEnd)
            return null;

        string? name = bedFieldCount > 3 ? fields[3] : null;

        int? score = null;
        if (bedFieldCount > 4)
        {
            if (scoreRule == BedScoreRule.Strict)
            {
                if (!IsStrictScore(fields[4], out int strict))
                    return null;
                score = strict;
            }
            else if (int.TryParse(fields[4], NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out int s))
            {
                score = Math.Clamp(s, 0, 1000); // BED score is 0-1000 (kent BED_FIX_SCORE clamps)
            }
        }

        char? strand = null;
        if (bedFieldCount > 5)
        {
            // BEDv1 regex [-+.]; kent: "Expecting + or - or . in strand"
            if (fields[5].Length != 1 || fields[5][0] is not ('+' or '-' or '.'))
                return null;
            strand = fields[5][0];
        }

        long? thickStart = null;
        if (bedFieldCount > 6)
        {
            if (!TryParseCoordinate(fields[6], out long ts) || !IsThickCoordinateInRange(ts, chromStart, chromEnd))
                return null;
            thickStart = ts;
        }

        long? thickEnd = null;
        if (bedFieldCount > 7)
        {
            if (!TryParseCoordinate(fields[7], out long te) || !IsThickCoordinateInRange(te, chromStart, chromEnd))
                return null;
            if (te < thickStart!.Value)
                return null; // kent: "thickStart after thickEnd"
            thickEnd = te;
        }

        string? itemRgb = null;
        if (bedFieldCount > 8)
        {
            if (!IsValidItemRgb(fields[8]))
                return null;
            itemRgb = fields[8];
        }

        int? blockCount = null;
        long[]? blockSizes = null;
        long[]? blockStarts = null;

        if (bedFieldCount >= 12)
        {
            // kent: "Expecting blockCount (0) to be 1 or more."; BEDv1: blockCount > 0
            if (!TryParseUnsigned(fields[9], out int bc) || bc < 1)
                return null;

            if (!TryParseCoordinateList(fields[10], bc, out var sizes) || !TryParseCoordinateList(fields[11], bc, out var starts))
                return null;

            if (!AreBlocksValid(sizes, starts, chromEnd - chromStart, allowOneBaseOverlap ? 1 : 0))
                return null;

            blockCount = bc;
            blockSizes = sizes;
            blockStarts = starts;
        }

        return new BedRecord(
            chrom, chromStart, chromEnd, name, score, strand,
            thickStart, thickEnd, itemRgb,
            blockCount, blockSizes, blockStarts);
    }

    // kent lineFileNeedNum ('-' then digits, no overflow) followed by the 0..1000 check of loadAndValidateBed.
    private static bool IsStrictScore(string text, out int score)
    {
        score = 0;
        return text.Length > 0 && text[0] != '+' &&
               int.TryParse(text, NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out score) &&
               score is >= 0 and <= 1000;
    }

    /// <summary>
    /// BEDv1: thickStart/thickEnd lie in [chromStart, chromEnd]. kent <c>loadAndValidateBed</c> also accepts 0
    /// ("or 0 if no CDS").
    /// </summary>
    private static bool IsThickCoordinateInRange(long value, long chromStart, long chromEnd) =>
        value == 0 || (value >= chromStart && value <= chromEnd);

    /// <summary>
    /// itemRgb: <c>r,g,b</c> with each value 0-255 (kent also takes a fourth alpha value), or a single unsigned
    /// integer (BEDv1 names <c>0</c>; kent reads any unsigned integer as a packed colour).
    /// </summary>
    private static bool IsValidItemRgb(string value)
    {
        if (!value.Contains(','))
            return TryParseUnsigned(value, out _);

        if (!TryParseCoordinateList(value, expectedCount: null, out var parts))
            return false;
        return parts.Length is 3 or 4 && parts.All(p => p <= 255);
    }

    /// <summary>
    /// Comma-separated list of unsigned integers with an optional trailing comma (BEDv1
    /// <c>([[:digit:]]+,){n-1}[[:digit:]]+,?</c>). Empty elements, signs and non-digits are rejected, as kent does.
    /// </summary>
    private static bool TryParseCoordinateList(string value, int? expectedCount, out long[] result)
    {
        result = Array.Empty<long>();
        var body = value.EndsWith(',') ? value[..^1] : value;
        if (body.Length == 0)
            return false;

        var parts = body.Split(',');
        if (expectedCount.HasValue && parts.Length != expectedCount.Value)
            return false;

        var values = new long[parts.Length];
        for (int i = 0; i < parts.Length; i++)
        {
            if (!TryParseCoordinate(parts[i], out values[i]))
                return false;
        }

        result = values;
        return true;
    }

    /// <summary>
    /// BED12 block rules (UCSC FAQ, BEDv1, kent <c>loadAndValidateBed</c>): the first block starts at 0; blocks
    /// ascend without overlap; every block after the first starts before chromEnd (kent) and every block ends
    /// within the feature (BEDv1); the last block ends at chromEnd.
    /// </summary>
    private static bool AreBlocksValid(long[] sizes, long[] starts, long featureLength, int overlap)
    {
        int n = sizes.Length;
        if (starts[0] != 0)
            return false;

        // Written as subtractions so that no start + size sum can overflow.
        for (int i = 0; i < n; i++)
        {
            if (starts[i] > featureLength || sizes[i] > featureLength - starts[i])
                return false;
            if (i > 0)
            {
                if (starts[i] >= featureLength)
                    return false;
                if (starts[i] < starts[i - 1] + sizes[i - 1] - overlap) // kent BED_ALLOW_1BP_OVERLAP
                    return false;
            }
        }

        return starts[n - 1] + sizes[n - 1] == featureLength;
    }

    #endregion

    #region Filtering Methods

    /// <summary>
    /// Filters records by chromosome. Chromosome names are compared exactly (case-sensitive, ordinal), as bedtools
    /// and the BEDv1 <c>LC_ALL=C</c> sort order treat them: <c>chr1</c> and <c>Chr1</c> are different chromosomes.
    /// </summary>
    public static IEnumerable<BedRecord> FilterByChrom(IEnumerable<BedRecord> records, string chrom)
    {
        return records.Where(r => r.Chrom.Equals(chrom, StringComparison.Ordinal));
    }

    /// <summary>
    /// Filters records that overlap the half-open region [start, end) on <paramref name="chrom"/> (exact name match).
    /// </summary>
    public static IEnumerable<BedRecord> FilterByRegion(
        IEnumerable<BedRecord> records,
        string chrom,
        long start,
        long end)
    {
        return records.Where(r =>
            r.Chrom.Equals(chrom, StringComparison.Ordinal) &&
            r.ChromStart < end && r.ChromEnd > start);
    }

    /// <summary>
    /// Filters records by strand.
    /// </summary>
    public static IEnumerable<BedRecord> FilterByStrand(IEnumerable<BedRecord> records, char strand)
    {
        return records.Where(r => r.Strand == strand);
    }

    /// <summary>
    /// Filters records by minimum length.
    /// </summary>
    public static IEnumerable<BedRecord> FilterByLength(
        IEnumerable<BedRecord> records,
        long minLength,
        long? maxLength = null)
    {
        return records.Where(r => r.Length >= minLength && (!maxLength.HasValue || r.Length <= maxLength.Value));
    }

    /// <summary>
    /// Filters records by score.
    /// </summary>
    public static IEnumerable<BedRecord> FilterByScore(
        IEnumerable<BedRecord> records,
        int minScore,
        int? maxScore = null)
    {
        return records.Where(r =>
            r.Score.HasValue &&
            r.Score.Value >= minScore &&
            (!maxScore.HasValue || r.Score.Value <= maxScore.Value));
    }

    #endregion

    #region Interval Operations

    /// <summary>
    /// Converts BED records to genomic intervals.
    /// </summary>
    public static IEnumerable<GenomicInterval> ToIntervals(IEnumerable<BedRecord> records)
    {
        return records.Select(r => new GenomicInterval(r.Chrom, r.ChromStart, r.ChromEnd));
    }

    /// <summary>
    /// Merges overlapping and book-ended intervals (bedtools <c>merge</c> with its default <c>-d 0</c>).
    /// </summary>
    /// <remarks>Equivalent to <see cref="MergeOverlapping(IEnumerable{BedRecord}, int, bool)"/> with
    /// <c>maxDistance = 0</c>, <c>strandSpecific = false</c>.</remarks>
    public static IEnumerable<BedRecord> MergeOverlapping(IEnumerable<BedRecord> records) =>
        MergeOverlapping(records, maxDistance: 0, strandSpecific: false);

    /// <summary>
    /// Merges intervals the way bedtools <c>merge</c> does (Quinlan &amp; Hall 2010; bedtools 2.31.1).
    /// </summary>
    /// <param name="records">Input records; they need not be sorted.</param>
    /// <param name="maxDistance">bedtools <c>-d</c>: intervals on the same chromosome are merged when
    /// <c>next.ChromStart - current.ChromEnd &lt;= maxDistance</c> (0 merges overlapping and book-ended intervals,
    /// -1 merges only intervals that overlap by at least one base).</param>
    /// <param name="strandSpecific">bedtools <c>-s</c>: only intervals on the same strand are merged and the merged
    /// record carries that strand. Records whose strand is not <c>+</c> or <c>-</c> are left out, as bedtools does.</param>
    /// <returns>Merged intervals as BED3 records (name, score and the BED7-12 fields are dropped, as in bedtools'
    /// default <c>chrom start end</c> output; with <paramref name="strandSpecific"/> the strand is kept), sorted by
    /// chromosome (ordinal, i.e. <c>LC_ALL=C</c>) and start.</returns>
    /// <remarks>Chromosome names are compared exactly (case-sensitive), as bedtools does. A zero-length interval is
    /// treated as the half-open empty interval (BEDv1); use the <c>widenZeroLength</c> overload for the bedtools
    /// behaviour.</remarks>
    public static IEnumerable<BedRecord> MergeOverlapping(
        IEnumerable<BedRecord> records,
        int maxDistance,
        bool strandSpecific = false) =>
        MergeOverlapping(records, maxDistance, strandSpecific, widenZeroLength: false);

    /// <summary>
    /// <see cref="MergeOverlapping(IEnumerable{BedRecord}, int, bool)"/>, optionally treating zero-length features
    /// as bedtools 2.31.1 does: a feature with <c>ChromStart == ChromEnd == p</c> is read as <c>[p-1, p+1)</c>;
    /// a cluster of one record keeps the record's own coordinates, a larger cluster is reported with the widened
    /// bounds (so a zero-length feature at 0 merged with a neighbour gives start -1, as bedtools prints it).
    /// </summary>
    public static IEnumerable<BedRecord> MergeOverlapping(
        IEnumerable<BedRecord> records,
        int maxDistance,
        bool strandSpecific,
        bool widenZeroLength)
    {
        ArgumentNullException.ThrowIfNull(records);

        var input = strandSpecific ? records.Where(r => r.Strand is '+' or '-') : records;
        var groups = input.GroupBy(r => (r.Chrom, Strand: strandSpecific ? r.Strand : null));

        var merged = new List<BedRecord>();
        foreach (var group in groups)
        {
            // bedtools reads a file sorted by the original coordinates and clusters the widened ones.
            var ordered = group.OrderBy(r => r.ChromStart).ThenBy(r => r.ChromEnd);
            foreach (var (widenedStart, widenedEnd, members) in ClusterIntervals(
                         ordered, r => Bounds(r, widenZeroLength).Start, r => Bounds(r, widenZeroLength).End,
                         maxDistance, presorted: true))
            {
                var (start, end) = members.Count == 1
                    ? (members[0].ChromStart, members[0].ChromEnd)
                    : (widenedStart, widenedEnd);
                merged.Add(new BedRecord(members[0].Chrom, start, end,
                    Strand: strandSpecific ? members[0].Strand : null));
            }
        }

        return merged
            .OrderBy(r => r.Chrom, StringComparer.Ordinal)
            .ThenBy(r => r.ChromStart)
            .ThenBy(r => r.ChromEnd)
            .ThenBy(r => r.Strand);
    }

    // bedtools Record::adjustZeroLength: a zero-length feature occupies one base on each side of its position.
    private static (long Start, long End) Bounds(BedRecord record, bool widenZeroLength) =>
        widenZeroLength && record.ChromStart == record.ChromEnd && record.ChromEnd < long.MaxValue
            ? (record.ChromStart - 1, record.ChromEnd + 1)
            : (record.ChromStart, record.ChromEnd);

    /// <summary>
    /// The bedtools <c>merge</c> clustering over half-open intervals of one chromosome (and strand): sorted
    /// by start then end, an interval joins the current cluster when <c>start - clusterEnd &lt;= maxDistance</c>.
    /// Shared by the BED and GFF merges.
    /// </summary>
    internal static IEnumerable<(long Start, long End, List<T> Members)> ClusterIntervals<T>(
        IEnumerable<T> intervals,
        Func<T, long> startOf,
        Func<T, long> endOf,
        int maxDistance,
        bool presorted = false)
    {
        long start = 0, end = 0;
        List<T>? members = null;
        foreach (var next in presorted ? intervals : intervals.OrderBy(startOf).ThenBy(endOf))
        {
            if (members is not null && startOf(next) - end <= maxDistance)
            {
                end = Math.Max(end, endOf(next));
                members.Add(next);
                continue;
            }

            if (members is not null)
                yield return (start, end, members);
            (start, end, members) = (startOf(next), endOf(next), new List<T> { next });
        }

        if (members is not null)
            yield return (start, end, members);
    }

    /// <summary>
    /// Finds intersections between two sets of intervals (bedtools <c>intersect</c> default output).
    /// </summary>
    public static IEnumerable<BedRecord> Intersect(
        IEnumerable<BedRecord> recordsA,
        IEnumerable<BedRecord> recordsB) =>
        Intersect(recordsA, recordsB, sameStrand: false);

    /// <summary>
    /// Finds intersections between two sets of intervals, as bedtools <c>intersect -a A -b B</c> reports them: one
    /// record per overlapping (A, B) pair, with the overlapping part as coordinates and A's own name, score and
    /// strand. B's fields are never copied into the result. A's BED7-12 fields (thick part, colour, blocks) are not
    /// carried over because they describe the whole A feature, not the overlap.
    /// </summary>
    /// <param name="recordsA">Features to intersect (A).</param>
    /// <param name="recordsB">Reference features (B).</param>
    /// <param name="sameStrand">bedtools <c>-s</c>: report an overlap only when A and B are on the same strand.
    /// A record whose strand is not <c>+</c> or <c>-</c> then matches nothing, as in bedtools.</param>
    /// <remarks>Half-open overlap (<c>a.Start &lt; b.End &amp;&amp; b.Start &lt; a.End</c>) with exact
    /// (case-sensitive) chromosome names. A zero-length feature is the empty interval (BEDv1); use the
    /// <c>widenZeroLength</c> overload for the bedtools behaviour.</remarks>
    public static IEnumerable<BedRecord> Intersect(
        IEnumerable<BedRecord> recordsA,
        IEnumerable<BedRecord> recordsB,
        bool sameStrand) =>
        Intersect(recordsA, recordsB, sameStrand, widenZeroLength: false);

    /// <summary>
    /// <see cref="Intersect(IEnumerable{BedRecord}, IEnumerable{BedRecord}, bool)"/>, optionally treating
    /// zero-length features as bedtools 2.31.1 does: a feature with <c>ChromStart == ChromEnd == p</c> overlaps as
    /// <c>[p-1, p+1)</c>; a zero-length A keeps its own coordinates in the output, otherwise the overlap with the
    /// widened B is reported.
    /// </summary>
    public static IEnumerable<BedRecord> Intersect(
        IEnumerable<BedRecord> recordsA,
        IEnumerable<BedRecord> recordsB,
        bool sameStrand,
        bool widenZeroLength)
    {
        ArgumentNullException.ThrowIfNull(recordsA);
        ArgumentNullException.ThrowIfNull(recordsB);
        return IntersectIterator(recordsA, recordsB, sameStrand, widenZeroLength);
    }

    private static IEnumerable<BedRecord> IntersectIterator(
        IEnumerable<BedRecord> recordsA,
        IEnumerable<BedRecord> recordsB,
        bool sameStrand,
        bool widenZeroLength)
    {
        var listA = recordsA.ToList();
        var listB = recordsB
            .GroupBy(r => r.Chrom, StringComparer.Ordinal)
            .ToDictionary(
                g => g.Key,
                g => g.OrderBy(r => Bounds(r, widenZeroLength).Start).ToList(),
                StringComparer.Ordinal);

        foreach (var a in listA)
        {
            if (!listB.TryGetValue(a.Chrom, out var bList))
                continue;
            if (sameStrand && a.Strand is not ('+' or '-'))
                continue;

            var (aStart, aEnd) = Bounds(a, widenZeroLength);
            foreach (var b in bList)
            {
                var (bStart, bEnd) = Bounds(b, widenZeroLength);
                if (bStart >= aEnd)
                    break;
                if (bEnd <= aStart)
                    continue;
                if (sameStrand && b.Strand != a.Strand)
                    continue;

                bool keepA = widenZeroLength && a.ChromStart == a.ChromEnd;
                long start = keepA ? a.ChromStart : Math.Max(aStart, bStart);
                long end = keepA ? a.ChromEnd : Math.Min(aEnd, bEnd);

                yield return new BedRecord(a.Chrom, start, end, a.Name, a.Score, a.Strand);
            }
        }
    }

    /// <summary>
    /// Subtracts intervals in B from intervals in A.
    /// </summary>
    public static IEnumerable<BedRecord> Subtract(
        IEnumerable<BedRecord> recordsA,
        IEnumerable<BedRecord> recordsB) =>
        Subtract(recordsA, recordsB, widenZeroLength: false);

    /// <summary>
    /// <see cref="Subtract(IEnumerable{BedRecord}, IEnumerable{BedRecord})"/>, optionally treating zero-length
    /// features as bedtools 2.31.1 does: a feature with <c>ChromStart == ChromEnd == p</c> covers <c>[p-1, p+1)</c>;
    /// a zero-length A is removed when B covers both bases and is otherwise reported unchanged.
    /// </summary>
    public static IEnumerable<BedRecord> Subtract(
        IEnumerable<BedRecord> recordsA,
        IEnumerable<BedRecord> recordsB,
        bool widenZeroLength)
    {
        ArgumentNullException.ThrowIfNull(recordsA);
        ArgumentNullException.ThrowIfNull(recordsB);
        return SubtractIterator(recordsA, recordsB, widenZeroLength);
    }

    private static IEnumerable<BedRecord> SubtractIterator(
        IEnumerable<BedRecord> recordsA,
        IEnumerable<BedRecord> recordsB,
        bool widenZeroLength)
    {
        var listA = recordsA.ToList();
        var listB = recordsB
            .GroupBy(r => r.Chrom, StringComparer.Ordinal)
            .ToDictionary(
                g => g.Key,
                g => g.OrderBy(r => Bounds(r, widenZeroLength).Start).ToList(),
                StringComparer.Ordinal);

        foreach (var a in listA)
        {
            if (!listB.TryGetValue(a.Chrom, out var bList))
            {
                yield return a;
                continue;
            }

            var (aStart, aEnd) = Bounds(a, widenZeroLength);
            var intervals = new List<(long Start, long End)> { (aStart, aEnd) };

            foreach (var b in bList)
            {
                var (bStart, bEnd) = Bounds(b, widenZeroLength);
                if (bStart >= aEnd)
                    break;
                if (bEnd <= aStart)
                    continue;

                var newIntervals = new List<(long Start, long End)>();
                foreach (var (start, end) in intervals)
                {
                    if (bEnd <= start || bStart >= end)
                    {
                        newIntervals.Add((start, end));
                    }
                    else
                    {
                        if (bStart > start)
                            newIntervals.Add((start, bStart));
                        if (bEnd < end)
                            newIntervals.Add((bEnd, end));
                    }
                }
                intervals = newIntervals;
            }

            if (widenZeroLength && a.ChromStart == a.ChromEnd)
            {
                if (intervals.Count > 0)
                    yield return a;
                continue;
            }

            foreach (var (start, end) in intervals)
            {
                yield return a with { ChromStart = start, ChromEnd = end };
            }
        }
    }

    /// <summary>
    /// Expands intervals by a specified amount on each side. A start never goes below 0 and an end that would pass
    /// <see cref="long.MaxValue"/> stays there.
    /// </summary>
    public static IEnumerable<BedRecord> ExpandIntervals(
        IEnumerable<BedRecord> records,
        long upstream,
        long downstream)
    {
        foreach (var record in records)
        {
            var (before, after) = record.Strand == '-' ? (downstream, upstream) : (upstream, downstream);

            yield return record with
            {
                ChromStart = Math.Max(0, SaturatingAdd(record.ChromStart, before == long.MinValue ? long.MaxValue : -before)),
                ChromEnd = SaturatingAdd(record.ChromEnd, after)
            };
        }
    }

    private static long SaturatingAdd(long a, long b)
    {
        long sum = unchecked(a + b);
        // Overflow happened only if both operands have the sign the sum lacks.
        if (((a ^ sum) & (b ^ sum)) < 0)
            return a < 0 ? long.MinValue : long.MaxValue;
        return sum;
    }

    #endregion

    #region Block Operations (BED12)

    /// <summary>
    /// Expands BED12 blocks to individual exon records.
    /// </summary>
    public static IEnumerable<BedRecord> ExpandBlocks(BedRecord record)
    {
        if (!record.HasBlocks || record.BlockCount == 0)
        {
            yield return record;
            yield break;
        }

        for (int i = 0; i < record.BlockCount && i < record.BlockSizes!.Length && i < record.BlockStarts!.Length; i++)
        {
            long blockStart = record.ChromStart + record.BlockStarts[i];
            long blockEnd = blockStart + record.BlockSizes[i];

            yield return new BedRecord(
                record.Chrom,
                blockStart,
                blockEnd,
                record.Name != null ? $"{record.Name}_block{i + 1}" : null,
                record.Score,
                record.Strand);
        }
    }

    /// <summary>
    /// Calculates total block length for BED12 records. A total beyond <see cref="long.MaxValue"/> (possible only
    /// for records that break the BED12 block rules) is reported as <see cref="long.MaxValue"/>.
    /// </summary>
    public static long GetTotalBlockLength(BedRecord record)
    {
        if (!record.HasBlocks || record.BlockSizes == null)
            return record.Length;

        return SaturateToInt64(SumExact(record.BlockSizes));
    }

    /// <summary>
    /// Gets intron regions from BED12 blocks.
    /// </summary>
    public static IEnumerable<BedRecord> GetIntrons(BedRecord record)
    {
        if (!record.HasBlocks || record.BlockCount < 2)
            yield break;

        for (int i = 0; i < record.BlockCount - 1 && i < record.BlockSizes!.Length - 1; i++)
        {
            long intronStart = record.ChromStart + record.BlockStarts![i] + record.BlockSizes[i];
            long intronEnd = record.ChromStart + record.BlockStarts[i + 1];

            if (intronEnd > intronStart)
            {
                yield return new BedRecord(
                    record.Chrom,
                    intronStart,
                    intronEnd,
                    record.Name != null ? $"{record.Name}_intron{i + 1}" : null,
                    record.Score,
                    record.Strand);
            }
        }
    }

    #endregion

    #region Statistics

    // Coordinates are 64-bit, so a sum of lengths needs more than 64 bits.
    private static Int128 SumExact(IEnumerable<long> values)
    {
        Int128 sum = 0;
        foreach (long value in values)
            sum += value;
        return sum;
    }

    private static long SaturateToInt64(Int128 value) => (long)Int128.Clamp(value, long.MinValue, long.MaxValue);

    /// <summary>
    /// Calculates statistics for BED records. <see cref="BedStatistics.TotalBases"/> stays at
    /// <see cref="long.MaxValue"/> when the sum of the lengths exceeds it;
    /// <see cref="BedStatistics.AverageLength"/> is computed from the exact sum.
    /// </summary>
    public static BedStatistics CalculateStatistics(IEnumerable<BedRecord> records)
    {
        var recordsList = records.ToList();

        if (recordsList.Count == 0)
        {
            return new BedStatistics(0, 0, 0, 0, 0, new Dictionary<string, int>());
        }

        var lengths = recordsList.Select(r => r.Length).ToList();
        var chromCounts = recordsList
            .GroupBy(r => r.Chrom, StringComparer.Ordinal)
            .ToDictionary(g => g.Key, g => g.Count());
        Int128 total = SumExact(lengths);

        return new BedStatistics(
            recordsList.Count,
            SaturateToInt64(total),
            lengths.Min(),
            lengths.Max(),
            (double)total / lengths.Count,
            chromCounts);
    }

    /// <summary>BED file statistics</summary>
    public readonly record struct BedStatistics(
        int RecordCount,
        long TotalBases,
        long MinLength,
        long MaxLength,
        double AverageLength,
        IReadOnlyDictionary<string, int> ChromosomeCounts);

    #endregion

    #region Writing

    /// <summary>
    /// Writes BED records to a file.
    /// </summary>
    public static void WriteToFile(string filePath, IEnumerable<BedRecord> records, BedFormat format = BedFormat.BED6)
    {
        // No UTF-8 BOM: htslib rejects a BOM-prefixed VCF and a BOM corrupts the first BED contig name (same defect as PARSE-FASTQ-001 F10).
        using var writer = new StreamWriter(filePath, false, new UTF8Encoding(encoderShouldEmitUTF8Identifier: false));
        WriteToStream(writer, records, format);
    }

    /// <summary>
    /// Writes BED records to a TextWriter.
    /// </summary>
    /// <param name="writer">Destination.</param>
    /// <param name="records">Records to write.</param>
    /// <param name="format">Number of BED fields per line. <see cref="BedFormat.Auto"/> writes the smallest BEDn
    /// layout that holds every populated field of every record (BED3-BED9 or BED12), with the same field count on
    /// every line as BEDv1 requires; fields a record lacks are filled with the BEDv1 uninformative values
    /// (<c>.</c> name, <c>0</c> score, <c>.</c> strand, chromStart/chromEnd thick bounds, <c>0</c> itemRgb, one block
    /// spanning the feature).</param>
    public static void WriteToStream(TextWriter writer, IEnumerable<BedRecord> records, BedFormat format = BedFormat.BED6)
    {
        ArgumentNullException.ThrowIfNull(writer);
        ArgumentNullException.ThrowIfNull(records);

        IEnumerable<BedRecord> toWrite = records;
        int fieldCount;
        if (format == BedFormat.Auto)
        {
            var list = records.ToList();
            fieldCount = list.Count == 0 ? 3 : list.Max(NaturalFieldCount);
            toWrite = list;
        }
        else
        {
            fieldCount = (int)format;
        }

        foreach (var record in toWrite)
        {
            // Emit '\n' explicitly (not WriteLine/Environment.NewLine) so BED output is
            // byte-identical across platforms — annotation files must not carry OS-dependent CRLF.
            writer.Write(FormatRecord(record, fieldCount));
            writer.Write('\n');
        }
    }

    /// <summary>The smallest BEDn layout (3-9 or 12) that holds every populated field of the record.</summary>
    private static int NaturalFieldCount(BedRecord record)
    {
        if (record.HasBlocks) return 12;
        if (record.ItemRgb != null) return 9;
        if (record.ThickEnd.HasValue) return 8;
        if (record.ThickStart.HasValue) return 7;
        if (record.Strand.HasValue) return 6;
        if (record.Score.HasValue) return 5;
        if (record.Name != null) return 4;
        return 3;
    }

    private static string FormatRecord(BedRecord record, int fieldCount)
    {
        var parts = new List<string>
        {
            record.Chrom,
            record.ChromStart.ToString(CultureInfo.InvariantCulture),
            record.ChromEnd.ToString(CultureInfo.InvariantCulture)
        };

        if (fieldCount >= 4)
            parts.Add(record.Name ?? ".");

        if (fieldCount >= 5)
            parts.Add(record.Score?.ToString(CultureInfo.InvariantCulture) ?? "0");

        if (fieldCount >= 6)
            parts.Add(record.Strand?.ToString() ?? ".");

        if (fieldCount >= 7)
            parts.Add(record.ThickStart?.ToString(CultureInfo.InvariantCulture) ?? record.ChromStart.ToString(CultureInfo.InvariantCulture));

        if (fieldCount >= 8)
            parts.Add(record.ThickEnd?.ToString(CultureInfo.InvariantCulture) ?? record.ChromEnd.ToString(CultureInfo.InvariantCulture));

        if (fieldCount >= 9)
            parts.Add(record.ItemRgb ?? (fieldCount == 12 ? "0,0,0" : "0"));

        if (fieldCount >= 12)
        {
            parts.Add(record.BlockCount?.ToString(CultureInfo.InvariantCulture) ?? "1");
            parts.Add(record.BlockSizes != null ? string.Join(",", record.BlockSizes) : record.Length.ToString(CultureInfo.InvariantCulture));
            parts.Add(record.BlockStarts != null ? string.Join(",", record.BlockStarts) : "0");
        }

        return string.Join('\t', parts);
    }

    #endregion

    #region Utility Methods

    /// <summary>
    /// Sorts records by chromosome, then chromStart, then chromEnd, with chromosome names in ordinal (byte) order:
    /// the BEDv1 recommended order, equivalent to <c>LC_ALL=C sort -k1,1 -k2,2n -k3,3n</c>. Records with the same
    /// chromosome stay consecutive; the sort is stable for equal keys.
    /// </summary>
    public static IEnumerable<BedRecord> Sort(IEnumerable<BedRecord> records)
    {
        return records
            .OrderBy(r => r.Chrom, StringComparer.Ordinal)
            .ThenBy(r => r.ChromStart)
            .ThenBy(r => r.ChromEnd);
    }

    /// <summary>
    /// Gets coverage depth at each position.
    /// </summary>
    public static IEnumerable<(long Position, int Depth)> CalculateCoverage(
        IEnumerable<BedRecord> records,
        string chrom,
        long start,
        long end)
    {
        var chromRecords = records
            .Where(r => r.Chrom.Equals(chrom, StringComparison.Ordinal))
            .Where(r => r.ChromStart < end && r.ChromEnd > start)
            .ToList();

        var events = new List<(long Position, int Delta)>();
        foreach (var record in chromRecords)
        {
            events.Add((Math.Max(record.ChromStart, start), 1));
            events.Add((Math.Min(record.ChromEnd, end), -1));
        }

        events = events.OrderBy(e => e.Position).ThenBy(e => e.Delta).ToList();

        int depth = 0;
        long lastPos = start;

        foreach (var (position, delta) in events)
        {
            if (position > lastPos)
            {
                yield return (lastPos, depth);
                lastPos = position;
            }
            depth += delta;
        }

        if (lastPos < end)
            yield return (lastPos, depth);
    }

    /// <summary>
    /// Extracts the sequence of a BED record's half-open interval from a reference, as bedtools <c>getfasta -s</c>
    /// does: on the <c>-</c> strand the interval is reverse-complemented with the canonical IUPAC complement
    /// (<see cref="SequenceExtensions.GetComplementBase(char)"/>), keeping each base's case (soft-masked lower case
    /// stays lower case) and passing N and other IUPAC codes through their complement.
    /// </summary>
    public static string ExtractSequence(BedRecord record, string referenceSequence)
    {
        if (string.IsNullOrEmpty(referenceSequence))
            return "";

        long start = Math.Max(0, record.ChromStart);
        long end = Math.Min(referenceSequence.Length, record.ChromEnd);

        if (start >= end)
            return "";

        // 0 <= start < end <= reference length here, so both fit an int.
        var sequence = referenceSequence[(int)start..(int)end];

        if (record.Strand == '-')
            return SequenceExtensions.ReverseComplementKeepingCase(sequence);

        return sequence;
    }

    #endregion
}

