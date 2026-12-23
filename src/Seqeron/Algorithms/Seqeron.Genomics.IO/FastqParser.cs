using System.Text;
using Seqeron.Genomics.Core;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.IO;

/// <summary>
/// Parser for FASTQ format files containing sequences with quality scores.
/// Supports Phred+33 (Sanger/Illumina 1.8+), Phred+64 (Illumina 1.3-1.7) and, when requested explicitly,
/// Solexa+64 encodings.
/// </summary>
public static class FastqParser
{
    #region Records

    /// <summary>
    /// Statistics for a FASTQ file. Quality means and percentages are over all quality scores
    /// (Q20/Q30 inclusive, 0-100). <c>GcContent</c> is a fraction 0-1 of (G+C)/(A+C+G+T+U): N and other
    /// non-nucleotide symbols are excluded from the denominator (FastQC "%GC"; Biopython
    /// <c>gc_fraction(..., "remove")</c>).
    /// </summary>
    public readonly record struct FastqStatistics(
        int TotalReads,
        long TotalBases,
        double MeanReadLength,
        double MeanQuality,
        int MinReadLength,
        int MaxReadLength,
        double Q20Percentage,
        double Q30Percentage,
        double GcContent);

    #endregion

    #region Parsing Methods

    /// <summary>
    /// Parses FASTQ records from a file.
    /// </summary>
    /// <remarks>
    /// With <see cref="QualityEncoding.Auto"/> the Phred offset is detected once for the whole file
    /// (two streaming passes; see <see cref="Parse(TextReader, QualityEncoding)"/>). A pipe or FIFO is read once:
    /// its text is copied to a temporary file, deleted on close, for the two passes.
    /// </remarks>
    /// <exception cref="FormatException">Thrown (during enumeration) when a record is malformed.</exception>
    /// <exception cref="FileNotFoundException">The file does not exist (raised on enumeration).</exception>
    public static IEnumerable<FastqRecord> ParseFile(string filePath, QualityEncoding encoding = QualityEncoding.Auto)
    {
        var opened = CompressedTextInput.OpenDetected(filePath, out bool rereadable);
        // Auto needs two passes: a file is opened again; what can be read only once is spooled to a temporary file.
        using var input = encoding == QualityEncoding.Auto && !rereadable
            ? CompressedTextInput.Spool(opened)
            : opened;
        var actualEncoding = encoding;
        if (encoding == QualityEncoding.Auto)
        {
            using (var detectReader = rereadable
                       ? CompressedTextInput.OpenText(filePath)
                       : new StreamReader(input, leaveOpen: true))
            {
                actualEncoding = DetectFileEncoding(ReadRawRecords(detectReader));
            }

            if (!rereadable)
                input.Position = 0;
        }

        using var reader = new StreamReader(input);
        foreach (var raw in ReadRawRecords(reader))
            yield return CreateRecord(raw, actualEncoding);
    }

    /// <summary>
    /// Parses FASTQ records from text content.
    /// </summary>
    /// <remarks>
    /// With <see cref="QualityEncoding.Auto"/> the Phred offset is detected once for the whole content
    /// (see <see cref="Parse(TextReader, QualityEncoding)"/>).
    /// </remarks>
    /// <exception cref="FormatException">Thrown (during enumeration) when a record is malformed.</exception>
    public static IEnumerable<FastqRecord> Parse(string content, QualityEncoding encoding = QualityEncoding.Auto)
    {
        if (string.IsNullOrEmpty(content))
            yield break;

        var actualEncoding = encoding == QualityEncoding.Auto
            ? DetectFileEncoding(ReadRawRecords(new StringReader(content)))
            : encoding;

        foreach (var raw in ReadRawRecords(new StringReader(content)))
            yield return CreateRecord(raw, actualEncoding);
    }

    /// <summary>
    /// Parses FASTQ records from a TextReader, following the Sanger FASTQ definition (Cock et al., 2010,
    /// NAR 38:1767) as realised by Biopython's <c>FastqGeneralIterator</c>:
    /// <list type="bullet">
    /// <item>each record starts with an '@' title line (blank lines between records are skipped);</item>
    /// <item>sequence lines are read up to the '+' line; whitespace inside the sequence is rejected;</item>
    /// <item>the '+' line may repeat the title, and if it does it must be identical;</item>
    /// <item>quality lines are read by length (a quality line may itself begin with '@') and the quality
    /// string must have exactly as many symbols as the sequence has letters.</item>
    /// </list>
    /// With <see cref="QualityEncoding.Auto"/> the Phred offset is a property of the whole file (FastQC
    /// derives it from the lowest quality character over all reads): it is determined once with
    /// <see cref="QualityScoreAnalyzer.DetectEncoding(IEnumerable{string})"/> and applied to every record.
    /// Because a <see cref="TextReader"/> cannot be rewound, Auto mode buffers the raw records of this
    /// reader before yielding; pass an explicit encoding (or use <see cref="ParseFile"/>) to stream.
    /// </summary>
    /// <exception cref="FormatException">Thrown (during enumeration) when a record is malformed or a quality
    /// character is outside the range of the encoding.</exception>
    public static IEnumerable<FastqRecord> Parse(TextReader reader, QualityEncoding encoding = QualityEncoding.Auto)
    {
        ArgumentNullException.ThrowIfNull(reader);
        return ParseReader(reader, encoding);
    }

    private static IEnumerable<FastqRecord> ParseReader(TextReader reader, QualityEncoding encoding)
    {
        if (encoding != QualityEncoding.Auto)
        {
            foreach (var raw in ReadRawRecords(reader))
                yield return CreateRecord(raw, encoding);
            yield break;
        }

        var buffered = ReadRawRecords(reader).ToList();
        var detected = DetectFileEncoding(buffered);
        foreach (var raw in buffered)
            yield return CreateRecord(raw, detected);
    }

    private readonly record struct RawFastqRecord(string Title, string Sequence, string Quality);

    /// <summary>
    /// Line-oriented FASTQ state machine (port of Biopython <c>FastqGeneralIterator</c>, 1.88). Yields
    /// (title, sequence, quality) with line breaks removed; throws <see cref="FormatException"/> on the
    /// same malformations Biopython rejects.
    /// </summary>
    private static IEnumerable<RawFastqRecord> ReadRawRecords(TextReader reader)
    {
        string? line = reader.ReadLine();
        while (true)
        {
            while (line != null && string.IsNullOrWhiteSpace(line))
                line = reader.ReadLine();
            if (line == null)
                yield break;

            if (line[0] != '@')
                throw new FormatException(
                    $"Records in FASTQ files must start with the '@' character (found line: '{Abbreviate(line)}').");
            string title = line.Substring(1).Trim();

            var sequenceBuilder = new StringBuilder();
            while (true)
            {
                line = reader.ReadLine();
                if (line == null)
                    throw new FormatException(sequenceBuilder.Length > 0
                        ? $"End of file without quality information for FASTQ record '{title}'."
                        : $"Unexpected end of file in FASTQ record '{title}'.");
                if (line.Length > 0 && line[0] == '+')
                    break;
                sequenceBuilder.Append(line.TrimEnd());
            }

            string plusTitle = line.Substring(1).Trim();
            if (plusTitle.Length > 0 && plusTitle != title)
                throw new FormatException(
                    $"FASTQ sequence and quality captions differ ('@{title}' vs '+{plusTitle}').");

            string sequence = sequenceBuilder.ToString();
            foreach (char c in sequence)
            {
                if (char.IsWhiteSpace(c))
                    throw new FormatException($"Whitespace is not allowed in the sequence of FASTQ record '{title}'.");
            }

            // At least one line of quality data must follow the '+' line.
            line = reader.ReadLine();
            if (line == null)
                throw new FormatException($"Unexpected end of file in FASTQ record '{title}' (no quality line).");

            var qualityBuilder = new StringBuilder(sequence.Length);
            while (line != null)
            {
                // A line starting with '@' only begins the next record once the quality is complete;
                // before that it is quality data whose first symbol is '@' (Phred+33 Q31 / Phred+64 Q0).
                if (line.Length > 0 && line[0] == '@' && qualityBuilder.Length >= sequence.Length)
                    break;
                qualityBuilder.Append(line.TrimEnd());
                line = reader.ReadLine();
            }

            string quality = qualityBuilder.ToString();
            if (quality.Length != sequence.Length)
                throw new FormatException(
                    $"Lengths of sequence and quality values differ for FASTQ record '{title}' " +
                    $"({sequence.Length} and {quality.Length}).");

            yield return new RawFastqRecord(title, sequence, quality);
        }
    }

    private static string Abbreviate(string line) => line.Length <= 40 ? line : line[..40] + "...";

    private static QualityEncoding DetectFileEncoding(IEnumerable<RawFastqRecord> records)
        => QualityScoreAnalyzer.DetectEncoding(records.Select(r => r.Quality)).Encoding;

    private static FastqRecord CreateRecord(RawFastqRecord raw, QualityEncoding encoding)
    {
        var (id, description) = SequenceFormatHelper.SplitTitle(raw.Title);
        IReadOnlyList<int> scores;
        try
        {
            scores = DecodeQualityScores(raw.Quality, encoding);
        }
        catch (ArgumentOutOfRangeException ex)
        {
            throw new FormatException($"Invalid quality string in FASTQ record '{id}': {ex.Message}", ex);
        }
        return new FastqRecord(id, description ?? "", raw.Sequence, raw.Quality, scores);
    }

    #endregion

    #region Quality Encoding

    /// <summary>
    /// Detects the quality encoding of a single quality string. Delegates to the canonical
    /// <see cref="QualityScoreAnalyzer.DetectEncoding(string)"/>: a character below ASCII 64 proves
    /// Phred+33 regardless of its position; otherwise a character above ASCII 74 ('J' = Q41, the
    /// Illumina 1.8+ Phred+33 ceiling) infers Phred+64; a string confined to ASCII 64-74 is ambiguous
    /// and defaults to Phred+33 (guarded by <c>LimitationPolicy</c> "PARSE-FASTQ-001").
    /// For a whole file use <see cref="QualityScoreAnalyzer.DetectEncoding(IEnumerable{string})"/>,
    /// which is what <see cref="Parse(string, QualityEncoding)"/> does in Auto mode.
    /// </summary>
    public static QualityEncoding DetectEncoding(string qualityString)
    {
        if (string.IsNullOrEmpty(qualityString))
            return QualityEncoding.Phred33;

        return QualityScoreAnalyzer.DetectEncoding(qualityString);
    }

    /// <summary>
    /// Decodes a quality string to Phred scores (Q = ASCII - offset; offset 33 or 64; Solexa+64 scores are
    /// converted to rounded Phred scores). Delegates to the
    /// canonical <see cref="QualityScoreAnalyzer.ParseQualityString"/>. A null or empty string yields no
    /// scores. <see cref="QualityEncoding.Auto"/> is resolved per string.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">Thrown when a character decodes outside the valid
    /// Phred range of the encoding (0-93 for Phred+33, 0-62 for Phred+64; Cock et al., 2010) — the same
    /// characters Biopython rejects with <c>InvalidCharError</c>.</exception>
    public static IReadOnlyList<int> DecodeQualityScores(string qualityString, QualityEncoding encoding = QualityEncoding.Phred33)
    {
        if (string.IsNullOrEmpty(qualityString))
            return Array.Empty<int>();

        return QualityScoreAnalyzer.ParseQualityString(qualityString, encoding);
    }

    /// <summary>
    /// Encodes Phred scores to a quality string (char = Q + offset). Scores are first clamped to the
    /// representable range of the encoding (0-93 Phred+33, 0-62 Phred+64) — Biopython likewise truncates
    /// at 93 / 62 when writing (62 also for Solexa+64) — and then encoded by the canonical
    /// <see cref="QualityScoreAnalyzer.ToQualityString"/>. Auto encodes as Phred+33.
    /// </summary>
    public static string EncodeQualityScores(IEnumerable<int> scores, QualityEncoding encoding = QualityEncoding.Phred33)
    {
        ArgumentNullException.ThrowIfNull(scores);
        int maxScore = encoding is QualityEncoding.Phred64 or QualityEncoding.Solexa64
            ? MaxPhred64Score
            : MaxPhred33Score;
        var clamped = scores.Select(score => Math.Clamp(score, 0, maxScore)).ToArray();
        return QualityScoreAnalyzer.ToQualityString(clamped, encoding);
    }

    // Highest Phred score representable in each encoding (ASCII 126 '~' minus the offset; Cock et al., 2010).
    private const int MaxPhred33Score = QualitySequence.MaxSangerPhred;
    private const int MaxPhred64Score = 62;

    /// <summary>
    /// Converts a Phred score to an error probability, p = 10^(-Q/10). Delegates to the canonical
    /// <see cref="QualityScoreAnalyzer.PhredToErrorProbability"/>.
    /// </summary>
    public static double PhredToErrorProbability(int phredScore)
        => QualityScoreAnalyzer.PhredToErrorProbability(phredScore);

    /// <summary>
    /// Converts an error probability to a Phred score, Q = round(-10·log10(p)), capped at Q93 — the
    /// highest score representable in Sanger/Phred+33 FASTQ (ASCII 126 − 33). p = 0 maps to Q93, and any
    /// p small enough to exceed Q93 is capped there too, so the mapping stays monotone. Delegates to the
    /// canonical <see cref="QualitySequence.ErrorProbabilityToPhred"/>.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">Thrown when <paramref name="errorProbability"/> is
    /// NaN or outside [0, 1].</exception>
    public static int ErrorProbabilityToPhred(double errorProbability)
        => QualitySequence.ErrorProbabilityToPhred(errorProbability);

    #endregion

    #region Filtering and Trimming

    /// <summary>
    /// Filters records by minimum average quality.
    /// </summary>
    public static IEnumerable<FastqRecord> FilterByQuality(
        IEnumerable<FastqRecord> records,
        double minAverageQuality)
    {
        foreach (var record in records)
        {
            if (record.QualityScores.Count > 0)
            {
                double avgQuality = record.QualityScores.Average();
                if (avgQuality >= minAverageQuality)
                    yield return record;
            }
        }
    }

    /// <summary>
    /// Filters records by minimum length.
    /// </summary>
    public static IEnumerable<FastqRecord> FilterByLength(
        IEnumerable<FastqRecord> records,
        int minLength,
        int? maxLength = null)
    {
        foreach (var record in records)
        {
            if (record.Sequence.Length >= minLength &&
                (!maxLength.HasValue || record.Sequence.Length <= maxLength.Value))
            {
                yield return record;
            }
        }
    }

    /// <summary>
    /// Trims low quality bases from both ends (Trimmomatic LEADING:q + TRAILING:q; an 'N' base counts as
    /// quality 0).
    /// </summary>
    public static FastqRecord TrimByQuality(FastqRecord record, int minQuality = 20)
    {
        if (record.QualityScores.Count == 0)
            return record;

        var (start, end) = QualityScoreAnalyzer.FindQualityTrimBounds(
            record.Sequence, record.QualityScores, record.Sequence.Length, minQuality);

        if (start >= end)
        {
            // Entire sequence trimmed
            return new FastqRecord(record.Id, record.Description, "", "", Array.Empty<int>());
        }

        return Slice(record, start, end);
    }

    private static FastqRecord Slice(FastqRecord record, int start, int end) => new(
        record.Id,
        record.Description,
        record.Sequence[start..end],
        record.QualityString[start..end],
        record.QualityScores.Skip(start).Take(end - start).ToList());

    /// <summary>
    /// Removes a 3' adapter and everything after it, as cutadapt 5.2 does for a regular 3' adapter
    /// (<c>-a ADAPTER -e errorRate -O minOverlap</c>): error-tolerant semi-global alignment (mismatches and, unless
    /// <paramref name="indels"/> is <c>false</c>, insertions/deletions) with at most <c>errorRate × aligned adapter length</c>
    /// errors; IUPAC wildcards in the adapter (<c>N</c> matches any base and is not counted in the length); a full
    /// occurrence anywhere in the read, or an adapter prefix of at least <c>min(minOverlap, adapter length)</c> bases at the
    /// 3' end; the leftmost of the best matches is removed. Reads are compared case-insensitively and keep their case.
    /// cutadapt's k-mer pre-filter is applied too, so the result is that of the tool, not only of its aligner.
    /// </summary>
    /// <param name="record">The read.</param>
    /// <param name="adapter">Adapter sequence (IUPAC; <c>U</c> reads as <c>T</c>, <c>I</c> as <c>N</c>). Null or empty: no trimming.
    /// cutadapt's placement notation (<c>X</c>, <c>^</c>, <c>$</c>), 5' and linked adapters are offered by
    /// <c>SequenceAssembler.TrimAdapters</c> (Alignment).</param>
    /// <param name="minOverlap">cutadapt <c>-O</c>; at least 1 (cutadapt's own default is 3; this method's is 5).</param>
    /// <param name="errorRate">cutadapt <c>-e</c>, default 0.1; a value ≥ 1 is an absolute number of errors (more than the adapter length counts as the adapter length); 0 = exact matching.</param>
    /// <param name="indels">Allow insertions/deletions (cutadapt default); <c>false</c> = <c>--no-indels</c>.</param>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="minOverlap"/> &lt; 1, or <paramref name="errorRate"/> negative or NaN.</exception>
    /// <exception cref="ArgumentException">The adapter is not an IUPAC sequence or consists of <c>N</c> only, or the read is not ASCII.</exception>
    public static FastqRecord TrimAdapter(FastqRecord record, string adapter, int minOverlap = 5,
        double errorRate = 0.1, bool indels = true)
    {
        if (string.IsNullOrEmpty(adapter))
            return record;

        ArgumentOutOfRangeException.ThrowIfLessThan(minOverlap, 1);
        if (!(errorRate >= 0))
            throw new ArgumentOutOfRangeException(nameof(errorRate), errorRate, "The error rate must not be negative.");

        // cutadapt adapters.py SingleAdapter.__init__
        string reference = SequenceCase.ToUpperAscii(adapter).Replace('U', 'T').Replace('I', 'N');
        foreach (char c in reference)
        {
            if (!(IupacHelper.IsNucleotideCode(c) || c == 'X'))
                throw new ArgumentException($"Character '{c}' in adapter sequence '{adapter}' is not a valid IUPAC code.", nameof(adapter));
        }
        if (reference[0] == 'X' || reference[^1] == 'X')
            throw new ArgumentException("A leading or trailing X is cutadapt placement notation, not adapter sequence; use SequenceAssembler.TrimAdapters.", nameof(adapter));

        int nCount = reference.Count(c => c == 'N');
        if (nCount == reference.Length)
            throw new ArgumentException("Cannot have only N wildcards in the sequence.", nameof(adapter));
        // An alignment never needs more errors than the adapter is long, so a larger absolute count changes nothing
        // (and, unclamped, would size cutadapt's k-mer chunks and error band by the number given).
        double maxErrorRate = errorRate >= 1
            ? Math.Min(errorRate, reference.Length) / (reference.Length - nCount)
            : errorRate;
        int overlap = Math.Min(minOverlap, reference.Length);
        bool wildcards = reference.Any(c => c is not ('A' or 'C' or 'G' or 'T'));

        var filter = CutadaptKmerFilter.Create(reference, overlap, maxErrorRate, backAdapter: true, frontAdapter: false,
            internalMatch: true, refWildcards: wildcards, queryWildcards: false);
        if (filter is not null && !filter.KmersPresent(record.Sequence))
            return record;

        var aligner = new CutadaptAligner(reference, maxErrorRate, CutadaptAligner.Back, wildcards, wildcardQuery: false,
            indelCost: indels ? 1 : 100000, overlap);
        // (refStart, refStop, queryStart, queryStop, score, errors): the read is cut where the match starts.
        return aligner.Locate(record.Sequence) is { } match ? Slice(record, 0, match.Item3) : record;
    }

    #endregion

    #region Statistics

    /// <summary>
    /// Calculates statistics for FASTQ records.
    /// </summary>
    public static FastqStatistics CalculateStatistics(IEnumerable<FastqRecord> records)
    {
        int totalReads = 0;
        long totalBases = 0;
        long totalQuality = 0;
        long totalScores = 0;
        int minLength = int.MaxValue;
        int maxLength = 0;
        long q20Bases = 0;
        long q30Bases = 0;
        long gcCount = 0;
        long acgtCount = 0;

        foreach (var record in records)
        {
            totalReads++;
            totalBases += record.Sequence.Length;

            if (record.Sequence.Length < minLength)
                minLength = record.Sequence.Length;
            if (record.Sequence.Length > maxLength)
                maxLength = record.Sequence.Length;

            var scores = record.QualityScores;
            totalScores += scores.Count;
            foreach (var score in scores)
                totalQuality += score;
            q20Bases += QualityScoreAnalyzer.CountAtLeast(scores, QualityScoreAnalyzer.Q20Threshold);
            q30Bases += QualityScoreAnalyzer.CountAtLeast(scores, QualityScoreAnalyzer.Q30Threshold);

            var (gc, valid) = record.Sequence.AsSpan().CountGcAndValidNucleotides();
            gcCount += gc;
            acgtCount += valid;
        }

        if (totalReads == 0)
        {
            return new FastqStatistics(0, 0, 0, 0, 0, 0, 0, 0, 0);
        }

        return new FastqStatistics(
            totalReads,
            totalBases,
            (double)totalBases / totalReads,
            totalScores > 0 ? (double)totalQuality / totalScores : 0,
            minLength == int.MaxValue ? 0 : minLength,
            maxLength,
            totalScores > 0 ? 100.0 * q20Bases / totalScores : 0,
            totalScores > 0 ? 100.0 * q30Bases / totalScores : 0,
            acgtCount > 0 ? (double)gcCount / acgtCount : 0);
    }

    /// <summary>
    /// Calculates per-position mean and population standard deviation of the quality scores (1-based
    /// positions). For medians and percentiles use
    /// <see cref="QualityScoreAnalyzer.CalculatePerPositionQualityDistribution"/>.
    /// </summary>
    public static IReadOnlyList<(int Position, double MeanQuality, double StdDev)>
        CalculatePositionQuality(IEnumerable<FastqRecord> records)
    {
        var qualityByPosition = new List<List<int>>();

        foreach (var record in records)
            QualityScoreAnalyzer.AddByPosition(qualityByPosition, record.QualityScores);

        var result = new List<(int, double, double)>();
        for (int i = 0; i < qualityByPosition.Count; i++)
        {
            var scores = qualityByPosition[i].ConvertAll(q => (double)q);
            result.Add((i + 1, scores.Average(), Math.Sqrt(StatisticsHelper.PopulationVariance(scores))));
        }

        return result;
    }

    #endregion

    #region Writing

    /// <summary>
    /// Writes FASTQ records to a file.
    /// </summary>
    public static void WriteToFile(string filePath, IEnumerable<FastqRecord> records)
    {
        // UTF-8 without a byte-order mark: a BOM before the first '@' makes Biopython and cutadapt reject the file.
        using var writer = new StreamWriter(filePath, false, new UTF8Encoding(encoderShouldEmitUTF8Identifier: false));
        WriteToStream(writer, records);
    }

    /// <summary>
    /// Writes FASTQ records to a TextWriter.
    /// </summary>
    public static void WriteToStream(TextWriter writer, IEnumerable<FastqRecord> records)
    {
        foreach (var record in records)
        {
            foreach (var line in RecordLines(record))
                writer.WriteLine(line);
        }
    }

    /// <summary>
    /// Converts a FastqRecord to string format.
    /// </summary>
    public static string ToFastqString(FastqRecord record)
    {
        var sb = new StringBuilder();
        foreach (var line in RecordLines(record))
            sb.AppendLine(line);
        return sb.ToString();
    }

    // The four lines of one record; the single FASTQ layout of the IO writers.
    internal static IEnumerable<string> RecordLines(FastqRecord record)
    {
        yield return string.IsNullOrEmpty(record.Description)
            ? $"@{record.Id}"
            : $"@{record.Id} {record.Description}";
        yield return record.Sequence;
        yield return "+";
        yield return record.QualityString;
    }

    #endregion

    #region Paired-End Support

    /// <summary>
    /// Interleaves paired-end reads (R1, R2, R1, R2, …). Both inputs must hold the same number of records: as
    /// cutadapt/dnaio and BBTools do, unequal inputs are an error instead of being cut to the shorter one. The sequence is
    /// lazy, so the exception is raised when the enumeration reaches the point where one input ends.
    /// </summary>
    /// <param name="read1">Forward reads.</param>
    /// <param name="read2">Reverse reads, in the same order.</param>
    /// <param name="checkNames">Also require every pair to have matching names (dnaio <c>SequenceRecord.is_mate</c>: equal
    /// ids, ignoring a final <c>1</c>/<c>2</c>/<c>3</c> when both ids end in one).</param>
    /// <exception cref="FormatException">The inputs have different record counts, or (with <paramref name="checkNames"/>) a
    /// pair's names do not match.</exception>
    public static IEnumerable<FastqRecord> InterleavePairedReads(
        IEnumerable<FastqRecord> read1,
        IEnumerable<FastqRecord> read2,
        bool checkNames = false)
    {
        using var enum1 = read1.GetEnumerator();
        using var enum2 = read2.GetEnumerator();

        while (true)
        {
            bool has1 = enum1.MoveNext();
            bool has2 = enum2.MoveNext();
            if (!has1 && !has2)
                yield break;
            if (has1 != has2)
            {
                throw new FormatException(
                    $"Reads are improperly paired. There are more reads in file {(has1 ? 1 : 2)} than in file {(has1 ? 2 : 1)}.");
            }

            if (checkNames)
                RequireMates(enum1.Current, enum2.Current);

            yield return enum1.Current;
            yield return enum2.Current;
        }
    }

    /// <summary>
    /// Splits interleaved paired-end reads (R1, R2, R1, R2, …). An odd number of records is an error (cutadapt/dnaio
    /// "Interleaved input file incomplete"), not a silently unpaired last read.
    /// </summary>
    /// <param name="interleaved">Interleaved reads.</param>
    /// <param name="checkNames">Also require every pair to have matching names (see <see cref="InterleavePairedReads"/>).</param>
    /// <exception cref="FormatException">The last record has no partner, or (with <paramref name="checkNames"/>) a pair's
    /// names do not match.</exception>
    public static (IReadOnlyList<FastqRecord> Read1, IReadOnlyList<FastqRecord> Read2)
        SplitInterleavedReads(IEnumerable<FastqRecord> interleaved, bool checkNames = false)
    {
        var read1 = new List<FastqRecord>();
        var read2 = new List<FastqRecord>();

        foreach (var record in interleaved)
        {
            if (read1.Count == read2.Count)
            {
                read1.Add(record);
                continue;
            }

            if (checkNames)
                RequireMates(read1[^1], record);
            read2.Add(record);
        }

        if (read1.Count != read2.Count)
        {
            throw new FormatException(
                $"Interleaved input file incomplete: Last record '{read1[^1].Id}' has no partner.");
        }

        return (read1, read2);
    }

    // dnaio record_names_match: the id is the name up to the first whitespace; a final 1/2/3 on both ids is ignored.
    private static void RequireMates(FastqRecord first, FastqRecord second)
    {
        ReadOnlySpan<char> a = first.Id, b = second.Id;
        if (a.Length > 0 && b.Length > 0 && a[^1] is '1' or '2' or '3' && b[^1] is '1' or '2' or '3')
        {
            a = a[..^1];
            b = b[..^1];
        }

        if (!a.SequenceEqual(b))
        {
            throw new FormatException(
                $"Reads are improperly paired. Read name '{first.Id}' does not match '{second.Id}'.");
        }
    }

    #endregion
}

