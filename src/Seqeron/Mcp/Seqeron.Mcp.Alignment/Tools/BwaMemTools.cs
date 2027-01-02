using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Mcp.Alignment.Tools;

/// <summary>One SAM record of <c>bwa_mem</c>.</summary>
/// <param name="ReadIndex">0-based index of the read (or read pair) in the input.</param>
/// <param name="Mate">0 for single-end (also a single read with smartPairing), else 1 or 2.</param>
/// <param name="Sam">The complete SAM line.</param>
public record BwaMemRecordDto(int ReadIndex, int Mate, int Flag, string ReferenceName, long Position, int Mapq, string Cigar, string MateReferenceName, long MatePosition, long TemplateLength,
    string Sequence, string Quality, int? EditDistance, string? MismatchString, int? AlignmentScore, int? SuboptimalScore, string Sam);

/// <summary>The insert-size distribution of one orientation in one batch.</summary>
public record BwaMemInsertSizeDto(int Batch, string Orientation, bool Failed, int Low, int High, double Mean, double StandardDeviation);

/// <summary>Result of <c>bwa_mem</c>: SAM header lines, records and (paired-end) the insert-size distributions.</summary>
public record BwaMemResult(string[] Header, BwaMemRecordDto[] Records, BwaMemInsertSizeDto[]? InsertSizes);

public partial class AlignmentTools
{
    [McpServerTool(Name = "bwa_mem", Title = "Reads — BWA-MEM (bwa 0.7.17 mem), single and paired end SAM", ReadOnly = true)]
    [Description("Aligns reads to reference sequences as `bwa mem` 0.7.17 does (one thread) and returns SAM records: FLAG, position, MAPQ, CIGAR, NM, MD, AS, XS, SA, XA, pa, XR, supplementary and secondary records; give reads2 for paired-end mode (insert-size estimate mem_pestat, mate rescue mem_matesw, pairing mem_pair, pair MAPQ and flags, MC, TLEN), or smartPairing (-p) for one interleaved read list. ALT contigs (altContigs or altFile, -j), header lines (-H, -R), reference comments (-V) and the files written by `bwa index` (indexPrefix) are supported. readType selects the -x presets pacbio, ont2d or intractg. Every record line was compared unchanged with the real binary on the frozen corpora. Reference and reads can be given inline or as files (referenceFasta, readsFile, reads2File: FASTA or FASTQ, plain or gzip). The header ends with the @PG line of bwa (CL only when commandLine is given). Without indexPrefix the index is built in memory on every call: intended for references up to a few megabases.")]
    public static BwaMemResult BwaMem(
        [Description("Reference names (SN), one per sequence; [] with indexPrefix.")] string[] referenceNames,
        [Description("Reference sequences; [] with indexPrefix.")] string[] referenceSequences,
        [Description("Reads (mate 1 when reads2 is given); omit with readsFile.")] string[]? reads = null,
        [Description("Mate 2 of each read (paired-end mode); omit for single-end.")] string[]? reads2 = null,
        [Description("Read names (a trailing /digit is removed); default read1, read2, ...")] string[]? readNames = null,
        [Description("Phred+33 qualities of the reads; omit for FASTA input (QUAL *).")] string[]? qualities = null,
        [Description("Phred+33 qualities of reads2.")] string[]? qualities2 = null,
        [Description("-x read type: omit, 'pacbio', 'ont2d' or 'intractg'.")] string? readType = null,
        [Description("-A match score (1-127). Without readType it also scales every one of -B -T -O -E -d -L -U that is not given; with readType the preset values stay. Default 1.")] int matchScore = 1,
        [Description("-a: also output secondary alignments as records.")] bool allAlignments = false,
        [Description("-Y: soft clipping for supplementary alignments (default hard clipping).")] bool softClipSupplementary = false,
        [Description("-M: mark shorter split hits as secondary.")] bool markSplitAsSecondary = false,
        [Description("-5: the split alignment with the smallest read coordinate is primary.")] bool primaryIsLeftmost = false,
        [Description("-S: skip mate rescue.")] bool noRescue = false,
        [Description("-P: skip pairing.")] bool noPairing = false,
        [Description("-T minimum score to output (omit for 30 times the match score; 30 with readType).")] int? minScore = null,
        [Description("-I mean insert size (FR); omit to estimate it from the reads.")] double? insertMean = null,
        [Description("-I standard deviation (10 % of the mean if omitted).")] double? insertStandardDeviation = null,
        [Description("-K bases per batch for the insert-size estimate (default 10000000).")] long batchBases = 10_000_000,
        [Description("-R read group header line, e.g. '@RG\\tID:x'.")] string? readGroupLine = null,
        [Description("Prefix of an index written by `bwa index` (reads PREFIX.bwt .sa .pac .ann .amb .alt on the server); replaces referenceNames / referenceSequences.")] string? indexPrefix = null,
        [Description("Names of the ALT contigs (in-memory index only).")] string[]? altContigs = null,
        [Description("Content of a bwa .alt file (SAM of the ALT contigs; in-memory index only).")] string? altFile = null,
        [Description("-j: treat ALT contigs as part of the primary assembly (ignore .alt / altContigs).")] bool ignoreAlt = false,
        [Description("-p smart pairing: adjacent reads with the same name in `reads` are pairs, the others single-end; needs readNames.")] bool smartPairing = false,
        [Description("-H header lines to insert, each starting with '@'; @SQ lines here replace the @SQ lines of the index.")] string[]? headerLines = null,
        [Description("-V: the reference FASTA header comment in the XR tag.")] bool referenceCommentTag = false,
        [Description("FASTA header comment of each reference sequence (in-memory index only; an index on disk has its own).")] string[]? referenceComments = null,
        [Description("-C: append the read comment to every record.")] bool appendComment = false,
        [Description("Read comments (text after the read name), for appendComment.")] string[]? comments = null,
        [Description("Comments of reads2.")] string[]? comments2 = null,
        [Description("-h INT: output all near-best hits in XA when there are at most this many (default 5).")] int? maxXaHits = null,
        [Description("-h INT,INT second value: the limit when the hits include an ALT contig (default 200; maxXaHits if that is given).")] int? maxXaHitsAlt = null,
        [Description("FASTA file of the reference on the server (plain or gzip); replaces referenceNames / referenceSequences / referenceComments.")] string? referenceFasta = null,
        [Description("FASTA or FASTQ file of the reads on the server (plain or gzip); replaces reads, readNames, qualities and comments.")] string? readsFile = null,
        [Description("FASTA or FASTQ file of mate 2; replaces reads2, qualities2 and comments2.")] string? reads2File = null,
        [Description("The CL field of the @PG header line, e.g. 'bwa mem ref.fa reads.fq'; omit for no CL field.")] string? commandLine = null,
        [Description("-k minimum seed length (default 19; presets 17 / 14).")] int? minSeedLength = null,
        [Description("-w band width (default 100).")] int? bandWidth = null,
        [Description("-d off-diagonal X-dropoff (default 100).")] int? zDropoff = null,
        [Description("-r re-seed inside seeds longer than minSeedLength * reseedFactor (default 1.5; pacbio / ont2d 10).")] double? reseedFactor = null,
        [Description("-y seed occurrence limit of the third seeding round (default 20; 0 disables it).")] long? maxMemIntv = null,
        [Description("-c skip seeds with more occurrences than this (default 500).")] int? maxSeedOccurrences = null,
        [Description("-G maximal gap between chained seeds (default 10000).")] int? maxChainGap = null,
        [Description("-D drop chains shorter than this fraction of the longest overlapping chain (default 0.5).")] double? chainDropRatio = null,
        [Description("-W discard a chain with fewer seeded bases than this (default 0; pacbio 40, ont2d 20).")] int? minChainWeight = null,
        [Description("-m at most this many rounds of mate rescue per read (default 50; paired-end only).")] int? maxMateRescues = null,
        [Description("-B mismatch penalty, 0-127 (default 4 times matchScore).")] int? mismatchPenalty = null,
        [Description("-O gap open penalty of deletions and, unless gapOpenInsertion is given, insertions (default 6 times matchScore).")] int? gapOpen = null,
        [Description("-O second value: gap open penalty of insertions (default gapOpen).")] int? gapOpenInsertion = null,
        [Description("-E gap extension penalty (at least 1) of deletions and, unless gapExtensionInsertion is given, insertions (default 1 times matchScore).")] int? gapExtension = null,
        [Description("-E second value: gap extension penalty of insertions (default gapExtension).")] int? gapExtensionInsertion = null,
        [Description("-L clipping penalty of the 5' end and, unless clipPenalty3 is given, the 3' end (default 5 times matchScore).")] int? clipPenalty = null,
        [Description("-L second value: clipping penalty of the 3' end (default clipPenalty).")] int? clipPenalty3 = null,
        [Description("-U penalty for an unpaired read pair (default 17 times matchScore; paired-end only).")] int? unpairedPenalty = null,
        [Description("-q: keep the mapQ of supplementary alignments (default: capped at the primary's).")] bool keepSupplementaryMapq = false)
    {
        RequireItems(referenceNames);
        RequireItems(referenceSequences);
        RequireItems(reads);
        RequireItems(reads2);
        RequireItems(readNames);
        RequireItems(qualities);
        RequireItems(qualities2);
        RequireItems(altContigs);
        RequireItems(headerLines);
        RequireItems(referenceComments);
        RequireItems(comments);
        RequireItems(comments2);
        ReadBwaFile(readsFile, nameof(readsFile), ref reads, ref readNames, ref qualities, ref comments);
        string[]? names2 = null;
        ReadBwaFile(reads2File, nameof(reads2File), ref reads2, ref names2, ref qualities2, ref comments2);
        ArgumentNullException.ThrowIfNull(reads);
        if (reads.Any(string.IsNullOrEmpty) || (reads2?.Any(string.IsNullOrEmpty) ?? false))
            throw new ArgumentException("Reads must not be empty.", nameof(reads));
        CheckLength(reads2, reads.Length, nameof(reads2));
        CheckLength(readNames, reads.Length, nameof(readNames));
        CheckLength(qualities, reads.Length, nameof(qualities));
        CheckLength(qualities2, reads.Length, nameof(qualities2));
        CheckLength(comments, reads.Length, nameof(comments));
        CheckLength(comments2, reads.Length, nameof(comments2));
        if (insertMean is null && insertStandardDeviation is not null)
            throw new ArgumentException("insertStandardDeviation needs insertMean.", nameof(insertStandardDeviation));
        if (smartPairing && reads2 is not null) throw new ArgumentException("smartPairing takes one interleaved read list; omit reads2.", nameof(reads2));
        if (smartPairing && readNames is null) throw new ArgumentException("smartPairing pairs reads by name; give readNames.", nameof(readNames));

        // bwa's matrix is int8 and its DP scores are int, so the scores are bounded
        CheckBwaRange(matchScore, 1, 127, nameof(matchScore));
        CheckBwaRange(mismatchPenalty, 0, 127, nameof(mismatchPenalty));
        CheckBwaRange(minSeedLength, 1, int.MaxValue, nameof(minSeedLength));
        CheckBwaRange(bandWidth, 0, 1_000_000, nameof(bandWidth));
        CheckBwaRange(zDropoff, 0, 1_000_000, nameof(zDropoff));
        CheckBwaRange(maxSeedOccurrences, 1, 1_000_000, nameof(maxSeedOccurrences));
        CheckBwaRange(maxChainGap, 0, 1_000_000, nameof(maxChainGap));
        CheckBwaRange(minChainWeight, 0, int.MaxValue, nameof(minChainWeight));
        CheckBwaRange(maxMateRescues, 0, 10_000, nameof(maxMateRescues));
        CheckBwaRange(gapOpen, 0, 10_000, nameof(gapOpen));
        CheckBwaRange(gapOpenInsertion, 0, 10_000, nameof(gapOpenInsertion));
        CheckBwaRange(gapExtension, 1, 10_000, nameof(gapExtension));
        CheckBwaRange(gapExtensionInsertion, 1, 10_000, nameof(gapExtensionInsertion));
        CheckBwaRange(clipPenalty, 0, 10_000, nameof(clipPenalty));
        CheckBwaRange(clipPenalty3, 0, 10_000, nameof(clipPenalty3));
        CheckBwaRange(unpairedPenalty, 0, 10_000, nameof(unpairedPenalty));
        if (maxMemIntv is < 0) throw new ArgumentOutOfRangeException(nameof(maxMemIntv), maxMemIntv, "maxMemIntv must not be negative.");
        if (reseedFactor is { } rf && !(rf > 0 && rf <= 1e6)) throw new ArgumentOutOfRangeException(nameof(reseedFactor), rf, "reseedFactor must be in (0, 1e6].");
        if (chainDropRatio is { } dr && !(dr >= 0 && dr <= 1e6)) throw new ArgumentOutOfRangeException(nameof(chainDropRatio), dr, "chainDropRatio must be in [0, 1e6].");

        // as fastmap.c: the -x preset and the -A scaling only touch the values that were not given
        var options = BwaMemOptions.ForReadType(readType);
        if (matchScore != 1) options = string.IsNullOrEmpty(readType) ? options.WithMatchScore(matchScore) : options with { MatchScore = matchScore };
        options = options with
        {
            MinOutputScore = minScore ?? options.MinOutputScore,
            MinSeedLength = minSeedLength ?? options.MinSeedLength,
            BandWidth = bandWidth ?? options.BandWidth,
            ZDrop = zDropoff ?? options.ZDrop,
            SplitFactor = (float?)reseedFactor ?? options.SplitFactor,
            MaxMemIntv = maxMemIntv ?? options.MaxMemIntv,
            MaxOcc = maxSeedOccurrences ?? options.MaxOcc,
            MaxChainGap = maxChainGap ?? options.MaxChainGap,
            DropRatio = (float?)chainDropRatio ?? options.DropRatio,
            MinChainWeight = minChainWeight ?? options.MinChainWeight,
            MaxMateRescues = maxMateRescues ?? options.MaxMateRescues,
            MismatchPenalty = mismatchPenalty ?? options.MismatchPenalty,
            GapOpenDeletion = gapOpen ?? options.GapOpenDeletion,
            GapOpenInsertion = gapOpenInsertion ?? gapOpen ?? options.GapOpenInsertion,
            GapExtendDeletion = gapExtension ?? options.GapExtendDeletion,
            GapExtendInsertion = gapExtensionInsertion ?? gapExtension ?? options.GapExtendInsertion,
            ClipPenalty5 = clipPenalty ?? options.ClipPenalty5,
            ClipPenalty3 = clipPenalty3 ?? clipPenalty ?? options.ClipPenalty3,
            UnpairedPenalty = unpairedPenalty ?? options.UnpairedPenalty,
        };
        if (maxXaHits is { } xa) options = options with { MaxXaHits = xa, MaxXaHitsAlt = maxXaHitsAlt ?? xa };
        else if (maxXaHitsAlt is { } xaAlt) options = options with { MaxXaHitsAlt = xaAlt };
        var sam = new BwaMemSamOptions
        {
            AllAlignments = allAlignments,
            SoftClipSupplementary = softClipSupplementary,
            MarkSplitAsSecondary = markSplitAsSecondary,
            PrimaryIsLeftmost = primaryIsLeftmost,
            NoRescue = noRescue,
            NoPairing = noPairing,
            ReadGroupLine = readGroupLine,
            BatchBases = batchBases,
            InsertSize = insertMean is { } mean ? new BwaMemInsertSize(mean, insertStandardDeviation) : null,
            HeaderLines = headerLines,
            ReferenceCommentTag = referenceCommentTag,
            AppendComment = appendComment,
            CommandLine = commandLine,
            KeepSupplementaryMapq = keepSupplementaryMapq,
        };
        var index = BuildBwaIndex(referenceNames, referenceSequences, indexPrefix, altContigs, altFile, ignoreAlt, referenceComments, referenceFasta);
        BwaMemRead Read(string[] seqs, string[]? quals, string[]? notes, int i) => new(readNames?[i] ?? $"read{i + 1}", seqs[i], quals?[i], notes?[i]);
        var records = new List<BwaMemRecordDto>();
        BwaMemInsertSizeDto[]? inserts = null;
        if (smartPairing)
        {
            var result = index.AlignSmartPairing(reads.Select((_, i) => Read(reads, qualities, comments, i)).ToList(), options, sam);
            var mate = 0;
            for (int i = 0; i < result.Reads.Count; i++)
            {
                mate = result.Paired[i] ? mate % 2 + 1 : 0;
                records.AddRange(result.Reads[i].Select(r => ToDto(i, mate, r)));
            }

            inserts = ToDtos(result.BatchStatistics);
        }
        else if (reads2 is null)
        {
            var result = index.AlignSingleEnd(reads.Select((_, i) => Read(reads, qualities, comments, i)).ToList(), options, sam);
            for (int i = 0; i < result.Count; i++) records.AddRange(result[i].Select(r => ToDto(i, 0, r)));
        }
        else
        {
            var result = index.AlignPairedEnd(reads.Select((_, i) => (Read(reads, qualities, comments, i), Read(reads2, qualities2, comments2, i))).ToList(), options, sam);
            for (int i = 0; i < result.Pairs.Count; i++)
            {
                records.AddRange(result.Pairs[i].First.Select(r => ToDto(i, 1, r)));
                records.AddRange(result.Pairs[i].Second.Select(r => ToDto(i, 2, r)));
            }

            inserts = ToDtos(result.BatchStatistics);
        }

        return new BwaMemResult(index.SamHeader(sam).ToArray(), records.ToArray(), inserts);
    }

    /// <summary>Replaces the inline read arrays by the content of a FASTA / FASTQ file.</summary>
    private static void ReadBwaFile(string? path, string parameter, ref string[]? reads, ref string[]? names, ref string[]? qualities, ref string[]? comments)
    {
        if (string.IsNullOrEmpty(path)) return;
        if (reads is not null || names is not null || qualities is not null || comments is not null)
            throw new ArgumentException($"{parameter} replaces the inline reads, names, qualities and comments.", parameter);
        var records = BwaMemIndex.ReadReads(path);
        reads = records.Select(r => r.Sequence).ToArray();
        names = records.Select(r => r.Name).ToArray();
        qualities = records.Any(r => r.Quality is null) ? null : records.Select(r => r.Quality!).ToArray();
        comments = records.Select(r => r.Comment ?? "").ToArray();
    }

    private static BwaMemIndex BuildBwaIndex(string[]? names, string[]? sequences, string? indexPrefix, string[]? altContigs, string? altFile, bool ignoreAlt, string[]? referenceComments,
        string? referenceFasta = null)
    {
        if (!string.IsNullOrEmpty(indexPrefix))
        {
            if (names is { Length: > 0 } || sequences is { Length: > 0 } || altContigs is not null || altFile is not null || referenceComments is not null || referenceFasta is not null)
                throw new ArgumentException("indexPrefix replaces referenceNames, referenceSequences, referenceComments, referenceFasta, altContigs and altFile.", nameof(indexPrefix));
            return BwaMemIndex.Load(indexPrefix, ignoreAlt);
        }

        if (!string.IsNullOrEmpty(referenceFasta))
        {
            if (names is { Length: > 0 } || sequences is { Length: > 0 } || referenceComments is not null)
                throw new ArgumentException("referenceFasta replaces referenceNames, referenceSequences and referenceComments.", nameof(referenceFasta));
            IEnumerable<string>? fileAlt = null;
            if (!ignoreAlt && (altContigs is not null || altFile is not null))
                fileAlt = (altContigs ?? Array.Empty<string>()).Concat(altFile is null ? Array.Empty<string>() : BwaMemIndex.ParseAltFile(altFile));
            return BwaMemIndex.FromFasta(referenceFasta, fileAlt);
        }

        ArgumentNullException.ThrowIfNull(names);
        ArgumentNullException.ThrowIfNull(sequences);
        CheckLength(referenceComments, names.Length, nameof(referenceComments));
        IEnumerable<string>? alt = null;
        if (!ignoreAlt && (altContigs is not null || altFile is not null))
            alt = (altContigs ?? Array.Empty<string>()).Concat(altFile is null ? Array.Empty<string>() : BwaMemIndex.ParseAltFile(altFile));
        return new BwaMemIndex(names, sequences, referenceComments, alt);
    }

    private static BwaMemInsertSizeDto[] ToDtos(IReadOnlyList<IReadOnlyList<BwaMemInsertSizeStats>> batches) =>
        batches.SelectMany((batch, b) => batch.Select(s => new BwaMemInsertSizeDto(b, s.Orientation, s.Failed, s.Low, s.High, s.Mean, s.StandardDeviation))).ToArray();

    private static void CheckBwaRange(int? value, int min, int max, string name)
    {
        if (value is { } v && (v < min || v > max))
            throw new ArgumentOutOfRangeException(name, v, $"{name} must be between {min} and {max}.");
    }

    private static void CheckLength(string[]? values, int expected, string name)
    {
        if (values is not null && values.Length != expected)
            throw new ArgumentException($"{name} must have one entry per read.", name);
    }

    private static BwaMemRecordDto ToDto(int readIndex, int mate, BwaMemSamRecord r) =>
        new(readIndex, mate, r.Flag, r.ReferenceName, r.Position, r.MapQ, r.Cigar, r.MateReferenceName, r.MatePosition, r.TemplateLength, r.Sequence, r.Quality,
            r.EditDistance, r.MismatchString, r.AlignmentScore, r.SuboptimalScore, r.ToSamLine());
}
