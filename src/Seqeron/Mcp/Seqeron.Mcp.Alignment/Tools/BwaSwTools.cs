using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Mcp.Alignment.Tools;

/// <summary>Result of <c>bwa_bwasw</c>: SAM header lines and records.</summary>
public record BwaSwResult(string[] Header, BwaMemRecordDto[] Records);

public partial class AlignmentTools
{
    [McpServerTool(Name = "bwa_bwasw", Title = "Reads — BWA-SW (bwa 0.7.17 bwasw), long reads and contigs, SAM", ReadOnly = true)]
    [Description("Aligns long reads or contigs to reference sequences as `bwa bwasw` 0.7.17 does (one thread) and returns SAM records: FLAG, position, MAPQ, CIGAR, AS, XS, XF, XE, NM, XN, XT, split (chimeric) hits; give reads2 for paired-end mode (insert-size estimate, Smith-Waterman mate rescue). Every record line was compared unchanged with the real binary. Reference and reads can be given inline or as files (referenceFasta, readsFile, reads2File: FASTA or FASTQ, plain or gzip). The header has no @PG line, as bwa bwasw writes none. Without indexPrefix the index is built in memory on every call: intended for references up to a few megabases.")]
    public static BwaSwResult BwaSw(
        [Description("Reference names (SN), one per sequence; [] with indexPrefix.")] string[] referenceNames,
        [Description("Reference sequences; [] with indexPrefix.")] string[] referenceSequences,
        [Description("Reads (mate 1 when reads2 is given); omit with readsFile.")] string[]? reads = null,
        [Description("Mate 2 of each read (paired-end mode); omit for single-end.")] string[]? reads2 = null,
        [Description("Read names (a trailing /digit is removed); default read1, read2, ...")] string[]? readNames = null,
        [Description("Phred+33 qualities of the reads; omit for FASTA input (QUAL *).")] string[]? qualities = null,
        [Description("Phred+33 qualities of reads2.")] string[]? qualities2 = null,
        [Description("Prefix of an index written by `bwa index` (reads PREFIX.bwt .sa .pac .ann .amb on the server); replaces referenceNames / referenceSequences.")] string? indexPrefix = null,
        [Description("-a score of a match.")] int matchScore = 1,
        [Description("-b mismatch penalty.")] int mismatchPenalty = 3,
        [Description("-q gap open penalty.")] int gapOpen = 5,
        [Description("-r gap extension penalty.")] int gapExtension = 2,
        [Description("-T score threshold divided by the match score.")] int minScore = 30,
        [Description("-w band width.")] int bandWidth = 50,
        [Description("-m mask level of overlapping hits on the read.")] double maskLevel = 0.5,
        [Description("-c coefficient of the length-dependent threshold c * ln(read length).")] double coefficient = 5.5,
        [Description("-z Z-best.")] int zBest = 1,
        [Description("-s maximum seeding interval size.")] int maxSeedInterval = 3,
        [Description("-N number of seeds that skips the reverse alignment (twice this is the chaining threshold).")] int seedsToSkipReverse = 5,
        [Description("-G maximum gap during chaining.")] int maxChainGap = 10000,
        [Description("-I pairs with an insert of this size or more are not used to infer the insert-size distribution.")] int maxInsert = 20000,
        [Description("-M: flag 0x100 on every hit of a read after the first.")] bool markSecondary = false,
        [Description("-H: hard clipping instead of soft clipping.")] bool hardClip = false,
        [Description("-S: no Smith-Waterman mate rescue (paired-end).")] bool skipMateRescue = false,
        [Description("-C: append a read comment of the form XX:t:value to the record.")] bool appendComment = false,
        [Description("Read comments (text after the read name), for appendComment.")] string[]? comments = null,
        [Description("Comments of reads2.")] string[]? comments2 = null,
        [Description("FASTA file of the reference on the server (plain or gzip); replaces referenceNames / referenceSequences.")] string? referenceFasta = null,
        [Description("FASTA or FASTQ file of the reads on the server (plain or gzip); replaces reads, readNames, qualities and comments.")] string? readsFile = null,
        [Description("FASTA or FASTQ file of mate 2; replaces reads2, qualities2 and comments2.")] string? reads2File = null)
    {
        RequireItems(referenceNames);
        RequireItems(referenceSequences);
        RequireItems(reads);
        RequireItems(reads2);
        RequireItems(readNames);
        RequireItems(qualities);
        RequireItems(qualities2);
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
        var options = new BwaSwOptions
        {
            MatchScore = matchScore,
            MismatchPenalty = mismatchPenalty,
            GapOpen = gapOpen,
            GapExtension = gapExtension,
            MinScore = minScore,
            BandWidth = bandWidth,
            MaskLevel = (float)maskLevel,
            Coefficient = (float)coefficient,
            ZBest = zBest,
            MaxSeedInterval = maxSeedInterval,
            SeedsToSkipReverse = seedsToSkipReverse,
            MaxChainGap = maxChainGap,
            MaxInsert = maxInsert,
            MarkSecondary = markSecondary,
            HardClip = hardClip,
            SkipMateRescue = skipMateRescue,
            CopyComment = appendComment,
        };
        var index = BuildBwaIndex(referenceNames, referenceSequences, indexPrefix, null, null, false, null, referenceFasta);
        BwaMemRead Read(string[] seqs, string[]? quals, string[]? notes, int i) => new(readNames?[i] ?? $"read{i + 1}", seqs[i], quals?[i], notes?[i]);
        var records = new List<BwaMemRecordDto>();
        if (reads2 is null)
        {
            var result = index.AlignBwaSw(reads.Select((_, i) => Read(reads, qualities, comments, i)).ToList(), options);
            for (int i = 0; i < result.Count; i++) records.AddRange(result[i].Select(r => ToDto(i, 0, r)));
        }
        else
        {
            var result = index.AlignBwaSwPaired(reads.Select((_, i) => (Read(reads, qualities, comments, i), Read(reads2, qualities2, comments2, i))).ToList(), options);
            for (int i = 0; i < result.Count; i++) records.AddRange(result[i].Select(r => ToDto(i / 2, i % 2 + 1, r)));
        }

        return new BwaSwResult(index.BwaSwHeader().ToArray(), records.ToArray());
    }
}
