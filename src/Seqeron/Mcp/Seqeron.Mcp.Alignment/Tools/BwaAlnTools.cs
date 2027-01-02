using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Mcp.Alignment.Tools;

/// <summary>Result of <c>bwa_aln</c>: SAM header lines, records and (paired-end) the insert-size estimate of every batch.</summary>
public record BwaAlnToolResult(string[] Header, BwaMemRecordDto[] Records, BwaSampeInsertSize[]? InsertSizes);

/// <summary>Result of <c>bwa_index</c>: the files written and the size of the reference.</summary>
public record BwaIndexResult(string[] Files, int Sequences, long Length);

public partial class AlignmentTools
{
    [McpServerTool(Name = "bwa_index", Title = "Reads — bwa index (bwa 0.7.17): write .amb .ann .bwt .pac .sa", ReadOnly = false)]
    [Description("Builds the index of `bwa index` 0.7.17 and writes PREFIX.amb, .ann, .bwt, .pac and .sa on the server, byte for byte as the program does (existing files are overwritten). The reference is referenceFasta or referenceNames / referenceSequences. The index is built in memory: intended for references up to a few hundred megabases at most.")]
    public static BwaIndexResult BwaIndex(
        [Description("Index prefix to write (bwa index -p).")] string prefix,
        [Description("FASTA file of the reference on the server (plain or gzip); omit with inline sequences.")] string? referenceFasta = null,
        [Description("Reference names, one per sequence.")] string[]? referenceNames = null,
        [Description("Reference sequences.")] string[]? referenceSequences = null,
        [Description("FASTA header comment of each sequence (inline sequences only).")] string[]? referenceComments = null)
    {
        RequireItems(referenceNames);
        RequireItems(referenceSequences);
        RequireItems(referenceComments);
        ArgumentException.ThrowIfNullOrEmpty(prefix);
        var index = BuildBwaIndex(referenceNames, referenceSequences, null, null, null, false, referenceComments, referenceFasta);
        index.Save(prefix);
        return new BwaIndexResult(new[] { "amb", "ann", "bwt", "pac", "sa" }.Select(e => $"{prefix}.{e}").ToArray(), index.ReferenceCount, index.ForwardLength);
    }

    [McpServerTool(Name = "bwa_aln", Title = "Reads — BWA-backtrack (bwa 0.7.17 aln + samse / sampe), SAM", ReadOnly = true)]
    [Description("Aligns short reads as `bwa aln` followed by `bwa samse` (single end) or `bwa sampe` (give reads2 or reads2File) of bwa 0.7.17 does, and returns SAM records with the fields XT NM XN SM AM X0 X1 XM XO XG MD XA (and RG BC XC), the @SQ / @RG / @PG header and, paired-end, the insert-size estimate. Every line was compared unchanged with the real binary. Without indexPrefix the index is built in memory on every call: intended for references up to a few megabases.")]
    public static BwaAlnToolResult BwaAln(
        [Description("Reference names (SN), one per sequence; [] with indexPrefix or referenceFasta.")] string[] referenceNames,
        [Description("Reference sequences; [] with indexPrefix or referenceFasta.")] string[] referenceSequences,
        [Description("Reads (mate 1 when reads2 is given); omit with readsFile or bamFile.")] string[]? reads = null,
        [Description("Mate 2 of each read (runs sampe); omit for single-end.")] string[]? reads2 = null,
        [Description("Read names (a trailing /1 or /2 is removed); default read1, read2, ...")] string[]? readNames = null,
        [Description("Phred+33 qualities of the reads; omit for FASTA input (QUAL *).")] string[]? qualities = null,
        [Description("Phred+33 qualities of reads2.")] string[]? qualities2 = null,
        [Description("Prefix of an index written by `bwa index` / bwa_index; replaces the reference.")] string? indexPrefix = null,
        [Description("FASTA file of the reference on the server (plain or gzip).")] string? referenceFasta = null,
        [Description("FASTA or FASTQ file of the reads (plain or gzip).")] string? readsFile = null,
        [Description("FASTA or FASTQ file of mate 2.")] string? reads2File = null,
        [Description("-b: BAM file of the reads.")] string? bamFile = null,
        [Description("-b -1 -2: take the first and second reads of the pairs of bamFile and run sampe (default: all reads, single-end).")] bool bamPaired = false,
        [Description("aln -n INT: maximum differences; omit to derive it from the read length and missingProbability.")] int? maxDifferences = null,
        [Description("aln -n FLOAT: missing probability under a 0.02 error rate.")] double missingProbability = 0.04,
        [Description("aln -o: maximum gap opens.")] int maxGapOpens = 1,
        [Description("aln -e: maximum gap extensions (-1 = k-difference mode).")] int maxGapExtensions = -1,
        [Description("aln -i: no indel within this many bases of the ends.")] int indelEndSkip = 5,
        [Description("aln -d: maximum occurrences for extending a long deletion.")] int maxDeletionOccurrences = 10,
        [Description("aln -l: seed length.")] int seedLength = 32,
        [Description("aln -k: maximum differences in the seed.")] int maxSeedDifferences = 2,
        [Description("aln -m: maximum queue entries.")] int maxEntries = 2000000,
        [Description("aln -M: mismatch penalty.")] int mismatchPenalty = 3,
        [Description("aln -O: gap open penalty.")] int gapOpenPenalty = 11,
        [Description("aln -E: gap extension penalty.")] int gapExtensionPenalty = 4,
        [Description("aln -R: stop when there are more equally best hits than this (default 30).")] int? maxTop2 = null,
        [Description("aln -q: quality threshold for read trimming.")] int trimQuality = 0,
        [Description("aln -L: log-scaled gap penalty for long deletions.")] bool logGapPenalty = false,
        [Description("aln -N: non-iterative mode.")] bool nonIterative = false,
        [Description("aln -I: Illumina 1.3+ (Phred+64) qualities.")] bool illumina13Qualities = false,
        [Description("aln -Y: skip Casava-filtered reads (needs a read file).")] bool casavaFilter = false,
        [Description("aln -B: barcode length.")] int barcodeLength = 0,
        [Description("samse / sampe -n: maximum further hits listed in XA (default 3).")] int maxHits = 3,
        [Description("sampe -N: maximum XA hits for discordant pairs.")] int maxHitsDiscordant = 10,
        [Description("sampe -a: maximum insert size when it cannot be estimated.")] int maxInsertSize = 500,
        [Description("sampe -o: maximum occurrences of one end for pairing.")] int maxOccurrences = 100000,
        [Description("sampe -c: prior of the chimeric rate.")] double chimericPrior = 1e-5,
        [Description("sampe -s: no Smith-Waterman for the unmapped mate.")] bool noSmithWaterman = false,
        [Description("sampe -A: no insert-size estimate.")] bool noInsertSizeEstimate = false,
        [Description("samse / sampe -r: read group header line, e.g. '@RG\\tID:x'.")] string? readGroupLine = null,
        [Description("The CL field of the @PG header line; omit for no CL field.")] string? commandLine = null)
    {
        RequireItems(referenceNames);
        RequireItems(referenceSequences);
        RequireItems(reads);
        RequireItems(reads2);
        RequireItems(readNames);
        RequireItems(qualities);
        RequireItems(qualities2);
        var options = new BwaAlnOptions
        {
            MaxDifferences = maxDifferences,
            MissingProbability = missingProbability,
            MaxGapOpens = maxGapOpens,
            MaxGapExtensions = maxGapExtensions,
            IndelEndSkip = indelEndSkip,
            MaxDeletionOccurrences = maxDeletionOccurrences,
            SeedLength = seedLength,
            MaxSeedDifferences = maxSeedDifferences,
            MaxEntries = maxEntries,
            MismatchPenalty = mismatchPenalty,
            GapOpenPenalty = gapOpenPenalty,
            GapExtensionPenalty = gapExtensionPenalty,
            MaxTop2 = maxTop2,
            TrimQuality = trimQuality,
            LogGapPenalty = logGapPenalty,
            NonIterative = nonIterative,
            Illumina13Qualities = illumina13Qualities,
            CasavaFilter = casavaFilter,
            BarcodeLength = barcodeLength,
        };
        var index = BuildBwaIndex(referenceNames, referenceSequences, indexPrefix, null, null, false, null, referenceFasta);
        List<BwaMemRead>? first, second = null;
        BwaAlnOptions firstOptions = options, secondOptions = options;
        if (!string.IsNullOrEmpty(bamFile))
        {
            if (reads is not null || reads2 is not null || readsFile is not null || reads2File is not null || readNames is not null || qualities is not null || qualities2 is not null)
                throw new ArgumentException("bamFile replaces the inline reads and read files.", nameof(bamFile));
            var which = bamPaired ? BwaBamReads.First : BwaBamReads.None;
            firstOptions = options with { Bam = which };
            first = BwaMemIndex.ReadBamReads(bamFile, which).ToList();
            if (bamPaired)
            {
                secondOptions = options with { Bam = BwaBamReads.Second };
                second = BwaMemIndex.ReadBamReads(bamFile, BwaBamReads.Second).ToList();
            }
        }
        else
        {
            if (bamPaired) throw new ArgumentException("bamPaired needs bamFile.", nameof(bamPaired));
            first = AlnToolReads(readsFile, reads, readNames, qualities, nameof(reads)) ?? throw new ArgumentException("Give reads, readsFile or bamFile.", nameof(reads));
            second = AlnToolReads(reads2File, reads2, reads2 is null ? null : readNames, qualities2, nameof(reads2));
        }

        var sai = index.AlignAln(first, firstOptions);
        var records = new List<BwaMemRecordDto>();
        BwaSampeInsertSize[]? inserts = null;
        if (second is null)
        {
            var result = index.Samse(sai, first, new BwaSamseOptions { MaxHits = maxHits, ReadGroupLine = readGroupLine });
            records.AddRange(result.Select((r, i) => ToDto(i, 0, r)));
        }
        else
        {
            var result = index.Sampe(sai, first, index.AlignAln(second, secondOptions), second, new BwaSampeOptions
            {
                MaxHits = maxHits,
                MaxHitsDiscordant = maxHitsDiscordant,
                MaxInsertSize = maxInsertSize,
                MaxOccurrences = maxOccurrences,
                ChimericPrior = chimericPrior,
                SmithWaterman = !noSmithWaterman,
                DisableInsertSizeEstimate = noInsertSizeEstimate,
                ReadGroupLine = readGroupLine,
            });
            for (int i = 0; i < result.Pairs.Count; i++)
            {
                records.Add(ToDto(i, 1, result.Pairs[i].First));
                records.Add(ToDto(i, 2, result.Pairs[i].Second));
            }

            inserts = result.BatchStatistics.ToArray();
        }

        return new BwaAlnToolResult(index.AlnSamHeader(readGroupLine, commandLine).ToArray(), records.ToArray(), inserts);
    }

    private static List<BwaMemRead>? AlnToolReads(string? path, string[]? sequences, string[]? names, string[]? qualities, string parameter)
    {
        if (!string.IsNullOrEmpty(path))
        {
            if (sequences is not null || qualities is not null || (names is not null && parameter == "reads"))
                throw new ArgumentException($"A read file replaces the inline {parameter}.", parameter);
            return BwaMemIndex.ReadReads(path).ToList();
        }

        if (sequences is null) return null;
        CheckLength(names, sequences.Length, "readNames");
        CheckLength(qualities, sequences.Length, "qualities");
        return sequences.Select((s, i) => new BwaMemRead(names?[i] ?? $"read{i + 1}", s, qualities?[i])).ToList();
    }
}
