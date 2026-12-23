using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Mcp.Alignment.Tools;

/// <summary>One SAM record of <c>bwa_mem</c>.</summary>
/// <param name="ReadIndex">0-based index of the read (or read pair) in the input.</param>
/// <param name="Mate">0 for single-end, else 1 or 2.</param>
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
    [Description("Aligns reads to reference sequences as `bwa mem` 0.7.17 does (one thread) and returns SAM records: FLAG, position, MAPQ, CIGAR, NM, MD, AS, XS, SA, XA, supplementary and secondary records; give reads2 for paired-end mode (insert-size estimate mem_pestat, mate rescue mem_matesw, pairing mem_pair, pair MAPQ and flags, MC, TLEN). readType selects the -x presets pacbio, ont2d or intractg. Every record line was compared unchanged with the real binary on the frozen corpora (11,000 single reads, 300 long reads, 3,600 pairs; several option sets). No ALT contigs, no -p smart pairing. The index is built in memory on every call: intended for references up to a few megabases.")]
    public static BwaMemResult BwaMem(
        [Description("Reference names (SN), one per sequence.")] string[] referenceNames,
        [Description("Reference sequences.")] string[] referenceSequences,
        [Description("Reads (mate 1 when reads2 is given).")] string[] reads,
        [Description("Mate 2 of each read (paired-end mode); omit for single-end.")] string[]? reads2 = null,
        [Description("Read names (a trailing /digit is removed); default read1, read2, ...")] string[]? readNames = null,
        [Description("Phred+33 qualities of the reads; omit for FASTA input (QUAL *).")] string[]? qualities = null,
        [Description("Phred+33 qualities of reads2.")] string[]? qualities2 = null,
        [Description("-x read type: omit, 'pacbio', 'ont2d' or 'intractg'.")] string? readType = null,
        [Description("-A match score; scales -B -T -O -E -d -L -U (ignored with readType). Default 1.")] int matchScore = 1,
        [Description("-a: also output secondary alignments as records.")] bool allAlignments = false,
        [Description("-Y: soft clipping for supplementary alignments (default hard clipping).")] bool softClipSupplementary = false,
        [Description("-M: mark shorter split hits as secondary.")] bool markSplitAsSecondary = false,
        [Description("-5: the split alignment with the smallest read coordinate is primary.")] bool primaryIsLeftmost = false,
        [Description("-S: skip mate rescue.")] bool noRescue = false,
        [Description("-P: skip pairing.")] bool noPairing = false,
        [Description("-T minimum score to output (omit for 30 times the match score).")] int? minScore = null,
        [Description("-I mean insert size (FR); omit to estimate it from the reads.")] double? insertMean = null,
        [Description("-I standard deviation (10 % of the mean if omitted).")] double? insertStandardDeviation = null,
        [Description("-K bases per batch for the insert-size estimate (default 10000000).")] long batchBases = 10_000_000,
        [Description("-R read group header line, e.g. '@RG\\tID:x'.")] string? readGroupLine = null)
    {
        ArgumentNullException.ThrowIfNull(referenceNames);
        ArgumentNullException.ThrowIfNull(referenceSequences);
        ArgumentNullException.ThrowIfNull(reads);
        if (reads.Any(string.IsNullOrEmpty) || (reads2?.Any(string.IsNullOrEmpty) ?? false))
            throw new ArgumentException("Reads must not be empty.", nameof(reads));
        CheckLength(reads2, reads.Length, nameof(reads2));
        CheckLength(readNames, reads.Length, nameof(readNames));
        CheckLength(qualities, reads.Length, nameof(qualities));
        CheckLength(qualities2, reads.Length, nameof(qualities2));
        if (insertMean is null && insertStandardDeviation is not null)
            throw new ArgumentException("insertStandardDeviation needs insertMean.", nameof(insertStandardDeviation));

        var options = BwaMemOptions.ForReadType(readType);
        if (string.IsNullOrEmpty(readType) && matchScore != 1) options = options.WithMatchScore(matchScore);
        if (minScore is { } t) options = options with { MinOutputScore = t };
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
        };
        var index = new BwaMemIndex(referenceNames, referenceSequences);
        BwaMemRead Read(string[] seqs, string[]? quals, int i) => new(readNames?[i] ?? $"read{i + 1}", seqs[i], quals?[i]);
        var records = new List<BwaMemRecordDto>();
        BwaMemInsertSizeDto[]? inserts = null;
        if (reads2 is null)
        {
            var result = index.AlignSingleEnd(reads.Select((_, i) => Read(reads, qualities, i)).ToList(), options, sam);
            for (int i = 0; i < result.Count; i++) records.AddRange(result[i].Select(r => ToDto(i, 0, r)));
        }
        else
        {
            var result = index.AlignPairedEnd(reads.Select((_, i) => (Read(reads, qualities, i), Read(reads2, qualities2, i))).ToList(), options, sam);
            for (int i = 0; i < result.Pairs.Count; i++)
            {
                records.AddRange(result.Pairs[i].First.Select(r => ToDto(i, 1, r)));
                records.AddRange(result.Pairs[i].Second.Select(r => ToDto(i, 2, r)));
            }

            inserts = result.BatchStatistics.SelectMany((batch, b) => batch.Select(s => new BwaMemInsertSizeDto(b, s.Orientation, s.Failed, s.Low, s.High, s.Mean, s.StandardDeviation))).ToArray();
        }

        return new BwaMemResult(index.SamHeader(sam).ToArray(), records.ToArray(), inserts);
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
