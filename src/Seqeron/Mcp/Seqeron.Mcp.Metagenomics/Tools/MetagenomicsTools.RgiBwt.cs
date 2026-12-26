using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Metagenomics;

namespace Seqeron.Mcp.Metagenomics.Tools;

// CARD RGI on sequencing reads (rgi bwt): bindings only.
public partial class MetagenomicsTools
{
    /// <summary>CARD RGI on sequencing reads (<c>rgi bwt</c>).</summary>
    [McpServerTool(Name = "find_resistance_alleles_in_reads", Title = "Metagenomics — CARD Alleles from Reads (rgi bwt)", ReadOnly = true)]
    [Description("CARD RGI on sequencing reads (rgi bwt): allele and gene mapping reports with read counts, coverage, MAPQ, mate-pair linkage and CARD annotation. Give either the reads and the CARD reference FASTA (then they are mapped in process: aligner kma, rgi's default, as KMA 1.4.14 -mem_mode -ex_mode -1t1 -vcf -sam; aligner bwa as BWA 0.7.17 bwa mem, with mates paired, without mates unpaired with -M), or the SAM of an alignment of your own (aligner kma with its .res/.fsa/.vcf, bowtie2 or bwa; bowtie2 is not ported). The reports follow RGI's app/BWT.py.")]
    public static FindResistanceAllelesInReadsResult FindResistanceAllelesInReads(
        [Description("Content of CARD's card.json.")] string cardJson,
        [Description("First reads of the pairs; with mates omitted an interleaved file for kma (consecutive reads are a pair) and unpaired reads for bwa. Omit when sam is given.")] IReadOnlyList<SequencingReadInput>? reads = null,
        [Description("Second reads of the pairs, in the same order.")] IReadOnlyList<SequencingReadInput>? mates = null,
        [Description("Content of the CARD reference FASTA (card_reference.fasta or a variant of it) the reads are mapped to.")] string? referenceFasta = null,
        [Description("SAM of an alignment of the reads against the CARD reference, as the aligner wrote it (instead of reads).")] string? sam = null,
        [Description("Aligner that wrote sam: kma (default), bowtie2 or bwa.")] string aligner = "kma",
        [Description("Content of KMA's .res file (with sam and aligner kma).")] string? kmaRes = null,
        [Description("Content of KMA's .fsa file.")] string? kmaFsa = null,
        [Description("Content of KMA's .vcf file (uncompressed).")] string? kmaVcf = null,
        [Description("RGI --include_wildcard: content of index-for-model-sequences.txt.")] string? wildcardIndex = null,
        [Description("RGI --include_other_models: the gene table also lists genes without a protein homolog model.")] bool includeOtherModels = false,
        [Description("RGI --include_baits: bowtie2 SAM of the baits against the gene reference (with readsToBaitsSam).")] string? baitsToGenesSam = null,
        [Description("RGI --include_baits: bowtie2 SAM of the reads against the baits.")] string? readsToBaitsSam = null,
        [Description("rgi --threads, used when bwa maps the reads: it estimates the insert sizes per batch of 10,000,000 bases per thread.")] int threads = 1)
    {
        ArgumentNullException.ThrowIfNull(cardJson);
        ArgumentNullException.ThrowIfNull(aligner);
        // By name only: Enum.TryParse would also take "0", "1", "2" and comma lists.
        var used = aligner.ToLowerInvariant() switch
        {
            "kma" => MetagenomicsAnalyzer.RgiBwtAligner.Kma,
            "bowtie2" => MetagenomicsAnalyzer.RgiBwtAligner.Bowtie2,
            "bwa" => MetagenomicsAnalyzer.RgiBwtAligner.Bwa,
            _ => throw new ArgumentException("aligner must be kma, bowtie2 or bwa.", nameof(aligner)),
        };
        if ((reads is null) == (sam is null))
            throw new ArgumentException("Give either reads or sam.", nameof(reads));
        if ((baitsToGenesSam is null) != (readsToBaitsSam is null))
            throw new ArgumentException("The bait alignments go together.", nameof(baitsToGenesSam));
        RejectUnused(reads is null && mates is not null, nameof(mates), "needs reads");
        RejectUnused(reads is null && referenceFasta is not null, nameof(referenceFasta), "needs reads");
        RejectUnused(threads != 1 && (reads is null || used != MetagenomicsAnalyzer.RgiBwtAligner.Bwa), nameof(threads),
            "applies only when bwa maps the reads");
        if (reads is not null || used != MetagenomicsAnalyzer.RgiBwtAligner.Kma)
        {
            const string needs = "needs sam and aligner kma";
            RejectUnused(kmaRes is not null, nameof(kmaRes), needs);
            RejectUnused(kmaFsa is not null, nameof(kmaFsa), needs);
            RejectUnused(kmaVcf is not null, nameof(kmaVcf), needs);
        }

        MetagenomicsAnalyzer.RgiBwtKmaFiles? files = null;
        if (reads is not null)
        {
            if (used == MetagenomicsAnalyzer.RgiBwtAligner.Bowtie2 || referenceFasta is null)
                throw new ArgumentException("Reads are mapped with kma or bwa and need referenceFasta.", nameof(referenceFasta));
            var database = FastaRecords(referenceFasta).ToList();
            var second = mates is null ? null : ToReads(mates);
            if (used == MetagenomicsAnalyzer.RgiBwtAligner.Bwa)
            {
                sam = MetagenomicsAnalyzer.BwaMapReadsToSam(database, ToReads(reads), second, threads);
            }
            else
            {
                var run = MetagenomicsAnalyzer.KmaMapReadsToSam(database, ToReads(reads), second);
                sam = run.Sam;
                files = new MetagenomicsAnalyzer.RgiBwtKmaFiles(run.Res, run.Fsa, run.Vcf);
            }
        }
        else if (used == MetagenomicsAnalyzer.RgiBwtAligner.Kma)
        {
            if (kmaRes is null || kmaFsa is null || kmaVcf is null)
                throw new ArgumentException("A kma SAM needs kmaRes, kmaFsa and kmaVcf.", nameof(kmaRes));
            files = new MetagenomicsAnalyzer.RgiBwtKmaFiles(kmaRes, kmaFsa, kmaVcf);
        }

        var report = MetagenomicsAnalyzer.RgiBwtReport(sam!, cardJson, files, new MetagenomicsAnalyzer.RgiBwtOptions
        {
            Aligner = used,
            IncludeOtherModels = includeOtherModels,
            WildcardIndex = wildcardIndex,
            Baits = baitsToGenesSam is null ? null : new MetagenomicsAnalyzer.RgiBwtBaits(baitsToGenesSam, readsToBaitsSam!),
        });

        return new FindResistanceAllelesInReadsResult(report.AlleleMappingData, report.GeneMappingData, report.AlleleMappingJson,
            report.ReferenceMappingStats, report.OverallMappingStats, report.ArtifactsMappingStats, report.BaitsMappingStats);
    }
}
