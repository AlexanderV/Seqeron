namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region INVAR pileup record filters (ONCO-MRD-001)

    /// <summary>
    /// One biallelic pileup record of one sample: a position and one alternate allele, the input row of the INVAR2 mutations
    /// table. A site with several alternate alleles is given as one record per allele (<c>bcftools norm -m -both</c>).
    /// </summary>
    /// <param name="SampleId">Sample identifier (<c>SAMPLE_ID</c>).</param>
    /// <param name="Chromosome">Contig name; it is compared as written.</param>
    /// <param name="Position">1-based position.</param>
    /// <param name="ReferenceAllele">Reference allele; lower case marks a soft-masked repeat.</param>
    /// <param name="AlternateAllele">Alternate allele, or <c>null</c> for a record without one (<c>ALT == "."</c>).</param>
    /// <param name="RefForwardReads">Reference reads on the forward strand (<c>REF_F</c>).</param>
    /// <param name="RefReverseReads">Reference reads on the reverse strand (<c>REF_R</c>).</param>
    /// <param name="AltForwardReads">Alternate reads on the forward strand (<c>ALT_F</c>).</param>
    /// <param name="AltReverseReads">Alternate reads on the reverse strand (<c>ALT_R</c>).</param>
    /// <param name="Depth">Raw depth of the position (VCF <c>INFO/DP</c>), at least the sum of the four counts.</param>
    /// <param name="MappingQualityStrandBias">
    /// p-value of the mapping-quality vs strand bias test (samtools/bcftools <c>INFO/MQSB</c>), or <c>null</c> when absent.
    /// </param>
    public readonly record struct InvarPileupRecord(
        string SampleId,
        string Chromosome,
        int Position,
        string ReferenceAllele,
        string? AlternateAllele,
        int RefForwardReads,
        int RefReverseReads,
        int AltForwardReads,
        int AltReverseReads,
        int Depth,
        double? MappingQualityStrandBias)
    {
        /// <summary>Allele frequency of this variant in a population database (<c>1KG_AF</c>); 0 (default) = not known there.</summary>
        public double PopulationAlleleFrequency { get; init; } = 0.0;

        /// <summary>Number of COSMIC entries of this variant (<c>COSMIC_MUTATIONS</c>, default 0).</summary>
        public int CosmicMutationCount { get; init; } = 0;

        /// <summary>Whether the position is a tracked tumour locus of any patient (<c>ON_TARGET</c>, default <c>false</c>).</summary>
        public bool IsOnTarget { get; init; } = false;
    }

    /// <summary>
    /// Thresholds of the INVAR pileup filters. The defaults are those of the R script; <see cref="Pipeline"/> holds the values
    /// of INVAR2 <c>nextflow.config</c>.
    /// </summary>
    public sealed record InvarPileupFilterOptions
    {
        /// <summary>
        /// Values of <c>nextflow.config</c>, set for whole-genome plasma data: they differ from the script defaults in
        /// <see cref="MaxDepth"/> (500) and <see cref="MinReferenceReads"/> (1).
        /// </summary>
        public static InvarPileupFilterOptions Pipeline { get; } = new() { MaxDepth = 500, MinReferenceReads = 1 };

        /// <summary>Lowest depth kept (<c>MPILEUP_MINIMUM_DEPTH</c>, default 2).</summary>
        public int MinDepth { get; init; } = 2;

        /// <summary>A record needs an MQSB above this value (<c>--mqsb-threshold</c>, default 0.01).</summary>
        public double MqsbThreshold { get; init; } = 0.01;

        /// <summary>Depth from which a record is dropped as abnormally deep (<c>--max-depth</c>, default 1500).</summary>
        public int MaxDepth { get; init; } = 1500;

        /// <summary>Lowest number of reference reads (<c>--min-ref-depth</c>, default 5; INVAR2 advises 0 for shallow WGS).</summary>
        public int MinReferenceReads { get; init; } = 5;

        /// <summary>COSMIC entries above which an off-target variant is dropped (<c>--cosmic-threshold</c>, default 0).</summary>
        public int CosmicThreshold { get; init; }

        /// <summary>Alternate alleles from which a position is a multiallelic candidate (<c>--alt-alleles-threshold</c>, default 3).</summary>
        public int AltAllelesThreshold { get; init; } = 3;

        /// <summary>Reads its weakest alternate allele then needs (<c>--minor-alt-allele-threshold</c>, default 2).</summary>
        public int MinorAltAlleleThreshold { get; init; } = 2;
    }

    /// <summary>Verdict of the INVAR pileup filters: the first filter a record fails, in this order.</summary>
    public enum InvarPileupVerdict
    {
        /// <summary>The record is kept.</summary>
        Pass,

        /// <summary>Depth below <see cref="InvarPileupFilterOptions.MinDepth"/>.</summary>
        LowDepth,

        /// <summary>No MQSB value.</summary>
        MissingMqsb,

        /// <summary>Reference or alternate allele in lower case (soft-masked repeat).</summary>
        SoftMaskedRepeat,

        /// <summary>MQSB at or below the threshold: mapping quality differs between the strands.</summary>
        StrandBiasedMappingQuality,

        /// <summary>Depth at or above <see cref="InvarPileupFilterOptions.MaxDepth"/>.</summary>
        ExcessiveDepth,

        /// <summary>The variant is known in the population database.</summary>
        KnownPolymorphism,

        /// <summary>Fewer reference reads than <see cref="InvarPileupFilterOptions.MinReferenceReads"/>.</summary>
        LowReferenceDepth,

        /// <summary>COSMIC variant at a position that is not a tracked locus.</summary>
        OffTargetCosmic,

        /// <summary>The position is on the multiallelic blacklist (all its records are dropped).</summary>
        Multiallelic
    }

    /// <summary>Position blacklisted because several alternate alleles occur there in the cohort.</summary>
    /// <param name="Chromosome">Contig name.</param>
    /// <param name="Position">1-based position.</param>
    /// <param name="AlternateAlleleCount">Number of distinct alternate alleles with reads (<c>N_ALT_ALLELES</c>).</param>
    /// <param name="MinReads">Reads of the weakest alternate allele, summed over the samples (<c>MIN</c>).</param>
    /// <param name="MaxReads">Reads of the strongest alternate allele, summed over the samples (<c>MAX</c>).</param>
    public readonly record struct InvarMultiallelicSite(
        string Chromosome, int Position, int AlternateAlleleCount, long MinReads, long MaxReads);

    /// <summary>Result of the INVAR pileup filters.</summary>
    /// <param name="Verdicts">One verdict per input record, in input order.</param>
    /// <param name="MultiallelicSites">The multiallelic blacklist, by contig name (ordinal) and position.</param>
    public readonly record struct InvarPileupFilterResult(
        IReadOnlyList<InvarPileupVerdict> Verdicts,
        IReadOnlyList<InvarMultiallelicSite> MultiallelicSites);

    /// <summary>
    /// Applies the INVAR pileup filters to the records of a cohort. Source: INVAR2 <c>formatAndAnnotateMutations.R</c> (depth,
    /// missing MQSB) and <c>createMutationsTable.R</c> (R/1_parse):
    /// <c>DP ≥ minDepth</c>; no lower-case allele; <c>MQSB &gt; threshold</c>; <c>DP &lt; maxDepth</c>; <c>1KG_AF = 0</c>;
    /// <c>REF_F + REF_R ≥ minRefDepth</c>; <c>ON_TARGET or COSMIC_MUTATIONS ≤ threshold</c>. Then <c>createMultiallelicBlacklist</c>
    /// on the records left: reads are summed per position and alternate allele over <b>all samples</b>, and a position with at
    /// least <c>altAllelesThreshold</c> alleles (never fewer than two), the weakest of which has at least
    /// <c>minorAltAlleleThreshold</c> reads, is dropped completely.
    /// </summary>
    /// <param name="records">Records of all samples of the cohort; the multiallelic filter depends on all of them.</param>
    /// <param name="options">Thresholds; <c>null</c> = the defaults of the R script.</param>
    /// <returns>One verdict per record and the multiallelic blacklist.</returns>
    /// <remarks>
    /// The records that pass feed <see cref="EstimateLocusBackground"/>, <see cref="EstimateContextBackgrounds"/> (off-target
    /// positions) and <see cref="InvarLocus"/> (tracked loci, only for the alternate allele of the tumour).
    /// </remarks>
    /// <exception cref="ArgumentNullException"><paramref name="records"/> is null.</exception>
    /// <exception cref="ArgumentException">
    /// A record without sample, contig or reference allele; an empty alternate allele, or alternate reads without one; a negative count;
    /// counts that exceed the depth; or an MQSB or population frequency outside [0, 1].
    /// </exception>
    /// <exception cref="ArgumentOutOfRangeException">A threshold is negative, or the MQSB threshold is outside [0, 1].</exception>
    public static InvarPileupFilterResult FilterInvarPileup(
        IEnumerable<InvarPileupRecord> records, InvarPileupFilterOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(records);
        options ??= new InvarPileupFilterOptions();
        ValidatePileupOptions(options, nameof(options));

        List<InvarPileupRecord> pileup = records.ToList();
        var verdicts = new InvarPileupVerdict[pileup.Count];
        for (int i = 0; i < verdicts.Length; i++)
        {
            ValidatePileupRecord(pileup[i], nameof(records));
            verdicts[i] = JudgePileupRecord(pileup[i], options);
        }

        List<InvarMultiallelicSite> blacklist = MultiallelicBlacklist(
            pileup.Where((_, i) => verdicts[i] == InvarPileupVerdict.Pass), options);
        HashSet<(string, int)> blacklisted = blacklist.Select(s => (s.Chromosome, s.Position)).ToHashSet();
        for (int i = 0; i < verdicts.Length; i++)
        {
            if (verdicts[i] == InvarPileupVerdict.Pass && blacklisted.Contains((pileup[i].Chromosome, pileup[i].Position)))
            {
                verdicts[i] = InvarPileupVerdict.Multiallelic;
            }
        }

        return new InvarPileupFilterResult(verdicts, blacklist);
    }

    /// <summary>The filters that look at one record only.</summary>
    private static InvarPileupVerdict JudgePileupRecord(InvarPileupRecord record, InvarPileupFilterOptions options) => record switch
    {
        _ when record.Depth < options.MinDepth => InvarPileupVerdict.LowDepth,
        { MappingQualityStrandBias: null } => InvarPileupVerdict.MissingMqsb,
        _ when IsSoftMasked(record.ReferenceAllele) || IsSoftMasked(record.AlternateAllele) => InvarPileupVerdict.SoftMaskedRepeat,
        _ when record.MappingQualityStrandBias <= options.MqsbThreshold => InvarPileupVerdict.StrandBiasedMappingQuality,
        _ when record.Depth >= options.MaxDepth => InvarPileupVerdict.ExcessiveDepth,
        { PopulationAlleleFrequency: > 0.0 } => InvarPileupVerdict.KnownPolymorphism,
        _ when record.RefForwardReads + record.RefReverseReads < options.MinReferenceReads => InvarPileupVerdict.LowReferenceDepth,
        { IsOnTarget: false } when record.CosmicMutationCount > options.CosmicThreshold => InvarPileupVerdict.OffTargetCosmic,
        _ => InvarPileupVerdict.Pass
    };

    /// <summary>INVAR2 <c>str_detect(allele, '[acgt]')</c>.</summary>
    private static bool IsSoftMasked(string? allele) => allele is not null && allele.AsSpan().IndexOfAny("acgt") >= 0;

    /// <summary>INVAR2 <c>createMultiallelicBlacklist</c>.</summary>
    private static List<InvarMultiallelicSite> MultiallelicBlacklist(
        IEnumerable<InvarPileupRecord> records, InvarPileupFilterOptions options)
    {
        return records
            .Where(r => r.AltForwardReads + r.AltReverseReads > 0)
            .GroupBy(r => (r.Chromosome, r.Position))
            .Select(site =>
            {
                List<long> readsPerAllele = site
                    .GroupBy(r => r.AlternateAllele, StringComparer.Ordinal)
                    .Select(allele => allele.Sum(r => (long)r.AltForwardReads + r.AltReverseReads))
                    .ToList();
                return new InvarMultiallelicSite(
                    site.Key.Chromosome, site.Key.Position, readsPerAllele.Count, readsPerAllele.Min(), readsPerAllele.Max());
            })
            .Where(s => s.AlternateAlleleCount > 1
                && s.AlternateAlleleCount >= options.AltAllelesThreshold
                && s.MinReads >= options.MinorAltAlleleThreshold)
            .OrderBy(s => s.Chromosome, StringComparer.Ordinal)
            .ThenBy(s => s.Position)
            .ToList();
    }

    private static void ValidatePileupOptions(InvarPileupFilterOptions options, string paramName)
    {
        if (!(options.MqsbThreshold >= 0.0 && options.MqsbThreshold <= 1.0))
        {
            throw new ArgumentOutOfRangeException(paramName, options.MqsbThreshold, "The MQSB threshold must be in [0, 1].");
        }

        ReadOnlySpan<int> counts =
        [
            options.MinDepth, options.MaxDepth, options.MinReferenceReads, options.CosmicThreshold,
            options.AltAllelesThreshold, options.MinorAltAlleleThreshold,
        ];
        foreach (int count in counts)
        {
            if (count < 0)
            {
                throw new ArgumentOutOfRangeException(paramName, count, "A pileup threshold cannot be negative.");
            }
        }
    }

    private static void ValidatePileupRecord(InvarPileupRecord record, string paramName)
    {
        if (string.IsNullOrEmpty(record.SampleId) || string.IsNullOrEmpty(record.Chromosome)
            || string.IsNullOrEmpty(record.ReferenceAllele) || record.AlternateAllele?.Length == 0)
        {
            throw new ArgumentException("A pileup record needs a sample, a contig and alleles.", paramName);
        }

        int altReads = ValidatedStrandReads(record.AltForwardReads, record.AltReverseReads, record.Depth, paramName);
        ValidatedStrandReads(record.RefForwardReads, record.RefReverseReads, record.Depth - altReads, paramName);
        if (record.AlternateAllele is null && altReads > 0)
        {
            throw new ArgumentException(
                $"{record.Chromosome}:{record.Position} has alternate reads but no alternate allele.", paramName);
        }

        if (record.MappingQualityStrandBias is { } mqsb && !(mqsb >= 0.0 && mqsb <= 1.0))
        {
            throw new ArgumentException($"MQSB {mqsb} is not a probability.", paramName);
        }

        if (!(record.PopulationAlleleFrequency >= 0.0 && record.PopulationAlleleFrequency <= 1.0))
        {
            throw new ArgumentException($"Population frequency {record.PopulationAlleleFrequency} is outside [0, 1].", paramName);
        }

        if (record.CosmicMutationCount < 0)
        {
            throw new ArgumentException("The COSMIC count cannot be negative.", paramName);
        }
    }

    #endregion
}
