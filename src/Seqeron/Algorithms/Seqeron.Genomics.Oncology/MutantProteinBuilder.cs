using Seqeron.Genomics.Annotation;
using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Oncology;

/// <summary>
/// Effect class of a single-nucleotide / multi-nucleotide variant on the protein of one transcript
/// (NEO-PROTEIN-001; research-grade, alpha, not for clinical or diagnostic use).
/// The classes follow the Ensembl VEP coding-consequence logic (<c>TranscriptVariationAllele.pm</c> /
/// <c>VariationEffect.pm</c>, https://github.com/Ensembl/ensembl-variation) and the HGVS protein
/// recommendations (den Dunnen et al. 2016, Hum Mutat 37:564, doi:10.1002/humu.22981;
/// https://hgvs-nomenclature.org/stable/recommendations/protein/).
/// </summary>
public enum MutantProteinStatus
{
    /// <summary>Missense change (one residue substituted, or consecutive residues replaced = delins); the protein length is unchanged.</summary>
    Ok,

    /// <summary>The protein is unchanged (VEP <c>synonymous_variant</c>); named <c>p.Gly12=</c>.</summary>
    Synonymous,

    /// <summary>The initiation codon is changed (VEP <c>start_lost</c>); named <c>p.Met1?</c>, no mutant protein is inferred.</summary>
    StartLost,

    /// <summary>The stop codon is changed into another stop codon (VEP <c>stop_retained_variant</c>); named <c>p.Ter767=</c>.</summary>
    StopRetained,

    /// <summary>The stop codon is lost; translation reads through the 3'UTR (VEP <c>stop_lost</c>); named <c>p.Ter143GlnextTer31</c>.</summary>
    StopLost,

    /// <summary>A premature stop codon (VEP <c>stop_gained</c>); a substitution to Ter, never <c>fs</c>.</summary>
    Nonsense,

    /// <summary>The variant is not on the transcript contig or not inside the coding sequence (UTR, intron, outside).</summary>
    NotCoding,

    /// <summary>The variant REF allele differs from the genome base (strand-aware); pVACseq stops on this condition.</summary>
    ReferenceMismatch,

    /// <summary>Indels, selenocysteine / internal-stop / incomplete-codon cases and other declared limits (see the message).</summary>
    Unsupported,
}

/// <summary>
/// A transcript model read from GTF / GFF3 records: the exon / coding-exon intervals of
/// <see cref="VariantAnnotator.Transcript"/> plus what the sequence assembly needs and that type lacks
/// (CDS phase per part, start / stop codon, <c>cds_start_NF</c> / <c>cds_end_NF</c>, tags, biotype, TSL).
/// </summary>
/// <param name="Transcript">Exons, coding exons (CDS merged with the stop codon, the Ensembl translateable region), strand,
/// <c>CdsStart</c> / <c>CdsEnd</c> (genomic, including the stop codon).</param>
/// <param name="CdsParts">CDS features as annotated, genomic ascending, 1-based inclusive, with the GTF/GFF3 phase (bases to
/// skip at the 5' end of the feature in transcript sense, GFF3 v1.26). A GTF CDS excludes the stop codon, a GFF3 CDS includes it.</param>
/// <param name="StartCodon">The <c>start_codon</c> feature, or null.</param>
/// <param name="StopCodon">The <c>stop_codon</c> feature (a GTF carries it outside the CDS), or null (GFF3: inside the CDS).</param>
/// <param name="CdsStartNotFound">Tag <c>cds_start_NF</c> (GENCODE): the coding region start could not be confirmed.</param>
/// <param name="CdsEndNotFound">Tag <c>cds_end_NF</c> (GENCODE): the coding region end could not be confirmed.</param>
/// <param name="Tags">All <c>tag</c> values (<c>MANE_Select</c>, <c>Ensembl_canonical</c>, <c>seleno</c>, ...).</param>
/// <param name="Biotype">Transcript biotype attribute, or null.</param>
/// <param name="TranscriptSupportLevel">Transcript support level text (for example <c>1</c>, <c>NA</c>), or null.</param>
public sealed record TranscriptModel(
    VariantAnnotator.Transcript Transcript,
    IReadOnlyList<(int Start, int End, int Phase)> CdsParts,
    (int Start, int End)? StartCodon,
    (int Start, int End)? StopCodon,
    bool CdsStartNotFound,
    bool CdsEndNotFound,
    IReadOnlySet<string> Tags,
    string? Biotype,
    string? TranscriptSupportLevel);

/// <summary>
/// The wild-type sequences of one transcript, assembled from the genome and the transcript model.
/// </summary>
/// <param name="TranscriptId">Transcript id of the model.</param>
/// <param name="Cds">Spliced coding sequence in transcript sense, without the stop codon, from the first complete codon.</param>
/// <param name="CdsWithStop">The coding sequence followed by its stop codon (equals <see cref="Cds"/> when no stop codon is known).</param>
/// <param name="Protein">Translation of the complete codons of <see cref="Cds"/>; no terminal <c>*</c>; an annotated start codon is read as Met.</param>
/// <param name="ThreePrimeUtr">Spliced exonic bases after the stop codon, transcript sense (empty without a stop codon).</param>
/// <param name="Complete">Start and stop codon annotated and valid, CDS length a multiple of 3, no internal stop.</param>
/// <param name="Warning">Why the transcript is not complete (null when complete).</param>
public readonly record struct WildTypeTranscript(
    string TranscriptId,
    string Cds,
    string CdsWithStop,
    string Protein,
    string ThreePrimeUtr,
    bool Complete,
    string? Warning);

/// <summary>
/// Result of <see cref="MutantProteinBuilder.ApplyVariant(VariantAnnotator.Variant, TranscriptModel, WildTypeTranscript, GeneticCode?)"/>.
/// </summary>
/// <param name="Status">Effect class.</param>
/// <param name="MutantProtein">Mutant protein without <c>*</c> (a nonsense protein is the wild-type prefix, a stop-loss protein the read-through
/// up to the new stop); null for <see cref="MutantProteinStatus.StartLost"/> and for the non-coding / error statuses.</param>
/// <param name="WildTypeProtein">Wild-type protein of the transcript (empty if it could not be built).</param>
/// <param name="ProteinPosition">1-based first changed residue (the stop codon number for stop-retained / stop-lost).</param>
/// <param name="HgvsProtein">Unparenthesised three-letter HGVS name, e.g. <c>p.Val600Glu</c>, <c>p.Gly12=</c>, <c>p.Met1?</c>, <c>p.Ter143GlnextTer31</c>.</param>
/// <param name="HgvsProteinOneLetter">One-letter name, e.g. <c>p.V600E</c>, <c>p.R213*</c>.</param>
/// <param name="ExtensionLength"><c>k</c> of <c>extTer&lt;k&gt;</c> (residues added by a stop-loss); null for <c>extTer?</c> and other statuses.</param>
/// <param name="Message">Explanation for the non-coding / error statuses.</param>
public readonly record struct MutantProteinResult(
    MutantProteinStatus Status,
    string? MutantProtein,
    string WildTypeProtein,
    int? ProteinPosition,
    string? HgvsProtein,
    string? HgvsProteinOneLetter,
    int? ExtensionLength,
    string? Message);

/// <summary>
/// Mutant protein builder (NEO-PROTEIN-001): wild-type CDS / protein from the genome and a GTF / GFF3 transcript model,
/// SNV / MNV applied on the transcript, mutant protein, HGVS <c>p.</c> name, effect status, and mutant / wild-type peptide windows.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <remarks>
/// <para>Sources: HGVS protein recommendations (den Dunnen et al. 2016, Hum Mutat 37:564, doi:10.1002/humu.22981;
/// substitution, delins, extension pages of https://hgvs-nomenclature.org/stable/); Ensembl VEP <c>TranscriptVariationAllele.pm</c> and
/// <c>VariationEffect.pm</c> (coding consequences, <c>_stop_loss_extra_AA</c>); pVACtools <c>fasta_generator.py</c> (Hundal et al. 2020,
/// Cancer Immunol Res 8:409; window rule) and its transcript prioritisation; GFF3 specification v1.26 (CDS phase, stop codon inside the
/// CDS); GENCODE / Ensembl GTF format and tags (stop codon outside the CDS, <c>cds_start_NF</c>, <c>MANE_Select</c>,
/// <c>Ensembl_canonical</c>, <c>transcript_support_level</c>); NCBI genetic codes 1 and 2.</para>
/// <para>Conventions: coordinates 1-based inclusive; variant alleles on the forward strand (VCF); the fetch delegate
/// <c>(contig, start, end) =&gt; bases</c> returns the forward-strand bases of the interval and throws if it is not available
/// (<c>IndexedFasta.Fetch</c>-compatible). Codon table 1, table 2 on the contigs <c>MT</c>, <c>chrM</c>, <c>M</c>; an explicit
/// <see cref="GeneticCode"/> overrides. Contig names are compared ordinally (no <c>chr</c> normalisation).</para>
/// <para>Declared limits: indels (see NEO-FRAMESHIFT-001 / NEO-INFRAME-001), selenocysteine, internal stops, programmed frameshifts,
/// trans-splicing, a new initiation site after start loss (reported as <c>p.Met1?</c> only), poly(A)-completed stop codons.</para>
/// </remarks>
public static partial class MutantProteinBuilder
{
    private static readonly string[] PartTypes = { "exon", "CDS", "start_codon", "stop_codon", "Selenocysteine" };

    private sealed class TranscriptParts
    {
        public GffParser.GffRecord? Header;
        public readonly List<GffParser.GffRecord> Exons = new();
        public readonly List<GffParser.GffRecord> Cds = new();
        public readonly List<GffParser.GffRecord> StartCodons = new();
        public readonly List<GffParser.GffRecord> StopCodons = new();
        public readonly List<GffParser.GffRecord> All = new();
        public bool HasSelenocysteine;
    }

    #region LoadTranscripts

    /// <summary>
    /// Builds the transcript models of the records of a GTF or GFF3 file: exons, CDS parts with phase, start / stop codon, NF flags
    /// and tags. A GTF is grouped by <c>transcript_id</c>, a GFF3 by the <c>Parent</c> links of its exon / CDS features (an exon may have
    /// several parents). Transcripts without a CDS are skipped. Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <remarks>
    /// GENCODE / Ensembl GTF keeps the stop codon outside the CDS (<c>stop_codon</c> feature), GFF3 inside it (GFF3 v1.26, canonical gene
    /// note 5); both are kept as annotated and resolved when the sequence is assembled. A <c>Selenocysteine</c> feature adds the
    /// tag <c>seleno</c>.
    /// </remarks>
    /// <param name="records">GTF or GFF3 records (see <see cref="GffParser"/>).</param>
    /// <returns>One model per transcript with a CDS, in order of first appearance.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="records"/> is null.</exception>
    public static IReadOnlyList<TranscriptModel> LoadTranscripts(IEnumerable<GffParser.GffRecord> records)
    {
        ArgumentNullException.ThrowIfNull(records);

        var order = new List<string>();
        var byId = new Dictionary<string, TranscriptParts>(StringComparer.Ordinal);
        var list = records.ToList();
        foreach (var record in list.Where(r => IsPartType(r.Type)))
        {
            foreach (string id in TranscriptIdsOf(record))
            {
                if (!byId.TryGetValue(id, out var parts))
                {
                    byId[id] = parts = new TranscriptParts();
                    order.Add(id);
                }

                AddPart(parts, record);
            }
        }

        AttachHeaders(list, byId);
        var genes = list.Where(r => string.Equals(r.Type, "gene", StringComparison.OrdinalIgnoreCase) && AttributeOf(r, "ID") is not null)
                        .GroupBy(r => AttributeOf(r, "ID")!, StringComparer.Ordinal)
                        .ToDictionary(g => g.Key, g => g.First(), StringComparer.Ordinal);

        var models = new List<TranscriptModel>();
        foreach (string id in order)
        {
            if (byId[id].Cds.Count > 0 && CreateModel(id, byId[id], genes) is { } model)
                models.Add(model);
        }

        return models;
    }

    private static bool IsPartType(string type) => PartTypes.Contains(type, StringComparer.OrdinalIgnoreCase);

    private static bool IsType(GffParser.GffRecord r, string type) => string.Equals(r.Type, type, StringComparison.OrdinalIgnoreCase);

    private static string? AttributeOf(GffParser.GffRecord record, string key) =>
        record.Attributes is not null && record.Attributes.TryGetValue(key, out string? value) && value.Length > 0 ? value : null;

    private static IReadOnlyList<string> AttributeValuesOf(GffParser.GffRecord record, string key)
    {
        if (record.AttributeValues is not null && record.AttributeValues.TryGetValue(key, out var values))
            return values;
        return AttributeOf(record, key) is { } single ? single.Split(',', StringSplitOptions.RemoveEmptyEntries | StringSplitOptions.TrimEntries) : Array.Empty<string>();
    }

    // GTF: the transcript_id attribute; GFF3: the Parent list.
    private static IReadOnlyList<string> TranscriptIdsOf(GffParser.GffRecord record) =>
        AttributeOf(record, "transcript_id") is { } tid ? new[] { tid } : AttributeValuesOf(record, "Parent");

    private static void AddPart(TranscriptParts parts, GffParser.GffRecord record)
    {
        parts.All.Add(record);
        if (IsType(record, "exon"))
            parts.Exons.Add(record);
        else if (IsType(record, "CDS"))
            parts.Cds.Add(record);
        else if (IsType(record, "start_codon"))
            parts.StartCodons.Add(record);
        else if (IsType(record, "stop_codon"))
            parts.StopCodons.Add(record);
        else
            parts.HasSelenocysteine = true;
    }

    // The feature that carries the transcript itself: GTF type transcript/mRNA with the transcript_id, GFF3 the feature whose ID is the Parent.
    private static void AttachHeaders(List<GffParser.GffRecord> records, Dictionary<string, TranscriptParts> byId)
    {
        foreach (var record in records.Where(r => !IsPartType(r.Type) && !IsType(r, "gene")))
        {
            string? id = AttributeOf(record, "transcript_id") is { } tid && IsTranscriptFeature(record) ? tid : AttributeOf(record, "ID");
            if (id is not null && byId.TryGetValue(id, out var parts) && parts.Header is null)
                parts.Header = record;
        }
    }

    private static bool IsTranscriptFeature(GffParser.GffRecord record) =>
        IsType(record, "transcript") || IsType(record, "mRNA");

    private static TranscriptModel? CreateModel(string id, TranscriptParts parts, Dictionary<string, GffParser.GffRecord> genes)
    {
        var first = parts.Header ?? parts.Cds[0];
        char strand = parts.Header is { } header ? header.Strand : parts.Cds[0].Strand;
        if (strand is not ('+' or '-'))
            return null;

        var cdsParts = parts.Cds.OrderBy(c => c.Start).Select(c => (c.Start, c.End, Phase: c.Phase ?? 0)).ToList();
        (int Start, int End)? startCodon = BoundingBox(parts.StartCodons);
        (int Start, int End)? stopCodon = BoundingBox(parts.StopCodons);
        var exons = parts.Exons.Select(e => (e.Start, e.End)).Distinct().OrderBy(e => e.Start).ToList();
        var coding = CodingIntervals(cdsParts, stopCodon, exons);

        var tags = new HashSet<string>(parts.All.Concat(parts.Header is { } h ? new[] { h } : Array.Empty<GffParser.GffRecord>())
                                           .SelectMany(r => AttributeValuesOf(r, "tag")), StringComparer.Ordinal);
        if (parts.HasSelenocysteine)
            tags.Add("seleno");

        var geneRecord = GeneOf(parts, genes);
        string geneId = FirstAttribute(parts, "gene_id") ?? (geneRecord is { } g ? AttributeOf(g, "ID") : null) ?? string.Empty;
        string geneName = FirstAttribute(parts, "gene_name") ?? (geneRecord is { } gr ? AttributeOf(gr, "Name") ?? AttributeOf(gr, "gene_name") : null)
                          ?? AttributeOf(first, "Name") ?? geneId;

        int start = parts.Header is { } hd ? hd.Start : coding.Concat(exons).Min(e => e.Start);
        int end = parts.Header is { } he ? he.End : coding.Concat(exons).Max(e => e.End);
        var transcript = new VariantAnnotator.Transcript(
            id, geneId, geneName, first.Seqid, start, end, strand,
            exons.Count > 0 ? exons : coding,
            coding,
            coding.Min(c => c.Start),
            coding.Max(c => c.End));

        return new TranscriptModel(
            transcript, cdsParts, startCodon, stopCodon,
            tags.Contains("cds_start_NF"), tags.Contains("cds_end_NF"),
            tags,
            FirstAttribute(parts, "transcript_biotype") ?? FirstAttribute(parts, "transcript_type") ?? FirstAttribute(parts, "biotype"),
            FirstAttribute(parts, "transcript_support_level"));
    }

    private static string? FirstAttribute(TranscriptParts parts, string key) =>
        (parts.Header is { } h ? AttributeOf(h, key) : null) ?? parts.All.Select(r => AttributeOf(r, key)).FirstOrDefault(v => v is not null);

    private static GffParser.GffRecord? GeneOf(TranscriptParts parts, Dictionary<string, GffParser.GffRecord> genes)
    {
        if (parts.Header is not { } header)
            return null;
        foreach (string parent in AttributeValuesOf(header, "Parent"))
        {
            if (genes.TryGetValue(parent, out var gene))
                return gene;
        }

        return null;
    }

    private static (int Start, int End)? BoundingBox(List<GffParser.GffRecord> features) =>
        features.Count == 0 ? null : (features.Min(f => f.Start), features.Max(f => f.End));

    // CodingExons of VariantAnnotator.Transcript: CDS merged with the stop codon (the Ensembl translateable region), genomic ascending.
    private static List<(int Start, int End)> CodingIntervals(
        List<(int Start, int End, int Phase)> cdsParts, (int Start, int End)? stopCodon, List<(int Start, int End)> exons)
    {
        var intervals = cdsParts.Select(c => (c.Start, c.End)).ToList();
        if (stopCodon is { } stop)
        {
            if (exons.Count == 0)
            {
                intervals.Add(stop);
            }
            else
            {
                intervals.AddRange(exons.Where(e => e.End >= stop.Start && e.Start <= stop.End)
                                        .Select(e => (Math.Max(e.Start, stop.Start), Math.Min(e.End, stop.End))));
            }
        }

        var merged = new List<(int Start, int End)>();
        foreach (var interval in intervals.OrderBy(i => i.Start).ThenBy(i => i.End))
        {
            if (merged.Count > 0 && interval.Start <= merged[^1].End + 1)
                merged[^1] = (merged[^1].Start, Math.Max(merged[^1].End, interval.End));
            else
                merged.Add(interval);
        }

        return merged;
    }

    #endregion

    #region SelectTranscript

    /// <summary>
    /// Picks one transcript of a gene by a prioritisation policy of pVACtools (<c>--transcript-prioritization-strategy</c>:
    /// <c>canonical</c>, <c>mane_select</c>, <c>tsl</c>; Hundal et al. 2020). <c>mane_select</c> = tag <c>MANE_Select</c> (Morales et al. 2022,
    /// Nature 604:310), <c>canonical</c> = tag <c>Ensembl_canonical</c> (GENCODE tags), <c>tsl</c> = best (lowest) numeric
    /// <c>transcript_support_level</c>, <c>NA</c> never qualifies. A comma-separated policy (<c>canonical,mane_select,tsl</c>) is evaluated in
    /// order and the first criterion with a hit wins. Several hits of one criterion: best TSL, then longest CDS, then transcript id.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="candidates">Candidate transcripts.</param>
    /// <param name="policy">Policy name or comma-separated priority list (case-insensitive).</param>
    /// <returns>The selected model, or null if no candidate satisfies the policy.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="candidates"/> or <paramref name="policy"/> is null.</exception>
    /// <exception cref="ArgumentException">Unknown policy name.</exception>
    public static TranscriptModel? SelectTranscript(IEnumerable<TranscriptModel> candidates, string policy = "mane_select")
    {
        ArgumentNullException.ThrowIfNull(candidates);
        ArgumentNullException.ThrowIfNull(policy);

        var list = candidates.ToList();
        var criteria = policy.Split(',', StringSplitOptions.RemoveEmptyEntries | StringSplitOptions.TrimEntries);
        if (criteria.Length == 0)
            throw new ArgumentException("The policy is empty; use mane_select, canonical or tsl.", nameof(policy));

        foreach (string criterion in criteria)
        {
            var hits = HitsOf(criterion, list);
            if (hits.Count > 0)
                return hits.OrderBy(TslRank).ThenByDescending(CdsLengthOf).ThenBy(m => m.Transcript.TranscriptId, StringComparer.Ordinal).First();
        }

        return null;
    }

    private static List<TranscriptModel> HitsOf(string criterion, List<TranscriptModel> list) =>
        criterion.ToLowerInvariant() switch
        {
            "mane_select" => list.Where(m => m.Tags.Contains("MANE_Select")).ToList(),
            "canonical" => list.Where(m => m.Tags.Contains("Ensembl_canonical")).ToList(),
            "tsl" => list.Where(m => ParseTsl(m.TranscriptSupportLevel) is not null).ToList(),
            _ => throw new ArgumentException($"Unknown transcript policy '{criterion}'; use mane_select, canonical or tsl.", nameof(criterion)),
        };

    // Transcript support level: "1" .. "5" (1 = best); text such as "1 (assigned to previous version 7)" counts as its leading digit; "NA" has none.
    private static int? ParseTsl(string? tsl)
    {
        if (string.IsNullOrWhiteSpace(tsl))
            return null;
        string text = tsl.Trim();
        return char.IsAsciiDigit(text[0]) && text[0] - '0' is >= 1 and <= 5 ? text[0] - '0' : null;
    }

    private static int TslRank(TranscriptModel m) => ParseTsl(m.TranscriptSupportLevel) ?? int.MaxValue;

    private static int CdsLengthOf(TranscriptModel m) => m.CdsParts.Sum(p => p.End - p.Start + 1);

    #endregion
}
