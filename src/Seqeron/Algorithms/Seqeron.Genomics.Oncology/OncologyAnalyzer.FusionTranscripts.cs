using System.Text;
using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region Fusion transcripts resolved from gene annotation (ONCO-FUSION-003)

    // Which reference defines what (review 2026-09, A1-14):
    //  * Arriba (suhrig/arriba v2.5.1, annotation.cpp / output_fusions.cpp / annotate_protein_domains.cpp): annotation loading, the
    //    inclusive breakpoint convention, site1/site2, the isoform that is reported (get_transcripts + the in-frame loop of
    //    write_fusions_to_file), reading_frame and peptide_sequence.
    //  * AGFusion (murphycj/AGFusion 1.5.0, model.py / utils.py): enumeration of every isoform pair, junction location classes,
    //    CODING_COMBINATIONS (which pairs have protein coding potential) and the spliced CDS pieces handed to PredictFusionProtein.
    //    Deliberate deviation: the junction base is always retained (AGFusion drops it when it is the first base of a 5' CDS segment or the
    //    last base of a 3' CDS segment: junctions on the 1st, 2nd, 3rd base of a 5' segment retain 0, 2, 3 of its bases).
    // Both are MIT licensed (Copyright Sebastian Uhrig; Copyright Charlie Murphy).

    /// <summary>Arriba <c>max_gene_size</c>: the identifiers of genes and transcripts that span more are taken for non-unique ones, and the genes and transcripts are ignored.</summary>
    private const long MaxAnnotatedGeneSize = 3_000_000;

    /// <summary>
    /// GENCODE/Ensembl transcripts that <c>read_annotation_gtf</c> removes ("fix some errors in the Gencode annotation"):
    /// (transcript, contig, forward strand), in the order in which it removes them.
    /// </summary>
    private static readonly (string Transcript, string Contig, bool Forward)[] MalformedAnnotationTranscripts =
    [
        ("ENST00000507166", "4", true),     // FIP1L1:PDGFRA
        ("ENST00000467125", "6", false),    // GOPC:ROS1
        ("ENST00000404796", "9", true),     // MTAP:CDKN2B-AS1
        ("ENST00000577563", "9", true),     // MTAP:CDKN2B-AS1
        ("ENST00000580900", "9", true),     // MTAP:CDKN2B-AS1
        ("ENSMUST00000124096", "7", false), // Fgfr2 in mouse
    ];

    /// <summary>A breakpoint in genome coordinates.</summary>
    /// <param name="Chromosome">Contig name (<c>chr1</c> and <c>1</c>, <c>chrM</c> and <c>MT</c> are the same contig, as in Arriba).</param>
    /// <param name="Position">1-based position of the last retained base next to the junction (the columns <c>breakpoint1/2</c> of Arriba's output; <see cref="ArribaFusionEvent.Breakpoint1"/> is 0-based).</param>
    /// <param name="Direction">
    /// Arriba <c>direction1/2</c>: <see cref="BreakpointDirection.Downstream"/> = the partner is fused at a higher coordinate, i.e. the
    /// part with coordinates ≤ <paramref name="Position"/> is retained; <see cref="BreakpointDirection.Upstream"/> = coordinates ≥ it.
    /// </param>
    public readonly record struct FusionGenomicBreakpoint(string Chromosome, long Position, BreakpointDirection Direction);

    /// <summary>An annotated exon and its coding part (1-based, inclusive, genome coordinates; coding bounds are 0 when non-coding).</summary>
    public readonly record struct FusionExon(long Start, long End, long CodingStart, long CodingEnd)
    {
        /// <summary>The exon carries coding bases (stop codon excluded).</summary>
        public bool IsCoding => CodingStart > 0;

        /// <summary>Number of coding bases of the exon.</summary>
        public long CodingLength => IsCoding ? CodingEnd - CodingStart + 1 : 0;

        internal bool Contains(long position) => Start <= position && position <= End;
    }

    /// <summary>Arriba's view of an exon of a <see cref="FusionTranscript"/>.</summary>
    /// <param name="Order">The number of the record among all exon records of the annotation, the order in which Arriba keeps the exons.</param>
    /// <param name="Gene">The <see cref="FusionGene.Order"/> of the gene that the record names; files that use a transcript identifier in several genes have transcripts with exons of several genes.</param>
    /// <param name="Previous"><c>previous_exon</c>: the exon before it in <see cref="FusionTranscript.Exons"/>, <see langword="null"/>: none.</param>
    /// <param name="Next"><c>next_exon</c>. Both link only exons whose records have the same transcript identifier with the same version.</param>
    internal readonly record struct FusionExonRecord(int Order, int Gene, int? Previous, int? Next);

    /// <summary>A transcript isoform built from annotation records.</summary>
    public sealed class FusionTranscript
    {
        internal FusionTranscript(string id, int order, bool forward, IReadOnlyList<FusionExon> exons, IReadOnlyList<FusionExonRecord> exonRecords,
            IReadOnlyList<long> stopCodon, bool? hasStartCodon, bool isCanonical)
        {
            (TranscriptId, Order, OnForwardStrand, Exons, ExonRecords, StopCodon, HasStartCodon, IsCanonical) =
                (id, order, forward, exons, exonRecords, stopCodon, hasStartCodon, isCanonical);
            Start = exons.Min(e => e.Start);
            End = exons.Max(e => e.End);
            CodingLength = exons.Sum(e => e.CodingLength);
            IEnumerable<int> inFile = Enumerable.Range(0, exons.Count).OrderBy(e => exonRecords[e].Order);
            FirstExon = inFile.MinBy(e => exons[e].Start);
            LastExon = inFile.MaxBy(e => exons[e].End);
        }

        /// <summary>Transcript identifier as written in the annotation (version included).</summary>
        public string TranscriptId { get; }

        /// <summary>Strand of the gene.</summary>
        public bool OnForwardStrand { get; }

        /// <summary>Exons sorted by genome coordinate (end, then start). An exon that the annotation repeats is listed as often as it occurs.</summary>
        public IReadOnlyList<FusionExon> Exons { get; }

        /// <summary>
        /// Genome positions of the annotated stop codon in ascending order, 1-based; empty when the annotation has none. The stop codon is never
        /// part of the coding bounds of <see cref="Exons"/>.
        /// </summary>
        public IReadOnlyList<long> StopCodon { get; }

        /// <summary>
        /// Whether this transcript has a start codon: from the <c>start_codon</c> records; for GFF3 without such records from the CDS (not
        /// tagged <c>cds_start_NF</c>, phase 0, ATG if the reference was given). <see langword="null"/> when nothing is known (GTF without
        /// <c>start_codon</c> records).
        /// </summary>
        public bool? HasStartCodon { get; }

        /// <summary>The transcript carries the GENCODE/Ensembl tag <c>Ensembl_canonical</c>.</summary>
        public bool IsCanonical { get; }

        /// <summary>Lowest coordinate, 1-based.</summary>
        public long Start { get; }

        /// <summary>Highest coordinate, 1-based and inclusive.</summary>
        public long End { get; }

        /// <summary>Number of coding bases (stop codon excluded), Arriba <c>coding_length</c>.</summary>
        public long CodingLength { get; }

        /// <summary>The transcript has a coding region.</summary>
        public bool IsProteinCoding => CodingLength > 0;

        /// <summary>Order of first appearance in the annotation (Arriba's tie breaker).</summary>
        internal int Order { get; }

        /// <summary>What Arriba knows about every exon of <see cref="Exons"/> besides its coordinates.</summary>
        internal IReadOnlyList<FusionExonRecord> ExonRecords { get; }

        /// <summary>Arriba's <c>first_exon</c>: the exon with the lowest start, of several the first one in the file. It is not the first of <see cref="Exons"/> (sorted by end) when a longer exon contains others.</summary>
        internal int FirstExon { get; }

        /// <summary>Arriba's <c>last_exon</c>: the exon with the highest end, of several the first one in the file.</summary>
        internal int LastExon { get; }

        /// <summary>
        /// The exons on Arriba's way through the transcript: from <c>first_exon</c> over <c>next_exon</c>, or from <c>last_exon</c> over <c>previous_exon</c>. These are all exons in their order,
        /// unless exons occur twice or overlap: then the way can begin behind some of them.
        /// </summary>
        /// <param name="ascending">In the order of the coordinates.</param>
        internal IEnumerable<int> WalkExons(bool ascending) => WalkExons(ascending ? FirstExon : LastExon, ascending);

        /// <summary>The same from the exon <paramref name="from"/> on.</summary>
        internal IEnumerable<int> WalkExons(int from, bool ascending)
        {
            for (int? exon = from; exon is { } e; exon = ascending ? ExonRecords[e].Next : ExonRecords[e].Previous)
            {
                yield return e;
            }
        }

        /// <summary>Maps a genome position to a coordinate that increases in the direction of transcription.</summary>
        internal long ToSense(long position) => OnForwardStrand ? position : -position;
    }

    /// <summary>A gene with all its annotated isoforms.</summary>
    public sealed class FusionGene
    {
        internal FusionGene(string geneId, string geneName, string chromosome, bool forward, IReadOnlyList<FusionTranscript> transcripts,
            bool isProteinCoding, int order, (long Start, long End) bounds, long annotatedEnd, int lastExonRecord, string? starSymbol)
        {
            (GeneId, GeneName, Chromosome, OnForwardStrand, Transcripts, IsProteinCoding, Order, (Start, End), AnnotatedEnd, LastExonRecord, StarSymbol) =
                (geneId, geneName, chromosome, forward, transcripts, isProteinCoding, order, bounds, annotatedEnd, lastExonRecord, starSymbol);
        }

        /// <summary>The exons of a transcript that the annotation records under this gene.</summary>
        internal IEnumerable<FusionExon> OwnExons(FusionTranscript transcript) => transcript.Exons.Where((_, i) => transcript.ExonRecords[i].Gene == Order);

        /// <summary>Gene identifier as written in the annotation (version included).</summary>
        public string GeneId { get; }

        /// <summary>Gene symbol (gene identifier when the annotation has no symbol).</summary>
        public string GeneName { get; }

        /// <summary>
        /// The symbol that STAR-Fusion reads, <see langword="null"/>: none. It differs from <see cref="GeneName"/> for a gene without symbol, and where the first symbol of the record is empty: from <c>gene_name ""; ref_gene_name "X"</c> Arriba takes the empty text,
        /// the regular expressions of STAR-Fusion (<c>gene_name \"([^\"]+)\"</c>) find <c>X</c>.
        /// </summary>
        internal string? StarSymbol { get; }

        /// <summary>Contig name as written in the annotation.</summary>
        public string Chromosome { get; }

        /// <summary>Strand of the gene.</summary>
        public bool OnForwardStrand { get; }

        /// <summary>
        /// Isoforms in order of first appearance in the annotation. Empty when Arriba ignores all of them but keeps the gene (<see cref="BuildFusionGeneAnnotation"/>): then the gene has a position, but every breakpoint in it is in an intron.
        /// </summary>
        public IReadOnlyList<FusionTranscript> Transcripts { get; }

        /// <summary>At least one exon has a CDS (Arriba <c>is_protein_coding</c>).</summary>
        public bool IsProteinCoding { get; }

        /// <summary>Order of first appearance in the annotation.</summary>
        internal int Order { get; }

        /// <summary><see cref="End"/> with the transcripts that are left out of <see cref="Transcripts"/>; Arriba compares this one with the length of the contig.</summary>
        internal long AnnotatedEnd { get; }

        /// <summary>The number of the last exon record that names the gene (<see cref="FusionTranscript.ExonRecords"/>), transcripts that are left out included.</summary>
        internal int LastExonRecord { get; }

        /// <summary>Lowest exon coordinate, 1-based (of the annotation, if exons were left out that Arriba counts for the bounds of the gene, see <see cref="BuildFusionGeneAnnotation"/>).</summary>
        public long Start { get; }

        /// <summary>Highest exon coordinate, 1-based and inclusive (see <see cref="Start"/>).</summary>
        public long End { get; }
    }

    /// <summary>Gene models used to resolve fusion breakpoints (<see cref="BuildFusionGeneAnnotation"/>).</summary>
    public sealed class FusionGeneAnnotation
    {
        private readonly Dictionary<string, FusionGene> _byId = new(StringComparer.Ordinal);
        private readonly Dictionary<string, FusionGene> _byName = new(StringComparer.Ordinal);
        private readonly Dictionary<string, long[]> _exonBoundaries;

        internal FusionGeneAnnotation(IReadOnlyList<FusionGene> genes)
        {
            Genes = genes;
            foreach (FusionGene gene in genes)
            {
                // Arriba: gene_ids[...] / gene_names[...] = gene, so the last gene with an identifier or symbol wins.
                _byId[StripEnsemblVersion(gene.GeneId)] = gene;
                _byName[gene.GeneName] = gene;
            }

            Contigs = genes.Select(g => NormalizeContig(g.Chromosome)).Distinct(StringComparer.Ordinal).ToArray();
            _exonBoundaries = genes
                .GroupBy(g => NormalizeContig(g.Chromosome), StringComparer.Ordinal)
                .ToDictionary(g => g.Key, g => AnnotationIndexKeys(
                    g.SelectMany(gene => gene.Transcripts.SelectMany(gene.OwnExons)).Select(e => (e.Start, e.End))), StringComparer.Ordinal);
        }

        /// <summary>Genes in order of first appearance in the annotation.</summary>
        public IReadOnlyList<FusionGene> Genes { get; }

        /// <summary>The contigs of all lines that name a gene, also of genes that are left out, in order of first appearance (without <c>chr</c>).</summary>
        internal IReadOnlyList<string> Contigs { get; init; }

        /// <summary>A gene was found, even if all genes are left out as malformed: otherwise Arriba stops ("failed to parse GTF file, please consider using -G").</summary>
        internal bool HasExonRecords { get; init; }

        /// <summary>
        /// Finds a gene by identifier (an Ensembl version suffix is ignored) and otherwise by symbol; <see langword="null"/> when there is
        /// none. When several genes share the key the last one in the annotation is returned, as Arriba's maps do.
        /// </summary>
        public FusionGene? FindGene(string geneIdOrName)
        {
            ArgumentNullException.ThrowIfNull(geneIdOrName);
            return FindGene(geneIdOrName, geneIdOrName);
        }

        internal FusionGene? FindGene(string geneId, string geneName) =>
            _byId.TryGetValue(StripEnsemblVersion(geneId), out FusionGene? byId) ? byId : _byName.GetValueOrDefault(geneName);

        internal bool HasContig(string normalizedContig) => _exonBoundaries.ContainsKey(normalizedContig);

        internal long[] ExonBoundaries(string normalizedContig) => _exonBoundaries.GetValueOrDefault(normalizedContig, []);
    }

    /// <summary>Options of <see cref="ResolveFusionTranscripts(FusionGeneAnnotation, FusionGene, FusionGenomicBreakpoint, FusionGene, FusionGenomicBreakpoint, FusionTranscriptOptions)"/>.</summary>
    /// <param name="ReferenceSequence">
    /// Returns the forward-strand reference bases of <c>(chromosome, start, end)</c> (1-based, inclusive). For an unknown contig it returns <see langword="null"/>
    /// or throws <see cref="KeyNotFoundException"/>, so an indexed FASTA file is given as <c>(contig, start, end) =&gt; fasta.Fetch(contig, start, end)</c>
    /// (<see cref="IndexedFasta.Fetch(string, long, long, bool)"/>). The chromosome is passed as written in the gene annotation. Without it neither the fusion peptide nor the
    /// CDS strings can be derived and the frame is called from the annotation alone.
    /// </param>
    /// <param name="TranscribedSegments5Prime">
    /// Genome intervals of the 5' gene that the fusion reads cover (aligned blocks, introns excluded), 1-based and inclusive. They select the reported isoform.
    /// <see langword="null"/> = only the breakpoint base is known to be transcribed.
    /// </param>
    /// <param name="TranscribedSegments3Prime">The same for the 3' gene.</param>
    /// <param name="NonTemplateBases">Non-template bases between the two breakpoints, in transcript orientation (Arriba <c>|...|</c>).</param>
    public sealed record FusionTranscriptOptions(
        Func<string, long, long, string?>? ReferenceSequence = null,
        IReadOnlyList<(long Start, long End)>? TranscribedSegments5Prime = null,
        IReadOnlyList<(long Start, long End)>? TranscribedSegments3Prime = null,
        string NonTemplateBases = "");

    /// <summary>
    /// Junction location of one transcript, AGFusion <c>JUNCTION_LOCATIONS</c>. <see cref="Intron"/> is AGFusion's unspecific value: it
    /// also covers introns next to the last CDS segment that <c>predict_effect</c> does not label <c>intron (cds)</c>.
    /// </summary>
    public enum FusionJunctionLocation
    {
        /// <summary><c>CDS</c></summary>
        Cds,
        /// <summary><c>CDS (start)</c>: first coding base.</summary>
        CdsStart,
        /// <summary><c>CDS (end)</c>: last base of the stop codon.</summary>
        CdsEnd,
        /// <summary><c>5UTR</c></summary>
        FivePrimeUtr,
        /// <summary><c>5UTR (end)</c></summary>
        FivePrimeUtrEnd,
        /// <summary><c>3UTR</c></summary>
        ThreePrimeUtr,
        /// <summary><c>3UTR (start)</c></summary>
        ThreePrimeUtrStart,
        /// <summary><c>exon</c>: exon of a transcript without complete CDS.</summary>
        Exon,
        /// <summary><c>intron</c></summary>
        Intron,
        /// <summary><c>intron (cds)</c></summary>
        IntronCds,
        /// <summary><c>intron (before cds)</c></summary>
        IntronBeforeCds,
        /// <summary><c>intron (after cds)</c></summary>
        IntronAfterCds,
        /// <summary>The junction lies outside the transcript (AGFusion <c>Outside transcript boundry</c>).</summary>
        OutsideTranscript,
    }

    /// <summary>
    /// AGFusion <c>utils.CODING_COMBINATIONS[...]["protein_coding_potential"]</c>: rows = 5' location, columns = 3' location, both in the
    /// order of <see cref="FusionJunctionLocation"/>.
    /// </summary>
    private static readonly string[] CodingPotential =
    [
        "111111101111", // CDS
        "010000001111", // CDS (start)
        "111111101111", // CDS (end)
        "010000000010", // 5UTR
        "010000000010", // 5UTR (end)
        "111111101111", // 3UTR
        "111111101111", // 3UTR (start)
        "000000000000", // exon
        "010110000010", // intron
        "111111101100", // intron (cds)
        "010110000010", // intron (before cds)
        "111111101111", // intron (after cds)
    ];

    /// <summary>One 5' × 3' isoform combination.</summary>
    /// <param name="FivePrime">5' isoform.</param>
    /// <param name="ThreePrime">3' isoform; <see langword="null"/> when no isoform of the 3' gene is transcribed (Arriba <c>transcript_id2 = .</c>).</param>
    /// <param name="Breakpoint">
    /// Input of <see cref="AnalyzeBreakpoint"/>: per-isoform sites, 5' coding bases, the 3' phase (extended over retained non-coding
    /// bases), stop-codon retention and retained 3' coding bases.
    /// </param>
    /// <param name="FrameStatus">
    /// Arriba <c>reading_frame</c> of the pair: from <paramref name="FusionPeptide"/> when it is available, otherwise
    /// <see cref="AnalyzeBreakpoint"/> of <paramref name="Breakpoint"/> (NotPredicted when the 5' isoform is known to lack a start codon).
    /// The annotation alone cannot reveal stop codons outside the CDS, so the peptide-based value is the exact one.
    /// </param>
    /// <param name="FusionPeptide">
    /// Peptide in Arriba's notation (<c>|</c> = junction, lower case = not in the frame of the wild-type protein), usable as
    /// <see cref="FusionCandidate.FusionPeptide"/>. Arriba prints <c>.</c> instead when the frame is <c>stop-codon</c>.
    /// Without <c>|</c> the 3' part ends inside the junction-spanning codon; the frame is then NotPredicted (Arriba's <c>is_in_frame</c>
    /// compares with <c>npos</c> there and reads past the end of the string). <see langword="null"/> without reference sequence or without
    /// transcribed 3' bases.
    /// </param>
    /// <param name="FivePrimeLocation">AGFusion location class of the 5' junction.</param>
    /// <param name="ThreePrimeLocation">AGFusion location class of the 3' junction.</param>
    /// <param name="HasCodingPotential">AGFusion <c>has_coding_potential</c>.</param>
    /// <param name="FivePrimeCdsLength">Bases of the 5' CDS (start to stop codon, introns removed) in the fusion, AGFusion <c>transcript_cds_junction_5prime</c>.</param>
    /// <param name="ThreePrimeCdsOffset">0-based offset of the first retained base in the 3' CDS, AGFusion <c>transcript_cds_junction_3prime</c>.</param>
    /// <param name="FivePrimeCds">CDS of the 5' isoform including the stop codon; <see langword="null"/> without reference sequence or CDS.</param>
    /// <param name="ThreePrimeCds">CDS of the 3' isoform including the stop codon.</param>
    /// <param name="Protein">
    /// <see cref="PredictFusionProtein"/> for the spliced fusion CDS (retained introns/UTRs are not translated), as AGFusion reports it;
    /// <see langword="null"/> without coding potential or reference sequence.
    /// </param>
    public sealed record FusionTranscriptPair(
        FusionTranscript FivePrime,
        FusionTranscript? ThreePrime,
        FusionBreakpoint Breakpoint,
        BreakpointFrameStatus FrameStatus,
        string? FusionPeptide,
        FusionJunctionLocation FivePrimeLocation,
        FusionJunctionLocation ThreePrimeLocation,
        bool HasCodingPotential,
        int FivePrimeCdsLength,
        int ThreePrimeCdsOffset,
        string? FivePrimeCds,
        string? ThreePrimeCds,
        FusionProteinPrediction? Protein)
    {
        /// <summary>
        /// The breakpoint in the form <see cref="PredictFusionProtein"/> expects: <see cref="FusionBreakpoint.FivePrimeCodingBases"/> =
        /// <see cref="FivePrimeCdsLength"/>, <see cref="FusionBreakpoint.ThreePrimeStartPhase"/> = <see cref="ThreePrimeCdsOffset"/>.
        /// </summary>
        public FusionBreakpoint CdsBreakpoint =>
            Breakpoint with { FivePrimeCodingBases = FivePrimeCdsLength, ThreePrimeStartPhase = ThreePrimeCdsOffset };

        /// <summary>
        /// The exon bases of the 5' transcript up to the breakpoint, UTRs included (AGFusion <c>cdna_5prime</c>). <see langword="null"/> without reference sequence or when a breakpoint lies outside its transcript.
        /// </summary>
        public string? RetainedFivePrimeCdna { get; init; }

        /// <summary>The exon bases of the 3' transcript from the breakpoint on (AGFusion <c>cdna_3prime</c>); <see langword="null"/> as <see cref="RetainedFivePrimeCdna"/>.</summary>
        public string? RetainedThreePrimeCdna { get; init; }

        /// <summary>
        /// The spliced fusion transcript, which AGFusion writes to <c>*_cdna.fa</c>, also without coding potential: <see cref="RetainedFivePrimeCdna"/> and <see cref="RetainedThreePrimeCdna"/>. A breakpoint in an intron adds
        /// no intron bases, and <see cref="FusionTranscriptOptions.NonTemplateBases"/> are not part of it. The base at a breakpoint is always retained, as in <see cref="FivePrimeCds"/> and <see cref="ThreePrimeCds"/>; AGFusion
        /// drops it when it is the first base of a 5' exon or the last base of a 3' exon.
        /// </summary>
        public string? FusionCdna => RetainedFivePrimeCdna is null ? null : RetainedFivePrimeCdna + RetainedThreePrimeCdna;
    }

    /// <summary>Result of <see cref="ResolveFusionTranscripts(FusionGeneAnnotation, FusionGene, FusionGenomicBreakpoint, FusionGene, FusionGenomicBreakpoint, FusionTranscriptOptions)"/>.</summary>
    /// <param name="Site5Prime">Arriba site of the 5' breakpoint over all isoforms of the gene.</param>
    /// <param name="Site3Prime">Arriba site of the 3' breakpoint over all isoforms of the gene.</param>
    /// <param name="FivePrimeSense">The strand of the 5' gene is transcribed. Then the retained 5' part is the 5' part of the gene, unless a strand was given that contradicts the side of the breakpoint.</param>
    /// <param name="ThreePrimeSense">The strand of the 3' gene is transcribed; the retained 3' part is the 3' part of the gene.</param>
    /// <param name="Pairs">
    /// Every isoform combination (AGFusion <c>noncanonical</c>), largest coding length first on both sides (then genomic length, then
    /// annotation order: Arriba's order). Empty when either gene is fused in antisense orientation or a given strand contradicts the side of its breakpoint.
    /// </param>
    /// <param name="Selected">
    /// The combination Arriba reports: among the isoforms that match the transcribed bases best, the first in-frame pair, otherwise the
    /// pair of the largest ones. <see langword="null"/> when no 5' isoform is transcribed (Arriba <c>transcript_id1 = .</c>).
    /// When a given strand contradicts the side of its breakpoint, the pair only names the isoforms and their sites: no frame, no coding bases, no peptide.
    /// </param>
    /// <param name="FrameStatus">Arriba <c>reading_frame</c> of the fusion (that of <paramref name="Selected"/>).</param>
    public sealed record FusionTranscriptResolution(
        BreakpointSite Site5Prime,
        BreakpointSite Site3Prime,
        bool FivePrimeSense,
        bool ThreePrimeSense,
        IReadOnlyList<FusionTranscriptPair> Pairs,
        FusionTranscriptPair? Selected,
        BreakpointFrameStatus FrameStatus)
    {
        /// <summary>
        /// The isoform of the 3' gene that Arriba reports (<c>transcript_id2</c>): that of <see cref="Selected"/> or, when no 5' isoform is transcribed, the largest one that matches the transcribed bases best.
        /// <see langword="null"/> when there is none.
        /// </summary>
        public FusionTranscript? ThreePrimeTranscript { get; init; }

        /// <summary>
        /// The breakpoints are the ends of the two parts of the transcript. <see langword="false"/> for an event of Arriba without split reads (<see cref="ResolveFusionTranscripts(ArribaFusionEvent, ArribaRun)"/>) and for a call of the STAR-Fusion path
        /// without junction reads (<see cref="ResolveFusionTranscripts(FusionCall, FusionGeneAnnotation, FusionTranscriptOptions)"/>): the breakpoints are the ends of the
        /// nearest mates, and the junction lies somewhere behind them. No pair has a frame or a peptide then; <see cref="FusionTranscriptPair.FusionCdna"/>, <see cref="FusionTranscriptPair.Protein"/> and the numbers of
        /// <see cref="FusionTranscriptPair.Breakpoint"/> are those for the given positions, as AGFusion computes them from the table of Arriba.
        /// </summary>
        public bool IsJunctionExact { get; init; } = true;
    }

    /// <summary>Arriba <c>removeChr</c>: contig names are compared without the <c>chr</c> prefix, <c>M</c> = <c>MT</c>.</summary>
    private static string NormalizeContig(string contig)
    {
        string name = contig.StartsWith("chr", StringComparison.Ordinal) ? contig[3..] : contig;
        return name == "M" ? "MT" : name;
    }

    /// <summary>Arriba <c>strip_ensembl_version_number</c>: only identifiers that start with <c>ENS</c> have a version suffix.</summary>
    private static string StripEnsemblVersion(string id)
    {
        int dot = id.StartsWith("ENS", StringComparison.Ordinal) ? id.LastIndexOf('.') : -1;
        return dot < 0 ? id : id[..dot];
    }

    /// <summary>
    /// Keys of Arriba's <c>make_annotation_index</c>: a contig is cut into disjoint intervals at the end of every feature and before the
    /// start of every feature; an interval is named by its last position and carries the features overlapping it.
    /// </summary>
    private static long[] AnnotationIndexKeys(IEnumerable<(long Start, long End)> features)
    {
        var keys = new SortedSet<long>();
        foreach ((long start, long end) in features)
        {
            keys.Add(start - 1);
            keys.Add(end);
        }

        return [.. keys];
    }

    private static List<(long Start, long End)> MergeAdjacent(IEnumerable<(long Start, long End)> intervals)
    {
        var merged = new List<(long Start, long End)>();
        foreach ((long start, long end) in intervals.OrderBy(i => i.Start))
        {
            if (merged.Count > 0 && start <= merged[^1].End + 1)
            {
                merged[^1] = (merged[^1].Start, Math.Max(merged[^1].End, end));
            }
            else
            {
                merged.Add((start, end));
            }
        }

        return merged;
    }

    #region Annotation loading

    /// <summary>
    /// The names of the features and attributes that <see cref="BuildFusionGeneAnnotation(IEnumerable{GffParser.GffRecord}, bool?, Func{string, long, long, string?}?, GtfFeatureNames)"/> looks for in a GTF file: option <c>-G</c> of Arriba. Each list holds alternatives:
    /// of the attributes the first name counts that a record has, a feature may have any of the names.
    /// </summary>
    public sealed record GtfFeatureNames
    {
        /// <summary>Arriba's default (<c>DEFAULT_GTF_FEATURES</c>): <c>gene_name=gene_name|gene_id gene_id=gene_id transcript_id=transcript_id feature_exon=exon feature_CDS=CDS</c>.</summary>
        public static GtfFeatureNames Default { get; } = new();

        /// <summary><c>gene_name</c>: attributes with the name of the gene. STAR-Fusion uses those that are not in <see cref="GeneId"/> as its symbol.</summary>
        public IReadOnlyList<string> GeneName { get; init; } = ["gene_name", "gene_id"];

        /// <summary><c>gene_id</c>: attributes with the identifier of the gene.</summary>
        public IReadOnlyList<string> GeneId { get; init; } = ["gene_id"];

        /// <summary><c>transcript_id</c>: attributes with the identifier of the transcript.</summary>
        public IReadOnlyList<string> TranscriptId { get; init; } = ["transcript_id"];

        /// <summary><c>feature_exon</c>: features (third column) that are exons.</summary>
        public IReadOnlyList<string> Exon { get; init; } = ["exon"];

        /// <summary><c>feature_CDS</c>: features that are coding regions.</summary>
        public IReadOnlyList<string> Cds { get; init; } = ["CDS"];

        /// <summary>
        /// Reads the text of the option <c>-G</c> (<c>parse_gtf_features</c>): <c>name=value</c> pairs separated by commas or white space, alternatives in a value separated by <c>|</c>. All five names must occur; a name that is repeated adds its values,
        /// text behind a second <c>=</c> is ignored.
        /// </summary>
        /// <param name="text">E.g. <c>gene_name=gene|gene_id gene_id=gene_id transcript_id=transcript_id feature_exon=exon|noncoding_exon feature_CDS=CDS</c>.</param>
        /// <exception cref="ArgumentNullException"><paramref name="text"/> is null.</exception>
        /// <exception cref="ArgumentException">A name is unknown, has no value or is missing.</exception>
        public static GtfFeatureNames Parse(string text)
        {
            ArgumentNullException.ThrowIfNull(text);
            string[] names = ["gene_name", "gene_id", "transcript_id", "feature_exon", "feature_CDS"];
            List<string>[] values = Array.ConvertAll(names, _ => new List<string>());
            foreach (string[] pair in text.Split([',', ' ', '\t', '\n', '\v', '\f', '\r'], StringSplitOptions.RemoveEmptyEntries).Select(p => p.Split('=')).Where(p => p[0].Length > 0))
            {
                int name = Array.IndexOf(names, pair[0]);
                if (name < 0 || pair.Length == 1 || pair[1].Length == 0)
                {
                    throw Malformed(text);
                }

                values[name].AddRange(pair[1].Split('|', StringSplitOptions.RemoveEmptyEntries));
            }

            return Array.TrueForAll(values, v => v.Count > 0)
                ? new GtfFeatureNames { GeneName = values[0], GeneId = values[1], TranscriptId = values[2], Exon = values[3], Cds = values[4] }
                : throw Malformed(text);

            static ArgumentException Malformed(string text) => new($"Malformed GTF features: {text}", nameof(text));
        }

        /// <summary>The text that <see cref="Parse"/> reads.</summary>
        public override string ToString() =>
            $"gene_name={string.Join('|', GeneName)} gene_id={string.Join('|', GeneId)} transcript_id={string.Join('|', TranscriptId)} feature_exon={string.Join('|', Exon)} feature_CDS={string.Join('|', Cds)}";

        internal void Check(string parameter)
        {
            foreach (IReadOnlyList<string>? list in new[] { GeneName, GeneId, TranscriptId, Exon, Cds })
            {
                if (list is not { Count: > 0 } || list.Any(string.IsNullOrEmpty))
                {
                    throw new ArgumentException("Every list of names needs at least one name, and no name may be empty.", parameter);
                }
            }
        }
    }

    /// <summary>
    /// Builds gene models from the records of <see cref="GffParser"/> (GTF or GFF3; e.g. <c>GffParser.ParseFile(path)</c>), with the rules
    /// of Arriba's <c>read_annotation_gtf</c>: <c>exon</c> and <c>CDS</c> records are used, isoforms and genes are identified by
    /// (identifier without Ensembl version, contig, strand), the gene bounds are those of its exons, coding bounds are the overlap of CDS
    /// and exon (of records whose transcript identifiers have the same version), a CDS without exon is ignored, genes and transcripts spanning more than 3 Mb (non-unique identifiers) and six erroneous GENCODE
    /// transcripts are dropped.
    /// <para>
    /// When a transcript is dropped, Arriba (<c>remove_transcript</c>) adapts only the gene of its last exon record: the gene shrinks to its other transcripts or is dropped with its last one. If the transcript has exons in further
    /// genes, those genes keep their bounds, even without any exon (<see cref="FusionGene.Transcripts"/> is empty then). Where several transcripts above 3 Mb have exons in one gene, they are taken here in the order of the file, in
    /// Arriba in that of a hash table; this can only change the bounds of such a gene.
    /// </para>
    /// <para>
    /// GTF records name gene and transcript by <c>gene_id</c>, <c>gene_name</c>, <c>transcript_id</c>; as in Arriba and STAR-Fusion the first attribute counts whose name ends with one of these, so that
    /// <c>ref_gene_name</c> of StringTie is a symbol, too. The overload with <see cref="GtfFeatureNames"/> reads files with other names. GFF3 records (records with a <c>Parent</c>; not read by Arriba) are resolved through <c>Parent</c>/<c>ID</c>; the symbol is <c>gene_name</c>, <c>Name</c> or
    /// <c>gene</c> of the gene record.
    /// </para>
    /// <para>
    /// The coding bounds never contain the stop codon (Arriba relies on the GTF convention). <c>stop_codon</c> records are cut from the CDS
    /// where the file includes them. A GFF3 CDS includes the stop codon by specification ("The START and STOP codons are included in the
    /// CDS", GFF3 v1.26), so for GFF3 isoforms without <c>stop_codon</c> record the last three CDS bases are taken as stop codon, unless the
    /// CDS is not a whole number of codons or is tagged <c>cds_end_NF</c>. <paramref name="cdsIncludesStopCodon"/> overrides the convention.
    /// </para>
    /// <para>
    /// Files without <c>start_codon</c>/<c>stop_codon</c> records or <c>cds_start_NF</c>/<c>cds_end_NF</c> tags (e.g. Ensembl GFF3) do not
    /// reveal that a CDS is incomplete. With <paramref name="referenceSequence"/> the first and last codon of such isoforms are read: only
    /// ATG counts as start codon and only TAA, TAG, TGA as stop codon.
    /// </para>
    /// </summary>
    /// <param name="records">Annotation records in file order.</param>
    /// <param name="cdsIncludesStopCodon">Whether CDS records include the stop codon; <see langword="null"/> = GFF3 yes, GTF no.</param>
    /// <param name="referenceSequence">
    /// Optional callback (contig, start, end; 1-based inclusive) that returns the forward-strand bases, or for an unknown contig null or a <see cref="KeyNotFoundException"/>, like <c>FusionTranscriptOptions.ReferenceSequence</c>.
    /// </param>
    /// <exception cref="ArgumentNullException"><paramref name="records"/> is null.</exception>
    /// <exception cref="ArgumentException">The reference callback returns a sequence of the wrong length.</exception>
    public static FusionGeneAnnotation BuildFusionGeneAnnotation(
        IEnumerable<GffParser.GffRecord> records, bool? cdsIncludesStopCodon = null,
        Func<string, long, long, string?>? referenceSequence = null) => BuildFusionGeneAnnotation(records, cdsIncludesStopCodon, referenceSequence, GtfFeatureNames.Default);

    /// <summary>
    /// The same for a GTF file whose features or attributes have other names: option <c>-G</c> of Arriba. A record without gene name, gene identifier or transcript identifier under one of the given names is ignored. A feature that is named as exon and as CDS
    /// is an exon. For GFF3 records only the names of the features apply.
    /// </summary>
    /// <param name="records">Annotation records in file order.</param>
    /// <param name="cdsIncludesStopCodon">Whether CDS records include the stop codon; <see langword="null"/> = GFF3 yes, GTF no.</param>
    /// <param name="referenceSequence">Optional callback (contig, start, end; 1-based inclusive) that returns the forward-strand bases, or for an unknown contig null or a <see cref="KeyNotFoundException"/>.</param>
    /// <param name="names">The names of features and attributes.</param>
    /// <exception cref="ArgumentNullException"><paramref name="records"/> or <paramref name="names"/> is null.</exception>
    /// <exception cref="ArgumentException">A list of <paramref name="names"/> is empty or has an empty name, or the reference callback returns a sequence of the wrong length.</exception>
    public static FusionGeneAnnotation BuildFusionGeneAnnotation(
        IEnumerable<GffParser.GffRecord> records, bool? cdsIncludesStopCodon, Func<string, long, long, string?>? referenceSequence, GtfFeatureNames names)
    {
        ArgumentNullException.ThrowIfNull(records);
        ArgumentNullException.ThrowIfNull(names);
        names.Check(nameof(names));

        var exonRecords = new List<GffParser.GffRecord>();
        var codingRecords = new List<(GffParser.GffRecord Record, AnnotatedCodingFeature Feature)>();
        var parents = new Dictionary<string, GffParser.GffRecord>(StringComparer.Ordinal);
        bool startCodonsAnnotated = false;
        var contigs = new List<string>();
        var namesInFile = new HashSet<string>(StringComparer.Ordinal);
        foreach (GffParser.GffRecord record in records)
        {
            if (!namesInFile.Contains(record.Seqid) && (record.Attributes.ContainsKey("Parent") || (GtfAttribute(record, names.GeneName) is not null && GtfAttribute(record, names.GeneId) is not null)))
            {
                namesInFile.Add(record.Seqid);
                contigs.Add(NormalizeContig(record.Seqid));
            }

            if (names.Exon.Contains(record.Type))
            {
                exonRecords.Add(record);
            }
            else if (names.Cds.Contains(record.Type))
            {
                codingRecords.Add((record, AnnotatedCodingFeature.Cds));
            }
            else if (record.Type == "start_codon")
            {
                startCodonsAnnotated = true;
                codingRecords.Add((record, AnnotatedCodingFeature.StartCodon));
            }
            else if (record.Type == "stop_codon")
            {
                codingRecords.Add((record, AnnotatedCodingFeature.StopCodon));
            }
            else if (record.Attributes.TryGetValue("ID", out string? id))
            {
                parents.TryAdd(id, record);
            }
        }

        var transcripts = new Dictionary<(string Id, string Contig, bool Forward), TranscriptBuilder>();
        var genes = new Dictionary<(string Id, string Contig, bool Forward), GeneBuilder>();
        var geneOrder = new List<GeneBuilder>();
        int order = 0, exonOrder = 0;
        foreach (GffParser.GffRecord record in exonRecords)
        {
            foreach (TranscriptReference reference in TranscriptReferences(record, parents, names))
            {
                string contig = NormalizeContig(record.Seqid);
                bool forward = record.Strand == '+';
                var transcriptKey = (StripEnsemblVersion(reference.TranscriptId), contig, forward);
                if (!transcripts.TryGetValue(transcriptKey, out TranscriptBuilder? transcript))
                {
                    transcript = new TranscriptBuilder(reference.TranscriptId, order++, forward);
                    transcripts.Add(transcriptKey, transcript);
                }

                var geneKey = (StripEnsemblVersion(reference.GeneId), contig, forward);
                if (!genes.TryGetValue(geneKey, out GeneBuilder? gene))
                {
                    gene = new GeneBuilder(reference.GeneId, (reference.Symbol, reference.StarSymbol), record.Seqid, forward, geneOrder.Count);
                    genes.Add(geneKey, gene);
                    geneOrder.Add(gene);
                }

                transcript.Exons.Add((record.Start, record.End, exonOrder, gene.Order, reference.TranscriptId));
                transcript.IsCanonical |= reference.HasTag(record, "Ensembl_canonical");
                gene.Add(record.Start, record.End, exonOrder++, transcript, reference.TranscriptId);
            }
        }

        foreach ((GffParser.GffRecord record, AnnotatedCodingFeature feature) in codingRecords)
        {
            foreach (TranscriptReference reference in TranscriptReferences(record, parents, names))
            {
                var key = (StripEnsemblVersion(reference.TranscriptId), NormalizeContig(record.Seqid), record.Strand == '+');
                if (transcripts.TryGetValue(key, out TranscriptBuilder? transcript))
                {
                    transcript.AddCodingRecord(record, feature, reference);
                }
            }
        }

        // "genes and transcripts with malformed annotation are ignored, e.g., when the same ID appears multiple times or the gene is unreasonably large". The size of a gene is tested before transcripts are removed, and only
        // from its second exon record on (a single exon of that size makes the transcript too large).
        List<GeneBuilder> wellFormed = geneOrder.FindAll(g => g.Exons.Count == 1 || g.End - g.Start <= MaxAnnotatedGeneSize);
        RemoveMalformedTranscripts(transcripts, geneOrder);
        var result = new List<FusionGene>(geneOrder.Count);
        foreach (GeneBuilder gene in wellFormed.Where(g => !g.IsRemoved))
        {
            Func<long[], string?> readCodon = codon => referenceSequence is null
                ? null
                : ReadTranscribedBases(referenceSequence, gene.Chromosome, gene.Forward, MergeAdjacent([.. codon.Select(p => (p, p))]))?.Sequence;
            result.Add(new FusionGene(gene.GeneId, gene.Symbol ?? gene.GeneId, gene.Chromosome, gene.Forward, [.. gene.Transcripts.Select(t => t.Build(cdsIncludesStopCodon, startCodonsAnnotated, readCodon))],
                gene.Exons.Exists(e => e.Transcript.Coding.Exists(c => c.TranscriptId == e.TranscriptId && c.Start <= e.End && e.Start <= c.End)), gene.Order, (gene.Start, gene.End), gene.Exons.Max(e => e.End), gene.Exons[^1].Order,
                gene.StarSymbol));
        }

        return new FusionGeneAnnotation(result) { Contigs = contigs.Distinct(StringComparer.Ordinal).ToArray(), HasExonRecords = geneOrder.Count > 0 };
    }

    /// <summary>"remove transcripts that are non-unique or unreasonably large", after those in <see cref="MalformedAnnotationTranscripts"/> (<c>remove_transcript</c>, <c>remove_gene</c>).</summary>
    private static void RemoveMalformedTranscripts(Dictionary<(string Id, string Contig, bool Forward), TranscriptBuilder> transcripts, List<GeneBuilder> genes)
    {
        IEnumerable<TranscriptBuilder> tooLarge = transcripts.Values.Where(t => t.Exons.Max(e => e.End) - t.Exons.Min(e => e.Start) > MaxAnnotatedGeneSize).OrderBy(t => t.Order);
        foreach (TranscriptBuilder transcript in MalformedAnnotationTranscripts.Where(transcripts.ContainsKey).Select(key => transcripts[key]).Union(tooLarge).ToList())
        {
            foreach (int gene in transcript.Exons.Select(e => e.Gene).Distinct())
            {
                genes[gene].Transcripts.Remove(transcript);
            }

            genes[transcript.Exons[^1].Gene].ShrinkToTranscripts();
        }
    }

    private enum AnnotatedCodingFeature { Cds, StartCodon, StopCodon }

    /// <param name="TranscriptId">Identifier with version.</param>
    /// <param name="GeneId">Identifier with version.</param>
    /// <param name="Symbol">Gene name as Arriba reads it, <see langword="null"/>: none.</param>
    /// <param name="StarSymbol"><see cref="FusionGene.StarSymbol"/>.</param>
    /// <param name="FromParent">GFF3.</param>
    /// <param name="TranscriptRecord">GFF3: the record of the transcript.</param>
    private readonly record struct TranscriptReference(
        string TranscriptId, string GeneId, string? Symbol, string? StarSymbol, bool FromParent, GffParser.GffRecord? TranscriptRecord = null)
    {
        /// <summary>The feature or, in GFF3 files that do not repeat the tags on every feature (Ensembl), its transcript carries the tag.</summary>
        public bool HasTag(GffParser.GffRecord feature, string tag) =>
            AttributeValues(feature, "tag").Contains(tag)
            || (TranscriptRecord is { } transcript && AttributeValues(transcript, "tag").Contains(tag));
    }

    /// <summary>Gene and transcript of a feature: GFF3 <c>Parent</c> chain when present, otherwise the GTF attributes.</summary>
    private static IEnumerable<TranscriptReference> TranscriptReferences(
        GffParser.GffRecord record, Dictionary<string, GffParser.GffRecord> parents, GtfFeatureNames names)
    {
        IReadOnlyList<string> parentIds = AttributeValues(record, "Parent");
        if (parentIds.Count == 0)
        {
            if (GtfAttribute(record, names.GeneName) is { } geneName && GtfAttribute(record, names.GeneId) is { } gtfGeneId && GtfAttribute(record, names.TranscriptId) is { } transcriptId)
            {
                yield return new TranscriptReference(transcriptId, gtfGeneId, geneName, GtfAttributeValues(record, names.GeneName.Except(names.GeneId)).FirstOrDefault(value => value.Length > 0), false);
            }

            yield break;
        }

        foreach (string parentId in parentIds)
        {
            if (!parents.TryGetValue(parentId, out GffParser.GffRecord transcript))
            {
                yield return new TranscriptReference(parentId, parentId, null, null, true);
                continue;
            }

            string geneKey = AttributeValues(transcript, "Parent") is [string first, ..] ? first : parentId;
            GffParser.GffRecord gene = parents.GetValueOrDefault(geneKey, transcript);
            string geneId = gene.Attributes.GetValueOrDefault("gene_id", geneKey);
            string? symbol = FirstAttribute(gene, "gene_name", "Name", "gene");
            yield return new TranscriptReference(
                transcript.Attributes.GetValueOrDefault("transcript_id", parentId), geneId, symbol, string.IsNullOrEmpty(symbol) ? null : symbol, true, transcript);
        }
    }

    /// <summary>
    /// Arriba <c>get_gtf_attribute</c>: the text of the attributes is searched for <c>name "</c>, for one name after the other, so the first attribute counts whose name ends with the name, e.g. <c>ref_gene_name</c> (StringTie) for <c>gene_name</c>.
    /// STAR-Fusion does the same with regular expressions (<c>gtf_to_exon_gene_records.pl</c>, <c>gtf_to_gene_spans.pl</c>). Of an attribute that is repeated the first value counts.
    /// </summary>
    private static string? GtfAttribute(GffParser.GffRecord record, IEnumerable<string> names) => GtfAttributeValues(record, names).FirstOrDefault();

    private static IEnumerable<string> GtfAttributeValues(GffParser.GffRecord record, IEnumerable<string> names) =>
        from name in names
        from tag in record.Attributes.Keys // the parser keeps the tags in the order of the line
        where tag.EndsWith(name, StringComparison.Ordinal)
        from value in record.AttributeValues is { } lists && lists.TryGetValue(tag, out IReadOnlyList<string>? values) && values.Count > 0 ? values : [record.Attributes[tag]]
        select value;

    private static string? FirstAttribute(GffParser.GffRecord record, params ReadOnlySpan<string> tags)
    {
        foreach (string tag in tags)
        {
            if (record.Attributes.TryGetValue(tag, out string? value))
            {
                return value;
            }
        }

        return null;
    }

    private static IReadOnlyList<string> AttributeValues(GffParser.GffRecord record, string tag)
    {
        if (record.AttributeValues is { } lists)
        {
            return lists.GetValueOrDefault(tag, []);
        }

        return record.Attributes.TryGetValue(tag, out string? joined) ? joined.Split(',') : [];
    }

    private sealed class GeneBuilder(string geneId, (string? Arriba, string? Star) symbols, string chromosome, bool forward, int order)
    {
        public string GeneId { get; } = geneId;
        public string? Symbol { get; } = symbols.Arriba;
        public string? StarSymbol { get; } = symbols.Star;
        public string Chromosome { get; } = chromosome;
        public bool Forward { get; } = forward;
        public int Order { get; } = order;

        /// <summary>The transcripts with exons in the gene, without the removed ones.</summary>
        public List<TranscriptBuilder> Transcripts { get; } = [];

        /// <summary>The exon records that name the gene, in the order of the file, with those of removed transcripts.</summary>
        public List<(long Start, long End, int Order, TranscriptBuilder Transcript, string TranscriptId)> Exons { get; } = [];

        public long Start { get; private set; } = long.MaxValue;
        public long End { get; private set; } = long.MinValue;
        public bool IsRemoved { get; private set; }

        public void Add(long start, long end, int exonOrder, TranscriptBuilder transcript, string transcriptId)
        {
            Exons.Add((start, end, exonOrder, transcript, transcriptId));
            (Start, End) = (Math.Min(Start, start), Math.Max(End, end));
            if (!Transcripts.Contains(transcript))
            {
                Transcripts.Add(transcript);
            }
        }

        /// <summary>"shrink gene to boundaries of remaining transcripts"; without exons the gene is removed.</summary>
        public void ShrinkToTranscripts()
        {
            var remaining = Exons.FindAll(e => Transcripts.Contains(e.Transcript));
            IsRemoved = remaining.Count == 0;
            if (!IsRemoved)
            {
                (Start, End) = (remaining.Min(e => e.Start), remaining.Max(e => e.End));
            }
        }
    }

    private sealed class TranscriptBuilder(string id, int order, bool forward)
    {
        private readonly SortedSet<long> _stopCodon = [];
        private bool _hasStartCodon;
        private bool _codingEndNotFound;
        private bool _codingStartNotFound;
        private bool _fromGff3;

        public int Order { get; } = order;

        /// <summary>The exon records in the order of the file; <c>TranscriptId</c> has the version of the record: Arriba links exons with each other and with CDS records by the whole identifier (<c>exons_by_transcript_id</c>).</summary>
        public List<(long Start, long End, int Order, int Gene, string TranscriptId)> Exons { get; } = [];
        public List<(long Start, long End, int? Phase, string TranscriptId)> Coding { get; } = [];
        public bool IsCanonical { get; set; }

        public void AddCodingRecord(GffParser.GffRecord record, AnnotatedCodingFeature feature, TranscriptReference reference)
        {
            _fromGff3 |= reference.FromParent;
            _codingEndNotFound |= reference.HasTag(record, "cds_end_NF");
            _codingStartNotFound |= reference.HasTag(record, "cds_start_NF");
            switch (feature)
            {
                case AnnotatedCodingFeature.Cds:
                    Coding.Add((record.Start, record.End, record.Phase, reference.TranscriptId));
                    break;
                case AnnotatedCodingFeature.StartCodon:
                    _hasStartCodon = true;
                    break;
                default:
                    // A record with more than three bases is no codon, and a wrong end must not become millions of positions.
                    for (long position = record.Start; position <= record.End && (long)record.End - record.Start < CodonLength; position++)
                    {
                        _stopCodon.Add(position);
                    }

                    break;
            }
        }

        /// <param name="cdsIncludesStopCodon">Convention of the CDS records; null = GFF3 yes, GTF no.</param>
        /// <param name="startCodonsAnnotated">The annotation has <c>start_codon</c> records.</param>
        /// <param name="readCodon">Reads the bases at sense coordinates; null when the bases are unknown.</param>
        public FusionTranscript Build(bool? cdsIncludesStopCodon, bool startCodonsAnnotated, Func<long[], string?> readCodon)
        {
            // Arriba annotation_record_t::operator<: by end, then start.
            var sorted = Exons.OrderBy(e => e.End).ThenBy(e => e.Start).ToArray();
            var exons = Array.ConvertAll(sorted, e => new FusionExon(e.Start, e.End, 0, 0));
            foreach ((long start, long end, int? _, string transcriptId) in Coding)
            {
                for (int i = 0; i < exons.Length; i++)
                {
                    if (sorted[i].TranscriptId == transcriptId && exons[i].Start <= end && start <= exons[i].End)
                    {
                        exons[i] = exons[i] with { CodingStart = Math.Max(start, exons[i].Start), CodingEnd = Math.Min(end, exons[i].End) };
                    }
                }
            }

            long[] coding = SenseCodingPositions(exons);
            if (_stopCodon.Count == 0 && (cdsIncludesStopCodon ?? _fromGff3) && !_codingEndNotFound && Coding.Count > 0)
            {
                TakeStopCodonFromCds(coding, readCodon);
            }

            if (_stopCodon.Count > 0)
            {
                CutStopCodon(exons);
            }

            var records = new FusionExonRecord[sorted.Length];
            var last = new Dictionary<string, int>(StringComparer.Ordinal);
            for (int i = 0; i < sorted.Length; i++)
            {
                int? previous = last.TryGetValue(sorted[i].TranscriptId, out int before) ? before : null;
                records[i] = new FusionExonRecord(sorted[i].Order, sorted[i].Gene, previous, null);
                if (previous is { } p)
                {
                    records[p] = records[p] with { Next = i };
                }

                last[sorted[i].TranscriptId] = i;
            }

            return new FusionTranscript(id, Order, forward, exons, records, [.. _stopCodon],
                HasStartCodon(startCodonsAnnotated, coding, readCodon), IsCanonical);
        }

        private bool? HasStartCodon(bool startCodonsAnnotated, long[] coding, Func<long[], string?> readCodon)
        {
            if (startCodonsAnnotated)
            {
                return _hasStartCodon;
            }

            if (!_fromGff3 || coding.Length == 0)
            {
                return null;
            }

            // GFF3 files without start_codon records: the CDS starts with the start codon unless it is marked as incomplete.
            return !_codingStartNotFound && FirstCodingPhase() == 0 && coding.Length >= CodonLength
                && readCodon(coding[..CodonLength]) is null or "ATG";
        }

        /// <summary>Coding bases in the direction of transcription; negated positions on the reverse strand.</summary>
        private long[] SenseCodingPositions(FusionExon[] exons)
        {
            var positions = new List<long>();
            foreach (FusionExon exon in exons.Where(e => e.IsCoding))
            {
                for (long position = exon.CodingStart; position <= exon.CodingEnd; position++)
                {
                    positions.Add(forward ? position : -position);
                }
            }

            positions.Sort();
            return [.. positions];
        }

        private int FirstCodingPhase()
        {
            var first = forward ? Coding.MinBy(c => c.Start) : Coding.MaxBy(c => c.End);
            return first.Phase ?? 0;
        }

        private void TakeStopCodonFromCds(long[] coding, Func<long[], string?> readCodon)
        {
            long codingBases = coding.Length - FirstCodingPhase();
            if (codingBases < CodonLength || codingBases % CodonLength != 0)
            {
                return;
            }

            long[] lastCodon = coding[^CodonLength..];
            if (readCodon(lastCodon) is null or "TAA" or "TAG" or "TGA")
            {
                _stopCodon.UnionWith(lastCodon.Select(Math.Abs));
            }
        }

        private void CutStopCodon(FusionExon[] exons)
        {
            for (int i = 0; i < exons.Length; i++)
            {
                if (!exons[i].IsCoding)
                {
                    continue;
                }

                long start = forward ? exons[i].CodingStart : Math.Max(exons[i].CodingStart, _stopCodon.Max + 1);
                long end = forward ? Math.Min(exons[i].CodingEnd, _stopCodon.Min - 1) : exons[i].CodingEnd;
                exons[i] = start <= end
                    ? exons[i] with { CodingStart = start, CodingEnd = end }
                    : exons[i] with { CodingStart = 0, CodingEnd = 0 };
            }
        }
    }

    #endregion

    #region Resolution

    /// <summary>
    /// Resolves a genomic breakpoint pair against annotated isoforms: for every 5' × 3' isoform combination it derives the inputs of
    /// <see cref="AnalyzeBreakpoint"/> and <see cref="PredictFusionProtein"/> and reports the combination that Arriba would report.
    /// <para>
    /// The fusion transcript of a combination is the 5' isoform from its first base to the breakpoint (including the bases of an intron
    /// or intergenic region up to the breakpoint) followed by the 3' isoform from the breakpoint on. Arriba translates retained non-coding
    /// bases; AGFusion (<see cref="FusionTranscriptPair.Protein"/>) splices them out. For a transcript-level breakpoint (RNA-seq) use the
    /// Arriba values, for a DNA breakpoint inside an intron the AGFusion values.
    /// </para>
    /// <para>
    /// The transcribed strands follow from the sides of the breakpoints: the 5' part of a transcript ends at its breakpoint, the 3' part starts there. Arriba predicts the same strands, except when it cannot tell
    /// them and for some read-through events without split reads; <see cref="ResolveFusionTranscripts(ArribaFusionEvent, ArribaRun)"/> takes its events as they are.
    /// </para>
    /// </summary>
    /// <param name="annotation">Gene models that contain both genes.</param>
    /// <param name="gene5Prime">5' fusion partner.</param>
    /// <param name="breakpoint5Prime">Breakpoint in the 5' partner.</param>
    /// <param name="gene3Prime">3' fusion partner.</param>
    /// <param name="breakpoint3Prime">Breakpoint in the 3' partner.</param>
    /// <param name="options">Reference sequence, transcribed segments, non-template bases.</param>
    /// <exception cref="ArgumentNullException">A required argument is null.</exception>
    /// <exception cref="ArgumentException">
    /// A breakpoint is on another contig than its gene, a transcribed segment is not on the retained side of the breakpoint, or the
    /// reference callback returns a sequence of the wrong length.
    /// </exception>
    public static FusionTranscriptResolution ResolveFusionTranscripts(
        FusionGeneAnnotation annotation,
        FusionGene gene5Prime,
        FusionGenomicBreakpoint breakpoint5Prime,
        FusionGene gene3Prime,
        FusionGenomicBreakpoint breakpoint3Prime,
        FusionTranscriptOptions? options = null) =>
        ResolveFusionTranscripts(annotation, gene5Prime, breakpoint5Prime, TranscribedStrandAt(breakpoint5Prime, isFivePrimePartner: true),
            gene3Prime, breakpoint3Prime, TranscribedStrandAt(breakpoint3Prime, isFivePrimePartner: false), options);

    /// <summary>
    /// The same for given transcribed strands (for an event of Arriba see <see cref="ResolveFusionTranscripts(ArribaFusionEvent, ArribaRun)"/>): as in Arriba only the strand decides whether a gene is transcribed in sense orientation and has isoforms.
    /// <para>
    /// Arriba's strands differ from the sides of the breakpoints in two situations. If it cannot predict them (<see cref="FusionTranscribedStrand.Unknown"/>), it reports no isoforms and no reading frame. And for a
    /// read-through event without split reads it can guess that the gene with the lower coordinates is the 5' gene although this gene is on the reverse strand, so that the reads show its end and not its start. Then
    /// it reports the isoforms that fit the reads, and so does this function. The reading frame is <see cref="BreakpointFrameStatus.NotPredicted"/> here, because the position where the 5' part ends is unknown. Arriba
    /// prints no frame either, unless filters have discarded split reads of the event: then it takes the far end of the reads for the junction, or non-template bases for the whole 5' part, for which it names no
    /// isoform. <see cref="GetArribaOutputRows"/> does the same as Arriba.
    /// </para>
    /// </summary>
    /// <param name="annotation">Gene models that contain both genes.</param>
    /// <param name="gene5Prime">5' fusion partner.</param>
    /// <param name="breakpoint5Prime">Breakpoint in the 5' partner.</param>
    /// <param name="transcribedStrand5Prime">Strand that is transcribed in the 5' partner, e.g. <see cref="ArribaFusionEvent.TranscribedStrand1"/>.</param>
    /// <param name="gene3Prime">3' fusion partner.</param>
    /// <param name="breakpoint3Prime">Breakpoint in the 3' partner.</param>
    /// <param name="transcribedStrand3Prime">Strand that is transcribed in the 3' partner.</param>
    /// <param name="options">Reference sequence, transcribed segments, non-template bases.</param>
    /// <exception cref="ArgumentNullException">A required argument is null.</exception>
    /// <exception cref="ArgumentException">
    /// A breakpoint is on another contig than its gene, a transcribed segment is not on the retained side of the breakpoint, or the
    /// reference callback returns a sequence of the wrong length.
    /// </exception>
    public static FusionTranscriptResolution ResolveFusionTranscripts(
        FusionGeneAnnotation annotation,
        FusionGene gene5Prime,
        FusionGenomicBreakpoint breakpoint5Prime,
        FusionTranscribedStrand transcribedStrand5Prime,
        FusionGene gene3Prime,
        FusionGenomicBreakpoint breakpoint3Prime,
        FusionTranscribedStrand transcribedStrand3Prime,
        FusionTranscriptOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(annotation);
        ArgumentNullException.ThrowIfNull(gene5Prime);
        ArgumentNullException.ThrowIfNull(gene3Prime);
        RequireSameContig(gene5Prime, breakpoint5Prime, nameof(breakpoint5Prime));
        RequireSameContig(gene3Prime, breakpoint3Prime, nameof(breakpoint3Prime));
        return ResolveFusionTranscripts(annotation, new FusionPartner(gene5Prime, breakpoint5Prime, transcribedStrand5Prime), new FusionPartner(gene3Prime, breakpoint3Prime, transcribedStrand3Prime),
            options ?? new FusionTranscriptOptions(), isJunctionExact: true);
    }

    /// <summary>For two parts in genes of the annotation; the transcribed segments of the options select the isoforms.</summary>
    private static FusionTranscriptResolution ResolveFusionTranscripts(FusionGeneAnnotation annotation, FusionPartner five, FusionPartner three, FusionTranscriptOptions options, bool isJunctionExact) =>
        ResolveFusionTranscripts(five, three, options, isJunctionExact, (gene, isFivePrime) => isFivePrime
            ? SelectTranscripts(annotation, gene, five.Breakpoint, options.TranscribedSegments5Prime, isFivePrime: true)
            : SelectTranscripts(annotation, gene, three.Breakpoint, options.TranscribedSegments3Prime, isFivePrime: false));

    /// <summary>One of the two parts of a fusion transcript.</summary>
    /// <param name="Gene">The gene; <see langword="null"/>: the breakpoint is in an intergenic region.</param>
    /// <param name="Breakpoint">The breakpoint.</param>
    /// <param name="Strand">The transcribed strand.</param>
    private readonly record struct FusionPartner(FusionGene? Gene, FusionGenomicBreakpoint Breakpoint, FusionTranscribedStrand Strand)
    {
        public string Name => Gene?.GeneName ?? UnknownFusionPartner;
        public string Chromosome => Gene?.Chromosome ?? Breakpoint.Chromosome;
        public BreakpointSite Site => Gene is null ? BreakpointSite.Intergenic : ClassifyArribaSite(Gene, Breakpoint.Position);

        /// <summary>The gene when its own strand is transcribed.</summary>
        public FusionGene? SenseGene => Gene is not null && IsSenseOrientation(Gene, Strand) ? Gene : null;
    }

    /// <param name="five">The 5' part.</param>
    /// <param name="three">The 3' part.</param>
    /// <param name="options">Reference sequence, non-template bases and, for a 3' part without isoform, its transcribed segments.</param>
    /// <param name="isJunctionExact"><see cref="FusionTranscriptResolution.IsJunctionExact"/>.</param>
    /// <param name="selectTranscripts">The isoforms of a gene that is transcribed in sense orientation, as <see cref="BestArribaTranscripts"/> returns them; the argument tells whether it is the 5' gene.</param>
    private static FusionTranscriptResolution ResolveFusionTranscripts(FusionPartner five, FusionPartner three, FusionTranscriptOptions options, bool isJunctionExact,
        Func<FusionGene, bool, List<FusionTranscript>> selectTranscripts)
    {
        FusionGene? sense5 = five.SenseGene, sense3 = three.SenseGene;
        BreakpointSite site3 = three.Site;

        // If a gene is transcribed in sense orientation but retains the wrong end, the breakpoint is not where its part of the transcript ends or starts.
        bool isJunctionKnown = (sense5 is null || five.Strand == TranscribedStrandAt(five.Breakpoint, isFivePrimePartner: true))
            && (sense3 is null || three.Strand == TranscribedStrandAt(three.Breakpoint, isFivePrimePartner: false));
        Dictionary<FusionTranscript, FusionSide> SidesOf(FusionGene gene, long position, bool isFivePrime) =>
            gene.Transcripts.ToDictionary(t => t, t => new FusionSide(gene, t, position, isFivePrime, options.ReferenceSequence));
        Dictionary<FusionTranscript, FusionSide> sides5 = sense5 is not null ? SidesOf(sense5, five.Breakpoint.Position, true) : [];
        Dictionary<FusionTranscript, FusionSide> sides3 = sense5 is not null && sense3 is not null ? SidesOf(sense3, three.Breakpoint.Position, false) : [];

        var pairs = new List<FusionTranscriptPair>(sides5.Count * sides3.Count);
        var byTranscripts = new Dictionary<(FusionTranscript, FusionTranscript), FusionTranscriptPair>();
        foreach ((FusionTranscript t5, FusionTranscript t3) in isJunctionKnown ? SortByArribaSize(sides5.Keys).SelectMany(_ => SortByArribaSize(sides3.Keys), (a, b) => (a, b)) : [])
        {
            FusionTranscriptPair pair = WithFrame(BuildPair(sense5!, sides5[t5], sense3!, sides3[t3], options.NonTemplateBases));
            pairs.Add(pair);
            byTranscripts.Add((t5, t3), pair);
        }

        List<FusionTranscript> best5 = sense5 is not null ? selectTranscripts(sense5, true) : [];
        List<FusionTranscript> best3 = sense3 is not null ? selectTranscripts(sense3, false) : [];
        FusionTranscriptPair? selected = SelectIsoformPair(best5, best3, (t5, t3) => (t5, t3) switch
        {
            (null, _) => null,
            _ when !isJunctionKnown => BuildPairWithoutJunction(sense5!, sides5[t5], three.Name, t3 is null ? null : sides3[t3], site3),
            (_, null) => WithFrame(BuildUnannotatedThreePrimePair(sense5!, sides5[t5], three, site3, options)),
            _ => byTranscripts[(t5, t3)]
        }, p => p?.FrameStatus == BreakpointFrameStatus.InFrame);

        return new FusionTranscriptResolution(five.Site, site3, sense5 is not null, sense3 is not null, pairs, selected, selected?.FrameStatus ?? BreakpointFrameStatus.NotPredicted)
        {
            ThreePrimeTranscript = selected?.ThreePrime ?? best3.FirstOrDefault(), IsJunctionExact = isJunctionExact
        };

        FusionTranscriptPair WithFrame(FusionTranscriptPair pair) => isJunctionExact ? pair : pair with { FrameStatus = BreakpointFrameStatus.NotPredicted, FusionPeptide = null };
    }

    /// <summary>
    /// The loop of <c>write_fusions_to_file</c> over the isoforms that fit the transcript best: they are tried until a pair is in frame, otherwise the last pair counts, which has the largest isoforms
    /// (<see cref="BestArribaTranscripts"/>). A gene without isoform takes part as <see langword="null"/>; without a 3' isoform only the first 5' isoform is tried.
    /// </summary>
    private static T SelectIsoformPair<T>(List<FusionTranscript> fivePrime, List<FusionTranscript> threePrime, Func<FusionTranscript?, FusionTranscript?, T> evaluate, Func<T, bool> isInFrame)
    {
        T result = default!;
        foreach (FusionTranscript? five in fivePrime.DefaultIfEmpty().Take(threePrime.Count == 0 ? 1 : int.MaxValue))
        {
            foreach (FusionTranscript? three in threePrime.DefaultIfEmpty())
            {
                result = evaluate(five, three);
                if (isInFrame(result))
                {
                    return result;
                }
            }
        }

        return result;
    }

    private static void RequireSameContig(FusionGene gene, FusionGenomicBreakpoint breakpoint, string parameter)
    {
        if (breakpoint.Chromosome is null || NormalizeContig(gene.Chromosome) != NormalizeContig(breakpoint.Chromosome))
        {
            throw new ArgumentException(
                $"The breakpoint is on contig '{breakpoint.Chromosome}', gene {gene.GeneName} on '{gene.Chromosome}'.", parameter);
        }
    }

    private static bool IsSenseOrientation(FusionGene gene, FusionTranscribedStrand strand) =>
        strand == (gene.OnForwardStrand ? FusionTranscribedStrand.Forward : FusionTranscribedStrand.Reverse);

    /// <summary>The 5' part of a transcript ends at its breakpoint, the 3' part starts there.</summary>
    private static FusionTranscribedStrand TranscribedStrandAt(FusionGenomicBreakpoint breakpoint, bool isFivePrimePartner) =>
        (breakpoint.Direction == BreakpointDirection.Downstream) == isFivePrimePartner ? FusionTranscribedStrand.Forward : FusionTranscribedStrand.Reverse;

    /// <summary>Arriba <c>sort_best_transcripts_by_size</c>.</summary>
    private static IEnumerable<FusionTranscript> SortByArribaSize(IEnumerable<FusionTranscript> transcripts) =>
        transcripts.OrderByDescending(t => t.CodingLength).ThenByDescending(t => t.End - t.Start).ThenBy(t => t.Order);

    /// <summary>Arriba <c>get_fusion_site</c> (output_fusions.cpp) for a breakpoint and a gene.</summary>
    private static BreakpointSite ClassifyArribaSite(FusionGene gene, long position) => ClassifyArribaSite(gene.Transcripts, gene, (gene.Start, gene.End), position);

    /// <summary>
    /// Arriba <c>get_fusion_site</c> (output_fusions.cpp) for a breakpoint and a set of isoforms with common bounds: intergenic outside of the bounds, intron
    /// without overlapping exon, CDS when any isoform is coding there, otherwise 5'UTR/3'UTR by majority of the isoforms (UTR on a tie,
    /// exon when no isoform with an exon there is coding or the gene is not). Only the exons of the gene count, although a transcript identifier that several genes use has exons of all of them.
    /// </summary>
    private static BreakpointSite ClassifyArribaSite(IReadOnlyList<FusionTranscript> transcripts, FusionGene gene, (long Start, long End) bounds, long position)
    {
        if (position < bounds.Start || position > bounds.End)
        {
            return BreakpointSite.Intergenic;
        }

        bool hasExon = false;
        int before = 0, after = 0;
        foreach (FusionTranscript transcript in transcripts)
        {
            for (int i = 0; i < transcript.Exons.Count; i++)
            {
                FusionExon exon = transcript.Exons[i];
                if (!exon.Contains(position) || transcript.ExonRecords[i].Gene != gene.Order)
                {
                    continue;
                }

                hasExon = true;
                if (exon.IsCoding && exon.CodingStart <= position && position <= exon.CodingEnd)
                {
                    return BreakpointSite.Cds;
                }

                bool codingAbove = exon.IsCoding ? exon.CodingStart > position : transcript.WalkExons(i, ascending: true).Any(e => transcript.Exons[e].IsCoding);
                bool codingBelow = !codingAbove && (exon.IsCoding || transcript.WalkExons(i, ascending: false).Any(e => transcript.Exons[e].IsCoding));
                if (codingAbove || codingBelow)
                {
                    _ = codingAbove == gene.OnForwardStrand ? before++ : after++;
                }
            }
        }

        if (!hasExon)
        {
            return BreakpointSite.Intron;
        }

        if (!gene.IsProteinCoding)
        {
            return BreakpointSite.Exon;
        }

        return (after - before) switch
        {
            > 0 => BreakpointSite.ThreePrimeUtr,
            < 0 => BreakpointSite.FivePrimeUtr,
            _ => after == 0 ? BreakpointSite.Exon : BreakpointSite.Utr,
        };
    }

    /// <summary><c>get_transcripts</c> (<see cref="BestArribaTranscripts"/>) for transcribed bases that are given as genome intervals.</summary>
    private static List<FusionTranscript> SelectTranscripts(
        FusionGeneAnnotation annotation, FusionGene gene, FusionGenomicBreakpoint breakpoint,
        IReadOnlyList<(long Start, long End)>? segments, bool isFivePrime)
    {
        long[] transcribed = TranscribedPositions(breakpoint, segments);

        // The base next to the junction. As in get_fusion_transcript_sequence the 5' part is read in the direction of the transcribed strand and the 3' part away from its breakpoint.
        bool isLast = isFivePrime ? gene.OnForwardStrand : breakpoint.Direction == BreakpointDirection.Downstream;
        int breakpointIndex = isLast ? transcribed.Length - 1 : 0;
        long[] boundaries = annotation.ExonBoundaries(NormalizeContig(gene.Chromosome));
        var exons = gene.Transcripts
            .SelectMany(t => Enumerable.Range(0, t.Exons.Count).Where(i => t.ExonRecords[i].Gene == gene.Order).Select(i => (Transcript: t, Number: i))).ToList();
        int first = SortedSearch.LowerBound(boundaries, transcribed[0]);
        return BestArribaTranscripts(i => transcribed[i], 0, transcribed.Length - 1, breakpointIndex, Enumerable.Range(first, boundaries.Length - first).Select(k =>
            (boundaries[k], k > 0 ? boundaries[k - 1] : (long?)null, exons.Where(e => e.Transcript.Exons[e.Number].Contains(boundaries[k])))));
    }

    /// <summary>
    /// Arriba <c>get_transcripts</c> (output_fusions.cpp): scores every isoform of the gene by how well the transcribed bases match its
    /// exons (+1 per transcribed exonic base, −1 per exonic base that is skipped, +10 when the breakpoint is within 2 bases of a splice
    /// site) and returns those with the best peak score, the largest first and again last.
    /// The candidates are visited in annotation order; Arriba visits them in the order of an <c>unordered_map</c> keyed by address, which
    /// matters only when the UTR/coding preference makes the comparison non-transitive.
    /// </summary>
    /// <param name="transcribed">The transcribed bases: 1-based genome positions, 0 for characters of the transcript sequence without one.</param>
    /// <param name="from">Index of the transcribed base with the lowest position.</param>
    /// <param name="to">Index of the one with the highest position; less than <paramref name="from"/> on the reverse strand.</param>
    /// <param name="breakpoint">Index of the base at the breakpoint.</param>
    /// <param name="regions">
    /// The annotation index from the first transcribed base on: last position of the region, last position of the region before it (<see langword="null"/>: none) and the exons of the gene in the region.
    /// </param>
    private static List<FusionTranscript> BestArribaTranscripts(Func<int, long> transcribed, int from, int to, int breakpoint,
        IEnumerable<(long Key, long? Previous, IEnumerable<(FusionTranscript Transcript, int Number)> Exons)> regions)
    {
        var score = new Dictionary<FusionTranscript, uint>();
        var peak = new SortedDictionary<FusionTranscript, uint>(Comparer<FusionTranscript>.Create((x, y) => x.Order.CompareTo(y.Order)));
        var codingAtBreakpoint = new HashSet<FusionTranscript>();
        var utrBases = new Dictionary<FusionTranscript, uint>();
        int low = Math.Min(from, to), high = Math.Max(from, to), next = from;
        bool IsMoietyLeft() => next >= low && next <= high;
        foreach ((long key, long? previous, IEnumerable<(FusionTranscript, int)> regionExons) in regions)
        {
            if (!IsMoietyLeft())
            {
                break;
            }

            var exons = regionExons.ToList();
            long lastTranscribed = transcribed(to);
            for (; IsMoietyLeft() && transcribed(next) <= key; next += from <= to ? 1 : -1)
            {
                foreach ((FusionTranscript transcript, int number) in exons.Where(e => e.Item1.Exons[e.Item2].Contains(transcribed(next))))
                {
                    ScoreBase(transcript, number, transcribed(next));
                    lastTranscribed = transcribed(next);
                }
            }

            foreach ((FusionTranscript transcript, int number) in exons)
            {
                uint current = score.GetValueOrDefault(transcript);
                peak[transcript] = Math.Max(current, peak.GetValueOrDefault(transcript));

                // The difference is computed as unsigned int in Arriba: an interval beyond the last transcribed base resets the score.
                long exonStart = previous ?? transcript.Exons[number].Start - 1;
                uint skipped = unchecked((uint)(Math.Min(key, transcribed(to)) - Math.Max(lastTranscribed + 1, exonStart) + 1));
                score[transcript] = current - Math.Min(skipped, current);
            }
        }

        var best = new List<FusionTranscript>();
        foreach ((FusionTranscript transcript, uint value) in peak)
        {
            if (best.Count == 0)
            {
                best.Add(transcript);
                continue;
            }

            FusionTranscript top = best[0];
            uint topValue = peak[top];
            bool coding = codingAtBreakpoint.Contains(transcript), topCoding = codingAtBreakpoint.Contains(top);
            uint utr = utrBases.GetValueOrDefault(transcript), topUtr = utrBases.GetValueOrDefault(top);
            if (value == topValue && coding == topCoding)
            {
                best.Add(transcript);
            }
            else if (value > topValue
                || (!topCoding && coding && (value == topValue
                    || (utr > 0 && topUtr > 0 && unchecked(value - utr) >= unchecked(topValue - topUtr)))))
            {
                best.Clear();
                best.Add(transcript);
            }
        }

        if (best.Count == 0 || peak[best[0]] == 0)
        {
            return [];
        }

        List<FusionTranscript> sorted = [.. SortByArribaSize(best)];
        if (sorted.Count > 1)
        {
            sorted.Add(sorted[0]);
        }

        return sorted;

        void ScoreBase(FusionTranscript transcript, int number, long position)
        {
            FusionExon exon = transcript.Exons[number];
            bool isFirst = number == transcript.FirstExon, isLast = number == transcript.LastExon;
            score[transcript] = score.GetValueOrDefault(transcript) + 1;
            if (isFirst || isLast)
            {
                utrBases[transcript] = utrBases.GetValueOrDefault(transcript) + 1;
            }

            if (next != breakpoint)
            {
                return;
            }

            if (exon.IsCoding && exon.CodingStart <= position && position <= exon.CodingEnd)
            {
                codingAtBreakpoint.Add(transcript);
            }

            if ((position - exon.Start <= 2 && !isFirst) || (exon.End - position <= 2 && !isLast))
            {
                score[transcript] += 10;
            }
        }
    }

    private static long[] TranscribedPositions(FusionGenomicBreakpoint breakpoint, IReadOnlyList<(long Start, long End)>? segments)
    {
        var positions = new SortedSet<long> { breakpoint.Position };
        foreach ((long start, long end) in segments ?? [])
        {
            bool retained = breakpoint.Direction == BreakpointDirection.Downstream ? end <= breakpoint.Position : start >= breakpoint.Position;
            if (end < start || !retained)
            {
                throw new ArgumentException(
                    $"Transcribed segment {start}-{end} is not on the retained side of the breakpoint {breakpoint.Position}.", nameof(segments));
            }

            for (long position = start; position <= end; position++)
            {
                positions.Add(position);
            }
        }

        return [.. positions];
    }

    private static FusionTranscriptPair BuildPair(
        FusionGene gene5, FusionSide side5, FusionGene gene3, FusionSide side3, string nonTemplateBases)
    {
        long phase = (side3.CodingOffset - side3.NonCodingGap - side5.NonCodingGap - nonTemplateBases.Length) % CodonLength;
        var breakpoint = new FusionBreakpoint(gene5.GeneName, gene3.GeneName, side5.Site, side3.Site,
            (int)side5.CodingBases, (int)((phase + CodonLength) % CodonLength), side5.StopCodonRetained, (int)side3.RetainedCodingBases);

        string? peptide = side3.Bases is { Positions.Length: > 0 } bases3 ? BuildArribaPeptide(side5, bases3, side3, nonTemplateBases) : null;
        bool codingPotential = side5.HasCompleteCodingAnnotation && side3.HasCompleteCodingAnnotation
            && side5.Location != FusionJunctionLocation.OutsideTranscript && side3.Location != FusionJunctionLocation.OutsideTranscript
            && CodingPotential[(int)side5.Location][(int)side3.Location] == '1';
        var pair = new FusionTranscriptPair(side5.Transcript, side3.Transcript, breakpoint, CallFrame(side5, breakpoint, peptide), peptide,
            side5.Location, side3.Location, codingPotential, (int)side5.CdsJunction, (int)side3.CdsJunction, side5.Cds, side3.Cds, null);
        if (side5.RetainedCdna is { } cdna5 && side3.RetainedCdna is { } cdna3)
        {
            pair = pair with { RetainedFivePrimeCdna = cdna5, RetainedThreePrimeCdna = cdna3 };
        }

        return codingPotential && pair.FivePrimeCds is { } cds5 && pair.ThreePrimeCds is { } cds3
            ? pair with { Protein = PredictFusionProtein(pair.CdsBreakpoint, (cds5, cds3)) }
            : pair;
    }

    /// <summary>
    /// The fusion of a 5' isoform with a 3' part that matches no isoform (antisense, intronic or intergenic reads): the 3' part consists
    /// of the transcribed segments only; without them the frame is unknown.
    /// </summary>
    private static FusionTranscriptPair BuildUnannotatedThreePrimePair(
        FusionGene gene5, FusionSide side5, FusionPartner three, BreakpointSite site3, FusionTranscriptOptions options)
    {
        var breakpoint = new FusionBreakpoint(gene5.GeneName, three.Name, side5.Site, site3, (int)side5.CodingBases, 0,
            side5.StopCodonRetained, ThreePrimeCodingBases: 0);
        BreakpointFrameStatus frame = BreakpointFrameStatus.NotPredicted;
        string? peptide = null;
        if (options.TranscribedSegments3Prime is { Count: > 0 } segments)
        {
            // The 3' part of a fusion transcript starts at the breakpoint, so its strand follows from the direction.
            bool forward = three.Breakpoint.Direction == BreakpointDirection.Upstream;
            long[] positions = TranscribedPositions(three.Breakpoint, segments);
            IEnumerable<(long, long)> sense = forward
                ? positions.Select(p => (p, p))
                : positions.Reverse().Select(p => (-p, -p));
            peptide = options.ReferenceSequence is { } reference
                && ReadTranscribedBases(reference, three.Chromosome, forward, sense) is { } bases3
                ? BuildArribaPeptide(side5, bases3, null, options.NonTemplateBases)
                : null;
            frame = CallFrame(side5, breakpoint, peptide);
        }

        return new FusionTranscriptPair(side5.Transcript, null, breakpoint, frame, peptide, side5.Location,
            FusionJunctionLocation.OutsideTranscript, false, (int)side5.CdsJunction, 0, side5.Cds, null, null);
    }

    /// <summary>The isoforms of an event whose junction is not known, because a gene retains the end that the strand contradicts.</summary>
    private static FusionTranscriptPair BuildPairWithoutJunction(FusionGene gene5, FusionSide side5, string gene3, FusionSide? side3, BreakpointSite site3) =>
        new(side5.Transcript, side3?.Transcript, new FusionBreakpoint(gene5.GeneName, gene3, side5.Site, side3?.Site ?? site3, 0, 0, ThreePrimeCodingBases: 0), BreakpointFrameStatus.NotPredicted, null,
            side5.Location, side3?.Location ?? FusionJunctionLocation.OutsideTranscript, false, 0, 0, side5.Cds, side3?.Cds, null);

    private static BreakpointFrameStatus CallFrame(FusionSide side5, FusionBreakpoint breakpoint, string? peptide)
    {
        if (peptide is not null)
        {
            return ToBreakpointFrameStatus(ClassifyFusionPeptide(peptide));
        }

        return side5.HasUsableStartCodon ? AnalyzeBreakpoint(breakpoint).FrameStatus : BreakpointFrameStatus.NotPredicted;
    }

    /// <summary>
    /// The bases that a reference callback of the caller returns; <see langword="null"/> for an unknown contig, also when the callback throws <see cref="KeyNotFoundException"/>,
    /// as <see cref="IndexedFasta.Fetch(string, long, long, bool)"/> and the indexer of a dictionary do.
    /// </summary>
    private static string? FetchReferenceBases(Func<string, long, long, string?> reference, string contig, long start, long end)
    {
        try
        {
            return reference(contig, start, end);
        }
        catch (KeyNotFoundException)
        {
            return null;
        }
    }

    /// <summary>
    /// Reads genome intervals given in sense coordinates (negated positions on the reverse strand) in the direction of transcription;
    /// <see langword="null"/> when the reference does not know the contig.
    /// </summary>
    private static (string Sequence, long[] Positions)? ReadTranscribedBases(Func<string, long, long, string?> reference, string chromosome,
        bool forward, IEnumerable<(long Start, long End)> senseIntervals)
    {
        var sequence = new StringBuilder();
        var positions = new List<long>();
        foreach ((long senseStart, long senseEnd) in senseIntervals)
        {
            (long start, long end) = forward ? (senseStart, senseEnd) : (-senseEnd, -senseStart);
            string? bases = FetchReferenceBases(reference, chromosome, start, end);
            if (bases is null)
            {
                return null;
            }

            if (bases.Length != end - start + 1)
            {
                throw new ArgumentException($"The reference callback returned {bases.Length} bases for {chromosome}:{start}-{end}.");
            }

            string upper = bases.ToUpperInvariant();
            sequence.Append(forward ? upper : DnaSequence.GetReverseComplementString(upper));
            for (long position = senseStart; position <= senseEnd; position++)
            {
                positions.Add(position);
            }
        }

        return (sequence.ToString(), [.. positions]);
    }

    private static BreakpointFrameStatus ToBreakpointFrameStatus(FusionReadingFrame frame) => frame switch
    {
        FusionReadingFrame.InFrame => BreakpointFrameStatus.InFrame,
        FusionReadingFrame.OutOfFrame => BreakpointFrameStatus.OutOfFrame,
        FusionReadingFrame.StopCodon => BreakpointFrameStatus.StopCodon,
        _ => BreakpointFrameStatus.NotPredicted,
    };

    /// <summary>One isoform cut at its breakpoint. Coordinates with suffix "sense" increase in the direction of transcription.</summary>
    private sealed class FusionSide
    {
        private readonly bool _isFivePrime;
        private readonly long _breakpoint;
        private readonly (long Start, long End)[] _exons;
        private readonly (long Start, long End)[] _coding;
        private readonly long[] _stop;

        public FusionSide(FusionGene gene, FusionTranscript transcript, long position, bool isFivePrime,
            Func<string, long, long, string?>? reference)
        {
            Transcript = transcript;
            _isFivePrime = isFivePrime;
            _breakpoint = transcript.ToSense(position);
            _exons = ToSenseIntervals(transcript, transcript.Exons.Select(e => (e.Start, e.End)));
            _coding = ToSenseIntervals(transcript, transcript.Exons.Where(e => e.IsCoding).Select(e => (e.CodingStart, e.CodingEnd)));
            _stop = [.. (transcript.StopCodon.Count > 0 ? transcript.StopCodon.Select(transcript.ToSense) : BasesAfterCds()).Order()];

            Retained = RetainedIntervals();

            // Arriba reads three contiguous genome bases at the CDS start and gives up when they are not ATG.
            HasUsableStartCodon = transcript.HasStartCodon != false && _coding.Length > 0 && _coding[0].End - _coding[0].Start + 1 >= CodonLength;
            if (reference is not null)
            {
                Bases = LoadBases(gene.Chromosome, reference, out string? cds, out bool? startsWithAtg, out Dictionary<long, char> protein);
                (Cds, HasUsableStartCodon, ReferenceProtein) = (cds, startsWithAtg ?? HasUsableStartCodon, protein);
            }

            Site = ClassifyArribaSite([transcript], gene, (transcript.Start, transcript.End), position);
            long codingBefore = _coding.Sum(c => Overlap(c, (long.MinValue, _breakpoint)));
            if (isFivePrime)
            {
                CodingBases = codingBefore;
                long lastCoding = _coding.Where(c => c.Start <= _breakpoint).Select(c => Math.Min(c.End, _breakpoint)).DefaultIfEmpty(long.MaxValue).Last();
                NonCodingGap = CodingBases == 0 ? 0 : Retained.Sum(r => Overlap(r, (lastCoding + 1, _breakpoint)));
                StopCodonRetained = _coding.Length > 0 && _stop.Length == CodonLength && _stop[^1] <= _breakpoint;
            }
            else
            {
                CodingOffset = _coding.Sum(c => Overlap(c, (long.MinValue, _breakpoint - 1)));
                // Without start codon the reading frame of the 3' gene is unknown (get_reading_frame returns -1): nothing is in frame.
                RetainedCodingBases = HasUsableStartCodon ? transcript.CodingLength - CodingOffset : 0;
                long firstCoding = _coding.Where(c => c.End >= _breakpoint).Select(c => Math.Max(c.Start, _breakpoint)).FirstOrDefault(long.MinValue);
                NonCodingGap = RetainedCodingBases == 0 ? 0 : Retained.Sum(r => Overlap(r, (_breakpoint, firstCoding - 1)));
            }

            // pyensembl, which AGFusion reads the annotation with, has no coding sequence for a transcript with a part of a stop codon only.
            bool hasStopCodon = transcript.StopCodon.Count == CodonLength;
            var cdsWithStop = MergeAdjacent([.. _coding, .. hasStopCodon ? transcript.StopCodon.Select(transcript.ToSense).Select(p => (p, p)) : []]);
            CdsJunction = cdsWithStop.Sum(c => Overlap(c, (long.MinValue, isFivePrime ? _breakpoint : _breakpoint - 1)));
            HasCompleteCodingAnnotation = transcript.HasStartCodon == true && hasStopCodon && _coding.Length > 0;
            Location = ClassifyAgFusionLocation(cdsWithStop);
            if (Bases is { Sequence: var bases } && Location != FusionJunctionLocation.OutsideTranscript)
            {
                // Bases holds the exons up to the breakpoint, then intron bases (5'), or intron bases, then the exons behind it (3').
                int exonic = (int)_exons.Sum(e => Overlap(e, isFivePrime ? (long.MinValue, _breakpoint) : (_breakpoint, long.MaxValue)));
                RetainedCdna = isFivePrime ? bases[..exonic] : bases[^exonic..];
            }
        }

        public FusionTranscript Transcript { get; }
        public BreakpointSite Site { get; }
        public FusionJunctionLocation Location { get; }

        /// <summary>Transcribed intervals in sense coordinates; the interval next to the junction includes retained non-exonic bases.</summary>
        public IReadOnlyList<(long Start, long End)> Retained { get; }

        /// <summary>5' side: coding bases up to the breakpoint.</summary>
        public long CodingBases { get; }

        /// <summary>3' side: coding bases before the breakpoint.</summary>
        public long CodingOffset { get; }

        /// <summary>3' side: coding bases from the breakpoint on.</summary>
        public long RetainedCodingBases { get; }

        /// <summary>Retained non-coding bases between the junction and the nearest retained coding base.</summary>
        public long NonCodingGap { get; }

        public bool StopCodonRetained { get; }
        public long CdsJunction { get; }
        public bool HasCompleteCodingAnnotation { get; }

        /// <summary>Transcribed bases (sense strand) with their sense coordinate; null without reference sequence.</summary>
        public (string Sequence, long[] Positions)? Bases { get; }
        public string? Cds { get; }

        /// <summary>The exon bases of the transcript in the fusion; null without reference sequence or when the breakpoint lies outside the transcript.</summary>
        public string? RetainedCdna { get; }

        /// <summary>
        /// The three genome bases at the CDS start read ATG (Arriba does not splice them); without reference sequence: a start codon is not
        /// ruled out by the annotation.
        /// </summary>
        public bool HasUsableStartCodon { get; }

        /// <summary>Amino acid of the wild-type protein by sense coordinate of the last base of its codon.</summary>
        public IReadOnlyDictionary<long, char> ReferenceProtein { get; } = new Dictionary<long, char>();
        public long CodingStart => _coding[0].Start;
        public bool HasTranscribedCodingBase => _coding.Any(c => Retained.Any(r => Overlap(c, r) > 0));

        private static (long Start, long End)[] ToSenseIntervals(FusionTranscript transcript, IEnumerable<(long Start, long End)> intervals) =>
            [.. intervals.Select(i => transcript.OnForwardStrand ? i : (-i.End, -i.Start)).OrderBy(i => i.Item1)];

        private static long Overlap((long Start, long End) x, (long Start, long End) y) =>
            Math.Max(0, Math.Min(x.End, y.End) - Math.Max(x.Start, y.Start) + 1);

        /// <summary>The spliced bases that follow the CDS: the stop codon of an annotation without stop_codon records.</summary>
        private IEnumerable<long> BasesAfterCds()
        {
            if (_coding.Length == 0)
            {
                return [];
            }

            long codingEnd = _coding[^1].End;
            return _exons.Where(e => e.End > codingEnd)
                .SelectMany(e => Enumerable.Range(0, CodonLength).Select(k => Math.Max(e.Start, codingEnd + 1) + k).Where(p => p <= e.End))
                .Take(CodonLength);
        }

        private List<(long Start, long End)> RetainedIntervals()
        {
            var retained = new List<(long Start, long End)>();
            if (_isFivePrime)
            {
                retained.AddRange(_exons.Where(e => e.Start <= _breakpoint).Select(e => (e.Start, Math.Min(e.End, _breakpoint))));
                if (retained.Count > 0 && retained[^1].End < _breakpoint)
                {
                    retained.Add((retained[^1].End + 1, _breakpoint));
                }
            }
            else
            {
                retained.AddRange(_exons.Where(e => e.End >= _breakpoint).Select(e => (Math.Max(e.Start, _breakpoint), e.End)));
                if (retained.Count > 0 && retained[0].Start > _breakpoint)
                {
                    retained.Insert(0, (_breakpoint, retained[0].Start - 1));
                }
            }

            return retained;
        }

        /// <summary>
        /// AGFusion <c>_fetch_transcript_cdna</c> + <c>predict_effect</c> (model.py), including two peculiarities of the original: a
        /// junction on the first base of a 5' exon or on the last base of a 3' exon counts as not reaching/passing that exon, and an intron
        /// between CDS segments is labelled <c>intron (cds)</c> only by the condition reproduced below (strand dependent).
        /// </summary>
        private FusionJunctionLocation ClassifyAgFusionLocation(List<(long Start, long End)> cds)
        {
            if (_breakpoint < _exons[0].Start || _breakpoint > _exons[^1].End)
            {
                return FusionJunctionLocation.OutsideTranscript;
            }

            bool inIntron = !_exons.Any(e => e.Start <= _breakpoint && _breakpoint <= e.End);
            bool complete = Transcript.HasStartCodon == true && Transcript.StopCodon.Count == CodonLength
                && cds.Sum(c => c.End - c.Start + 1) % CodonLength == 0;
            if (!complete)
            {
                return inIntron ? FusionJunctionLocation.Intron : FusionJunctionLocation.Exon;
            }

            if (inIntron)
            {
                return ClassifyAgFusionIntron(cds);
            }

            long junction = 0;
            foreach ((long start, long end) in _exons)
            {
                if (_breakpoint >= end)
                {
                    junction += end - start + 1;
                }
                else if (_breakpoint > start)
                {
                    junction += _breakpoint - start + (_isFivePrime ? 1 : 0);
                }
            }

            long length = _exons.Sum(e => e.End - e.Start + 1);
            long utr5 = _exons.Sum(e => Overlap(e, (long.MinValue, cds[0].Start - 1)));
            long utr3 = _exons.Sum(e => Overlap(e, (cds[^1].End + 1, long.MaxValue)));
            if (length - junction <= utr3)
            {
                return length - junction == utr3 ? FusionJunctionLocation.ThreePrimeUtrStart : FusionJunctionLocation.ThreePrimeUtr;
            }

            if (junction <= utr5)
            {
                return junction == utr5 ? FusionJunctionLocation.FivePrimeUtrEnd : FusionJunctionLocation.FivePrimeUtr;
            }

            if (_breakpoint == cds[0].Start)
            {
                return FusionJunctionLocation.CdsStart;
            }

            if (_breakpoint == cds[^1].End)
            {
                return FusionJunctionLocation.CdsEnd;
            }

            return cds.Exists(c => c.Start <= _breakpoint && _breakpoint <= c.End) ? FusionJunctionLocation.Cds : FusionJunctionLocation.Exon;
        }

        private FusionJunctionLocation ClassifyAgFusionIntron(List<(long Start, long End)> cds)
        {
            int last = cds.Count - 1;
            for (int n = 0; n <= last; n++)
            {
                if (n == 0 && _breakpoint < cds[0].Start)
                {
                    return FusionJunctionLocation.IntronBeforeCds;
                }

                if (n == last && _breakpoint > cds[last].End)
                {
                    return FusionJunctionLocation.IntronAfterCds;
                }

                // junction < cds[n].low || junction > cds[n + 1].high, in genome coordinates.
                if (n != 0 && n != last && (Transcript.OnForwardStrand
                        ? _breakpoint < cds[n].Start || _breakpoint > cds[n + 1].End
                        : _breakpoint > cds[n].End || _breakpoint < cds[n + 1].Start))
                {
                    return FusionJunctionLocation.IntronCds;
                }
            }

            return FusionJunctionLocation.Intron;
        }

        private (string, long[])? LoadBases(string chromosome, Func<string, long, long, string?> reference,
            out string? cds, out bool? startsWithAtg, out Dictionary<long, char> protein)
        {
            cds = null;
            startsWithAtg = null;
            protein = [];
            if (_coding.Length > 0)
            {
                if (Read(_coding) is not { } coding)
                {
                    return null;
                }

                startsWithAtg = StartsWithAtg();
                protein = TranslateArribaReference(coding);

                if (_stop.Length == CodonLength && Read(_stop.Select(p => (p, p))) is { } stop
                    && (Transcript.StopCodon.Count > 0 || TranslateArribaCodon(stop.Sequence) == StopCodonSymbol))
                {
                    cds = coding.Sequence + stop.Sequence;
                }
                else
                {
                    cds = coding.Sequence;
                }
            }

            return Read(Retained);

            (string Sequence, long[] Positions)? Read(IEnumerable<(long Start, long End)> intervals) =>
                ReadTranscribedBases(reference, chromosome, Transcript.OnForwardStrand, intervals);

            // Three bases of the genome also where the first coding exon is shorter; the contig can end before (substr then gives fewer bases on the forward strand and ends the original on the reverse strand).
            bool StartsWithAtg() =>
                Transcript.OnForwardStrand ? IsCodon(CodingStart, "ATG") : -CodingStart >= CodonLength && IsCodon(-CodingStart - CodonLength + 1, "CAT");

            bool IsCodon(long start, string codon) => string.Equals(FetchReferenceBases(reference, chromosome, start, start + CodonLength - 1), codon, StringComparison.OrdinalIgnoreCase);
        }
    }

    /// <summary>
    /// Arriba <c>get_fusion_peptide_sequence</c> (annotate_protein_domains.cpp) for the fusion transcript of an isoform pair
    /// (<see cref="TranslateArribaTranscript"/>). Returns <see langword="null"/> when the 5' bases are unknown and <c>.</c> when the 5' part has no translatable coding region.
    /// </summary>
    private static string? BuildArribaPeptide(
        FusionSide side5, (string Sequence, long[] Positions) bases3, FusionSide? side3, string nonTemplateBases)
    {
        if (side5.Bases is not { } bases5)
        {
            return null;
        }

        if (!side5.HasUsableStartCodon || !side5.HasTranscribedCodingBase)
        {
            return ".";
        }

        // transcript_sequence = 5' part | [non-template bases |] 3' part; as in Arriba an unknown base is a question mark.
        string junction = nonTemplateBases.Length == 0 ? "|" : $"|{nonTemplateBases.ToUpperInvariant()}|";
        string sequence = (bases5.Sequence + junction + bases3.Sequence).Replace('N', '?');
        int start3 = bases5.Sequence.Length + junction.Length;
        IReadOnlyDictionary<long, char> protein3 = side3 is { HasUsableStartCodon: true, HasTranscribedCodingBase: true } ? side3.ReferenceProtein : new Dictionary<long, char>();

        // The 5' part starts at the first base of the isoform, so translation starts at the first coding base. A 3' isoform is complete up to its last base, and fill_gaps_in_fusion_transcript_sequence puts the mark $ behind it;
        // reads without an isoform end with their last base, which is not translated then.
        int end3 = side3 is null ? sequence.Length - 1 : sequence.Length;
        return TranslateArribaTranscript(sequence, Array.FindIndex(bases5.Positions, p => p >= side5.CodingStart), bases5.Sequence.Length - 1, start3, end3,
            i => i < start3 ? side5.ReferenceProtein.GetValueOrDefault(bases5.Positions[i]) : protein3.GetValueOrDefault(bases3.Positions[i - start3]));
    }

    /// <summary>
    /// The translation of <c>get_fusion_peptide_sequence</c>: from the first coding base of the 5' part through the junction to a stop codon in the 3' part; residues that differ from
    /// the wild-type protein of their gene, junction-spanning codons and everything out of frame are lower case, <c>|</c> marks the end
    /// of the 5' part and, with non-template bases, the start of the 3' part. <c>.</c> when nothing is translated.
    /// </summary>
    /// <param name="sequence">The fusion transcript. Letters <c>ACGT</c> of either case and <c>?</c> (unknown base) are translated, other characters skipped.</param>
    /// <param name="start">Index of the first coding base.</param>
    /// <param name="end5">Index of the last character of the 5' part.</param>
    /// <param name="start3">Index of the first character of the 3' part: <paramref name="end5"/> + 2 without non-template bases.</param>
    /// <param name="end3">Index of the last character, which is not translated (<c>position &lt; transcription_3_end</c>). In Arriba it is the mark <c>$</c> where the 3' part reaches the end of its isoform, otherwise a base or a bracket.</param>
    /// <param name="wildType">The residue of the wild-type protein whose codon ends at an index of the 5' or 3' part; <c>'\0'</c>: none.</param>
    private static string TranslateArribaTranscript(string sequence, int start, int end5, int start3, int end3, Func<int, char> wildType)
    {
        var peptide = new StringBuilder((sequence.Length / CodonLength) + 2);
        var codon = new StringBuilder(CodonLength);
        int codon5Bases = 0, codon3Bases = 0;
        for (int i = start; i < end3; i++)
        {
            if (sequence[i] is 'A' or 'C' or 'G' or 'T' or 'a' or 'c' or 'g' or 't' or '?')
            {
                if (codon.Length == 0)
                {
                    codon5Bases = codon3Bases = 0;
                }

                if (i <= end5)
                {
                    codon5Bases++;
                }
                else if (i >= start3)
                {
                    codon3Bases++;
                }

                codon.Append(sequence[i]);
            }

            if (codon.Length == CodonLength)
            {
                char aminoAcid = TranslateArribaCodon(codon.ToString());
                codon.Clear();
                bool isWithinOnePart = (i <= end5 && codon5Bases == CodonLength) || (i >= start3 && codon3Bases == CodonLength);
                peptide.Append(isWithinOnePart && wildType(i) == aminoAcid ? aminoAcid : char.ToLowerInvariant(aminoAcid));
                if (codon3Bases >= 2 && aminoAcid == StopCodonSymbol)
                {
                    break;
                }
            }

            if ((i == end5 && codon.Length <= 1) || (codon5Bases == 2 && codon.Length == 0))
            {
                MarkJunction();
            }

            if (start3 > end5 + 2 && ((i + 2 == start3 && codon.Length <= 1) || (codon3Bases == 1 && codon.Length == 0)))
            {
                MarkJunction();
            }
        }

        return peptide.Length == 0 ? "." : peptide.ToString();

        void MarkJunction()
        {
            if (peptide.Length == 0 || peptide[^1] != '|')
            {
                peptide.Append('|');
            }
        }
    }

    /// <summary><c>translate_reference_protein</c>: the residues of the wild-type protein by the sense coordinate of the last base of their codon.</summary>
    /// <param name="coding">The coding bases as <see cref="ReadTranscribedBases"/> returns them.</param>
    private static Dictionary<long, char> TranslateArribaReference((string Sequence, long[] Positions) coding)
    {
        var protein = new Dictionary<long, char>();
        for (int i = CodonLength - 1; i < coding.Positions.Length; i += CodonLength)
        {
            protein[coding.Positions[i]] = TranslateArribaCodon(coding.Sequence.AsSpan(i - CodonLength + 1, CodonLength));
        }

        return protein;
    }

    /// <summary>Arriba <c>dna_to_protein</c>: standard genetic code; <c>?</c> when an unknown base leaves the residue open (<c>GC?</c> is alanine).</summary>
    private static char TranslateArribaCodon(ReadOnlySpan<char> codon)
    {
        Span<char> clean = stackalloc char[CodonLength];
        for (int i = 0; i < clean.Length; i++)
        {
            char c = char.ToUpperInvariant(codon[i]);
            clean[i] = c is 'A' or 'C' or 'G' or 'T' ? c : 'N';
        }

        char aminoAcid = GeneticCode.Standard.Translate(clean.ToString());
        return aminoAcid == 'X' ? '?' : aminoAcid;
    }

    #endregion

    #endregion
}
