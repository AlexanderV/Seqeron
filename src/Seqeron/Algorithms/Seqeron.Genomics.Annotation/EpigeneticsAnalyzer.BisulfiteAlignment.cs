using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Core;
using System.Text;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Annotation;

// EPIGEN-BISULF-001 — the Bismark aligner stage in front of the methylation caller: in-silico C->T / G->A converted reference, the four
// read/genome conversion combinations (OT, OB, CTOT, CTOB), Bowtie 2 as the engine (the library's own Bowtie 2 port,
// SequenceAssembler.Bowtie2ReferenceIndex) and Bismark's unique-best-hit rule (check_results_single_end), handing over to
// CalculateMethylationFromBisulfite.
public static partial class EpigeneticsAnalyzer
{
    #region Types

    /// <summary>The library preparation, which fixes the alignment instances Bismark runs (<c>--directional</c> default, <c>--non_directional</c>, <c>--pbat</c>).</summary>
    public enum BisulfiteLibrary
    {
        /// <summary>Reads come from the original top (OT) or bottom (OB) strand only: two instances (CT read vs CT / GA genome).</summary>
        Directional,

        /// <summary>All four strands (OT, OB, CTOT, CTOB): four instances.</summary>
        NonDirectional,

        /// <summary>Post-bisulfite adapter tagging: the reads are the complements of the original strands (CTOT, CTOB): two instances (GA read vs CT / GA genome).</summary>
        Pbat,
    }

    /// <summary>The strand a read was aligned to, named by Bismark's alignment index (read conversion / genome conversion).</summary>
    public enum BisulfiteStrand
    {
        /// <summary>Index 0: C-to-T converted read vs C-to-T converted genome, forward alignment — original top strand.</summary>
        OT = 0,

        /// <summary>Index 1: C-to-T converted read vs G-to-A converted genome, reverse-complement alignment — original bottom strand.</summary>
        OB = 1,

        /// <summary>Index 2: G-to-A converted read vs C-to-T converted genome, reverse-complement alignment — complementary to the original top strand.</summary>
        CTOT = 2,

        /// <summary>Index 3: G-to-A converted read vs G-to-A converted genome, forward alignment — complementary to the original bottom strand.</summary>
        CTOB = 3,
    }

    /// <summary>Outcome of the alignment of one read (the categories of Bismark's mapping report).</summary>
    public enum BisulfiteAlignmentStatus
    {
        /// <summary>A unique best alignment was found.</summary>
        Unique,

        /// <summary>No instance produced a valid alignment ("Sequences with no alignments under any condition").</summary>
        Unaligned,

        /// <summary>The best alignment score is shared by two alignments ("Sequences did not map uniquely").</summary>
        Ambiguous,

        /// <summary>The unique alignment lies within two bases of a chromosome end, where Bismark cannot extract the context bases and discards the read.</summary>
        ContextUnavailable,
    }

    /// <summary>Encoding of the read qualities (Bismark <c>--phred33-quals</c> default, <c>--phred64-quals</c>).</summary>
    public enum BisulfiteQualityEncoding
    {
        /// <summary>Phred+33 (Sanger / Illumina 1.8+).</summary>
        Phred33,

        /// <summary>Phred+64 (Illumina 1.3-1.7): converted to Phred+33 before the alignment, as Bowtie 2 does when it parses the read.</summary>
        Phred64,
    }

    /// <summary>A read to align (single-end).</summary>
    /// <param name="Name">Read name; spaces and tabs become underscores, as Bismark does. It also seeds Bowtie 2's pseudo-random tie breaking.</param>
    /// <param name="Sequence">Read bases (case-insensitive).</param>
    /// <param name="Qualities">Phred+33 qualities, or <c>null</c>. They do not enter the score (<c>--ignore-quals</c>, as Bismark) but they seed Bowtie 2's random stream.</param>
    public readonly record struct BisulfiteReadInput(string Name, string Sequence, string? Qualities = null);

    /// <summary>
    /// A reference prepared for bisulfite alignment: the forward strand converted in silico C→T and G→A (Bismark's <c>Bisulfite_Genome/CT_conversion</c> and
    /// <c>GA_conversion</c>), all chromosomes in one Bowtie 2 reference record as in a Bowtie 2 index (no alignment can straddle two chromosomes).
    /// </summary>
    public sealed class BisulfiteGenome
    {
        // Default separator between chromosomes in the joined reference. A run of N is removed from the Bowtie 2 index text (so no seed or exact hit can cross it) and every column over it
        // costs --np 1 against the --n-ceil budget, which an alignment cannot afford for this length.
        private const int DefaultSpacerLength = 1000;

        private readonly string[] _names;
        private readonly string[] _sequences;
        private readonly int[] _offsets;
        private readonly Lazy<SequenceAssembler.Bowtie2ReferenceIndex> _ctIndex;
        private readonly Lazy<SequenceAssembler.Bowtie2ReferenceIndex> _gaIndex;

        /// <summary>Builds the converted references.</summary>
        /// <param name="chromosomes">Named chromosomes (names must be unique; empty sequences are skipped, as Bismark does). Case-insensitive; any character other than A, C, G, T acts as N.</param>
        /// <param name="spacerLength">Length of the N run joining two chromosomes (default 1000). Paired-end alignment needs a spacer longer than the maximum fragment length
        /// (<see cref="BisulfiteAlignmentOptions.MaxFragmentLength"/>, <c>-X</c>), so that no pair can span two chromosomes; build the genome with a larger spacer for a larger <c>-X</c>.</param>
        /// <exception cref="ArgumentNullException"><paramref name="chromosomes"/> is null.</exception>
        /// <exception cref="ArgumentException">A name is empty or duplicated, or no chromosome has bases.</exception>
        /// <param name="slam">
        /// <c>bismark_genome_preparation --slam</c> / <c>bismark --slam</c> (SLAM-seq): the two converted genomes are T-&gt;C (instead of C-&gt;T) and A-&gt;G (instead of G-&gt;A), the reads are converted the same way and the
        /// methylation call counts T that stayed T (<c>z</c>) and T read as C (<c>Z</c>) instead of the cytosine contexts (<c>methylation_call_slam</c>). As in Bismark a genome prepared in this mode is not
        /// distinguishable from a bisulfite one by its files; here the mode is a property of the genome object and every downstream step (alignment, SAM, report, extractor files) follows it.
        /// </param>
        /// <exception cref="ArgumentOutOfRangeException"><paramref name="spacerLength"/> is not positive.</exception>
        public BisulfiteGenome(IEnumerable<KeyValuePair<string, string>> chromosomes, int spacerLength = DefaultSpacerLength, bool slam = false)
        {
            ArgumentNullException.ThrowIfNull(chromosomes);
            ArgumentOutOfRangeException.ThrowIfLessThan(spacerLength, 1);
            SpacerLength = spacerLength;
            Slam = slam;
            var names = new List<string>();
            var sequences = new List<string>();
            var seen = new HashSet<string>(StringComparer.Ordinal);
            foreach (var (name, sequence) in chromosomes)
            {
                if (string.IsNullOrEmpty(name) || !seen.Add(name))
                    throw new ArgumentException("Chromosome names must be non-empty and unique.", nameof(chromosomes));
                if (string.IsNullOrEmpty(sequence))
                    continue;
                names.Add(name);
                sequences.Add(SequenceExtensions.ToUpperAscii(sequence));
            }

            if (names.Count == 0)
                throw new ArgumentException("The genome has no bases.", nameof(chromosomes));

            _names = [.. names];
            _sequences = [.. sequences];
            _offsets = new int[_names.Length];
            var ct = new StringBuilder();
            var ga = new StringBuilder();
            for (int i = 0; i < _names.Length; i++)
            {
                if (i > 0)
                {
                    ct.Append('N', SpacerLength);
                    ga.Append('N', SpacerLength);
                }
                _offsets[i] = ct.Length;
                ct.Append(ConvertForward(_sequences[i], slam));
                ga.Append(ConvertReverse(_sequences[i], slam));
            }

            CtConverted = ct.ToString();
            GaConverted = ga.ToString();
            // bismark_genome_preparation runs bowtie2-build once per converted genome; the index is built on first use and shared by every read, pair and call.
            _ctIndex = new Lazy<SequenceAssembler.Bowtie2ReferenceIndex>(() => new SequenceAssembler.Bowtie2ReferenceIndex(CtConverted), LazyThreadSafetyMode.ExecutionAndPublication);
            _gaIndex = new Lazy<SequenceAssembler.Bowtie2ReferenceIndex>(() => new SequenceAssembler.Bowtie2ReferenceIndex(GaConverted), LazyThreadSafetyMode.ExecutionAndPublication);
        }

        /// <summary>A single-chromosome genome.</summary>
        public BisulfiteGenome(string name, string sequence) : this([new KeyValuePair<string, string>(name, sequence)])
        {
        }

        /// <summary>Whether the genome was prepared for SLAM-seq (<c>--slam</c>): T-&gt;C and A-&gt;G converted references; see the constructor.</summary>
        public bool Slam { get; }

        /// <summary>Length of the N run between two chromosomes of the joined reference.</summary>
        public int SpacerLength { get; }

        /// <summary>Chromosome names in input order.</summary>
        public IReadOnlyList<string> ChromosomeNames => _names;

        /// <summary>The (upper-case) sequence of a chromosome.</summary>
        /// <exception cref="KeyNotFoundException">Unknown chromosome.</exception>
        public string GetChromosome(string name)
        {
            int index = Array.IndexOf(_names, name);
            return index < 0 ? throw new KeyNotFoundException($"Unknown chromosome '{name}'.") : _sequences[index];
        }

        internal string CtConverted { get; }

        internal string GaConverted { get; }

        // The Bowtie 2 index of the C->T (Bismark's CT_conversion) or G->A (GA_conversion) genome, built once.
        internal SequenceAssembler.Bowtie2ReferenceIndex Index(bool ctGenome) => (ctGenome ? _ctIndex : _gaIndex).Value;

        // Chromosome that owns joined coordinate p; a start inside a spacer (an alignment hanging off the left end of the next chromosome) belongs to the next chromosome (negative local position).
        internal (int Chromosome, int Local) Locate(int joined)
        {
            int k = Array.BinarySearch(_offsets, joined);
            if (k < 0)
                k = ~k - 1;
            if (k < 0)
                return (0, joined);
            if (joined >= _offsets[k] + _sequences[k].Length && k + 1 < _names.Length)
                return (k + 1, joined - _offsets[k + 1]);
            return (k, joined - _offsets[k]);
        }

        internal int Length(int chromosome) => _sequences[chromosome].Length;

        internal string Sequence(int chromosome) => _sequences[chromosome];
    }

    /// <summary>Options of <see cref="AlignBisulfiteReads"/>. The defaults are those of <c>bismark --bowtie2</c>.</summary>
    public sealed record BisulfiteAlignmentOptions
    {
        /// <summary>Library type; default directional (Bismark's default).</summary>
        public BisulfiteLibrary Library { get; init; } = BisulfiteLibrary.Directional;

        /// <summary>
        /// Bismark <c>--score_min</c>: the minimum alignment score as a function of the read length. End-to-end alignment takes the linear form <c>L,intercept,slope</c> only,
        /// <see cref="Local"/> alignment the logarithmic form <c>G,intercept,slope</c> only, as Bismark requires. <c>null</c> = Bismark's default for the mode:
        /// <c>L,0,-0.2</c> end-to-end, <c>G,20,8</c> local.
        /// </summary>
        public SequenceAssembler.BowtieFunction? ScoreMin { get; init; }

        /// <summary>
        /// Bismark <c>--local</c>: Bowtie 2 local alignment (<c>--ma 2</c>, soft-clipped ends, <c>--score_min G,20,8</c>) instead of end-to-end, with Bismark's local-mode MAPQ table.
        /// Available for single-end reads and for pairs (<see cref="AlignBisulfiteReadPairs"/>, Bowtie 2 pair mode with local scoring).
        /// </summary>
        public bool Local { get; init; }

        /// <summary>
        /// Bismark <c>--icpc</c>: truncate read identifiers at the first space or tab (the comment of a FastQ header) instead of replacing runs of spaces and tabs by <c>_</c> (the default).
        /// The reported <see cref="BisulfiteReadAlignment.ReadName"/> / <see cref="BisulfitePairAlignment.PairName"/> is the truncated name. It is meant for mates that were mapped separately in single-end mode and
        /// re-paired afterwards, which need the identical identifier.
        /// </summary>
        public bool Icpc { get; init; }

        internal SequenceAssembler.BowtieFunction EffectiveScoreMin => ScoreMin ?? (Local ? new('G', 20.0, 8.0) : new('L', 0.0, -0.2));

        internal void ValidateScoreMin()
        {
            char type = EffectiveScoreMin.Type;
            if (Local ? type != 'G' : type != 'L')
                throw new ArgumentException(Local
                    ? "In --local mode Bismark requires a score function of the form G,intercept,slope."
                    : "Bismark requires an end-to-end score function of the form L,intercept,slope.");
        }

        /// <summary>
        /// Bowtie 2 search parameters (<c>-L</c>, <c>-N</c>, <c>-D</c>, <c>-R</c>, <c>-i</c>; Bismark <c>-L</c>/<c>-N</c>/<c>-D</c>/<c>-R</c>); <c>null</c> = the <c>--sensitive</c> defaults Bismark runs with.
        /// <see cref="SequenceAssembler.Bowtie2SearchOptions.NoForward"/>, <see cref="SequenceAssembler.Bowtie2SearchOptions.NoReverse"/> and the reporting options are set per instance.
        /// </summary>
        public SequenceAssembler.Bowtie2SearchOptions? Search { get; init; }

        /// <summary>Bismark <c>--rdg</c> (read gap open, extend); default 5,3.</summary>
        public (int Open, int Extend) ReadGap { get; init; } = (5, 3);

        /// <summary>Bismark <c>--rfg</c> (reference gap open, extend); default 5,3.</summary>
        public (int Open, int Extend) ReferenceGap { get; init; } = (5, 3);

        /// <summary>Quality encoding of the supplied qualities (<c>--phred33-quals</c> default, <c>--phred64-quals</c>).</summary>
        public BisulfiteQualityEncoding QualityEncoding { get; init; } = BisulfiteQualityEncoding.Phred33;

        /// <summary>Bismark <c>-I/--minins</c>: minimum fragment length of a valid pair (paired-end only); default 0.</summary>
        public int MinFragmentLength { get; init; }

        /// <summary>
        /// Bismark <c>-X/--maxins</c>: maximum fragment length of a valid pair (paired-end only); default 500. It must be smaller than the spacer of the
        /// <see cref="BisulfiteGenome"/> (<see cref="BisulfiteGenome.SpacerLength"/>), so that no pair can span two chromosomes.
        /// </summary>
        public int MaxFragmentLength { get; init; } = 500;

        /// <summary>
        /// Bowtie 2 <c>--dovetail</c> (paired-end only): a mate may extend past the start of the other. Bismark turns it on unless <c>--no_dovetail</c> is given, so the default is
        /// <c>true</c> (5'-trimmed and PBAT libraries produce such pairs).
        /// </summary>
        public bool Dovetail { get; init; } = true;
    }

    /// <summary>The alignment of one read, with Bismark's decision.</summary>
    /// <param name="ReadName">Read name as given.</param>
    /// <param name="Status">Outcome; the remaining members are meaningful for <see cref="BisulfiteAlignmentStatus.Unique"/> only (and for <see cref="BisulfiteAlignmentStatus.ContextUnavailable"/>, which keeps the alignment).</param>
    /// <param name="Chromosome">Chromosome name.</param>
    /// <param name="Position">0-based position of the first aligned (M) base on the forward strand of the chromosome.</param>
    /// <param name="ReferenceEnd">0-based exclusive end of the aligned span on the chromosome.</param>
    /// <param name="Strand">Strand of the original DNA the read was aligned to.</param>
    /// <param name="Cigar">SAM CIGAR, forward-reference orientation.</param>
    /// <param name="Score">Bowtie 2 alignment score (<c>AS:i</c>).</param>
    /// <param name="SecondBestScore">Bismark's second-best score (<c>XS:i</c> of the best alignment, or the score of the runner-up instance when that is higher); <c>null</c> when none.</param>
    /// <param name="Mapq">Bismark's mapping quality (<c>calc_mapq</c>).</param>
    /// <param name="Read">The read in forward-reference orientation, ready for <see cref="CalculateMethylationFromBisulfite(string,IEnumerable{BisulfiteRead},IReadOnlySet{MethylationType},BisulfiteCallingOptions)"/>.</param>
    /// <param name="NonBisulfiteMismatches">Bismark <c>--non_bs_mm</c> (<c>XA:Z</c>): the number of non-bisulfite mismatches, from the alignment score with the gap penalties removed
    /// (<c>int(x / 6) + x % 6</c>, so an <c>N</c> counts one); <c>null</c> without a unique alignment, in <see cref="BisulfiteAlignmentOptions.Local"/> mode and for an alignment with a soft clip
    /// (Bismark stops with an error there).</param>
    /// <param name="FirstAmbiguousAlignment">The record Bismark's <c>--ambig_bam</c> writes for a read that is ambiguous within one Bowtie 2 instance (<see cref="BisulfiteAlignmentStatus.Ambiguous"/>
    /// with an instance whose best score equals its second best); <c>null</c> otherwise (reads that tie across positions are not written).</param>
    public sealed record BisulfiteReadAlignment(
        string ReadName,
        BisulfiteAlignmentStatus Status,
        string? Chromosome,
        int Position,
        int ReferenceEnd,
        BisulfiteStrand? Strand,
        string? Cigar,
        int Score,
        int? SecondBestScore,
        int Mapq,
        BisulfiteRead? Read,
        int? NonBisulfiteMismatches = null,
        BisulfiteAmbiguousRecord? FirstAmbiguousAlignment = null);

    /// <summary>
    /// A Bowtie 2 alignment record as Bismark copies it into the <c>--ambig_bam</c> file: the raw Bowtie 2 line of the first ambiguous alignment, with the converted read as sequence
    /// and the Bowtie 2 mapping quality (no Bismark tags).
    /// </summary>
    /// <param name="Flag">SAM FLAG as Bowtie 2 writes it (single-end 0 / 16; pairs 99 / 147 / 83 / 163 ...).</param>
    /// <param name="Position">0-based position of the first aligned base.</param>
    /// <param name="Mapq">Bowtie 2's own mapping quality (<c>BowtieMapq2</c>), not Bismark's.</param>
    /// <param name="Cigar">SAM CIGAR.</param>
    /// <param name="TemplateLength">SAM TLEN (0 for a single-end read).</param>
    /// <param name="Sequence">The read as Bowtie 2 saw it: C→T or G→A converted, reverse-complemented when the flag has 0x10.</param>
    /// <param name="Qualities">Qualities in Phred+33 in the same orientation (<c>I</c> for a read without qualities, as Bowtie 2 gives FASTA reads).</param>
    /// <param name="Score"><c>AS:i</c>.</param>
    /// <param name="SecondBestScore"><c>XS:i</c>, or <c>null</c> when Bowtie 2 prints none.</param>
    public sealed record BisulfiteBowtieRecord(
        int Flag, int Position, int Mapq, string Cigar, int TemplateLength, string Sequence, string Qualities, int Score, int? SecondBestScore);

    /// <summary>The <c>--ambig_bam</c> record of an ambiguous read or pair.</summary>
    /// <param name="Chromosome">Chromosome name.</param>
    /// <param name="Mate1">The alignment (single-end) or mate 1.</param>
    /// <param name="Mate2">Mate 2 of a pair; <c>null</c> for a single-end read.</param>
    public sealed record BisulfiteAmbiguousRecord(string Chromosome, BisulfiteBowtieRecord Mate1, BisulfiteBowtieRecord? Mate2 = null);

    /// <summary>Counts of Bismark's mapping report ("Final Alignment report").</summary>
    /// <param name="Sequences">Reads analysed.</param>
    /// <param name="UniqueBest">Reads with a unique best alignment (including those later discarded for the missing context).</param>
    /// <param name="Unaligned">Reads without alignment.</param>
    /// <param name="Ambiguous">Reads that did not map uniquely.</param>
    /// <param name="ContextUnavailable">Unique reads discarded because the genomic context could not be extracted.</param>
    /// <param name="PerStrand">Unique reads per strand (OT, OB, CTOT, CTOB).</param>
    public sealed record BisulfiteAlignmentReport(int Sequences, int UniqueBest, int Unaligned, int Ambiguous, int ContextUnavailable, IReadOnlyList<int> PerStrand);

    #endregion

    #region Alignment

    /// <summary>
    /// Aligns single-end bisulfite reads like <c>bismark --bowtie2</c> (Krueger &amp; Andrews 2011): each read is converted C→T (and, for non-directional/PBAT libraries,
    /// G→A) and aligned with Bowtie 2 to the matching converted genome, forward only for CT/CT and GA/GA and reverse-complement only for CT/GA and GA/CT
    /// (<c>--norc</c> / <c>--nofw</c>); the alignments of the instances compete under Bismark's unique-best-hit rule.
    /// </summary>
    /// <param name="genome">Prepared reference.</param>
    /// <param name="reads">Reads (names need not be unique).</param>
    /// <param name="options">Options; <c>null</c> = Bismark defaults (directional, <c>--score_min L,0,-0.2</c>, <c>--ignore-quals</c>).</param>
    /// <returns>One entry per read, in input order.</returns>
    /// <remarks>
    /// <para>
    /// <b>Engine.</b> The aligner is the library's Bowtie 2 port (<see cref="SequenceAssembler.Bowtie2ReferenceIndex.AlignRead"/>: exact and 1-mismatch end-to-end search, multiseed extension, the
    /// <c>-D</c>/<c>-R</c> limits, affine gaps <c>--rdg 5,3 --rfg 5,3</c>, <c>--np 1</c>, <c>--n-ceil L,0,0.15</c>, <c>XS:i</c>), compared with <c>bowtie2</c> 2.5.2 in
    /// <see cref="SequenceAssembler"/>'s own validation; Bismark's flags <c>--score-min L,0,-0.2</c> and <c>--ignore-quals</c> are set here.
    /// </para>
    /// <para>
    /// <b>Decision rule</b> (<c>check_results_single_end</c>, v0.24.2, run as oracle). Over the instances in index order OT, OB, CTOT, CTOB the best alignment score is tracked; an
    /// instance whose own second-best score <c>XS</c> equals its best score and which holds the best score so far marks the read ambiguous (cleared by a strictly better score in a
    /// later instance); alignments of different instances at the same chromosome position count once (a later instance with an equal or better score replaces the earlier one).
    /// With several alignment positions the read is kept only if the best score is strictly higher than the second; otherwise it is ambiguous. A unique alignment within two bases
    /// of a chromosome end is discarded (<see cref="BisulfiteAlignmentStatus.ContextUnavailable"/>). MAPQ is Bismark's own <c>calc_mapq</c>.
    /// </para>
    /// <para>
    /// <b>Scope.</b> Single-end reads; paired-end reads (Bowtie 2 pair mode, <c>-I/-X</c>) are aligned by <see cref="AlignBisulfiteReadPairs"/>. The two converted genomes are indexed once per <see cref="BisulfiteGenome"/> (<see cref="SequenceAssembler.Bowtie2ReferenceIndex"/>, the role of
    /// <c>bismark_genome_preparation</c>'s <c>bowtie2-build</c>) on first use and shared by every read and call, so the cost per read does not depend on the genome length beyond the Bowtie 2 search itself. Reads are aligned in
    /// parallel; the result does not depend on the schedule.
    /// </para>
    /// </remarks>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">A read has a null name or sequence; the score function is not linear, or a gap penalty is invalid.</exception>
    public static IReadOnlyList<BisulfiteReadAlignment> AlignBisulfiteReads(
        BisulfiteGenome genome,
        IEnumerable<BisulfiteReadInput> reads,
        BisulfiteAlignmentOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(genome);
        ArgumentNullException.ThrowIfNull(reads);
        options ??= new BisulfiteAlignmentOptions();
        options.ValidateScoreMin();

        var input = reads.ToList();
        foreach (var read in input)
        {
            if (read.Name is null || read.Sequence is null)
                throw new ArgumentException("A read needs a name and a sequence.", nameof(reads));
            if (read.Qualities is { } q && q.Length != read.Sequence.Length)
                throw new ArgumentException("A read's quality string must have the length of its sequence.", nameof(reads));
            _ = ToPhred33(read.Qualities, options.QualityEncoding); // rejects a Phred+64 quality below '@' before the parallel loop
        }

        var placement = new SequenceAssembler.ReadPlacementOptions
        {
            Mode = options.Local ? SequenceAssembler.PlacementMode.Local : SequenceAssembler.PlacementMode.EndToEnd,
            ReadGapOpen = options.ReadGap.Open,
            ReadGapExtend = options.ReadGap.Extend,
            RefGapOpen = options.ReferenceGap.Open,
            RefGapExtend = options.ReferenceGap.Extend,
            IgnoreQualities = true,
            ScoreMin = options.EffectiveScoreMin,
        };

        var results = new BisulfiteReadAlignment[input.Count];
        Parallel.For(0, input.Count, i => results[i] = AlignOneRead(genome, input[i], options, placement));
        return results;
    }

    /// <summary>Bismark's final mapping report counts for a set of alignments.</summary>
    public static BisulfiteAlignmentReport SummarizeBisulfiteAlignments(IEnumerable<BisulfiteReadAlignment> alignments)
    {
        ArgumentNullException.ThrowIfNull(alignments);
        int total = 0, unique = 0, unaligned = 0, ambiguous = 0, noContext = 0;
        var strands = new int[4];
        foreach (var a in alignments)
        {
            total++;
            switch (a.Status)
            {
                case BisulfiteAlignmentStatus.Unique:
                    unique++;
                    strands[(int)a.Strand!.Value]++;
                    break;
                case BisulfiteAlignmentStatus.ContextUnavailable:
                    unique++;
                    noContext++;
                    break;
                case BisulfiteAlignmentStatus.Ambiguous:
                    ambiguous++;
                    break;
                default:
                    unaligned++;
                    break;
            }
        }
        return new BisulfiteAlignmentReport(total, unique, unaligned, ambiguous, noContext, strands);
    }

    /// <summary>The reads (or pairs) Bismark writes to its <c>--un</c> and <c>--ambiguous</c> files, as indices into the list of alignments.</summary>
    /// <param name="Unmapped">Indices written to the <c>_unmapped_reads</c> file.</param>
    /// <param name="Ambiguous">Indices written to the <c>_ambiguous_reads</c> file.</param>
    public sealed record BisulfiteReadRouting(IReadOnlyList<int> Unmapped, IReadOnlyList<int> Ambiguous);

    /// <summary>
    /// Bismark's <c>--un</c> / <c>--ambiguous</c> read routing: an unaligned read goes to the unmapped file (with <c>--un</c>); an ambiguous read goes to the ambiguous file with
    /// <c>--ambiguous</c>, else to the unmapped file with <c>--un</c>; a unique read, and a read whose genomic context cannot be extracted, go to neither.
    /// </summary>
    /// <param name="alignments">Alignments from <see cref="AlignBisulfiteReads"/>.</param>
    /// <param name="unmapped"><c>--un</c>.</param>
    /// <param name="ambiguous"><c>--ambiguous</c>.</param>
    public static BisulfiteReadRouting RouteBisulfiteAlignments(IEnumerable<BisulfiteReadAlignment> alignments, bool unmapped, bool ambiguous)
    {
        ArgumentNullException.ThrowIfNull(alignments);
        return RouteStatuses(alignments.Select(a => a.Status), unmapped, ambiguous);
    }

    /// <summary>The paired-end form of <see cref="RouteBisulfiteAlignments"/> (Bismark writes both mates of a routed pair to the <c>_1</c> / <c>_2</c> files).</summary>
    public static BisulfiteReadRouting RouteBisulfitePairAlignments(IEnumerable<BisulfitePairAlignment> alignments, bool unmapped, bool ambiguous)
    {
        ArgumentNullException.ThrowIfNull(alignments);
        return RouteStatuses(alignments.Select(a => a.Status), unmapped, ambiguous);
    }

    private static BisulfiteReadRouting RouteStatuses(IEnumerable<BisulfiteAlignmentStatus> statuses, bool unmapped, bool ambiguous)
    {
        var un = new List<int>();
        var amb = new List<int>();
        int i = 0;
        foreach (var status in statuses)
        {
            if (status == BisulfiteAlignmentStatus.Ambiguous && ambiguous)
                amb.Add(i);
            else if (status is BisulfiteAlignmentStatus.Ambiguous or BisulfiteAlignmentStatus.Unaligned && unmapped)
                un.Add(i);
            i++;
        }
        return new BisulfiteReadRouting(un, amb);
    }

    // The in-silico conversions of bismark / bismark_genome_preparation: C->T (CT) and G->A (GA); with --slam T->C and A->G.
    private static string ConvertForward(string sequence, bool slam) => slam ? sequence.Replace('T', 'C') : sequence.Replace('C', 'T');

    private static string ConvertReverse(string sequence, bool slam) => slam ? sequence.Replace('A', 'G') : sequence.Replace('G', 'A');

    private readonly record struct InstanceHit(
        int Index, int Chromosome, int Local, int End, bool Reverse, string Cigar, int Score, int? Second, BisulfiteBowtieRecord Record);

    // fix_IDs of bismark: --icpc truncates the identifier at the first space or tab, otherwise runs of spaces and tabs become one underscore.
    private static string FixReadId(string name, bool icpc) =>
        icpc ? Regex.Replace(name, "[ \t].*$", string.Empty) : Regex.Replace(name, "[ \t]+", "_");

    private static BisulfiteReadAlignment AlignOneRead(
        BisulfiteGenome genome, BisulfiteReadInput input, BisulfiteAlignmentOptions options, SequenceAssembler.ReadPlacementOptions placement)
    {
        string name = FixReadId(input.Name, options.Icpc);
        if (options.Icpc)
            input = input with { Name = name };
        string read = SequenceExtensions.ToUpperAscii(input.Sequence);
        string? quality = ToPhred33(input.Qualities, options.QualityEncoding);
        string ctRead = ConvertForward(read, genome.Slam);
        string gaRead = ConvertReverse(read, genome.Slam);
        var baseSearch = options.Search ?? new SequenceAssembler.Bowtie2SearchOptions();

        // Instances in Bismark's index order; --norc for CT/CT and GA/GA, --nofw for CT/GA and GA/CT.
        var instances = new List<InstanceHit>(4);
        for (int index = 0; index < 4; index++)
        {
            bool ctRd = index <= 1;
            bool ctGenome = index is 0 or 2;
            if (options.Library == BisulfiteLibrary.Directional && index >= 2)
                continue;
            if (options.Library == BisulfiteLibrary.Pbat && index < 2)
                continue;

            bool forwardOnly = index is 0 or 3;
            var instanceOptions = placement with { Heuristic = baseSearch with { NoForward = !forwardOnly, NoReverse = false } };
            var hit = genome.Index(ctGenome).AlignRead(
                ctRd ? ctRead : gaRead,
                instanceOptions,
                includeReverseComplement: !forwardOnly,
                quality: quality,
                readName: name);
            if (hit is not { } h)
                continue;

            var (chromosome, local) = genome.Locate(h.Position);
            string converted = ctRd ? ctRead : gaRead;
            var record = new BisulfiteBowtieRecord(
                h.Reverse ? 16 : 0, local, h.Mapq, h.Cigar, 0,
                h.Reverse ? SequenceExtensions.ReverseComplementAcgt(converted, null, foldCase: true) : converted,
                OrientedQualities(quality, converted.Length, h.Reverse), h.Score, h.SecondBestScore);
            instances.Add(new InstanceHit(index, chromosome, local, local + (h.ReferenceEnd - h.Position), h.Reverse, h.Cigar, h.Score, h.SecondBestScore, record));
        }

        return DecideBismark(genome, input, read, quality, instances, options);
    }

    // check_results_single_end (v0.24.2): the instances are visited in index order; "alignments" is keyed by chromosome:position.
    private static BisulfiteReadAlignment DecideBismark(
        BisulfiteGenome genome, BisulfiteReadInput input, string read, string? quality, List<InstanceHit> instances, BisulfiteAlignmentOptions options)
    {
        int? bestSoFar = null;
        bool ambiguousSameThread = false;
        InstanceHit? firstAmbiguous = null; // --ambig_bam: the Bowtie 2 line of the instance that set the best score (first, or a strictly better one)
        var alignments = new Dictionary<(int Chromosome, int Local), InstanceHit>();
        foreach (var hit in instances)
        {
            bool overwrite = false;
            if (bestSoFar is null)
            {
                bestSoFar = hit.Score;
                overwrite = true;
                firstAmbiguous = hit;
            }
            else if (hit.Score >= bestSoFar)
            {
                overwrite = true;
                if (hit.Score > bestSoFar)
                {
                    ambiguousSameThread = false;
                    firstAmbiguous = hit;
                }
                bestSoFar = hit.Score;
            }

            if (hit.Second is { } second && hit.Score == second)
            {
                if (hit.Score == bestSoFar)
                    ambiguousSameThread = true;
            }
            else if (overwrite)
            {
                alignments[(hit.Chromosome, hit.Local)] = hit;
            }
        }

        if (ambiguousSameThread)
            return NoDecision(input, BisulfiteAlignmentStatus.Ambiguous) with
            {
                FirstAmbiguousAlignment = new BisulfiteAmbiguousRecord(genome.ChromosomeNames[firstAmbiguous!.Value.Chromosome], firstAmbiguous.Value.Record),
            };
        if (alignments.Count == 0)
            return NoDecision(input, BisulfiteAlignmentStatus.Unaligned);

        InstanceHit best;
        int? secondBest;
        if (alignments.Count == 1)
        {
            best = alignments.Values.First();
            secondBest = best.Second;
        }
        else
        {
            var ranked = alignments.Values.OrderByDescending(a => a.Score).ToList();
            if (ranked[0].Score == ranked[1].Score)
                return NoDecision(input, BisulfiteAlignmentStatus.Ambiguous);
            best = ranked[0];
            secondBest = best.Second is { } xs && xs > ranked[1].Score ? xs : ranked[1].Score;
        }

        var strand = (BisulfiteStrand)best.Index;
        bool bottom = strand is BisulfiteStrand.OB or BisulfiteStrand.CTOB;
        int length = genome.Length(best.Chromosome);
        // Bismark extracts 2 context bases beyond the alignment (after it for OT/CTOT, before it for OB/CTOB) and drops the read when they do not exist.
        bool contextAvailable = bottom ? best.Local - 2 >= 0 : length >= best.End + 2;
        int mapq = BismarkMapq(BismarkMinScore(options, read.Length), best.Score, secondBest, options.Local);

        string orientedRead = best.Reverse ? SequenceExtensions.ReverseComplementAcgt(read, null, foldCase: true) : read;
        string? orientedQuality = best.Reverse && quality is not null ? SequenceExtensions.ReverseSequence(quality) : quality;
        var bisulfiteRead = new BisulfiteRead(orientedRead, best.Local, ReverseStrand: bottom)
        {
            ComplementaryStrand = strand is BisulfiteStrand.CTOT or BisulfiteStrand.CTOB,
            Qualities = orientedQuality,
            Cigar = best.Cigar,
        };

        return new BisulfiteReadAlignment(
            input.Name,
            contextAvailable ? BisulfiteAlignmentStatus.Unique : BisulfiteAlignmentStatus.ContextUnavailable,
            genome.ChromosomeNames[best.Chromosome],
            best.Local,
            best.End,
            strand,
            best.Cigar,
            best.Score,
            secondBest,
            mapq,
            bisulfiteRead,
            NonBisulfiteMismatches(best.Score, best.Cigar, options));
    }

    // Qualities of the Bowtie 2 record: the read's Phred+33 qualities ('I' for a read without), reversed with the sequence.
    private static string OrientedQualities(string? quality, int length, bool reverse)
    {
        string q = quality ?? new string('I', length);
        return reverse ? SequenceExtensions.ReverseSequence(q) : q;
    }

    // Bismark --non_bs_mm (XA:Z / XB:Z): the alignment score without the gap penalties, expressed as mismatches (6 per mismatch, 1 per N).
    private static int? NonBisulfiteMismatches(int score, string cigar, BisulfiteAlignmentOptions options)
    {
        if (options.Local)
            return null;
        int x = -score;
        int count = 0;
        foreach (char c in cigar)
        {
            if (c is >= '0' and <= '9')
            {
                count = count * 10 + (c - '0');
                continue;
            }
            switch (c)
            {
                case 'I':
                    x -= options.ReferenceGap.Open + count * options.ReferenceGap.Extend;
                    break;
                case 'D':
                    x -= options.ReadGap.Open + count * options.ReadGap.Extend;
                    break;
                case 'S':
                    return null;
            }
            count = 0;
        }
        return x / 6 + x % 6;
    }

    private static BisulfiteReadAlignment NoDecision(BisulfiteReadInput input, BisulfiteAlignmentStatus status) =>
        new(input.Name, status, null, 0, 0, null, null, 0, null, 0, null);

    // Bismark calc_mapq (v0.24.2, end-to-end branch): score_min intercept + slope * length is used unrounded (summed over both mates for a pair).
    // Bismark's score_min of one read: intercept + slope * length (end-to-end) or intercept + slope * ln(length) (local), unrounded.
    private static double BismarkMinScore(BisulfiteAlignmentOptions options, int readLength)
    {
        var f = options.EffectiveScoreMin;
        return f.Constant + f.Coefficient * (options.Local ? Math.Log(readLength) : readLength);
    }

    // scMin is the minimum alignment score of the read (single-end) or the sum over both mates (pairs), unrounded.
    private static int BismarkMapq(double scMin, int best, int? secondBest, bool local = false)
    {
        if (local)
            return BismarkMapqLocal(scMin, best, secondBest);
        double diff = Math.Abs(scMin);
        double bestOver = best - scMin;

        if (secondBest is not { } second)
        {
            if (bestOver >= diff * 0.8) return 42;
            if (bestOver >= diff * 0.7) return 40;
            if (bestOver >= diff * 0.6) return 24;
            if (bestOver >= diff * 0.5) return 23;
            if (bestOver >= diff * 0.4) return 8;
            if (bestOver >= diff * 0.3) return 3;
            return 0;
        }

        double bestDiff = Math.Abs(Math.Abs((double)best) - Math.Abs((double)second));
        bool perfect = bestOver == diff;
        int Tier(int whenPerfect, double high, int highValue, double low, int lowValue, int otherwise)
        {
            if (perfect) return whenPerfect;
            if (bestOver >= diff * high) return highValue;
            return bestOver >= diff * low ? lowValue : otherwise;
        }

        if (bestDiff >= diff * 0.9) return perfect ? 39 : 33;
        if (bestDiff >= diff * 0.8) return perfect ? 38 : 27;
        if (bestDiff >= diff * 0.7) return perfect ? 37 : 26;
        if (bestDiff >= diff * 0.6) return perfect ? 36 : 22;
        if (bestDiff >= diff * 0.5) return Tier(35, 0.84, 25, 0.68, 16, 5);
        if (bestDiff >= diff * 0.4) return Tier(34, 0.84, 21, 0.68, 14, 4);
        if (bestDiff >= diff * 0.3) return Tier(32, 0.88, 18, 0.67, 15, 3);
        if (bestDiff >= diff * 0.2) return Tier(31, 0.88, 17, 0.67, 11, 0);
        if (bestDiff >= diff * 0.1) return Tier(30, 0.88, 12, 0.67, 7, 0);
        if (bestDiff > 0) return bestOver >= diff * 0.67 ? 6 : 2;
        return bestOver >= diff * 0.67 ? 1 : 0;
    }


    // Bismark calc_mapq, local branch (v0.24.2).
    private static int BismarkMapqLocal(double scMin, int best, int? secondBest)
    {
        double diff = Math.Abs(scMin);
        double bestOver = best - scMin;
        if (secondBest is not { } second)
        {
            if (bestOver >= diff * 0.8) return 44;
            if (bestOver >= diff * 0.7) return 42;
            if (bestOver >= diff * 0.6) return 41;
            if (bestOver >= diff * 0.5) return 36;
            if (bestOver >= diff * 0.4) return 28;
            if (bestOver >= diff * 0.3) return 24;
            return 22;
        }

        double bestDiff = Math.Abs(Math.Abs((double)best) - Math.Abs((double)second));
        bool perfect = bestOver == diff;
        int Tier(int whenPerfect, int half, int otherwise)
        {
            if (perfect) return whenPerfect;
            return bestOver >= diff * 0.5 ? half : otherwise;
        }

        if (bestDiff >= diff * 0.9) return 40;
        if (bestDiff >= diff * 0.8) return 39;
        if (bestDiff >= diff * 0.7) return 38;
        if (bestDiff >= diff * 0.6) return 37;
        if (bestDiff >= diff * 0.5) return Tier(35, 25, 20);
        if (bestDiff >= diff * 0.4) return Tier(34, 21, 19);
        if (bestDiff >= diff * 0.3) return Tier(33, 18, 16);
        if (bestDiff >= diff * 0.2) return Tier(32, 17, 12);
        if (bestDiff >= diff * 0.1) return Tier(31, 14, 9);
        if (bestDiff > 0) return bestOver >= diff * 0.5 ? 11 : 2;
        return bestOver >= diff * 0.5 ? 1 : 0;
    }

    #endregion

    #region Hand-over to the caller

    /// <summary>
    /// Calls methylation from aligned reads: the reads with a unique alignment are grouped by chromosome and passed to
    /// <see cref="CalculateMethylationFromBisulfite(string,IEnumerable{BisulfiteRead},IReadOnlySet{MethylationType},BisulfiteCallingOptions)"/>
    /// (Bismark <c>methylation_call</c> + <c>bismark_methylation_extractor</c>).
    /// </summary>
    /// <param name="genome">The genome the reads were aligned to.</param>
    /// <param name="alignments">Alignments from <see cref="AlignBisulfiteReads"/>; only <see cref="BisulfiteAlignmentStatus.Unique"/> reads are used.</param>
    /// <param name="contexts">Contexts to report; <c>null</c> = CpG, CHG and CHH.</param>
    /// <param name="options">Trimming / quality options; <c>null</c> = none (single-end <see cref="CalculateMethylationFromBisulfite(string,IEnumerable{BisulfiteRead},IReadOnlySet{MethylationType},BisulfiteCallingOptions)"/>).</param>
    /// <returns>Per chromosome (every chromosome of the genome is present), the sites with coverage.</returns>
    public static IReadOnlyDictionary<string, IReadOnlyList<MethylationSite>> CalculateMethylationFromBisulfiteAlignments(
        BisulfiteGenome genome,
        IEnumerable<BisulfiteReadAlignment> alignments,
        IReadOnlySet<MethylationType>? contexts = null,
        BisulfiteCallingOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(genome);
        ArgumentNullException.ThrowIfNull(alignments);
        options ??= new BisulfiteCallingOptions();

        var byChromosome = genome.ChromosomeNames.ToDictionary(n => n, _ => new List<BisulfiteRead>(), StringComparer.Ordinal);
        foreach (var a in alignments)
        {
            if (a.Status != BisulfiteAlignmentStatus.Unique || a.Read is not { } read || a.Chromosome is null)
                continue;
            if (!byChromosome.TryGetValue(a.Chromosome, out var list))
                throw new ArgumentException($"The alignment of '{a.ReadName}' names the chromosome '{a.Chromosome}', which is not in the genome.", nameof(alignments));
            list.Add(read);
        }

        var result = new Dictionary<string, IReadOnlyList<MethylationSite>>(StringComparer.Ordinal);
        foreach (var name in genome.ChromosomeNames)
            result[name] = CalculateMethylationFromBisulfite(genome.GetChromosome(name), byChromosome[name], contexts, options with { Slam = genome.Slam }).ToList();
        return result;
    }

    /// <summary>
    /// The whole Bismark chain for single-end reads: <see cref="AlignBisulfiteReads"/> then <see cref="CalculateMethylationFromBisulfiteAlignments"/>.
    /// </summary>
    public static IReadOnlyDictionary<string, IReadOnlyList<MethylationSite>> CalculateMethylationFromBisulfiteReads(
        BisulfiteGenome genome,
        IEnumerable<BisulfiteReadInput> reads,
        BisulfiteAlignmentOptions? alignmentOptions = null,
        IReadOnlySet<MethylationType>? contexts = null,
        BisulfiteCallingOptions? callingOptions = null) =>
        CalculateMethylationFromBisulfiteAlignments(genome, AlignBisulfiteReads(genome, reads, alignmentOptions), contexts, callingOptions);

    #endregion
}
