using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Core;
using System.Text;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Annotation;

// EPIGEN-BISULF-001 — the Bismark aligner stage in front of the methylation caller: in-silico C->T / G->A converted reference, the four
// read/genome conversion combinations (OT, OB, CTOT, CTOB), Bowtie 2 as the engine (the library's own Bowtie 2 port,
// SequenceAssembler.AlignRead) and Bismark's unique-best-hit rule (check_results_single_end), handing over to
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
        // Separator between chromosomes in the joined reference. A run of N is removed from the Bowtie 2 index text (so no seed or exact hit can cross it) and every column over it
        // costs --np 1 against the --n-ceil budget, which an alignment cannot afford for this length.
        private const int SpacerLength = 1000;

        private readonly string[] _names;
        private readonly string[] _sequences;
        private readonly int[] _offsets;

        /// <summary>Builds the converted references.</summary>
        /// <param name="chromosomes">Named chromosomes (names must be unique; empty sequences are skipped, as Bismark does). Case-insensitive; any character other than A, C, G, T acts as N.</param>
        /// <exception cref="ArgumentNullException"><paramref name="chromosomes"/> is null.</exception>
        /// <exception cref="ArgumentException">A name is empty or duplicated, or no chromosome has bases.</exception>
        public BisulfiteGenome(IEnumerable<KeyValuePair<string, string>> chromosomes)
        {
            ArgumentNullException.ThrowIfNull(chromosomes);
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
                ct.Append(_sequences[i].Replace('C', 'T'));
                ga.Append(_sequences[i].Replace('G', 'A'));
            }

            CtConverted = ct.ToString();
            GaConverted = ga.ToString();
        }

        /// <summary>A single-chromosome genome.</summary>
        public BisulfiteGenome(string name, string sequence) : this([new KeyValuePair<string, string>(name, sequence)])
        {
        }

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
        /// Bismark <c>--score_min</c>: the minimum alignment score as a linear function of the read length (the end-to-end form <c>L,intercept,slope</c> only, as Bismark requires).
        /// Default <c>L,0,-0.2</c>.
        /// </summary>
        public SequenceAssembler.BowtieFunction ScoreMin { get; init; } = new('L', 0.0, -0.2);

        /// <summary>
        /// Bowtie 2 search parameters (<c>-L</c>, <c>-N</c>, <c>-D</c>, <c>-R</c>, <c>-i</c>; Bismark <c>-L</c>/<c>-N</c>/<c>-D</c>/<c>-R</c>); <c>null</c> = the <c>--sensitive</c> defaults Bismark runs with.
        /// <see cref="SequenceAssembler.Bowtie2SearchOptions.NoForward"/>, <see cref="SequenceAssembler.Bowtie2SearchOptions.NoReverse"/> and the reporting options are set per instance.
        /// </summary>
        public SequenceAssembler.Bowtie2SearchOptions? Search { get; init; }

        /// <summary>Bismark <c>--rdg</c> (read gap open, extend); default 5,3.</summary>
        public (int Open, int Extend) ReadGap { get; init; } = (5, 3);

        /// <summary>Bismark <c>--rfg</c> (reference gap open, extend); default 5,3.</summary>
        public (int Open, int Extend) ReferenceGap { get; init; } = (5, 3);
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
        BisulfiteRead? Read);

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
    /// <b>Engine.</b> The aligner is the library's Bowtie 2 port (<see cref="SequenceAssembler.AlignRead"/>: exact and 1-mismatch end-to-end search, multiseed extension, the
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
    /// <b>Scope.</b> Single-end reads. Paired-end alignment (Bowtie 2 pair mode, <c>-I/-X</c>) is not implemented; paired reads can still be called with
    /// <see cref="CalculateMethylationFromBisulfitePairs"/> once aligned. The Bowtie 2 port builds its index per call, so the cost is proportional to the genome length per read and
    /// instance; the engine is meant for genomes up to a few hundred kilobases (a spike-in control, a locus, a bacterial plasmid), not for a vertebrate genome. Reads are aligned in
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
        if (options.ScoreMin.Type != 'L')
            throw new ArgumentException("Bismark requires an end-to-end score function of the form L,intercept,slope.", nameof(options));

        var input = reads.ToList();
        foreach (var read in input)
        {
            if (read.Name is null || read.Sequence is null)
                throw new ArgumentException("A read needs a name and a sequence.", nameof(reads));
            if (read.Qualities is { } q && q.Length != read.Sequence.Length)
                throw new ArgumentException("A read's quality string must have the length of its sequence.", nameof(reads));
        }

        var placement = new SequenceAssembler.ReadPlacementOptions
        {
            ReadGapOpen = options.ReadGap.Open,
            ReadGapExtend = options.ReadGap.Extend,
            RefGapOpen = options.ReferenceGap.Open,
            RefGapExtend = options.ReferenceGap.Extend,
            IgnoreQualities = true,
            ScoreMin = options.ScoreMin,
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

    private readonly record struct InstanceHit(
        int Index, int Chromosome, int Local, int End, bool Reverse, string Cigar, int Score, int? Second);

    private static BisulfiteReadAlignment AlignOneRead(
        BisulfiteGenome genome, BisulfiteReadInput input, BisulfiteAlignmentOptions options, SequenceAssembler.ReadPlacementOptions placement)
    {
        string name = Regex.Replace(input.Name, "[ \t]+", "_");
        string read = SequenceExtensions.ToUpperAscii(input.Sequence);
        string ctRead = read.Replace('C', 'T');
        string gaRead = read.Replace('G', 'A');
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
            var hit = SequenceAssembler.AlignRead(
                ctGenome ? genome.CtConverted : genome.GaConverted,
                ctRd ? ctRead : gaRead,
                instanceOptions,
                includeReverseComplement: !forwardOnly,
                quality: input.Qualities,
                readName: name);
            if (hit is not { } h)
                continue;

            var (chromosome, local) = genome.Locate(h.Position);
            instances.Add(new InstanceHit(index, chromosome, local, local + (h.ReferenceEnd - h.Position), h.Reverse, h.Cigar, h.Score, h.SecondBestScore));
        }

        return DecideBismark(genome, input, read, instances, options);
    }

    // check_results_single_end (v0.24.2): the instances are visited in index order; "alignments" is keyed by chromosome:position.
    private static BisulfiteReadAlignment DecideBismark(
        BisulfiteGenome genome, BisulfiteReadInput input, string read, List<InstanceHit> instances, BisulfiteAlignmentOptions options)
    {
        int? bestSoFar = null;
        bool ambiguousSameThread = false;
        var alignments = new Dictionary<(int Chromosome, int Local), InstanceHit>();
        foreach (var hit in instances)
        {
            bool overwrite = false;
            if (bestSoFar is null)
            {
                bestSoFar = hit.Score;
                overwrite = true;
            }
            else if (hit.Score >= bestSoFar)
            {
                overwrite = true;
                if (hit.Score > bestSoFar)
                    ambiguousSameThread = false;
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
            return NoDecision(input, BisulfiteAlignmentStatus.Ambiguous);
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
        int mapq = BismarkMapq(read.Length, best.Score, secondBest, options.ScoreMin.Constant, options.ScoreMin.Coefficient);

        string orientedRead = best.Reverse ? SequenceExtensions.ReverseComplementAcgt(read, null, foldCase: true) : read;
        string? orientedQuality = best.Reverse && input.Qualities is not null ? new string(input.Qualities.Reverse().ToArray()) : input.Qualities;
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
            bisulfiteRead);
    }

    private static BisulfiteReadAlignment NoDecision(BisulfiteReadInput input, BisulfiteAlignmentStatus status) =>
        new(input.Name, status, null, 0, 0, null, null, 0, null, 0, null);

    // Bismark calc_mapq (v0.24.2, end-to-end branch): score_min intercept + slope * length is used unrounded.
    private static int BismarkMapq(int readLength, int best, int? secondBest, double intercept, double slope)
    {
        double scMin = intercept + slope * readLength;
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
            result[name] = CalculateMethylationFromBisulfite(genome.GetChromosome(name), byChromosome[name], contexts, options).ToList();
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
