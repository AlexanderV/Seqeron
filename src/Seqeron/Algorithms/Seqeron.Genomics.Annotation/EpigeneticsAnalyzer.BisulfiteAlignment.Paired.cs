using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Core;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Annotation;

// EPIGEN-BISULF-001 — the paired-end mode of the Bismark aligner (bismark -1 / -2): Bowtie 2 pair mode on the converted genomes with
// --no-mixed --no-discordant --dovetail --maxins 500 (-I/-X), the Bismark decision rule over the pair instances (check_results_paired_end),
// the pair MAPQ (calc_mapq over the summed scores) and the hand-over to the paired caller.
public static partial class EpigeneticsAnalyzer
{
    #region Types

    /// <summary>A read pair to align (paired-end): the two mates of one fragment as sequenced.</summary>
    /// <param name="Name">Pair name; spaces and tabs become underscores, as Bismark does. It also seeds Bowtie 2's pseudo-random tie breaking (the part before the first '/').</param>
    /// <param name="Sequence1">Mate 1 bases (case-insensitive).</param>
    /// <param name="Sequence2">Mate 2 bases (case-insensitive).</param>
    /// <param name="Qualities1">Phred qualities of mate 1 in the encoding of <see cref="BisulfiteAlignmentOptions.QualityEncoding"/>, or <c>null</c> (they do not enter the score but seed Bowtie 2's random stream).</param>
    /// <param name="Qualities2">Qualities of mate 2, or <c>null</c>.</param>
    public readonly record struct BisulfitePairInput(string Name, string Sequence1, string Sequence2, string? Qualities1 = null, string? Qualities2 = null);

    /// <summary>The alignment of one read pair, with Bismark's decision (<c>check_results_paired_end</c>).</summary>
    /// <param name="PairName">Pair name as given.</param>
    /// <param name="Status">Outcome; the remaining members are meaningful for <see cref="BisulfiteAlignmentStatus.Unique"/> only (and for <see cref="BisulfiteAlignmentStatus.ContextUnavailable"/>, which keeps the alignment).</param>
    /// <param name="Chromosome">Chromosome name (both mates lie on it).</param>
    /// <param name="Position1">0-based position of the first aligned base of mate 1 on the forward strand of the chromosome.</param>
    /// <param name="Position2">0-based position of the first aligned base of mate 2.</param>
    /// <param name="ReferenceEnd1">0-based exclusive end of mate 1.</param>
    /// <param name="ReferenceEnd2">0-based exclusive end of mate 2.</param>
    /// <param name="Strand">Strand of the original DNA the pair was aligned to (Bismark's <c>YS:Z</c>): OT = CT/GA read conversion on the CT genome, OB = CT/GA on the GA genome, CTOT = GA/CT on the CT genome, CTOB = GA/CT on the GA genome.</param>
    /// <param name="Cigar1">CIGAR of mate 1, forward-reference orientation.</param>
    /// <param name="Cigar2">CIGAR of mate 2.</param>
    /// <param name="Score1">Bowtie 2 score (<c>AS:i</c>) of mate 1.</param>
    /// <param name="Score2">Bowtie 2 score of mate 2.</param>
    /// <param name="SecondBestScoreSum">Bismark's second-best pair score (sum of the two mates' <c>XS:i</c>, a missing <c>XS:i</c> taken as the mate's <c>AS:i</c>; or the score of the runner-up alignment position when that is higher); <c>null</c> when none.</param>
    /// <param name="Mapq">Bismark's pair mapping quality (<c>calc_mapq</c> over the sums of the scores and of the minimum scores).</param>
    /// <param name="Read1">Mate 1 in forward-reference orientation, ready for <see cref="CalculateMethylationFromBisulfitePairs"/>.</param>
    /// <param name="Read2">Mate 2 in forward-reference orientation.</param>
    /// <param name="NonBisulfiteMismatches1">Bismark <c>--non_bs_mm</c> <c>XA:Z</c> of mate 1 (see <see cref="BisulfiteReadAlignment.NonBisulfiteMismatches"/>); <c>null</c> without a unique alignment or in local mode.</param>
    /// <param name="NonBisulfiteMismatches2"><c>XB:Z</c> of mate 2.</param>
    /// <param name="FirstAmbiguousAlignment">The two-record <c>--ambig_bam</c> entry of a pair that is ambiguous within one Bowtie 2 instance; <c>null</c> otherwise.</param>
    public sealed record BisulfitePairAlignment(
        string PairName,
        BisulfiteAlignmentStatus Status,
        string? Chromosome,
        int Position1,
        int Position2,
        int ReferenceEnd1,
        int ReferenceEnd2,
        BisulfiteStrand? Strand,
        string? Cigar1,
        string? Cigar2,
        int Score1,
        int Score2,
        int? SecondBestScoreSum,
        int Mapq,
        BisulfiteRead? Read1,
        BisulfiteRead? Read2,
        int? NonBisulfiteMismatches1 = null,
        int? NonBisulfiteMismatches2 = null,
        BisulfiteAmbiguousRecord? FirstAmbiguousAlignment = null)
    {
        /// <summary>The sum of the two mates' alignment scores, the quantity Bismark ranks pairs by.</summary>
        public int ScoreSum => Score1 + Score2;
    }

    #endregion

    #region Alignment

    /// <summary>
    /// Aligns paired-end bisulfite reads like <c>bismark --bowtie2 -1 &lt;mates1&gt; -2 &lt;mates2&gt;</c> (Krueger &amp; Andrews 2011): mate 1 is converted C→T and mate 2 G→A
    /// (directional; both conversions of both mates for non-directional libraries, G→A / C→T for PBAT), each pair is aligned with Bowtie 2 in pair mode to the matching converted
    /// genome (<c>--norc</c> for CT-read1/CT-genome and GA-read1/GA-genome, <c>--nofw</c> for the other two) with <c>--no-mixed --no-discordant --dovetail -I -X</c>, and the
    /// alignments of the instances compete under Bismark's unique-best-hit rule on the sum of the two mates' scores.
    /// </summary>
    /// <param name="genome">Prepared reference; its spacer must be longer than <see cref="BisulfiteAlignmentOptions.MaxFragmentLength"/>.</param>
    /// <param name="pairs">Read pairs (names need not be unique).</param>
    /// <param name="options">Options; <c>null</c> = Bismark defaults (directional, <c>--score_min L,0,-0.2</c>, <c>--ignore-quals</c>, <c>-I 0 -X 500</c>, <c>--dovetail</c>).</param>
    /// <returns>One entry per pair, in input order.</returns>
    /// <remarks>
    /// <para>
    /// <b>Engine.</b> <see cref="SequenceAssembler.AlignReadPair"/> (the Bowtie 2 pair mode of the library: mate rescue, concordant selection, pair MAPQ), with the Bismark flags
    /// <c>--no-mixed --no-discordant</c>, so a pair is either aligned concordantly or not at all. Mate 1 and mate 2 of a pair are on the same chromosome and within the fragment limits.
    /// </para>
    /// <para>
    /// <b>Decision rule</b> (<c>check_results_paired_end</c>, v0.24.2, run as oracle). The instances are visited in the order OT, OB, CTOB, CTOT (Bismark's file-handle indices 0, 3, 1, 2); the
    /// best <em>sum</em> of the two mate scores is tracked exactly as for a single read (an instance whose own second-best sum equals its best sum and which holds the best sum so
    /// far marks the pair ambiguous, cleared by a strictly better instance). Alignments are keyed by chromosome and the two mate positions: sorted when a second-best exists, as
    /// given (mate 1, mate 2) when none exists, as the script does. With several keys the pair is kept only if the best sum is strictly higher than the second. A pair whose genomic
    /// context cannot be extracted (two bases beyond the 3' end of the top-strand mates or before the 5' end of the bottom-strand mates, with the script's strict test
    /// <c>pos-2 &gt; 0</c> for mate 1 of a bottom-strand fragment) is discarded (<see cref="BisulfiteAlignmentStatus.ContextUnavailable"/>).
    /// </para>
    /// <para>
    /// <b>Scope.</b> The Bowtie 2 port builds its index per call, so the cost is proportional to the genome length per pair and instance (see <see cref="AlignBisulfiteReads"/>).
    /// Local alignment (<see cref="BisulfiteAlignmentOptions.Local"/>) runs the library's pair mode with local scoring (equal to <c>bismark --local -1 -2</c>). Pairs are aligned in parallel; the result does not depend on the schedule.
    /// </para>
    /// </remarks>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">A pair has a null name or sequence; the score function is not linear; a gap penalty or the fragment limits are invalid;
    /// <see cref="BisulfiteAlignmentOptions.MaxFragmentLength"/> is not smaller than the genome's spacer.</exception>
    public static IReadOnlyList<BisulfitePairAlignment> AlignBisulfiteReadPairs(
        BisulfiteGenome genome,
        IEnumerable<BisulfitePairInput> pairs,
        BisulfiteAlignmentOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(genome);
        ArgumentNullException.ThrowIfNull(pairs);
        options ??= new BisulfiteAlignmentOptions();
        var (placement, policy) = PairedEngineOptions(genome, options);

        var input = pairs.ToList();
        foreach (var pair in input)
        {
            if (pair.Name is null || pair.Sequence1 is null || pair.Sequence2 is null)
                throw new ArgumentException("A read pair needs a name and two sequences.", nameof(pairs));
            if ((pair.Qualities1 is { } q1 && q1.Length != pair.Sequence1.Length) || (pair.Qualities2 is { } q2 && q2.Length != pair.Sequence2.Length))
                throw new ArgumentException("A mate's quality string must have the length of its sequence.", nameof(pairs));
            _ = ToPhred33(pair.Qualities1, options.QualityEncoding); // rejects a Phred+64 quality below '@' before the parallel loop
            _ = ToPhred33(pair.Qualities2, options.QualityEncoding);
        }

        var results = new BisulfitePairAlignment[input.Count];
        Parallel.For(0, input.Count, i => results[i] = AlignOnePair(genome, input[i], options, placement, policy));
        return results;
    }

    /// <summary>Bismark's final mapping report counts (paired-end: "Sequence pairs ...") for a set of pair alignments.</summary>
    public static BisulfiteAlignmentReport SummarizeBisulfitePairAlignments(IEnumerable<BisulfitePairAlignment> alignments)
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

    private static (SequenceAssembler.ReadPlacementOptions Placement, SequenceAssembler.Bowtie2PairedEndPolicy Policy) PairedEngineOptions(BisulfiteGenome genome, BisulfiteAlignmentOptions options)
    {
        options.ValidateScoreMin();
        if (options.MinFragmentLength < 0 || options.MaxFragmentLength < 1 || options.MaxFragmentLength < options.MinFragmentLength)
            throw new ArgumentException("The fragment limits need 0 <= MinFragmentLength <= MaxFragmentLength and MaxFragmentLength >= 1.", nameof(options));
        if (options.MaxFragmentLength >= genome.SpacerLength)
            throw new ArgumentException($"MaxFragmentLength ({options.MaxFragmentLength}) must be smaller than the genome's chromosome spacer ({genome.SpacerLength}); construct the BisulfiteGenome with a larger spacerLength.", nameof(options));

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
        // Bismark: --no-mixed --no-discordant --dovetail (unless --no_dovetail) --minins -I --maxins -X.
        var policy = new SequenceAssembler.Bowtie2PairedEndPolicy
        {
            MinFragment = options.MinFragmentLength,
            MaxFragment = options.MaxFragmentLength,
            Dovetail = options.Dovetail,
            Mixed = false,
            Discordant = false,
        };
        return (placement, policy);
    }

    // One Bowtie 2 pair instance's result. Index is Bismark's paired-end file-handle index: 0 = CT/GA read vs CT genome (OT), 1 = GA/CT vs GA genome (CTOB),
    // 2 = GA/CT vs CT genome (CTOT), 3 = CT/GA vs GA genome (OB).
    private readonly record struct PairInstanceHit(
        int Index, int Chromosome, int Local1, int Local2, int End1, int End2, bool Reverse1, bool Reverse2,
        string Cigar1, string Cigar2, int Score1, int Score2, int? Xs1, int? Xs2, BisulfiteBowtieRecord Record1, BisulfiteBowtieRecord Record2)
    {
        public int Sum => Score1 + Score2;
    }

    private static BisulfiteStrand PairStrand(int index) => index switch
    {
        0 => BisulfiteStrand.OT,
        1 => BisulfiteStrand.CTOB,
        2 => BisulfiteStrand.CTOT,
        _ => BisulfiteStrand.OB,
    };

    private static BisulfitePairAlignment AlignOnePair(
        BisulfiteGenome genome, BisulfitePairInput input, BisulfiteAlignmentOptions options,
        SequenceAssembler.ReadPlacementOptions placement, SequenceAssembler.Bowtie2PairedEndPolicy policy)
    {
        string name = Regex.Replace(input.Name, "[ \t]+", "_");
        string read1 = SequenceExtensions.ToUpperAscii(input.Sequence1);
        string read2 = SequenceExtensions.ToUpperAscii(input.Sequence2);
        string? q1 = ToPhred33(input.Qualities1, options.QualityEncoding);
        string? q2 = ToPhred33(input.Qualities2, options.QualityEncoding);
        var baseSearch = options.Search ?? new SequenceAssembler.Bowtie2SearchOptions();

        // Bismark visits the instances in the order 0, 3, 1, 2 (OT, OB, CTOB, CTOT).
        var instances = new List<PairInstanceHit>(4);
        foreach (int index in new[] { 0, 3, 1, 2 })
        {
            bool ctRead1 = index is 0 or 3;
            bool ctGenome = index is 0 or 2;
            if (options.Library == BisulfiteLibrary.Directional && index is 1 or 2)
                continue;
            if (options.Library == BisulfiteLibrary.Pbat && index is 0 or 3)
                continue;

            string mate1 = ctRead1 ? read1.Replace('C', 'T') : read1.Replace('G', 'A');
            string mate2 = ctRead1 ? read2.Replace('G', 'A') : read2.Replace('C', 'T');
            // --norc for CT/GA vs CT genome and GA/CT vs GA genome (indices 0, 1); --nofw for the others.
            var instanceOptions = placement with { Heuristic = baseSearch with { NoForward = index >= 2, NoReverse = index < 2 } };
            var hit = SequenceAssembler.AlignReadPair(
                ctGenome ? genome.CtConverted : genome.GaConverted, mate1, mate2, instanceOptions, policy,
                name1: name, name2: name, quality1: q1, quality2: q2);
            if (hit is not { Kind: SequenceAssembler.PairAlignmentKind.Concordant, Mate1: { } m1, Mate2: { } m2 })
                continue;

            var (c1, l1) = genome.Locate(m1.Position);
            var (c2, l2) = genome.Locate(m2.Position);
            if (c1 != c2)
                continue;
            string conv1 = ctRead1 ? read1.Replace('C', 'T') : read1.Replace('G', 'A');
            string conv2 = ctRead1 ? read2.Replace('G', 'A') : read2.Replace('C', 'T');
            instances.Add(new PairInstanceHit(
                index, c1, l1, l2, l1 + (m1.ReferenceEnd - m1.Position), l2 + (m2.ReferenceEnd - m2.Position), m1.Reverse, m2.Reverse,
                m1.Cigar, m2.Cigar, m1.Score, m2.Score, m1.XsScore, m2.XsScore,
                BowtieRecord(m1, l1, conv1, q1), BowtieRecord(m2, l2, conv2, q2)));
        }

        return DecideBismarkPair(genome, input, read1, read2, q1, q2, instances, options);
    }

    private static BisulfiteBowtieRecord BowtieRecord(SequenceAssembler.MateAlignment m, int local, string converted, string? quality) =>
        new(m.SamFlag, local, m.Mapq, m.Cigar, m.TemplateLength,
            m.Reverse ? SequenceExtensions.ReverseComplementAcgt(converted, null, foldCase: true) : converted,
            OrientedQualities(quality, converted.Length, m.Reverse), m.Score, m.XsScore);

    private static string? ToPhred33(string? qualities, BisulfiteQualityEncoding encoding)
    {
        if (qualities is null || encoding == BisulfiteQualityEncoding.Phred33)
            return qualities;
        // --phred64-quals: Bowtie 2 converts the qualities to Phred+33 when it parses the read, so the converted string is what seeds its random stream and what Bismark writes.
        var chars = new char[qualities.Length];
        for (int i = 0; i < chars.Length; i++)
        {
            int phred = qualities[i] - 64;
            if (phred < 0)
                throw new ArgumentException($"Quality character '{qualities[i]}' is below '@': not a Phred+64 quality.", nameof(qualities));
            chars[i] = (char)(phred + 33);
        }
        return new string(chars);
    }

    // check_results_paired_end (v0.24.2): the instances arrive in the script's visiting order 0, 3, 1, 2; "alignments" is keyed by chromosome and mate positions.
    private static BisulfitePairAlignment DecideBismarkPair(
        BisulfiteGenome genome, BisulfitePairInput input, string read1, string read2, string? qual1, string? qual2,
        List<PairInstanceHit> instances, BisulfiteAlignmentOptions options)
    {
        int? bestSoFar = null;
        bool ambiguousSameThread = false;
        PairInstanceHit? firstAmbiguous = null; // --ambig_bam: the Bowtie 2 lines of the instance that set the best sum (first, or a strictly better one)
        var alignments = new Dictionary<(int Chromosome, int First, int Second), (PairInstanceHit Hit, int? SecondSum)>();
        foreach (var hit in instances)
        {
            int sum = hit.Sum;
            bool overwrite = false;
            if (bestSoFar is null)
            {
                bestSoFar = sum;
                overwrite = true;
                firstAmbiguous = hit;
            }
            else if (sum >= bestSoFar)
            {
                overwrite = true;
                if (sum > bestSoFar)
                {
                    ambiguousSameThread = false;
                    firstAmbiguous = hit;
                }
                bestSoFar = sum;
            }

            // A mate without XS:i takes its own AS as second best when the other mate has one.
            int? xs1 = hit.Xs1, xs2 = hit.Xs2;
            if (xs1 is not null || xs2 is not null)
            {
                xs1 ??= hit.Score1;
                xs2 ??= hit.Score2;
            }

            if (xs1 is { } a && xs2 is { } b)
            {
                int secondSum = a + b;
                if (sum == secondSum)
                {
                    if (sum == bestSoFar)
                        ambiguousSameThread = true;
                }
                else if (overwrite)
                {
                    var key = hit.Local1 <= hit.Local2 ? (hit.Chromosome, hit.Local1, hit.Local2) : (hit.Chromosome, hit.Local2, hit.Local1);
                    alignments[key] = (hit, secondSum);
                }
            }
            else if (overwrite)
            {
                alignments[(hit.Chromosome, hit.Local1, hit.Local2)] = (hit, null);
            }
        }

        if (ambiguousSameThread)
            return NoPairDecision(input, BisulfiteAlignmentStatus.Ambiguous) with
            {
                FirstAmbiguousAlignment = new BisulfiteAmbiguousRecord(genome.ChromosomeNames[firstAmbiguous!.Value.Chromosome], firstAmbiguous.Value.Record1, firstAmbiguous.Value.Record2),
            };
        if (alignments.Count == 0)
            return NoPairDecision(input, BisulfiteAlignmentStatus.Unaligned);

        PairInstanceHit best;
        int? secondBest;
        if (alignments.Count == 1)
        {
            (best, secondBest) = alignments.Values.First();
        }
        else
        {
            var ranked = alignments.Values.OrderByDescending(a => a.Hit.Sum).ToList();
            if (ranked[0].Hit.Sum == ranked[1].Hit.Sum)
                return NoPairDecision(input, BisulfiteAlignmentStatus.Ambiguous);
            best = ranked[0].Hit;
            secondBest = ranked[0].SecondSum is { } s && s > ranked[1].Hit.Sum ? s : ranked[1].Hit.Sum;
        }

        var strand = PairStrand(best.Index);
        bool bottom = strand is BisulfiteStrand.OB or BisulfiteStrand.CTOB;
        int length = genome.Length(best.Chromosome);
        // extract_corresponding_genomic_sequence_paired_end: two context bases before the alignment of a bottom-strand fragment, after it for a top-strand fragment; for mate 1 of a
        // bottom-strand fragment the script tests pos-2 > 0 (strictly), for mate 2 pos-2 >= 0.
        bool contextAvailable = bottom
            ? best.Local1 - 2 > 0 && best.Local2 - 2 >= 0
            : length >= best.End1 + 2 && length >= best.End2 + 2;
        double scMin = BismarkMinScore(options, read1.Length) + BismarkMinScore(options, read2.Length);
        int mapq = BismarkMapq(scMin, best.Sum, secondBest, options.Local);

        var mate1 = OrientedMate(read1, qual1, best.Local1, best.Reverse1, bottom, strand, best.Cigar1);
        var mate2 = OrientedMate(read2, qual2, best.Local2, best.Reverse2, bottom, strand, best.Cigar2);
        return new BisulfitePairAlignment(
            input.Name,
            contextAvailable ? BisulfiteAlignmentStatus.Unique : BisulfiteAlignmentStatus.ContextUnavailable,
            genome.ChromosomeNames[best.Chromosome],
            best.Local1, best.Local2, best.End1, best.End2,
            strand, best.Cigar1, best.Cigar2, best.Score1, best.Score2, secondBest, mapq, mate1, mate2,
            NonBisulfiteMismatches(best.Score1, best.Cigar1, options), NonBisulfiteMismatches(best.Score2, best.Cigar2, options));
    }

    private static BisulfiteRead OrientedMate(string read, string? quality, int local, bool reverse, bool bottom, BisulfiteStrand strand, string cigar) =>
        new(reverse ? SequenceExtensions.ReverseComplementAcgt(read, null, foldCase: true) : read, local, ReverseStrand: bottom)
        {
            ComplementaryStrand = strand is BisulfiteStrand.CTOT or BisulfiteStrand.CTOB,
            Qualities = reverse && quality is not null ? new string(quality.Reverse().ToArray()) : quality,
            Cigar = cigar,
        };

    private static BisulfitePairAlignment NoPairDecision(BisulfitePairInput input, BisulfiteAlignmentStatus status) =>
        new(input.Name, status, null, 0, 0, 0, 0, null, null, null, 0, 0, null, 0, null, null);

    #endregion

    #region Hand-over to the paired caller

    /// <summary>
    /// Calls methylation from aligned pairs: the pairs with a unique alignment are grouped by chromosome and passed to
    /// <see cref="CalculateMethylationFromBisulfitePairs"/> (Bismark <c>methylation_call</c> per mate + <c>bismark_methylation_extractor -p</c>, <c>--no_overlap</c> by default).
    /// </summary>
    /// <param name="genome">The genome the pairs were aligned to.</param>
    /// <param name="alignments">Alignments from <see cref="AlignBisulfiteReadPairs"/>; only <see cref="BisulfiteAlignmentStatus.Unique"/> pairs are used.</param>
    /// <param name="contexts">Contexts to report; <c>null</c> = CpG, CHG and CHH.</param>
    /// <param name="options">Trimming / overlap / quality options; <c>null</c> = Bismark defaults.</param>
    /// <returns>Per chromosome (every chromosome of the genome is present), the sites with coverage.</returns>
    public static IReadOnlyDictionary<string, IReadOnlyList<MethylationSite>> CalculateMethylationFromBisulfitePairAlignments(
        BisulfiteGenome genome,
        IEnumerable<BisulfitePairAlignment> alignments,
        IReadOnlySet<MethylationType>? contexts = null,
        BisulfiteCallingOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(genome);
        ArgumentNullException.ThrowIfNull(alignments);
        options ??= new BisulfiteCallingOptions();

        var byChromosome = genome.ChromosomeNames.ToDictionary(n => n, _ => new List<BisulfiteReadPair>(), StringComparer.Ordinal);
        foreach (var a in alignments)
        {
            if (a.Status != BisulfiteAlignmentStatus.Unique || a.Read1 is not { } r1 || a.Read2 is not { } r2 || a.Chromosome is null)
                continue;
            if (!byChromosome.TryGetValue(a.Chromosome, out var list))
                throw new ArgumentException($"The alignment of '{a.PairName}' names the chromosome '{a.Chromosome}', which is not in the genome.", nameof(alignments));
            list.Add(new BisulfiteReadPair(r1, r2));
        }

        var result = new Dictionary<string, IReadOnlyList<MethylationSite>>(StringComparer.Ordinal);
        foreach (var name in genome.ChromosomeNames)
            result[name] = CalculateMethylationFromBisulfitePairs(genome.GetChromosome(name), byChromosome[name], options, contexts).ToList();
        return result;
    }

    /// <summary>The whole Bismark chain for paired-end reads: <see cref="AlignBisulfiteReadPairs"/> then <see cref="CalculateMethylationFromBisulfitePairAlignments"/>.</summary>
    public static IReadOnlyDictionary<string, IReadOnlyList<MethylationSite>> CalculateMethylationFromBisulfiteReadPairs(
        BisulfiteGenome genome,
        IEnumerable<BisulfitePairInput> pairs,
        BisulfiteAlignmentOptions? alignmentOptions = null,
        IReadOnlySet<MethylationType>? contexts = null,
        BisulfiteCallingOptions? callingOptions = null) =>
        CalculateMethylationFromBisulfitePairAlignments(genome, AlignBisulfiteReadPairs(genome, pairs, alignmentOptions), contexts, callingOptions);

    #endregion
}
