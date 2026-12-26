namespace Seqeron.Genomics.Annotation;

// Consensus assembly of split reads and base-exact re-alignment (SV-BREAKPOINT-001): port of DELLY 2.8.5
// (dellytools/delly, BSD-3-Clause, Copyright (c) 2012- European Molecular Biology Laboratory), shortpe.h
// assembleSplitReads and mergeSort, split.h, tags.h _initBreakpoint, svanno.h (breakpoint homology). Alignment kernels:
// Seqeron.Genomics.Alignment.SplitReadConsensusAlignment.
public static partial class StructuralVariantAnalyzer
{
    #region Constants

    // DELLY short-read settings (src/delly.h) that have no command-line option, except -p (max reads) and -w.
    private const int DellyMaxReadsPerBreakpoint = 20;
    private const int DellyMinFlankSize = 13;
    private const float DellyMinFlankIdentity = 0.95f;
    private const int DellyIndelSize = 1000;
    private const int DellyConsensusWindow = 100;
    private const int DellyPreciseDuplicateWindow = 10;

    #endregion

    /// <summary>A split-read breakpoint confirmed by consensus assembly and split alignment to the reference.</summary>
    /// <param name="Breakpoint">
    /// Base-exact breakpoint; strands and chromosome order as in <see cref="FindSplitReadBreakpoints"/>. Positions are
    /// DELLY's POS and precise end: Position1 is the base left of the first breakend and, for a deletion, Position2 is
    /// the first reference base after the deleted segment (the unassembled stage reports the last deleted base).
    /// SupportingReads is the number of distinct read sequences assembled (DELLY SR) and Quality their median MAPQ
    /// (SRMAPQ).
    /// </param>
    /// <param name="HomologyLength">
    /// Breakpoint homology as DELLY reports it (HOMLEN): for intrachromosomal calls the homology of the reference
    /// around the two breakends (identity at least 0.9) when positive, else that of the split alignment.
    /// </param>
    /// <param name="InsertionLength">Non-template bases of the consensus inside the junction (INSLEN).</param>
    /// <param name="ConfidenceInterval">Half-width of the position interval of both breakends (CIPOS / CIEND).</param>
    /// <param name="AlignmentQuality">Identity of the consensus flanks to the reference (SRQ), at least 0.95.</param>
    /// <param name="Consensus">The assembled split-read consensus (CONSENSUS).</param>
    /// <param name="ConsensusBreakpoint">Consensus position of the junction (CONSBP).</param>
    /// <param name="ReferenceAllele">Exact REF for deletions / insertions of at most 1000 bp, else null.</param>
    /// <param name="AlternateAllele">Exact ALT for the same events, else null.</param>
    public sealed record AssembledBreakpoint(
        Breakpoint Breakpoint,
        int HomologyLength,
        int InsertionLength,
        int ConfidenceInterval,
        double AlignmentQuality,
        string Consensus,
        int ConsensusBreakpoint,
        string? ReferenceAllele,
        string? AlternateAllele);

    /// <summary>
    /// The split-read stage of <see cref="FindSplitReadBreakpoints"/> followed by DELLY's consensus assembly and
    /// re-alignment (dellytools/delly 2.8.5, <c>delly sr</c>): only breakpoints whose split reads
    /// assemble into a consensus that split-aligns to the reference are reported, at base resolution.
    /// </summary>
    /// <remarks>
    /// <list type="number">
    /// <item>For each cluster the primary records of its reads give their full SEQ (oriented for inversions and
    /// translocations); distinct sequences, at most <paramref name="maxReadsPerBreakpoint"/>, at least two.</item>
    /// <item>Progressive multiple alignment (LCS similarity, UPGMA tree, affine profile alignment 5/-4/-10/-1 with
    /// free end gaps) and the majority consensus of the columns covered by at least two reads.</item>
    /// <item>Split alignment of the consensus to the reference around the breakpoint; it needs one large gap,
    /// flanks of at least 13 bases beyond the homology and flank identity of at least 0.95. The gap gives the
    /// coordinates, homology length, inserted bases and, for small indels, the REF / ALT alleles.</item>
    /// <item>Intrachromosomal calls report the reference homology of the breakends (DELLY <c>svanno.h</c>).</item>
    /// <item>Of calls of one type within 10 bp that lie in each other's confidence interval, the best supported
    /// one is kept.</item>
    /// </list>
    /// Differences from DELLY: sequences are assembled in input order (DELLY iterates a hash set), and reverse
    /// complementing follows IUPAC codes. Secondary and supplementary records give no sequence.
    /// </remarks>
    /// <param name="alignments">SAM records (with SEQ) of one or more samples.</param>
    /// <param name="referenceSequences">Reference sequence per chromosome name of the records.</param>
    /// <param name="maxReadsPerBreakpoint">Reads assembled per breakpoint (-p, 20).</param>
    /// <param name="chromosomeOrder">Reference order (@SQ); unlisted chromosomes follow in ordinal order.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">
    /// A CIGAR is invalid, a used record lies on a chromosome without a reference sequence, or beyond its end.
    /// </exception>
    public static IReadOnlyList<AssembledBreakpoint> AssembleSplitReadBreakpoints(
        IEnumerable<SequenceIO.SamRecord> alignments,
        IReadOnlyDictionary<string, string> referenceSequences,
        int minClipLength = DellyMinClipLength,
        int minReferenceSeparation = DellyMinReferenceSeparation,
        int maxReadSeparation = DellyMaxReadSeparation,
        int minSupport = DellyMinCliqueSize,
        int minMappingQuality = DellyMinMappingQuality,
        int maxReadsPerBreakpoint = DellyMaxReadsPerBreakpoint,
        IReadOnlyList<string>? chromosomeOrder = null)
    {
        ArgumentNullException.ThrowIfNull(alignments);
        ArgumentNullException.ThrowIfNull(referenceSequences);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(maxReadsPerBreakpoint);

        var (records, chromosomeIndex, references, _) = AssembleSplitReadRecords(alignments, referenceSequences,
            minClipLength, minReferenceSeparation, maxReadSeparation, minSupport, minMappingQuality,
            maxReadsPerBreakpoint, chromosomeOrder);

        return RemovePreciseDuplicates(records, out _)
            .Select(r => WithReferenceHomology(r, references[r.Chromosome]))
            .OrderBy(a => chromosomeIndex[a.Breakpoint.Chromosome1])
            .ThenBy(a => a.Breakpoint.Position1)
            .ThenBy(a => chromosomeIndex[a.Breakpoint.Chromosome2])
            .ThenBy(a => a.Breakpoint.Position2)
            .ToList();
    }

    /// <summary>shortpe.h <c>assembleSplitReads</c>: one record per split-read cluster, assembled where possible.</summary>
    private static (List<SrRecord> Records, Dictionary<string, int> ChromosomeIndex, string[] References, SplitReadInput Input)
        AssembleSplitReadRecords(
            IEnumerable<SequenceIO.SamRecord> alignments, IReadOnlyDictionary<string, string> referenceSequences,
            int minClipLength, int minReferenceSeparation, int maxReadSeparation, int minSupport,
            int minMappingQuality, int maxReadsPerBreakpoint, IReadOnlyList<string>? chromosomeOrder)
    {
        var (calls, chromosomeIndex, input) = DetectSplitReadCalls(alignments, minClipLength, minReferenceSeparation,
            maxReadSeparation, minSupport, minMappingQuality, chromosomeOrder);

        var references = new string[input.Chromosomes.Count];
        foreach (var record in input.Records)
        {
            int index = chromosomeIndex[record.ReferenceName];
            if (references[index] is null)
            {
                if (!referenceSequences.TryGetValue(record.ReferenceName, out var sequence) || sequence is null)
                    throw new ArgumentException(
                        $"No reference sequence for chromosome '{record.ReferenceName}'.", nameof(referenceSequences));
                references[index] = sequence.ToUpperInvariant();
            }

            if (record.Position > references[index].Length)
                throw new ArgumentException(
                    $"Read '{record.ReadName}' starts beyond the end of chromosome '{record.ReferenceName}'.",
                    nameof(alignments));
        }

        var reads = CollectBreakpointReads(calls, chromosomeIndex, input, maxReadsPerBreakpoint);

        var records = new List<SrRecord>(calls.Count);
        for (int i = 0; i < calls.Count; i++)
        {
            var call = calls[i];
            var (sequences, qualities) = reads[i];
            AssembledBreakpoint? assembled = null;
            if (sequences.Count > 1)
            {
                string consensus = SplitReadConsensusAlignment.MsaConsensus(sequences, Math.Max(minSupport, DellyMinCliqueSize));
                qualities.Sort();
                assembled = AlignConsensus(call, consensus, references, sequences.Count, qualities[qualities.Count / 2]);
            }

            records.Add(SrRecord.From(call, assembled, qualities.Sum()));
        }

        return (records, chromosomeIndex, references, input);
    }

    /// <summary>
    /// DELLY's reported HOMLEN of a non-translocation call: the reference homology around the breakpoints
    /// (svanno.h <c>annotateSV</c>) when positive, else the homology of the split alignment.
    /// </summary>
    private static AssembledBreakpoint WithReferenceHomology(SrRecord record, string reference)
    {
        var assembled = record.Assembled!;
        if (record.SvClass >= DellyTranslocation)
            return assembled;

        int homology = ReferenceHomology(
            reference, assembled.Breakpoint.Position1, assembled.Breakpoint.Position2,
            record.SvClass == DellyInsertion, assembled.AlternateAllele);
        return homology > 0 ? assembled with { HomologyLength = homology } : assembled;
    }

    private static int ReferenceHomology(string reference, int start, int end, bool insertion, string? alternate)
    {
        const int MaxInsertionHomology = 100, MaxEdits = 2, MaxHomology = 10_000, EarlyStopGap = 100;
        const double MinIdentity = 0.90, StopIdentity = 0.75;
        int length = reference.Length, homology = 0;

        if (insertion)
        {
            if (alternate is null || alternate.Length <= 1 || start < 1)
                return 0;
            int limit = Math.Min(Math.Min(MaxInsertionHomology, alternate.Length), length - (start - 1));
            for (int h = 1, edits = 0; h <= limit; h++)
            {
                if (alternate[h - 1] != reference[start - 1 + h - 1] && ++edits > MaxEdits)
                    break;
                homology = h;
            }

            return homology;
        }

        if (end <= start)
            return 0;

        int half = (end - start) / 2;
        // Backward then forward from the two breakends: the longest extension with identity >= 0.9.
        Scan(Math.Min(Math.Min(MaxHomology, half), start), h => reference[start - h] == reference[end - h]);
        Scan(Math.Max(0, Math.Min(Math.Min(MaxHomology, half), length - end - 1)),
            h => reference[start + h] == reference[end + h]);
        return homology;

        void Scan(int limit, Func<int, bool> same)
        {
            int edits = 0, lastGood = 0;
            for (int h = 1; h <= limit; h++)
            {
                if (!same(h))
                    edits++;
                double identity = 1.0 - (double)edits / h;
                if (identity >= MinIdentity)
                {
                    homology = Math.Max(homology, h);
                    lastGood = h;
                }
                else if (h - lastGood > EarlyStopGap && identity < StopIdentity)
                {
                    break;
                }
            }
        }
    }

    /// <summary>Distinct oriented sequences (and MAPQs) of the primary records assigned to each call.</summary>
    private static (List<string> Sequences, List<int> Qualities)[] CollectBreakpointReads(
        List<SplitReadCall> calls, Dictionary<string, int> chromosomeIndex, SplitReadInput input, int maxReads)
    {
        // A read is tracked by (chromosome, primary start, read); the first cluster (class, record) keeps it.
        var store = new Dictionary<(int Chromosome, int Start, int Read), int>();
        foreach (var entry in calls
                     .SelectMany((call, index) => call.Reads.Select(r => (call.SvClass, r.Record, r.Read, r.ReadStart, index)))
                     .OrderBy(e => e.SvClass)
                     .ThenBy(e => e.Record))
        {
            if (entry.ReadStart == -1)
                continue;
            var call = calls[entry.index];
            store.TryAdd((call.Chromosome, entry.ReadStart, entry.Read), entry.index);
            store.TryAdd((call.Chromosome2, entry.ReadStart, entry.Read), entry.index);
        }

        var result = new (List<string> Sequences, List<int> Qualities)[calls.Count];
        var seen = new HashSet<string>[calls.Count];
        for (int i = 0; i < calls.Count; i++)
        {
            result[i] = (new List<string>(), new List<int>());
            seen[i] = new HashSet<string>(StringComparer.Ordinal);
        }

        foreach (var record in input.Records
                     .Where(r => (r.Flag & (SamSecondary | SamSupplementary)) == 0)
                     .OrderBy(r => chromosomeIndex[r.ReferenceName])
                     .ThenBy(r => r.Position))
        {
            if (string.IsNullOrEmpty(record.Sequence) || record.Sequence == "*")
                continue;
            int chromosome = chromosomeIndex[record.ReferenceName];
            int start = record.Position - 1;
            if (!store.TryGetValue((chromosome, start, input.ReadId(record)), out int index))
                continue;

            var call = calls[index];
            if (result[index].Sequences.Count >= maxReads)
                continue;

            string sequence = record.Sequence.ToUpperInvariant();
            bool secondBreakend = call.SvClass switch
            {
                >= DellyTranslocation => chromosome == call.Chromosome2,
                0 => (long)start + 25 > call.Start,
                1 => (long)start + 25 > call.End,
                _ => false
            };
            bool reverse = call.SvClass switch
            {
                DellyTranslocation => secondBreakend,
                DellyTranslocation + 1 => !secondBreakend,
                0 => secondBreakend,
                1 => !secondBreakend,
                _ => false
            };
            if (reverse)
                sequence = DnaSequence.GetReverseComplementString(sequence);

            if (seen[index].Add(sequence))
            {
                result[index].Sequences.Add(sequence);
                result[index].Qualities.Add(record.MappingQuality);
            }
        }

        return result;
    }

    /// <summary>
    /// DELLY <c>alignConsensus</c>: split-align the consensus to the reference slice of the breakpoint and derive
    /// base-exact coordinates; null when the alignment does not support the call.
    /// </summary>
    private static AssembledBreakpoint? AlignConsensus(
        SplitReadCall call, string consensus, string[] references, int support, int medianQuality)
    {
        if (consensus.Length < 2 * DellyMinFlankSize + (long)call.InsertLength)
            return null;

        int svClass = call.SvClass;
        string chromosome1 = references[call.Chromosome], chromosome2 = references[call.Chromosome2];
        if (SplitAlign(svClass, call.Start, call.End, consensus, call.InsertLength, chromosome1, chromosome2)
            is not { } aligned)
            return null;
        var (window, reference, rows, split) = aligned;

        if (TransformCoordinates(window, reference.Length, split, svClass) is not { } position)
            return null;
        var (start, end) = position;
        if (svClass < DellyTranslocation && start >= end)
            return null;

        string? referenceAllele = null, alternateAllele = null;
        if ((long)call.End - call.Start <= DellyIndelSize && svClass is DellyDeletion or DellyInsertion)
            (referenceAllele, alternateAllele) = Alleles(rows.Consensus, rows.Reference, split);

        int interval = Math.Max(split.HomologyLeft, split.HomologyRight);
        int insertion = split.ConsensusEnd - split.ConsensusStart - 1;
        var breakpoint = call.Breakpoint with
        {
            Position1 = start,
            Position2 = end,
            SupportingReads = support,
            Quality = medianQuality,
            InsertionLength = svClass == DellyInsertion ? insertion : null
        };

        return new AssembledBreakpoint(
            breakpoint,
            HomologyLength: Math.Max(0, split.HomologyLeft + split.HomologyRight - 2),
            InsertionLength: insertion,
            ConfidenceInterval: interval,
            AlignmentQuality: split.Identity,
            Consensus: consensus,
            ConsensusBreakpoint: split.ConsensusStart,
            ReferenceAllele: referenceAllele,
            AlternateAllele: alternateAllele);
    }

    /// <summary>
    /// split.h <c>_getSVRef</c>, <c>_consRefAlignment</c> and <c>_findSplit</c>: the reference slice around a
    /// breakpoint, the consensus alignment to it and its split; null when the consensus does not support one.
    /// </summary>
    private static (BreakpointWindow Window, string Reference, (char[] Consensus, char[] Reference) Rows, SplitDescriptor Split)?
        SplitAlign(
            int svClass, int start, int end, string consensus, int insertLength, string chromosome1, string chromosome2)
    {
        int boundary = svClass == DellyInsertion
            ? Math.Max((consensus.Length - insertLength) / 3, DellyMinFlankSize)
            : consensus.Length;
        var window = BreakpointWindow.Create(svClass, start, end, boundary, chromosome1.Length, chromosome2.Length);
        string reference = BreakpointReference(window, svClass, chromosome1, chromosome2);

        var alignment = svClass == DellyInsertion
            ? SplitReadConsensusAlignment.SplitInsertion(consensus, reference, DnaSequence.GetReverseComplementString)
            : SplitReadConsensusAlignment.SplitNeedle(consensus, reference, DnaSequence.GetReverseComplementString);
        if (alignment is not { } rows)
            return null;

        return FindSplit(consensus, reference, rows.Consensus, rows.Reference, svClass) is { } split
            ? (window, reference, rows, split)
            : null;
    }

    /// <summary>Reference windows around both breakends (0-based, half-open; tags.h <c>_initBreakpoint</c>).</summary>
    private readonly record struct BreakpointWindow(
        int Start, int End, int StartBegin, int StartEnd, int EndBegin, int EndEnd)
    {
        public static BreakpointWindow Create(int svClass, int start, int end, int boundary, int length1, int length2)
        {
            bool apart = svClass >= DellyTranslocation || svClass == DellyInsertion;
            int middle = (int)(((long)start + end) / 2);
            return new BreakpointWindow(
                start, end,
                Math.Max(0, start - boundary),
                apart ? (int)Math.Min(length1, (long)start + boundary) : (int)Math.Min((long)start + boundary, middle),
                apart ? Math.Max(0, end - boundary) : Math.Max(middle + 1, end - boundary),
                (int)Math.Min(length2, (long)end + boundary));
        }
    }

    /// <summary>The reference the consensus is expected to align to (split.h <c>_getSVRef</c>).</summary>
    private static string BreakpointReference(BreakpointWindow w, int svClass, string chromosome1, string chromosome2)
    {
        static string Slice(string s, int from, int to)
        {
            from = Math.Clamp(from, 0, s.Length);
            return s[from..Math.Clamp(to, from, s.Length)];
        }

        static string Reverse(string s) => DnaSequence.GetReverseComplementString(s);

        bool large = (long)w.End - w.Start > DellyConsensusWindow;
        string left = Slice(chromosome1, w.StartBegin, w.StartEnd);
        string right = Slice(chromosome2, w.EndBegin, w.EndEnd);
        return svClass switch
        {
            DellyTranslocation => left + Reverse(right),
            DellyTranslocation + 1 => Reverse(left) + right,
            DellyTranslocation + 2 => left + right,
            DellyTranslocation + 3 => right + left,
            DellyDeletion => (long)w.End - w.Start <= DellyIndelSize ? Slice(chromosome1, w.StartBegin, w.EndEnd) : left + right,
            DellyInsertion => Slice(chromosome1, w.StartBegin, w.EndEnd),
            DellyDuplication => right + left,
            0 => large
                ? left + Reverse(right)
                : left + Reverse(Slice(chromosome1, w.Start, w.EndEnd)) + Slice(chromosome1, w.End, w.EndEnd),
            _ => large
                ? Reverse(left) + right
                : Slice(chromosome1, w.StartBegin, w.Start) + Reverse(Slice(chromosome1, w.StartBegin, w.End)) + right
        };
    }

    /// <summary>The longest gap of a consensus-to-reference alignment and its homology (split.h <c>AlignDescriptor</c>).</summary>
    private readonly record struct SplitDescriptor(
        int ConsensusStart, int ConsensusEnd, int ReferenceStart, int ReferenceEnd,
        int HomologyLeft, int HomologyRight, float Identity);

    /// <summary>split.h <c>_findSplit</c>, <c>_percentIdentity</c> and <c>_findHomology</c>.</summary>
    private static SplitDescriptor? FindSplit(
        string consensus, string reference, char[] consensusRow, char[] referenceRow, int svClass)
    {
        bool insertion = svClass == DellyInsertion;
        int cStart = 0, cEnd = 0, rStart = 0, rEnd = 0, gapStart = 0, gapEnd = 0;
        int referenceIndex = 0, consensusIndex = 0, gapReference = 0, gapConsensus = 0, gapColumn = 0;
        bool inGap = false;
        for (int j = 0; j < consensusRow.Length; j++)
        {
            if (consensusRow[j] != '-') consensusIndex++;
            if (referenceRow[j] != '-') referenceIndex++;
            if ((consensusRow[j] == '-' || referenceRow[j] == '-') && referenceIndex > 0 && consensusIndex > 0)
            {
                if (!inGap)
                {
                    gapConsensus = consensusRow[j] != '-' ? consensusIndex - 1 : consensusIndex;
                    gapReference = referenceRow[j] != '-' ? referenceIndex - 1 : referenceIndex;
                    gapColumn = j;
                    inGap = true;
                }
            }
            else
            {
                bool longer = insertion
                    ? consensusIndex - gapConsensus > cEnd - cStart
                    : referenceIndex - gapReference > rEnd - rStart;
                if (inGap && longer)
                {
                    (rStart, rEnd, cStart, cEnd) = (gapReference, referenceIndex, gapConsensus, consensusIndex);
                    (gapStart, gapEnd) = (gapColumn, j - 1);
                }

                inGap = false;
            }
        }

        if (rEnd <= rStart)
            return null;

        bool valid = insertion
            ? rEnd - rStart < 5 && cEnd - cStart > 15
            : cEnd - cStart < 5 && rEnd - rStart > 15;
        if (!valid)
            return null;

        float identity = FlankIdentity(consensusRow, referenceRow, gapStart, gapEnd);
        if (identity < DellyMinFlankIdentity)
            return null;

        static string Reversed(string s) => new(s.Reverse().ToArray());

        int homologyLeft, homologyRight;
        if (insertion)
        {
            homologyRight = SplitReadConsensusAlignment.LongestHomology(consensus[cStart..], reference[(rEnd - 1)..]);
            homologyLeft = SplitReadConsensusAlignment.LongestHomology(
                Reversed(consensus[..(cEnd - 1)]), Reversed(reference[..rStart]));
        }
        else
        {
            homologyRight = SplitReadConsensusAlignment.LongestHomology(consensus[(cEnd - 1)..], reference[rStart..]);
            homologyLeft = SplitReadConsensusAlignment.LongestHomology(
                Reversed(consensus[..cStart]), Reversed(reference[..(rEnd - 1)]));
        }

        // Both flanks must reach beyond the homology by the minimum flank size.
        if ((long)homologyLeft + DellyMinFlankSize > cStart || consensusIndex < (long)cEnd + homologyRight + DellyMinFlankSize ||
            (long)homologyLeft + DellyMinFlankSize > rStart || referenceIndex < (long)rEnd + homologyRight + DellyMinFlankSize)
            return null;

        return new SplitDescriptor(cStart, cEnd, rStart, rEnd, homologyLeft, homologyRight, identity);
    }

    /// <summary>Matches / (matches + mismatches + internal gap columns) outside the split gap.</summary>
    private static float FlankIdentity(char[] consensusRow, char[] referenceRow, int gapStart, int gapEnd)
    {
        bool consensusSeen = false, referenceSeen = false, inGap = false;
        int gapColumns = 0, mismatches = 0, matches = 0;
        for (int j = 0; j < consensusRow.Length; j++)
        {
            if (j >= gapStart && j <= gapEnd)
                continue;
            if (consensusRow[j] != '-') consensusSeen = true;
            if (referenceRow[j] != '-') referenceSeen = true;
            if (consensusRow[j] == '-' || referenceRow[j] == '-')
            {
                if (referenceSeen && consensusSeen)
                {
                    if (!inGap)
                    {
                        inGap = true;
                        gapColumns = 0;
                    }

                    gapColumns++;
                }
            }
            else
            {
                if (inGap)
                {
                    mismatches += gapColumns;
                    inGap = false;
                }

                if (consensusRow[j] == referenceRow[j]) matches++;
                else mismatches++;
            }
        }

        return (float)matches / (matches + mismatches);
    }

    /// <summary>Alignment coordinates to genome coordinates (split.h <c>_coordTransform</c>).</summary>
    private static (int Start, int End)? TransformCoordinates(
        BreakpointWindow w, int referenceLength, SplitDescriptor split, int svClass)
    {
        int rStart = split.ReferenceStart, rEnd = split.ReferenceEnd;
        bool large = (long)w.End - w.Start > DellyConsensusWindow;

        if (svClass == DellyInsertion || (svClass == DellyDeletion && (long)w.End - w.Start <= DellyIndelSize))
            return (w.StartBegin + rStart, w.StartBegin + rEnd);

        // Length of the first reference piece: the split must span the join of the two pieces.
        int annealed = svClass switch
        {
            DellyDuplication or DellyTranslocation + 3 => w.EndEnd - w.EndBegin,
            1 when !large => w.Start - w.StartBegin + (w.End - w.StartBegin),
            _ => w.StartEnd - w.StartBegin
        };
        if (rStart >= annealed || rEnd < annealed)
            return null;

        return svClass switch
        {
            DellyTranslocation => (w.StartBegin + rStart, w.EndBegin + (referenceLength - rEnd) + 1),
            DellyTranslocation + 1 => (w.StartBegin + (annealed - rStart) + 1, w.EndBegin + (rEnd - annealed)),
            DellyTranslocation + 3 or DellyDuplication => (w.StartBegin + (rEnd - annealed), w.EndBegin + rStart),
            0 when large => (w.StartBegin + rStart, w.EndBegin + (referenceLength - rEnd) + 1),
            0 => (w.StartBegin + rStart, w.EndEnd - (rEnd - annealed)),
            1 => (w.StartBegin + (annealed - rStart) + 1, w.EndBegin + (rEnd - annealed)),
            _ => (w.StartBegin + rStart, w.EndBegin + (rEnd - annealed)) // deletion, 3to5
        };
    }

    /// <summary>Exact REF and ALT of a small indel, from the column of the last left-flank base on.</summary>
    private static (string Reference, string Alternate) Alleles(
        char[] consensusRow, char[] referenceRow, SplitDescriptor split)
    {
        var reference = new System.Text.StringBuilder();
        var alternate = new System.Text.StringBuilder();
        int consensusIndex = 0;
        bool inside = false;
        for (int j = 0; j < consensusRow.Length; j++)
        {
            if (consensusRow[j] != '-')
            {
                consensusIndex++;
                if (consensusIndex == split.ConsensusStart) inside = true;
                else if (consensusIndex == split.ConsensusEnd) inside = false;
            }

            if (!inside)
                continue;
            if (consensusRow[j] != '-') alternate.Append(consensusRow[j]);
            if (referenceRow[j] != '-') reference.Append(referenceRow[j]);
        }

        return (reference.ToString(), alternate.ToString());
    }

    /// <summary>A split-read SV record as DELLY's <c>mergeSort</c> sees it; Assembled is null when assembly failed.</summary>
    private sealed record SrRecord(
        int Chromosome, int Start, int Chromosome2, int End, int SvClass, int Support, int Interval,
        int InsertLength, long QualitySum, int MedianQuality, string Consensus, AssembledBreakpoint? Assembled)
    {
        public static SrRecord From(SplitReadCall call, AssembledBreakpoint? assembled, long readQualitySum) =>
            assembled is null
                ? new(call.Chromosome, call.Start, call.Chromosome2, call.End, call.SvClass, 0, 0,
                    call.InsertLength, call.QualitySum, (int)(call.QualitySum / call.CliqueSize), "", null)
                : new(call.Chromosome, assembled.Breakpoint.Position1, call.Chromosome2, assembled.Breakpoint.Position2,
                    call.SvClass, assembled.Breakpoint.SupportingReads, assembled.ConfidenceInterval,
                    assembled.InsertionLength, readQualitySum, (int)assembled.Breakpoint.Quality,
                    assembled.Consensus, assembled);
    }

    /// <summary>
    /// shortpe.h <c>mergeSort</c> for split-read calls no paired-end call takes: assembled records minus precise
    /// duplicates. <paramref name="sorted"/> is the whole list in DELLY's record order.
    /// </summary>
    private static List<SrRecord> RemovePreciseDuplicates(List<SrRecord> records, out List<SrRecord> sorted)
    {
        sorted = records;
        records.Sort((a, b) =>
        {
            int c = (a.Chromosome, a.Start, a.Chromosome2, a.End).CompareTo((b.Chromosome, b.Start, b.Chromosome2, b.End));
            if (c != 0) return c;
            c = (b.Support, a.SvClass, a.InsertLength).CompareTo((a.Support, b.SvClass, b.InsertLength));
            if (c != 0) return c;
            c = (b.QualitySum, b.MedianQuality).CompareTo((a.QualitySum, a.MedianQuality));
            return c != 0 ? c : string.CompareOrdinal(a.Consensus, b.Consensus);
        });

        var kept = new List<SrRecord>();
        for (int i = 0; i < records.Count; i++)
        {
            var call = records[i];
            if (call.Assembled is null || IsDuplicate(i, 1) || IsDuplicate(i, -1))
                continue;
            kept.Add(call);
        }

        return kept;

        bool IsDuplicate(int i, int step)
        {
            var call = records[i];
            for (int j = i + step; j >= 0 && j < records.Count; j += step)
            {
                var other = records[j];
                if (Math.Abs((long)call.Start - other.Start) > DellyPreciseDuplicateWindow)
                    break;
                if (call.SvClass != other.SvClass || call.Chromosome != other.Chromosome ||
                    call.Chromosome2 != other.Chromosome2)
                    continue;

                // DELLY's interval test is inclusive looking forward and exclusive looking backward.
                long edge = step > 0 ? 0 : 1;
                bool within = Math.Abs((long)call.Start - other.Start) <= other.Interval - edge &&
                              Math.Abs((long)call.End - other.End) <= other.Interval - edge;
                if (within && (call.Support < other.Support || (i < j && call.Support == other.Support)))
                    return true;
            }

            return false;
        }
    }
}
