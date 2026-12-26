using System.Text;

namespace Seqeron.Genomics.Oncology;

/// <summary>
/// The transcript and the peptide of an event as Arriba prints them, ported from <c>suhrig/arriba</c> v2.5.1 (<c>source/output_fusions.cpp</c>: <c>pileup_chimeric_alignments</c>, <c>get_sequence_from_pileup</c>,
/// <c>get_fusion_transcript_sequence</c>, <c>get_transcripts</c>, <c>fill_gaps_in_fusion_transcript_sequence</c>; <c>source/annotate_protein_domains.cpp</c>: <c>get_reading_frame</c>,
/// <c>get_fusion_peptide_sequence</c>).
/// </summary>
public static partial class OncologyAnalyzer
{
    #region Arriba: assembly of the fusion transcript (ONCO-FUSION-001, review 2026-09 B23 WP19 / A2-8)

    private const string ArribaEllipsis = "...", ArribaIntron = "___";

    /// <summary><c>string::npos</c>, for positions that are compared with each other.</summary>
    private const int ArribaNotFound = int.MaxValue;

    // `text.find(value, from)`
    private static int ArribaFind(string text, string value, int from = 0)
    {
        int at = from > text.Length ? -1 : text.IndexOf(value, from, StringComparison.Ordinal);
        return at < 0 ? ArribaNotFound : at;
    }

    private static bool IsLowerCaseBase(char c) => c is 'a' or 'c' or 'g' or 't';

    // ---------------------------------------------------------------- the pileup

    /// <summary>
    /// <c>pileup_t</c>: the alleles of every position next to a breakpoint. An allele is a base, a dash (deletion), a base with the insertion in front of it, or the start (<c>&gt;</c>), the inside (<c>_</c>) or the
    /// end (<c>&lt;</c>) of an intron.
    /// </summary>
    private sealed class ArribaPileup
    {
        private readonly SortedDictionary<int, SortedList<string, uint>> _columns = new();
        private readonly Dictionary<(int Start, int End), uint> _introns = new();

        /// <summary>Positions with the same alleles: one position, or the part of an intron in which no read aligns.</summary>
        public readonly record struct Column(int First, int Last, SortedList<string, uint> Alleles)
        {
            public uint Coverage => (uint)Alleles.Values.Sum(n => n);
        }

        private void Count(int position, string allele, uint reads = 1)
        {
            if (!_columns.TryGetValue(position, out SortedList<string, uint>? alleles))
            {
                _columns[position] = alleles = new SortedList<string, uint>(StringComparer.Ordinal);
            }

            alleles[allele] = alleles.GetValueOrDefault(allele) + reads;
        }

        /// <summary><c>pileup_chimeric_alignments</c> for one of the alignments (0 = MATE1, 1 = MATE2 or split read, 2 = supplementary) of every fragment.</summary>
        public void Add(List<ArribaFragment> fragments, int which, bool reverseComplement, BreakpointDirection direction, int breakpoint)
        {
            foreach (ArribaFragment fragment in fragments.Where(f => f.Filter != ArribaFilter.Duplicates))
            {
                ArribaAlignment read = fragment.Alignments[which];
                bool isNear = (fragment.IsSplitRead, direction) switch
                {
                    (true, _) => which == 0 || read.Start == breakpoint || read.End == breakpoint, // alternative alignments would mess up the pileup
                    (_, BreakpointDirection.Downstream) => read.ForwardStrand && read.End <= breakpoint + 2 && read.End >= breakpoint - 200, // distant mates might belong to other isoforms
                    _ => !read.ForwardStrand && read.Start >= breakpoint - 2 && read.Start <= breakpoint + 200
                };
                if (isNear)
                {
                    string bases = which == 2 ? fragment.Alignments[1].Sequence : read.Sequence;
                    Add(read, reverseComplement ? ArribaReverseComplement(bases) : bases, fragment.IsSplitRead && which == 1, which == 2, fragment.Name);
                }
            }
        }

        private void Add(ArribaAlignment read, string bases, bool isSplitRead, bool isSupplementary, string name)
        {
            int readOffset = 0, position = read.Start, taken = 0; // taken: 1 when the insertion before took a base of this element
            string Bases(int length) => readOffset <= bases.Length
                ? bases.Substring(readOffset, Math.Min(length, bases.Length - readOffset))
                : throw new ArgumentException($"The bases of the fragment {name} end before its CIGAR string does; a primary alignment must not be hard-clipped."); // out_of_range in the original
            for (int i = 0; i < read.Cigar.Count; i++)
            {
                (ArribaCigarOperation operation, int length) = read.Cigar[i];
                switch (operation)
                {
                    case ArribaCigarOperation.Insertion:
                        Count(position++, Bases(length + 1));
                        readOffset += length + 1;
                        taken = 1;
                        break;
                    case ArribaCigarOperation.ReferenceSkip:
                        int start = position;
                        position += length - taken;
                        _introns[(start, position - 1)] = _introns.GetValueOrDefault((start, position - 1)) + 1;
                        taken = 0;
                        break;
                    case ArribaCigarOperation.Deletion:
                        for (int k = taken; k < length; k++)
                        {
                            Count(position++, "-");
                        }

                        taken = 0;
                        break;
                    case ArribaCigarOperation.HardClip:
                        readOffset += isSupplementary ? length : 0;
                        break;
                    case ArribaCigarOperation.SoftClip when !(isSplitRead && (read.ForwardStrand ? i == 0 : i == read.Cigar.Count - 1)):
                        readOffset += length - taken;
                        break;
                    case ArribaCigarOperation.SoftClip or ArribaCigarOperation.Match or ArribaCigarOperation.SequenceMatch or ArribaCigarOperation.SequenceMismatch:
                        if (operation == ArribaCigarOperation.SoftClip && i == 0 && read.ForwardStrand)
                        {
                            position -= length; // the clipped segment is part of the pileup, to look for non-template bases
                        }

                        for (int k = taken; k < length; k++, readOffset++)
                        {
                            Count(position++, Bases(1));
                        }

                        taken = 0;
                        break;
                }
            }
        }

        /// <summary>The columns in the order of their positions, with the introns.</summary>
        public List<Column> GetColumns()
        {
            foreach (((int start, int end), uint reads) in _introns)
            {
                Count(start, ">", reads);
                Count(end, "<", reads);
            }

            // the reads that span a position with an intron, without a step for each of its bases
            ILookup<int, (int End, uint Reads)> starts = _introns.Where(i => i.Key.End > i.Key.Start).ToLookup(i => i.Key.Start, i => (i.Key.End, i.Value));
            ILookup<int, uint> ends = _introns.Where(i => i.Key.End > i.Key.Start).ToLookup(i => i.Key.End, i => i.Value);
            var columns = new List<Column>(_columns.Count);
            uint spanning = 0;
            foreach ((int position, SortedList<string, uint> alleles) in _columns)
            {
                if (spanning > 0 && columns[^1].Last + 1 < position)
                {
                    columns.Add(new Column(columns[^1].Last + 1, position - 1, new SortedList<string, uint>(StringComparer.Ordinal) { ["_"] = spanning }));
                }

                spanning -= (uint)ends[position].Sum(n => n);
                if (spanning > 0)
                {
                    alleles["_"] = alleles.GetValueOrDefault("_") + spanning;
                }

                spanning += (uint)starts[position].Sum(n => n.Reads);
                columns.Add(new Column(position, position, alleles));
            }

            return columns;
        }
    }

    private static bool IsIntronAllele(string allele) => allele is "_" or ">" or "<";

    /// <summary><c>get_sequence_from_pileup</c>: the most frequent alleles from the pileup, on the forward strand; -1 stands for a character without a position.</summary>
    private static (string Sequence, List<int> Positions, string Clipped) ArribaSequenceFromPileup(ArribaPileup pileup, int breakpoint, BreakpointDirection direction, string? contigSequence)
    {
        List<ArribaPileup.Column> columns = pileup.GetColumns();
        var sequence = new StringBuilder();
        var clipped = new StringBuilder();
        var positions = new List<int>();

        // regions with a low coverage far from the breakpoint probably belong to other isoforms
        const float LowCoverageFraction = 0.10f;
        float lowCoverage = (columns.Count == 0 ? 0 : columns.Max(c => c.Coverage)) * LowCoverageFraction;
        int from = 0, to = columns.Count;
        if (direction == BreakpointDirection.Downstream)
        {
            int sufficient = columns.FindIndex(c => !(c.Coverage < lowCoverage));
            from = Math.Max(0, (sufficient < 0 ? columns.Count : sufficient) - 1); // the last one with a low coverage is kept
        }
        else
        {
            int sufficient = columns.FindLastIndex(c => c.Coverage > lowCoverage);
            to = sufficient < 0 ? columns.Count : sufficient + 1;
        }

        void AddGap(string characters)
        {
            sequence.Append(characters);
            positions.AddRange(Enumerable.Repeat(-1, characters.Length));
        }

        bool intronOpen = false, intronClosed = true;
        for (int i = from; i < to; i++)
        {
            int position = columns[i].First;
            if (i != from && columns[i - 1].Last < position - 1 && !intronOpen)
            {
                AddGap(ArribaEllipsis); // not covered
            }

            string reference = contigSequence is not null && position >= 0 && position < contigSequence.Length ? char.ToUpperInvariant(contigSequence[position]).ToString() : "N";
            string allele = MostFrequentAllele(columns[i].Alleles, reference);
            if (IsIntronAllele(allele))
            {
                if (!intronOpen)
                {
                    AddGap(allele == ">" ? ArribaIntron : ArribaEllipsis + ArribaIntron); // no read shows the start of the intron
                }

                intronClosed = allele == "<" || (intronOpen && intronClosed);
                intronOpen = true;
                continue;
            }

            if (!intronClosed)
            {
                AddGap(ArribaEllipsis); // no read shows the end of the intron
            }

            (intronOpen, intronClosed) = (false, true);
            if (allele.Length > 1 || (allele != reference && reference != "N"))
            {
                allele = allele.ToLowerInvariant(); // differs from the reference
            }

            if (allele.Length > 1) // the inserted bases in brackets and the base behind them
            {
                char last = char.ToUpperInvariant(allele[^1]) == reference[0] ? reference[0] : allele[^1];
                allele = $"[{allele[..^1]}]{last}";
                positions.AddRange(Enumerable.Repeat(-1, allele.Length - 1)); // also when the insertion is on the clipped side, as in the original
            }

            if (direction == BreakpointDirection.Upstream ? position < breakpoint : position > breakpoint)
            {
                clipped.Append(allele);
            }
            else
            {
                sequence.Append(allele);
                positions.Add(position);
            }
        }

        return (sequence.ToString(), positions, clipped.ToString());
    }

    // The allele of most reads; in a tie an intron is preferred to the reference base, and that to other bases. A question mark when less than 75 % of the reads have it.
    private static string MostFrequentAllele(SortedList<string, uint> alleles, string reference)
    {
        string best = alleles.Keys[0];
        foreach ((string allele, uint reads) in alleles)
        {
            if (reads > alleles[best]
                || (reads == alleles[best] && ((allele == reference && !IsIntronAllele(best)) || (allele == "<" && best is not ("_" or ">")) || allele is "_" or ">")))
            {
                best = allele;
            }
        }

        uint coverage = (uint)alleles.Where(a => !IsIntronAllele(a.Key)).Sum(a => a.Value);
        return alleles[best] >= 0.75 * coverage || best == reference ? best : "?";
    }

    // ---------------------------------------------------------------- the transcript

    /// <summary>One gene of the transcript: the sequence next to its breakpoint on the forward strand.</summary>
    private sealed class ArribaMoiety(BreakpointDirection direction, (string Sequence, List<int> Positions, string Clipped) pileup)
    {
        public string Sequence { get; private set; } = pileup.Sequence;

        public List<int> Positions { get; } = pileup.Positions;

        private string Clipped { get; } = pileup.Clipped;

        /// <summary>What <see cref="TryAddNonTemplateBases"/> has added.</summary>
        private string AddedBases { get; set; } = "";

        public bool HasNonTemplateBases { get; private set; }

        /// <summary>Adds characters without position at the breakpoint.</summary>
        public void AddAtBreakpoint(string characters)
        {
            Sequence = direction == BreakpointDirection.Upstream ? characters + Sequence : Sequence + characters;
            Positions.InsertRange(direction == BreakpointDirection.Upstream ? 0 : Positions.Count, Enumerable.Repeat(-1, characters.Length));
        }

        /// <summary>Adds the clipped bases next to the breakpoint, if there are enough.</summary>
        public bool TryAddNonTemplateBases(int count)
        {
            if (Clipped.Length < count)
            {
                return false;
            }

            AddedBases = (direction == BreakpointDirection.Upstream ? Clipped[^count..] : Clipped[..count]).ToLowerInvariant();
            AddAtBreakpoint(AddedBases);
            return true;
        }

        /// <summary>Bases next to the breakpoint that differ from the reference are mostly non-template bases: separates them with a pipe.</summary>
        public void SeparateMismatches()
        {
            int length = Sequence.Length, count = 0;
            bool upstream = direction == BreakpointDirection.Upstream;
            while (count < length && IsLowerCaseBase(Sequence[upstream ? count : length - 1 - count]))
            {
                count++;
            }

            if (count == 0 || count == length)
            {
                return;
            }

            int pipe = upstream ? count : length - count;
            Sequence = Sequence.Insert(pipe, "|");
            for (int i = upstream ? 0 : pipe; i < (upstream ? pipe : Positions.Count); i++)
            {
                Positions[i] = -1;
            }

            Positions.Insert(pipe, -1);
            HasNonTemplateBases = true;
        }

        /// <summary>The sequence in the direction of transcription.</summary>
        public (string Sequence, IEnumerable<int> Positions) Read(bool forward) =>
            forward ? (Sequence, Positions) : (ArribaReverseComplement(Sequence), Enumerable.Reverse(Positions));

        /// <summary>The added bases in the direction of transcription.</summary>
        public string ReadAddedBases(bool forward) => forward ? AddedBases : ArribaReverseComplement(AddedBases);
    }

    /// <summary>
    /// <c>get_fusion_transcript_sequence</c>: the sequence of the transcript next to the junction, assembled from the supporting reads, the 0-based genome position of every character (-1: none), and the bases in it that
    /// were added between the two genes because they align nowhere. The bases between two pipes are not the same: bases of a gene next to the breakpoint that differ from the reference count as non-template bases there.
    /// </summary>
    private static (string Sequence, List<int> Positions, string AddedBases) AssembleArribaTranscript(ArribaFusionEvent f, IReadOnlyDictionary<int, string> assembly)
    {
        if (f.PredictedStrandsAmbiguous || f.TranscriptStartAmbiguous)
        {
            return (".", [-1], "");
        }

        ArribaPileup pileup1 = new(), pileup2 = new();
        bool sameDirection = f.Direction1 == f.Direction2;
        pileup1.Add(f.SplitReadList1, 1, false, f.Direction1, f.Breakpoint1);
        pileup1.Add(f.SplitReadList1, 0, false, f.Direction1, f.Breakpoint1);
        pileup2.Add(f.SplitReadList1, 2, sameDirection, f.Direction2, f.Breakpoint2);
        pileup2.Add(f.SplitReadList2, 1, false, f.Direction2, f.Breakpoint2);
        pileup2.Add(f.SplitReadList2, 0, false, f.Direction2, f.Breakpoint2);
        pileup1.Add(f.SplitReadList2, 2, sameDirection, f.Direction1, f.Breakpoint1);
        foreach (int mate in new[] { 0, 1 })
        {
            pileup1.Add(f.DiscordantMateList, mate, false, f.Direction1, f.Breakpoint1);
            pileup2.Add(f.DiscordantMateList, mate, false, f.Direction2, f.Breakpoint2);
        }

        var gene1 = new ArribaMoiety(f.Direction1, ArribaSequenceFromPileup(pileup1, f.Breakpoint1, f.Direction1, assembly.GetValueOrDefault(f.Gene1.Contig)));
        var gene2 = new ArribaMoiety(f.Direction2, ArribaSequenceFromPileup(pileup2, f.Breakpoint2, f.Direction2, assembly.GetValueOrDefault(f.Gene2.Contig)));
        if (f.SplitReadList1.Count + f.SplitReadList2.Count == 0) // the exact breakpoints are not known
        {
            gene1.AddAtBreakpoint(ArribaEllipsis);
            gene2.AddAtBreakpoint(ArribaEllipsis);
        }

        int nonTemplateBases = CountNonTemplateBases(f.SplitReadList1.Concat(f.SplitReadList2));
        if (nonTemplateBases > 0)
        {
            _ = gene1.TryAddNonTemplateBases(nonTemplateBases) || gene2.TryAddNonTemplateBases(nonTemplateBases);
        }

        gene1.SeparateMismatches();
        gene2.SeparateMismatches();
        (ArribaMoiety five, bool forward5, ArribaMoiety three, bool forward3) = f.TranscriptStartsInGene1
            ? (gene1, f.PredictedStrand1Forward, gene2, f.Direction2 == BreakpointDirection.Upstream) : (gene2, f.PredictedStrand2Forward, gene1, f.Direction1 == BreakpointDirection.Upstream);
        (string sequence5, IEnumerable<int> positions5) = five.Read(forward5);
        (string sequence3, IEnumerable<int> positions3) = three.Read(forward3);
        bool needsPipe = !gene1.HasNonTemplateBases || !gene2.HasNonTemplateBases; // otherwise there could be three
        (string sequence, List<int> positions) =
            SimplifyArribaTranscript(new StringBuilder(sequence5).Append(needsPipe ? "|" : "").Append(sequence3), [.. positions5, .. needsPipe ? new[] { -1 } : [], .. positions3]);
        return (sequence, positions, five.ReadAddedBases(forward5) + three.ReadAddedBases(forward3));
    }

    /// <summary>The number of bases between the two segments of a split read that aligns nowhere, as most reads have it.</summary>
    private static int CountNonTemplateBases(IEnumerable<ArribaFragment> splitReads)
    {
        var reads = new Dictionary<int, int>();
        int best = 0;
        foreach (ArribaFragment fragment in splitReads)
        {
            ArribaAlignment split = fragment.Mate2OrSplitRead, supplementary = fragment.Supplementary;
            int unmapped = (split.ForwardStrand ? split.PreClipping : split.PostClipping) + (supplementary.ForwardStrand ? supplementary.PostClipping : supplementary.PreClipping) - split.Sequence.Length;
            if (unmapped >= 0)
            {
                reads[unmapped] = reads.GetValueOrDefault(unmapped) + 1;
                best = reads[unmapped] > reads.GetValueOrDefault(best) ? unmapped : best;
            }
        }

        return best;
    }

    private static readonly (string Search, string Replacement)[] ArribaSimplifications =
    [
        ("...___|", "|"), ("|___...", "|"), ("___|", "...|"), ("|___", "|..."), ("______", "___"), ("___...___", "___"), ("...___...", "..."), ("......", "...")
    ];

    private static (string Sequence, List<int> Positions) SimplifyArribaTranscript(StringBuilder characters, List<int> positions)
    {
        string sequence = characters.ToString();
        void Replace(int at, int count, string replacement)
        {
            sequence = string.Concat(sequence.AsSpan(0, at), replacement, sequence.AsSpan(at + count));
            positions.RemoveRange(at, count - replacement.Length);
        }

        // few bases between two ellipses, but not the junction
        const int MaxBasesBetweenEllipses = 10;
        for (int first = 0; (first = ArribaFind(sequence, ArribaEllipsis, first)) != ArribaNotFound;)
        {
            int second = ArribaFind(sequence, ArribaEllipsis, first + 3);
            if (second < first + MaxBasesBetweenEllipses + 3 && ArribaFind(sequence, "|", first + 3) > second)
            {
                Replace(first + 3, second - first, "");
            }
            else
            {
                first += 3;
            }
        }

        while (ArribaSimplifications.FirstOrDefault(s => sequence.Contains(s.Search, StringComparison.Ordinal)) is { Search: not null } simplification)
        {
            Replace(ArribaFind(sequence, simplification.Search), simplification.Search.Length, simplification.Replacement);
        }

        while (sequence.StartsWith(ArribaEllipsis, StringComparison.Ordinal) || sequence.StartsWith(ArribaIntron, StringComparison.Ordinal))
        {
            Replace(0, 3, "");
        }

        while (sequence.EndsWith(ArribaEllipsis, StringComparison.Ordinal) || sequence.EndsWith(ArribaIntron, StringComparison.Ordinal))
        {
            sequence = sequence[..^3];
            positions.RemoveRange(positions.Count - 3, 3);
        }

        // Arriba writes question marks for ambiguous bases
        return sequence is "" or "|" or "...|" or "|..." or "...|..." ? (".", [-1]) : (sequence.Replace('n', '?').Replace('N', '?'), positions);
    }

    // ---------------------------------------------------------------- the isoforms

    /// <summary><c>get_transcripts</c>: the isoforms of a gene that fit the introns of the 5' or 3' part of the transcript best.</summary>
    private static List<FusionTranscript> SelectArribaTranscripts(string sequence, List<int> positions, ArribaGene gene, bool? strandForward, bool isFivePrimePart, ArribaExonIndex exons)
    {
        if (strandForward != gene.ForwardStrand)
        {
            return []; // antisense
        }

        // the first and the last character of the part that have a position
        int from, to, breakpoint;
        if (isFivePrimePart)
        {
            from = 0;
            to = sequence.IndexOf('|', StringComparison.Ordinal);
            while (to > 0 && positions[to] == -1)
            {
                to--;
            }

            breakpoint = to;
        }
        else
        {
            from = sequence.LastIndexOf('|');
            while (from >= 0 && from < sequence.Length && positions[from] == -1)
            {
                from++;
            }

            breakpoint = from;
            to = sequence.Length - 1;
        }

        if (breakpoint < 0 || breakpoint >= sequence.Length || positions[breakpoint] == -1)
        {
            return []; // no bases there, or no junction
        }

        if (positions[from] > positions[to])
        {
            (from, to) = (to, from);
        }

        SortedList<int, List<int>> regions = exons.Regions(gene.Contig);
        int first = SortedSearch.LowerBound(regions, positions[from]);
        return BestArribaTranscripts(i => positions[i] + 1L, from, to, breakpoint, Enumerable.Range(first, regions.Count - first).Select(k => (
            regions.Keys[k] + 1L, k > 0 ? regions.Keys[k - 1] + 1L : (long?)null,
            regions.Values[k].Select(e => exons.Exons[e]).Where(e => ReferenceEquals(e.Gene, gene) && e.Source is not null).Select(e => e.Source!.Value))));
    }

    // ---------------------------------------------------------------- the gaps

    /// <summary>
    /// <c>fill_gaps_in_fusion_transcript_sequence</c>: completes the assembled sequence with that of the isoforms, from the gap next to the junction on in both directions; the added bases are in round brackets,
    /// <c>^</c> and <c>$</c> are the start and the end of a transcript.
    /// </summary>
    private static (string Sequence, List<int> Positions) FillArribaTranscriptGaps(string sequence, List<int> positions, (ArribaGene Gene, FusionTranscript? Transcript, bool Forward) part5,
        (ArribaGene Gene, FusionTranscript? Transcript, bool Forward) part3, bool isInternalTandemDuplication, IReadOnlyDictionary<int, string> assembly)
    {
        positions = [.. positions];
        if (part5.Transcript is not null && assembly.TryGetValue(part5.Gene.Contig, out string? contig5))
        {
            sequence = FillArribaGaps5(sequence, positions, part5.Transcript, part5.Forward, isInternalTandemDuplication, contig5);
        }

        if (part3.Transcript is not null && assembly.TryGetValue(part3.Gene.Contig, out string? contig3))
        {
            sequence = FillArribaGaps3(sequence, positions, part3.Transcript, part3.Forward, isInternalTandemDuplication, contig3);
        }

        return (sequence, positions);
    }

    /// <summary>0-based bounds of an exon in the direction of transcription.</summary>
    private static (int First, int Last) ArribaExonInSense(FusionExon exon, bool forward) => forward ? ((int)exon.Start - 1, (int)exon.End - 1) : ((int)exon.End - 1, (int)exon.Start - 1);

    private static bool IsBetween(int position, (int First, int Last) bounds) => position >= Math.Min(bounds.First, bounds.Last) && position <= Math.Max(bounds.First, bounds.Last);

    private static bool IsStrictlyBetween(int position, (int First, int Last) bounds) => position > Math.Min(bounds.First, bounds.Last) && position < Math.Max(bounds.First, bounds.Last);

    /// <summary>The first exon that contains the position, on the way from <c>first_exon</c> on, also on the reverse strand; -1: none.</summary>
    private static int FindArribaExon(FusionTranscript transcript, int position) => transcript.WalkExons(ascending: true).Where(e => transcript.Exons[e].Contains(position + 1L)).DefaultIfEmpty(-1).First();

    /// <summary>The exon where the transcript ends (<c>last_exon</c>, on the reverse strand <c>first_exon</c>).</summary>
    private static int LastArribaExon(FusionTranscript transcript, bool forward) => forward ? transcript.LastExon : transcript.FirstExon;

    private static (int First, int Last) ArribaBounds(FusionTranscript transcript, bool forward) => forward ? ((int)transcript.Start - 1, (int)transcript.End - 1) : ((int)transcript.End - 1, (int)transcript.Start - 1);

    private static string FillArribaGaps5(string sequence, List<int> positions, FusionTranscript transcript, bool forward, bool isInternalTandemDuplication, string contig)
    {
        (int First, int Last) whole = ArribaBounds(transcript, forward);
        char Base(int position) => forward ? char.ToUpperInvariant(contig[position]) : ArribaComplement(char.ToUpperInvariant(contig[position]));
        string MarkStart(string text, int at)
        {
            if (positions[at] != whole.First)
            {
                return text;
            }

            positions.Insert(0, -1);
            return "^" + text;
        }

        int breakpoint = sequence.IndexOf('|', StringComparison.Ordinal), gap = sequence.LastIndexOf('.', breakpoint);
        bool impreciseBreakpoint = gap + 1 == breakpoint && gap >= 3; // "...|": the end of an exon close to it is taken
        if (impreciseBreakpoint)
        {
            gap -= 3;
        }
        else if (IsStrictlyBetween(positions[gap + 1], whole)) // behind the gap or, without a gap, at the start
        {
            gap++;
        }
        else // no gap and the whole transcript: cut to its bounds
        {
            int start = Enumerable.Range(0, breakpoint).FirstOrDefault(i => IsBetween(positions[i], whole));
            positions.RemoveRange(0, start);
            return MarkStart(sequence[start..], 0);
        }

        int exon = -1;
        for (; gap != breakpoint && (exon = FindArribaExon(transcript, positions[gap])) < 0; gap++)
        {
            // to the first base of an exon between the gap and the junction
        }

        if (exon < 0 || (impreciseBreakpoint && (exon == LastArribaExon(transcript, forward) || isInternalTandemDuplication)))
        {
            return sequence;
        }

        var added = new StringBuilder("(");
        var addedPositions = new List<int> { -1 };
        int end = impreciseBreakpoint ? ArribaExonInSense(transcript.Exons[exon], forward).Last : positions[gap];
        foreach ((int First, int Last) bounds in transcript.WalkExons(forward).Select(e => ArribaExonInSense(transcript.Exons[e], forward)))
        {
            int position = bounds.First;
            for (; position != end && IsBetween(position, bounds); position += forward ? 1 : -1)
            {
                added.Append(Base(position));
                addedPositions.Add(position);
            }

            if (position == end)
            {
                break;
            }

            added.Append(ArribaIntron);
            addedPositions.AddRange([-1, -1, -1]);
        }

        if (impreciseBreakpoint)
        {
            gap = breakpoint;
            added.Append(Base(end));
            addedPositions.Add(end);
        }

        added.Append(')').Append(sequence, gap, sequence.Length - gap);
        addedPositions.Add(-1);
        positions.RemoveRange(0, gap);
        positions.InsertRange(0, addedPositions);
        return MarkStart(added.ToString(), 1);
    }

    private static string FillArribaGaps3(string sequence, List<int> positions, FusionTranscript transcript, bool forward, bool isInternalTandemDuplication, string contig)
    {
        (int First, int Last) whole = ArribaBounds(transcript, forward);
        char Base(int position) => forward ? char.ToUpperInvariant(contig[position]) : ArribaComplement(char.ToUpperInvariant(contig[position]));
        string MarkEnd(string text, int fromEnd)
        {
            if (positions[^fromEnd] != whole.Last)
            {
                return text;
            }

            positions.Add(-1);
            return text + "$";
        }

        int breakpoint = sequence.LastIndexOf('|'), gap = ArribaFind(sequence, ArribaEllipsis, breakpoint);
        bool impreciseBreakpoint = gap - 1 == breakpoint && gap + 3 < sequence.Length; // "|...": the start of an exon close to it is taken
        int lastBeforeGap = Math.Min(gap, sequence.Length) - 1;
        if (impreciseBreakpoint)
        {
            gap += 3;
        }
        else if (IsStrictlyBetween(positions[lastBeforeGap], whole)) // before the gap or, without a gap, at the end
        {
            gap = lastBeforeGap;
        }
        else // no gap and the whole transcript: cut to its bounds
        {
            int end = sequence.Length - 1;
            while (end > breakpoint && !IsBetween(positions[end], whole))
            {
                end--;
            }

            if (end > breakpoint && end < sequence.Length - 1)
            {
                sequence = sequence[..(end + 1)];
                positions.RemoveRange(end + 1, positions.Count - end - 1);
            }

            return MarkEnd(sequence, 1);
        }

        int exon = -1;
        for (; gap != breakpoint && (exon = FindArribaExon(transcript, positions[gap])) < 0; gap--)
        {
            // to the last base of an exon between the junction and the gap
        }

        // The start of the first exon is no splice site, but the original excludes the last exon here, as at the 5' end.
        if (exon < 0 || (impreciseBreakpoint && (exon == LastArribaExon(transcript, forward) || isInternalTandemDuplication)))
        {
            return sequence;
        }

        int step = forward ? 1 : -1, start = impreciseBreakpoint ? ArribaExonInSense(transcript.Exons[exon], forward).First : positions[gap];
        var result = new StringBuilder(sequence, 0, impreciseBreakpoint ? breakpoint + 1 : gap + 1, sequence.Length * 2);
        positions.RemoveRange(result.Length, positions.Count - result.Length);
        void Add(char c, int position)
        {
            result.Append(c);
            positions.Add(position);
        }

        Add('(', -1);
        if (impreciseBreakpoint)
        {
            Add(Base(start), start);
        }

        foreach (int e in transcript.WalkExons(exon, forward))
        {
            (int First, int Last) bounds = ArribaExonInSense(transcript.Exons[e], forward);
            int first = forward ? Math.Max(bounds.First, start + step) : Math.Min(bounds.First, start + step);
            for (int position = first; IsBetween(position, bounds); position += step)
            {
                Add(Base(position), position);
            }

            if ((forward ? transcript.ExonRecords[e].Next : transcript.ExonRecords[e].Previous) is not null)
            {
                Add('_', -1);
                Add('_', -1);
                Add('_', -1);
            }
        }

        Add(')', -1);
        return MarkEnd(result.ToString(), 2);
    }

    // ---------------------------------------------------------------- the peptide

    /// <summary><c>get_reading_frame</c>: the position within its codon of the first base of a part of the transcript; -1 when the isoform does not start with ATG or no coding base is transcribed.</summary>
    private static int GetArribaReadingFrame(List<int> positions, int from, int to, FusionTranscript? transcript, bool forward, string contig, out int startCodon)
    {
        startCodon = -1;
        (int First, int Last)[] coding = transcript is null ? [] : ArribaCodingRegion(transcript, forward, adjacent: true);
        if (coding.Length == 0)
        {
            return -1;
        }

        startCodon = coding[0].First;
        if (!forward && startCodon < CodonLength - 1)
        {
            return -1;
        }

        string first = contig.Substring(forward ? startCodon : startCodon - CodonLength + 1, Math.Min(CodonLength, contig.Length - startCodon + (forward ? 0 : CodonLength - 1))).ToUpperInvariant();
        if ((forward ? first : ArribaReverseComplement(first)) != "ATG")
        {
            return -1;
        }

        int frame = -1, codingBase = -1;
        foreach ((int First, int Last) exon in coding)
        {
            codingBase = from > to ? -1 : positions.FindIndex(from, to - from + 1, p => IsBetween(p, exon));
            frame = (frame + Math.Abs((codingBase < 0 ? exon.Last : positions[codingBase]) - exon.First) + 1) % CodonLength;
            if (codingBase >= 0)
            {
                break;
            }
        }

        if (codingBase < 0)
        {
            return -1;
        }

        for (int i = codingBase - 1; i >= from; i--)
        {
            if (positions[i] != -1)
            {
                frame = frame == 0 ? CodonLength - 1 : frame - 1;
            }
        }

        return frame;
    }

    /// <summary>0-based coding regions in the direction of transcription, from the first coding exon on; <paramref name="adjacent"/>: up to the first exon without one.</summary>
    private static (int First, int Last)[] ArribaCodingRegion(FusionTranscript transcript, bool forward, bool adjacent)
    {
        IEnumerable<FusionExon> exons = transcript.WalkExons(forward).Select(e => transcript.Exons[e]).SkipWhile(e => !e.IsCoding);
        exons = adjacent ? exons.TakeWhile(e => e.IsCoding) : exons.Where(e => e.IsCoding);
        return [.. exons.Select(e => forward ? ((int)e.CodingStart - 1, (int)e.CodingEnd - 1) : ((int)e.CodingEnd - 1, (int)e.CodingStart - 1))];
    }

    /// <summary>The residues of the wild-type protein by the 0-based position of the last base of their codon.</summary>
    private static Func<int, char> ArribaWildTypeResidues(FusionTranscript transcript, bool forward, string contig)
    {
        long Sense(int position) => forward ? position + 1L : -(position + 1L);
        Dictionary<long, char> protein = TranslateArribaReference(ReadTranscribedBases((_, start, end) => contig[(int)(start - 1)..(int)end], "", forward,
            ArribaCodingRegion(transcript, forward, adjacent: false).Select(e => (Sense(e.First), Sense(e.Last))))!.Value);
        return position => protein.GetValueOrDefault(Sense(position));
    }

    /// <summary>
    /// <c>get_fusion_peptide_sequence</c> for a transcript assembled from reads: only the bases between the junction and the next gap on both sides are translated; <c>.</c> when the junction itself is in a gap or the
    /// 5' part has no coding base of an isoform that starts with ATG.
    /// </summary>
    private static string TranslateArribaFusion(string sequence, List<int> positions, (ArribaGene Gene, FusionTranscript? Transcript, bool Forward) part5,
        (ArribaGene Gene, FusionTranscript? Transcript, bool Forward) part3, IReadOnlyDictionary<int, string> assembly)
    {
        if (part5.Transcript is null || sequence == "." || sequence.Contains("...|", StringComparison.Ordinal) || sequence.Contains("|...", StringComparison.Ordinal)
            || !assembly.TryGetValue(part5.Gene.Contig, out string? contig5) || !assembly.TryGetValue(part3.Gene.Contig, out string? contig3))
        {
            return ".";
        }

        int end5 = sequence.IndexOf('|', StringComparison.Ordinal) - 1;
        int start5 = Math.Max(0, sequence[..(end5 + 1)].LastIndexOf(ArribaEllipsis, StringComparison.Ordinal));
        while (start5 > 0 && positions[start5] == -1 && sequence[start5] != '|')
        {
            start5++;
        }

        int secondPipe = ArribaFind(sequence, "|", end5 + 2), start3 = secondPipe is ArribaNotFound || secondPipe == end5 + 2 ? end5 + 2 : secondPipe + 1;
        int end3 = Math.Min(ArribaFind(sequence, ArribaEllipsis, start3), sequence.Length) - 1;

        int frame5 = GetArribaReadingFrame(positions, start5, end5, part5.Transcript, part5.Gene.ForwardStrand, contig5, out int startCodon);
        if (frame5 == -1)
        {
            return ".";
        }

        int frame3 = part3.Gene.ForwardStrand == part3.Forward ? GetArribaReadingFrame(positions, start3, end3, part3.Transcript, part3.Gene.ForwardStrand, contig3, out _) : -1;
        Func<int, char> protein5 = ArribaWildTypeResidues(part5.Transcript, part5.Gene.ForwardStrand, contig5);
        Func<int, char> protein3 = frame3 == -1 ? _ => '\0' : ArribaWildTypeResidues(part3.Transcript!, part3.Gene.ForwardStrand, contig3);

        int start = start5 + (frame5 == 0 ? 0 : CodonLength - frame5);
        while (start < end3 && (positions[start] == -1 || (part5.Gene.ForwardStrand ? positions[start] < startCodon : positions[start] > startCodon)))
        {
            start++;
        }

        return TranslateArribaTranscript(sequence, start, end5, start3, end3, i => (i <= end5 ? protein5 : protein3)(positions[i]));
    }

    #endregion
}
