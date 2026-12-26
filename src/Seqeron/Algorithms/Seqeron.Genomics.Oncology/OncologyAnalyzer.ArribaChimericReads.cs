using System.Globalization;
using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Oncology;

/// <summary>
/// From the records of a SAM file to the chimeric alignments of Arriba, ported from <c>suhrig/arriba</c> v2.5.1: <c>read_chimeric_alignments</c> with <c>extract_read_through_alignment</c>,
/// <c>is_tandem_duplication</c>, <c>disjoin_split_read_segments</c> and <c>remove_malformed_alignments</c> (<c>read_chimeric_alignments.cpp</c>), and <c>is_interesting_contig</c> (<c>common.hpp</c>).
/// </summary>
public static partial class OncologyAnalyzer
{
    #region Arriba: SAM records to chimeric alignments (ONCO-FUSION-001, review 2026-09 B23 WP18 / A2-1)

    /// <summary>What <see cref="ReadArribaChimericAlignments"/> takes from the records: the chimeric fragments and the counts that Arriba makes of all reads.</summary>
    public sealed class ArribaChimericReads
    {
        /// <summary><c>chimeric_alignments</c>: split reads, discordant mates, read-through fragments and tandem duplications in ascending ordinal order of their names.</summary>
        /// <exception cref="ArgumentNullException">The value is <c>null</c>.</exception>
        public required IReadOnlyList<ArribaFragment> Fragments { get; init => field = value ?? throw new ArgumentNullException(nameof(Fragments)); }

        /// <summary><c>mapped_reads</c>: records on interesting contigs without the supplementary ones; the e-value depends on it.</summary>
        public ulong MappedReads { get; init; }

        /// <summary><c>mapped_viral_reads_by_contig</c>: reads per viral contig that align without clips, indels and short tandem repeats; one entry per contig (0 for the others).</summary>
        /// <exception cref="ArgumentNullException">The value is <c>null</c>.</exception>
        public required IReadOnlyList<ulong> MappedViralReads { get; init => field = value ?? throw new ArgumentNullException(nameof(MappedViralReads)); }

        /// <summary>The coverage track (<c>coverage_t</c>) of the interesting contigs.</summary>
        /// <exception cref="ArgumentNullException">The value is <c>null</c>.</exception>
        public required ArribaCoverage Coverage { get; init => field = value ?? throw new ArgumentNullException(nameof(Coverage)); }

        /// <summary><c>contigs</c>: names by id without the <c>chr</c> prefix: the contigs of the annotation, then those that only the headers of the SAM files have.</summary>
        /// <exception cref="ArgumentNullException">The value is <c>null</c>.</exception>
        public required IReadOnlyList<string> Contigs { get; init => field = value ?? throw new ArgumentNullException(nameof(Contigs)); }

        /// <summary><c>original_contig_names</c>: names by id as the SAM header spells them (Arriba writes these); a contig that no header has keeps its name in <see cref="Contigs"/>.</summary>
        /// <exception cref="ArgumentNullException">The value is <c>null</c>.</exception>
        public required IReadOnlyList<string> ContigNames { get; init => field = value ?? throw new ArgumentNullException(nameof(ContigNames)); }

        /// <summary>Number of fragments after each file (Arriba prints them as <c>total</c>): the file of the chimeric alignments, if there is one, then the main file.</summary>
        public IReadOnlyList<int> FragmentsPerFile { get; init => field = value ?? throw new ArgumentNullException(nameof(FragmentsPerFile)); } = [];

        /// <summary>Records and fragments that were left out because they contradict each other (Arriba: "SAM records were malformed and ignored").</summary>
        public int MalformedCount { get; init; }

        /// <summary>Secondary alignments that were left out because they lack the <c>HI</c> tag.</summary>
        public int MissingHitIndexCount { get; init; }
    }

    /// <summary>
    /// Arriba <c>is_interesting_contig</c>: whether a contig name matches one of the patterns, e.g. <c>1 2 X NC_*</c>. <c>*</c> stands for any characters at the start, at the end or in the middle; the prefix
    /// <c>chr</c> does not count, <c>M</c> = <c>MT</c>.
    /// </summary>
    /// <param name="contig">Contig name.</param>
    /// <param name="patterns">Patterns, separated by blanks or commas (<c>-i</c>, <c>-v</c>).</param>
    public static bool IsArribaContigMatch(string contig, string patterns)
    {
        ArgumentNullException.ThrowIfNull(contig);
        ArgumentNullException.ThrowIfNull(patterns);
        contig = NormalizeContig(contig);
        foreach (string entry in patterns.Split([' ', ',', '\t', '\n', '\v', '\f', '\r'], StringSplitOptions.RemoveEmptyEntries))
        {
            string pattern = NormalizeContig(entry);
            if (pattern.Length == 0)
            {
                continue;
            }

            bool openEnd = pattern[^1] == '*', openStart = pattern[0] == '*';
            int position = 0;
            foreach (string segment in pattern.Split('*', StringSplitOptions.RemoveEmptyEntries))
            {
                if (position == 0 && !openStart && !contig.StartsWith(segment, StringComparison.Ordinal))
                {
                    position = -1;
                    break;
                }

                position = contig.IndexOf(segment, position, StringComparison.Ordinal); // the first occurrence, as Arriba looks for it, not the best one
                if (position < 0)
                {
                    break;
                }

                position += segment.Length;
            }

            if (position >= 0 && (openEnd || position == contig.Length))
            {
                return true;
            }
        }

        return false;
    }

    private static bool[] ArribaContigMask(IReadOnlyList<string> contigs, string patterns) => contigs.Select(c => IsArribaContigMatch(c, patterns)).ToArray();

    /// <summary>
    /// Arriba <c>read_chimeric_alignments</c>: takes the chimeric alignments from the records of a SAM file and counts mapped reads, viral reads and coverage. Chimeric are: supplementary alignments with the
    /// read they belong to (<c>SA</c> tag, clipped at the end that the fragment continues beyond), pairs that are not proper, pairs or spliced reads that cross from one gene into another (read-through), and clipped
    /// reads whose clipped part repeats the sequence next to it (tandem duplications, name + <c>ITD</c>; STAR does not align them).
    /// </summary>
    /// <param name="annotation">Genes and contigs (<see cref="BuildArribaGeneAnnotation"/>); the contig ids of the result continue its <see cref="ArribaGeneAnnotation.Contigs"/>.</param>
    /// <param name="assembly">Contig id to sequence. The sequences of the interesting contigs are needed; the others are not looked at.</param>
    /// <param name="alignments">Header and records of the aligned reads (<see cref="SequenceIO.ReadSam"/>), in any order; the records are read once.</param>
    /// <param name="chimericAlignments">Header and records of STAR's <c>Chimeric.out.sam</c> (<c>-c</c>), when the chimeric alignments are in a file of their own; <paramref name="alignments"/> then only gives
    /// read-through fragments, tandem duplications and the counts.</param>
    /// <param name="options">Read are <see cref="ArribaOptions.InterestingContigs"/>, <see cref="ArribaOptions.ViralContigs"/>, <see cref="ArribaOptions.ExternalDuplicateMarking"/>,
    /// <see cref="ArribaOptions.MaxItdLength"/> and <see cref="ArribaOptions.DisabledFilters"/> (without <see cref="ArribaFilter.UninterestingContigs"/> every contig is interesting); <c>null</c>: the defaults.</param>
    /// <returns>Fragments and counts. The name of a fragment is the read name, a comma and the <c>HI</c> tag (1 when it is absent).</returns>
    /// <remarks>
    /// Differences from the original: it stops with an error message where this function throws; it takes an unmapped record of <c>Chimeric.out.sam</c> to an undefined contig, here it is ignored; it reads bases
    /// that are not there when a chimeric read has the sequence <c>*</c>, here that is an error. Kept as it is: with single-end reads and <paramref name="chimericAlignments"/> the fragments of that file are
    /// checked a second time after the main file, in the form that the first check gave them, and are all discarded as malformed (<see cref="ArribaChimericReads.MalformedCount"/>). Single-end libraries
    /// therefore need the chimeric alignments in the main file (STAR <c>--chimOutType WithinBAM</c>).
    /// </remarks>
    /// <exception cref="ArgumentException">An interesting contig has no sequence; no read is mapped to an interesting contig; there is no split read and no discordant pair; a record contradicts itself.</exception>
    public static ArribaChimericReads ReadArribaChimericAlignments(
        ArribaGeneAnnotation annotation, IReadOnlyDictionary<int, string> assembly, (SequenceIO.SamHeader Header, IEnumerable<SequenceIO.SamRecord> Records) alignments,
        (SequenceIO.SamHeader Header, IEnumerable<SequenceIO.SamRecord> Records)? chimericAlignments = null, ArribaOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(annotation);
        ArgumentNullException.ThrowIfNull(assembly);
        if (alignments.Header is null || alignments.Records is null)
        {
            throw new ArgumentException("The header or the records are missing.", nameof(alignments));
        }

        if (chimericAlignments is { Header: null } or { Records: null })
        {
            throw new ArgumentException("The header or the records are missing.", nameof(chimericAlignments));
        }

        options ??= new ArribaOptions();
        options.Check();
        var reader = new ArribaSamReader(annotation, assembly, options, alignments.Header, chimericAlignments?.Header);
        if (chimericAlignments is { } separate)
        {
            reader.ReadChimericFile(separate.Header, separate.Records);
        }

        reader.ReadMainFile(alignments.Header, alignments.Records, chimericAlignments is not null);
        return reader.Result();
    }

    /// <summary>The state of <c>read_chimeric_alignments</c>, which Arriba keeps over both files.</summary>
    private sealed class ArribaSamReader
    {
        private readonly ArribaGeneAnnotation _annotation;
        private readonly IReadOnlyDictionary<int, string> _assembly;
        private readonly ArribaOptions _options;
        private readonly List<string> _contigs, _contigNames;
        private readonly Dictionary<string, int> _contigIds = new(StringComparer.Ordinal);
        private readonly bool[] _interesting, _viral;
        private readonly ArribaCoverage _coverage;
        private readonly Dictionary<string, Mates> _fragments = new(StringComparer.Ordinal);
        private readonly ulong[] _viralReads;
        private readonly List<int> _fragmentsPerFile = new();
        private ulong _mappedReads;
        private int _malformed, _missingHitIndex;

        public ArribaSamReader(ArribaGeneAnnotation annotation, IReadOnlyDictionary<int, string> assembly, ArribaOptions options, SequenceIO.SamHeader main, SequenceIO.SamHeader? chimeric)
        {
            (_annotation, _options) = (annotation, options);
            _contigs = annotation.Contigs.ToList();
            for (int i = 0; i < _contigs.Count; i++)
            {
                if (!_contigIds.TryAdd(_contigs[i], i))
                {
                    throw new ArgumentException($"The contig {_contigs[i]} occurs twice.", nameof(annotation));
                }
            }

            if (annotation.Genes.FirstOrDefault(g => g.Contig < 0 || g.Contig >= _contigs.Count) is { } gene)
            {
                throw new ArgumentException($"Gene {gene.Id} lies on contig {gene.Contig}, which has no name in the annotation.", nameof(annotation));
            }

            _contigNames = _contigs.ToList();
            foreach ((string name, _) in (chimeric?.GetReferenceSequences() ?? []).Concat(main.GetReferenceSequences()))
            {
                string contig = NormalizeContig(name);
                if (_contigIds.TryAdd(contig, _contigs.Count))
                {
                    _contigs.Add(contig);
                    _contigNames.Add(name);
                }

                _contigNames[_contigIds[contig]] = name;
            }

            _interesting = ArribaContigMask(_contigs, options.EffectiveInterestingContigs);
            _viral = ArribaContigMask(_contigs, options.ViralContigs);
            _assembly = InterestingSequences(assembly, _interesting);
            for (int i = 0; i < _contigs.Count; i++)
            {
                if (_interesting[i] && !_assembly.ContainsKey(i))
                {
                    throw new ArgumentException($"The sequence of the contig {_contigs[i]} is missing; leave the contig out of the interesting contigs or add its sequence.", nameof(assembly));
                }
            }

            _coverage = new ArribaCoverage(_contigs.Select((_, i) => _assembly.TryGetValue(i, out string? sequence) ? sequence.Length : 0).ToArray());
            _viralReads = new ulong[_contigs.Count];
        }

        // ---------------------------------------------------------------- the records

        /// <summary>A mapped record (<c>bam1_t</c>).</summary>
        private sealed class Record
        {
            public Record(SequenceIO.SamRecord record, string name, int contig)
            {
                (Name, Flag, Contig, Position) = (name, record.Flag, contig, record.Position - 1);
                Cigar = ArribaAlignment.ParseCigar(record.Cigar);
                HasOtherAlignments = record.GetTag("SA") is not null;
                Bases = record.Sequence is null or "*" ? "" : ArribaReadBases(record.Sequence);
                EndPosition = Position + Math.Max(1, ReferenceLength(Cigar.Count));
                if (Bases.Length > 0 && ReadLength(Cigar.Count) != Bases.Length)
                {
                    throw new ArgumentException($"The CIGAR string and the sequence of the read {record.ReadName} have different lengths.");
                }
            }

            public string Name { get; }

            public int Flag { get; }

            public int Contig { get; }

            /// <summary><c>core.pos</c>, 0-based.</summary>
            public int Position { get; }

            /// <summary><c>bam_endpos</c>: the position after the last aligned base, 0-based.</summary>
            public int EndPosition { get; }

            public IReadOnlyList<ArribaCigarElement> Cigar { get; }

            /// <summary>The bases in the alphabet of BAM records, empty for <c>*</c>.</summary>
            public string Bases { get; }

            /// <summary>The record has an <c>SA</c> tag.</summary>
            public bool HasOtherAlignments { get; }

            public bool IsPaired => SequenceIO.IsPaired(Flag);

            public bool Forward => !SequenceIO.IsReverse(Flag);

            /// <summary><c>bam_cigar2rlen</c>: bases of the reference that the first operations cover.</summary>
            public int ReferenceLength(int operations) => Length(operations, 2);

            /// <summary><c>bam_cigar2qlen</c>: bases of the read that the first operations cover.</summary>
            public int ReadLength(int operations) => Length(operations, 1);

            private int Length(int operations, int consumed)
            {
                int length = 0;
                for (int i = 0; i < operations; i++)
                {
                    length += (ArribaCoverage.CigarType(Cigar[i].Operation) & consumed) != 0 ? Cigar[i].Length : 0;
                }

                return length;
            }

            public ArribaBamRecord ToBamRecord() =>
                new() { Contig = Contig, Position = Position, Cigar = Cigar, IsPaired = IsPaired, IsProperPair = SequenceIO.IsProperPair(Flag), IsReverse = !Forward };
        }

        /// <summary>
        /// The contig of a record as htslib reads it: <c>null</c> for an unmapped record and for one that htslib makes unmapped (contig <c>*</c> or not in the header, position 0, CIGAR <c>*</c>).
        /// </summary>
        private static int? MappedContig(SequenceIO.SamRecord record, Dictionary<string, int> references) =>
            !SequenceIO.IsUnmapped(record.Flag) && record.Position > 0 && record.Cigar != "*" && references.TryGetValue(record.ReferenceName, out int contig) ? contig : null;

        private Dictionary<string, int> References(SequenceIO.SamHeader header)
        {
            var references = new Dictionary<string, int>(StringComparer.Ordinal);
            foreach ((string name, _) in header.GetReferenceSequences())
            {
                references[name] = _contigIds[NormalizeContig(name)];
            }

            return references;
        }

        /// <summary>Waits for the second mate of a pair; <c>false</c> for the first one (<c>collated_bam_records</c>).</summary>
        private static bool Collate(Dictionary<string, Record> waiting, Record record, out Record? previous)
        {
            previous = null;
            if (!record.IsPaired || waiting.Remove(record.Name, out previous))
            {
                return true;
            }

            waiting.Add(record.Name, record);
            return false;
        }

        /// <summary><c>Chimeric.out.sam</c>: every record belongs to a chimeric read; the supplementary ones have the flag of secondary alignments, the <c>HI</c> tag is ignored.</summary>
        public void ReadChimericFile(SequenceIO.SamHeader header, IEnumerable<SequenceIO.SamRecord> records)
        {
            Dictionary<string, int> references = References(header);
            var waiting = new Dictionary<string, Record>(StringComparer.Ordinal);
            bool empty = true;
            foreach (SequenceIO.SamRecord samRecord in records)
            {
                if (MappedContig(samRecord, references) is not { } contig)
                {
                    continue;
                }

                var record = new Record(samRecord, samRecord.ReadName + ",1", contig);
                if (SequenceIO.IsSecondary(record.Flag))
                {
                    FragmentOf(record.Name).Add(record, isSupplementary: true);
                    empty = false;
                }
                else if (Collate(waiting, record, out Record? previous))
                {
                    AddMates(record, previous);
                    empty = false;
                }
            }

            FinishFile(empty);
        }

        /// <summary>The file with all reads; <paramref name="separate"/>: split reads and discordant mates have been read from a file of their own.</summary>
        public void ReadMainFile(SequenceIO.SamHeader header, IEnumerable<SequenceIO.SamRecord> records, bool separate)
        {
            Dictionary<string, int> references = References(header);
            var waiting = new Dictionary<string, Record>(StringComparer.Ordinal);
            bool empty = true;
            foreach (SequenceIO.SamRecord samRecord in records)
            {
                if (MappedContig(samRecord, references) is not { } contig || (SequenceIO.IsPaired(samRecord.Flag) && SequenceIO.IsMateUnmapped(samRecord.Flag)))
                {
                    continue;
                }

                long hitIndex = 1;
                if (!separate)
                {
                    if (samRecord.GetTag("HI") is { } tag)
                    {
                        hitIndex = tag.Type == 'i' ? (long)tag.GetValue() : 0; // bam_aux2i
                    }
                    else if (SequenceIO.IsSecondary(samRecord.Flag))
                    {
                        _missingHitIndex++;
                        continue;
                    }
                }

                var record = new Record(samRecord, string.Create(CultureInfo.InvariantCulture, $"{samRecord.ReadName},{hitIndex}"), contig);
                if (SequenceIO.IsSupplementary(record.Flag))
                {
                    if (!separate)
                    {
                        if (IsClippedAtCorrectEnd(record))
                        {
                            FragmentOf(record.Name).Add(record, isSupplementary: true);
                        }
                        else
                        {
                            _malformed++;
                        }

                        empty = false;
                    }

                    continue;
                }

                if (_interesting[contig])
                {
                    _mappedReads++;
                }

                bool isCounted = !_options.ExternalDuplicateMarking || !SequenceIO.IsDuplicate(record.Flag);
                if (record.IsPaired && !SequenceIO.IsProperPair(record.Flag))
                {
                    if (!separate)
                    {
                        FragmentOf(record.Name).Add(record);
                        empty = false;
                    }

                    if (isCounted)
                    {
                        _coverage.AddFragment(record.ToBamRecord(), null, isChimeric: true);
                    }

                    continue;
                }

                if (!Collate(waiting, record, out Record? previous))
                {
                    continue;
                }

                bool isTandemDuplication = AddTandemDuplication(record, previous), isReadThrough = false;
                if ((record.HasOtherAlignments && IsClippedAtCorrectEnd(record)) || (previous is { HasOtherAlignments: true } && IsClippedAtCorrectEnd(previous)))
                {
                    if (!separate)
                    {
                        AddMates(record, previous);
                        empty = false;
                    }
                }
                else if (!isTandemDuplication)
                {
                    isReadThrough = AddReadThrough(record, previous);
                    if (_viral[record.Contig])
                    {
                        CountViralRead(record);
                        CountViralRead(previous);
                    }
                }

                if (isCounted)
                {
                    _coverage.AddFragment(record.ToBamRecord(), previous?.ToBamRecord(), isReadThrough);
                }
            }

            if (_mappedReads == 0)
            {
                throw new ArgumentException("No read is mapped to an interesting contig.");
            }

            FinishFile(empty && !separate);
        }

        private void FinishFile(bool empty)
        {
            RemoveMalformed();
            if (empty)
            {
                throw new ArgumentException(
                    "The records contain no split reads and no discordant mates (STAR must write them into the same file with --chimOutType WithinBAM, or its Chimeric.out.sam must be given).");
            }

            _fragmentsPerFile.Add(_fragments.Count);
        }

        public ArribaChimericReads Result() => new()
        {
            Fragments = _fragments.OrderBy(f => f.Key, StringComparer.Ordinal).Select(f => f.Value.ToFragment(f.Key)).ToArray(), MappedReads = _mappedReads, MappedViralReads = _viralReads,
            Coverage = _coverage, Contigs = _contigs, ContigNames = _contigNames, FragmentsPerFile = _fragmentsPerFile, MalformedCount = _malformed, MissingHitIndexCount = _missingHitIndex
        };

        // ---------------------------------------------------------------- the fragments

        /// <summary><c>alignment_t</c> while the fragment is put together.</summary>
        private sealed class Alignment
        {
            public bool IsSupplementary, IsFirstInPair, Forward;
            public int Contig, Start, End;
            public List<ArribaCigarElement> Cigar = new();
            public string Bases = "";

            public Alignment Copy()
            {
                var copy = (Alignment)MemberwiseClone();
                copy.Cigar = new List<ArribaCigarElement>(Cigar);
                return copy;
            }

            public int PreClipping => IsClip(Cigar[0]) ? Cigar[0].Length : 0;

            public int PostClipping => IsClip(Cigar[^1]) ? Cigar[^1].Length : 0;

            public bool IsHardClipped => Cigar[0].Operation == ArribaCigarOperation.HardClip || Cigar[^1].Operation == ArribaCigarOperation.HardClip;

            /// <summary>The bases that a hard clip removed are there again (from another record of the read).</summary>
            public void ReplaceHardClips()
            {
                foreach (int i in new[] { 0, Cigar.Count - 1 })
                {
                    if (Cigar[i].Operation == ArribaCigarOperation.HardClip)
                    {
                        Cigar[i] = new ArribaCigarElement(ArribaCigarOperation.SoftClip, Cigar[i].Length);
                    }
                }
            }
        }

        private static bool IsClip(ArribaCigarElement e) => e.Operation is ArribaCigarOperation.SoftClip or ArribaCigarOperation.HardClip;

        private enum Part { Whole, FromOperation, UpToOperation }

        /// <summary><c>mates_t</c> while it is put together.</summary>
        private sealed class Mates
        {
            public readonly List<Alignment> Alignments = new();
            public bool IsSingleEnd, IsDuplicate;

            /// <summary><c>add_chimeric_alignment</c>: the alignment of a record or the part of it from (<c>CLIP_START</c>) or up to (<c>CLIP_END</c>) an operation, the rest being clipped.</summary>
            public void Add(Record record, bool isSupplementary = false, int operation = 0, Part part = Part.Whole)
            {
                if (!isSupplementary && record.Bases.Length == 0)
                {
                    throw new ArgumentException($"The chimeric read {record.Name} has no sequence.");
                }

                IsSingleEnd = !record.IsPaired;
                IsDuplicate |= SequenceIO.IsDuplicate(record.Flag);
                var alignment = new Alignment
                {
                    IsSupplementary = isSupplementary, IsFirstInPair = SequenceIO.IsRead1(record.Flag), Forward = record.Forward, Contig = record.Contig, Start = record.Position, End = record.EndPosition - 1,
                    Bases = isSupplementary ? "" : record.Bases // the split read has them already
                };
                IReadOnlyList<ArribaCigarElement> cigar = record.Cigar;
                if (part == Part.FromOperation)
                {
                    alignment.Start = record.Position + record.ReferenceLength(operation);
                    alignment.Cigar.Add(new ArribaCigarElement(ClipLike(cigar[0]), record.ReadLength(operation)));
                    alignment.Cigar.AddRange(cigar.Skip(operation));
                }
                else if (part == Part.UpToOperation)
                {
                    alignment.End = record.Position + record.ReferenceLength(operation + 1) - 1;
                    alignment.Cigar.AddRange(cigar.Take(operation + 1));
                    alignment.Cigar.Add(new ArribaCigarElement(ClipLike(cigar[^1]), record.ReadLength(cigar.Count) - record.ReadLength(operation + 1)));
                }
                else
                {
                    alignment.Cigar.AddRange(cigar);
                }

                Alignments.Add(alignment);
            }

            private static ArribaCigarOperation ClipLike(ArribaCigarElement end) => end.Operation == ArribaCigarOperation.HardClip ? ArribaCigarOperation.HardClip : ArribaCigarOperation.SoftClip;

            public ArribaFragment ToFragment(string name) => new()
            {
                Name = name, IsSingleEnd = IsSingleEnd, IsDuplicate = IsDuplicate,
                Alignments = Alignments.Select(a => new ArribaAlignment
                {
                    Contig = a.Contig, Start = a.Start, End = a.End, ForwardStrand = a.Forward, IsFirstInPair = a.IsFirstInPair, Cigar = a.Cigar, Sequence = a.Bases
                }).ToArray()
            };
        }

        private Mates FragmentOf(string name)
        {
            if (!_fragments.TryGetValue(name, out Mates? mates))
            {
                _fragments[name] = mates = new Mates();
            }

            return mates;
        }

        private void AddMates(Record record, Record? previous)
        {
            Mates mates = FragmentOf(record.Name);
            mates.Add(record);
            if (previous is not null)
            {
                mates.Add(previous);
            }
        }

        /// <summary>
        /// <c>is_clipped_at_correct_end</c>: a mate whose sequence continues elsewhere is clipped at the outer end of the fragment (a supplementary alignment at the inner one). Clips at the other end are adapters.
        /// </summary>
        private static bool IsClippedAtCorrectEnd(Record record) =>
            !record.IsPaired || IsClip(record.Cigar[record.Forward == SequenceIO.IsSupplementary(record.Flag) ? record.Cigar.Count - 1 : 0]);

        // ---------------------------------------------------------------- read-through

        /// <summary><c>extract_read_through_alignment</c>: a read with an intron from one gene to another becomes a split read, mates in different genes become discordant mates.</summary>
        private bool AddReadThrough(Record record, Record? previous)
        {
            (Record? forward, Record? reverse) = record.Forward ? (record, previous) : (previous, record);
            Record leftMost = forward ?? reverse!, rightMost = reverse ?? forward!;
            IReadOnlyList<ArribaGene> forwardGenes = _annotation.GeneIndex.GetGenes(leftMost.Contig, leftMost.Position), reverseGenes = _annotation.GeneIndex.GetGenes(rightMost.Contig, rightMost.EndPosition);
            if ((forwardGenes.Count == 0 && reverseGenes.Count == 0) || forwardGenes.Any(reverseGenes.Contains))
            {
                return false;
            }

            // get_boundaries_of_biggest_gene; a mate outside of genes gets the space up to the gene of the other one
            int forwardGeneEnd = forwardGenes.Count > 0 ? forwardGenes.Max(g => g.End) : -1, reverseGeneStart = reverseGenes.Count > 0 ? reverseGenes.Min(g => g.Start) : -1;
            if (forwardGeneEnd == -1)
            {
                forwardGeneEnd = reverseGeneStart - 1;
            }

            if (reverseGeneStart == -1)
            {
                reverseGeneStart = forwardGeneEnd + 1;
            }

            int forwardIntron = -1, reverseIntron = -1, forwardReadPosition = 0, reverseReadPosition = 0;
            bool forwardHasIntron = forward is not null && FindSpanningIntron(forward, forwardGeneEnd, reverseGeneStart, out forwardIntron, out forwardReadPosition);
            bool reverseHasIntron = reverse is not null && FindSpanningIntron(reverse, forwardGeneEnd, reverseGeneStart, out reverseIntron, out reverseReadPosition);
            if (forwardHasIntron && (!reverseHasIntron || forwardReadPosition < reverse!.Bases.Length - reverseReadPosition)) // the mate with the longer segment is the anchor
            {
                if (!TryNewFragment(record.Name, out Mates mates))
                {
                    return false;
                }

                mates.Add(forward!, operation: forwardIntron + 1, part: Part.FromOperation);
                mates.Add(forward!, isSupplementary: true, forwardIntron - 1, Part.UpToOperation);
                if (reverse is not null)
                {
                    mates.Add(reverse, operation: reverseIntron + 1, part: reverseHasIntron ? Part.FromOperation : Part.Whole);
                }

                return true;
            }

            if (reverseHasIntron)
            {
                if (!TryNewFragment(record.Name, out Mates mates))
                {
                    return false;
                }

                mates.Add(reverse!, isSupplementary: true, reverseIntron + 1, Part.FromOperation);
                mates.Add(reverse!, operation: reverseIntron - 1, part: Part.UpToOperation);
                if (forward is not null)
                {
                    mates.Add(forward, operation: forwardIntron - 1, part: forwardHasIntron ? Part.UpToOperation : Part.Whole);
                }

                return true;
            }

            if (forward is not null && reverse is not null && reverse.Position >= reverseGeneStart && forward.EndPosition <= forwardGeneEnd)
            {
                if (TryNewFragment(record.Name, out Mates mates))
                {
                    mates.Add(forward);
                    mates.Add(reverse);
                }

                return true;
            }

            return false; // the end of a mate reaches just beyond the gene
        }

        /// <summary><c>chimeric_alignments.insert</c>: <c>false</c> when the read is already stored as a chimeric one.</summary>
        private bool TryNewFragment(string name, out Mates mates)
        {
            mates = new Mates();
            return _fragments.TryAdd(name, mates);
        }

        /// <summary><c>find_spanning_intron</c>: the first intron that contains the end of the first gene or the start of the second one, and the number of read bases before it.</summary>
        private static bool FindSpanningIntron(Record record, int gene1End, int gene2Start, out int operation, out int readPosition)
        {
            (operation, readPosition) = (-1, 0);
            if (record.Cigar.Count < 3)
            {
                return false;
            }

            int before = record.Position;
            for (int i = 0; i < record.Cigar.Count; i++)
            {
                int after = record.Position + record.ReferenceLength(i + 1);
                if (record.Cigar[i].Operation == ArribaCigarOperation.ReferenceSkip && ((before <= gene1End && after > gene1End) || (before < gene2Start && after >= gene2Start)))
                {
                    if (i == 0)
                    {
                        throw new ArgumentException($"The alignment of the read {record.Name} starts with an intron."); // undefined in Arriba
                    }

                    (operation, readPosition) = (i, record.ReadLength(i));
                    return true;
                }

                before = after;
            }

            return false;
        }

        // ---------------------------------------------------------------- tandem duplications

        private bool AddTandemDuplication(Record record, Record? previous)
        {
            if (previous is not null && (record.Forward == previous.Forward || IsClippedAdapter(record, previous) || IsClippedAdapter(previous, record)))
            {
                return false;
            }

            if ((AlignTandemDuplication(record) ?? (previous is null ? null : AlignTandemDuplication(previous))) is not { } tandem)
            {
                return false;
            }

            Mates mates = FragmentOf(record.Name + "ITD"); // like another alignment of the same read
            mates.Add(record, isSupplementary: record.Forward == tandem.Forward && !tandem.IsSupplementary);
            if (previous is not null)
            {
                mates.Add(previous, isSupplementary: previous.Forward == tandem.Forward && !tandem.IsSupplementary);
            }

            mates.Alignments.Add(tandem);
            return true;
        }

        /// <summary><c>clipped_sequence_is_adapter</c>: both mates cover the whole fragment and run into the adapters.</summary>
        private static bool IsClippedAdapter(Record reverse, Record forward) =>
            reverse.Position == forward.Position && !reverse.Forward && forward.Forward && reverse.Cigar[0].Operation == ArribaCigarOperation.SoftClip && reverse.Cigar[0] == forward.Cigar[^1];

        /// <summary><c>is_tandem_duplication</c>: aligns the longer clipped end of a read up to <c>-l</c> bases before (clipped end) or after (clipped start) the place where it was clipped.</summary>
        private Alignment? AlignTandemDuplication(Record record)
        {
            const int MinClippedLength = 12, MinDuplicationLength = 9, MaxMismatches = 1, MaxNonTemplateBases = 6, MinAlignmentLength = 15;
            const float MinExtendedAlignFraction = 0.7f; // the read was clipped too early and continues on the contig
            long maxDuplicationLength = _options.MaxItdLength;
            ArribaCigarElement start = record.Cigar[0], end = record.Cigar[^1];
            bool startIsLongEnough = start.Operation == ArribaCigarOperation.SoftClip && start.Length >= MinClippedLength;
            bool clippedStart = !(end.Operation == ArribaCigarOperation.SoftClip && end.Length >= (startIsLongEnough ? start.Length : MinClippedLength));
            if (clippedStart && !startIsLongEnough)
            {
                return null;
            }

            int length = clippedStart ? start.Length : end.Length;
            long windowStart = clippedStart ? record.Position + MinDuplicationLength - length : record.EndPosition - maxDuplicationLength;
            long windowEnd = clippedStart ? record.Position + maxDuplicationLength - length : record.EndPosition - MinDuplicationLength;
            int extendedStart = clippedStart ? record.Position - length : record.EndPosition;
            if (!_assembly.TryGetValue(record.Contig, out string? contig) || windowEnd + maxDuplicationLength + length + 1 >= contig.Length || windowStart <= maxDuplicationLength + length + 1)
            {
                return null; // no sequence, or too close to the ends of the contig
            }

            if (record.Bases.Length == 0)
            {
                throw new ArgumentException($"The clipped read {record.Name} has no sequence.");
            }

            ReadOnlySpan<char> clipped = record.Bases.AsSpan(clippedStart ? 0 : record.Bases.Length - length, length);
            int extendedMatches = 0;
            for (int i = 0; i < length; i++)
            {
                if (extendedStart + i >= 0 && extendedStart + i < contig.Length && ArribaUpper(contig[extendedStart + i]) == clipped[i])
                {
                    extendedMatches++;
                }
            }

            if ((double)extendedMatches / length >= MinExtendedAlignFraction)
            {
                return null;
            }

            for (int position = (int)windowStart; position <= windowEnd; position++)
            {
                int matches = 0, mismatches = 0, first = contig.Length, last = -1;
                for (int i = 0; i < length && mismatches <= MaxMismatches; i++)
                {
                    int readPosition = clippedStart ? length - 1 - i : i; // from the breakpoint outwards
                    if (ArribaUpper(contig[position + readPosition]) == clipped[readPosition])
                    {
                        matches++;
                        first = Math.Min(first, position + readPosition);
                        last = Math.Max(last, position + readPosition);
                    }
                    else if (i >= MaxNonTemplateBases)
                    {
                        mismatches++;
                    }
                }

                if (matches < MinAlignmentLength && matches + mismatches != length)
                {
                    continue;
                }

                int aligned = record.Bases.Length - length, clipLeft = (clippedStart ? 0 : aligned) + (first - position), clipRight = (clippedStart ? aligned : 0) + (position + length - 1 - last);
                bool isSupplementary = !record.IsPaired || clippedStart == record.Forward;
                var tandem = new Alignment
                {
                    IsSupplementary = isSupplementary, IsFirstInPair = SequenceIO.IsRead1(record.Flag), Forward = record.Forward, Contig = record.Contig, Start = first, End = last,
                    Bases = isSupplementary ? "" : record.Bases
                };
                if (clipLeft > 0)
                {
                    tandem.Cigar.Add(new ArribaCigarElement(ArribaCigarOperation.SoftClip, clipLeft));
                }

                tandem.Cigar.Add(new ArribaCigarElement(ArribaCigarOperation.Match, last - first + 1));
                if (clipRight > 0)
                {
                    tandem.Cigar.Add(new ArribaCigarElement(ArribaCigarOperation.SoftClip, clipRight));
                }

                return tandem;
            }

            return null;
        }

        // ---------------------------------------------------------------- viral reads

        /// <summary><c>is_pristine_alignment</c>: only reads without clips, indels and eight repeats of two or three bases count for the expression of a virus. (<c>=</c> operations do not pass either.)</summary>
        private void CountViralRead(Record? record)
        {
            if (record is null || !record.Cigar.All(e => e.Operation is ArribaCigarOperation.ReferenceSkip or ArribaCigarOperation.Match or ArribaCigarOperation.SequenceMismatch))
            {
                return;
            }

            string s = record.Bases;
            int i = 2, repeat = 0, count = 1;
            while (i + 2 < s.Length)
            {
                int step = 2;
                if (s[i] == s[repeat] && s[i + 1] == s[repeat + 1])
                {
                    count++;
                }
                else if (s[i + 1] == s[repeat + 1] && s[i + 2] == s[repeat + 2])
                {
                    count++;
                    step = 3;
                }
                else
                {
                    count = 1;
                    repeat = i;
                }

                i += step;

                if (count >= 8)
                {
                    return;
                }
            }

            _viralReads[record.Contig]++;
        }

        // ---------------------------------------------------------------- the check of the fragments

        /// <summary><c>remove_malformed_alignments</c>: puts the alignments of a fragment in order (MATE1, SPLIT_READ, SUPPLEMENTARY) and removes fragments with too few, too many or contradicting ones.</summary>
        private void RemoveMalformed()
        {
            foreach ((string name, Mates mates) in _fragments)
            {
                if (!(mates.IsSingleEnd ? ArrangeSingleEnd(mates.Alignments) : ArrangePairedEnd(mates.Alignments)) || mates.Alignments[0].IsHardClipped || mates.Alignments[1].IsHardClipped)
                {
                    _malformed++;
                    _fragments.Remove(name);
                }
            }
        }

        private static bool ArrangePairedEnd(List<Alignment> mates)
        {
            if (mates.Count != 3)
            {
                return mates.Count == 2 && !mates[0].IsSupplementary && !mates[1].IsSupplementary;
            }

            int supplementary = mates.FindIndex(m => m.IsSupplementary);
            if (supplementary < 0)
            {
                return false;
            }

            (mates[supplementary], mates[2]) = (mates[2], mates[supplementary]);
            if (mates[1].IsFirstInPair != mates[2].IsFirstInPair)
            {
                (mates[0], mates[1]) = (mates[1], mates[0]);
            }

            return !mates[0].IsSupplementary && !mates[1].IsSupplementary && mates[2].IsSupplementary
                && mates[0].Contig == mates[1].Contig && mates[0].Forward != mates[1].Forward && DisjoinSegments(mates[1], mates[2]);
        }

        /// <summary>Gives a single-end split read the form of a paired-end one: the longer segment is the split read, a copy of it on the other strand its mate.</summary>
        private static bool ArrangeSingleEnd(List<Alignment> mates)
        {
            if (mates.Count != 2 || mates[0].IsSupplementary == mates[1].IsSupplementary)
            {
                return false;
            }

            bool firstIsLonger = mates[0].End - mates[0].Start > mates[1].End - mates[1].Start;
            Alignment split = mates[firstIsLonger ? 0 : 1], supplementary = mates[firstIsLonger ? 1 : 0];
            if (split.IsSupplementary)
            {
                split.Bases = supplementary.Bases;
            }

            supplementary.Bases = "";
            split.ReplaceHardClips();
            (split.IsSupplementary, supplementary.IsSupplementary) = (false, true);

            // the strand that the read has when the clipped end is the outer one (unsigned arithmetic of size_t)
            bool sameStrand = split.Forward == supplementary.Forward;
            ulong length = (ulong)split.Bases.Length;
            ulong withoutStart = unchecked(length - (ulong)split.PreClipping - (ulong)(sameStrand ? supplementary.PostClipping : supplementary.PreClipping));
            ulong withoutEnd = unchecked(length - (ulong)split.PostClipping - (ulong)(sameStrand ? supplementary.PreClipping : supplementary.PostClipping));
            bool flipMate = (withoutStart < withoutEnd) == split.Forward;
            Alignment mate = split.Copy();
            mate.Forward ^= flipMate;
            split.Forward ^= !flipMate;
            supplementary.Forward ^= !flipMate;
            (mate.IsFirstInPair, split.IsFirstInPair, supplementary.IsFirstInPair) = (!flipMate, flipMate, flipMate);
            mates.Clear();
            mates.AddRange([mate, split, supplementary]);
            return DisjoinSegments(split, supplementary);
        }

        /// <summary><c>disjoin_split_read_segments</c>: shortens the supplementary alignment by the bases that both segments of the read align; <c>false</c> when less than 10 would remain.</summary>
        private static bool DisjoinSegments(Alignment split, Alignment supplementary)
        {
            const int MinRemainingSegment = 10;
            int overlap = split.Bases.Length - (split.Forward ? split.PreClipping : split.PostClipping) - (supplementary.Forward ? supplementary.PostClipping : supplementary.PreClipping);
            if (overlap <= 0)
            {
                return true;
            }

            List<ArribaCigarElement> cigar = supplementary.Cigar;
            int clip = supplementary.Forward ? cigar.Count - 1 : 0, match = supplementary.Forward ? clip - 1 : 1;
            if (cigar.Count < 2 || cigar[match].Operation != ArribaCigarOperation.Match || cigar[match].Length < overlap + MinRemainingSegment)
            {
                return false;
            }

            cigar[clip] = cigar[clip] with { Length = cigar[clip].Length + overlap };
            cigar[match] = cigar[match] with { Length = cigar[match].Length - overlap };
            if (supplementary.Forward)
            {
                supplementary.End -= overlap;
            }
            else
            {
                supplementary.Start += overlap;
            }

            return true;
        }
    }

    /// <summary><c>load_assembly</c> only keeps the sequences of interesting contigs.</summary>
    private static Dictionary<int, string> InterestingSequences(IReadOnlyDictionary<int, string> assembly, IReadOnlyList<bool> interesting)
    {
        var sequences = new Dictionary<int, string>();
        foreach ((int contig, string sequence) in assembly)
        {
            if (contig >= 0 && contig < interesting.Count && interesting[contig] && !string.IsNullOrEmpty(sequence))
            {
                sequences.Add(contig, sequence);
            }
        }

        return sequences;
    }

    #endregion
}
