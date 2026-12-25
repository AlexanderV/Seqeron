namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    #region SPAdes mismatch corrector (spades.py --careful / --mismatch-correction, spades-corrector-core)

    /// <summary>
    /// The mismatch corrector of <c>spades.py --careful</c> (<c>--mismatch-correction</c>): <c>spades-corrector-core</c>, a literal port of ablab/spades v3.15.5
    /// <c>projects/corrector/{dataset_processor,contig_processor,interesting_pos_processor}.cpp</c>, <c>positional_read.hpp</c>, <c>variants_table.hpp</c> with the shipped
    /// <c>corrector.info</c> (strategy <c>mapped_squared</c>) on top of the <c>bwa mem</c> port (<see cref="BwaMemIndex"/>). Every library file is aligned to the contigs (paired files with
    /// <c>bwa mem</c> paired, unpaired files single-end); a record with MAPQ &gt; 0 sends both records of its couple of SAM lines to that contig; every contig is then corrected from its own
    /// records: per base the votes A/C/G/T/N, deletion and insertion of the aligned reads, and at polymorphic ("interesting") positions a second, read-linked weighted vote over the couples of a
    /// paired-end library. Behaviour of the reference that is reproduced on purpose: the unpaired file of a paired-end (or high-quality mate-pair) library is split over the contigs as if
    /// consecutive SAM lines were couples, supplementary records shift that coupling, and hard-clipped supplementary records are placed shifted by the clipped length.
    /// Libraries of type <see cref="SpadesLibraryType.MatePairs"/> are not used (as the reference).
    /// </summary>
    /// <param name="contigs">The sequences to correct (<c>contigs.fasta</c> or <c>scaffolds.fasta</c>), in file order.</param>
    /// <param name="reads">All reads, as given to the assembler (not trimmed; after BayesHammer the corrected ones).</param>
    /// <param name="libraries">The paired libraries over <paramref name="reads"/> in dataset order; <c>null</c> or empty = one single-read library (<c>spades.py -s</c>).</param>
    /// <param name="threads"><c>-t</c> (16): only the <c>bwa mem</c> batch size (10,000,000 bases per thread), and with it the reads an insert-size estimate is made from.</param>
    /// <returns>The corrected sequences, in the input order.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="contigs"/> or <paramref name="reads"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="threads"/> &lt; 1, or a library index refers to a read that does not exist.</exception>
    public static IReadOnlyList<string> CorrectSpadesContigMismatches(
        IReadOnlyList<string> contigs, IReadOnlyList<string> reads, IReadOnlyList<SpadesPairedLibrary>? libraries = null, int threads = 16)
    {
        ArgumentNullException.ThrowIfNull(contigs);
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentOutOfRangeException.ThrowIfLessThan(threads, 1);
        var sequences = contigs.ToList();
        if (sequences.Contains(null!)) throw new ArgumentNullException(nameof(contigs));
        var used = sequences.Select((s, i) => (s, i)).Where(x => x.s.Length > 0).ToList();
        if (used.Count == 0) return sequences;

        var index = new BwaMemIndex(used.Select(x => "c" + x.i).ToList(), used.Select(x => x.s).ToList());
        var contigOf = used.Select((x, id) => (x.i, id)).ToDictionary(x => "c" + x.i, x => x.id, StringComparer.Ordinal);
        var records = used.Select(_ => new List<CorrectorFile>()).ToList();
        var samOptions = new BwaMemSamOptions { BatchBases = 10_000_000L * threads };
        foreach (var file in CorrectorReadFiles(reads, libraries ?? Array.Empty<SpadesPairedLibrary>()))
        {
            var lines = new List<BwaMemSamRecord>();
            if (file.Right == null)
            {
                foreach (var group in index.AlignSingleEnd(file.Left.Select((r, i) => new BwaMemRead("r" + i, r)).ToList(), null, samOptions))
                    lines.AddRange(group);
            }
            else
            {
                var pairs = file.Left.Select((r, i) => (new BwaMemRead("r" + i, r), new BwaMemRead("r" + i, file.Right[i]))).ToList();
                foreach (var pair in index.AlignPairedEnd(pairs, null, samOptions).Pairs)
                {
                    lines.AddRange(pair.First);
                    lines.AddRange(pair.Second);
                }
            }

            SplitCorrectorLines(lines, file.Type, contigOf, records);
        }

        for (int id = 0; id < used.Count; id++)
            sequences[used[id].i] = CorrectSpadesContig(used[id].s, "c" + used[id].i, records[id]);
        return sequences;
    }

    private sealed record CorrectorReadFile(IReadOnlyList<string> Left, IReadOnlyList<string>? Right, SpadesLibraryType? Type);

    /// <summary>The records of one library file that belong to one contig (<c>Type</c> null = a single-read library).</summary>
    private sealed record CorrectorFile(SpadesLibraryType? Type, List<BwaMemSamRecord> Records);

    /// <summary><c>DatasetProcessor::ProcessDataset</c>: per paired-end / HQ mate-pair library its paired files and then its unpaired file, then the single-read library (<c>-s</c> without pairs, <c>--s</c>).</summary>
    private static List<CorrectorReadFile> CorrectorReadFiles(IReadOnlyList<string> reads, IReadOnlyList<SpadesPairedLibrary> libraries)
    {
        var (perLibrary, rest) = SpadesUnpairedReads(reads.Select(r => r ?? string.Empty).ToList(), libraries);
        var files = new List<CorrectorReadFile>();
        // the -s library precedes the --s<i> ones
        if (rest.Count > 0 && libraries.Any(l => l.Type == SpadesLibraryType.SingleReads))
        {
            files.Add(new CorrectorReadFile(rest, null, null));
            rest = Array.Empty<string>();
        }
        for (int li = 0; li < libraries.Count; li++)
        {
            var library = libraries[li];
            if (library.Type == SpadesLibraryType.SingleReads && perLibrary[li].Count > 0)
                files.Add(new CorrectorReadFile(perLibrary[li], null, null));
            if (library.Type is not (SpadesLibraryType.PairedEnd or SpadesLibraryType.HighQualityMatePairs)) continue;
            var pairs = library.Pairs ?? Enumerable.Range(0, reads.Count / 2).Select(i => (Read1: 2 * i, Read2: 2 * i + 1)).ToList();
            if (pairs.Count > 0)
                files.Add(new CorrectorReadFile(pairs.Select(p => reads[p.Read1] ?? string.Empty).ToList(), pairs.Select(p => reads[p.Read2] ?? string.Empty).ToList(), library.Type));
            if (perLibrary[li].Count > 0)
                files.Add(new CorrectorReadFile(perLibrary[li], null, library.Type));
        }

        if (rest.Count > 0) files.Add(new CorrectorReadFile(rest, null, null));
        return files;
    }

    /// <summary><c>DatasetProcessor::SplitLibrary</c>: the SAM lines of a file, two at a time unless the library is a single-read one; the couple goes to every contig one of them is aligned to with MAPQ &gt; 0.</summary>
    private static void SplitCorrectorLines(List<BwaMemSamRecord> lines, SpadesLibraryType? type, Dictionary<string, int> contigOf, List<List<CorrectorFile>> records)
    {
        var files = records.Select(_ => new CorrectorFile(type, new List<BwaMemSamRecord>())).ToList();
        int step = type == null ? 1 : 2;
        for (int i = 0; i < lines.Count; i += step)
        {
            int n = Math.Min(step, lines.Count - i);
            int first = -1, second = -1;
            for (int j = 0; j < n; j++)
            {
                var r = lines[i + j];
                if (r.ReferenceName == "*" || r.MapQ <= 0) continue;
                int id = contigOf[r.ReferenceName];
                if (first < 0) first = id;
                else if (id != first) second = id;
            }

            if (first >= 0)
                for (int j = 0; j < n; j++) files[first].Records.Add(lines[i + j]);
            if (second >= 0)
                for (int j = 0; j < n; j++) files[second].Records.Add(lines[i + j]);
        }

        for (int id = 0; id < records.Count; id++) records[id].Add(files[id]);
    }

    // variants_table.hpp: the tables pos_to_var / var_to_pos (A, C, G, T, N, Deletion, Insertion; the enum names NuclT / NuclG of the header are not the table order)
    private const int CorrectorDeletion = 5, CorrectorInsertion = 6, CorrectorVariants = 7;
    private const string CorrectorVariantSymbols = "ACGTNDI";

    private static int CorrectorVariant(char c) => c switch
    {
        'C' or 'c' => 1, 'G' or 'g' => 2, 'T' or 't' => 3, 'N' or 'n' => 4, 'D' or 'd' => CorrectorDeletion, 'I' or 'i' => CorrectorInsertion, _ => 0,
    };

    /// <summary><c>position_description</c>.</summary>
    private sealed class CorrectorPosition
    {
        public readonly int[] Votes = new int[CorrectorVariants];
        public CorrectorInsertions? Insertions;

        public void AddInsertion(string sequence, int count) => (Insertions ??= new CorrectorInsertions()).Add(sequence, count);

        /// <summary><c>FoundOptimal</c>: the base itself unless another variant has strictly more votes; an insertion needs 1.5 times as many ("it goes after the match").</summary>
        public int FoundOptimal(char current)
        {
            int best = CorrectorVariant(current);
            long max = Votes[best];
            for (int j = 0; j < CorrectorVariants; j++)
                if (max < Votes[j] || (j == CorrectorInsertion && max * 2 < (long)Votes[j] * 3))
                {
                    max = Votes[j];
                    best = j;
                }

            return best;
        }

        public long Total
        {
            get
            {
                long sum = 0;
                foreach (int v in Votes) sum += v;
                return sum;
            }
        }
    }

    private static readonly int[] LibstdcxxBucketCounts = { 13, 29, 59, 127, 257, 541, 1109, 2357, 5087, 10273, 20753, 42043, 85229, 172933, 351061, 712697, 1447153, 2938679, 5967347, 12117689 };

    /// <summary>The iteration order of the keys of a libstdc++ <c>std::unordered_map</c> into which they are inserted one by one (unique keys, no erase): one list of all elements, a new element
    /// at the front of its bucket (an empty bucket goes to the front of the list), a rehash re-inserts in list order, bucket counts 13, 29, 59, 127, ... (<c>_Prime_rehash_policy</c>, load factor 1).</summary>
    private sealed class LibstdcxxUnorderedKeys<TKey>
    {
        private readonly Func<TKey, ulong> _hash;
        private readonly LinkedList<TKey> _keys = new();
        private LinkedListNode<TKey>?[] _first = Array.Empty<LinkedListNode<TKey>?>();       // bucket -> its first element in the list
        private int _size;

        public LibstdcxxUnorderedKeys(Func<TKey, ulong> hash) => _hash = hash;

        /// <summary>The keys in iteration order.</summary>
        public IEnumerable<TKey> Keys => _keys;

        /// <summary>Adds a key that is not yet present.</summary>
        public void Add(TKey key)
        {
            if (_keys.Count + 1 > _first.Length)
            {
                _size = Math.Min(_size + 1, LibstdcxxBucketCounts.Length);
                var old = _keys.ToList();
                _keys.Clear();
                _first = new LinkedListNode<TKey>?[LibstdcxxBucketCounts[_size - 1]];
                foreach (var moved in old) Insert(moved);
            }

            Insert(key);
        }

        private void Insert(TKey key)
        {
            int bucket = (int)(_hash(key) % (ulong)_first.Length);
            var head = _first[bucket];
            _first[bucket] = head == null ? _keys.AddFirst(key) : _keys.AddBefore(head, key);
        }
    }

    /// <summary><c>position_description::insertions</c>, a <c>std::unordered_map&lt;std::string, int&gt;</c>: among equally frequent insertions the reference takes the first in iteration order
    /// (<c>std::hash</c> = <see cref="LibstdcxxStringHash"/>).</summary>
    internal sealed class CorrectorInsertions
    {
        private readonly Dictionary<string, int> _counts = new(StringComparer.Ordinal);
        private readonly LibstdcxxUnorderedKeys<string> _order = new(LibstdcxxStringHash);

        public void Add(string sequence, int count)
        {
            if (_counts.TryGetValue(sequence, out int have))
            {
                _counts[sequence] = have + count;
                return;
            }

            _counts[sequence] = count;
            _order.Add(sequence);
        }

        public IEnumerable<(string Sequence, int Count)> Entries => _order.Keys.Select(k => (k, _counts[k]));
    }

    /// <summary><c>ContigProcessor::CountPositions</c> of one SAM record: its votes added to <paramref name="positions"/>. Unmapped and MAPQ 0 records and records of other contigs add nothing.</summary>
    private static void CountCorrectorPositions(BwaMemSamRecord record, string contigName, int contigLength, Dictionary<long, CorrectorPosition> positions)
    {
        if (record.ReferenceName != contigName || record.MapQ == 0 || record.Position <= 0 || record.Cigar == "*" || record.Sequence == "*") return;
        long position = record.Position - 1;
        var cigar = new List<(int Length, char Op)>();
        for (int i = 0, number = 0; i < record.Cigar.Length; i++)
        {
            char c = record.Cigar[i];
            if (char.IsAsciiDigit(c)) number = number * 10 + (c - '0');
            else
            {
                cigar.Add((number, c));
                number = 0;
            }
        }

        string seq = record.Sequence;
        int readLength = seq.Length;
        int aligned = cigar.Sum(op => op.Op == 'M' ? op.Length : 0);
        double length = readLength;
        if (aligned < Math.Min(length * 0.4, 40.0) && position > length / 2 && contigLength > length / 2 + position) return;

        CorrectorPosition At(long i)
        {
            if (!positions.TryGetValue(i, out var p)) positions[i] = p = new CorrectorPosition();
            return p;
        }

        int state = 0;
        long shift = 0, skipped = 0, deleted = 0;
        var insertion = new System.Text.StringBuilder();
        for (int i = 0; i < readLength; i++)
        {
            if (shift + cigar[state].Length <= i)
            {
                shift += cigar[state].Length;
                state++;
            }

            char op = cigar[state].Op;
            if (insertion.Length != 0 && op != 'I')
            {
                long ind = i + position - skipped - 1;
                if (ind < 0 || ind >= contigLength) break;
                At(ind).AddInsertion(insertion.ToString(), 1);
                insertion.Clear();
            }

            if (op == 'M')
            {
                long ind = i + position - skipped;
                int variant = CorrectorVariant(seq[(int)(i - deleted)]);
                if (ind >= contigLength) continue;
                At(ind).Votes[variant]++;
            }
            else if (op is 'I' or 'H' or 'S')
            {
                if (op == 'I')
                {
                    if (insertion.Length == 0)
                    {
                        long ind = i + position - skipped - 1;
                        if (ind < 0 || ind >= contigLength) break;        // unsigned in the reference
                        At(ind).Votes[CorrectorInsertion]++;
                    }

                    insertion.Append(seq[(int)(i - deleted)]);
                }

                skipped++;
            }
            else if (op == 'D')
            {
                long ind = i + position - skipped;
                if (ind >= contigLength) break;
                At(ind).Votes[CorrectorDeletion]++;
                deleted++;
            }
        }

        if (insertion.Length != 0 && cigar[state].Op != 'I')
        {
            long ind = readLength + position - skipped - 1;
            if (ind >= 0 && ind < contigLength) At(ind).AddInsertion(insertion.ToString(), 1);
        }
    }

    /// <summary><c>WeightedPositionalRead</c>: the variants a read (couple) shows at the interesting positions it covers.</summary>
    private sealed class CorrectorRead
    {
        public readonly Dictionary<long, int> Positions = new();
        public long First = long.MaxValue, Last;
        public int Errors, Processed;
    }

    /// <summary><c>ContigProcessor::ProcessMultipleSamFiles</c> with <c>InterestingPositionProcessor</c>: the corrected sequence of one contig.</summary>
    private static string CorrectSpadesContig(string contig, string name, List<CorrectorFile> files)
    {
        int n = contig.Length;
        var charts = new CorrectorPosition[n];
        for (int i = 0; i < n; i++) charts[i] = new CorrectorPosition();
        var positions = new Dictionary<long, CorrectorPosition>();
        foreach (var file in files)
            foreach (var record in file.Records)
            {
                positions.Clear();
                CountCorrectorPositions(record, name, n, positions);
                foreach (var (i, p) in positions)
                {
                    var chart = charts[i];
                    for (int j = 0; j < CorrectorVariants; j++) chart.Votes[j] += p.Votes[j];
                    if (p.Insertions != null)
                        foreach (var (sequence, count) in p.Insertions.Entries) chart.AddInsertion(sequence, count);
                }
            }

        // the weight a polymorphic position's linked vote needs: two votes, or half the average coverage when the coverage is uniform
        int cutoff = 2;
        long average = charts.Sum(c => c.Total) / n;
        if (charts.Count(c => c.Total < average / 2 || c.Total > average * 3 / 2) < (long)n * 3 / 10)
            cutoff = (int)(average / 2);

        // FillInterestingPositions: two alleles between 10 % and 90 % with more than 20 A/C/G/T/N votes, plus anchors every 100 bases around them
        var interesting = new bool[n];
        for (int i = 0; i < n; i++)
        {
            int total = 0;
            for (int j = 0; j < CorrectorDeletion; j++) total += charts[i].Votes[j];
            int variants = 0;
            for (int j = 0; j < CorrectorDeletion; j++)
                if (charts[i].Votes[j] > 0.1 * total && charts[i].Votes[j] < 0.9 * total && total > 20) variants++;
            if (variants <= 1) continue;
            interesting[i] = true;
            for (int j = -6; j <= 6; j++)
            {
                int anchor = (i / 100 + j) * 100;
                if (anchor >= 0 && anchor < n) interesting[anchor] = true;
            }
        }

        // UpdateInterestingRead: couples of a paired-end library, single records otherwise
        var reads = new List<CorrectorRead>();
        var readsAt = new Dictionary<int, List<int>>();
        var right = new Dictionary<long, CorrectorPosition>();
        foreach (var file in files)
        {
            bool paired = file.Type == SpadesLibraryType.PairedEnd;
            for (int r = 0; r < file.Records.Count; r += paired ? 2 : 1)
            {
                positions.Clear();
                CountCorrectorPositions(file.Records[r], name, n, positions);
                if (paired)
                {
                    right.Clear();
                    if (r + 1 < file.Records.Count) CountCorrectorPositions(file.Records[r + 1], name, n, right);
                    if (positions.Count == 0 || right.Count == 0) continue;        // not really paired
                    foreach (var (i, p) in right) positions.TryAdd(i, p);
                }

                var covered = positions.Keys.Where(i => interesting[i]).ToList();
                if (covered.Count < 2) continue;
                var read = new CorrectorRead();
                foreach (long i in covered)
                {
                    read.First = Math.Min(read.First, i);
                    read.Last = Math.Max(read.Last, i);
                    int variant = Array.FindIndex(positions[i].Votes, v => v != 0);
                    if (variant >= 0) read.Positions[i] = variant;
                    if (!readsAt.TryGetValue((int)i, out var list)) readsAt[(int)i] = list = new List<int>();
                    list.Add(reads.Count);
                }

                reads.Add(read);
            }
        }

        // UpdateInterestingPositions: a forward and a backward sweep; strategy mapped_squared
        ReadOnlySpan<int> errorWeight = stackalloc int[] { 100, 10, 8, 5, 2, 1 };
        var changed = new Dictionary<int, CorrectorPosition>();
        for (int dir = 1; dir >= -1; dir -= 2)
        {
            for (int pos = dir == 1 ? 0 : n - 1; pos >= 0 && pos < n; pos += dir)
            {
                if (!interesting[pos] || !readsAt.TryGetValue(pos, out var list)) continue;
                var weights = new CorrectorPosition();
                foreach (int id in list)
                {
                    var read = reads[id];
                    int variant = read.Positions.GetValueOrDefault(pos);        // operator[] of an absent key is 0
                    int weight = read.Errors < errorWeight.Length ? errorWeight[read.Errors] : 0;
                    weights.Votes[variant] = unchecked(weights.Votes[variant] + weight * unchecked(read.Processed * read.Processed));
                }

                int best = weights.FoundOptimal(contig[pos]);
                foreach (int id in list)
                {
                    var read = reads[id];
                    if (read.Positions.GetValueOrDefault(pos) != best) read.Errors++;
                    else read.Processed++;
                }

                if (char.ToUpperInvariant(contig[pos]) != CorrectorVariantSymbols[best]) changed[pos] = weights;
            }

            foreach (var read in reads) read.Errors = read.Processed = 0;
        }

        // UpdateOneBase
        var result = new System.Text.StringBuilder(n);
        for (int i = 0; i < n; i++)
        {
            var chart = charts[i];
            char old = char.ToUpperInvariant(contig[i]);
            int best = chart.FoundOptimal(contig[i]);
            if (changed.TryGetValue(i, out var linked))
            {
                int alternative = linked.FoundOptimal(contig[i]);
                if (alternative != best && chart.Votes[alternative] > cutoff) best = alternative;
            }

            if (old == CorrectorVariantSymbols[best])
            {
                result.Append(old);
            }
            else if (best < CorrectorDeletion)
            {
                result.Append(CorrectorVariantSymbols[best]);
            }
            else if (best == CorrectorInsertion)
            {
                // the base before the insertion: the most voted base, then the most frequent inserted string
                int baseVariant = CorrectorVariant(contig[i]);
                int max = chart.Votes[baseVariant];
                for (int k = 0; k < CorrectorDeletion; k++)
                    if (max < chart.Votes[k])
                    {
                        max = chart.Votes[k];
                        baseVariant = k;
                    }

                result.Append(CorrectorVariantSymbols[baseVariant]);
                string inserted = string.Empty;
                int count = 0;
                if (chart.Insertions != null)
                    foreach (var (sequence, c) in chart.Insertions.Entries)
                        if (c > count)
                        {
                            count = c;
                            inserted = sequence;
                        }

                result.Append(inserted);
            }
        }

        return result.ToString();
    }

    #endregion
}
